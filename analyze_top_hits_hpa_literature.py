#!/usr/bin/env python3

from __future__ import annotations

import io
import os
import time
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

import matplotlib

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mplconfig_top_hits")
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import requests
import seaborn as sns


ROOT = Path("/Users/shishir_singh/Documents/Codex/2026-04-23/files-mentioned-by-the-user-gse220302")
RESULTS_DIR = ROOT / "results"
FIG_DIR = RESULTS_DIR / "figures"
RAW_DIR = RESULTS_DIR / "external_relevance_raw"

TOP_HITS_FILE = RESULTS_DIR / "top10_up_down_genes_by_section.csv"
HPA_URLS = [
    "https://www.proteinatlas.org/download/tsv/rna_tissue_hpa.tsv.zip",
    "https://www.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip",
    "https://v25.proteinatlas.org/download/tsv/rna_tissue_hpa.tsv.zip",
    "https://v24.proteinatlas.org/download/tsv/rna_tissue_hpa.tsv.zip",
    "https://v25.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip",
    "https://v24.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip",
]
PUBMED_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"

GI_TISSUES = {"small intestine", "colon", "stomach", "duodenum"}
PANEL_COLORS = {"lipid_metabolism": "#c4622d", "barrier_integrity": "#2a6f97"}


def load_top_hit_context() -> pd.DataFrame:
    top = pd.read_csv(TOP_HITS_FILE)
    grouped = (
        top.groupby("gene_symbol", as_index=False)
        .agg(
            gut_sections=("segment", lambda x: "; ".join(sorted(set(x)))),
            directions=("direction", lambda x: "; ".join(sorted(set(x)))),
            panels=("panel", lambda x: "; ".join(sorted(set(x)))),
            best_padj=("padj", "min"),
            max_abs_log2fc=("log2_fc", lambda x: float(pd.Series(x).abs().max())),
        )
        .rename(columns={"gene_symbol": "gene"})
    )
    return grouped


def fetch_hpa_consensus() -> pd.DataFrame:
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    zip_path = RAW_DIR / "hpa_tissue_rna.tsv.zip"
    if not zip_path.exists():
        last_error = None
        for url in HPA_URLS:
            try:
                r = requests.get(url, timeout=120)
                r.raise_for_status()
                zip_path.write_bytes(r.content)
                break
            except Exception as exc:  # pragma: no cover
                last_error = exc
        if not zip_path.exists():
            raise RuntimeError(f"Could not download HPA tissue RNA file: {last_error}")
    with zipfile.ZipFile(zip_path) as zf:
        inner = [n for n in zf.namelist() if n.endswith(".tsv")][0]
        with zf.open(inner) as handle:
            df = pd.read_csv(handle, sep="\t")
    return df


def summarize_hpa(context: pd.DataFrame, hpa: pd.DataFrame) -> pd.DataFrame:
    subset = hpa[hpa["Gene name"].isin(context["gene"])].copy()
    subset["Tissue"] = subset["Tissue"].str.lower()
    subset["nTPM"] = pd.to_numeric(subset["nTPM"], errors="coerce").fillna(0)

    rows = []
    for gene in context["gene"]:
        g = subset[subset["Gene name"] == gene]
        small_intestine = float(g.loc[g["Tissue"].isin(["small intestine", "duodenum"]), "nTPM"].max()) if not g.empty else 0.0
        duodenum = float(g.loc[g["Tissue"] == "duodenum", "nTPM"].max()) if not g.empty else 0.0
        colon = float(g.loc[g["Tissue"] == "colon", "nTPM"].max()) if not g.empty else 0.0
        stomach = float(g.loc[g["Tissue"] == "stomach", "nTPM"].max()) if not g.empty else 0.0
        gi_max = max(small_intestine, duodenum, colon, stomach)
        if not g.empty:
            ranked = g.sort_values("nTPM", ascending=False)
            top_tissue = ranked.iloc[0]["Tissue"]
            top_ntpm = float(ranked.iloc[0]["nTPM"])
            gi_rank = (
                ranked.assign(rank=range(1, len(ranked) + 1))
                .loc[ranked["Tissue"].isin(GI_TISSUES), "rank"]
                .min()
            )
            gi_rank = int(gi_rank) if pd.notna(gi_rank) else None
        else:
            top_tissue, top_ntpm, gi_rank = "", 0.0, None

        if gi_max >= 50 or (gi_rank is not None and gi_rank <= 3 and gi_max >= 10):
            hpa_support = "strong_gut_expression"
        elif gi_max >= 5 or (gi_rank is not None and gi_rank <= 10):
            hpa_support = "moderate_gut_expression"
        elif gi_max > 0:
            hpa_support = "low_gut_expression"
        else:
            hpa_support = "not_detected_in_gut"

        rows.append(
            {
                "gene": gene,
                "hpa_small_intestine_ntpm": small_intestine,
                "hpa_duodenum_ntpm": duodenum,
                "hpa_colon_ntpm": colon,
                "hpa_stomach_ntpm": stomach,
                "hpa_gut_max_ntpm": gi_max,
                "hpa_top_tissue": top_tissue,
                "hpa_top_tissue_ntpm": top_ntpm,
                "hpa_best_gut_rank": gi_rank,
                "hpa_support": hpa_support,
            }
        )
    return pd.DataFrame(rows)


def pubmed_count(query: str, session: requests.Session) -> int:
    params = {"db": "pubmed", "term": query, "rettype": "count", "retmode": "xml"}
    r = session.get(PUBMED_URL, params=params, timeout=60)
    r.raise_for_status()
    root = ET.fromstring(r.text)
    node = root.find(".//Count")
    return int(node.text) if node is not None else 0


def summarize_pubmed(context: pd.DataFrame) -> pd.DataFrame:
    session = requests.Session()
    rows = []
    for gene in context["gene"]:
        gut_query = (
            f'({gene}[Title/Abstract]) AND '
            f'((intestin*[Title/Abstract]) OR (duodenum[Title/Abstract]) OR '
            f'(jejunum[Title/Abstract]) OR (ileum[Title/Abstract]) OR (colon[Title/Abstract]) OR '
            f'(enterocyte[Title/Abstract]) OR (epitheli*[Title/Abstract]))'
        )
        func_query = (
            f'({gene}[Title/Abstract]) AND '
            f'((lipid[Title/Abstract]) OR ("fatty acid"[Title/Abstract]) OR (cholesterol[Title/Abstract]) OR '
            f'(barrier[Title/Abstract]) OR ("tight junction"[Title/Abstract]) OR (mucin[Title/Abstract]))'
        )
        combined_query = f"({gut_query}) AND ((lipid[Title/Abstract]) OR (barrier[Title/Abstract]) OR (cholesterol[Title/Abstract]) OR (epitheli*[Title/Abstract]))"

        gut_count = pubmed_count(gut_query, session)
        time.sleep(0.34)
        func_count = pubmed_count(func_query, session)
        time.sleep(0.34)
        combined_count = pubmed_count(combined_query, session)
        time.sleep(0.34)

        if combined_count >= 20 or (gut_count >= 30 and func_count >= 30):
            literature_support = "strong_literature"
        elif combined_count >= 5 or gut_count >= 10 or func_count >= 10:
            literature_support = "moderate_literature"
        elif combined_count > 0 or gut_count > 0 or func_count > 0:
            literature_support = "limited_literature"
        else:
            literature_support = "little_direct_literature"

        rows.append(
            {
                "gene": gene,
                "pubmed_gut_count": gut_count,
                "pubmed_function_count": func_count,
                "pubmed_combined_count": combined_count,
                "literature_support": literature_support,
            }
        )
    return pd.DataFrame(rows)


def combine_evidence(context: pd.DataFrame, hpa_summary: pd.DataFrame, pubmed_summary: pd.DataFrame) -> pd.DataFrame:
    df = context.merge(hpa_summary, on="gene", how="left").merge(pubmed_summary, on="gene", how="left")

    def score_row(row: pd.Series) -> tuple[int, str]:
        score = 0
        if row["hpa_support"] == "strong_gut_expression":
            score += 3
        elif row["hpa_support"] == "moderate_gut_expression":
            score += 2
        elif row["hpa_support"] == "low_gut_expression":
            score += 1

        if row["literature_support"] == "strong_literature":
            score += 3
        elif row["literature_support"] == "moderate_literature":
            score += 2
        elif row["literature_support"] == "limited_literature":
            score += 1

        if score >= 5:
            tier = "high_relevance"
        elif score >= 3:
            tier = "moderate_relevance"
        elif score >= 1:
            tier = "limited_relevance"
        else:
            tier = "low_relevance"
        return score, tier

    scores = df.apply(score_row, axis=1, result_type="expand")
    df["evidence_score"] = scores[0]
    df["overall_relevance"] = scores[1]
    return df.sort_values(["evidence_score", "best_padj", "max_abs_log2fc"], ascending=[False, True, False]).reset_index(drop=True)


def save_outputs(summary: pd.DataFrame) -> None:
    display = summary.copy()
    display["gut_sections"] = display["gut_sections"].str.replace("_", " ", regex=False)
    display["panels"] = display["panels"].str.replace("_", " ", regex=False)
    display["overall_relevance"] = display["overall_relevance"].str.replace("_", " ", regex=False).str.title()
    display["hpa_support"] = display["hpa_support"].str.replace("_", " ", regex=False).str.title()
    display["literature_support"] = display["literature_support"].str.replace("_", " ", regex=False).str.title()

    keep = display[
        [
            "gene",
            "gut_sections",
            "directions",
            "panels",
            "best_padj",
            "max_abs_log2fc",
            "hpa_small_intestine_ntpm",
            "hpa_colon_ntpm",
            "hpa_top_tissue",
            "hpa_support",
            "pubmed_gut_count",
            "pubmed_function_count",
            "pubmed_combined_count",
            "literature_support",
            "evidence_score",
            "overall_relevance",
        ]
    ]
    keep.to_csv(RESULTS_DIR / "top_hits_hpa_literature_relevance.csv", index=False)

    lines = []
    lines.append("# HPA + literature relevance of top gut RNA-seq hits")
    lines.append("")
    lines.append("| Gene | Gut sections | Direction | Panel | HPA small intestine nTPM | HPA colon nTPM | HPA support | PubMed combined count | Literature support | Overall relevance |")
    lines.append("|---|---|---|---|---:|---:|---|---:|---|---|")
    for _, row in keep.iterrows():
        lines.append(
            f"| {row['gene']} | {row['gut_sections']} | {row['directions']} | {row['panels']} | "
            f"{row['hpa_small_intestine_ntpm']:.1f} | {row['hpa_colon_ntpm']:.1f} | {row['hpa_support']} | "
            f"{int(row['pubmed_combined_count'])} | {row['literature_support']} | {row['overall_relevance']} |"
        )
    (RESULTS_DIR / "top_hits_hpa_literature_relevance.md").write_text("\n".join(lines))


def save_figure(summary: pd.DataFrame) -> None:
    plot = summary.copy()
    plot["panel_simple"] = plot["panels"].str.split("; ").str[0]
    plot["point_size"] = 40 + 10 * plot["pubmed_combined_count"].clip(upper=40)
    plot["overall_rank"] = range(len(plot), 0, -1)
    plot = plot.sort_values(["panel_simple", "overall_relevance", "evidence_score", "gene"], ascending=[True, False, False, True])

    plt.figure(figsize=(14, max(10, 0.25 * len(plot))))
    ax = plt.gca()
    colors = plot["panel_simple"].map(PANEL_COLORS)
    scatter = ax.scatter(
        plot["hpa_gut_max_ntpm"].clip(lower=0.1),
        plot["overall_rank"],
        s=plot["point_size"],
        c=colors,
        alpha=0.8,
        edgecolors="black",
        linewidths=0.4,
    )
    ax.set_xscale("log")
    ax.set_xlabel("Human Protein Atlas gut expression (max nTPM in small intestine / colon / stomach)")
    ax.set_ylabel("")
    ax.set_title("Relevance of top gut RNA-seq hits using Human Protein Atlas and published literature")
    ax.set_yticks(plot["overall_rank"])
    ax.set_yticklabels(plot["gene"] + " | " + plot["overall_relevance"].str.replace("_", " ", regex=False))
    ax.grid(axis="x", linestyle="--", alpha=0.3)

    for _, row in plot.iterrows():
        ax.text(
            row["hpa_gut_max_ntpm"].clip(lower=0.1) * 1.06,
            row["overall_rank"],
            f"PM:{int(row['pubmed_combined_count'])} | {row['gut_sections'].replace('_', ' ')}",
            va="center",
            fontsize=8,
        )

    legend_items = [
        plt.Line2D([0], [0], marker="o", color="w", label="Lipid metabolism", markerfacecolor=PANEL_COLORS["lipid_metabolism"], markersize=8, markeredgecolor="black"),
        plt.Line2D([0], [0], marker="o", color="w", label="Barrier integrity", markerfacecolor=PANEL_COLORS["barrier_integrity"], markersize=8, markeredgecolor="black"),
    ]
    ax.legend(handles=legend_items, frameon=False, loc="lower right")
    plt.tight_layout()
    plt.savefig(FIG_DIR / "top_hits_hpa_literature_relevance.png", dpi=220)
    plt.close()


def write_summary(summary: pd.DataFrame) -> None:
    high = summary[summary["overall_relevance"] == "high_relevance"].copy()
    moderate = summary[summary["overall_relevance"] == "moderate_relevance"].copy()

    lines = []
    lines.append("# Relevance analysis of top upregulated and downregulated genes")
    lines.append("")
    lines.append("- Sources used for all genes: Human Protein Atlas consensus tissue RNA and PubMed literature counts.")
    lines.append("- PubMed counts are query-based and intended as a relevance screen, not a formal systematic review.")
    lines.append("")
    lines.append("## Highest-confidence genes")
    lines.append("")
    for _, row in high.head(20).iterrows():
        lines.append(
            f"- {row['gene']}: {row['overall_relevance']} with HPA gut max {row['hpa_gut_max_ntpm']:.1f} nTPM "
            f"and PubMed combined count {int(row['pubmed_combined_count'])}; seen in {row['gut_sections'].replace('_', ' ')}."
        )
    lines.append("")
    lines.append("## Interpretation")
    lines.append("")
    lines.append("- Genes with both strong gut expression in HPA and repeated literature support are the most compelling translational candidates.")
    lines.append("- In practice, many lipid genes rank highly because they are strongly expressed in human intestine and repeatedly studied in intestinal lipid handling.")
    lines.append("- Barrier genes vary more: structural epithelial genes often show strong gut expression, while antimicrobial or mucus-related genes can have uneven HPA support because of cell-type specificity or naming differences between mouse and human.")
    lines.append("")
    (RESULTS_DIR / "top_hits_hpa_literature_relevance_summary.md").write_text("\n".join(lines))


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    context = load_top_hit_context()
    hpa = fetch_hpa_consensus()
    hpa_summary = summarize_hpa(context, hpa)
    pubmed_summary = summarize_pubmed(context)
    summary = combine_evidence(context, hpa_summary, pubmed_summary)
    save_outputs(summary)
    save_figure(summary)
    write_summary(summary)


if __name__ == "__main__":
    main()
