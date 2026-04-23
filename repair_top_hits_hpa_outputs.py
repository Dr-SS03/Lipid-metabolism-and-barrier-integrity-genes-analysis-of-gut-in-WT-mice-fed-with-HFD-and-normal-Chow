#!/usr/bin/env python3

from __future__ import annotations

import os
import zipfile
from pathlib import Path

import matplotlib

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mplconfig_top_hits")
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd


ROOT = Path("/Users/shishir_singh/Documents/Codex/2026-04-23/files-mentioned-by-the-user-gse220302")
RESULTS_DIR = ROOT / "results"
FIG_DIR = RESULTS_DIR / "figures"
RAW_HPA_ZIP = RESULTS_DIR / "external_relevance_raw" / "hpa_tissue_rna.tsv.zip"
TOP_HITS_FILE = RESULTS_DIR / "top10_up_down_genes_by_section.csv"
EXISTING_FILE = RESULTS_DIR / "top_hits_hpa_literature_relevance.csv"

GI_TISSUES = {"small intestine", "duodenum", "colon", "stomach"}
PANEL_COLORS = {"lipid metabolism": "#c4622d", "barrier integrity": "#2a6f97"}


def load_hpa() -> pd.DataFrame:
    with zipfile.ZipFile(RAW_HPA_ZIP) as zf:
        with zf.open(zf.namelist()[0]) as handle:
            hpa = pd.read_csv(handle, sep="\t")
    hpa["gene_key"] = hpa["Gene name"].str.upper()
    hpa["tissue_key"] = hpa["Tissue"].str.lower()
    hpa["nTPM"] = pd.to_numeric(hpa["nTPM"], errors="coerce").fillna(0)
    return hpa


def recompute_hpa(existing: pd.DataFrame, hpa: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for gene in existing["gene"]:
        g = hpa[hpa["gene_key"] == gene.upper()]
        small_intestine = float(g.loc[g["tissue_key"].isin(["small intestine", "duodenum"]), "nTPM"].max()) if not g.empty else 0.0
        colon = float(g.loc[g["tissue_key"] == "colon", "nTPM"].max()) if not g.empty else 0.0
        stomach = float(g.loc[g["tissue_key"] == "stomach", "nTPM"].max()) if not g.empty else 0.0
        gi_max = max(small_intestine, colon, stomach)
        if not g.empty:
            ranked = g.sort_values("nTPM", ascending=False).reset_index(drop=True)
            top_tissue = str(ranked.loc[0, "Tissue"])
            top_ntpm = float(ranked.loc[0, "nTPM"])
            gut = ranked[ranked["tissue_key"].isin(GI_TISSUES)].copy()
            gi_rank = int(gut.index.min() + 1) if not gut.empty else None
        else:
            top_tissue, top_ntpm, gi_rank = "", 0.0, None

        if gi_max >= 50 or (gi_rank is not None and gi_rank <= 3 and gi_max >= 10):
            hpa_support = "Strong Gut Expression"
        elif gi_max >= 5 or (gi_rank is not None and gi_rank <= 10):
            hpa_support = "Moderate Gut Expression"
        elif gi_max > 0:
            hpa_support = "Low Gut Expression"
        else:
            hpa_support = "Not Detected In Gut"

        rows.append(
            {
                "gene": gene,
                "hpa_small_intestine_ntpm": small_intestine,
                "hpa_colon_ntpm": colon,
                "hpa_stomach_ntpm": stomach,
                "hpa_gut_max_ntpm": gi_max,
                "hpa_top_tissue": top_tissue,
                "hpa_top_tissue_ntpm": top_ntpm,
                "hpa_best_gut_rank": gi_rank,
                "hpa_support": hpa_support,
            }
        )
    return existing.drop(columns=[c for c in existing.columns if c.startswith("hpa_")] + ["hpa_support"], errors="ignore").merge(pd.DataFrame(rows), on="gene", how="left")


def recompute_relevance(df: pd.DataFrame) -> pd.DataFrame:
    def score(row: pd.Series) -> tuple[int, str]:
        value = 0
        if row["hpa_support"] == "Strong Gut Expression":
            value += 3
        elif row["hpa_support"] == "Moderate Gut Expression":
            value += 2
        elif row["hpa_support"] == "Low Gut Expression":
            value += 1

        lit = row["literature_support"]
        if lit == "Strong Literature":
            value += 3
        elif lit == "Moderate Literature":
            value += 2
        elif lit == "Limited Literature":
            value += 1

        if value >= 5:
            tier = "High Relevance"
        elif value >= 3:
            tier = "Moderate Relevance"
        elif value >= 1:
            tier = "Limited Relevance"
        else:
            tier = "Low Relevance"
        return value, tier

    out = df.copy()
    out[["evidence_score", "overall_relevance"]] = out.apply(score, axis=1, result_type="expand")
    return out.sort_values(["evidence_score", "best_padj", "max_abs_log2fc"], ascending=[False, True, False]).reset_index(drop=True)


def save_markdown(df: pd.DataFrame) -> None:
    lines = []
    lines.append("# HPA + literature relevance of top gut RNA-seq hits")
    lines.append("")
    lines.append("| Gene | Gut sections | Direction | Panel | HPA small intestine/duodenum nTPM | HPA colon nTPM | HPA support | PubMed combined count | Literature support | Overall relevance |")
    lines.append("|---|---|---|---|---:|---:|---|---:|---|---|")
    for _, row in df.iterrows():
        lines.append(
            f"| {row['gene']} | {row['gut_sections']} | {row['directions']} | {row['panels']} | "
            f"{row['hpa_small_intestine_ntpm']:.1f} | {row['hpa_colon_ntpm']:.1f} | {row['hpa_support']} | "
            f"{int(row['pubmed_combined_count'])} | {row['literature_support']} | {row['overall_relevance']} |"
        )
    (RESULTS_DIR / "top_hits_hpa_literature_relevance.md").write_text("\n".join(lines))


def save_summary(df: pd.DataFrame) -> None:
    lines = []
    lines.append("# Relevance analysis of top upregulated and downregulated genes")
    lines.append("")
    top = df.head(20)
    for _, row in top.iterrows():
        lines.append(
            f"- {row['gene']}: {row['overall_relevance']} with HPA gut max {row['hpa_gut_max_ntpm']:.1f} nTPM "
            f"and PubMed combined count {int(row['pubmed_combined_count'])}; found in {row['gut_sections']}."
        )
    (RESULTS_DIR / "top_hits_hpa_literature_relevance_summary.md").write_text("\n".join(lines))


def save_figure(df: pd.DataFrame) -> None:
    plot = df.copy()
    plot["panel_simple"] = plot["panels"].str.split("; ").str[0]
    plot["label"] = plot["gene"] + " | " + plot["overall_relevance"]
    plot["point_size"] = 40 + 10 * plot["pubmed_combined_count"].clip(upper=40)
    plot = plot.sort_values(["evidence_score", "best_padj", "gene"], ascending=[False, True, True]).reset_index(drop=True)
    plot["y"] = list(range(len(plot), 0, -1))

    plt.figure(figsize=(14, max(10, 0.24 * len(plot))))
    ax = plt.gca()
    ax.scatter(
        plot["hpa_gut_max_ntpm"].apply(lambda x: max(float(x), 0.1)),
        plot["y"],
        s=plot["point_size"],
        c=plot["panel_simple"].map(PANEL_COLORS),
        edgecolors="black",
        linewidths=0.4,
        alpha=0.8,
    )
    ax.set_xscale("log")
    ax.set_xlabel("Human Protein Atlas gut expression (max nTPM)")
    ax.set_yticks(plot["y"])
    ax.set_yticklabels(plot["label"])
    ax.set_ylabel("")
    ax.set_title("Top gut RNA-seq hits ranked by Human Protein Atlas + literature relevance")
    ax.grid(axis="x", linestyle="--", alpha=0.3)

    for _, row in plot.iterrows():
        ax.text(max(float(row["hpa_gut_max_ntpm"]), 0.1) * 1.05, row["y"], f"PM:{int(row['pubmed_combined_count'])}", va="center", fontsize=8)

    handles = [
        plt.Line2D([0], [0], marker="o", color="w", label="Lipid metabolism", markerfacecolor=PANEL_COLORS["lipid metabolism"], markeredgecolor="black", markersize=8),
        plt.Line2D([0], [0], marker="o", color="w", label="Barrier integrity", markerfacecolor=PANEL_COLORS["barrier integrity"], markeredgecolor="black", markersize=8),
    ]
    ax.legend(handles=handles, frameon=False, loc="lower right")
    plt.tight_layout()
    plt.savefig(FIG_DIR / "top_hits_hpa_literature_relevance.png", dpi=220)
    plt.close()


def main() -> None:
    existing = pd.read_csv(EXISTING_FILE)
    hpa = load_hpa()
    repaired = recompute_hpa(existing, hpa)
    repaired = recompute_relevance(repaired)
    repaired.to_csv(EXISTING_FILE, index=False)
    save_markdown(repaired)
    save_summary(repaired)
    save_figure(repaired)


if __name__ == "__main__":
    main()
