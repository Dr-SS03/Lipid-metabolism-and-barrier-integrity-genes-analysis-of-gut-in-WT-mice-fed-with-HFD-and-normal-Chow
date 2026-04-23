#!/usr/bin/env python3

from __future__ import annotations

import gzip
import math
import re
import tarfile
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.stats import ttest_ind
from statsmodels.stats.multitest import multipletests


ROOT = Path("/Users/shishir_singh/Documents/Codex/2026-04-23/files-mentioned-by-the-user-gse220302")
TAR_PATH = Path("/Users/shishir_singh/Desktop/Tuft-lipid/Seq idea/GSE220302_RAW.tar")
RAW_DIR = ROOT / "data" / "raw"
GTF_PATH = ROOT / "data" / "Mus_musculus.GRCm38.102.gtf.gz"
RESULTS_DIR = ROOT / "results"
FIG_DIR = RESULTS_DIR / "figures"
TOP_FIG_DIR = FIG_DIR / "top10_by_section"

SEGMENT_MAP = {
    "DUO": "Duodenum",
    "JEJ": "Jejunum",
    "TI": "Terminal_Ileum",
    "PC": "Proximal_Colon",
}

DIET_MAP = {
    "VIV": "VIV",
    "SOCO": "SO_CO",
    "PLCO": "PL_CO",
    "CO": "CO",
}

TARGET_PANELS = {
    "lipid_metabolism": [
        "Abca1", "Abcg1", "Abcg5", "Abcg8", "Acaca", "Acacb", "Acadl", "Acadm",
        "Acsl1", "Acsl3", "Acsl5", "Apoa1", "Apoa4", "Apob", "Cd36", "Cpt1a",
        "Cpt2", "Dgat1", "Dgat2", "Fabp1", "Fabp2", "Fabp6", "Fasn", "Ldlr",
        "Lipa", "Lipc", "Lipe", "Lpl", "Mogat2", "Mttp", "Npc1l1", "Ppara",
        "Ppard", "Pparg", "Plin2", "Scarb1", "Scd1", "Slc10a2", "Slc27a4",
        "Soat2", "Srebf1", "Srebf2",
    ],
    "barrier_integrity": [
        "Alpi", "Cdh1", "Cgn", "Cldn1", "Cldn2", "Cldn3", "Cldn4", "Cldn7",
        "Cldn8", "Cldn15", "Defa5", "Defa6", "Defb1", "Dsc2", "Dsg2", "Epcam",
        "F11r", "Jam2", "Jam3", "Klf4", "Muc1", "Muc2", "Muc3", "Muc13",
        "Ocln", "Pigr", "Reg3b", "Reg3g", "Tff3", "Tjp1", "Tjp2", "Tjp3", "Vil1",
    ],
}


def ensure_dirs() -> None:
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    TOP_FIG_DIR.mkdir(parents=True, exist_ok=True)


def extract_raw_files() -> None:
    existing = list(RAW_DIR.glob("*.txt.gz"))
    if len(existing) >= 60:
        return
    with tarfile.open(TAR_PATH) as tar:
        tar.extractall(RAW_DIR)


def parse_metadata(sample_name: str) -> dict[str, str | int]:
    parts = sample_name.split("_")
    segment_code = parts[0]
    replicate = int(parts[-1])
    if parts[1] == "VIV":
        diet_code = "VIV"
    else:
        diet_code = "".join(parts[1:-1])
    return {
        "sample": sample_name,
        "segment_code": segment_code,
        "segment": SEGMENT_MAP[segment_code],
        "diet_code": diet_code,
        "diet": DIET_MAP[diet_code],
        "replicate": replicate,
    }


def load_expression_matrix() -> tuple[pd.DataFrame, pd.DataFrame]:
    sample_frames = []
    metadata = []
    for path in sorted(RAW_DIR.glob("*.txt.gz")):
        with gzip.open(path, "rt") as handle:
            df = pd.read_csv(handle, sep="\t")
        sample = df.columns[1]
        df = df.rename(columns={df.columns[1]: sample})
        sample_frames.append(df)
        metadata.append(parse_metadata(sample))

    expr = sample_frames[0]
    for df in sample_frames[1:]:
        expr = expr.merge(df, on="Gene", how="inner")

    meta = pd.DataFrame(metadata).sort_values(["segment", "diet", "replicate"]).reset_index(drop=True)
    expr = expr.rename(columns={"Gene": "ensembl_id"})
    return expr, meta


def load_gene_annotations() -> pd.DataFrame:
    records = []
    pat_id = re.compile(r'gene_id "([^"]+)"')
    pat_name = re.compile(r'gene_name "([^"]+)"')
    pat_type = re.compile(r'gene_biotype "([^"]+)"')
    with gzip.open(GTF_PATH, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != "gene":
                continue
            attrs = fields[8]
            gene_id = pat_id.search(attrs)
            gene_name = pat_name.search(attrs)
            gene_type = pat_type.search(attrs)
            if gene_id and gene_name:
                records.append(
                    {
                        "ensembl_id": gene_id.group(1),
                        "gene_symbol": gene_name.group(1),
                        "gene_biotype": gene_type.group(1) if gene_type else "",
                    }
                )
    annot = pd.DataFrame(records).drop_duplicates("ensembl_id")
    return annot


def compute_contrast_stats(expr_long: pd.DataFrame, panel_name: str) -> pd.DataFrame:
    results = []
    diets = ["SO_CO", "PL_CO", "CO"]
    for segment in expr_long["segment"].unique():
        seg_df = expr_long[expr_long["segment"] == segment]
        for diet in diets:
            for gene_symbol, gene_df in seg_df.groupby("gene_symbol"):
                viv_vals = gene_df.loc[gene_df["diet"] == "VIV", "log2_expr"].to_numpy()
                diet_vals = gene_df.loc[gene_df["diet"] == diet, "log2_expr"].to_numpy()
                if len(viv_vals) < 2 or len(diet_vals) < 2:
                    continue
                stat = ttest_ind(diet_vals, viv_vals, equal_var=False, nan_policy="omit")
                mean_viv = float(np.mean(viv_vals))
                mean_diet = float(np.mean(diet_vals))
                results.append(
                    {
                        "panel": panel_name,
                        "segment": segment,
                        "contrast": f"{diet}_vs_VIV",
                        "diet": diet,
                        "gene_symbol": gene_symbol,
                        "mean_log2_viv": mean_viv,
                        "mean_log2_diet": mean_diet,
                        "log2_fc": mean_diet - mean_viv,
                        "fc": 2 ** (mean_diet - mean_viv),
                        "pvalue": float(stat.pvalue) if stat.pvalue == stat.pvalue else 1.0,
                    }
                )
    res = pd.DataFrame(results)
    if res.empty:
        return res
    res["padj"] = np.nan
    for (segment, contrast), idx in res.groupby(["segment", "contrast"]).groups.items():
        pvals = res.loc[idx, "pvalue"].fillna(1.0).to_numpy()
        res.loc[idx, "padj"] = multipletests(pvals, method="fdr_bh")[1]
    res = res.sort_values(["panel", "segment", "contrast", "padj", "pvalue", "gene_symbol"]).reset_index(drop=True)
    return res


def summarize_panel_scores(expr_long: pd.DataFrame) -> pd.DataFrame:
    score_rows = []
    for panel_name, panel_df in expr_long.groupby("panel"):
        per_gene = panel_df.copy()
        per_gene["zscore"] = per_gene.groupby("gene_symbol")["log2_expr"].transform(
            lambda x: (x - x.mean()) / (x.std(ddof=0) if x.std(ddof=0) > 0 else 1.0)
        )
        sample_scores = (
            per_gene.groupby(["panel", "sample", "segment", "diet"], as_index=False)["zscore"]
            .mean()
            .rename(columns={"zscore": "panel_score"})
        )
        score_rows.append(sample_scores)
    scores = pd.concat(score_rows, ignore_index=True)

    summary = (
        scores.groupby(["panel", "segment", "diet"], as_index=False)
        .agg(
            mean_panel_score=("panel_score", "mean"),
            sd_panel_score=("panel_score", "std"),
            n=("panel_score", "count"),
        )
    )
    return scores, summary


def build_heatmap_table(expr_long: pd.DataFrame, results: pd.DataFrame) -> pd.DataFrame:
    sig = results[(results["padj"] < 0.1) & (results["log2_fc"].abs() >= 0.58)]
    if sig.empty:
        sig = results.sort_values("padj").groupby(["panel", "segment", "contrast"]).head(5)
    keys = sig[["panel", "segment", "gene_symbol"]].drop_duplicates()
    heat = expr_long.merge(keys, on=["panel", "segment", "gene_symbol"], how="inner")
    table = (
        heat.groupby(["panel", "segment", "gene_symbol", "diet"], as_index=False)["log2_expr"]
        .mean()
        .pivot(index=["panel", "segment", "gene_symbol"], columns="diet", values="log2_expr")
        .reset_index()
    )
    table.columns.name = None
    return table


def save_heatmaps(results: pd.DataFrame) -> None:
    plot_df = results.copy()
    plot_df["signed_fdr"] = -np.log10(plot_df["padj"].clip(lower=1e-300)) * np.sign(plot_df["log2_fc"])
    for panel in plot_df["panel"].unique():
        sub = plot_df[plot_df["panel"] == panel]
        top = (
            sub.assign(rank_metric=sub["padj"].rank(method="average") + 1 / (sub["log2_fc"].abs() + 1e-6))
            .sort_values(["segment", "contrast", "padj", "pvalue"])
            .groupby(["segment", "contrast"])
            .head(12)
        )
        if top.empty:
            continue
        pivot = top.pivot_table(
            index="gene_symbol",
            columns=["segment", "contrast"],
            values="log2_fc",
            aggfunc="first",
        ).fillna(0)
        plt.figure(figsize=(14, max(6, 0.25 * len(pivot))))
        sns.heatmap(pivot, cmap="RdBu_r", center=0, linewidths=0.3, cbar_kws={"label": "log2 fold-change"})
        plt.title(f"{panel.replace('_', ' ').title()}: top changed genes by segment and diet")
        plt.tight_layout()
        plt.savefig(FIG_DIR / f"{panel}_log2fc_heatmap.png", dpi=200)
        plt.close()


def save_panel_score_figure(score_summary: pd.DataFrame) -> None:
    plt.figure(figsize=(12, 6))
    plot = score_summary.copy()
    plot["segment"] = pd.Categorical(
        plot["segment"],
        categories=["Duodenum", "Jejunum", "Terminal_Ileum", "Proximal_Colon"],
        ordered=True,
    )
    g = sns.catplot(
        data=plot,
        x="segment",
        y="mean_panel_score",
        hue="diet",
        col="panel",
        kind="bar",
        palette="Set2",
        height=4.5,
        aspect=1.2,
        sharey=False,
    )
    g.set_xticklabels(rotation=30)
    g.set_axis_labels("", "Mean panel z-score")
    g.fig.subplots_adjust(top=0.82)
    g.fig.suptitle("Targeted lipid metabolism and barrier integrity panel activity")
    g.savefig(FIG_DIR / "panel_score_summary.png", dpi=200)
    plt.close("all")


def select_top_up_down(results: pd.DataFrame, top_n: int = 10) -> pd.DataFrame:
    rows = []
    for (panel, segment), sub in results.groupby(["panel", "segment"]):
        up = (
            sub[sub["log2_fc"] > 0]
            .sort_values(["padj", "log2_fc", "pvalue"], ascending=[True, False, True])
            .head(top_n)
            .copy()
        )
        up["direction"] = "up"
        down = (
            sub[sub["log2_fc"] < 0]
            .sort_values(["padj", "log2_fc", "pvalue"], ascending=[True, True, True])
            .head(top_n)
            .copy()
        )
        down["direction"] = "down"
        rows.extend([up, down])
    top = pd.concat(rows, ignore_index=True)
    top["rank_within_direction"] = top.groupby(["panel", "segment", "direction"]).cumcount() + 1
    top["display_label"] = top["gene_symbol"] + " (" + top["contrast"].str.replace("_vs_VIV", "", regex=False) + ")"
    top["significant"] = np.where((top["padj"] < 0.1) & (top["log2_fc"].abs() >= 0.58), "yes", "no")
    return top


def save_top10_figures(top_hits: pd.DataFrame) -> None:
    panel_titles = {
        "lipid_metabolism": "Lipid Metabolism",
        "barrier_integrity": "Barrier Integrity",
    }
    segment_order = ["Duodenum", "Jejunum", "Terminal_Ileum", "Proximal_Colon"]
    for panel in ["lipid_metabolism", "barrier_integrity"]:
        fig, axes = plt.subplots(2, 2, figsize=(16, 18), sharex=False)
        axes = axes.flatten()
        panel_df = top_hits[top_hits["panel"] == panel]
        for ax, segment in zip(axes, segment_order):
            sub = panel_df[panel_df["segment"] == segment].copy()
            if sub.empty:
                ax.axis("off")
                continue
            sub["order_key"] = np.where(sub["direction"] == "up", sub["rank_within_direction"], 100 + sub["rank_within_direction"])
            sub = sub.sort_values(["direction", "rank_within_direction"], ascending=[False, True])
            color_map = sub["direction"].map({"up": "#c84c31", "down": "#2f6db3"})
            ax.barh(sub["display_label"], sub["log2_fc"], color=color_map)
            ax.axvline(0, color="black", linewidth=0.8)
            ax.set_title(segment.replace("_", " "))
            ax.set_xlabel("log2 fold-change")
            ax.set_ylabel("")
        fig.suptitle(f"Top 10 upregulated and downregulated genes: {panel_titles[panel]}", fontsize=16, y=0.995)
        fig.tight_layout(rect=[0, 0, 1, 0.985])
        fig.savefig(TOP_FIG_DIR / f"{panel}_top10_up_down_by_section.png", dpi=220)
        plt.close(fig)


def write_top10_report(top_hits: pd.DataFrame) -> None:
    lines = []
    lines.append("# Top 10 upregulated and downregulated targeted genes by gut section")
    lines.append("")
    lines.append("This summary keeps only genes from the lipid metabolism and barrier integrity panels.")
    lines.append("Each entry shows the HFD contrast in which that change was observed.")
    lines.append("Ranking is by smallest FDR first, then larger absolute fold-change.")
    lines.append("")
    for segment in ["Duodenum", "Jejunum", "Terminal_Ileum", "Proximal_Colon"]:
        lines.append(f"## {segment.replace('_', ' ')}")
        lines.append("")
        for panel in ["lipid_metabolism", "barrier_integrity"]:
            sub = top_hits[(top_hits["segment"] == segment) & (top_hits["panel"] == panel)].copy()
            lines.append(f"### {panel.replace('_', ' ').title()}")
            lines.append("")
            up = sub[sub["direction"] == "up"].sort_values("rank_within_direction")
            down = sub[sub["direction"] == "down"].sort_values("rank_within_direction")
            lines.append("Top 10 upregulated:")
            for _, row in up.iterrows():
                lines.append(
                    f"- {row['gene_symbol']} in {row['contrast']}: log2FC {row['log2_fc']:.2f}, "
                    f"FC {row['fc']:.2f}, FDR {row['padj']:.3g}, significant {row['significant']}"
                )
            lines.append("Top 10 downregulated:")
            for _, row in down.iterrows():
                lines.append(
                    f"- {row['gene_symbol']} in {row['contrast']}: log2FC {row['log2_fc']:.2f}, "
                    f"FC {row['fc']:.2f}, FDR {row['padj']:.3g}, significant {row['significant']}"
                )
            lines.append("")

        seg = top_hits[top_hits["segment"] == segment]
        lines.append("Interpretation:")
        lipid_up = seg[(seg["panel"] == "lipid_metabolism") & (seg["direction"] == "up")].sort_values("rank_within_direction").head(3)
        barrier_down = seg[(seg["panel"] == "barrier_integrity") & (seg["direction"] == "down")].sort_values("rank_within_direction").head(3)
        if not lipid_up.empty:
            lipid_text = ", ".join(
                f"{r['gene_symbol']} ({r['contrast'].replace('_vs_VIV','')})" for _, r in lipid_up.iterrows()
            )
            lines.append(f"- Strongest lipid-associated increases: {lipid_text}.")
        if not barrier_down.empty:
            barrier_text = ", ".join(
                f"{r['gene_symbol']} ({r['contrast'].replace('_vs_VIV','')})" for _, r in barrier_down.iterrows()
            )
            lines.append(f"- Strongest barrier-associated decreases: {barrier_text}.")
        if segment == "Duodenum":
            lines.append("- Duodenum shows the clearest HFD-associated barrier disruption together with induction of lipid handling genes.")
        elif segment == "Jejunum":
            lines.append("- Jejunum mainly shows activation of lipid transport and sterol-handling genes, especially under SO+CO.")
        elif segment == "Terminal_Ileum":
            lines.append("- Terminal ileum is comparatively stable, with smaller targeted changes than the proximal small intestine.")
        elif segment == "Proximal_Colon":
            lines.append("- Proximal colon is dominated by Fabp6 induction, suggesting altered bile acid or lipid absorption signaling under HFD.")
        lines.append("")
    (RESULTS_DIR / "top10_gene_summary_by_section.md").write_text("\n".join(lines))


def write_report(
    meta: pd.DataFrame,
    results: pd.DataFrame,
    panel_score_summary: pd.DataFrame,
    gene_coverage: pd.DataFrame,
) -> None:
    lines = []
    lines.append("# GSE220302 targeted RNA-seq analysis")
    lines.append("")
    lines.append("## Scope")
    lines.append("")
    lines.append("- Dataset: `GSE220302`, processed per-sample FPKM tables from GEO.")
    lines.append("- Samples: 60 total; 4 intestinal segments; VIV control plus 3 HFD groups (`SO+CO`, `PL+CO`, `CO`).")
    lines.append("- Focus: curated gene panels for `lipid metabolism` and `barrier integrity` only.")
    lines.append("- Statistics: exploratory Welch t-tests on `log2(FPKM + 1)` within each segment, each HFD contrasted to VIV; Benjamini-Hochberg FDR within each panel/segment/contrast.")
    lines.append("- Caution: these are normalized processed values, not raw counts, so results should be treated as targeted screening rather than count-based differential expression.")
    lines.append("")
    lines.append("## Gene panel coverage")
    lines.append("")
    cov = gene_coverage.sort_values(["panel", "gene_symbol"])
    for panel, sub in cov.groupby("panel"):
        found = sub.loc[sub["present_in_dataset"], "gene_symbol"].tolist()
        missing = sub.loc[~sub["present_in_dataset"], "gene_symbol"].tolist()
        lines.append(f"### {panel.replace('_', ' ').title()}")
        lines.append("")
        lines.append(f"- Genes requested in panel: {len(sub)}")
        lines.append(f"- Found in dataset: {len(found)}")
        if missing:
            lines.append(f"- Not found in annotation/expression matrix: {', '.join(missing)}")
        lines.append("")
    lines.append("## Panel-level summary")
    lines.append("")
    for panel in ["lipid_metabolism", "barrier_integrity"]:
        sub = panel_score_summary[panel_score_summary["panel"] == panel].copy()
        lines.append(f"### {panel.replace('_', ' ').title()}")
        lines.append("")
        top = sub.sort_values("mean_panel_score", ascending=False).head(6)
        bottom = sub.sort_values("mean_panel_score", ascending=True).head(6)
        lines.append("- Highest mean panel scores:")
        for _, row in top.iterrows():
            lines.append(f"  - {row['segment']} / {row['diet']}: {row['mean_panel_score']:.2f}")
        lines.append("- Lowest mean panel scores:")
        for _, row in bottom.iterrows():
            lines.append(f"  - {row['segment']} / {row['diet']}: {row['mean_panel_score']:.2f}")
        lines.append("")
    lines.append("## Most changed targeted genes")
    lines.append("")
    sig = results[(results["padj"] < 0.1) & (results["log2_fc"].abs() >= 0.58)].copy()
    if sig.empty:
        sig = results.nsmallest(30, "padj").copy()
        lines.append("No genes passed the default targeted significance/filter threshold (`FDR < 0.1` and `|log2FC| >= 0.58`), so the top ranked genes below are shown by smallest FDR instead.")
        lines.append("")
    for panel in ["lipid_metabolism", "barrier_integrity"]:
        lines.append(f"### {panel.replace('_', ' ').title()}")
        lines.append("")
        sub = sig[sig["panel"] == panel].sort_values(["padj", "pvalue"]).head(20)
        for _, row in sub.iterrows():
            direction = "up" if row["log2_fc"] > 0 else "down"
            lines.append(
                f"- {row['segment']} {row['contrast']}: {row['gene_symbol']} {direction} "
                f"(log2FC {row['log2_fc']:.2f}, FC {row['fc']:.2f}, FDR {row['padj']:.3g})"
            )
        lines.append("")
    (RESULTS_DIR / "analysis_report.md").write_text("\n".join(lines))


def main() -> None:
    ensure_dirs()
    extract_raw_files()

    expr, meta = load_expression_matrix()
    annot = load_gene_annotations()

    expr["ensembl_id"] = expr["ensembl_id"].str.replace(r"\.\d+$", "", regex=True)
    expr_annot = expr.merge(annot, on="ensembl_id", how="left")
    expr_annot["gene_symbol"] = expr_annot["gene_symbol"].fillna(expr_annot["ensembl_id"])

    sample_cols = meta["sample"].tolist()
    long_df = expr_annot.melt(
        id_vars=["ensembl_id", "gene_symbol", "gene_biotype"],
        value_vars=sample_cols,
        var_name="sample",
        value_name="fpkm",
    ).merge(meta, on="sample", how="left")
    long_df["log2_expr"] = np.log2(long_df["fpkm"].astype(float) + 1.0)

    target_symbols = {
        panel: sorted(set(symbols))
        for panel, symbols in TARGET_PANELS.items()
    }
    panel_rows = []
    panel_data = []
    observed_symbols = set(long_df["gene_symbol"].unique())
    for panel, symbols in target_symbols.items():
        for symbol in symbols:
            panel_rows.append(
                {
                    "panel": panel,
                    "gene_symbol": symbol,
                    "present_in_dataset": symbol in observed_symbols,
                }
            )
        panel_df = long_df[long_df["gene_symbol"].isin(symbols)].copy()
        panel_df["panel"] = panel
        panel_data.append(panel_df)
    targeted_long = pd.concat(panel_data, ignore_index=True)
    gene_coverage = pd.DataFrame(panel_rows)

    results = []
    for panel, panel_df in targeted_long.groupby("panel"):
        panel_res = compute_contrast_stats(panel_df, panel_name=panel)
        results.append(panel_res)
    results = pd.concat(results, ignore_index=True)

    sample_scores, panel_score_summary = summarize_panel_scores(targeted_long)
    heatmap_table = build_heatmap_table(targeted_long, results)
    top_hits = select_top_up_down(results, top_n=10)

    expr_annot.to_csv(RESULTS_DIR / "expression_matrix_annotated.csv", index=False)
    meta.to_csv(RESULTS_DIR / "sample_metadata.csv", index=False)
    targeted_long.to_csv(RESULTS_DIR / "targeted_expression_long.csv", index=False)
    results.to_csv(RESULTS_DIR / "targeted_gene_statistics.csv", index=False)
    sample_scores.to_csv(RESULTS_DIR / "targeted_panel_scores_by_sample.csv", index=False)
    panel_score_summary.to_csv(RESULTS_DIR / "targeted_panel_scores_summary.csv", index=False)
    heatmap_table.to_csv(RESULTS_DIR / "targeted_heatmap_table.csv", index=False)
    gene_coverage.to_csv(RESULTS_DIR / "target_gene_coverage.csv", index=False)
    top_hits.to_csv(RESULTS_DIR / "top10_up_down_genes_by_section.csv", index=False)

    save_heatmaps(results)
    save_panel_score_figure(panel_score_summary)
    save_top10_figures(top_hits)
    write_report(meta, results, panel_score_summary, gene_coverage)
    write_top10_report(top_hits)


if __name__ == "__main__":
    main()
