#!/usr/bin/env python3

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns


ROOT = Path("/Users/shishir_singh/Documents/Codex/2026-04-23/files-mentioned-by-the-user-gse220302")
RESULTS_DIR = ROOT / "results"
RAW_GWAS_DIR = RESULTS_DIR / "gwas_catalog_raw"

GENE_CONTEXT = {
    "FABP1": {"section": "Duodenum / Jejunum", "direction": "up", "panel": "lipid_metabolism"},
    "PLIN2": {"section": "Duodenum", "direction": "up", "panel": "lipid_metabolism"},
    "CPT1A": {"section": "Duodenum", "direction": "up", "panel": "lipid_metabolism"},
    "SCD1": {"section": "Duodenum", "direction": "up", "panel": "lipid_metabolism"},
    "MTTP": {"section": "Duodenum", "direction": "up", "panel": "lipid_metabolism"},
    "ABCG5": {"section": "Jejunum", "direction": "up", "panel": "lipid_metabolism"},
    "ABCG8": {"section": "Jejunum", "direction": "up", "panel": "lipid_metabolism"},
    "DGAT2": {"section": "Jejunum", "direction": "up", "panel": "lipid_metabolism"},
    "APOA4": {"section": "Jejunum", "direction": "up", "panel": "lipid_metabolism"},
    "SREBF1": {"section": "Jejunum", "direction": "up", "panel": "lipid_metabolism"},
    "FABP6": {"section": "Proximal_Colon", "direction": "up", "panel": "lipid_metabolism"},
    "ALPI": {"section": "Jejunum", "direction": "up", "panel": "barrier_integrity"},
    "KLF4": {"section": "Duodenum", "direction": "down", "panel": "barrier_integrity"},
    "CLDN4": {"section": "Duodenum", "direction": "down", "panel": "barrier_integrity"},
    "MUC13": {"section": "Duodenum", "direction": "down", "panel": "barrier_integrity"},
    "DEFA5": {"section": "Jejunum", "direction": "down", "panel": "barrier_integrity"},
}


def trait_category(trait: str) -> str:
    t = trait.lower()
    if any(
        key in t
        for key in [
            "cholesterol", "triglyceride", "vldl", "ldl", "hdl", "lipid", "fatty acid",
            "phospholipid", "phosphatidylcholine", "sphingomyelin", "chylomicron",
            "steatotic liver disease", "bilirubin", "alanine aminotransferase",
            "degree of unsaturation",
        ]
    ):
        return "lipid_metabolic"
    if any(key in t for key in ["gut", "microbiome", "intestinal", "crohn", "colitis", "inflammatory bowel"]):
        return "gut_barrier"
    if any(key in t for key in ["platelet", "blood cell", "white cell", "erythrocyte", "hemoglobin"]):
        return "hematologic"
    if any(key in t for key in ["height", "body mass", "waist", "obesity"]):
        return "anthropometric"
    return "other"


def summarize_gene(gene: str) -> dict[str, object]:
    path = RAW_GWAS_DIR / f"{gene}.json"
    if not path.exists():
        return {
            "gene": gene,
            "total_associations": 0,
            "top_traits": "",
            "relevant_traits": "",
            "support_level": "not_checked",
            "notes": "GWAS JSON not fetched for this gene.",
        }

    data = json.loads(path.read_text())
    total = int(data.get("page", {}).get("totalElements", 0))
    recs = data.get("_embedded", {}).get("associations", [])

    rows = []
    for rec in recs:
        traits = rec.get("reported_trait", [])
        if isinstance(traits, list):
            trait = "; ".join(traits)
        else:
            trait = str(traits)
        rows.append(
            {
                "trait": trait,
                "p_value": rec.get("p_value"),
                "mapped_genes": ",".join(rec.get("mapped_genes", [])),
                "category": trait_category(trait),
            }
        )
    df = pd.DataFrame(rows)
    if df.empty:
        return {
            "gene": gene,
            "total_associations": total,
            "top_traits": "",
            "relevant_traits": "",
            "support_level": "none_found",
            "notes": "No associations returned in the fetched page.",
        }

    top_traits = "; ".join(df["trait"].drop_duplicates().head(5).tolist())
    relevant_df = df[df["category"].isin(["lipid_metabolic", "gut_barrier"])].copy()
    relevant_traits = "; ".join(relevant_df["trait"].drop_duplicates().head(5).tolist())

    if not relevant_df.empty:
        support_level = "direct_relevant_support"
        notes = "Direct GWAS support for lipid/metabolic or gut-related human traits."
    elif (df["category"] == "hematologic").any():
        support_level = "indirect_support"
        notes = "Human GWAS signal exists, but mainly outside the core lipid/gut trait space."
    else:
        support_level = "limited_or_nonspecific"
        notes = "GWAS signal exists, but not clearly focused on lipid or intestinal barrier traits."

    return {
        "gene": gene,
        "total_associations": total,
        "top_traits": top_traits,
        "relevant_traits": relevant_traits,
        "support_level": support_level,
        "notes": notes,
    }


def build_summary_table() -> pd.DataFrame:
    rows = []
    for gene, context in GENE_CONTEXT.items():
        row = summarize_gene(gene)
        row.update(context)
        rows.append(row)
    return pd.DataFrame(rows)


def save_display_table(summary: pd.DataFrame) -> None:
    display = summary.copy()
    display["gut_section"] = display["section"].str.replace("_", " ", regex=False)
    display["panel"] = display["panel"].str.replace("_", " ", regex=False).str.title()
    display["direction"] = display["direction"].str.title()
    display["support_level"] = display["support_level"].replace(
        {
            "direct_relevant_support": "Direct relevant support",
            "indirect_support": "Indirect support",
            "limited_or_nonspecific": "Limited / nonspecific",
            "none_found": "No fetched association",
            "not_checked": "Not checked",
        }
    )
    display["example_traits"] = display["relevant_traits"].fillna(display["top_traits"]).fillna("").apply(
        lambda x: "; ".join(str(x).split("; ")[:3]) if x else ""
    )
    display = display[
        [
            "gene",
            "gut_section",
            "panel",
            "direction",
            "total_associations",
            "support_level",
            "example_traits",
        ]
    ].sort_values(["gut_section", "panel", "direction", "gene"])
    display.to_csv(RESULTS_DIR / "gwas_top_hits_display_table.csv", index=False)

    lines = []
    lines.append("# GWAS Table for Top HFD-Responsive Genes")
    lines.append("")
    lines.append("| Gene | Gut section | Panel | Direction | GWAS associations | Support level | Example relevant traits |")
    lines.append("|---|---|---|---|---:|---|---|")
    for _, row in display.iterrows():
        lines.append(
            f"| {row['gene']} | {row['gut_section']} | {row['panel']} | {row['direction']} | "
            f"{row['total_associations']} | {row['support_level']} | {row['example_traits']} |"
        )
    lines.append("")
    (RESULTS_DIR / "gwas_top_hits_display_table.md").write_text("\n".join(lines))


def save_figure(summary: pd.DataFrame) -> None:
    plot = summary.copy()
    plot["support_score"] = plot["support_level"].map(
        {
            "direct_relevant_support": 3,
            "indirect_support": 2,
            "limited_or_nonspecific": 1,
            "none_found": 0,
            "not_checked": -1,
        }
    )
    plot["gene_label"] = plot["gene"] + " (" + plot["direction"] + ")"
    plot["section_label"] = plot["section"].str.replace("_", " ", regex=False)
    plot["panel_label"] = plot["panel"].str.replace("_", " ", regex=False).str.title()
    plot = plot.sort_values(["panel_label", "section_label", "support_score", "gene"], ascending=[True, True, False, True])

    color_map = {
        3: "#1b9e77",
        2: "#d95f02",
        1: "#7570b3",
        0: "#bdbdbd",
        -1: "#f0f0f0",
    }
    plot["color"] = plot["support_score"].map(color_map)

    plt.figure(figsize=(14, 8))
    ax = plt.gca()
    y_positions = range(len(plot))
    ax.barh(
        list(y_positions),
        plot["total_associations"],
        color=plot["color"],
        edgecolor="black",
        linewidth=0.4,
    )
    ax.set_yticks(list(y_positions))
    ax.set_yticklabels(plot["gene_label"])
    ax.invert_yaxis()
    ax.set_xlabel("Number of GWAS Catalog associations fetched for gene")
    ax.set_ylabel("")
    ax.set_title("GWAS support for top HFD-responsive gut genes")

    for i, row in enumerate(plot.itertuples(index=False)):
        label = f"{row.section_label} | {row.panel_label}"
        ax.text(row.total_associations + 5, i, label, va="center", fontsize=8)

    legend_handles = [
        plt.Line2D([0], [0], color=color_map[3], lw=8, label="Direct relevant support"),
        plt.Line2D([0], [0], color=color_map[2], lw=8, label="Indirect support"),
        plt.Line2D([0], [0], color=color_map[1], lw=8, label="Limited / nonspecific"),
        plt.Line2D([0], [0], color=color_map[0], lw=8, label="No fetched association"),
    ]
    ax.legend(handles=legend_handles, frameon=False, loc="lower right")
    sns.despine()
    plt.tight_layout()
    plt.savefig(RESULTS_DIR / "gwas_top_hits_figure.png", dpi=220)
    plt.close()


def write_markdown(summary: pd.DataFrame) -> None:
    lines = []
    lines.append("# GWAS follow-up of top HFD-responsive genes")
    lines.append("")
    lines.append("- Source: official GWAS Catalog REST API v2.")
    lines.append("- Purpose: connect the top mouse RNA-seq hits to human complex-trait genetics.")
    lines.append("- Scope: strongest upregulated and downregulated genes from the lipid metabolism and barrier integrity panels.")
    lines.append("- Interpretation rule: `direct_relevant_support` means the gene had human GWAS hits tied to lipid, lipoprotein, fatty-acid, liver-metabolic, or gut-related traits in the fetched results.")
    lines.append("")
    for section in ["Duodenum", "Jejunum", "Proximal_Colon", "Duodenum / Jejunum"]:
        sub = summary[summary["section"] == section]
        if sub.empty:
            continue
        lines.append(f"## {section}")
        lines.append("")
        for _, row in sub.sort_values(["panel", "direction", "gene"]).iterrows():
            lines.append(
                f"- {row['gene']} ({row['panel']}, {row['direction']}): {row['support_level']}. "
                f"Relevant GWAS traits: {row['relevant_traits'] or 'none prominent in fetched results'}."
            )
        lines.append("")

    lines.append("## Overall interpretation")
    lines.append("")
    lines.append("- The jejunal lipid-uptake program has the strongest human GWAS support: `ABCG5`, `ABCG8`, `DGAT2`, `APOA4`, and `SREBF1` all connect to circulating lipid, lipoprotein, and fatty-acid traits.")
    lines.append("- The duodenal lipid program also has strong translational support: `FABP1`, `CPT1A`, and `MTTP` map to cholesterol, triglyceride, fatty-acid, liver-enzyme, or steatotic-liver traits.")
    lines.append("- The proximal-colon `FABP6` signal has human GWAS support, but it is less intestine-specific in the fetched results and looks more pleiotropic than the classic lipid-transport genes.")
    lines.append("- Barrier genes showed weaker direct intestinal GWAS overlap overall. `ALPI` and `KLF4` had some gut or microbiome-related signal, while `CLDN4`, `MUC13`, and `DEFA5` were dominated by protein-level, hematologic, or broader trait associations.")
    lines.append("- This means your HFD RNA-seq story is most strongly reinforced by human genetics on the lipid-metabolism side, whereas the barrier-disruption side is biologically compelling in the mouse tissue data but less directly mirrored by current GWAS hits.")
    lines.append("")
    (RESULTS_DIR / "gwas_top_hits_summary.md").write_text("\n".join(lines))


def main() -> None:
    summary = build_summary_table()
    summary.to_csv(RESULTS_DIR / "gwas_top_hits_summary.csv", index=False)
    save_display_table(summary)
    save_figure(summary)
    write_markdown(summary)


if __name__ == "__main__":
    main()
