# GWAS follow-up of top HFD-responsive genes

- Source: official GWAS Catalog REST API v2.
- Purpose: connect the top mouse RNA-seq hits to human complex-trait genetics.
- Scope: strongest upregulated and downregulated genes from the lipid metabolism and barrier integrity panels.
- Interpretation rule: `direct_relevant_support` means the gene had human GWAS hits tied to lipid, lipoprotein, fatty-acid, liver-metabolic, or gut-related traits in the fetched results.

## Duodenum

- CLDN4 (barrier_integrity, down): indirect_support. Relevant GWAS traits: none prominent in fetched results.
- KLF4 (barrier_integrity, down): direct_relevant_support. Relevant GWAS traits: Free Cholesterol to Cholesteryl Esters in Small HDL ratio; Gut microbial network clusters (BlueViolet (at 3 months) x Vaginal Birth interaction.
- MUC13 (barrier_integrity, down): limited_or_nonspecific. Relevant GWAS traits: none prominent in fetched results.
- CPT1A (lipid_metabolism, up): direct_relevant_support. Relevant GWAS traits: Triglycerides to Total Lipids in Very Large VLDL percentage; Degree of unsaturation; Ratio of saturated fatty acids to total fatty acids; Free Cholesterol to Cholesterol in Small VLDL percentage; Free Cholesterol to Cholesteryl Esters in Small VLDL ratio.
- MTTP (lipid_metabolism, up): direct_relevant_support. Relevant GWAS traits: Triglycerides in very small VLDL; Triglycerides in VLDL; Total triglycerides levels; Total Free Cholesterol to Total Lipids percentage; Saturated fatty acids.
- PLIN2 (lipid_metabolism, up): limited_or_nonspecific. Relevant GWAS traits: none prominent in fetched results.
- SCD1 (lipid_metabolism, up): none_found. Relevant GWAS traits: none prominent in fetched results.

## Jejunum

- DEFA5 (barrier_integrity, down): indirect_support. Relevant GWAS traits: none prominent in fetched results.
- ALPI (barrier_integrity, up): direct_relevant_support. Relevant GWAS traits: Gut microbiome abundance (class Bacteroides sp. 61) (at 1 year).
- ABCG5 (lipid_metabolism, up): direct_relevant_support. Relevant GWAS traits: Phospholipids in very small VLDL; Concentration of very small VLDL particles; Total lipids in very small VLDL; Free cholesterol in very small VLDL; Sphingomyelin levels.
- ABCG8 (lipid_metabolism, up): direct_relevant_support. Relevant GWAS traits: Triglycerides to Total Lipids in Very Small VLDL percentage; Phospholipids in very small VLDL; Concentration of very small VLDL particles; Total lipids in very small VLDL; Free Cholesterol to Total Lipids in Very Small VLDL percentage.
- APOA4 (lipid_metabolism, up): direct_relevant_support. Relevant GWAS traits: Triglycerides in small LDL; Monounsaturated fatty acids; Triglycerides in very large HDL; Triglycerides in medium LDL; Triglycerides in LDL.
- DGAT2 (lipid_metabolism, up): direct_relevant_support. Relevant GWAS traits: Total fatty acids; Phospholipids in small HDL; Total lipids in small HDL; Free cholesterol in small HDL; Phosphatidylcholine levels.
- SREBF1 (lipid_metabolism, up): direct_relevant_support. Relevant GWAS traits: Cholesteryl Esters in Small HDL; Omega-6 fatty acids to total fatty acids percentage; Linoleic acid to total fatty acids percentage; Phospholipids to Total Lipids in Large HDL percentage; Free Cholesterol to Total Lipids in Large HDL percentage.

## Proximal_Colon

- FABP6 (lipid_metabolism, up): indirect_support. Relevant GWAS traits: none prominent in fetched results.

## Duodenum / Jejunum

- FABP1 (lipid_metabolism, up): direct_relevant_support. Relevant GWAS traits: Total bilirubin levels; Alanine aminotransferase levels; Total cholesterol levels; Triglyceride levels; Degree of unsaturation.

## Overall interpretation

- The jejunal lipid-uptake program has the strongest human GWAS support: `ABCG5`, `ABCG8`, `DGAT2`, `APOA4`, and `SREBF1` all connect to circulating lipid, lipoprotein, and fatty-acid traits.
- The duodenal lipid program also has strong translational support: `FABP1`, `CPT1A`, and `MTTP` map to cholesterol, triglyceride, fatty-acid, liver-enzyme, or steatotic-liver traits.
- The proximal-colon `FABP6` signal has human GWAS support, but it is less intestine-specific in the fetched results and looks more pleiotropic than the classic lipid-transport genes.
- Barrier genes showed weaker direct intestinal GWAS overlap overall. `ALPI` and `KLF4` had some gut or microbiome-related signal, while `CLDN4`, `MUC13`, and `DEFA5` were dominated by protein-level, hematologic, or broader trait associations.
- This means your HFD RNA-seq story is most strongly reinforced by human genetics on the lipid-metabolism side, whereas the barrier-disruption side is biologically compelling in the mouse tissue data but less directly mirrored by current GWAS hits.
