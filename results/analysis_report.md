# GSE220302 targeted RNA-seq analysis

## Scope

- Dataset: `GSE220302`, processed per-sample FPKM tables from GEO.
- Samples: 60 total; 4 intestinal segments; VIV control plus 3 HFD groups (`SO+CO`, `PL+CO`, `CO`).
- Focus: curated gene panels for `lipid metabolism` and `barrier integrity` only.
- Statistics: exploratory Welch t-tests on `log2(FPKM + 1)` within each segment, each HFD contrasted to VIV; Benjamini-Hochberg FDR within each panel/segment/contrast.
- Caution: these are normalized processed values, not raw counts, so results should be treated as targeted screening rather than count-based differential expression.

## Gene panel coverage

### Barrier Integrity

- Genes requested in panel: 33
- Found in dataset: 32
- Not found in annotation/expression matrix: Defa6

### Lipid Metabolism

- Genes requested in panel: 42
- Found in dataset: 42

## Panel-level summary

### Lipid Metabolism

- Highest mean panel scores:
  - Jejunum / CO: 0.65
  - Duodenum / CO: 0.51
  - Jejunum / PL_CO: 0.49
  - Duodenum / PL_CO: 0.38
  - Jejunum / SO_CO: 0.30
  - Duodenum / SO_CO: 0.09
- Lowest mean panel scores:
  - Proximal_Colon / SO_CO: -0.59
  - Proximal_Colon / CO: -0.56
  - Proximal_Colon / PL_CO: -0.51
  - Proximal_Colon / VIV: -0.46
  - Terminal_Ileum / VIV: -0.25
  - Duodenum / VIV: -0.22

### Barrier Integrity

- Highest mean panel scores:
  - Terminal_Ileum / PL_CO: 0.56
  - Terminal_Ileum / CO: 0.50
  - Terminal_Ileum / SO_CO: 0.48
  - Terminal_Ileum / VIV: 0.45
  - Jejunum / SO_CO: 0.31
  - Jejunum / VIV: 0.26
- Lowest mean panel scores:
  - Duodenum / SO_CO: -0.71
  - Duodenum / PL_CO: -0.66
  - Duodenum / CO: -0.60
  - Duodenum / VIV: -0.33
  - Proximal_Colon / SO_CO: -0.16
  - Proximal_Colon / PL_CO: -0.14

## Most changed targeted genes

### Lipid Metabolism

- Proximal_Colon CO_vs_VIV: Fabp6 up (log2FC 5.04, FC 32.84, FDR 2.87e-05)
- Jejunum SO_CO_vs_VIV: Abcg8 up (log2FC 0.84, FC 1.80, FDR 0.00324)
- Duodenum CO_vs_VIV: Fabp1 up (log2FC 2.46, FC 5.49, FDR 0.00466)
- Duodenum CO_vs_VIV: Cpt1a up (log2FC 0.93, FC 1.91, FDR 0.00575)
- Duodenum CO_vs_VIV: Acadl up (log2FC 1.64, FC 3.11, FDR 0.00575)
- Duodenum CO_vs_VIV: Plin2 up (log2FC 1.83, FC 3.55, FDR 0.00575)
- Proximal_Colon SO_CO_vs_VIV: Fabp6 up (log2FC 4.83, FC 28.54, FDR 0.0072)
- Duodenum CO_vs_VIV: Scd1 up (log2FC 3.39, FC 10.52, FDR 0.0103)
- Proximal_Colon PL_CO_vs_VIV: Fabp6 up (log2FC 4.57, FC 23.73, FDR 0.0112)
- Duodenum PL_CO_vs_VIV: Fabp1 up (log2FC 2.24, FC 4.73, FDR 0.0119)
- Duodenum PL_CO_vs_VIV: Plin2 up (log2FC 1.67, FC 3.18, FDR 0.0119)
- Duodenum CO_vs_VIV: Acadm up (log2FC 0.63, FC 1.55, FDR 0.0122)
- Duodenum CO_vs_VIV: Mttp up (log2FC 1.12, FC 2.18, FDR 0.0122)
- Duodenum CO_vs_VIV: Acsl3 up (log2FC 0.63, FC 1.55, FDR 0.0122)
- Duodenum CO_vs_VIV: Acsl5 up (log2FC 1.16, FC 2.23, FDR 0.015)
- Jejunum SO_CO_vs_VIV: Abcg5 up (log2FC 0.77, FC 1.70, FDR 0.016)
- Jejunum SO_CO_vs_VIV: Dgat2 up (log2FC 1.12, FC 2.18, FDR 0.016)
- Duodenum SO_CO_vs_VIV: Plin2 up (log2FC 1.35, FC 2.55, FDR 0.0162)
- Duodenum SO_CO_vs_VIV: Fabp1 up (log2FC 2.08, FC 4.24, FDR 0.0162)
- Duodenum CO_vs_VIV: Fabp2 up (log2FC 2.07, FC 4.20, FDR 0.0167)

### Barrier Integrity

- Duodenum CO_vs_VIV: Reg3g down (log2FC -5.15, FC 0.03, FDR 0.000123)
- Duodenum PL_CO_vs_VIV: Reg3g down (log2FC -5.22, FC 0.03, FDR 0.000239)
- Duodenum CO_vs_VIV: Reg3b down (log2FC -6.43, FC 0.01, FDR 0.00183)
- Duodenum PL_CO_vs_VIV: Reg3b down (log2FC -6.24, FC 0.01, FDR 0.00438)
- Duodenum CO_vs_VIV: Muc3 up (log2FC 2.95, FC 7.75, FDR 0.00589)
- Duodenum PL_CO_vs_VIV: Klf4 down (log2FC -1.07, FC 0.48, FDR 0.0102)
- Duodenum PL_CO_vs_VIV: Muc3 up (log2FC 3.14, FC 8.85, FDR 0.0184)
- Duodenum SO_CO_vs_VIV: Reg3g down (log2FC -4.33, FC 0.05, FDR 0.0186)
- Duodenum SO_CO_vs_VIV: Muc3 up (log2FC 2.58, FC 5.98, FDR 0.0186)
- Duodenum PL_CO_vs_VIV: Cldn4 down (log2FC -1.61, FC 0.33, FDR 0.0187)
- Duodenum SO_CO_vs_VIV: Reg3b down (log2FC -5.42, FC 0.02, FDR 0.0532)
- Duodenum SO_CO_vs_VIV: Muc13 down (log2FC -1.04, FC 0.49, FDR 0.0567)
- Duodenum CO_vs_VIV: Muc13 down (log2FC -1.15, FC 0.45, FDR 0.0603)
- Jejunum SO_CO_vs_VIV: Alpi up (log2FC 0.75, FC 1.68, FDR 0.0777)
- Jejunum SO_CO_vs_VIV: Defa5 down (log2FC -0.84, FC 0.56, FDR 0.0816)
- Duodenum SO_CO_vs_VIV: Pigr down (log2FC -0.60, FC 0.66, FDR 0.0996)
- Duodenum SO_CO_vs_VIV: Cldn4 down (log2FC -1.59, FC 0.33, FDR 0.0996)
- Duodenum SO_CO_vs_VIV: Klf4 down (log2FC -0.97, FC 0.51, FDR 0.0996)
