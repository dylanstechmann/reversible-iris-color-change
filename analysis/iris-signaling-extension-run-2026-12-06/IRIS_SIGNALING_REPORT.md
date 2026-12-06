# Adult human iris signaling-axis snRNA-seq extension (GSE199013)

*Generated 2026-12-06. Personal hobby and learning project; AI-run reanalysis of an existing public single-nucleus atlas (`GSE199013` / CZI CellxGene dataset `9a281de7-cee5-4e80-8584-1929f46f152f`). The 16-gene panel was declared before inspecting counts. Not owner-reviewed or scientifically validated.*

## Scope and guardrails

- **Primary nuclei analyzed:** 57,422 (excluded non-primary rows: 0); input SHA-256 `dc50696b177eb47b5bc5160df69a3ab74aba60dc6a402ad6ebca0e5057c5ec4c`.
- **Anchor reproducibility check:** Exact raw-count match on all 36 `(cell_type, gene)` pairs for `TYR`, `OCA2`, `MITF`, and `MLANA` against the pinned `analysis/iris-atlas-run-2026-10-17/target_detection.csv`.
- **Overlapping donors:** The six source labels (`sanes2022_Hu0216/Hu0218/Hu0220/Hu0235` plus two pooled labels) overlap and must **never** be treated as six independent donors.
- **GPCR dropout caveat:** Single-nucleus 10x 3' RNA-seq under-detects short or low-copy-number intronless GPCR transcripts (notably `MC1R`). Low/absent nuclear UMI detection is informative relative to abundant melanocyte transcripts in the same nuclei, but is **not** proof of protein absence in vivo.

## Melanocortin axis (Track B 'opposite of melanotan' falsifier check)

| Author cell type | Nuclei | TYR (anchor) | MC1R | POMC | ASIP | MGRN1 | MRAP2 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Uveal_Melanocyte | 17,811 | 93.27% (16613) | 0.02% (4) | 0.42% (75) | 1.17% (209) | 28.51% (5078) | 2.89% (515) |
| Iris_PPE | 15,583 | 76.40% (11905) | 0.06% (9) | 0.56% (87) | 3.59% (560) | 33.04% (5149) | 1.15% (179) |
| Iris_Fibro | 11,909 | 11.20% (1334) | 0.02% (2) | 0.44% (52) | 1.60% (190) | 20.54% (2446) | 0.92% (109) |
| Iris_APE | 9,417 | 49.68% (4678) | 0.04% (4) | 0.39% (37) | 2.96% (279) | 29.77% (2803) | 2.01% (189) |
| Iris_Sphincter | 1,286 | 16.64% (214) | 0.08% (1) | 0.47% (6) | 2.88% (37) | 22.63% (291) | 8.79% (113) |
| Schwann | 619 | 16.80% (104) | 0.00% (0) | 0.48% (3) | 1.78% (11) | 14.05% (87) | 0.16% (1) |
| Macrophage | 600 | 13.33% (80) | 0.00% (0) | 0.33% (2) | 1.83% (11) | 35.83% (215) | 0.00% (0) |
| Lymphocyte | 140 | 10.00% (14) | 0.00% (0) | 1.43% (2) | 1.43% (2) | 23.57% (33) | 0.00% (0) |
| Vasc_Endo | 57 | 22.81% (13) | 0.00% (0) | 0.00% (0) | 0.00% (0) | 14.04% (8) | 0.00% (0) |

## Non-MC1R signaling receptors & stromal paracrine ligands

| Author cell type | Nuclei | KIT | KITLG (SCF) | EDNRB (ETB) | EDN1 | PTGFR (FP) | PTGER2 (EP2) | ADRB2 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Uveal_Melanocyte | 17,811 | 1.69% (301) | 5.69% (1013) | 85.29% (15191) | 0.07% (12) | 1.20% (213) | 0.53% (94) | 0.79% (141) |
| Iris_PPE | 15,583 | 1.43% (223) | 0.86% (134) | 7.44% (1160) | 0.40% (63) | 0.68% (106) | 0.73% (113) | 3.99% (622) |
| Iris_Fibro | 11,909 | 0.36% (43) | 16.26% (1936) | 17.90% (2132) | 0.15% (18) | 10.37% (1235) | 31.22% (3718) | 1.80% (214) |
| Iris_APE | 9,417 | 1.39% (131) | 0.81% (76) | 8.04% (757) | 0.37% (35) | 0.74% (70) | 4.83% (455) | 0.51% (48) |
| Iris_Sphincter | 1,286 | 1.24% (16) | 3.65% (47) | 11.59% (149) | 0.54% (7) | 0.70% (9) | 1.32% (17) | 0.86% (11) |
| Schwann | 619 | 0.32% (2) | 10.18% (63) | 10.99% (68) | 0.81% (5) | 0.97% (6) | 0.81% (5) | 0.48% (3) |
| Macrophage | 600 | 0.33% (2) | 1.33% (8) | 10.67% (64) | 0.00% (0) | 0.50% (3) | 1.50% (9) | 3.17% (19) |
| Lymphocyte | 140 | 18.57% (26) | 2.86% (4) | 10.00% (14) | 0.00% (0) | 0.00% (0) | 10.71% (15) | 6.43% (9) |
| Vasc_Endo | 57 | 1.75% (1) | 22.81% (13) | 45.61% (26) | 17.54% (10) | 1.75% (1) | 0.00% (0) | 3.51% (2) |

![GSE199013 16-gene signaling detection heatmap](signaling_detection_heatmap.svg)

## Co-detection with TYR in pigment-relevant compartments

| Author cell type | TYR+ nuclei | TYR & MC1R | TYR & KIT | TYR & EDNRB | TYR & PTGFR | TYR & PTGER2 | TYR & ADRB2 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Uveal_Melanocyte | 16,613 | 0.02% (4) | 1.63% (270) | 86.98% (14450) | 1.26% (209) | 0.55% (92) | 0.81% (135) |
| Iris_PPE | 11,905 | 0.05% (6) | 1.07% (127) | 8.06% (960) | 0.75% (89) | 0.66% (78) | 4.18% (498) |
| Iris_APE | 4,678 | 0.09% (4) | 1.92% (90) | 9.81% (459) | 0.92% (43) | 6.16% (288) | 0.56% (26) |
| Iris_Fibro | 1,334 | 0.00% (0) | 0.60% (8) | 29.24% (390) | 12.22% (163) | 33.21% (443) | 2.70% (36) |

## Source donor grouping (overlapping — not 6 independent donors)

- `sanes2022_Hu0235`: 14,672 nuclei
- `pooled [sanes2022_Hu0220,sanes2022_Hu0235]`: 13,664 nuclei
- `pooled [sanes2022_Hu0216,sanes2022_Hu0218]`: 11,917 nuclei
- `sanes2022_Hu0216`: 7,898 nuclei
- `sanes2022_Hu0220`: 6,821 nuclei
- `sanes2022_Hu0218`: 2,450 nuclei

## Interpretation boundaries

- Transcript detection and co-detection in postmortem adult iris nuclei do not establish protein surface density, ligand pharmacology, melanin synthesis flux, or in-vivo reversibility.
- Compare `Uveal_Melanocyte` (anterior stroma) against `Iris_PPE` / `Iris_APE` (posterior epithelium) and `Iris_Fibro` (stromal fibroblasts): shared expression across compartments means receptor or enzyme targeting alone does not ensure anterior-iris selectivity.
