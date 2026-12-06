# GSE199013 Ocular Esterase, Endothelin & Genome-Wide Anterior-Stroma Selectivity Scan (2026-12-06)

*Generated 2026-12-06 from cached adult human iris snRNA-seq atlas (`GSE199013`, 57,422 primary nuclei x 59,413 genes, SHA-256 `dc50696b177eb47b...`). Personal hobby and learning project; AI-run reanalysis pending owner and scientific review. Exact raw-count anchor verification against pinned `2026-10-17` run: `36/36` pairs matched with `0` mismatches.*

## 1. Ocular prodrug esterases/hydrolases across iris compartments

| Gene | Uveal_Melanocyte | Iris_PPE | Iris_APE | Iris_Fibro | Iris_Sphincter | Vasc_Endo |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `CES1` | 0.59% | 2.13% | 5.90% | 3.46% | 3.11% | 0.00% |
| `CES2` | 0.56% | 2.41% | 3.46% | 0.71% | 2.10% | 0.00% |
| `CES3` | 1.80% | 1.17% | 1.27% | 0.43% | 0.86% | 0.00% |
| `AADAC` | 0.08% | 0.13% | 0.13% | 0.15% | 0.23% | 0.00% |
| `BCHE` | 0.19% | 3.02% | 0.95% | 0.27% | 0.54% | 3.51% |
| `ACHE` | 0.30% | 5.64% | 3.63% | 4.56% | 2.57% | 0.00% |
| `ESD` | 12.54% | 29.91% | 21.26% | 19.15% | 19.44% | 15.79% |
| `PON1` | 0.11% | 2.41% | 0.70% | 0.55% | 0.08% | 0.00% |
| `PON2` | 21.23% | 25.97% | 18.82% | 19.87% | 17.03% | 56.14% |
| `FAAH` | 0.34% | 2.54% | 2.87% | 1.35% | 21.23% | 0.00% |

## 2. Complete Endothelin cascade & HERC2/OCA2 across iris compartments

| Gene | Group | Uveal_Melanocyte | Iris_PPE | Iris_APE | Iris_Fibro | Iris_Sphincter | Vasc_Endo |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `EDNRB` | `endothelin_axis` | 85.29% | 7.44% | 8.04% | 17.90% | 11.59% | 45.61% |
| `EDNRA` | `endothelin_axis` | 0.79% | 1.32% | 1.56% | 4.21% | 2.10% | 0.00% |
| `EDN1` | `endothelin_axis` | 0.07% | 0.40% | 0.37% | 0.15% | 0.54% | 17.54% |
| `EDN2` | `endothelin_axis` | 0.13% | 1.80% | 2.77% | 0.08% | 1.01% | 0.00% |
| `EDN3` | `endothelin_axis` | 1.02% | 1.30% | 1.53% | 26.69% | 1.94% | 1.75% |
| `ECE1` | `endothelin_axis` | 14.31% | 7.06% | 5.67% | 92.14% | 7.23% | 47.37% |
| `ECE2` | `endothelin_axis` | 0.00% | 0.01% | 0.00% | 0.02% | 0.00% | 0.00% |
| `HERC2` | `enhancer_locus` | 48.64% | 67.98% | 57.17% | 58.81% | 56.92% | 47.37% |
| `OCA2` | `pigment_anchor` | 54.66% | 87.36% | 56.24% | 12.86% | 54.59% | 7.02% |
| `TYR` | `pigment_anchor` | 93.27% | 76.40% | 49.68% | 11.20% | 16.64% | 22.81% |

## 3. Key co-detection checks (`HERC2 & OCA2`, `TYR & esterases`, `TYR & EDNRB`)

| Cell type | Anchor | Partner | Co-detected nuclei | % of cell type | % of anchor+ |
| --- | --- | --- | ---: | ---: | ---: |
| `Uveal_Melanocyte` | `HERC2` | `OCA2` | 5,482 | 30.78% | 63.27% |
| `Uveal_Melanocyte` | `TYR` | `HERC2` | 8,312 | 46.67% | 50.03% |
| `Uveal_Melanocyte` | `TYR` | `CES1` | 99 | 0.56% | 0.60% |
| `Uveal_Melanocyte` | `TYR` | `CES2` | 96 | 0.54% | 0.58% |
| `Uveal_Melanocyte` | `TYR` | `ESD` | 2,113 | 11.86% | 12.72% |
| `Uveal_Melanocyte` | `TYR` | `PON2` | 3,648 | 20.48% | 21.96% |
| `Uveal_Melanocyte` | `TYR` | `EDNRB` | 14,450 | 81.13% | 86.98% |
| `Uveal_Melanocyte` | `EDNRB` | `ECE1` | 2,294 | 12.88% | 15.10% |
| `Iris_PPE` | `HERC2` | `OCA2` | 9,447 | 60.62% | 89.18% |
| `Iris_PPE` | `TYR` | `HERC2` | 8,171 | 52.44% | 68.64% |
| `Iris_PPE` | `TYR` | `CES1` | 271 | 1.74% | 2.28% |
| `Iris_PPE` | `TYR` | `CES2` | 279 | 1.79% | 2.34% |
| `Iris_PPE` | `TYR` | `ESD` | 3,693 | 23.70% | 31.02% |
| `Iris_PPE` | `TYR` | `PON2` | 3,318 | 21.29% | 27.87% |
| `Iris_PPE` | `TYR` | `EDNRB` | 960 | 6.16% | 8.06% |
| `Iris_PPE` | `EDNRB` | `ECE1` | 115 | 0.74% | 9.91% |
| `Iris_Fibro` | `HERC2` | `OCA2` | 1,003 | 8.42% | 14.32% |
| `Iris_Fibro` | `TYR` | `HERC2` | 840 | 7.05% | 62.97% |
| `Iris_Fibro` | `TYR` | `CES1` | 56 | 0.47% | 4.20% |
| `Iris_Fibro` | `TYR` | `CES2` | 11 | 0.09% | 0.82% |
| `Iris_Fibro` | `TYR` | `ESD` | 281 | 2.36% | 21.06% |
| `Iris_Fibro` | `TYR` | `PON2` | 305 | 2.56% | 22.86% |
| `Iris_Fibro` | `TYR` | `EDNRB` | 390 | 3.27% | 29.23% |
| `Iris_Fibro` | `EDNRB` | `ECE1` | 1,974 | 16.58% | 92.59% |

## 4. Unbiased genome-wide strict anterior-stroma markers (top 20 of 30 passing strict filter)

*Filter: `Uveal_Melanocyte >= 25%`, `max(Iris_PPE, Iris_APE) <= 10%`, and `max(non-melanocyte cell types) <= 15%` — explicitly isolating anterior-stroma-restricted genes that avoid `EDNRB`'s `45.61%` `Vasc_Endo` vascular overlap.*

| Rank | Gene | Biotype | Uveal_Mel% | Iris_PPE% | Iris_APE% | Fibro% | Vasc_Endo% | Max other CT | Ant/All ratio |
| ---: | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| 1 | `CDH1` | `gene` | 49.0% | 4.0% | 3.8% | 2.9% | 1.8% | `Lymphocyte` (4.3%) | 11.4x |
| 2 | `TMEM26` | `gene` | 36.0% | 1.0% | 3.4% | 1.1% | 1.8% | `Schwann` (3.5%) | 10.1x |
| 3 | `LZTS1-AS1` | `gene` | 43.4% | 1.3% | 1.0% | 1.3% | 3.5% | `Lymphocyte` (4.3%) | 10.1x |
| 4 | `LZTS1` | `gene` | 74.0% | 3.5% | 2.9% | 3.3% | 5.3% | `Lymphocyte` (7.9%) | 9.4x |
| 5 | `ABCC11` | `gene` | 62.2% | 6.8% | 6.3% | 3.8% | 7.0% | `Vasc_Endo` (7.0%) | 8.9x |
| 6 | `ENSG00000251584` | `gene` | 57.6% | 1.7% | 1.8% | 2.1% | 1.8% | `Lymphocyte` (7.1%) | 8.1x |
| 7 | `LHFPL3-AS1` | `gene` | 42.1% | 2.3% | 1.9% | 1.8% | 5.3% | `Vasc_Endo` (5.3%) | 8.0x |
| 8 | `ENSG00000228863` | `gene` | 62.1% | 3.0% | 2.2% | 2.2% | 5.3% | `Lymphocyte` (7.9%) | 7.9x |
| 9 | `OBI1-AS1` | `gene` | 82.6% | 5.2% | 4.5% | 6.7% | 10.5% | `Vasc_Endo` (10.5%) | 7.8x |
| 10 | `MIR3142HG` | `gene` | 67.7% | 2.0% | 1.8% | 2.2% | 3.5% | `Macrophage` (8.8%) | 7.7x |
| 11 | `PAX3` | `gene` | 93.7% | 4.2% | 4.3% | 4.5% | 7.0% | `Schwann` (14.1%) | 6.7x |
| 12 | `ENSG00000269915` | `gene` | 30.5% | 5.1% | 1.2% | 4.1% | 1.8% | `Schwann` (4.5%) | 5.9x |
| 13 | `IRF4` | `gene` | 31.5% | 1.2% | 1.0% | 0.8% | 1.8% | `Lymphocyte` (5.7%) | 5.5x |
| 14 | `HHATL` | `gene` | 36.8% | 3.9% | 6.3% | 2.9% | 7.0% | `Vasc_Endo` (7.0%) | 5.2x |
| 15 | `LHFPL3` | `gene` | 42.5% | 8.7% | 7.4% | 5.9% | 7.0% | `Macrophage` (7.3%) | 4.9x |
| 16 | `ENSG00000253693` | `gene` | 52.4% | 5.5% | 4.2% | 11.6% | 5.3% | `Iris_Fibro` (11.6%) | 4.5x |
| 17 | `ADAMTS19` | `gene` | 31.0% | 2.5% | 2.0% | 1.7% | 3.5% | `Macrophage` (7.0%) | 4.4x |
| 18 | `NT5DC3` | `gene` | 38.6% | 3.9% | 2.4% | 2.9% | 5.3% | `Schwann` (9.4%) | 4.1x |
| 19 | `CD48` | `gene` | 52.2% | 1.4% | 1.1% | 1.4% | 7.0% | `Lymphocyte` (12.9%) | 4.1x |
| 20 | `GPRC5B` | `gene` | 38.9% | 9.8% | 6.6% | 5.2% | 8.8% | `Vasc_Endo` (8.8%) | 4.0x |

![Ocular esterases and genome-wide anterior-stroma selectivity](anterior_selectivity_overview.svg)

## Interpretation boundaries

- Nuclear RNA UMI detection reflects transcription in postmortem adult iris nuclei (6 overlapping source labels, never 6 independent donors) and does not establish corneal epithelial esterase activity (the cornea is not in GSE199013), catalytic kcat/Km for synthetic resorcinol esters, or safe drugability of newly nominated markers.
- Strict anterior-stroma markers discovered here are exploratory transcriptomic leads (e.g., potential cell-type-restricted enhancer/promoter or surface-target hypotheses) that require independent human ocular protein validation.
