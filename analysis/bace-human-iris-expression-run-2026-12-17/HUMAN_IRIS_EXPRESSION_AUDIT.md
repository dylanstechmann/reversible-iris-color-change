# Human iris BACE/pigmentation single-cell expression audit (integrated 2026-12-17)

Status: `HUMAN_IRIS_EXPRESSION_AUDIT_COMPLETE_NO_CLINICAL_CLAIMS`

Research-only transcript count summary; no protein, enzyme function, clinical efficacy, or clinical safety claim. This additive packet preserves the completed external audit as immutable compact aggregate/source artifacts under `analysis/bace-human-iris-expression-raw-2026-12-17` and does not change Wave 15 expanded-donor files or unified `14/85/21` receipt accounting.

## Scope and denominators

- **Normal atlas nuclei (CELLxGENE):** collection `63d03351-06be-478e-a0db-f7a653b6b19b`; dataset `9a281de7-cee5-4e80-8584-1929f46f152f`; version `172f5704-8ec1-4f79-bf2c-88fdd19338eb`; `57,422` normal human iris nuclei; 10x 3' v3; four individual donors (`sanes2022_Hu0216`, `sanes2022_Hu0218`, `sanes2022_Hu0220`, `sanes2022_Hu0235`) plus two pooled mixtures (mixtures, not independent biological donors).
- **Native adult whole cells (GSE297613):** DOI `10.1038/s41467-025-65653-8` (PMC12660382); three adult donors aged 50, 64, and 74 (I92=50, I94=64, I91=74); 10x Chromium Single Cell 3' v3; `4,590` author-annotated cells from `6,534` deposited filtered barcodes; SEAM organoid/fetal-model samples excluded.
- Detection = raw UMI count > 0. CP10K = 10,000 × gene count / total raw counts per cell. Mean log1p(CP10K) uses the natural log and includes zeros. Nuclei and whole-cell tracks have different donor composition, processing, depth, and feature universes: their labels and values are not biological fold changes.

## BACE2 and BACE1 by available population

Detection values are `detected/n (percent)`; means are log1p(CP10K).

| Track | Population | n | BACE2 detection | BACE2 mean | BACE1 detection | BACE1 mean |
|---|---|---:|---:|---:|---:|---:|
| Normal atlas nuclei | Iris_APE | 9417 | 7621/9417 (80.93%) | 1.278 | 1408/9417 (14.95%) | 0.133 |
| Normal atlas nuclei | Iris_Fibro | 11909 | 2446/11909 (20.54%) | 0.277 | 2426/11909 (20.37%) | 0.228 |
| Normal atlas nuclei | Iris_PPE | 15583 | 12011/15583 (77.08%) | 1.088 | 2797/15583 (17.95%) | 0.144 |
| Normal atlas nuclei | Iris_Sphincter | 1286 | 521/1286 (40.51%) | 0.506 | 212/1286 (16.49%) | 0.161 |
| Normal atlas nuclei | Lymphocyte | 140 | 39/140 (27.86%) | 0.610 | 6/140 (4.29%) | 0.056 |
| Normal atlas nuclei | Macrophage | 600 | 63/600 (10.50%) | 0.121 | 68/600 (11.33%) | 0.104 |
| Normal atlas nuclei | Schwann | 619 | 134/619 (21.65%) | 0.374 | 49/619 (7.92%) | 0.112 |
| Normal atlas nuclei | Uveal_Melanocyte | 17811 | 11597/17811 (65.11%) | 1.216 | 1631/17811 (9.16%) | 0.111 |
| Normal atlas nuclei | Vasc_Endo | 57 | 33/57 (57.89%) | 0.974 | 2/57 (3.51%) | 0.036 |
| Native adult cells | IrisMus | 125 | 71/125 (56.80%) | 0.385 | 37/125 (29.60%) | 0.138 |
| Native adult cells | M-Str | 3803 | 1465/3803 (38.52%) | 0.274 | 529/3803 (13.91%) | 0.084 |
| Native adult cells | Marco | 81 | 5/81 (6.17%) | 0.059 | 6/81 (7.41%) | 0.039 |
| Native adult cells | NM-Str | 536 | 44/536 (8.21%) | 0.057 | 161/536 (30.04%) | 0.224 |
| Native adult cells | Vessel | 45 | 11/45 (24.44%) | 0.190 | 5/45 (11.11%) | 0.075 |

## Melanocytic-stroma 12-gene panel

The complete 12-gene panel for atlas uveal melanocytes, atlas anterior/posterior pigment epithelium (`Iris_APE`, `Iris_PPE`), and native-adult `M-Str` is preserved in `results/combined_key_findings.json` and the population CSV files; all off-target population tables are preserved in the raw CSVs.

| Track | Population | Gene | Detection | Mean CP10K | Mean log1p(CP10K) |
|---|---|---|---:|---:|---:|
| Normal atlas nuclei | Uveal_Melanocyte | BACE2 | 11597/17811 (65.11%) | 4.710 | 1.216 |
| Normal atlas nuclei | Uveal_Melanocyte | BACE1 | 1631/17811 (9.16%) | 0.236 | 0.111 |
| Normal atlas nuclei | Uveal_Melanocyte | PMEL | 15020/17811 (84.33%) | 19.581 | 2.374 |
| Normal atlas nuclei | Uveal_Melanocyte | MITF | 15526/17811 (87.17%) | 21.063 | 2.333 |
| Normal atlas nuclei | Uveal_Melanocyte | TYR | 16613/17811 (93.27%) | 22.645 | 2.807 |
| Normal atlas nuclei | Uveal_Melanocyte | TYRP1 | 11615/17811 (65.21%) | 6.194 | 1.335 |
| Normal atlas nuclei | Uveal_Melanocyte | DCT | 11276/17811 (63.31%) | 5.522 | 1.160 |
| Normal atlas nuclei | Uveal_Melanocyte | MLANA | 13950/17811 (78.32%) | 6.891 | 1.629 |
| Normal atlas nuclei | Uveal_Melanocyte | RAB27A | 12010/17811 (67.43%) | 3.845 | 1.190 |
| Normal atlas nuclei | Uveal_Melanocyte | SLC24A5 | 4584/17811 (25.74%) | 0.807 | 0.341 |
| Normal atlas nuclei | Uveal_Melanocyte | SLC45A2 | 3442/17811 (19.33%) | 0.579 | 0.250 |
| Normal atlas nuclei | Uveal_Melanocyte | OCA2 | 9736/17811 (54.66%) | 8.059 | 1.326 |
| Native adult cells | M-Str | BACE2 | 1465/3803 (38.52%) | 0.435 | 0.274 |
| Native adult cells | M-Str | BACE1 | 529/3803 (13.91%) | 0.120 | 0.084 |
| Native adult cells | M-Str | PMEL | 3775/3803 (99.26%) | 49.423 | 3.657 |
| Native adult cells | M-Str | MITF | 3087/3803 (81.17%) | 4.594 | 1.277 |
| Native adult cells | M-Str | TYR | 3006/3803 (79.04%) | 1.800 | 0.868 |
| Native adult cells | M-Str | TYRP1 | 3569/3803 (93.85%) | 9.835 | 1.982 |
| Native adult cells | M-Str | DCT | 1885/3803 (49.57%) | 2.414 | 0.594 |
| Native adult cells | M-Str | MLANA | 3782/3803 (99.45%) | 30.158 | 3.342 |
| Native adult cells | M-Str | RAB27A | 2650/3803 (69.68%) | 1.192 | 0.651 |
| Native adult cells | M-Str | SLC24A5 | 1391/3803 (36.58%) | 0.386 | 0.252 |
| Native adult cells | M-Str | SLC45A2 | 911/3803 (23.95%) | 0.224 | 0.152 |
| Native adult cells | M-Str | OCA2 | 170/3803 (4.47%) | 0.035 | 0.025 |

## Individually resolved stromal-melanocyte donor ranges

| Track | Gene | Donor cell counts | Detection range | Mean log1p(CP10K) range |
|---|---|---|---:|---:|
| normal_atlas_uveal_melanocyte | BACE2 | sanes2022_Hu0216=2814; sanes2022_Hu0218=354; sanes2022_Hu0220=1731; sanes2022_Hu0235=4140 | 59.31%–70.62% | 1.022–1.296 |
| normal_atlas_uveal_melanocyte | BACE1 | sanes2022_Hu0216=2814; sanes2022_Hu0218=354; sanes2022_Hu0220=1731; sanes2022_Hu0235=4140 | 6.53%–13.84% | 0.072–0.150 |
| native_adult_m_str | BACE2 | I91 (GSM8995753)=2943; I92 (GSM8995754)=741; I94 (GSM8995755)=119 | 34.22%–54.25% | 0.239–0.400 |
| native_adult_m_str | BACE1 | I91 (GSM8995753)=2943; I92 (GSM8995754)=741; I94 (GSM8995755)=119 | 12.67%–19.33% | 0.079–0.102 |

## Exact population-level zero-detection rows

- GSE297613 native adult human iris / Marco / OCA2: 0/81. This is non-detection, not evidence of absent biology.
- GSE297613 native adult human iris / Vessel / OCA2: 0/45. This is non-detection, not evidence of absent biology.
- GSE297613 native adult human iris / Vessel / SLC24A5: 0/45. This is non-detection, not evidence of absent biology.
- GSE297613 native adult human iris / Vessel / SLC45A2: 0/45. This is non-detection, not evidence of absent biology.
- GSE297613 native adult human iris / Vessel / TYR: 0/45. This is non-detection, not evidence of absent biology.
Additional donor-level zero-detection rows: 42 atlas and 35 adult; each is non-detection only (raw count = 0) and not evidence of absent biology.

## Limitations

- Detection means raw UMI count > 0. Non-detection includes sampling/dropout and does not demonstrate absence of biology.
- The atlas uses 10x 3' v3 single nuclei; GSE297613 uses 10x 3' v3 whole single cells. Donor composition, processing, depth, and feature universes differ, so cross-track values are not biological fold-changes.
- Transcript detection in an annotated population is not proof of cell-intrinsic expression: ambient RNA, doublets, pigment ingestion, and annotation error cannot be excluded from these matrices alone.
- No clump/melanophage-specific annotation is available. Atlas Macrophage and native-adult Marco are reported without relabeling.
- The native-adult object has no separate iris pigment epithelium population. Anterior and posterior iris pigment epithelium are quantified only from the atlas, kept separate from uveal melanocytes.
- Atlas pooled donor labels are mixtures, not independent biological donors. Individual-donor ranges exclude pooled labels.
- Only 4590 author-annotated native-adult cells were assigned cell types from 6534 deposited filtered barcodes. SEAM organoid/fetal-model samples were excluded.
- Raw-versus-Seurat library-total discrepancies are preserved in geo_adult_iris_audit_summary.json; deposited raw counts were used for normalization.
- These transcriptomic summaries do not measure protein, enzyme activity, clinical efficacy, or clinical safety.

## Interpretation boundaries

- Donor imbalance is large: atlas uveal melanocyte individual donors contribute 2814, 354, 1731, and 4140 cells; adult M-Str donors contribute 2943, 741, and 119 cells. Pooled atlas labels are mixtures and are excluded from individual-donor ranges.
- Annotated-population transcript detection is not proof of cell-intrinsic expression: ambient RNA, doublets, pigment ingestion, and annotation error cannot be excluded; sequencing depth and donor composition also differ between tracks.
- Clump/melanophage cells are not separately annotated; atlas Macrophage and native-adult Marco are reported only under their author labels and are not relabeled.
- Fetal, SEAM organoid, and posterior/other states are not substitutes for adult anterior stroma; atlas Iris_APE and Iris_PPE are kept separate from uveal melanocytes, and the native-adult object has no separate iris pigment epithelium population.
- Zero detection is non-detection only, reflecting raw count = 0 with sampling/dropout; it is not evidence of absent biology.
- Nuclei versus whole-cell values are labelled by track and are not biological fold changes.

## Claim boundary

**Claim boundary: transcript detection summaries only; no protein, enzyme activity or function, clinical efficacy, clinical safety, reversibility, pharmacokinetics, dose/regimen, or clinical-readiness claim; nuclei and whole-cell values are not biological fold changes.**

## Sources and packet layout

- CELLxGENE collection: https://cellxgene.cziscience.com/collections/63d03351-06be-478e-a0db-f7a653b6b19b
- Normal iris dataset version: `172f5704-8ec1-4f79-bf2c-88fdd19338eb`; download URL and SHA-256 are pinned in `source_provenance.json` and `artifact_manifest.json`.
- Native adult article: https://pmc.ncbi.nlm.nih.gov/articles/PMC12660382/ ; DOI `10.1038/s41467-025-65653-8`; GEO `GSE297613`; BioProject `PRJNA1265260`.
- Direct PMC HTML returned a reCAPTCHA and Nature returned an authentication redirect (not followed); full JATS XML: https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12660382/fullTextXML
- Immutable compact aggregates/source metadata/scripts: `analysis/bace-human-iris-expression-raw-2026-12-17` (external manifest and download hashes in `artifact_manifest.json` and `artifact_manifest.json.sha256`).
- Derived receipt/provenance/report: `analysis/bace-human-iris-expression-run-2026-12-17`.
