# 2020 vs 2026 MST melanin-binding re-measurement

AI-run cross-source transcription and descriptive benchmark. No new experiment; no iris tissue; not a gate pass.

## Source and licence

Vanhanen et al., *Int J Pharm* 698 (2026) 126964, DOI [10.1016/j.ijpharm.2026.126964](https://doi.org/10.1016/j.ijpharm.2026.126964), PMID 42103108.
Pinned PDF `analysis/mst-cross-source-cache-2026-12-11/vanhanen2026_ijpharm_126964.pdf` SHA-256 `982fa2e8a86085a10985e9e6181406f91c89d66a91389b0691c231b3a7d09d6e`, 3933635 bytes, retrieved 2026-12-11T03:43:36Z.
Licence: CC BY 4.0 (eRepo dc.rights and PDF footer; repository parallel-publication note adds no restriction).
Locators: PDF page 6 (printed page 6), Table 2; PDF page 7 (printed page 7), Table 3.

## Extraction

Table 2 parsed 10 rows and Table 3 parsed 9 rows directly from the PDF pages; exact probe/shared/2026-only counts are enforced. Penicillin G run 3 is N/A and excluded; methotrexate is N/A; both papaverine modes are preserved. Extracted table text is in `source_pdf_table_text.txt`.

## Shared pairs (n=5 compounds)

| Compound | 2020 Kd (68% conf) | 2026 combined Kd | Ratio 2026/2020 | Direction | Run intervals overlapping |
| --- | ---: | ---: | ---: | --- | ---: |
| terazosin | 29 ± 28 | 10.17 | 0.351 | 2026_lower_kd_stronger | 3/3 |
| penicillin_g | 3.2 ± 7.6 | 34.24 | 10.700 | 2026_higher_kd_weaker | 1/2 |
| papaverine | 28 ± 23 | 53.37 | 1.906 | 2026_higher_kd_weaker | 3/3 |
| propranolol | 80 ± 92 | 157.9 | 1.974 | 2026_higher_kd_weaker | 3/3 |
| atropine | 912 ± 1318 | 742.4 | 0.814 | concordant_within_1.5x | 3/3 |

Geometric mean ratio 1.630 (bootstrap 95% CI 0.689–4.558, 10000/10000 valid resamples).
Bland–Altman log2 bias 0.705 (ratio 1.630); 95% limits -2.885 to 4.294 log2 (ratios 0.135–19.612).
Spearman rho 0.700 (bootstrap CI -0.667–1.000); Kendall tau-b 0.600 (CI -0.714–1.000).
Any-run 68% CI overlap: 5/5; all-run overlap: 4/5.
Papaverine IF mode-sensitivity ratio (same 2026 combined value): 1.906.

## Classification

Source-stated classes agree 5/5 after the transparent extreme→high and mixed→higher-class mappings; coarse agreement hides large numeric shifts.

| Compound | 2020 class | 2026 previous class | Agree |
| --- | --- | --- | --- |
| terazosin | extreme | High binder1,2 | True |
| penicillin_g | high | High binder2 | True |
| papaverine | high | High binder2 | True |
| propranolol | high | High / intermediate binder3 | True |
| atropine | intermediate | Intermediate binder1,2 | True |

Confusion matrix (2020 rows, 2026 columns): low [0, 0, 0], intermediate [0, 1, 0], high [0, 0, 4].

## Variability and neighbours

Run-level geometric SD factors are in `run_variability.csv`; the largest is 1.614×. Nearest-neighbour sensitivity adds three 2026-only structures to the 11 measured 2020 references under the existing parent/Morgan representation; 1 of 11 reference nearest neighbours change.

## Limits

- Not an independent method lineage: Hellinen 2020 and Vanhanen 2026 share senior authors, laboratory lineage, synthetic melanin supplier and core MST approach.
- Only five paired compounds; bootstrap intervals are percentile intervals from n=5 and are not calibrated coverage guarantees.
- The 2026 method changes the MNP preparation (TFF 30-50 kDa fraction), uses a different analysis mode for three of the five shared compounds and different time windows for all, so source differences and method differences are confounded.
- Table 3 values are combined three-run curve fits and are not per-run medians; the paper publishes no combined confidence interval.
- 2020 confidence values are source-reported 68% confidence values, often wider than the estimate; interval overlap is insensitive to large point shifts.
- The 2026 items are a single developer-affiliated study; no raw traces or per-point data are public (data on request).
- Classification levels are coarse and source-stated; agreement does not validate numeric equality. The extreme->high mapping is imposed for comparability only.
- Structural nearest-neighbour similarity is representation-specific and is not an affinity, exposure or iris prediction.
- No iris tissue, ocular pharmacokinetics, free-drug exposure or recovery/withdrawal endpoint is measured here.
- PubChem resolution is of the named parent, not the purchased salt, stereoisomer mixture or assay-pH species.

No significance test beyond the bootstrap intervals is claimed; the five compounds are not independent method lineages.
