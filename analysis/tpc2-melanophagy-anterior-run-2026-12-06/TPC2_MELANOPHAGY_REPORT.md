# TPC2/OCA2 Melanosomal-pH, Melanophagy & Anterior-Stroma Target Audit (2026-12-06)

*Generated 2026-12-06 from experimental RCSB cryo-EM structures (`6NQ0`, `6NQ1`, `6NQ2`, `8OUO` human TPC2; `5WJ5`, `6E7Z`, `7MGL`, `9EKS` human TRPML1) and cached adult human iris snRNA-seq (`GSE199013`, 57,422 primary nuclei, `36/36` pinned anchor counts matched exactly). Personal hobby and learning project; AI-run computation pending owner and scientific review.*

## 1. Experimental cryo-EM channel readiness (`TPC2` & `TRPML1`) vs zero-PDB targets

| Target | UniProt | Audited PDB IDs | Ligand / State | Direct contacts (≤4.0 Å) | Readiness verdict |
| --- | --- | --- | --- | ---: | --- |
| `TPC2` | `Q8NHX9` | `6NQ0` | `EUJ (PI(3,5)P2_open)` | 12 | `experimental_cryoEM_available` |
| `TPC2` | `Q8NHX9` | `6NQ1` | `apo_closed` | 0 | `experimental_cryoEM_available` |
| `TPC2` | `Q8NHX9` | `6NQ2` | `EUJ (PI(3,5)P2_closed)` | 7 | `experimental_cryoEM_available` |
| `TPC2` | `Q8NHX9` | `8OUO` | `W4E (antagonist_(S)-SG-094)` | 7 | `experimental_cryoEM_available` |
| `TRPML1` | `Q9GZU1` | `5WJ5` | `apo_closed` | 0 | `experimental_cryoEM_available` |
| `TRPML1` | `Q9GZU1` | `6E7Z` | `AQV (agonist_ML-SA1_plus_PI35P2)` | 7 | `experimental_cryoEM_available` |
| `TRPML1` | `Q9GZU1` | `7MGL` | `ZB4 (antagonist_ML-SI3)` | 13 | `experimental_cryoEM_available` |
| `TRPML1` | `Q9GZU1` | `9EKS` | `A1BI6 (agonist_ML2-SA1)` | 10 | `experimental_cryoEM_available` |
| `OCA2` | `Q04671` | `none` | `0 RCSB entries` | 0 | `no_experimental_structure_alphafold_only` |
| `SLC45A2` | `Q9UMX9` | `none` | `0 RCSB entries` | 0 | `no_experimental_structure_alphafold_only` |
| `GPRC5B` | `Q9NZH0` | `none` | `0 RCSB entries` | 0 | `no_experimental_structure_alphafold_only` |

### Structural gating & binding-site takeaways

- **Human TPC2 (`8OUO` antagonist `(S)-SG-094` vs `6NQ0`/`6NQ2` `PI(3,5)P2`):** `(S)-SG-094` (`W4E`, `7` contact residues) and endogenous agonist `PI(3,5)P2` (`EUJ`, `12` contact residues) occupy **completely distinct sites** (`shared_residues: []`, `distinct_binding_sites: True`), with `(S)-SG-094` wedging directly into the central pore/S6 gate (`6NQ0` open `V652` A↔B Cα = `11.88` Å vs `8OUO` inhibited `11.52` Å and `6NQ1` apo closed `11.69` Å).
- **Human TRPML1 (`6E7Z` agonist `ML-SA1`, `9EKS` agonist `ML2-SA1`, `7MGL` antagonist `ML-SI3`):** Agonists (`ML-SA1`: `7` residues; `ML2-SA1`: `10` residues) and antagonist (`ML-SI3`: `13` residues) share **`6` overlapping S5–S6 pocket residues** (`ALA433, CYS429, ILE468, PHE513, TYR436, TYR507`), explaining competitive agonist/antagonist modulation of the melanophagy `TRPML1–TFEB` axis.

## 2. Registered TPC2 & TRPML1 small-molecule modulator RDKit audit

| Compound | Role | PubChem CID | MW | cLogP | TPSA | HBD | QED | Basic amines | PAINS | BRENK |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `TPC2-A1-P` | `TPC2_agonist_pigment_down` | 154730265 | 460.3 | 6.40 | 51.5 | 1 | 0.56 | 0 | 0 | 0 |
| `tetrandrine` | `TPC2_blocker_pigment_up` | 73078 | 622.8 | 7.16 | 61.9 | 0 | 0.24 | 2 | 0 | 0 |
| `naringenin` | `TPC2_blocker_pigment_up` | 439246 | 272.3 | 2.51 | 87.0 | 3 | 0.74 | 0 | 0 | 0 |
| `verapamil` | `TPC2_blocker_comparator` | 2520 | 454.6 | 5.09 | 64.0 | 0 | 0.42 | 1 | 0 | 0 |
| `ML-SA1` | `TRPML1_agonist_melanophagy` | 2880983 | 362.4 | 3.60 | 57.7 | 0 | 0.77 | 0 | 0 | 1 |
| `ML-SI3` | `TRPML1_antagonist_control` | 23604942 | 429.6 | 3.11 | 61.9 | 1 | 0.77 | 1 | 0 | 0 |

## 3. GSE199013 melanosomal-pH, melanophagy & anterior-stroma engineering buckets

| Gene | Bucket | Uveal_Mel% | Iris_PPE% | Iris_APE% | Vasc_Endo% | Schwann% | Lymphocyte% | Ant / PPE |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `PAX3` | `transcriptional_promoter_enhancer` | 93.74% | 4.24% | 4.34% | 7.02% | 14.05% | 8.57% | 22.1x |
| `IRF4` | `transcriptional_promoter_enhancer` | 31.52% | 1.17% | 1.04% | 1.75% | 0.48% | 5.71% | 27.0x |
| `SOX10` | `transcriptional_promoter_enhancer` | 68.97% | 5.42% | 3.46% | 5.26% | 57.03% | 7.14% | 12.7x |
| `CDH1` | `plasma_membrane_surface` | 49.00% | 3.97% | 3.77% | 1.75% | 4.20% | 4.29% | 12.3x |
| `GPRC5B` | `plasma_membrane_surface` | 38.86% | 9.81% | 6.57% | 8.77% | 3.23% | 5.71% | 4.0x |
| `ABCC11` | `plasma_membrane_surface` | 62.21% | 6.77% | 6.31% | 7.02% | 4.36% | 5.71% | 9.2x |
| `CD48` | `plasma_membrane_surface` | 52.22% | 1.39% | 1.14% | 7.02% | 2.10% | 12.86% | 37.5x |
| `TPCN2` | `melanosomal_pH_target` | 8.73% | 0.93% | 1.40% | 0.00% | 3.23% | 2.86% | 9.4x |
| `MCOLN1` | `melanophagy_disposal_target` | 4.97% | 4.69% | 3.53% | 7.02% | 3.23% | 0.71% | 1.1x |

### Additional compartment detection highlights (`GSE199013`)

- **Melanosomal pH / ion channels:** `TPCN2` is detected at `8.73%` in `Uveal_Melanocyte` vs `0.93%` in `Iris_PPE` (low-copy ion-channel snRNA-seq dropout caveat applies, analogous to `MC1R`/`KIT` — distinct from abundant `OCA2` `54.66%` / `87.36%`, `SLC45A2` `19.32%` / `31.03%`, `SLC24A5` `25.74%` / `51.04%`, `MFSD12` `13.58%` / `14.71%`).
- **Melanophagy / disposal axis (`ITPR2`–`MCOLN1`–`TFEB` & `OPTN`–`RCHY1`–`TBK1`):** `ITPR2` (`32.76%` anterior vs `47.13%` PPE), `MCOLN1` (`4.97%` vs `4.69%`), `TFEB` (`6.19%` vs `11.46%`), `OPTN` (`35.92%` vs `25.03%`), `TBK1` (`28.02%` vs `23.27%`), `RCHY1` (`5.93%` vs `19.58%`). None are anterior-stroma-restricted — disposal pharmacology requires local/targeted control to protect posterior IPE.
- **Neural-crest transcriptional selectivity vs surface targeting:** `PAX3` (`93.74%` vs `4.24%` PPE), `SOX10` (`68.97%` vs `5.42%` PPE, Schwann `57.03%`), and `IRF4` (`31.52%` vs `1.17%` PPE) provide strong transcriptional/enhancer selectivity hypotheses, while `CDH1` (`49.00%` vs `3.97%` PPE, `Vasc_Endo` `1.75%`), `ABCC11` (`62.21%`), and `GPRC5B` (`38.86%`) nominate plasma-membrane targets that avoid `EDNRB`'s `45.61%` vascular-endothelium liability.

![TPC2/TRPML1 cryo-EM pore gate and GSE199013 23-gene screen](tpc2_melanophagy_overview.svg)
