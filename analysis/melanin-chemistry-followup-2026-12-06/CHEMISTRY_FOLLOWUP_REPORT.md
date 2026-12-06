# Computational chemistry and experimental target-structure readiness follow-up (2026-12-06)

*Generated 2026-12-06 using RDKit `2026.09.3` and RCSB PDB REST/mmCIF records. Personal hobby and learning project; AI-run computation pending owner and scientific review. No docking scores were fabricated, and no binding affinity, corneal permeability, or clinical suitability is established.*

## 1. Experimental target structure readiness (RCSB PDB)

| Target | UniProt | RCSB entries | Audited PDB IDs | Readiness verdict | Direct iris docking ready? |
| --- | --- | ---: | --- | --- | --- |
| `MC1R` | `Q01726` | 5 | 7F4D, 7F4F, 7F4H, 7F4I, 9K3P | `active_Gs_and_constitutive_Gs_cryoEM_only_no_inactive_antagonist_state` | `False` |
| `TYR` | `P14679` | 1 | 7RK7 | `unsuitable_no_catalytic_structure_only_HLA_peptide_7RK7` | `False` |
| `TYRP1` | `P17643` | 13 | 5M8L, 5M8Q, 9EY5, 9EY7 | `experimental_homolog_Zn_active_site_not_Cu_TYR` | `False` |
| `OCA2` | `Q04671` | 0 | none | `no_experimental_structure_alphafold_only` | `False` |
| `KIT` | `P10721` | 67 | 1T46 | `experimental_ligand_bound_crystal_available` | `True` |
| `EDNRB` | `P24530` | 17 | 5XPR | `experimental_ligand_bound_crystal_available` | `True` |

### Key structural takeaways from experimental mmCIF contact analysis (<= 4.0 A heavy atoms)

- **Why SHU9119 is NOT an MC1R antagonist (`7F4H` vs `7F4I`):** Both afamelanotide (`7F4H`, 23 receptor contact residues) and SHU9119 (`7F4I`, 20 contact residues) sit inside the **active, Gs-coupled human MC1R orthosteric pocket** sharing 18 contact residues and coordinating the same `Ca2+` cofactor bridge (`GLU94(R):2.39A, ASP121(R):2.45A, ASP117(R):2.49A`). This structurally explains why D-Nal(2') substitution alone converts melanotan II into an MC3R/MC4R antagonist while leaving MC1R activated, and why selective MC1R antagonists (`LTT1-44`) require additional positional changes.
- **Constitutive MC1R signaling (`9K3P`, Aug 2025):** `9K3P` resolves the **unliganded human MC1R–Gs complex** at 2.98 A (0 orthosteric ligand atoms; active Gs bound), directly demonstrating basal ligand-independent MC1R signaling. Any future MC1R-targeted depigmentation peptide would therefore need **inverse agonism** (like ASIP), not merely neutral competitive antagonism.
- **Human TYR still lacks an experimental catalytic structure (`7RK7` rejected):** RCSB still lists only `7RK7` (a 9-residue HLA-presented peptide). Human **TYRP1** (`5M8Q` kojic acid: 42 contacts; `9EY5` (S)-2,4-DOPA: 10 contacts; `9EY7` (R)-2,4-DOPA: 11 contacts) provides the closest experimental human resorcinol-like catalytic pocket, but uses **Zn2+** rather than TYR's dinuclear **Cu2+** site—so TYRP1 coordinates inform active-site geometry without substituting for a prepared Cu-TYR receptor.
- **EDNRB & KIT are structurally resolved (`5XPR`, `1T46`):** Reflecting the GSE199013 finding of 85.29% `EDNRB` detection in anterior stromal `Uveal_Melanocyte` vs 7.44% in posterior `Iris_PPE`, `5XPR` resolves bosentan inside human ETB (17 contacts), and `1T46` resolves imatinib inside human KIT (22 contacts). Both remain high-risk systemic classes (vascular/hepatotoxicity; oncology kinase toxicity).

## 2. Extended Track A & Track B descriptors, 3D conformers, and prodrug deltas

| Compound | Track | MW | cLogP | TPSA | HBD | QED | Basic/Guan | 3D Rg (A) | Max MST Morgan | Nearest MST ref |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `thiamidol` | `Track_A_ref` | 278.3 | 2.82 | 82.5 | 3 | 0.81 | 0 | 3.87 | 0.151 | atropine |
| `kt939` | `Track_A_ref` | 306.3 | 2.20 | 91.7 | 3 | 0.81 | 0 | 3.90 | 0.176 | penicillin G |
| `thiamidol_diacetate` | `Track_A_prodrug` | 362.4 | 3.26 | 94.6 | 1 | 0.65 | 0 | 4.43 | 0.179 | propranolol |
| `thiamidol_dipivalate` | `Track_A_prodrug` | 446.6 | 5.31 | 94.6 | 1 | 0.49 | 0 | 4.89 | 0.169 | propranolol |
| `kt939_diacetate` | `Track_A_prodrug` | 390.4 | 2.64 | 103.8 | 1 | 0.62 | 0 | 4.68 | 0.157 | terazosin |
| `4_butylresorcinol` | `Track_A_ref` | 166.2 | 2.44 | 40.5 | 2 | 0.72 | 0 | 2.90 | 0.152 | chloroquine |
| `4_butylresorcinol_diacetate` | `Track_A_prodrug` | 250.3 | 2.88 | 52.6 | 0 | 0.59 | 0 | 3.45 | 0.150 | atropine |
| `phenylethyl_resorcinol` | `Track_A_ref` | 214.3 | 3.25 | 40.5 | 2 | 0.81 | 0 | 3.04 | 0.231 | atropine |
| `4_hexylresorcinol` | `Track_A_ref` | 194.3 | 3.22 | 40.5 | 2 | 0.71 | 0 | 3.63 | 0.129 | chloroquine |
| `oxyresveratrol` | `Track_A_ref` | 244.2 | 2.68 | 80.9 | 4 | 0.61 | 0 | 3.89 | 0.147 | quinidine |
| `isoliquiritigenin` | `Track_A_ref` | 256.3 | 2.70 | 77.8 | 3 | 0.58 | 0 | 4.15 | 0.119 | atropine |
| `thiamidol_cationic_amide` | `Track_A_melanin_depot` | 321.4 | 2.50 | 85.7 | 3 | 0.76 | 1 | 4.27 | 0.171 | methotrexate |
| `metyrosine` | `Track_A_precedent` | 195.2 | 0.74 | 83.5 | 3 | 0.66 | 1 | 2.79 | 0.190 | penicillin G |
| `hydroquinone` | `Excluded_cytotoxic` | 110.1 | 1.10 | 40.5 | 2 | 0.49 | 0 | 1.97 | 0.103 | propranolol |
| `monobenzone` | `Excluded_cytotoxic` | 200.2 | 2.97 | 29.5 | 1 | 0.82 | 0 | 3.52 | 0.188 | propranolol |
| `phenylthiourea` | `Excluded_tool` | 152.2 | 1.34 | 38.0 | 2 | 0.60 | 0 | 2.58 | 0.149 | propranolol |
| `tranexamic_acid` | `Track_B_skin_only` | 157.2 | 0.84 | 63.3 | 2 | 0.62 | 1 | 2.49 | 0.160 | atropine |
| `azelaic_acid` | `Track_A_ref` | 188.2 | 1.89 | 74.6 | 2 | 0.57 | 0 | 4.07 | 0.129 | methotrexate |
| `bosentan` | `Track_B_EDNRB_context` | 551.6 | 4.20 | 145.7 | 2 | 0.29 | 0 | 4.29 | 0.192 | papaverine |
| `ltt1_44_mc1r_antagonist` | `Track_B_peptide` | 841.8 | 0.20 | 283.3 | 11 | 0.03 | 2 | n/a (pep) | 0.163 | propranolol |
| `pan_mcr_tetrapeptide` | `Track_B_peptide` | 799.7 | 0.68 | 247.4 | 9 | 0.04 | 2 | n/a (pep) | 0.155 | propranolol |
| `nonapeptide_1_free_nterm` | `Track_B_peptide` | 1206.5 | 0.70 | 388.0 | 13 | 0.02 | 3 | n/a (pep) | 0.149 | penicillin G |

### Prodrug masking deltas & peptide correction

- **Thiamidol -> `thiamidol_diacetate`:** ΔMW `+84.08`, ΔcLogP `+0.44`, ΔTPSA `+12.14`, **ΔHBD `-2`** (3 -> 1). **`kt939` -> `kt939_diacetate`:** ΔcLogP `+0.44`, ΔHBD `-2` (3 -> 1). **`thiamidol_dipivalate`** pushes cLogP to `5.31` (depot lipophilicity, hydrolysis-rate risk).
- **Melanin-binding domain coverage:** Every Track A prodrug, parent, and even the cationic-amine probe (`thiamidol_cationic_amide`: max Morgan Tanimoto `0.171` to `methotrexate`) sits **outside** the structural neighborhood of the 11 measured MST melanin-binding references. Similarity does not predict affinity; melanin retention must be measured directly (e.g., equilibrium dialysis / MST) rather than extrapolated from basic-amine count alone.
- **Nonapeptide-1 MW correction:** Modeling free-N-terminus `H-Met-Pro-DPhe-Arg-DTrp-Phe-Lys-Pro-Val-NH2` yields **MW `1206.53` Da** (TPSA `388.0` A^2, HBD `13`), correcting the prior +42 Da N-acetylated approximation (`1248.6` Da). All three Track B peptides remain far outside passive blood-aqueous barrier heuristics (MW 800–1207 Da, TPSA 247–388 A^2).

![Chemistry permeability space and melanin-binding domain coverage](chemistry_followup_overview.svg)

## 3. Additive virtual-cell extension fixture pack

- Saved to [`virtual_cell_extension_requests.json`](virtual_cell_extension_requests.json) without modifying any pinned `settlement-007` files.
- Strictly bounded to `in_silico_or_synthetic_only`, `human_intervention_authorized: false`, and `confirmatory_claim_allowed: false`.
