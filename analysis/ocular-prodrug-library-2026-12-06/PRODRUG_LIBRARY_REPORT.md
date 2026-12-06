# Human-CES1/ESD/PON2 Resorcinyl-Thiazole Ocular Prodrug Screening Library (2026-12-06)

*Generated 2026-12-06 using RDKit `2026.09.3` (`ETKDGv3` + `MMFF94s`, `PAINS`/`BRENK` FilterCatalog). Personal hobby and learning project; AI-generated in-silico hypotheses (`in_silico_hypothesis_only`) pending owner and scientific review. No compound has been synthesized, and no corneal permeability or enzymatic hydrolysis rate has been measured.*

## Screening summary

- **Library size:** `29` total structures (`24` unsynthesized mono-/bis-prodrug designs around `thiamidol` and pinned oxetane `kt939`, plus 3 unmasked parents and 2 approved ophthalmic ester benchmarks: `dipivefrin` & `latanoprost`).
- **G0b ophthalmic-ester envelope pass count:** **`13/24`** designs satisfy all screening bounds (`MW <= 460`, `2.0 <= cLogP <= 4.3`, `TPSA <= 115`, `HBD <= 3`, `0 PAINS`, `0 basic amines`, excluding slow-cleavage carbamate controls and bulky bis-pivalates). Total `PAINS` alerts across all designs: `0`.
- **Melanin-binding domain check:** Maximum Morgan Tanimoto similarity to the pinned MST melanin-binding comparators across all `24` designs is **`0.188`** (all well outside the measured structural neighborhood; `affinity_predicted: false`).
- **Top-ranked G0b esterase-screen candidates (closest to approved ophthalmic ester midpoint without introducing basic-amine melanin-binding risk):**

| Rank | Candidate ID | Parent | Sub. | Class | MW | cLogP | TPSA | HBD | QED | Free OH | 3D span (Å) | Env. dist | PAINS/BRENK |
| ---: | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 1 | `thiamidol_bis_acetate` | `thiamidol` | `bis_2_4` | `short_acyl_ester` | 362.4 | 3.26 | 94.6 | 1 | 0.65 | 0 | 14.5 | 0.56 | 0/1 |
| 2 | `thiamidol_bis_propionate` | `thiamidol` | `bis_2_4` | `short_acyl_ester` | 390.5 | 4.04 | 94.6 | 1 | 0.57 | 0 | 14.1 | 0.64 | 0/1 |
| 3 | `thiamidol_mono4_ethyl_carbonate` | `thiamidol` | `mono4` | `soft_carbonate` | 350.4 | 3.65 | 97.8 | 2 | 0.63 | 1 | 16.4 | 0.72 | 0/1 |
| 4 | `thiamidol_mono4_propionate` | `thiamidol` | `mono4` | `short_acyl_ester` | 334.4 | 3.43 | 88.5 | 2 | 0.65 | 1 | 15.6 | 0.73 | 0/1 |
| 5 | `kt939_bis_propionate` | `kt939` | `bis_2_4` | `short_acyl_ester` | 418.5 | 3.42 | 103.8 | 1 | 0.54 | 0 | 15.2 | 0.79 | 0/1 |
| 6 | `kt939_mono4_propionate` | `kt939` | `mono4` | `short_acyl_ester` | 362.4 | 2.81 | 97.8 | 2 | 0.63 | 1 | 15.8 | 0.92 | 0/1 |
| 7 | `kt939_mono4_ethyl_carbonate` | `kt939` | `mono4` | `soft_carbonate` | 378.4 | 3.03 | 107.0 | 2 | 0.61 | 1 | 16.9 | 0.98 | 0/1 |
| 8 | `thiamidol_mono4_acetate` | `thiamidol` | `mono4` | `short_acyl_ester` | 320.4 | 3.04 | 88.5 | 2 | 0.67 | 1 | 14.6 | 1.01 | 0/1 |
| 9 | `thiamidol_mono2_acetate` | `thiamidol` | `mono2` | `short_acyl_ester` | 320.4 | 3.04 | 88.5 | 2 | 0.67 | 1 | 11.2 | 1.01 | 0/1 |
| 10 | `kt939_bis_isobutyrate` | `kt939` | `bis_2_4` | `branched_acyl_ester` | 446.5 | 3.91 | 103.8 | 1 | 0.51 | 0 | 16.1 | 1.07 | 0/1 |
| 11 | `kt939_bis_acetate` | `kt939` | `bis_2_4` | `short_acyl_ester` | 390.4 | 2.64 | 103.8 | 1 | 0.62 | 0 | 14.7 | 1.12 | 0/1 |
| 12 | `kt939_mono4_acetate` | `kt939` | `mono4` | `short_acyl_ester` | 348.4 | 2.42 | 97.8 | 2 | 0.65 | 1 | 14.7 | 1.30 | 0/1 |

## Benchmarks, controls & rejected classes (kept for calibration)

| ID | Class | MW | cLogP | TPSA | HBD | Basic N | Env. dist | Why benchmarked / flagged |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `dipivefrin_ref` | `approved_ophthalmic_prodrug` | 351.4 | 2.84 | 84.9 | 2 | 1 | 0.83 | Approved ophthalmic dipivalate diester drop (PubChem CID 3105) |
| `latanoprost_ref` | `approved_ophthalmic_prodrug` | 432.6 | 4.19 | 87.0 | 3 | 0 | 0.85 | Approved ophthalmic isopropyl ester drop (PubChem CID 5311221; CES1-activated) |
| `thiamidol_parent` | `unmasked_parent` | 278.3 | 2.82 | 82.5 | 3 | 0 | 1.58 | Reference reversible human TYR inhibitor (PubChem CID 71543007) |
| `kt939_parent` | `unmasked_parent` | 306.3 | 2.20 | 91.7 | 3 | 0 | 1.70 | Pinned oxetane resorcinyl-thiazole TYR inhibitor (Hou et al. 2025) |
| `4_butylresorcinol_parent` | `unmasked_parent` | 166.2 | 2.44 | 40.5 | 2 | 0 | 3.52 | Reference alkylresorcinol comparator (PubChem CID 205912) |
| `thiamidol_bis_isobutyrate` | `branched_acyl_ester` | 418.5 | 4.53 | 94.6 | 1 | 0 | 1.13 | DESIGN (unsynthesized): bis-isobutyrate of thiamidol; Moderately hindered ester; test |
| `thiamidol_bis_pivalate` | `bulky_pivalate_ester` | 446.6 | 5.31 | 94.6 | 1 | 0 | 1.96 | DESIGN (unsynthesized): bis-pivalate of thiamidol; Slow-hydrolysis / lipophilicity ce |
| `thiamidol_bis_ethyl_carbonate` | `soft_carbonate` | 422.5 | 4.48 | 113.0 | 1 | 0 | 1.51 | DESIGN (unsynthesized): bis-ethyl_carbonate of thiamidol; Ocular-cleavable carbonate  |
| `thiamidol_bis_isopropyl_carbonate` | `soft_carbonate` | 450.5 | 5.25 | 113.0 | 1 | 0 | 2.19 | DESIGN (unsynthesized): bis-isopropyl_carbonate of thiamidol; Branched soft carbonate |
| `thiamidol_bis_dimethyl_carbamate` | `carbamate_neg_control` | 420.5 | 3.53 | 101.1 | 1 | 0 | 0.70 | DESIGN (unsynthesized): bis-dimethyl_carbamate of thiamidol; Slow-hydrolysis / cholin |
| `thiamidol_mono4_L_valinate` | `amino_acid_ester` | 377.5 | 3.00 | 114.5 | 3 | 1 | 1.26 | DESIGN (unsynthesized): mono4-L_valinate of thiamidol; Solubilizing AA ester; introdu |
| `kt939_bis_pivalate` | `bulky_pivalate_ester` | 474.6 | 4.69 | 103.8 | 1 | 0 | 1.73 | DESIGN (unsynthesized): bis-pivalate of kt939; Slow-hydrolysis / lipophilicity ceilin |
| `kt939_bis_ethyl_carbonate` | `soft_carbonate` | 450.5 | 3.86 | 122.3 | 1 | 0 | 1.66 | DESIGN (unsynthesized): bis-ethyl_carbonate of kt939; Ocular-cleavable carbonate yiel |
| `kt939_bis_isopropyl_carbonate` | `soft_carbonate` | 478.5 | 4.63 | 122.3 | 1 | 0 | 2.13 | DESIGN (unsynthesized): bis-isopropyl_carbonate of kt939; Branched soft carbonate yie |
| `kt939_bis_dimethyl_carbamate` | `carbamate_neg_control` | 448.5 | 2.91 | 110.3 | 1 | 0 | 1.34 | DESIGN (unsynthesized): bis-dimethyl_carbamate of kt939; Slow-hydrolysis / cholineste |
| `kt939_mono4_L_valinate` | `amino_acid_ester` | 405.5 | 2.38 | 123.8 | 3 | 1 | 1.89 | DESIGN (unsynthesized): mono4-L_valinate of kt939; Solubilizing AA ester; introduces  |

![Ocular prodrug library property space and top G0b candidates](prodrug_library_overview.svg)

## Next experimental discriminator

- See [g0-g1-ocular-esterase-prodrug-addendum.md](../../research/g0-g1-ocular-esterase-prodrug-addendum.md) for the proposed pre-G1 **Gate G0b** human cornea + human iris-ciliary body homogenate unmasking screen (explicitly avoiding rabbit-only `AADAC`-mediated false positives per Hammid 2022 / Li 2025).
