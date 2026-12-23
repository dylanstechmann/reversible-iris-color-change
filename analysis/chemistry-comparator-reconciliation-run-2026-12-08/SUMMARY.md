# Chemistry comparator reconciliation (2026-12-08)

> Deterministic in-silico recomputation only. No wet-lab or clinical validity is claimed;
> `affinity_predicted: false` and no measured rates are produced.

Additive corrected comparator set for the two medium findings in
[`docs/WAVE1_4_ADVERSARIAL_AUDIT.md`](../../docs/WAVE1_4_ADVERSARIAL_AUDIT.md) §1.2 and §1.6.
The archived `ocular-prodrug-library-2026-12-06` and `structural-modeling-2026-12-06`
artifacts are preserved byte-identically; this run stores corrected values and per-row deltas.

## Method

- All `11` MST references loaded from `identities.csv`, cross-checked against `binding_benchmark_inputs.json` (fail closed unless exactly `11`).
- Morgan Tanimoto radius `2`, `2048` bits, chirality false; `29` library + `22` follow-up structures.
- Heavy-atom ETKDGv3 + MMFF94s descriptors, seed `20261206`, 400 MMFF iterations; canonical oxetane KT-939 `CC1(C(=O)Nc2nc(-c3ccc(O)cc3O)cs2)COC1`.

## Corrected headline values

| Check | Corrected value | Archived value |
| --- | --- | --- |
| `dipivefrin_ref` nearest MST reference | `0.2381` `nadolol` | `0.203` `propranolol` |
| `kt939_bis_pivalate` nearest MST reference | `0.1529` `timolol` | `0.141` `penicillin G` |
| `kt939` heavy atoms / max span | `21` / `12.50 Å` | `20` / `12.32 Å` |
| `kt939_diacetate` heavy atoms / max span | `27` / `14.74 Å` | `26` / `15.68 Å` |

## Rows shifted versus the archive (12 metric changes, 2 nearest-reference shifts)

| Panel | ID | Metric | Archived | Recomputed | Delta |
| --- | --- | --- | --- | --- | --- |
| `mst_all11` | `dipivefrin_ref` | `max_mst_morgan_tanimoto` | `0.203000` | `0.238095` | `+0.035095` |
| `mst_all11` | `dipivefrin_ref` | `nearest_mst_ref` | `propranolol` | `nadolol` | `` |
| `mst_all11` | `kt939_bis_pivalate` | `max_mst_morgan_tanimoto` | `0.141000` | `0.152941` | `+0.011941` |
| `mst_all11` | `kt939_bis_pivalate` | `nearest_mst_ref` | `penicillin G` | `timolol` | `` |
| `structural_panel_oxetane` | `kt939` | `heavy_atoms` | `20.000000` | `21.000000` | `+1.000000` |
| `structural_panel_oxetane` | `kt939` | `rdkit_3d_max_span_A` | `12.320000` | `12.497881` | `+0.177881` |
| `structural_panel_oxetane` | `kt939` | `rdkit_3d_rg_A` | `3.930000` | `3.968706` | `+0.038706` |
| `structural_panel_oxetane` | `kt939` | `span_delta_vs_thiamidol_A` | `-0.150000` | `0.028071` | `+0.178071` |
| `structural_panel_oxetane` | `kt939_diacetate` | `heavy_atoms` | `26.000000` | `27.000000` | `+1.000000` |
| `structural_panel_oxetane` | `kt939_diacetate` | `rdkit_3d_max_span_A` | `15.680000` | `14.741622` | `-0.938378` |
| `structural_panel_oxetane` | `kt939_diacetate` | `rdkit_3d_rg_A` | `4.620000` | `4.600337` | `-0.019663` |
| `structural_panel_oxetane` | `kt939_diacetate` | `span_delta_vs_thiamidol_A` | `3.210000` | `2.271813` | `-0.938187` |

## Files

- `mst_all11_tanimoto.csv`: all 51 structures × 11 reference similarities, max and nearest reference.
- `structural_panel_oxetane.csv`: corrected 7-compound heavy-atom descriptor panel.
- `comparison_deltas.csv`: machine-readable archived-vs-recomputed deltas (all rows, `changed` flag).
- `summary.json`: counts, expected-value assertions, and scope flags.
- `receipt.json`: script SHA-256, input pins, versions, seed, and output hashes.

## Scope caveats

- Morgan similarity is a 2D structural proxy only; it is not an affinity predictor.
- 3D descriptors use one deterministic ETKDGv3 embedding per compound; they are not an ensemble or a docking score.
- Archived reports keep their original values; cite this run for the corrected comparator numbers.
