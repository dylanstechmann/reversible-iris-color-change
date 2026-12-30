# Wave 32: Local CPU 10 ps Native-Control MD Smoke Test (2026-12-29)

*AI-assisted computational smoke test for a personal hobby and learning project (Work Package B). All 11 cases executed strictly on local CPU (`$0` spend, `0` Colab compute units, `0` GPU launches). Distance contacts are not H-bond validation. A stable local CPU trajectory is a topology and stability smoke test only and is not native-recognition evidence. All 19 upstream Wave 13 structural blockers and failed Wave 27/28 native docking controls remain open; `native_gate_cleared=false`, `candidate_promotion_allowed=false`, `gpu_launch_allowed=false`, `wet_lab_ready=false`, `animal_ready=false`, `clinical_claim=false`.*

## Execution Summary

- **Overall smoke status:** `local_cpu_smoke_passed_stage_c_review_required` (`11/11` cases passed all predeclared topology, minimization, and 10 ps NPT stability gates)
- **Reviewed Wave 31 manifest SHA-256:** `14963a4174703686d0731654268fdaa1368e9ad5d7518709d3d739df7179468a`
- **Work Package A owner decision SHA-256:** `d6c6b7f5b4326bafc623c3b5b8815eb4c4d0d57edc288fe0c1fef0c7e3989aeb`
- **Force-field & runtime:** `AMBER ff14SB` + `TIP3P` + `0.15 M NaCl` + `OpenFF 2.2.0 (Sage)` + `AmberTools 26.0` `AM1-BCC` in isolated `conda-forge` env (`OpenMM 8.6.1` CPU platform; `.venv` untouched)
- **Protocol:** Option A neutral `ACE`/`NME`-capped deposited segments (`0` invented loop atoms, planar `sp2` amide caps, rotamer-cleared rebuilt partial sidechains with immutable deposited coordinates), rhombic dodecahedron `TIP3P` box (`1.0 nm` padding, `0.15 M NaCl`), pre-minimization heavy-atom clash gate (`< 1.5 A` excluding <= 3 bonds), energy minimization (`OpenMM L-BFGS` + exact Lagrange constraint-projected `FIRE` polish, `proj_maxF < 100.0 kJ/(mol*nm)`; raw unconstrained `getForces()` including rigid `SETTLE`/`HBonds` internal bond forces is also logged in `smoke_summary.json`), `2 ps` NVT + `10 ps` NPT (`2 fs`, `300 K`, `1 bar`, seed `20261215`).

## Per-Case Topology, Minimization, and 10 ps NPT Smoke Results

| Case ID | Atoms | CYX | Net Q | Pre-Min Clashes (<1.5 A) | Min Max Force (kJ/mol/nm) | NPT ps | Final Temp (K) | Final Density (g/cm3) | Final 66F CA-RMSD (A) | Final 6 Contacts (<=4 A) | EDO403 H2O (<=4 A) | Smoke Gate |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `7D2V_A__D1_ASH__D2_ASP__66F_0__wet` | 41136 | 3/3 | 0.0000 | 0 | 84.80 | 10/10 | 300.8 | 1.0351 | 0.944 | 6/6 | n/a | PASS |
| `7D2V_A__D1_ASP__D2_ASP__66F_plus1__wet` | 40470 | 3/3 | 0.0000 | 0 | 83.91 | 10/10 | 301.0 | 1.0336 | 0.721 | 6/6 | n/a | PASS |
| `7D2V_A__D1_ASP__D2_ASP__66F_0__wet` | 40482 | 3/3 | 0.0000 | 0 | 82.91 | 10/10 | 300.2 | 1.0343 | 0.453 | 6/6 | n/a | PASS |
| `7D5B_AA__D1_ASH__D2_ASP__66F_0__wet` | 52091 | 3/3 | 0.0000 | 0 | 83.13 | 10/10 | 301.7 | 1.0243 | 0.744 | 6/6 | 4 | PASS |
| `7D5B_AA__D1_ASP__D2_ASP__66F_plus1__wet` | 53476 | 3/3 | 0.0000 | 0 | 83.87 | 10/10 | 302.1 | 1.0237 | 0.539 | 6/6 | 4 | PASS |
| `7D5B_AA__D1_ASP__D2_ASP__66F_0__wet` | 53473 | 3/3 | 0.0000 | 0 | 84.98 | 10/10 | 299.6 | 1.0237 | 1.167 | 5/6 | 5 | PASS |
| `7D5B_BB__D1_ASH__D2_ASP__66F_0__wet` | 53110 | 3/3 | 0.0000 | 0 | 80.97 | 10/10 | 299.6 | 1.0214 | 1.712 | 5/6 | 5 | PASS |
| `7D5B_BB__D1_ASP__D2_ASP__66F_plus1__wet` | 52103 | 3/3 | 0.0000 | 0 | 82.82 | 10/10 | 298.1 | 1.0267 | 0.541 | 6/6 | 3 | PASS |
| `7D5B_BB__D1_ASP__D2_ASP__66F_0__wet` | 52223 | 3/3 | 0.0000 | 0 | 83.78 | 10/10 | 302.2 | 1.0266 | 0.782 | 4/6 | 5 | PASS |
| `7D5B_AA_chainD__D1_ASH__D2_ASP__66F_0__wet` | 88835 | 3/3 | 0.0000 | 0 | 83.82 | 10/10 | 298.6 | 1.0156 | 0.691 | 5/6 | 4 | PASS |
| `7D5B_AA__D1_ASH__D2_ASP__66F_0__dry` | 45199 | 3/3 | 0.0000 | 0 | 84.46 | 10/10 | 300.7 | 1.0294 | 2.409 | 3/6 | 5 | PASS |

## Scientific & Diagnostic Observations (Smoke-Only, Not Native-Recognition Evidence)

- **Crystallographic water retention vs. dry negative control (`A4`):** Retaining full-occupancy Chain-A crystallographic waters (`7D5B_AA__D1_ASH__D2_ASP__66F_0__wet`) held `66F` near the deposited pose (`0.744 A` CA-aligned RMSD, `6/6` catalytic contacts `<= 4.0 A`), whereas stripping crystallographic waters before bulk solvation (`7D5B_AA__D1_ASH__D2_ASP__66F_0__dry`) caused rapid ligand drift (`2.409 A` RMSD, `3/6` contacts) within 10 ps NPT.
- **Protonation-state contrast (`A5`):** Both protonated dyad/ligand microstates (`D1_ASH__D2_ASP__66F_0` and `D1_ASP__D2_ASP__66F_plus1`) held `6/6` catalytic contacts on `7D2V` and `7D5B AA` (and `66F_plus1` also held `6/6` on `7D5B BB` at `0.541 A`), whereas the archival Wave 27/28 dianionic baseline (`D1_ASP__D2_ASP__66F_0`) dropped to `5/6` on `7D5B AA` and `4/6` on `7D5B BB`.
- **EDO403 pocket hydration (`A4`):** Stripping `EDO403` from `7D5B` allowed `3`–`5` water oxygens to hydrate within `4.0 A` of the deposited `EDO403` centroid across all `8` `7D5B` cases by 10 ps NPT.
- **First-attempt `7D5B_AA_chainD` NaN disclosure & equilibration note:** An initial 4-worker parallel attempt encountered a late-NPT (`5`–`10 ps`) coordinate NaN on `7D5B_AA_chainD` (`88,802` atoms) under unseeded `Modeller.addSolvent` water/ion placement, which also revealed an unhandled NaN error in `PDBFile.writeFile`. After adding a non-finite guard around `PDBFile.writeFile` (without relaxing any protocol parameter, seed, or cutoff), `7D5B_AA_chainD` completed `10/10 ps` NPT cleanly. Because unrestrained `2 fs` NPT immediately following `2 ps` NVT showed sensitivity on the `~89k`-atom two-chain complex, any future Stage C multi-nanosecond protocol should incorporate staged heavy-atom-restrained NVT->NPT equilibration.

## Boundaries and Stage C Handoff

- **No gate relaxed or cleared:** The unchanged Wave 27/28 diagnostic criteria (`<= 2.0 A` RMSD and `6/6` catalytic contacts `<= 4.0 A`) are reported purely as short-trajectory diagnostics; 10 ps NPT stability tests numerical/topological soundness only.
- **Additive manifest boundary:** The Wave 32 manifest is intentionally named `smoke_manifest.json` so historical unified `14/85/21` wave-receipt accounting (`analysis/verify_wave_receipts.py`) remains completely untouched.
- **Stage C GPU review gate remains blocked (`gpu_launch_allowed=false`):** Any future Colab/GPU nanosecond production run requires separate owner review of this Wave 32 manifest, an explicit written scope/budget ceiling, and live pre-run `colab` usage/session provenance checks.
- **Scratch trajectories outside git:** Full solvated final PDB coordinates were written outside git and pinned by SHA-256 in `smoke_summary.json`.
