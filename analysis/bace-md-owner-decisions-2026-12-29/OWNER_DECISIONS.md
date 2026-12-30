# Work Package A: BACE1/BACE2 Native-Control MD Owner Decisions (2026-12-29)

*Owner-recorded computational policy decisions for a personal hobby and learning project (AI-assisted analysis and documentation). This document records the owner's five selections requested by the [Wave 31 owner handoff](../bace-md-owner-handoff.md) to unblock the local CPU 10 ps smoke test (Work Package B / Wave 32). It does not record an MD result, clear any scientific gate, authorize a GPU or Colab run, or imply wet-lab, animal, or clinical readiness. Distance contacts are not H-bond validation. A stable local CPU trajectory is a topology and stability smoke test only and is not native-recognition evidence.*

## Reviewed Baseline Reference

- **Wave 31 draft dossier:** `analysis/bace-wave31-md-system-spec-run-2026-12-28/spec_manifest.json`
- **Pinned Wave 31 manifest SHA-256:** `14963a4174703686d0731654268fdaa1368e9ad5d7518709d3d739df7179468a`
- **Scope:** Native verubecestat (`66F`) controls only (`7D2V` BACE1, `7D5B` BACE2). Zero candidate compounds, zero GPU/Colab compute units, `$0` wet-lab spend.
- **Gate flags (all remain `false`):** `native_gate_cleared=false`, `candidate_promotion_allowed=false`, `gpu_launch_allowed=false`, `wet_lab_ready=false`, `animal_ready=false`, `clinical_claim=false`.

## Recorded Owner Decisions

1. **Gap and termini representation (both `7D2V` and `7D5B`):**
   - Selected **`option_a_neutral_capped_deposited_segments`** (zero invented loop coordinates; `modeled_internal_loop_atoms_allowed = 0`).
   - Retain only deposited observed polymer segments (`7D2V`: 2 segments `A:-5..156`, `A:169..385`; `7D5B`: 4 segments `A:13..175`, `A:183..285`, `A:288..322`, `A:330..397`) with neutral `ACE`/`NME` caps at every internal break and truncated terminus.
   - Rebuild only deposited partial-heavy sidechain atoms (`52` in `7D2V`; `55` + terminal `PRO397:OXT` in `7D5B`) and hydrogens, tagging every non-solvent atom with explicit provenance (`deposited_observed`, `rebuilt_sidechain`, or `added_cap_or_hydrogen`).
   - Explicitly preserve Wave 31 disulfide-adjacent break caveats (`7D2V:GLY156` adjacent to `CYS155-359`; `7D5B:A286-287`/`A323-329` straddling `CYS282-331`). Option B (`option_b_segregated_loop_modeled_full_construct`) is explicitly deferred, not discarded.

2. **Crystallographic partner (`7D5B` Chain D) and alternate-conformer states:**
   - Default to **monomeric Chain A** (stripping `7D5B` Chain D Xaperone) paired with an explicit **retained-Chain-D interface control** on `7D5B AA` (`112` residues `D:160..271`, neutral `ACE`/`NME` termini, altloc `A`, Chain-D heteroatoms and Chain-D waters stripped).
   - Initial smoke comparison covers **`7D2V_A`**, **`7D5B_AA`**, and **`7D5B_BB`** (remaining `13` non-binding-site Chain-A altlocs set to conformer `A`).
   - Explicitly deferred (not discarded): `7D5B_AB`, `7D5B_BA`, second-shell `MET168`/`GLN320` altloc sensitivity checks, and `A:75-163` weak restraint ablation.

3. **Crystallographic waters, `EDO403`, and `NA404` heteroatom policy:**
   - Retain **full-occupancy Chain-A crystallographic waters** (`231` in `7D2V`; `342` in `7D5B`, strictly excluding the `13` partial-occupancy waters). Any crystal water colliding `< 2.2 A` with newly added `ACE`/`NME` cap or rebuilt sidechain heavy atoms is removed deterministically before solvation and logged by residue ID.
   - Include `1` **stripped-water (`dry`) negative control** (`7D5B_AA__D1_ASH__D2_ASP__66F_0__dry`) in which crystallographic waters are removed prior to bulk `TIP3P` solvation.
   - Strip **`EDO403`** (`3.2877 A` from `66F`, heavy centroid `(23.1238, -11.4057, -20.0585) A`) and log explicit post-solvation and post-NPT pocket hydration (water count within `4.0 A` of centroid and minimum water-O distance).
   - Strip **`NA404`** by default while preserving its deposited metal-coordination annotations (`A:PRO39:O`, `A:ARG72:O`, `A:HOH572:O`, `A:HOH804:O`) and explicitly deferring the `NA404` retention sensitivity control. Strip `IOD501-503`, `GOL504-505`, and `CL402` into bulk `0.15 M NaCl`.

4. **Force-field stack, ligand parameterization, and isolated runtime:**
   - **Protein:** `AMBER ff14SB` (`amber14/protein.ff14SB.xml`, SHA-256 `d9f9779c09d67cd5f8bc657692f174ffab14c469dfd06d560ac1899fa7e976b8`) with explicit `CYX` disulfides (`7D2V`: `CYS155-359`, `CYS217-382`, `CYS269-319`; `7D5B`: `CYS171-371`, `CYS230-395`, `CYS282-331`) and neutral `ACE`/`NME` caps.
   - **Water & electrolyte:** `TIP3P` (`amber14/tip3p.xml`, SHA-256 `3f4b188dbcb6c02863230eaca231e927fb6bf3307ce947d8a50d0f46f6dd83d9`) with `0.15 M NaCl` (Joung-Cheatham monovalent ions) plus neutralizing counterions.
   - **Ligand (`66F`):** `OpenFF 2.2.0 (Sage)` (`openff-2.2.0.offxml`, SHA-256 `3876e26f280103cc4f37291df1fcddf7e0dd556dec2bba059282a881074abbfd`) with `AM1-BCC` partial charges via `AmberTools 26.0` (`antechamber`/`sqm`), parameterized separately for neutral `66F_0` (`28` heavy atoms, `(5R)`, InChIKey `YHYKUSGACIYRML-KRWDZBQOSA-N`) and N8-protonated `66F_plus1` (`28` heavy atoms, `(5R)`, InChIKey `YHYKUSGACIYRML-KRWDZBQOSA-O`).
   - **Isolated runtime:** Dedicated `conda-forge` environment (`OpenMM 8.6.1`, `pdbfixer 1.12.0`, `openff-toolkit 0.19.1`, `openforcefields 2026.11.0`, `openff-interchange 0.5.5`, `openmmforcefields 0.16.0`, `ambertools 26.0`, `rdkit 2026.9.3`, `gemmi 0.7.5`, `numpy 2.5.5`, `scipy 1.18.1`), completely separate from `.venv` and pinned by `analysis/bace-wave32-cpu-smoke-run-2026-12-29/conda_explicit_lock.txt` (SHA-256 `0edc1226ec3611ccff6a3314a1891e78f27fd86b45d3b3d4996660128bbddd38`).

5. **Predeclared Wave 32 local CPU smoke-test cases, gates, and deferred items:**
   - **Fixed RNG seed:** `20261215` (multi-seed `20261216-20261218` replicates deferred to post-smoke Stage C review).
   - **11 predeclared cases:**
     - `9` hydrated cases: `{7D2V_A, 7D5B_AA, 7D5B_BB}` x `{D1_ASH__D2_ASP__66F_0, D1_ASP__D2_ASP__66F_plus1, D1_ASP__D2_ASP__66F_0}`
     - `2` matched controls on `D1_ASH__D2_ASP__66F_0`: `7D5B_AA_chainD__D1_ASH__D2_ASP__66F_0__wet` and `7D5B_AA__D1_ASH__D2_ASP__66F_0__dry`
   - **Deferred protonation microstates (5 of 8 Wave 31 matrix entries, explicitly retained for post-smoke planning):** `D1_ASP__D2_ASH__66F_0`, `D1_ASH__D2_ASP__66F_plus1`, `D1_ASP__D2_ASH__66F_plus1`, `D1_ASH__D2_ASH__66F_0`, `D1_ASH__D2_ASH__66F_plus1`.
   - **Predeclared gates (fail-closed, no post-hoc relaxation):**
     - Pre-minimization topology: `0` unresolved missing heavy atoms, `0` invented loop atoms, `3/3` Chain-A bonded `CYX` disulfides, `|net_charge| < 1e-5 e`, and `0` heavy-atom clashes `< 1.5 A` excluding topological 1-2, 1-3, and 1-4 pairs within 3 bonds.
     - Energy minimization: finite potential energy and actual computed `max(||F_i||) < 100.0 kJ/(mol*nm)`.
     - Local CPU smoke trajectory: `2 ps` NVT thermalization + `10 ps` NPT production (`2 fs` timestep, `300 K`, `1 bar`, `1 ps` logging) with finite potential/kinetic/total energies, zero NaN/explosion, logged protein-C-alpha-aligned and deposited-frame symmetry-aware `66F` 28-heavy-atom RMSD, and all 6 Wave 27/28 catalytic contact distances against the unchanged `2.0 A` RMSD and `4.0 A` contact diagnostic criteria.
