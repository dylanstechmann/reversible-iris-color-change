# Next development plan after Wave 31 (2026-12-28)

*AI-assisted planning document for a personal hobby and learning project. It does not record owner approval, a molecular-dynamics result, a gate clearance, wet-lab work, spending, or a clinical, animal, or product claim. Decisions stay pending until the owner records them separately.*

## Purpose and baseline

The next development increment should move the project from an offline draft specification toward reproducible evidence without relaxing any gate or overstating a diagnostic result. The [Wave 31 report](../analysis/bace-wave31-md-system-spec-run-2026-12-28/report.md) and its [system specification](../analysis/bace-wave31-md-system-spec-run-2026-12-28/system_spec.json) are the reference archive. Its manifest SHA-256 is `14963a4174703686d0731654268fdaa1368e9ad5d7518709d3d739df7179468a`.

At this baseline:

- The [owner handoff](../analysis/bace-md-owner-handoff.md) reports `status=blocked`, `wave31_archive_verified=true`, incomplete local MD package metadata, and no local CPU smoke test.
- The draft system specification has `owner_reviewed=false`, `gpu_launch_allowed=false`, `native_gate_cleared=false`, `candidate_promotion_allowed=false`, and zero jobs, compute units, trajectories, or coordinates.
- Both gap options remain unselected: neutral-capped deposited segments (Option A) or segregated loop-modeled full constructs (Option B).
- The local `.venv` reports `metadata_not_found` for OpenMM, PDBFixer, and openff-toolkit. The handoff checker does not install packages or test CPU platform support.
- The `19` Wave 13 structural blockers and failed native controls remain open. Completing a CPU stability test would not clear them.

The plan also keeps the wider project goals visible: pigment production, pigment persistence, and optics. The [expansion plan](expansion-plan.md), [optics specification](optics-model-specification.md), and [milestone ledger](milestone-budget-ledger.md) remain the higher-level references. There are no committed wet-lab funds, no sent quotes, and no authorized external contact.

## Guiding constraints

1. Never edit the pinned Wave 31 dossier or `analysis/scope_baseline.json`; record later decisions and evidence in new additive paths.
2. Keep work inside this repository. Do not edit sibling projects during this project's work.
3. Do not push commits, contact facilities, or provision GPU sessions without explicit owner authorization.
4. Keep the new MD environment separate from any environment used to regenerate archived Wave 31 artifacts.
5. Do not weaken the Wave 27/28 `2.0 A` RMSD and `4.0 A` contact diagnostic criteria, predeclared seeds, or clash/integrity checks.
6. Do not treat a smoke test, a diagnostic PROPKA estimate, or a scored docking pose as native-recognition evidence or as a reason to clear a gate.

## Work packages

### A. Record owner decisions

**Prerequisite for:** the local CPU MD work. **Actor:** owner. **Cost:** `$0`.

Record the decisions listed in the [owner handoff](../analysis/bace-md-owner-handoff.md) in a new, separate decision record that cites the reviewed Wave 31 manifest hash. The record needs explicit entries for:

- gap and termini representation for each target (Option A or Option B), plus how newly built atoms are identified;
- `7D5B` Chain D policy and the alternate-conformer states included in the first comparison;
- water retention and dry-control policy, the `EDO403` pocket-hydration check, and the default versus separate retention decision for `NA404`, preserving occupancy and metal-coordination annotations;
- matched protein, water, ion, and ligand parameter route; exact package, parameter-file, and dependency-lock hashes;
- predeclared native-control cases, seeds, alignment, and heavy-atom masks, with deferred microstates and controls listed rather than discarded.

**Exit check:** the decision record names every choice, carries the Wave 31 manifest hash, and does not turn any gate flag true. Absence of a decision leaves the MD stage blocked.

### B. Local CPU MD smoke test

**Entry:** Work package A is recorded and an isolated runtime has been provisioned. **Actor:** agent for implementation and verification; owner for decision and authorization. **Cost:** local CPU only, no GPU or Colab allocation.

1. Build a separate environment with pinned OpenMM, PDBFixer, and OpenFF packages and a hashable dependency lock. Confirm the package metadata and CPU platform in that environment. Do not modify the archived Wave 31 environment.
2. Build the selected native controls in a new Wave 32 run directory. Keep deposited inputs immutable. Label deposited, rebuilt, modeled-loop, and added-cap/hydrogen atoms with the declared provenance scheme, and place modeled coordinates only in the segregated modeled-coordinates lane.
3. Before minimization, apply the declared topology checks: zero unresolved missing atoms, all three expected disulfide bonds per target as bonded CYX pairs, an exact neutral net charge after counterions and ions, and zero heavy-atom clashes below the declared `1.5 A` cutoff under the predeclared bonded-pair exclusions and counting rule.
4. Minimize and require finite potential energy and a maximum force below `100 kJ/(mol*nm)`.
5. Run the predeclared local CPU NVT/NPT smoke test for `10 ps` with a `2 fs` timestep at `300 K` and `1 bar`. Require finite energies, no NaN or explosion, and a logged `66F` heavy-atom RMSD. Report the value without relaxing the Wave 27/28 criteria. A stable CPU trajectory is not native-recognition evidence.
6. Write a compact additive dossier with commands, seeds, package and file hashes, input/output inventory, convergence logs, and wall-time or resource notes. Keep multi-GB trajectories out of git. Add an independent offline verifier and focused tests before treating the run as reviewable.

**Exit check:** every predeclared topology, minimization, and smoke condition passes, the independent verifier and focused tests pass, and a single receipt pins the complete archive. A failure is recorded as a failure; thresholds, atom masks, or seeds are not changed after seeing the result. Any revised parameter choice needs a new recorded owner decision.

### C. Review gate before any GPU request

**Entry:** Work package B has a verified receipt. **Actor:** owner plus independent offline verification. **Cost:** `$0` until separately authorized.

Review the local receipt against the predeclared criteria. If it passes, record a separate GPU request that states the purpose, native-control cases, microstates, sampling plan, metrics, compute ceiling, and stop conditions. Keep it limited to native controls unless a new owner decision says otherwise. If it fails, stop and retain the failure dossier rather than retrying with altered criteria.

No Colab or GPU launch is authorized by this plan. Any future GPU execution still requires an explicit owner decision, a pre-run compute-unit check, and the same archive and receipt discipline used by Wave 28.

**Exit check:** either the native-control GPU run is separately approved with a written scope and budget, or the program remains paused at the local stage. In both cases `native_gate_cleared`, `candidate_promotion_allowed`, and `gpu_launch_allowed` remain false unless new evidence and an explicit review support a change.

### D. Offline optics calibration track

**Entry:** can start without owner approval. **Actor:** agent. **Cost:** `$0`; no tissue, imaging, or wet-lab work. **Serves:** G3/M4.

The current optics runs are uncalibrated and use hypothetical iris inputs. This track should test whether accessible primary published measurements can support the calibration in the [optics specification](optics-model-specification.md).

1. Build a source ledger of candidate primary iris reflectance or absorption spectra. Record citation, access URL, license or reuse terms, wavelength range, sample type (stromal, whole iris, or other), species, group size, reported uncertainty, and whether the values are raw spectra or derived color only. Reject secondary summaries and color-category proxies as calibration inputs.
2. If suitable spectra exist, pin the files and hashes, define a machine-readable extraction schema, and declare calibration and held-out validation splits before fitting. Do not tune on the held-out split.
3. Fit only the declared optics parameters within predeclared bounds. Report reflectance RMSE and CIELAB `DeltaE*ab` on the held-out set against the specification thresholds (`RMSE <= 10%`, `DeltaE*ab <= 5.0`), together with residuals, wavelength coverage, and limitations.
4. If no suitable accessible spectra exist, publish a data-block dossier with the searches and exclusion reasons. Do not call a simulation calibrated, and do not substitute the donor-eye proposal without a separate decision.

**Exit check:** an additive deterministic dossier states either a pass or fail against the predeclared thresholds, or a documented data-block. It includes an independent verifier and focused tests. No claim of measured iris color change follows from this work.

### E. Offline ocular-PK sensitivity and identifiability

**Entry:** can start without owner approval; optional second offline track. **Actor:** agent. **Cost:** `$0` local CPU. **Serves:** experimental-design prioritization for G1/G2.

1. Freeze the existing 9-state prodrug/disposal model and coupled optics assumptions without changing prior archived outputs.
2. Predeclare dispersion for uncertain inputs, sample count, seeds, censoring handling, and convergence criteria. Keep the existing Radau solver as a reference check; a faster implementation must match it on deterministic cases before its sweep is used.
3. Run a seeded variance decomposition or identifiability analysis and label every output as sensitivity over hypothetical priors, not clinical probability or dosing guidance.
4. Report which added observations would most reduce uncertainty, including censored or non-identifiable cases. A negative or uninformative result is a valid outcome.

**Exit check:** reproducible seeded output, independent recomputation of key summaries, focused tests, and an explicit statement of what the result cannot support.

### F. Phase 0 owner actions

**Actor:** owner only. **Cost:** `$0` until the owner records a budget ceiling and sends a request.

The non-computational groundwork in the [milestone ledger](milestone-budget-ledger.md) remains pending:

- send the prepared quote package to at least two facilities;
- record a Phase 1 budget ceiling before any commitment;
- confirm the G1-G5 thresholds and choose the G5 Option A versus Option B route;
- log any facility response or quote in the ledger.

An agent may prepare or organize documents, but it must not send the requests or record a quote as sent on the owner's behalf. Keep `$0` spend and `0` quotes sent until the owner updates the ledger.

### G. Publishing and CI hygiene

**Actor:** owner for any GitHub update.

Local Waves 30 and 31 are committed but not pushed. A future push that includes workflow changes needs an owner-authorized route with workflow permission, or the owner can apply a saved patch. Until then, keep the commits local and do not use the GitHub connector.

For every new wave:

- create a new output directory and leave prior dossiers byte-identical;
- run the focused tests, deterministic builder check, independent verifier, and `analysis/scope_guard.py check --strict` against the unchanged baseline hash;
- run the claims and secrets scanners before committing;
- save multi-GB or raw external data outside git and pin hashes in the dossier.

## Sequence

| Order | Work | Can start now? | Blocked by | Primary output |
| --- | --- | --- | --- | --- |
| 1 | Baseline recheck and this plan | Yes | None | Additive plan and README link |
| 2 | D. Optics calibration source audit | Yes | None | Source ledger and either calibration result or data-block |
| 3 | E. Ocular-PK sensitivity | Yes | None | Seeded sensitivity/identifiability dossier |
| 4 | A. Owner decision record | Owner action | Owner review | Signed choices with manifest hash |
| 5 | B. Local CPU MD smoke | After A | Decisions and isolated runtime | Verified Wave 32 receipt |
| 6 | C. GPU request review | After B | Passing local receipt and owner approval | Explicit GPU scope or pause record |
| 7 | F. Phase 0 wet-lab groundwork | Owner action | Owner decision and contacts | Updated quote/spend ledger |
| 8 | G. Publish / CI | Owner action | Explicit authorization | Pushed branch or saved patch |

Work packages D and E are the best immediate agent-side work while the MD path awaits owner decisions and package provisioning. D addresses the largest appearance-model gap; E sharpens experimental design without requiring new measurements.

## Risks and mitigations

| Risk | Consequence | Mitigation |
| --- | --- | --- |
| Owner choices remain unrecorded | MD stage cannot start; silent assumptions creep in | Keep `OWNER_REVIEW_PENDING`; require a separate decision record with the pinned manifest hash |
| Live package install changes archived regeneration | Wave 31 hashes or behavior drift | Build a separate hashed environment; never reuse it for Wave 31 regeneration checks |
| Gap/termini or altloc handling is inconsistent | Coordinates mix deposited and modeled atoms | Record one policy per target; require provenance labels and segregated modeled coordinates |
| Force-field or ligand identity mismatch | Simulation describes a different chemical state | Assert `28` heavy atoms, `(5R)` stereochemistry, and the declared `66F(0)`/`66F(+1)` InChIKeys separately |
| Protonation diagnostics treated as measurements | Static PROPKA hypotheses become overclaims | Label them state-selection hypotheses; preserve the eight-state matrix and sensitivity comparison |
| Smoke test interpreted as recognition evidence | Gates cleared without evidence | Require explicit wording that CPU stability is not native recognition; keep all gates false |
| Failed run is cherry-picked or retried with relaxed settings | Result is selected, not predeclared | Record failures; require a new decision record for any parameter or threshold change |
| Calibration data are inaccessible or leak between splits | G3 result is overstated | Fail closed into a data-block dossier; pin sources and declare held-out splits before fitting |
| GPU or Colab usage leaks compute | Budget and single-runtime constraints violated | No GPU launch before Stage C approval; check sessions and usage before and after any authorized run |
| Workflow push is rejected or scope drifts | CI or repository history becomes inconsistent | Do not push without authorization; use workflow-capable owner path; run strict scope guard and exclude sibling edits |
| Wet-lab activity is implied | Spending or contact occurs without approval | Keep `$0` spend and `0` quotes sent; owner updates the ledger only after acting |

## Verification and acceptance

At the current baseline, these checks anchor the plan:

```bash
python3 -B -S analysis/verify_bace_md_system_spec.py --offline \
  --manifest-sha256 14963a4174703686d0731654268fdaa1368e9ad5d7518709d3d739df7179468a --json
.venv/bin/python -B analysis/check_bace_md_handoff.py
.venv/bin/python -B analysis/build_bace_md_system_spec.py --check
.venv/bin/python -B -m unittest analysis.test_bace_md_readiness \
  analysis.test_bace_md_system_spec analysis.test_bace_md_handoff \
  analysis.test_scope_guard
python3 -B analysis/scope_guard.py check --strict --baseline-sha256 \
  469f8ecec6bada4cc345b29dc6776587a4eee810e9ece0fc87eac5998cc6b0e9
python3 -B .claude/skills/regen-guardrails/scripts/claims_scan.py \
  --files research/development-plan-2026-12-28.md README.md
python3 -B .claude/skills/secrets-guard/scripts/scan_secrets.py \
  research/development-plan-2026-12-28.md README.md
```

The first command must return `ok=true` with `12` PROPKA cases and `8` protonation microstates. The handoff checker must keep `status=blocked` until a real runtime and smoke test exist. The focused test suite must pass, the deterministic builder check must pass, and the strict scope guard must exit `0` with no findings. Future waves add their own pinned verifier and tests; a green scope check alone is not scientific verification.

## Definition of done for the next increment

- The plan and decision interface are recorded without changing historical artifacts or gate flags.
- An offline track (D or E) produces either a reproducible pass/fail result or a documented data-block.
- The owner decision record is complete before any local MD build.
- The Wave 32 local CPU smoke test produces a reviewable receipt or a clean failure record; no GPU launch follows automatically.
- All later publishing, wet-lab contact, and spending remain explicit owner actions.
