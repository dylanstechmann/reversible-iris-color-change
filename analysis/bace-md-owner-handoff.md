# BACE native-control MD handoff after Wave 31

This is an AI-assisted handoff for a personal hobby and learning project. It records what can be checked now and what requires a separate owner decision; it does not record owner approval or an MD result. The scope is limited to the deposited `66F` native controls `7D2V` and `7D5B`. No candidates, GPU jobs, new structures, trajectories, or wet-lab work are part of this handoff.

## Verify the archive and inventory the runtime

The [Wave 30 preflight](bace-wave30-md-preflight-run-2026-12-28/report.md) verified the upstream blocked control. The [Wave 31 dossier](bace-wave31-md-system-spec-run-2026-12-28/report.md) documents the deposited structures and the Gemmi, PROPKA and RDKit analyses. Its [system specification](bace-wave31-md-system-spec-run-2026-12-28/system_spec.json) is the source of the proposed choices and smoke-test criteria, not an instruction to run them.

From the repository root:

```bash
python3 -B -S analysis/verify_bace_md_system_spec.py --offline \
  --manifest-sha256 14963a4174703686d0731654268fdaa1368e9ad5d7518709d3d739df7179468a --json
.venv/bin/python -B analysis/check_bace_md_handoff.py
python3 -B -S -m unittest analysis.test_bace_md_handoff -v
python3 -B analysis/scope_guard.py check --strict --baseline-sha256 \
  469f8ecec6bada4cc345b29dc6776587a4eee810e9ece0fc87eac5998cc6b0e9
```

Run the handoff checker with the interpreter you want to inspect. It reads distribution metadata for `OpenMM`, `pdbfixer` and `openff-toolkit`; it does not import them, test CPU platform support, check a lockfile, or assess the GAFF2 fallback. With `-S` it reports that inventory was not checked. Exit `0` means the archive was verified and a report was produced, not that any gate cleared: a valid report still has `status: blocked`. An unverified archive exits `1` and skips the environment inventory.

The scope baseline predates Wave 31, so also use the Wave 31 manifest pin above and compare tracked changes against the last reviewed local commit (`git diff 3b19879`, plus `git status --short` for untracked files). A clean scope check means no findings relative to the saved snapshot; it does not establish a model's intent or independently freeze files added after that snapshot.

## Owner decisions still open

Record any later approval separately, with the reviewed manifest hash and decisions below. Do not edit the historical dossier to show approval or turn an agent recommendation into an owner decision.

| Decision | What to record |
| --- | --- |
| Gap and termini representation | Option A (neutral-capped deposited segments) or Option B (segregated loop-modeled full construct). Specify the decision for each target and how atom origins are recorded. Neither option was selected in Wave 31. |
| Partner and conformers | Record the `7D5B` Chain D policy and which alternate-conformer states are in the initial comparison. Do not silently drop a matched control or change the prior contact definitions. |
| Waters and other heteroatoms | Record the retained-water and dry-control policy, the pocket-hydration check for `EDO403`, and the default versus separate retention sensitivity decision for `NA404`. Preserve occupancy and metal-coordination annotations. |
| Parameters and runtime | Record the matched protein/water/ion parameter set, ligand charge and parameterization route, and exact package, parameter-file and dependency-lock hashes for the selected route. Keep the new MD environment separate from the archived reproduction environment so a live dependency install cannot change the Wave 31 regeneration inputs. |
| Initial smoke cases | Predeclare the native-control cases, seeds, alignment and heavy-atom masks from the archived definitions. Record which microstates and controls are deferred, not discarded. |

## Evidence required after owner review

1. Prepare the owner-selected native controls in a separate run directory with immutable deposited inputs and per-atom provenance for new or rebuilt atoms. Apply the declared topology checks, including zero unresolved missing atoms, all three expected disulfides per target, exact neutralization and no heavy-atom clashes below the archived cutoff. Define bonded-pair exclusions and the counting rule before checking clashes.
2. Record finite minimization energy and the archived maximum-force check, then run and record the specified 10 ps local CPU smoke test. Preserve the environment, input and output hashes and the case inventory. Log the native ligand heavy-atom RMSD without relaxing the Wave 27/28 diagnostic criteria. A CPU stability result is not native-recognition evidence.
3. Keep the 19 upstream structural blockers and the failed native controls explicitly open until separately resolved by evidence. Any GPU request would require review of the local run receipt and separate authorization. `native_gate_cleared`, `candidate_promotion_allowed` and `gpu_launch_allowed` remain false in this handoff.
