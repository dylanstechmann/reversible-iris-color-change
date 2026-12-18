# Wave18 initial implementation and independent-review history

This additive directory preserves the initial Wave18 implementation and dossier exactly as committed in `43db68d71bfcae3a779526df8d67915231ba6b8d` with receipt SHA-256 `719d77c1086e3f37e63d7d72f1b5d3d209c432eb1ef9f302738dd6f256c0c1e9`.

- `run_bace_missing_segment_envelope.initial.py`, `verify_bace_missing_segment_envelope.initial.py`, and `test_bace_missing_segment_envelope.initial.py` preserve the original implementation and focused tests.
- `bace-missing-segment-envelope.initial.yml` preserves the initial CI definition.
- `initial-dossier/` preserves every original canonical artifact, including the superseded A286–287 positive-clearance report, analysis, sensitivity outputs, blockers, manifest and receipt. These files are historical evidence, not current canonical outputs.
- `review-corrections.json` records the independent findings and required corrections.

The corrected canonical dossier remains at `analysis/bace-missing-segment-envelope-run-2026-12-18`. Raw chemical-component atom/bond validation restores GLU OE2–HE2, removes nonexistent TYR CZ–HZ, requires coherent N/C altloc-state clearance, and executes seven full semantic verification mutations. After correction all three gaps are `UNKNOWN`, all 19 blockers remain, and no gap is certified. No model, coordinate assignment, refinement, docking or biological claim was added.

`pre-cross-altloc-review/` preserves the subsequent corrected implementation and receipt before the final independent review. `cross-altloc-and-primary-comparison-correction.json` records the full-Cartesian N×C altloc-pair correction and the verifier-source mutation that disables the primary analysis comparison. The current implementation evaluates every admitted N-state × C-state pair and retains the same all-UNKNOWN, 19-blocker scientific outcome.

`pre-pair-membership-review/` preserves the implementation and receipt before the final directional-membership review. `altloc-pair-membership-correction.json` records removal of the last-pair dictionary overwrite. Directional bounds are now evaluated by exact N/C anchor-hypothesis membership in every combination, with derive-level all-clear, cross-altloc-overlap, unmatched-altloc and blank-pair regressions. Scientific outcomes remain unchanged.

`pre-derive-coverage-review/` preserves the implementation and receipt before the final regression-coverage review. `altloc-derive-level-coverage-correction.json` records synthetic anchor-record tests that exercise the actual `derive_analysis` bound constructor, including pair memberships, per-pair classifications/cleared counts, overall outcomes and a last-pair-overwrite regression. Production scientific outputs remain unchanged.
