# Wave27 additive PoseBusters audit and predeclared proxy native-control repair

- Status: `proxy_control_not_repaired_sampling_only`
- Policy: `analysis/bace_wave27_native_control_policy.json` SHA-256 `a2395f6188f09b99f383395196dcaec4bcd33b326e7dc4d81b8cb983471d26c1`
- Base commit: `d75b614b1b5454d50087e91410de863cc4d1df7d`
- Candidate docking: not performed. Receptor construction: not performed. Coordinate generation: not performed.

## Audit
- Records: 321 / 321 (docked 319, reference 2).
- Conversion failures: 0.
- G2 reference sanity: `True`.
- G3 audit integrity: `True`.
- Docked-mode failures remain reported and are not filtered.
- Reference 7D2V: checks `{'bond_angles': True, 'bond_lengths': True, 'energy_ratio': True, 'no_internal_clash': True}`, finite `True`, passed `True`.
- Reference 7D5B: checks `{'bond_angles': True, 'bond_lengths': True, 'energy_ratio': True, 'no_internal_clash': True}`, finite `True`, passed `True`.

## Native control
- 7D2V: 4/4 seeds passed; all seeds `True`; best RMSD `1.0578` A.
- 7D5B: 0/4 seeds passed; all seeds `False`; best RMSD `1.0752` A.
- All eight runs passed: `False`; all produced modes retained: `True`.
- Requested n_poses per run: `80`; retained mode counts: 7D2V seed 20261215: 77, 7D2V seed 20261216: 76, 7D2V seed 20261217: 80, 7D2V seed 20261218: 77, 7D5B seed 20261215: 80, 7D5B seed 20261216: 76, 7D5B seed 20261217: 78, 7D5B seed 20261218: 77. Vina may return fewer than 80 with `min_rmsd=1.0`; every produced mode is retained and no cutoff or seed was relaxed.
- Same-frame symmetry-aware heavy-atom RMSD <= 2.0 A and all six required catalytic contacts <= 4.0 A per target/seed.
- Failure detail 7D5B seed 20261215: best RMSD `1.0752` A, contacts `5/6`; ASP:48:OD1 4.0182 A > 4.0 A
- Failure detail 7D5B seed 20261216: best RMSD `1.1013` A, contacts `5/6`; ASP:48:OD1 4.0607 A > 4.0 A
- Failure detail 7D5B seed 20261217: best RMSD `1.1402` A, contacts `5/6`; ASP:48:OD1 4.1164 A > 4.0 A
- Failure detail 7D5B seed 20261218: best RMSD `1.1319` A, contacts `5/6`; ASP:48:OD1 4.126 A > 4.0 A

## Compute
- Total observed usage: `0.06` units (start balance minus final reconciliation balance); caps `{'audit': 3, 'contingency': 4, 'native': 40, 'operational_stop_at_cumulative': 45, 'reserve_floor': 20, 'retrieval_idle': 2, 'smoke': 1, 'total': 50}`.
- Stage deltas are `observed_balance_delta_at_measurement`, not stage-synchronous billing events. The byte-identical 2233.91 smoke/audit snapshots do not prove true zero stage cost; delayed reconciliation may move units between stages.
- Final balance: `2233.85` units; reserve floor `20` units enforced.
- Final active assignments: `0`.
- Read-only final reconciliation showed unchanged balance `2233.85` and active assignments `0`; no new scientific jobs were executed. The raw CLI output has no timestamp, so no reconciliation timestamp is asserted. Original raw stage rows are preserved and the final reconciliation is a separate record.
- Per-chunk balances without retained raw CLI text are labeled unverified observations and excluded from authoritative accounting.

## Execution evidence
- Smoke actual command: `colab --auth adc run --timeout 900 /tmp/wave27_smoke_runner.py`; session `run-83316a`; wrapper `/tmp/wave27_smoke_runner.py`.
- The simplified documented command was not the actual smoke; the fresh auto-released `build-smoke` wrapper was used.
- Native chunk1: session `wave27-native-1`, exec/down/stop commands recorded; exec transcript retained.
- Native chunk2: session `wave27-native-2`, exec/down/stop commands recorded; exec transcript retained.
- Native chunk3: session `wave27-native-3`, exec/down/stop commands recorded; exec transcript retained.
- Native chunk4: session `wave27-native-4`, exec/down/stop commands recorded; exec transcript retained.
- Cleanup: final active assignments `0`; final sessions output `No active sessions found on server.`.
- Per-session create/download/stop transcripts were not all retained; cleanup is evidenced by final active_assignments=0 and no active sessions, not by invented logs.

## Provenance
- Original remote ZIPs are retained byte-for-byte under `provenance/remote_zips/` with hashes and bounded member/expansion limits.
- Remote ZIP bytes are original downloads; they are not claimed to be reconstructible from dossier text.
- Canonical environment output is normalized and portable; raw remote package/platform evidence remains in each audit/chunk environment.json.
- Original data producer: `analysis/wave27_colab_stage.py` at commit `31142e4` SHA-256 `074272adcbb18f85447d2ad5087c2e210e120c8a0a99f7dfe8806bec3482fbb6`. The current stage SHA-256 is `227c61b95367ffc4892746771c51d28edead3a1ce296c53ccf3a2c2073a58084`; remediation changed nonfinite bookkeeping only after data production, and the current code is not claimed to have produced the original records.

## Selectors
- Four existing 7D5B ILE134/THR245 AA/AB/BA/BB selectors are declared only; `generated_coordinates=false`, `sidechain_invention=false`.

## Claim boundaries
- native_gate_cleared: `False`
- candidate_promotion_allowed: `False`
- clinical_claim: `False`; human_use_claim: `False`; animal_ready: `False`
- Wave22 candidate results remain diagnostic: `True`
- Vina scores are scoring-function values, not measured affinity.

This dossier is additive and outside the historical unified 14 runs / 85 outputs / 21 tracked input pins.
