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
- Usage total: `0.06` units; caps `{'audit': 3, 'contingency': 4, 'native': 40, 'operational_stop_at_cumulative': 45, 'reserve_floor': 20, 'retrieval_idle': 2, 'smoke': 1, 'total': 50}`.
- Final active assignments: `0`.

## Selectors
- Four existing 7D5B ILE134/THR245 AA/AB/BA/BB selectors are declared only; `generated_coordinates=false`, `sidechain_invention=false`.

## Claim boundaries
- native_gate_cleared: `False`
- candidate_promotion_allowed: `False`
- clinical_claim: `False`; human_use_claim: `False`; animal_ready: `False`
- Wave22 candidate results remain diagnostic: `True`
- Vina scores are scoring-function values, not measured affinity.

This dossier is additive and outside the historical unified 14 runs / 85 outputs / 21 tracked input pins.
