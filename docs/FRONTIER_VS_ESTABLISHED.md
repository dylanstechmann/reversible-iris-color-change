# Frontier versus established

**Date:** 2026-11-28

This boundary applies only to the archived synthetic washout analysis and its
software checks. It does not promote descriptive simulation output into
biological or clinical evidence.

## Established within that limited scope

- **Pre-merge checkpoint:** the full top-level analysis suite passed
  **124/124 tests** on 2026-11-27.
- **Final post-merge checkpoint:** at commit
  `c60aed3a17e70af7a080bf62b1dd0be07af02f7c`, the full top-level analysis
  suite passed **126/126 tests**. The incoming remote CLI archive and replay
  regressions, `test_cli_reproduces_archive_cutoff_example` and
  `test_cli_reproduces_archived_primary_decisions`, account for the expanded
  suite.
- The read-only paired archived verifier passed: it verified the receipted
  results and report, frozen assumptions, and four runtime sources before
  computing the nested-design comparison.
- The general read-only archived verifier passed for **129 selected artifacts**,
  with analysis scripts matching their receipts. These checks establish the
  tested software behavior and archived file identity, not scientific validity.
- The archived scenarios contain descriptive per-design counts of distinct
  synthetic system/replicate pairs. `observed_pairs`, `absent_pairs`, and
  `observed_outside_match` distinguish pairs present in a design, absent from
  it relative to the union, and present outside the shared three-design
  intersection. `unevaluable_in_one_or_more` separately counts shared pairs
  with an unevaluable fit.
- In each archived scenario, full/reduced/minimal observed 9/4/4 pairs; full
  had 0 absent and 5 outside the shared intersection, while reduced and minimal
  each had 5 absent and 0 outside. Four pairs were shared and evaluable in all
  three designs, and zero shared pairs were unevaluable. The focused synthetic
  fixture separately exercises an unevaluable fit within the shared
  intersection.

## Frontier and not established

- **Scientific interpretation:** the synthetic ratios, proposed cutoffs,
  recovery diagnostics, and design comparisons do not establish a biological
  mechanism, a preferred experimental design, or an iris-color effect.
- **Independence and generalization:** within-system replicates are correlated;
  nested designs reuse observations; and ratio scenarios reuse random streams.
  These records are not independent observations or independent confirmations.
  Counts remain descriptive within one scenario and design. No Wilson intervals,
  pooled-scenario significance tests, inflated sample sizes, donor-population
  inference, or generalization to other systems are supported.
- **Treatment and human outcomes:** treatment efficacy, safety, dosing, and real
  human outcomes—including iris-color change, recovery, and preserved visual
  function—remain unestablished. Nothing here is a treatment instruction or a
  clinical recommendation.

## Update when evidence changes

Revisit this document when new evidence, data, analysis, or independent review
changes these boundaries. Record the date and validation scope, preserve the
distinction between software/archive checks and scientific evidence, and move
an item only when the new evidence directly supports that change.

## Update — scenario summary (2026-11-27, agent-run)

`verify_artifacts.py` gained `scenario_summary` and a read-only
`--scenario-summary` flag (requires `--compare-nested`): per-scenario
observed-pair counts per design plus shared evaluable pairs, explicitly
descriptive and not independent observations. Empty or duplicate scenario
names fail closed in both reports. After receipt verification, the CLI checks
the archived result bytes and parses them once for both reports.

Each archived scenario reports full/reduced/minimal observed pairs of 9/4/4,
nine pairs in any design, four shared pairs evaluable in all three designs,
and zero shared unevaluable pairs:

| Scenario | Full | Reduced | Minimal | Any design | Shared evaluable | Shared unevaluable |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `ratio_1_00` | 9 | 4 | 4 | 9 | 4 | 0 |
| `ratio_1_25` | 9 | 4 | 4 | 9 | 4 | 0 |
| `ratio_1_50` | 9 | 4 | 4 | 9 | 4 | 0 |
| `ratio_2_00` | 9 | 4 | 4 | 9 | 4 | 0 |

Fresh validation passed **130/130** top-level analysis tests in 53.026 seconds
with no skips. The archived paired verifier with `--compare-nested`,
`--scenario-summary`, and `--ratio-cutoff 1.497` verified two outputs, four
sources, and the frozen assumptions. The full-to-minimal `ratio_1_50`
comparison had one strict-ratio disagreement at 1.497 and zero at each of
1.49, 1.50, and 1.51. The general verifier passed **129 selected artifacts**.
Archived artifact and receipt bytes are unchanged. Counts remain descriptive
per scenario; nested/reused/common-random-number records are not independent,
and no pooled fractions, Wilson intervals, or significance tests were added.
Isotope old/new readout remains mandatory in every candidate design.

## Update — system-stratified descriptive counts (2026-11-28, agent-run)

`scenario_summary` now adds `by_system`, and every nested-design comparison
adds per-system matched/baseline-only, evaluable-ratio, condition-transition,
and strict-cutoff counts. Both use the existing decision and cutoff logic.
Nonempty, unambiguous system identities are required, and all system counts
reconcile to the existing scenario/comparison totals without changing those
top-level values.

In each archived scenario, MNT-1 and synthetic_donor_1 each have three full
and two reduced/minimal observed pairs, two three-design matched pairs, and
two shared evaluable pairs. Synthetic_donor_2 has three full and zero
reduced/minimal observed pairs and zero matched/shared pairs. Zero shared
coverage is not an unevaluable result; shared unevaluable pairs remain a
separate count and are zero in this archive.

At the illustrative 1.497 cutoff, the ratio-1.50 full-to-minimal comparison's
single disagreement is MNT-1 replicate 0 (1.495056284293369 versus
1.4995133118240602). MNT-1 baseline/nested below counts are 1/0;
synthetic_donor_1 is 1/1 with no disagreement; synthetic_donor_2 has no
matched evaluable pairs and 0/0 below counts. Fresh validation passed
**132/132** analysis tests in 30.627 seconds and the general verifier again
passed **129 selected artifacts**. All counts stay within scenario and system;
no pooled-scenario aggregate, Wilson interval, significance test, probability,
independent-replication claim, or preferred design is added.

## Update — Waves 1–4 computational receipts, unified verifier, explorer, and G0b criteria fixtures (2026-12-06, agent-run)

This addendum applies strictly to the additive 2026-12-06 computational analyses,
interactive explorer, cryptographic receipt verifier, and synthetic Gate G0b
evaluator fixtures. It preserved the original 2026-11-28 boundary above and, at the
time, did not modify any pinned historical run (`2026-10-17..26`, `2026-11-09`),
`analysis/evaluate_gates.py`, `analysis/gate_criteria.json`, or
`.github/workflows/paired-washout.yml`. Wave 8 later regenerated the
`settlement-001..007` artifacts, docs and tests with hash-only changes and added
MST pin checks to `analysis/verify_artifacts.py` (see the Wave 8 addendum).

### Established within software, archive, and deterministic-computation scope

- **Historical archive integrity unchanged:** `analysis/verify_artifacts.py`
  passes **129/129 selected historical artifacts** with generating scripts
  matching their receipts. The `export_desk_receipt.py` default v1 output was
  later regenerated in Wave 8 with hash-only changes and is now 21,957 bytes at
  `eba61fbe9e831d9f0228ed86686144049025e84dbbc53a2c32933ca860bdac4b`
  (formerly `6ed9608b6581…`), matching `analysis/test_settlement_contribution.py:78`.
- **Unified Wave 1–3 cryptographic receipt verification:**
  `analysis/verify_wave_receipts.py --check-explorer` (wired into
  `.github/workflows/wave-analysis-checks.yml`) verifies all **9** additive
  `analysis/*-2026-12-06/receipt.json` manifests (**57 output artifacts**,
  exact byte lengths, SHA-256 digests, script SHA-256s, and **5 tracked
  in-repo input pins**), while transparently format-validating declared external
  cache hashes (`GSE199013` h5ad, RCSB/AlphaFold mmCIFs) and asserting byte-for-byte
  determinism of `docs/iris-research-explorer.html`.
- **Reproducible deterministic computations & browser-audited explorer:**
  - `GSE199013` reanalyses reconcile `36/36` anchor counts exactly against the
    pinned `2026-10-17` run.
  - Additive 9-state ocular-PK (`max_rel_err = 3.64e-15`) and coupled PK→Sarna &
    Swartz (1988) optics (`max_rel_err = 3.03e-15`) ODE runs conserve mass and
    reproduce reference CIEDE2000 test pairs.
  - `docs/iris-research-explorer.html` builds deterministically with zero external
    network dependencies and passed a headless Chromium Playwright audit (desktop
    `1440×900` dark/light themes, mobile `390×844`, `0` console errors, `0` external
    network requests, keyboard roving-tabindex tab navigation, URL-hash state
    persistence, and client-side CSV/JSON export).
- **Mechanical Gate G0b schema & synthetic fixtures:** `analysis/g0b_gate_criteria.json`
  and `analysis/g0b-gate-fixtures/` (`pass_all_synthetic`, `fail_slow_unmask_synthetic`,
  `fail_species_guard_synthetic`) validate and evaluate mechanically through the
  unmodified `analysis/evaluate_gates.py` engine (`19` predeclared `PROPOSED`
  criteria; fail-closed on missing fields).

### Frontier and not established (scientific and experimental scope)

- **No wet-lab, enzymatic, or clinical efficacy established:** All G0b fixtures
  are strictly `data_kind: "synthetic"`. Human corneal/iris-ciliary prodrug
  unmasking kinetics (`CES1`/`CES2`/`ESD`/`PON2`), melanin equilibrium-dialysis
  unbound fractions (`f_u`), and in-vivo iris lightening or recovery remain
  experimentally unmeasured.
- **Structural and binding domain limits:** AlphaFold `AF-P14679-F1` human TYR
  remains tagged `non_experimental_alphafold_hypothesis_only` (`0` catalytic PDB
  structures); `OCA2`, `SLC45A2`, and `GPRC5B` have `0` experimental PDB entries;
  zero docking scores were fabricated; and Track A/prodrug scaffolds sit outside
  the 11-drug MST melanin-binding domain (`max Morgan Tanimoto <= 0.231`,
  `affinity_predicted: false`).
- **Clinical safety and human outcomes:** Ocular safety, dosing, endothelial ETB
  vascular risk, posterior `Iris_PPE` effects, and human eye-color change remain
  unestablished and outside the scope of this personal hobby and learning repo.

## Update — Wave 5 parameter uncertainty/PRCC sensitivity, R1 audit, CRO pre-review & Pages workflow (2026-12-06, agent-run)

This addendum covers the additive Wave 5 uncertainty/sensitivity expansion, R1 adversarial audit, R4 CRO pre-review package, and GitHub Pages explorer workflow. All prior `2026-11-28` and Waves 1–4 sections above are preserved verbatim, and all pinned historical artifacts (`2026-10-17..26`, `2026-11-09`), `analysis/evaluate_gates.py`, `analysis/gate_criteria.json`, `.github/workflows/paired-washout.yml`, and open PR #3 remained untouched at the time. Wave 8 later regenerated the `settlement-001..007` artifacts, docs and tests with hash-only changes and added MST pin checks to `analysis/verify_artifacts.py` (see the Wave 8 addendum).

### Established within software, archive, and deterministic-computation scope

- **Wave 5 LHS/PRCC computation & mass conservation:** `analysis/simulate_pk_optics_uncertainty.py` (`seed = 20261206`, `128` Latin Hypercube samples × `2` regimens = `256` Radau ODE integrations across `2` baselines = `512` evaluation rows in `analysis/pk-optics-uncertainty-run-2026-12-06/`) conserves drug mass (`max_relative_mass_residual = 5.91e-15 < 1e-8`) and non-negativity (`min_state_value = -1.65e-15 >= -1e-8`), enforces explicit `recovery_50pct_time` censoring (`recovery_50pct_evaluable_count` + `recovery_50pct_censored_fraction`, never coercing censored samples to `0` or `400.0`), and returns `null`/`""` (`undefined_zero_variance`) without `NaN` on fixed non-prodrug `hydrolysis_to_aqueous_ratio`.
- **Unified Wave 1–5 receipt & explorer determinism verification:** `analysis/verify_wave_receipts.py --check-explorer` now verifies **10** `*-2026-12-06/receipt.json` manifests (**63** output artifacts, **10** tracked in-repo input pins including all 4 Wave 5 upstream coupled/optics pins) and deterministic rebuild of `docs/iris-research-explorer.html` (including Wave 5 LHS/PRCC sub-panel and stiffness-safe `simulateCoupledJS` sub-stepping fixing the `C=100` explicit-Euler overshoot identified in `docs/WAVE1_4_ADVERSARIAL_AUDIT.md`).
- **R1 adversarial audit & R4 CRO pre-review documentation:** `docs/WAVE1_4_ADVERSARIAL_AUDIT.md` records Waves 1–4 code/receipt/claim-boundary findings (including the `gate_criteria.json` `c1_no_visible_precipitate` negative-polarity convention and open PR #3 conflict/supersession status without editing pinned files). `research/cro-prereview-2026-12-06/` packages owner-reviewable pre-review drafts (`CONSOLIDATED_RFQ.md`, `G0B_G1_PROTOCOL_BUNDLE.md`, `EXECUTIVE_SUMMARY_DOSSIER.md`) with `$0` committed spend and `0` quotes sent.

### Frontier and not established (scientific and experimental scope)

- **Sensitivity over hypothetical prior ranges, NOT clinical probability:** Wave 5 LHS quantiles (`peak_delta_E00`, `end_delta_E00`, `recovery_50pct_time`, `fraction_reaching_clear_shift`) and PRCC rankings reflect bounded uniform/log-uniform synthetic priors on uncalibrated parameters (times normalized to cytosolic $t_{1/2}$; 550 nm melanin absorbance magnitude uncalibrated); they are **not** clinical confidence intervals or human eye-color probabilities.
- **Historical & Wave 1–4 caveats remain open:** Corneal/iris-ciliary human S9 esterase unmasking (`CES1`/`CES2`/`ESD`/`PON2`), melanin equilibrium-dialysis $f_u$, paired KT-939/thiamidol isotope washout kinetics, and measured living-iris optical spectra remain experimentally unestablished (`$0` committed spend, `0` quotes sent, pending owner review).

## Update — Wave 6 structural-model & regimen stress tests, verifier hardening & live Pages favicon polish (2026-12-07, agent-run)

This addendum covers the additive Wave 6 structural-assumption stress module (`analysis/simulate_structural_regimen_stress.py`), receipt-verifier strict JSON hardening, and live GitHub Pages (`https://dylanstechmann.github.io/reversible-iris-color-change/`) explorer/favicon update following PR #10 merge (`5a6012b`). All prior sections above and all pinned historical artifacts (`2026-10-17..26`, `2026-11-09`, `2026-11-10`, `2026-11-15`), `analysis/evaluate_gates.py`, `analysis/gate_criteria.json`, `.github/workflows/paired-washout.yml`, and open PR #3 remained untouched at the time. Wave 8 later regenerated the `settlement-001..007` artifacts, docs and tests with hash-only changes and added MST pin checks to `analysis/verify_artifacts.py` (see the Wave 8 addendum).

### Established within software, archive, and deterministic-computation scope

- **Wave 6 piecewise Radau structural & regimen stress computations:** `analysis/simulate_structural_regimen_stress.py` (`43` piecewise Radau ODE solves in `analysis/structural-regimen-stress-run-2026-12-07/`) conserves drug mass (`max_relative_mass_residual = 3.16e-14 < 1e-8`), non-negativity (`min_state_value >= -1e-8`), exact `C = 0` `q`-invariance (`0.00e+00 < 1e-10`), exact Wave 3 parity at continuous `q = 1.0`, and continuous `brentq` 50% recovery root-finding alongside explicit `dt = 5.0` grid quantization deltas and explicit censoring (`null`/`""`, never coerced).
- **Key structural findings within the hypothetical model:**
  - *Carried-drug recycling bifurcation (`q`):* Under `C = 100` cationic melanin binding + added disposal, co-clearing bound drug with degraded pigment (`q = 0`) eliminates the post-stop self-unloading feedback cascade, dropping `Peak ΔE00` from `16.54` to `4.63` and `End ΔE00` from `9.78` to `1.45` (`50%` recovery `305.5` u vs censored at `q = 1.0`).
  - *Pulsed eyedrops vs continuous infusion (equal total dose `6000`):* Wider drop spacing (`dt = 6`, `10` drops) lowers `diacetate` (`C = 0`) last-cycle trough effect (`0.857 -> 0.667`) and `Peak ΔE00` (`18.88 -> 18.22`, ratio `0.965`), while moderate melanin binding (`C = 10`) buffers peak retention (`99.4%`) at slower recovery (`110–113` u).
  - *Decoupled eumelanin/pheomelanin & posterior IPE stress:* Sparing pheomelanin (`Δb* = +1.91`) or diverting 15% of lost eumelanin into pheomelanin (`Δb* = +6.91`, `Peak ΔE00` `-3.59`) shifts peak optics warmer/amber; unintended posterior `Iris_PPE` co-depletion (`-25%` to `-75%`) inflates apparent `Peak ΔE00` (`+1.44` to `+10.00`) while elevating the single-pass 550 nm IPE transmittance proxy `1.39×` to `2.67×`.
- **Unified Wave 1–6 receipt verification & zero-request explorer favicon:** `analysis/verify_wave_receipts.py --check-explorer` now enforces strict duplicate-JSON-key and non-finite constant (`NaN`/`Infinity`) rejection across all **11** `*-2026-12-*/receipt.json` manifests (**69** outputs, **15** tracked input pins) and confirms byte-identical rebuilds of `docs/iris-research-explorer.html` (now embedding an inline SVG data-URI favicon eliminating `/favicon.ico` 404 warnings while keeping zero external network requests, plus the interactive Wave 6 stress sub-panel).

### Frontier and not established (scientific and experimental scope)

- **Theoretical structural stress tests, NOT clinical dosing or safety bounds:** Normalized cytosolic half-lives, finite `0.05`-unit tear pulses, carried-drug co-clearance `q`, hypothetical MC1R pheomelanin switching, and single-pass `550 nm` IPE transmittance proxies do not calibrate real human drop schedules, ocular clearance, photophobia thresholds, or eye-color changes (`$0` committed spend, `0` quotes sent, `human_intervention_authorized: false`).




## Update — Wave 7 corrected chemistry-comparator reconciliation (2026-12-08, agent-run)

This addendum covers the additive Wave 7 corrected comparator set that closes the two medium Wave 1–4 audit findings (`load_mst_fingerprints` 8/11 fallback and the isovaleryl KT-939 drift). All prior sections above and all pinned historical artifacts (`2026-10-17..26`, `2026-11-09`, `2026-11-10`, `2026-11-15`), `analysis/evaluate_gates.py`, `analysis/gate_criteria.json`, `.github/workflows/paired-washout.yml`, and open PR #3 remained untouched at the time; the archived `ocular-prodrug-library-2026-12-06` and `structural-modeling-2026-12-06` outputs are byte-identical. Wave 8 later regenerated the `settlement-001..007` artifacts, docs and tests with hash-only changes and added MST pin checks to `analysis/verify_artifacts.py` (see the Wave 8 addendum).

### Established within software, archive, and deterministic-computation scope

- **Full 11-reference MST comparator set:** `analysis/reconcile_chemistry_comparators.py` loads all `11` references from `binding-benchmark-run-2026-10-17/identities.csv`, cross-checks the ids against `binding_benchmark_inputs.json`, and fails closed unless exactly `11` distinct parseable references load. The receipted run recomputes Morgan Tanimoto (radius `2`, `2048` bits) for all `29` library and `22` follow-up structures: `dipivefrin_ref` shifts to `0.238 nadolol` and `kt939_bis_pivalate` to `0.153 timolol`, while all `24` unsynthesized designs remain `<= 0.188` (`affinity_predicted: false`).
- **Canonical oxetane KT-939 restoration:** the 7-compound Track A steric panel is rebuilt from the pinned `kt939-comparison-run-2026-10-22/structures.csv:3` SMILES (`CC1(C(=O)Nc2nc(-c3ccc(O)cc3O)cs2)COC1`, asserted equal before embedding), yielding `21`/`27` heavy atoms and `12.50`/`14.74 Å` heavy-atom ETKDGv3/MMFF94s spans (seed `20261206`) instead of `20`/`26` atoms and `12.32`/`15.68 Å`.
- **Machine-readable, receipted deltas:** `analysis/chemistry-comparator-reconciliation-run-2026-12-08/` preserves `mst_all11_tanimoto.csv` (51 × 11 similarity matrix), `structural_panel_oxetane.csv`, `comparison_deltas.csv` (all rows flagged, `12` material shifts), `summary.json`, `SUMMARY.md`, and a `receipt.json` with script SHA-256, six input pins, versions and output hashes. `verify_wave_receipts.py` pins `identities.csv`, `binding_benchmark_inputs.json` and `structures.csv`; the explorer carries the corrected sub-panel.

### Frontier and not established (scientific and experimental scope)

- **2D similarity and one conformer per compound remain proxies:** Morgan Tanimoto is not an affinity predictor, and a single deterministic ETKDGv3 embedding is neither a conformational ensemble nor a docking score. Neither the corrected nearest references nor the `12.50`/`14.74 Å` spans establish ocular permeation, melanin binding, efficacy, safety, or human iris-color change; archived reports retain their original values, so cite the Wave 7 run for corrected comparator numbers.

## Update — Wave 8 settlement-pin reconciliation and 2020-vs-2026 MST cross-source increment (2026-12-11, agent-run)

This addendum records Wave 8, which supersedes the blanket "untouched" scope in the earlier addenda for the settlement surface only. The nine settlement example receipts (`settlement-001..007` contribution, desk-handoff, operations-contribution and gate-readiness-summary where applicable), the seven settlement docs and their tests were regenerated after the evidence-gap matrix gained the binding-comparator note; the regenerated receipt bytes differ only in embedded pin digests. `analysis/export_desk_receipt.py` and `analysis/gate_readiness_summary.py` changed only to emit and pin the refreshed values, and `analysis/verify_artifacts.py` gained additive MST cross-source pin checks. The protected pre-existing runs `binding-benchmark-run-2026-10-17` and `washout-paired-design-simulation-run-2026-11-15` plus `binding_benchmark_inputs.json` remain byte-unchanged.

### Established within software, archive, and deterministic-computation scope

- **Regenerated settlement pins are hash-only:** the default `desk-receipt/1` output is now 21,957 bytes at `eba61fbe9e831d9f0228ed86686144049025e84dbbc53a2c32933ca860bdac4b`, matching the pin at `analysis/test_settlement_contribution.py:78`; `research/evidence-gap-matrix.md` is 14,113 bytes at `c69398676b73286b799e742c7e756ffc0ce9928d62334f5f735edffebad8775e`. Settlement scenario JSON and validator/contract files remain byte-unchanged.
- **Pinned 2020-vs-2026 MST cross-source transcription benchmark:** `analysis/compare_mst_sources_2026.py` re-extracts Vanhanen et al. 2026 Tables 2 and 3 (10 and 9 rows) from the pinned CC BY 4.0 PDF (`982fa2e8…09d6e`, 3,933,635 bytes) and fails closed on the exact 9 probes / 5 shared / 3 2026-only partition, N/A methotrexate and excluded penicillin G run 3. Five paired compounds give a geometric mean Kd ratio of `1.630` (bootstrap 95% CI `0.689–4.558`), Bland–Altman log2 bias `0.705`, Spearman `0.700`, any-run overlap `5/5`, all-run overlap `4/5` (penicillin `1/2`), and source-class agreement `5/5`. The receipt pins the script (`a7fc71b37e72d06c9c931df1b8a1a88b9589664b4c5ff970feca6f8c6f68053d`), assumptions (`8f47c1b0f7276a15643b707f64c2427323d8117b255960c8b3d1004ca8e0e0d6`) and source table (`d98288291f23d2122a7320b374ef61d056853317e6686ebdf3445f73eb8cc3fd`); the receipt itself hashes to `af3570353ebfc5477d60e327a6c5da4366bf9069226f1172da49db1eeda9cb8c`.
- **Classification agreement is largely a literature/transcription check:** the 2026 "Previous classification" column repeats prior-literature labels rather than remeasuring classes, and 4/5 entries cite Hellinen 2020 via references 1 and 2 (`analysis/mst-cross-source-2026-assumptions.json:410`). The `5/5` result is retained but is not independent concordance.

### Frontier and not established (scientific and experimental scope)

- **MST deltas do not establish affinity or iris behaviour:** the panels share senior authors, laboratory lineage, synthetic melanin supplier and core MST approach; only five compounds are paired, the bootstrap interval is wide, method changes are confounded with source differences, and neither run measures iris tissue, ocular exposure, free drug, recovery or withdrawal.
- **Classification levels are coarse:** the extreme→high and mixed→high mappings are imposed for comparability, and agreement hides Kd ratios from 0.35 to 10.7. No gate status, threshold, affinity prediction or clinical claim changes.

## Update — Wave 9 synthetic old-fraction censoring/identifiability sweep (2026-12-15, agent-run)

This addendum records the additive Wave 9 synthetic identifiability sweep after independent review fixes. It preserves all prior sections and leaves legacy washout files, archived run directories, the pinned evidence-gap matrix, gate criteria, verdict and settlement artifacts byte-unchanged.

### Established within software, archive, and deterministic-computation scope

- **Receipted synthetic grid and replay:** `analysis/simulate_washout_identifiability.py` with `analysis/washout_identifiability.py` and frozen `analysis/washout_identifiability_assumptions.json` generated `analysis/washout-identifiability-sweep-run-2026-12-15/` with **192 cells** and **768 arm fits** (2 truth cases x 4 LOD/LOQ pairs x 4 old-fraction SDs x 3 other-readout multipliers x 2 carryover values; 2 generic paired arms x 2 replicates on one synthetic MNT-1 system, timepoints `[0,3,7,14,21]`). The receipt pins `2` outputs (`results.json`, `SWEEP_REPORT.md`), `4` source hashes and the frozen assumptions. A fresh replay in a temporary directory was byte-identical for all three files (`results.json` SHA-256 `08a34e6982f874a5e575f66b255ee944018ab28043041e17adcdc04610beb7b1`, `SWEEP_REPORT.md` `cf76785591ee33dc9ac2c0df583a5029e18e07750de40e5c5d0c8d6ec5696dab`, `receipt.json` `54ec92c8254636523256911e404fab4f7bdd15f6466006b4f58037a8e1f0edd6`).
- **Reproduce/verify:** `PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 analysis/simulate_washout_identifiability.py --assumptions analysis/washout_identifiability_assumptions.json --out analysis/new-washout-identifiability-run`; `PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 analysis/verify_washout_identifiability.py --run analysis/washout-identifiability-sweep-run-2026-12-15 --assumptions analysis/washout_identifiability_assumptions.json` (optional `--receipt-sha256 54ec92c8254636523256911e404fab4f7bdd15f6466006b4f58037a8e1f0edd6`); focused tests `PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -m unittest discover -s analysis -p 'test_*washout*.py' -v`.
- **Independent verifier, metadata checks and CI wiring:** `analysis/verify_washout_identifiability.py` checks strict JSON (duplicate keys/non-finite constants), exact source/output/grid/reference sets, hashes and byte counts, receipt/results/assumptions metadata agreement (date, grid, proposed coordinate, truth order, reference IDs, seeds, fit settings, observation semantics, diagnostic cutoffs, literature, limitations, nonfinite status), runtime python/numpy/scipy versions, exact `inference_scope`, independently recomputed truth-case derived fields (cell outcomes, false/wide IDs, first crossings, LOD slice, proposed-coordinate status), independently reconstructed SeedSequence effects/true parameters and derived metric truths, observation/true-signal/preclip/clipping/CI/metric internal consistency, censoring conservation, null below-LOD encoding, null non-evaluable width ratios, unexpected run-directory files or subdirectories, no cross-truth pooled metrics and all claim-boundary flags; hashes establish file identity only, not scientific validity. `.github/workflows/wave-analysis-checks.yml` runs both new test modules and this verifier pinned to final receipt SHA-256 `54ec92c8254636523256911e404fab4f7bdd15f6466006b4f58037a8e1f0edd6` against the run and assumptions; the paired-washout workflow retains `test_*washout*.py` discovery compatibility. The report-language regression test rejects the stale all-censored/not-evaluable sentence. Focused `test_*washout*.py` passed **87/87**; the full top-level analysis suite passed **384/384**; `analysis/verify_artifacts.py` still verified **129** selected artifacts; `analysis/verify_wave_receipts.py --check-explorer` verified **14** runs, **85** outputs and **21** tracked input pins with byte-identical explorer rebuild.
- **Scientific fixes and synthetic findings (including final corrective pass):** the report template now states that all fits are attempted using one-sided constraints with no-numeric-old recorded and evaluability determined by fit/covariance/width/bias/noncoverage; every fit is attempted even when all old observations are below LOD (`72` small-fast fits have no numeric old observation and are still fit), total residuals include the recorded observed `cell_count`, below-LOD residuals use the conservative synthetic censoring SD `max(2*old_fraction_sd, 0.5*loq, sigma_floor)` rather than an exact censored-normal likelihood, falsely precise requires both bias threshold and non-covering generated truth, clipping distinguishes timepoint counts from fits-with-any-clipping, and SeedSequence hierarchy matches the implementation exactly. The persistent low-turnover truth had `365/384` evaluable-descriptive fits, `7` wide-CI, `12` falsely-precise-narrow-biased-non-covering (`12` cells) and `0` non-evaluable (`120` below-LOD, `96` below-LOQ, `1704` above-LOQ old observations; `96` clipped compound timepoints across `96` fits). The small fast-turnover truth had `269/384` evaluable-descriptive, `68` wide-CI, `2` falsely-precise, `45` covariance-failed, `0` fit-failed, `72` no-numeric-old/all-below-LOD fits across `24` cells still fit (`840` below-LOD, `264` below-LOQ, `816` above-LOQ observations; `78` clipped old-fraction timepoints across `63` fits; `96` clipped compound timepoints across `96` fits). Per-truth status distributions and first grid crossings, including explicit `not_reached_within_grid` (small-fast no-numeric/all-below-LOD first at `0.25/0.40`, covariance failures first at `0.10/0.20`; no all-fits crossing), are in `SWEEP_REPORT.md`; cells are correlated descriptive cases, not probability samples, and no metrics are pooled across truth cases.

### Frontier and not established (scientific and experimental scope)

- **Idealized synthetic detection and diagnostic cutoffs:** the LOD/LOQ rule is not an empirical limit-of-blank or matrix-specific assay model; `experimental_detection_limit_claimed` and `assay_lod_established` are false. Below-LOD one-sided residuals use a conservative synthetic SD and are not an exact censored-normal likelihood; the wide/narrow/bias/non-covering classifications are synthetic unapproved diagnostics, not gate criteria or probabilities. Cell-count errors-in-variables uncertainty is not propagated.
- **0.10 is only a proposed reference coordinate:** `gate_criterion_0_10_status` remains `proposed_not_owner_approved`, `gate_criterion_0_10_used_as_approved` and `gate_passage` are false, and no design adoption, wet-lab work or ocular/clinical claim follows. Owner decisions remain pending.
- **Literature boundary:** targeted search found no direct experimental old-pool or heavy/light melanin-fraction LOD in human melanocytes. Chen 2021 (PMID 33549605, DOI 10.1016/j.jid.2021.01.007) is new-pathway intermediate tracing, not old-polymer LOD; Affenzeller 2019 (PMID 31622353, DOI 10.1371/journal.pone.0223552) is isolated melanin chemical-marker UV LOD/LOQ, not old-fraction LOD; Hou 2025 (PMID 41159291, DOI 10.1111/jocd.70510) is MNT-1 total-pigment washout without old/new separation. No measured values are invented.

## Update — additive systemic-candidate Research Desk dossier (2026-12-15, agent-run)

This addendum covers only the [systemic-candidate literature/database dossier](../research/systemic-candidate-scout-2026-12-15/SYSTEMIC_CANDIDATE_REPORT.md). It does not change the unified numerical waves, evidence-gap matrix, feasibility verdict, gate criteria, settlement outputs, historical Desk indexes, or their scientific boundaries.

### Established within literature, database, and archive scope

- The dossier indexes all **91** campaign runs exactly: **75 searches (64 complete, 11 partial)**, **13 compound jobs (7 complete, 6 failed)**, and **3 complete neighbor jobs**. The **1,258 returned search records are not unique papers**. Six default-runtime RDKit failures remain separately indexed rather than silently resolved.
- The candidate matrix contains **20** candidates/comparators; the source ledger contains **38** records with abstract/full-text/review/case/title-only boundaries. The neighbor inventory preserves all **38** returned structures and full InChIKeys, grouped into **35** connectivity keys. Three parent-reference rows and 35 `unreviewed_structural_neighbor` rows inherit no biological properties.
- A bounded set of **231** raw artifacts preserves all manifest-listed outputs for the seven successful compound and three neighbor jobs plus result/manifest/provider evidence for 25 selected searches, with deterministic email-only redaction and original/stored hashes recorded. The additive receipt hashes **239** dossier outputs and two analysis sources and is **not part of the unified 14-run numerical wave count**.
- `analysis/verify_systemic_candidate_scout.py` checks strict JSON/path confinement, run/status/record counts, fixed source/output/raw-artifact paths and original/stored hashes, controlled candidate promotion and receipt-pinned roles/blockers, complete source/run references, per-source claim/limitation digests, receipt-pinned neighbor identity/classification tuples, and exact additive `14/85/21` accounting. Its focused suite passed **16/16** tests, with subtests for all ten independent hardening findings, parallel raw/inventory mutations, coordinated renames, contradictory report decisions including intervening campaign/clinical wording, and receipt-SHA pinning. Offline CI runs the verifier with the final receipt SHA-256 and the mutation suite.

### Frontier and not established

- **No molecule meets the target product profile.** Lanabecestat/NB-360 are animal BACE2/PMEL benchmarks; AM-6494/PF-06751979/CNP520 are BACE1-selective comparators; alpha-methyl-DL-tyrosine is an experimental rabbit-eye-drop/human-uveal-cell comparator; ML233 is a reversible waterborne zebrafish-development probe; neferine/liensinine are melanophagy tools; thiamidol/KT-939 are human-TYR controls. None establishes systemic or ophthalmic anterior-iris efficacy with functional preservation and recovery.
- **Route and tissue liabilities remain separate.** Oral human exposure is not iris exposure. Skin/hair depigmentation, melanoma-cell suppression, zebrafish washout, topical-skin tolerability, or RPE morphology does not establish posterior-eye/RPE/retinal, inner-ear, skin, hair, or other off-target safety. Moxifloxacin-associated iris injury is not reversible pigment modulation.
- **Evidence depth and attribution are bounded.** Most records are abstracts or titles; title-only records are not efficacy claims. PMC full text was reviewed for the rabbit alpha-methyl-DL-tyrosine, ML233, and T1 papers, but their small/animal/developmental designs and reported adverse findings prevent human or regimen inference. **PMC9674870 Table 2 assigns corneal haze to Blue2's latanoprost+2% inhibitor eye, not inhibitor-only Green rabbits; hyperemia and systemic signs remain attributed to the inhibitor-only Green group as supported.** Extracts and structural neighbors do not inherit isolated-compound or parent activity, exposure, safety, reversibility, or iris selectivity.
- **Next gate, not a regimen:** paired BACE2-vs-BACE1 biochemical selectivity plus human-melanocyte PMEL/melanin/washout, followed only then by route-specific PK/tissue distribution and anterior-iris functional validation. No numeric potency, selectivity, exposure, safety, dose, or owner-approved threshold is invented. No wet-lab work, design adoption, facility contact, spending, or clinical claim occurred.

## Update — zero-docking BACE pair structural readiness (2026-12-15, agent-run)

This addendum covers only the [Wave 11 structural-readiness dossier](../analysis/bace-pair-readiness-run-2026-12-15/BACE_PAIR_READINESS.md). It does not change the unified `14`-run / `85`-output / `21`-input-pin accounting or any prior Wave 10, evidence, gate, or settlement pin.

### Established within structural archive and software scope

- The dossier pins **11** human experimental structures, **11** deposited-frame native ligand SDF poses, **four** exact same-ligand BACE1/BACE2 pairs, three singleton BACE1 controls, and **14** ligand identity rows. Each pose retains deposited coordinates after explicit altloc/occupancy selection and exact isomeric InChIKey round-trip; no conformer was generated. The 6NV7/6UJ1 macrocycles are not treated as an exact pair.
- `analysis/verify_bace_pair_structural_readiness.py` independently checks raw metadata, chains/entities, UniProt/construct mappings, expression/Xaperone status, coordinates, CCD/template/output stereo and hashes, exact pair identities, all preparation-plan flags, source/run linkage, **31** Desk runs and **89** bounded artifacts, strict JSON/CSV schemas, path confinement, and receipt-pinned files. The focused suite passed **17/17** tests, including exact per-compound Desk-run/artifact binding, canonical raw paths, verifier-owned inventory digests, mechanism/plan semantics, complete pair-side metadata, chain/UniProt, stereo, coordinate/frame, source, readiness, path, duplicate-JSON, and receipt mutations.
- Offline verification is pinned in CI: `python -B analysis/verify_bace_pair_structural_readiness.py --receipt-sha256 030036b46a87025b8144088ac8054b55462a17f2d423f8ba39a1e4832f1428ab`.

### Frontier and not established

- `docking_executed=false`, `docking_ready=false`, and `candidate_promotion_allowed=false`. No PDBQT conversion or docking ran. Native coordinates and hashes establish structural/archive identity, not affinity, selectivity, PMEL, pigmentation, iris efficacy, safety, oral activity, dosing, or human use.
- Lanabecestat and provisional neighbors remain not docking-ready because unspecified stereo remains; PF-06751979, lanabecestat, and BACE2-IN-1/3l have no native-pose reference here. Neighbors inherit no property or activity. Protonation/tautomer, receptor-altloc/missing-residue, catalytic-Asp, Xaperone, explicit-water, and equivalent-box preparation remain prospective blockers.
- Next action is paired verubecestat native redocking, followed by the flap, S2prime-water, and 10s-loop pairs only if verubecestat passes on both targets. The predeclared `<=2.0 A` native heavy-atom RMSD plus contact-recovery criterion is synthetic and not owner-approved; any either-target failure stops the wave rather than licensing candidate interpretation.
