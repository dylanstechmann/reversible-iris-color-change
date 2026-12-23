# Settlement-001 Contribution (`reversible-iris-color-change`; legacy contract slug `iris-color-without-contacts`)

*Created: 2026-12-01. Zone: `medical-research`. Site: `earth-subsurface`.*

*AI-assisted personal hobby and learning artifact (agent-run; owner review pending). All settlement-001 entries, washout simulations, and strata reporting fixtures are synthetic and illustrative. This is non-clinical ocular pharmacology evidence auditing only — no clinical, medical, ocular-delivery, or therapeutic claims are made. `human_intervention_authorized` is `false`, `owner_wet_lab_gates_pending` is `true`, `scientific_review` is `not_established_by_this_tool`, `BG-001..015` remain UNRESOLVED, and `sustainability` remains `not_assessed`.*

---

## Purpose and non-clinical boundary

`analysis/settlement_contribution.py` integrates `iris-color-without-contacts` into the cross-repository synthetic `settlement-001` scenario without modifying any pinned evidence matrix, washout archive, or strata fixture.

1. **Ocular-evidence boundary summary (`iris-color-without-contacts/ocular-evidence-boundary-summary/1`):** reads and cross-verifies the pinned paired-washout archive (`analysis/verify_artifacts.py` via `analysis/export_desk_receipt.py`), the per-scenario strata audit (`analysis/audit_strata_reporting.py`), the declared-versus-reported scenario coverage check (`analysis/audit_scenario_coverage.py`), and `research/evidence-gap-matrix.md`. It fails closed if any SHA-256 pin mismatches, the mandatory `old_fraction` isotope readout is absent, any forbidden pooled-scenario or Wilson-interval key appears, or any non-clinical guardrail is violated.
2. **Canonical contribution emitter (`settlement-contribution/1`):** parses the vendored `examples/settlement-001/scenario.json` strictly (rejecting duplicate JSON keys and non-finite constants), consumes the verified boundary summary, and writes canonical UTF-8 LF JSON (`indent=2`, `sort_keys=True`, `ensure_ascii=False`) to `examples/settlement-001/contribution.json`.

Counts carried from `analysis/` stay strictly descriptive within each individual scenario (`kt939_thiamidol_ratio_1_50_boundary`: 3 evaluable / 1 unevaluable / 2 missing; `tpc2_a1_p_ladder_1_05_to_105uM_exploratory`: 2 evaluable / 2 unevaluable / 1 missing; `paired_washout_qc_and_uncollected_controls`: 1 evaluable / 2 unevaluable / 1 missing; and 4 paired-washout scenarios with 9/4/4 full/reduced/minimal observed pairs and 4 shared evaluable pairs each). Missing strata are never coerced to zero, and no cross-scenario pooling or Wilson intervals are reported.

---

## Resource accounting (`not_assessed`, never imputed)

Because this repository covers literature synthesis, synthetic computational modeling, and read-only artifact auditing with all owner wet-lab and facility gates (`G1–G5`, `G7`, `M1–M6`) pending, **all 9 canonical settlement resources remain honestly `not_assessed` (`value: null`)** and are never imputed:

| Canonical resource | Direction | Status | Value | Grounded `source_ref` |
| --- | --- | --- | --- | --- |
| `electricity_kwh_per_day` | `demand` | `not_assessed` | `null` | `research/evidence-gap-matrix.md` |
| `water_l_per_day` | `demand` | `not_assessed` | `null` | `research/evidence-gap-matrix.md` |
| `floor_area_m2` | `demand` | `not_assessed` | `null` | `research/automated-lab-operating-model.md` |
| `crew_hours_per_day` | `demand` | `not_assessed` | `null` | `research/milestone-budget-ledger.md` |
| `robot_hours_per_day` | `demand` | `not_assessed` | `null` | `analysis/export_desk_receipt.py` |
| `drone_flight_minutes_per_day` | `demand` | `not_assessed` | `null` | `METHODS.md` |
| `oxygen_kg_per_day` | `demand` | `not_assessed` | `null` | `METHODS.md` |
| `consumables_kg_per_day` | `demand` | `not_assessed` | `null` | `research/milestone-budget-ledger.md` |
| `food_kcal_per_day` | `demand` | `not_assessed` | `null` | `README.md` |

---

## Service declarations and cross-repository dependencies

| Service ID | Direction | Counterpart zone | Status | Scope |
| --- | --- | --- | --- | --- |
| `ocular_pharmacology_evidence` | `provides` | `medical-research` | `evidence_only` | Non-clinical ocular pharmacology and iris-pigmentation evidence auditing, pinned paired-washout verification, and per-scenario strata auditing |
| `evidence_desk` | `needs` | `medical-research` | `evidence_only` | Research Desk cross-study provenance publishing and SHA-256 receipt indexing (`regen-workbench`) |
| `power_and_water_utilities` | `needs` | `life-support` | `planned` | Planned utility coordination for any future owner-authorized study infrastructure (no current physical load assessed or authorized) |

Declared repository dependencies:
- `habitat-resource-sandbox`: canonical `settlement-001` scenario contract (`settlement-scenario/1`), contribution checker (`settlement.py`), and planned `life-support` utility ledger coordination.
- `regen-workbench`: Research Desk downstream consumer and cross-study evidence catalog indexing deterministic desk receipts.
- `humanoid-robotics`: downstream inert-lab-custody scope declared in desk receipts (`evidence_and_inert_barcode_logistics_only`; no wet-lab or clinical authorization).

Upstream scientific data tables, accessions, and software dependencies remain credited in [`data/ACCESSIONS.tsv`](../data/ACCESSIONS.tsv) and [`METHODS.md`](../METHODS.md).

---

## Reproducible CLI commands

Run from the repository root with Python 3.12 (standard library only):

```bash
# Emit canonical settlement-001 contribution JSON
python3 -B analysis/settlement_contribution.py \
  --scenario examples/settlement-001/scenario.json \
  --out examples/settlement-001/contribution.json

# Verify committed contribution bytes match the deterministic emitter exactly
python3 -B analysis/settlement_contribution.py \
  --scenario examples/settlement-001/scenario.json \
  --check examples/settlement-001/contribution.json

# Inspect the verified ocular-evidence boundary summary (read-only)
python3 -B analysis/settlement_contribution.py --mode boundary-summary

# Run the cross-repository contract checker (read-only)
python3 -B /workspace/habitat-resource-sandbox/settlement.py \
  validate-contribution examples/settlement-001/contribution.json

# Run settlement contribution unit and pin regression tests
python3 -B -m unittest discover -s analysis -p 'test_settlement_contribution.py' -v
```

---

## Pinned SHA-256 digests

| Artifact | Bytes | SHA-256 |
| --- | ---: | --- |
| `examples/settlement-001/scenario.json` (vendored canonical scenario) | 6432 | `7f0afd3e4553a3ba2560fba8256aba6ba68c4c8fb0c75b495e51cb2317f73e00` |
| `examples/settlement-001/contribution.json` (committed contribution; regenerated 2026-12-11, hash-only change) | 7594 | `79defa13933f7c5e8e54626a211058407e269ad1f5125f1921e058f3bfa61b1c` |
| `research/evidence-gap-matrix.md` (read-only pin) | — | `c69398676b73286b799e742c7e756ffc0ce9928d62334f5f735edffebad8775e` |
| `analysis/washout-paired-design-simulation-run-2026-11-15/receipt.json` (read-only pin) | — | `1d148ac8e49a084824f42fedce94dfd74e1d621ce5d569e12329999ada575082` |
| `analysis/washout-paired-design-simulation-run-2026-11-15/results.json` (read-only pin) | — | `15b93eb9598093d710c57f0074604968c39dd5fecc1f778e75523a8d2ad3a11d` |
| `analysis/washout_design_assumptions.json` (read-only pin) | — | `c16af9c21afaea313eb5bead6d229f67eb7c3e42b98c1e69378d19c81dc9ef3f` |
| `analysis/strata-reporting-fixture.json` (read-only pin) | — | `c4571e17852ba2775b478118ab6b42440d6c17e6c7a6cf7e5e3e01a59e2aa974` |
| Serialized `desk-receipt/1` (`analysis/export_desk_receipt.py`; regenerated 2026-12-11, hash-only change) | 21957 | `eba61fbe9e831d9f0228ed86686144049025e84dbbc53a2c32933ca860bdac4b` |
| Serialized `iris-scenario-coverage-audit/1` (`analysis/audit_scenario_coverage.py`) | — | `42ef513796ed3b9f753e83956d57fdd435655ae8de29065313ba99e9f75b84ca` |

Wave 8 regenerated the settlement example receipts on 2026-12-11; the regenerated files differ only in embedded pin digests, while scenario JSON and validator/contract files remain byte-unchanged.

These digests check software reproducibility and archived file identity only; they do not establish scientific, biological, or clinical suitability.
