# Settlement-003 Operations Contribution (`reversible-iris-color-change`; legacy contract slug `iris-color-without-contacts`)

*Created: 2026-12-01. Zone: `medical-research`. Active task sites: 6 crewed research sites (`earth-subsurface`, `earth-underwater`, `mars-subsurface`, `moon-subsurface`, `orbital-station`, `sky-island`); `satellite-platform` and `earth-surface-rural-florida` excluded; `deep-space-ship` remains `exploratory_deferred`.*

*AI-assisted personal hobby and learning artifact (agent-run; owner review pending). All `settlement-003` weekly task hours, paired-washout simulations, and strata reporting fixtures are synthetic and illustrative. This repository covers non-clinical cosmetic ocular-pigmentation and washout evidence auditing only — it makes no biological aging-hallmark, anti-aging, longevity-intervention, clinical, medical, ocular-delivery, therapeutic, wet-lab, or habitation readiness claim. `human_intervention_authorized` is `false`, `confirmatory_claim_allowed` is `false`, `owner_wet_lab_gates_pending` is `true`, `BG-001..015` remain UNRESOLVED, `sustainability` remains `not_assessed`, and `deep-space-ship` remains `exploratory_deferred`.*

---

## Purpose and non-clinical / non-longevity boundary

`analysis/settlement_operations_contribution.py` builds on the vendored byte-exact `settlement-003` contract module (`analysis/settlement_operations.py`) and canonical scenario (`examples/settlement-003/scenario.json`, `settlement-operations-scenario/1`) without modifying `examples/settlement-001/*`, `examples/settlement-002/*`, or any pinned repository evidence artifact:

1. **Read-only reuse of verified ocular-evidence pins:** calls `build_ocular_evidence_boundary_summary()` from `analysis/settlement_contribution.py` read-only (verifying `research/evidence-gap-matrix.md`, the paired-washout archive via `analysis/verify_artifacts.py` and `analysis/export_desk_receipt.py`, per-scenario strata auditing via `analysis/audit_strata_reporting.py`, and declared-versus-reported coverage via `analysis/audit_scenario_coverage.py`), verifies the measured Sarna & Swartz (1988) eumelanin and pheomelanin extinction CSV pins (`analysis/melanin-spectra/`), and checks the vendored `examples/settlement-003/scenario.json` SHA-256 digest.
2. **Canonical operations contribution (`operations-contribution/1`):** emits deterministic UTF-8 LF JSON (`indent=2`, `sort_keys=True`, `ensure_ascii=False`) to [`examples/settlement-003/operations-contribution.json`](../examples/settlement-003/operations-contribution.json) via the `emit-settlement-003` CLI subcommand and validates every `source_ref` on disk against this repository root.
3. **Honest empty longevity and capability arrays:** declares `capabilities: []` (this evidence-auditing repository supplies no crew, robotics, drone, equipment, fabrication-bay, or autonomous software-agent capacity), `longevity_links: []`, and `longevity_hallmarks: []` on every task, paired with a required non-empty `longevity_note` stating explicitly that `iris-color-without-contacts` studies non-clinical cosmetic iris-pigmentation and washout evidence only and makes no aging-hallmark or longevity-intervention claim (the `settlement-003` scenario references López-Otín et al. 2023 as a shared cross-repo vocabulary only).

---

## Synthetic weekly tasks (`medical-research`)

All task hours are synthetic `declared_assumption` placeholders (totaling `1` h/wk `S0_software_only` automated verification plus `1` h/wk `S3_crew_judgement_only` human review per crewed research site):

| Task ID | Safety class | Required skills | Hours / wk | Sites (6 crewed research) | `source_ref` | `longevity_hallmarks` |
| --- | --- | --- | ---: | --- | --- | --- |
| `iris-color-without-contacts:automated-strata-and-desk-provenance-audit` | `S0_software_only` | `data_review_evidence` | `0.5` | `earth-subsurface`, `earth-underwater`, `mars-subsurface`, `moon-subsurface`, `orbital-station`, `sky-island` | `analysis/export_desk_receipt.py` | `[]` |
| `iris-color-without-contacts:automated-washout-artifact-verification` | `S0_software_only` | `data_review_evidence` | `0.5` | `earth-subsurface`, `earth-underwater`, `mars-subsurface`, `moon-subsurface`, `orbital-station`, `sky-island` | `analysis/verify_artifacts.py` | `[]` |
| `iris-color-without-contacts:human-nonclinical-ocular-evidence-review` | `S3_crew_judgement_only` | `data_review_evidence` | `1` | `earth-subsurface`, `earth-underwater`, `mars-subsurface`, `moon-subsurface`, `orbital-station`, `sky-island` | `research/evidence-gap-matrix.md` | `[]` |

Excluded sites from the 9-site `settlement-003` scenario:
- `satellite-platform`: uncrewed microgravity platform (`0` crew h/wk; `not_applicable` for human-resident ocular-pigmentation auditing).
- `earth-surface-rural-florida`: terrestrial agricultural field site (`rural-florida-agriculture` scope, outside `medical-research`).
- `deep-space-ship`: remains `exploratory_deferred` (`0` crew h/wk).

---

## Dependencies and credits

Declared repository dependencies:
- `habitat-resource-sandbox`: canonical `settlement-003` 9-site operations scenario contract (`settlement-operations-scenario/1`), vendored validator (`settlement_operations.py`), and crew capacity baselines across the 6 crewed research sites.
- `humanoid-robotics`: downstream inert-lab-custody scope recorded in desk receipts (`evidence_and_inert_barcode_logistics_only`; no wet-lab, ocular-delivery, or clinical authorization).
- `regen-workbench`: Research Desk downstream consumer and software-agent evidence indexing for medical-research provenance receipts (`desk-receipt/1`) and `settlement-002`/`settlement-003` handoffs (`scientific_review=unrecorded_in_catalog`, `confirmatory_claim_allowed=false`).

Upstream scientific data tables, accessions, and software dependencies remain credited in [`data/ACCESSIONS.tsv`](../data/ACCESSIONS.tsv), [`METHODS.md`](../METHODS.md), [`analysis/melanin-spectra/README.md`](../analysis/melanin-spectra/README.md) (Sarna & Swartz 1988 extinction coefficients via OMLC / University of Waterloo NPSG), and [`analysis/cie-tables/README.md`](../analysis/cie-tables/README.md) (CIE 1931 2° observer and illuminant D65, CC BY-SA 4.0).

---

## Reproducible CLI commands

Run from the repository root with Python 3.12 (standard library only):

```bash
# Emit canonical settlement-003 operations contribution JSON
python3 -B analysis/settlement_operations_contribution.py emit-settlement-003 \
  --scenario examples/settlement-003/scenario.json \
  --out examples/settlement-003/operations-contribution.json

# Verify vendored validator/scenario pins, byte-exact contribution, and on-disk source_refs
python3 -B analysis/settlement_operations_contribution.py check

# Validate using the vendored settlement_operations.py contract checker
python3 -B analysis/settlement_operations.py validate-contribution \
  examples/settlement-003/operations-contribution.json \
  --scenario examples/settlement-003/scenario.json \
  --repo-root .

# Validate using the hub contract checker (read-only)
python3 -B /workspace/habitat-resource-sandbox/settlement_operations.py validate-contribution \
  examples/settlement-003/operations-contribution.json \
  --scenario examples/settlement-003/scenario.json \
  --repo-root .

# Run settlement-003 unit and pin regression tests
.venv/bin/python -B -m unittest discover -s analysis -p 'test_settlement_operations.py' -v
```

---

## Pinned SHA-256 digests

| Artifact | Bytes | SHA-256 |
| --- | ---: | --- |
| `examples/settlement-003/scenario.json` (vendored canonical scenario) | 11221 | `c5ec0463af9f6ed752ff8cb39713ca837bd8c80b98f7d0114fa46f3c4c8219c6` |
| `analysis/settlement_operations.py` (vendored byte-exact validator/helpers) | 43666 | `fb45a5010c0db2917913efa9fc7dfab8d63b81b9a0612ff7718751b9122ec402` |
| `examples/settlement-003/operations-contribution.json` (committed contribution; regenerated 2026-12-11, hash-only change) | 7001 | `f8f65125fab9c1fbcb375f92f058f8da9c750f0edfd67b3309ac27f7a1a3d2db` |
| `research/evidence-gap-matrix.md` (read-only pin) | 14113 | `c69398676b73286b799e742c7e756ffc0ce9928d62334f5f735edffebad8775e` |
| `analysis/washout-paired-design-simulation-run-2026-11-15/receipt.json` (read-only pin) | 6066 | `1d148ac8e49a084824f42fedce94dfd74e1d621ce5d569e12329999ada575082` |
| `analysis/strata-reporting-fixture.json` (read-only pin) | 8598 | `c4571e17852ba2775b478118ab6b42440d6c17e6c7a6cf7e5e3e01a59e2aa974` |
| `analysis/melanin-spectra/sarna_swartz_1988_eumelanin.csv` (read-only pin) | 1244 | `103a08947ae68d86fd013abbe5e7d443f2ab3fc45d8953110c340ddaec110e63` |
| `analysis/melanin-spectra/sarna_swartz_1988_pheomelanin.csv` (read-only pin) | 1276 | `7cbd64699fef8e319d1503fd8651f954ba6886ffe6e4d7d8623ab37726488df5` |
| `examples/settlement-002/scenario.json` (preserved untouched) | 9129 | `6ea84242c01b3dfdb44ce62723e6de99651c0ccab531f7f120cfd0ea1b35e9ea` |
| `examples/settlement-002/contribution.json` (regenerated 2026-12-11; hash-only change) | 37454 | `33f194d0c53329eb406f2fdd3c7d04551c7072b9bbd401ef182884c7f89ddc6e` |
| `examples/settlement-002/desk-handoff.json` (regenerated 2026-12-11; hash-only change) | 6872 | `323263e3e38ab6987cb9e5601783b83a55d42c93ff3a64bd67591a128348d48b` |
| `examples/settlement-001/scenario.json` (preserved untouched) | 6432 | `7f0afd3e4553a3ba2560fba8256aba6ba68c4c8fb0c75b495e51cb2317f73e00` |
| `examples/settlement-001/contribution.json` (regenerated 2026-12-11; hash-only change) | 7594 | `79defa13933f7c5e8e54626a211058407e269ad1f5125f1921e058f3bfa61b1c` |

Wave 8 regenerated the settlement example receipts on 2026-12-11; the regenerated files differ only in embedded pin digests, while scenario JSON and validator/contract files remain byte-unchanged.

These digests check software reproducibility and archived file identity only; they do not establish scientific, biological, longevity, ocular-delivery, or clinical suitability.
