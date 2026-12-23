# Settlement-004 Operations Contribution (`reversible-iris-color-change`; legacy contract slug `iris-color-without-contacts`)

*Created: 2026-12-02. Zone: `medical-research`. Active task sites: 6 enclosed crewed habitats (`earth-subsurface`, `earth-underwater`, `mars-subsurface`, `moon-subsurface`, `orbital-station`, `sky-island`) plus `deep-space-ship` (`comparative_transit_ledger`, offline archive and washout verification only); `satellite-platform` and `earth-surface-rural-florida` remain excluded.*

*AI-assisted personal hobby and learning artifact (agent-run; owner review pending). All `settlement-004` weekly task hours, paired-washout simulations, and strata reporting fixtures are synthetic and illustrative. This repository covers non-clinical cosmetic ocular-pigmentation and washout evidence auditing only — it makes no biological aging-hallmark, anti-aging, longevity-intervention, clinical, medical, ocular-delivery, therapeutic, wet-lab, flight, or habitation readiness claim. `human_intervention_authorized` is `false`, `confirmatory_claim_allowed` is `false`, `owner_wet_lab_gates_pending` is `true`, `BG-001..015` remain UNRESOLVED, `sustainability` remains `not_assessed`, `physical_flight_ready` remains `false`, and `habitability_assessed` remains `false`.*

---

## Purpose and non-clinical / non-longevity boundary

`analysis/settlement_004_contribution.py` builds on the vendored byte-exact `settlement-004` contract module (`analysis/settlement_004_contract.py`) and canonical 9-site / 20-repository scenario (`examples/settlement-004/scenario.json`, `settlement-operations-scenario/2`) without modifying `examples/settlement-001/*`, `examples/settlement-002/*`, `examples/settlement-003/*`, `analysis/settlement_operations.py`, or any pinned repository evidence artifact:

1. **Read-only reuse of verified ocular-evidence pins:** calls `build_ocular_evidence_boundary_summary()` from `analysis/settlement_contribution.py` read-only (verifying `research/evidence-gap-matrix.md`, the paired-washout archive via `analysis/verify_artifacts.py` and `analysis/export_desk_receipt.py`, per-scenario strata auditing via `analysis/audit_strata_reporting.py`, and declared-versus-reported coverage via `analysis/audit_scenario_coverage.py`), verifies the measured Sarna & Swartz (1988) eumelanin and pheomelanin extinction CSV pins (`analysis/melanin-spectra/`), and checks the vendored `examples/settlement-004/scenario.json` and `analysis/settlement_004_contract.py` SHA-256 digests.
2. **Canonical operations contribution (`operations-contribution/2`):** emits deterministic UTF-8 LF JSON (`indent=2`, `sort_keys=True`, `ensure_ascii=False`) to [`examples/settlement-004/operations-contribution.json`](../examples/settlement-004/operations-contribution.json) via the `emit-settlement-004` CLI subcommand and validates every `source_ref` on disk against this repository root.
3. **Honest empty longevity and capability arrays:** declares `capabilities: []` (this evidence-auditing repository supplies no crew, robotics, drone, equipment, fabrication-bay, or autonomous software-agent capacity), `longevity_links: []`, and `longevity_hallmarks: []` on every task, paired with a required non-empty `longevity_note` stating explicitly that `iris-color-without-contacts` studies non-clinical cosmetic iris-pigmentation and washout evidence only and makes no biological aging-hallmark, anti-aging, longevity-intervention, or `evidence_depth` claim (the `settlement-004` scenario references López-Otín et al. 2023 and `evidence_depth_grades` as a shared cross-repo vocabulary only).

---

## Synthetic weekly tasks (`medical-research`)

All task hours are synthetic `declared_assumption` placeholders (totaling `1` h/wk `S0_software_only` automated verification plus `1` h/wk `S3_crew_judgement_only` human review per active site). Because `deep-space-ship` is upgraded in `settlement-004` from `exploratory_deferred` to `comparative_transit_ledger` via 5/5 synthetic physical ledgers (still with `physical_flight_ready=false` and `habitability_assessed=false`), the same 3 non-clinical evidence-verification tasks extend from the 6 enclosed habitats to include `deep-space-ship` for offline archive and washout verification only:

| Task ID | Safety class | Required skills | Hours / wk | Sites (6 enclosed habitats + `deep-space-ship`) | `source_ref` | `longevity_hallmarks` |
| --- | --- | --- | ---: | --- | --- | --- |
| `iris-color-without-contacts:automated-strata-and-desk-provenance-audit` | `S0_software_only` | `data_review_evidence` | `0.5` | `deep-space-ship`, `earth-subsurface`, `earth-underwater`, `mars-subsurface`, `moon-subsurface`, `orbital-station`, `sky-island` | `analysis/export_desk_receipt.py` | `[]` |
| `iris-color-without-contacts:automated-washout-artifact-verification` | `S0_software_only` | `data_review_evidence` | `0.5` | `deep-space-ship`, `earth-subsurface`, `earth-underwater`, `mars-subsurface`, `moon-subsurface`, `orbital-station`, `sky-island` | `analysis/verify_artifacts.py` | `[]` |
| `iris-color-without-contacts:human-nonclinical-ocular-evidence-review` | `S3_crew_judgement_only` | `data_review_evidence` | `1` | `deep-space-ship`, `earth-subsurface`, `earth-underwater`, `mars-subsurface`, `moon-subsurface`, `orbital-station`, `sky-island` | `research/evidence-gap-matrix.md` | `[]` |

Excluded sites from the 9-site `settlement-004` scenario:
- `satellite-platform`: uncrewed microgravity platform (`0` crew h/wk; `not_applicable` for human-resident ocular-pigmentation auditing).
- `earth-surface-rural-florida`: terrestrial agricultural field site (`rural-florida-agriculture` scope, outside `medical-research`).

---

## Dependencies and credits

Declared repository dependencies:
- `habitat-resource-sandbox`: canonical `settlement-004` 9-site / 20-repo operations scenario contract (`settlement-operations-scenario/2`), vendored validator (`settlement_004_contract.py`), and crew capacity baselines across the 6 enclosed habitats plus `deep-space-ship` (`comparative_transit_ledger` via 5/5 synthetic ledgers; `BG-001..015` unresolved, `sustainability` `not_assessed`, `physical_flight_ready=false`, `habitability_assessed=false`).
- `humanoid-robotics`: downstream inert-lab-custody scope recorded in desk receipts (`evidence_and_inert_barcode_logistics_only`; no wet-lab, ocular-delivery, or clinical authorization).
- `regen-benchmark-kit`: shared `medical-research` grouped-split and leakage-audit discipline (keeping related donors, plates, and batches together with byte-hashed inputs and non-pooled evaluation), informing non-clinical ocular washout/strata audit hygiene without claiming biological validation or aging-hallmark links.
- `regen-workbench`: Research Desk evidence desk and software-agent provenance indexing for `medical-research` receipts (`desk-receipt/1`) and `settlement-002`/`003`/`004` handoffs (`scientific_review=unrecorded_in_catalog`, `confirmatory_claim_allowed=false`).

Upstream scientific data tables, accessions, and software dependencies remain credited in [`data/ACCESSIONS.tsv`](../data/ACCESSIONS.tsv), [`METHODS.md`](../METHODS.md), [`analysis/melanin-spectra/README.md`](../analysis/melanin-spectra/README.md) (Sarna & Swartz 1988 extinction coefficients via OMLC / University of Waterloo NPSG), and [`analysis/cie-tables/README.md`](../analysis/cie-tables/README.md) (CIE 1931 2° observer and illuminant D65, CC BY-SA 4.0).

---

## Reproducible CLI commands

Run from the repository root with Python 3.12 (standard library only):

```bash
# Emit canonical settlement-004 operations contribution JSON
python3 -B analysis/settlement_004_contribution.py emit-settlement-004 \
  --scenario examples/settlement-004/scenario.json \
  --out examples/settlement-004/operations-contribution.json

# Verify vendored contract/scenario pins, byte-exact contribution, and on-disk source_refs
python3 -B analysis/settlement_004_contribution.py check

# Validate using the portable vendored settlement_004_contract.py validator
python3 -B analysis/settlement_004_contract.py validate-contribution \
  examples/settlement-004/operations-contribution.json \
  --scenario examples/settlement-004/scenario.json \
  --repo-root .

# Run settlement-004 unit and pin regression tests
.venv/bin/python -B -m unittest discover -s analysis -p 'test_settlement_004.py' -v
```

---

## Pinned SHA-256 digests

| Artifact | Bytes | SHA-256 |
| --- | ---: | --- |
| `examples/settlement-004/scenario.json` (vendored canonical scenario) | 12094 | `a6294aebab8d506ac3039c3cfb3256060952581cf8ce54d9908264246b12846b` |
| `analysis/settlement_004_contract.py` (vendored byte-exact validator/helpers) | 47100 | `79caca0e4e5c874382bf08ba822a8ce6b73cd934e2cd99ef1244705afa416a47` |
| `examples/settlement-004/operations-contribution.json` (committed contribution; regenerated 2026-12-11, hash-only change) | 7989 | `f93faba1831f8c4126d5e7e074be2d8629b2fccc5fc28360b52dfdf3141c763a` |
| `research/evidence-gap-matrix.md` (read-only pin) | 14113 | `c69398676b73286b799e742c7e756ffc0ce9928d62334f5f735edffebad8775e` |
| `analysis/washout-paired-design-simulation-run-2026-11-15/receipt.json` (read-only pin) | 6066 | `1d148ac8e49a084824f42fedce94dfd74e1d621ce5d569e12329999ada575082` |
| `analysis/strata-reporting-fixture.json` (read-only pin) | 8598 | `c4571e17852ba2775b478118ab6b42440d6c17e6c7a6cf7e5e3e01a59e2aa974` |
| `analysis/melanin-spectra/sarna_swartz_1988_eumelanin.csv` (read-only pin) | 1244 | `103a08947ae68d86fd013abbe5e7d443f2ab3fc45d8953110c340ddaec110e63` |
| `analysis/melanin-spectra/sarna_swartz_1988_pheomelanin.csv` (read-only pin) | 1276 | `7cbd64699fef8e319d1503fd8651f954ba6886ffe6e4d7d8623ab37726488df5` |
| `analysis/settlement_operations.py` (settlement-003 validator preserved untouched) | 43666 | `fb45a5010c0db2917913efa9fc7dfab8d63b81b9a0612ff7718751b9122ec402` |
| `examples/settlement-003/scenario.json` (preserved untouched) | 11221 | `c5ec0463af9f6ed752ff8cb39713ca837bd8c80b98f7d0114fa46f3c4c8219c6` |
| `examples/settlement-003/operations-contribution.json` (regenerated 2026-12-11; hash-only change) | 7001 | `f8f65125fab9c1fbcb375f92f058f8da9c750f0edfd67b3309ac27f7a1a3d2db` |
| `examples/settlement-002/scenario.json` (preserved untouched) | 9129 | `6ea84242c01b3dfdb44ce62723e6de99651c0ccab531f7f120cfd0ea1b35e9ea` |
| `examples/settlement-002/contribution.json` (regenerated 2026-12-11; hash-only change) | 37454 | `33f194d0c53329eb406f2fdd3c7d04551c7072b9bbd401ef182884c7f89ddc6e` |
| `examples/settlement-002/desk-handoff.json` (regenerated 2026-12-11; hash-only change) | 6872 | `323263e3e38ab6987cb9e5601783b83a55d42c93ff3a64bd67591a128348d48b` |
| `examples/settlement-001/scenario.json` (preserved untouched) | 6432 | `7f0afd3e4553a3ba2560fba8256aba6ba68c4c8fb0c75b495e51cb2317f73e00` |
| `examples/settlement-001/contribution.json` (regenerated 2026-12-11; hash-only change) | 7594 | `79defa13933f7c5e8e54626a211058407e269ad1f5125f1921e058f3bfa61b1c` |

Wave 8 regenerated the settlement example receipts on 2026-12-11; the regenerated files differ only in embedded pin digests, while scenario JSON and validator/contract files remain byte-unchanged.

These digests check software reproducibility and archived file identity only; they do not establish scientific, biological, longevity, ocular-delivery, flight, habitation, or clinical suitability.
