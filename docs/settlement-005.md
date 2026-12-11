# Settlement-005 Operations Contribution (`reversible-iris-color-change`; legacy contract slug `iris-color-without-contacts`)

*Created: 2026-12-02. Zone: `medical-research`. Active task sites: 6 enclosed crewed habitats (`earth-subsurface`, `earth-underwater`, `mars-subsurface`, `moon-subsurface`, `orbital-station`, `sky-island`) plus `deep-space-ship` (`comparative_transit_ledger`, offline archive and washout verification only); `satellite-platform` and `earth-surface-rural-florida` remain excluded.*

*AI-assisted personal hobby and learning artifact (agent-run; owner review pending). All `settlement-005` weekly task hours, paired-washout simulations, measured-melanin optics QC runs, and strata reporting fixtures are synthetic and illustrative. This repository covers non-clinical cosmetic ocular-pigmentation and washout evidence auditing only — it makes zero biological aging-hallmark, anti-aging, longevity-intervention, clinical, medical, ocular-delivery, therapeutic, wet-lab, flight, or habitation readiness claims. `human_intervention_authorized` is `false`, `confirmatory_claim_allowed` is `false`, `owner_wet_lab_gates_pending` is `true`, `BG-001..015` remain UNRESOLVED, `sustainability` remains `not_assessed`, `physical_flight_ready` remains `false`, and `habitability_assessed` remains `false`.*

---

## Purpose and non-clinical / non-longevity boundary

`analysis/settlement_005_contribution.py` builds on the vendored byte-exact `settlement-005` contract module (`analysis/settlement_005_contract.py`) and canonical 9-site / 14-active-repository (+ 6 retired `settlement-004` repositories recorded read-only in `retired_repos`) scenario (`examples/settlement-005/scenario.json`, `settlement-operations-scenario/3`) without modifying `examples/settlement-001/*` through `examples/settlement-004/*`, `analysis/settlement_operations.py`, `analysis/settlement_004_contract.py`, `analysis/settlement_004_contribution.py`, or any pinned repository evidence or optical-table artifact:

1. **Read-only reuse of verified ocular-evidence and optics pins:** calls `build_ocular_evidence_boundary_summary()` from `analysis/settlement_contribution.py` read-only (verifying `research/evidence-gap-matrix.md`, the paired-washout archive via `analysis/verify_artifacts.py` and `analysis/export_desk_receipt.py`, per-scenario strata auditing via `analysis/audit_strata_reporting.py`, and declared-versus-reported coverage via `analysis/audit_scenario_coverage.py`), verifies the measured Sarna & Swartz (1988) eumelanin and pheomelanin extinction CSV pins (`analysis/melanin-spectra/`) and CIE 1931 2° observer / D65 illuminant CSV pins (`analysis/cie-tables/`), and checks the vendored `examples/settlement-005/scenario.json` and `analysis/settlement_005_contract.py` SHA-256 digests.
2. **Canonical operations contribution (`operations-contribution/3`):** emits deterministic UTF-8 LF JSON (`indent=2`, `sort_keys=True`, `ensure_ascii=False`) to [`examples/settlement-005/operations-contribution.json`](../examples/settlement-005/operations-contribution.json) via the `emit-settlement-005` CLI subcommand and validates every `source_ref` on disk against this repository root.
3. **Honest empty longevity and capability arrays:** declares `capabilities: []` (this evidence-auditing repository supplies no crew, robotics, drone, equipment, fabrication-bay, or autonomous software-agent capacity), `longevity_links: []`, and `longevity_hallmarks: []` on every task, paired with a required non-empty `longevity_note` stating explicitly that `iris-color-without-contacts` studies non-clinical cosmetic iris-pigmentation and washout evidence auditing only and makes zero biological aging-hallmark, anti-aging, longevity-intervention, `evidence_depth`, or `owner_review_status` aging-hallmark claims (the `settlement-005` scenario references López-Otín et al. 2023, `evidence_depth_grades`, and `owner_review_statuses` as a shared cross-repo vocabulary only).
4. **Live-only dependencies and internalized measured-melanin optics / gate QC:** drops retired `regen-benchmark-kit` from scenario active-repo checks and `dependencies`, internalizes measured-melanin optics + CIE 1931 colorimetry + non-pooling donor/plate strata QC into `iris-color-without-contacts:measured-melanin-optics-and-gate-qc` (`S0_software_only`, `source_ref: "analysis/simulate_hue_window_measured.py"`), and links only the 5 active counterparties (`base-editing-evidence`, `geroscience-compound-atlas`, `habitat-resource-sandbox`, `humanoid-robotics`, and `regen-workbench`).

---

## Synthetic weekly tasks (`medical-research`)

All task hours are synthetic `declared_assumption` placeholders (totaling `1.5` h/wk `S0_software_only` automated verification and internalized optics/gate QC plus `1` h/wk `S3_crew_judgement_only` human review per active site). Because `deep-space-ship` remains in `comparative_transit_ledger` via 5/5 frozen synthetic physical ledgers (still with `physical_flight_ready=false` and `habitability_assessed=false`), all 4 non-clinical evidence-verification tasks span the 6 enclosed crewed habitats plus `deep-space-ship` for offline archive and washout verification only:

| Task ID | Safety class | Required skills | Hours / wk | Sites (6 enclosed habitats + `deep-space-ship`) | `source_ref` | `longevity_hallmarks` |
| --- | --- | --- | ---: | --- | --- | --- |
| `iris-color-without-contacts:automated-strata-and-desk-provenance-audit` | `S0_software_only` | `data_review_evidence` | `0.5` | `deep-space-ship`, `earth-subsurface`, `earth-underwater`, `mars-subsurface`, `moon-subsurface`, `orbital-station`, `sky-island` | `analysis/export_desk_receipt.py` | `[]` |
| `iris-color-without-contacts:automated-washout-artifact-verification` | `S0_software_only` | `data_review_evidence` | `0.5` | `deep-space-ship`, `earth-subsurface`, `earth-underwater`, `mars-subsurface`, `moon-subsurface`, `orbital-station`, `sky-island` | `analysis/verify_artifacts.py` | `[]` |
| `iris-color-without-contacts:human-nonclinical-ocular-evidence-review` | `S3_crew_judgement_only` | `data_review_evidence` | `1` | `deep-space-ship`, `earth-subsurface`, `earth-underwater`, `mars-subsurface`, `moon-subsurface`, `orbital-station`, `sky-island` | `research/evidence-gap-matrix.md` | `[]` |
| `iris-color-without-contacts:measured-melanin-optics-and-gate-qc` | `S0_software_only` | `data_review_evidence` | `0.5` | `deep-space-ship`, `earth-subsurface`, `earth-underwater`, `mars-subsurface`, `moon-subsurface`, `orbital-station`, `sky-island` | `analysis/simulate_hue_window_measured.py` | `[]` |

Excluded sites from the 9-site `settlement-005` scenario:
- `satellite-platform`: uncrewed microgravity platform (`0` crew h/wk; `not_applicable` for human-resident ocular-pigmentation auditing).
- `earth-surface-rural-florida`: terrestrial agricultural field site (`rural-florida-agriculture` scope, outside `medical-research`).

---

## Live dependencies and credits

Declared active repository dependencies (all 6 pruned `settlement-004` repositories, including `regen-benchmark-kit`, are excluded from live dependencies):
- `base-editing-evidence`: shared non-pooling cell/donor denominator and deterministic SHA-256 receipt audit discipline alongside an explicit pigmentation scope boundary keeping reversible cosmetic iris-pigmentation pharmacology strictly separate from DNA base-editing interventions.
- `geroscience-compound-atlas`: shared hash-pinned assay-provenance and source-to-claim identifier-audit discipline (refusing stale or unmapped records and separating unreviewed grades), informing non-clinical ocular compound-evidence hygiene without importing biological aging-hallmark, anti-aging, or longevity-intervention claims.
- `habitat-resource-sandbox`: canonical `settlement-005` 9-site / 14-active-repo (+ 6 retired repos pinned read-only) operations scenario contract (`settlement-operations-scenario/3`), vendored validator (`settlement_005_contract.py`), and crew capacity baselines across the 6 enclosed habitats plus `deep-space-ship` (`comparative_transit_ledger` via 5/5 synthetic ledgers; `BG-001..015` unresolved, `sustainability` `not_assessed`, `physical_flight_ready=false`, `habitability_assessed=false`).
- `humanoid-robotics`: downstream inert-lab-custody scope recorded in desk receipts (`evidence_and_inert_barcode_logistics_only`; no wet-lab, ocular-delivery, or clinical authorization).
- `regen-workbench`: Research Desk evidence desk and software-agent provenance indexing for `medical-research` receipts (`desk-receipt/1`) and `settlement-002`/`003`/`004`/`005` handoffs (`scientific_review=unrecorded_in_catalog`, `confirmatory_claim_allowed=false`).

Upstream scientific data tables, accessions, and software dependencies remain credited in [`data/ACCESSIONS.tsv`](../data/ACCESSIONS.tsv), [`METHODS.md`](../METHODS.md), [`analysis/melanin-spectra/README.md`](../analysis/melanin-spectra/README.md) (Sarna & Swartz 1988 extinction coefficients via OMLC / University of Waterloo NPSG), and [`analysis/cie-tables/README.md`](../analysis/cie-tables/README.md) (CIE 1931 2° observer and illuminant D65, CC BY-SA 4.0).

---

## Reproducible CLI commands

Run from the repository root with Python 3.12 (standard library only):

```bash
# Emit canonical settlement-005 operations contribution JSON
python3 -B analysis/settlement_005_contribution.py emit-settlement-005 \
  --scenario examples/settlement-005/scenario.json \
  --out examples/settlement-005/operations-contribution.json

# Verify vendored contract/scenario pins, byte-exact contribution, and on-disk source_refs
python3 -B analysis/settlement_005_contribution.py check

# Validate scenario and contribution using the portable vendored settlement_005_contract.py validator
python3 -B analysis/settlement_005_contract.py validate-scenario \
  examples/settlement-005/scenario.json
python3 -B analysis/settlement_005_contract.py validate-contribution \
  examples/settlement-005/operations-contribution.json \
  --scenario examples/settlement-005/scenario.json \
  --repo-root .

# Run settlement-005 unit and pin regression tests
.venv/bin/python -B -m unittest discover -s analysis -p 'test_settlement_005.py' -v
```

---

## Pinned SHA-256 digests

| Artifact | Bytes | SHA-256 |
| --- | ---: | --- |
| `examples/settlement-005/scenario.json` (vendored canonical scenario) | 15581 | `0be359efe13d7fd471f9e825d8a384507638dda0080895e984ff94ad61611217` |
| `analysis/settlement_005_contract.py` (vendored byte-exact validator/helpers) | 66976 | `e7835fac2ac0c7d4af753f0c92c229546ca0ee2c5e6a015a1b4ac8db3dfd5607` |
| `examples/settlement-005/operations-contribution.json` (committed contribution; regenerated 2026-12-11, hash-only change) | 9962 | `122a19bbec92255cdbd8fb0845b6855e65db84a7be4a28f01b5b4baa5f79cc09` |
| `research/evidence-gap-matrix.md` (read-only pin) | 14113 | `c69398676b73286b799e742c7e756ffc0ce9928d62334f5f735edffebad8775e` |
| `analysis/washout-paired-design-simulation-run-2026-11-15/receipt.json` (read-only pin) | 6066 | `1d148ac8e49a084824f42fedce94dfd74e1d621ce5d569e12329999ada575082` |
| `analysis/strata-reporting-fixture.json` (read-only pin) | 8598 | `c4571e17852ba2775b478118ab6b42440d6c17e6c7a6cf7e5e3e01a59e2aa974` |
| `analysis/melanin-spectra/sarna_swartz_1988_eumelanin.csv` (read-only pin) | 1244 | `103a08947ae68d86fd013abbe5e7d443f2ab3fc45d8953110c340ddaec110e63` |
| `analysis/melanin-spectra/sarna_swartz_1988_pheomelanin.csv` (read-only pin) | 1276 | `7cbd64699fef8e319d1503fd8651f954ba6886ffe6e4d7d8623ab37726488df5` |
| `analysis/cie-tables/CIE_xyz_1931_2deg.csv` (read-only pin) | 24021 | `fa663e3535a7e0763a745993a1f0a192eb0275ac46ad2d1befd7626841e713c1` |
| `analysis/cie-tables/CIE_std_illum_D65.csv` (read-only pin) | 6820 | `e76f210bffff3d552ef7113025da5f325d5dfec200dd4b878b1a2f3a507032cb` |
| `analysis/settlement_004_contract.py` (preserved untouched) | 47100 | `79caca0e4e5c874382bf08ba822a8ce6b73cd934e2cd99ef1244705afa416a47` |
| `analysis/settlement_004_contribution.py` (preserved untouched) | 25465 | `9c482541793f8933d18bb83a13ec997a3432d076cc7a3214e6bf836785129950` |
| `examples/settlement-004/scenario.json` (preserved untouched) | 12094 | `a6294aebab8d506ac3039c3cfb3256060952581cf8ce54d9908264246b12846b` |
| `examples/settlement-004/operations-contribution.json` (regenerated 2026-12-11; hash-only change) | 7989 | `f93faba1831f8c4126d5e7e074be2d8629b2fccc5fc28360b52dfdf3141c763a` |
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
