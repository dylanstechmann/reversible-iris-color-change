# Settlement-002 Multi-Site Contribution & Desk Handoff (`reversible-iris-color-change`; legacy contract slug `iris-color-without-contacts`)

*Created: 2026-12-01. Zone: `medical-research`. Sites: 7 modeled (`earth-subsurface`, `earth-underwater`, `mars-subsurface`, `moon-subsurface`, `orbital-station`, `satellite-platform`, `sky-island`); `deep-space-ship` deferred.*

*AI-assisted personal hobby and learning artifact (agent-run; owner review pending). All `settlement-002` entries, 7-site ocular boundary notes, washout simulations, and strata reporting fixtures are synthetic and illustrative. This is non-clinical ocular pharmacology evidence auditing only — no clinical, medical, ocular-delivery, or therapeutic claims are made. `human_intervention_authorized` is `false`, `confirmatory_claim_allowed` is `false`, `owner_wet_lab_gates_pending` is `true`, `scientific_review` is `unrecorded_in_catalog` in the Research Desk handoff (`not_established_by_this_tool` in `desk-receipt/1`), `BG-001..015` remain UNRESOLVED, and `sustainability` remains `not_assessed`.*

---

## Purpose and non-clinical boundary

`analysis/settlement_multisite.py` extends the read-only settlement workflow to the 7-site synthetic `settlement-002` comparative scenario (`settlement-scenario/2`) without mutating `examples/settlement-001/*` or any pinned evidence-gap matrix, paired-washout archive, strata fixture, or melanin extinction table:

1. **Read-only reuse of verified evidence pins:** invokes `build_ocular_evidence_boundary_summary()` from `analysis/settlement_contribution.py` read-only (verifying the paired-washout archive via `analysis/verify_artifacts.py` and `analysis/export_desk_receipt.py`, the per-scenario strata audit via `analysis/audit_strata_reporting.py`, the declared-versus-reported scenario coverage audit via `analysis/audit_scenario_coverage.py`, and `research/evidence-gap-matrix.md`) and additionally verifies the SHA-256 pins of the measured Sarna & Swartz (1988) eumelanin and pheomelanin extinction-coefficient tables (`analysis/melanin-spectra/`) and the vendored `examples/settlement-002/scenario.json`.
2. **7-site ocular lighting, UV, and radiation evidence boundary summary (`iris-color-without-contacts/ocular-multisite-boundary-summary/1`):** maps strictly descriptive, non-clinical site applicability notes across all 7 modeled sites while keeping `deep-space-ship` deferred.
3. **Canonical multi-site contribution (`settlement-contribution/2`):** emits canonical UTF-8 LF JSON (`indent=2`, `sort_keys=True`, `ensure_ascii=False`) to [`examples/settlement-002/contribution.json`](../examples/settlement-002/contribution.json) with all 9 physical settlement resources remaining honestly `not_assessed` (`value: null`, never imputed) across all 7 sites (`evidence_or_dimensionless_only` by design).
4. **Research Desk handoff packet (`settlement-desk-handoff/1`):** emits [`examples/settlement-002/desk-handoff.json`](../examples/settlement-002/desk-handoff.json) for downstream Research Desk (`regen-workbench`) indexing with `scientific_review: "unrecorded_in_catalog"`, `confirmatory_claim_allowed: false`, exact SHA-256 and byte pins for 9 repository artifacts, descriptive per-scenario counts only, and open human-authority gates.

Counts carried from `analysis/` stay strictly descriptive within each individual scenario (`kt939_thiamidol_ratio_1_50_boundary`: 3 evaluable / 1 unevaluable / 2 missing; `tpc2_a1_p_ladder_1_05_to_105uM_exploratory`: 2 evaluable / 2 unevaluable / 1 missing; `paired_washout_qc_and_uncollected_controls`: 1 evaluable / 2 unevaluable / 1 missing; and 4 paired-washout scenarios with 9/4/4 full/reduced/minimal observed pairs and 4 shared evaluable pairs each). Mandatory `old_fraction` isotope readout stays required in every candidate design; missing strata are never coerced to zero; and no cross-scenario pooling or Wilson intervals are reported.

---

## 7-site ocular lighting, UV, and radiation evidence boundary

All 7 site profiles keep all 9 canonical resources `not_assessed` (`0` numeric resource entries across `63` site-resource slots; `participation_class: "evidence_or_dimensionless_only"`):

| Site ID | Tier | Gravity | Applicability | Lighting / UV / radiation evidence boundary |
| --- | --- | ---: | --- | --- |
| `earth-subsurface` | `priority_integrated` | 1.0 g | `applicable` | Controlled terrestrial subsurface indoor/LED illumination shielded from outdoor UV; anchors pinned washout, strata, and CIE D65 optics checks while noting non-D65 LED spectra (G3) and pending wet-lab gates (`G1–G5`, `G7`, `M1–M6`). |
| `earth-underwater` | `comparative_exploration` | 1.0 g | `limited_envelope` | Controlled enclosed subsea LED illumination with attenuated ambient UV and interruptible surface umbilicals; non-D65 LED colorimetry (G3) and pressurized/subsea ocular-pigmentation kinetics are unmodeled. |
| `mars-subsurface` | `priority_integrated` | 0.38 g | `limited_envelope` | Artificial subsurface lighting inside with elevated external Martian UV and galactic cosmic radiation; UV/cosmic-radiation ocular-melanin photophysics, 0.38 g tissue kinetics, and non-D65 LED calibration (G3) are unmodeled. |
| `moon-subsurface` | `priority_integrated` | 0.165 g | `limited_envelope` | Artificial subsurface lighting inside with unattenuated external solar UV and lunar cosmic radiation; UV/cosmic-radiation ocular-melanin photochemistry, 0.165 g ocular physiology, and non-D65 LED calibration (G3) are unmodeled. |
| `orbital-station` | `comparative_exploration` | 0.0 g | `limited_envelope` | Artificial cabin LED illumination across rapid orbital day-night cycles with elevated orbital UV and space radiation; microgravity ocular-physiology shifts, UV/cosmic-radiation ocular-melanin photophysics, and non-D65 LED calibration (G3) are unmodeled. |
| `satellite-platform` | `comparative_exploration` | 0.0 g | `not_applicable` | Uncrewed or briefly tended microgravity platform under eclipse-cycling power windows with zero resident population; no human-resident ocular-pigmentation or non-clinical human-iris auditing scope applies on platform. |
| `sky-island` | `comparative_exploration` | 1.0 g | `limited_envelope` | High-altitude habitat with elevated solar UV irradiance and variable ambient daylight spectra plus indoor LEDs; elevated-UV ocular-melanin photophysics and non-D65 ambient calibration (G3) are unmodeled. |

Integrated `deep-space-ship` remains explicitly deferred per `examples/settlement-002/scenario.json`.

---

## Service declarations, Desk handoff, and dependencies

| Service ID | Direction | Counterpart zone | Status | Scope |
| --- | --- | --- | --- | --- |
| `ocular_pharmacology_evidence` | `provides` | `medical-research` | `evidence_only` | Non-clinical 7-site ocular lighting/UV/radiation evidence boundary auditing, read-only paired-washout and strata verification, melanin-spectrum pinning, and Research Desk handoff packet (`examples/settlement-002/desk-handoff.json`) |
| `evidence_desk` | `needs` | `medical-research` | `evidence_only` | Research Desk cross-study provenance publishing and SHA-256 artifact indexing (`regen-workbench`) for `settlement-desk-handoff/1` and `desk-receipt/1` |
| `power_and_water_utilities` | `needs` | `life-support` | `planned` | Planned multi-site habitat utility coordination for any future owner-authorized study infrastructure on crewed sites (no physical load assessed or authorized; `satellite-platform` is `not_applicable`) |

Declared repository dependencies:
- `habitat-resource-sandbox`: canonical `settlement-002` 7-site scenario contract (`settlement-scenario/2`), contribution validator (`settlement_multisite.py`), and planned `life-support` utility coordination.
- `regen-workbench`: Research Desk downstream consumer (`evidence_desk`) indexing `examples/settlement-002/desk-handoff.json` and deterministic desk provenance receipts.
- `humanoid-robotics`: downstream inert-lab-custody scope recorded in desk receipts (`evidence_and_inert_barcode_logistics_only`; no wet-lab, ocular-delivery, or clinical authorization).

Upstream scientific data tables, accessions, and software dependencies remain credited in [`data/ACCESSIONS.tsv`](../data/ACCESSIONS.tsv), [`METHODS.md`](../METHODS.md), [`analysis/melanin-spectra/README.md`](../analysis/melanin-spectra/README.md) (Sarna & Swartz 1988 extinction coefficients via OMLC / University of Waterloo NPSG), and [`analysis/cie-tables/README.md`](../analysis/cie-tables/README.md) (CIE 1931 2° observer and illuminant D65, CC BY-SA 4.0).

---

## Reproducible CLI commands

Run from the repository root with Python 3.12 (standard library only):

```bash
# Emit canonical settlement-002 contribution JSON and Research Desk handoff packet
python3 -B analysis/settlement_multisite.py \
  --scenario examples/settlement-002/scenario.json \
  --out examples/settlement-002/contribution.json \
  --desk-handoff-out examples/settlement-002/desk-handoff.json

# Verify committed contribution and desk-handoff bytes match the deterministic emitter exactly
python3 -B analysis/settlement_multisite.py \
  --scenario examples/settlement-002/scenario.json \
  --check examples/settlement-002/contribution.json \
  --check-desk-handoff examples/settlement-002/desk-handoff.json

# Inspect the 7-site ocular lighting/UV/radiation boundary summary (read-only)
python3 -B analysis/settlement_multisite.py --mode boundary-summary

# Run the cross-repository settlement-002 contract checker (read-only)
python3 -B /workspace/habitat-resource-sandbox/settlement_multisite.py \
  validate-contribution examples/settlement-002/contribution.json

# Run settlement-002 unit and pin regression tests
python3 -B -m unittest discover -s analysis -p 'test_settlement_multisite.py' -v
```

---

## Pinned SHA-256 digests

| Artifact | Bytes | SHA-256 |
| --- | ---: | --- |
| `examples/settlement-002/scenario.json` (vendored canonical scenario v2) | 9129 | `6ea84242c01b3dfdb44ce62723e6de99651c0ccab531f7f120cfd0ea1b35e9ea` |
| `examples/settlement-002/contribution.json` (committed v2 contribution; regenerated 2026-12-11, hash-only change) | 37454 | `33f194d0c53329eb406f2fdd3c7d04551c7072b9bbd401ef182884c7f89ddc6e` |
| `examples/settlement-002/desk-handoff.json` (committed Research Desk handoff; regenerated 2026-12-11, hash-only change) | 6872 | `323263e3e38ab6987cb9e5601783b83a55d42c93ff3a64bd67591a128348d48b` |
| `research/evidence-gap-matrix.md` (read-only pin) | 14113 | `c69398676b73286b799e742c7e756ffc0ce9928d62334f5f735edffebad8775e` |
| `analysis/washout-paired-design-simulation-run-2026-11-15/receipt.json` (read-only pin) | 6066 | `1d148ac8e49a084824f42fedce94dfd74e1d621ce5d569e12329999ada575082` |
| `analysis/washout-paired-design-simulation-run-2026-11-15/results.json` (read-only pin) | 1442961 | `15b93eb9598093d710c57f0074604968c39dd5fecc1f778e75523a8d2ad3a11d` |
| `analysis/washout_design_assumptions.json` (read-only pin) | 4385 | `c16af9c21afaea313eb5bead6d229f67eb7c3e42b98c1e69378d19c81dc9ef3f` |
| `analysis/strata-reporting-fixture.json` (read-only pin) | 8598 | `c4571e17852ba2775b478118ab6b42440d6c17e6c7a6cf7e5e3e01a59e2aa974` |
| `analysis/melanin-spectra/sarna_swartz_1988_eumelanin.csv` (read-only pin) | 1244 | `103a08947ae68d86fd013abbe5e7d443f2ab3fc45d8953110c340ddaec110e63` |
| `analysis/melanin-spectra/sarna_swartz_1988_pheomelanin.csv` (read-only pin) | 1276 | `7cbd64699fef8e319d1503fd8651f954ba6886ffe6e4d7d8623ab37726488df5` |
| `examples/settlement-001/scenario.json` (preserved untouched) | 6432 | `7f0afd3e4553a3ba2560fba8256aba6ba68c4c8fb0c75b495e51cb2317f73e00` |
| `examples/settlement-001/contribution.json` (regenerated 2026-12-11; hash-only change) | 7594 | `79defa13933f7c5e8e54626a211058407e269ad1f5125f1921e058f3bfa61b1c` |

Wave 8 regenerated the settlement example receipts on 2026-12-11; the regenerated files differ only in embedded pin digests, while scenario JSON and validator/contract files remain byte-unchanged.

These digests check software reproducibility and archived file identity only; they do not establish scientific, biological, ocular-delivery, or clinical suitability.
