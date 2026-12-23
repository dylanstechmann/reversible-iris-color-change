# Settlement-007 GSE199013 Melanocyte Virtual-Cell Dry-Run Fixtures & Operations Contribution (`reversible-iris-color-change`; legacy contract slug `iris-color-without-contacts`)

*Created: 2026-12-03. Zone: `medical-research`. Active task sites: 6 enclosed crewed habitats (`earth-subsurface`, `earth-underwater`, `mars-subsurface`, `moon-subsurface`, `orbital-station`, `sky-island`) plus `deep-space-ship` (`comparative_transit_ledger`, offline archive and washout verification only); `satellite-platform` and `earth-surface-rural-florida` remain excluded.*

*AI-assisted personal hobby and learning artifact (agent-run; owner review pending). All `settlement-007` weekly task hours, paired-washout simulations, measured-melanin optics QC runs, strata reporting fixtures, read-only gate-readiness summaries, and GSE199013 virtual-cell dry-run request fixtures are synthetic and illustrative (`in_silico_or_synthetic_only`). This repository covers non-clinical cosmetic ocular-pigmentation and washout evidence auditing only — it makes zero biological aging-hallmark, anti-aging, longevity-intervention, clinical, medical, ocular-delivery, therapeutic, wet-lab, flight, or habitation readiness claims. `longevity_links` is `[]`, `longevity_hallmarks` is `[]` on all 5 tasks, `gates_status` is `"G0..G7 not_met"`, `owner_thresholds_confirmed` is `false`, `committed_spend_usd` is `0`, `quotes_sent` is `0`, `human_intervention_authorized` is `false`, `confirmatory_claim_allowed` is `false`, `old_fraction_isotope_tracking_substituted` is `false`, `BG-001..015` remain UNRESOLVED, `sustainability` remains `not_assessed`, `physical_flight_ready` remains `false`, and `habitability_assessed` remains `false`.*

---

## Purpose and strict epistemic / non-longevity boundaries

`settlement-007` extends frozen `settlement-006` (`settlement-operations-scenario/5`, primary allocation tie-break policy `prefer_non_humanoid_stationary_first` with `standard` retained for legacy comparison) without mutating any pinned research/optics/gate archive, `analysis/iris-atlas-run-2026-10-17/*`, or any prior `settlement-001..006` file:

1. **Vendored byte-exact Phase-1A pins:**
   - [`analysis/settlement_007_contract.py`](../analysis/settlement_007_contract.py) (107744 B, byte-exact to `habitat-resource-sandbox/settlement_007_contract.py`)
   - [`examples/settlement-007/scenario.json`](../examples/settlement-007/scenario.json) (`settlement-operations-scenario/5`, 16908 B, byte-exact)
2. **Offline GSE199013 virtual-cell dry-run fixtures ([`analysis/virtual_cell_request_fixtures.py`](../analysis/virtual_cell_request_fixtures.py)):**
   - Consumes read-only [`analysis/iris-atlas-run-2026-10-17/summary.json`](../analysis/iris-atlas-run-2026-10-17/summary.json) (`GSE199013`, 57,422 adult human iris nuclei), [`analysis/target-snapshots-2026-10-17/P14679_1792251969922977374.fasta`](../analysis/target-snapshots-2026-10-17/P14679_1792251969922977374.fasta) (canonical 529-aa human TYR, UniProt `P14679` / `CHEMBL1973`), [`analysis/target-snapshots-2026-10-17/structure_assessment.json`](../analysis/target-snapshots-2026-10-17/structure_assessment.json), [`analysis/kt939-comparison-run-2026-10-22/structures.csv`](../analysis/kt939-comparison-run-2026-10-22/structures.csv), archived PubChem snapshots, [`analysis/gate_criteria.json`](../analysis/gate_criteria.json), and [`research/iris-cell-sourcing-note.md`](../research/iris-cell-sourcing-note.md).
   - Emits 6 strictly `in_silico_or_synthetic_only` dry-run request fixtures plus [`examples/settlement-007/virtual-cell-fixtures/manifest.json`](../examples/settlement-007/virtual-cell-fixtures/manifest.json) targeting anterior-stromal `Uveal_Melanocyte` (17,811 nuclei) vs posterior `Iris_PPE` (15,583), `Iris_APE` (9,417), and `Iris_Fibro` (11,909), explicitly preserving the `GSE199013` **6 overlapping donor labels caveat** (the 6 labels overlap 4 named donors and are **not** 6 independent biological replicates) and the zero commercial human anterior iris stromal melanocyte line finding.
   - Anchored to the 18-gene pigment/melanophagy/selectivity panel (`TYR`, `OCA2`, `SLC45A2`, `TPCN2`, `OPTN`, `RCHY1`, `TBK1`, `MLANA`, `PMEL`, `MITF`, `PTK2`, `ITCH`, `TYRP1`, `DCT`, `HERC2`, `SLC24A5`, `PTGFR`, `EDNRB`) and predeclared Phase-1 test compounds (`KT-939`, `Thiamidol`, `Ampyrone`, `TPC2-A1-P` — with `TPC2-A1-P` explicitly flagged as carrying an unarchived dry-run placeholder SMILES until verified against PubChem/ChEMBL before any live run).
   - Every fixture validates cleanly offline against `regen-workbench`'s live schemas (`regen cellgemma validate`, `regen vc validate`, and `regen omtx validate`) with exact compact canonical SHA-256 parity recorded in `manifest.json`.
3. **Canonical operations contribution (`operations-contribution/5`):**
   - [`analysis/settlement_007_contribution.py`](../analysis/settlement_007_contribution.py) emits [`examples/settlement-007/operations-contribution.json`](../examples/settlement-007/operations-contribution.json) keeping all 5 synthetic weekly tasks (`longevity_hallmarks: []` on every task), `capabilities: []`, `longevity_links: []`, an explicit non-longevity `longevity_note`, active-only live dependencies (`base-editing-evidence`, `geroscience-compound-atlas`, `habitat-resource-sandbox`, `humanoid-robotics`, `regen-workbench`), and 6 fail-closed `virtual_cell_tool_hooks` entries (`adapter_status: "offline_dry_run_fixture"`, `evidence_depth_cap: "in_silico_or_synthetic_only"`, `wet_lab_validation_required: true`, `clinical_or_therapeutic_authorized: false`).

---

## GSE199013 dry-run virtual-cell fixtures (`G0..G7 not_met`)

All 6 fixtures under [`examples/settlement-007/virtual-cell-fixtures/`](../examples/settlement-007/virtual-cell-fixtures/) carry `adapter_status: "offline_dry_run_fixture"`, `evidence_depth_cap: "in_silico_or_synthetic_only"`, `wet_lab_validation_required: true`, `clinical_or_therapeutic_authorized: false`, `human_intervention_authorized: false`, `confirmatory_claim_allowed: false`, and `old_fraction_isotope_tracking_substituted: false`:

| Fixture file | Request schema (`regen-workbench`) | `model_family` | Gate alignment | Scope & guardrails |
| --- | --- | --- | --- | --- |
| `cellgemma-iris-melanocyte.json` | `cellgemma-perturbation-request/1` | `cellgemma` | `G5` | 18-gene anterior `Uveal_Melanocyte` vs posterior `Iris_PPE`/`Iris_APE`/`Iris_Fibro` perturbation triage; overlapping-donor guard |
| `arc-state-st-iris-selectivity.json` | `arc-state-st-request/1` | `arc-state-st` | `G1`, `G4`, `G5` | Anterior-stromal vs posterior-IPE selectivity transitions across `KT-939`, `Thiamidol`, `Ampyrone`, `TPC2-A1-P` vs DMSO |
| `arc-state-se-gse199013-donors.json` | `arc-state-se-request/1` | `arc-state-se` | `G5` | `GSE199013` 57,422-nucleus donor-overlap (`6` labels across `4` donors) & compartment manifold audit |
| `tahoe-x1-iris-compounds.json` | `tahoe-x1-request/1` | `tahoe-x1` | `G1`, `G4` | Small-molecule dose-context triage (`KT-939`, `Thiamidol`, `Ampyrone`, `TPC2-A1-P` placeholder SMILES, DMSO) with Tahoe-100M cancer-line domain-shift guard |
| `luna-iris-stroma-ipe-3d.json` | `luna-spatial-request/1` | `luna-epfl` | `G3`, `G5` | 3D anterior border / stroma / sphincter / `Iris_APE` / `Iris_PPE` boundary triage (`spatial=null` dissociated-nuclei & G3-optics non-substitution guard) |
| `omtx-tyr-tpcn2-screen.json` | `omtx-screen-request/1` | `omtx-hosted-bio` | `G1`, `G4` | Pinned 529-aa human TYR (`P14679`/`CHEMBL1973`) triage preserving `PDB 7RK7` rejection, `AF-P14679-F1` missing-Cu caution, and separate `TPCN2` scope for `TPC2-A1-P` |

---

## Synthetic weekly tasks (`medical-research`)

All task hours are synthetic `declared_assumption` placeholders (`1.75` h/wk `S0_software_only` + `1` h/wk `S3_crew_judgement_only` per active site across the 6 enclosed crewed habitats plus `deep-space-ship`; `longevity_hallmarks: []` on all 5 tasks):

| Task ID | Safety class | Required skills | Hours / wk | `source_ref` | `longevity_hallmarks` |
| --- | --- | --- | ---: | --- | --- |
| `iris-color-without-contacts:automated-strata-and-desk-provenance-audit` | `S0_software_only` | `data_review_evidence` | `0.5` | `analysis/export_desk_receipt.py` | `[]` |
| `iris-color-without-contacts:automated-washout-artifact-verification` | `S0_software_only` | `data_review_evidence` | `0.5` | `analysis/verify_artifacts.py` | `[]` |
| `iris-color-without-contacts:gate-readiness-and-triage-hook-audit` | `S0_software_only` | `data_review_evidence` | `0.25` | `analysis/virtual_cell_request_fixtures.py` | `[]` |
| `iris-color-without-contacts:human-nonclinical-ocular-evidence-review` | `S3_crew_judgement_only` | `data_review_evidence` | `1` | `research/evidence-gap-matrix.md` | `[]` |
| `iris-color-without-contacts:measured-melanin-optics-and-gate-qc` | `S0_software_only` | `data_review_evidence` | `0.5` | `analysis/simulate_hue_window_measured.py` | `[]` |

---

## Reproducible CLI commands

```bash
# Emit and verify all 6 GSE199013 dry-run virtual-cell fixtures + manifest.json
.venv/bin/python -B analysis/virtual_cell_request_fixtures.py emit
.venv/bin/python -B analysis/virtual_cell_request_fixtures.py check

# Emit and verify canonical settlement-007 operations-contribution/5 JSON
.venv/bin/python -B analysis/settlement_007_contribution.py emit-settlement-007 \
  --scenario examples/settlement-007/scenario.json \
  --out examples/settlement-007/operations-contribution.json
.venv/bin/python -B analysis/settlement_007_contribution.py check

# Validate directly with vendored settlement_007_contract.py
.venv/bin/python -B analysis/settlement_007_contract.py validate-contribution \
  examples/settlement-007/operations-contribution.json \
  --scenario examples/settlement-007/scenario.json \
  --repo-root .

# Run full analysis unit test suite
.venv/bin/python -B -m unittest discover -s analysis -p "test_*.py" -q
```

---

## Pinned SHA-256 digests

| Artifact | Bytes | SHA-256 |
| --- | ---: | --- |
| `analysis/settlement_007_contract.py` (vendored byte-exact validator/helpers) | 107744 | `90c3245a41067833281c309ffb885be0e30c7be7a5256885f92b5f444c2f511e` |
| `examples/settlement-007/scenario.json` (vendored canonical scenario v5) | 16908 | `c116fd948ed6bd31aa4b4f4145330ab20ae06b77cb656273a021050c145ab475` |
| `examples/settlement-007/operations-contribution.json` (committed contribution v5; regenerated 2026-12-11, hash-only change) | 19458 | `391c49705da0cba5f3ebbc83ae63b7ce913a333e47106d82d43487959576064e` |
| `examples/settlement-007/virtual-cell-fixtures/manifest.json` | 15414 | `04824aeef8c3dde2b4bf64cf4015fbcceab917e3262e62218962384ab539471a` |
| `examples/settlement-007/virtual-cell-fixtures/cellgemma-iris-melanocyte.json` | 2342 | `803c96f1a08e33a66d9df51cff98978d03d105e72e594c968f258f06002c219f` |
| `examples/settlement-007/virtual-cell-fixtures/arc-state-st-iris-selectivity.json` | 2301 | `271c1fa1a4e99ff8c8aae5fa5085a3565c5dd0eb099c6f8582bcd3d88bb610aa` |
| `examples/settlement-007/virtual-cell-fixtures/arc-state-se-gse199013-donors.json` | 2109 | `f4050edf7c5c29f9048a94213d9ab2f63ef3b2506645529f5d290250e7597c38` |
| `examples/settlement-007/virtual-cell-fixtures/tahoe-x1-iris-compounds.json` | 3015 | `f3b1bda3061d5bcb88223efe54dea64a6edef934ff99ea869734c9370e3ba9eb` |
| `examples/settlement-007/virtual-cell-fixtures/luna-iris-stroma-ipe-3d.json` | 2172 | `4732072bf75f35847615d530c7e90cb19f45f08bb4832beeb8a4f3dbd4da8b62` |
| `examples/settlement-007/virtual-cell-fixtures/omtx-tyr-tpcn2-screen.json` | 3563 | `e345251761e5bb454a0ce125f2eb95a39df0fb1a37a2d16c3bef6a9c1959b44b` |
| `analysis/iris-atlas-run-2026-10-17/summary.json` (GSE199013 atlas input pin) | 3592 | `7ae28ea39bf1f40240b4c5dac94cbb775e80c981c6ea035923a59e1699f10580` |
| `analysis/target-snapshots-2026-10-17/P14679_1792251969922977374.fasta` (TYR 529-aa pin) | 612 | `447fa451a54ba6b31038815a092254bbea3645adc0ce354ed6685f544a37ff9d` |
| `analysis/target-snapshots-2026-10-17/structure_assessment.json` (7RK7 rejection pin) | 646 | `22f6deca6ae67adf004417b5afc8489a4cb2369612e5bc32bd3396c40452723b` |
| `analysis/kt939-comparison-run-2026-10-22/structures.csv` (KT-939/Thiamidol SMILES pin) | 577 | `dc796cf779bb5d3407d916ace0dbc1b0f084bf5d49d1a33d045f15c8ac146f39` |
| `analysis/binding-benchmark-run-2026-10-17/pubchem/ampyrone.pubchem.json` (CID 2151 pin) | 337 | `a8d1c6eb923a3b89639f4d057e728aebb84ad94e87ac2b36a112494915c3b11a` |

Wave 8 regenerated the settlement example receipts on 2026-12-11; the regenerated files differ only in embedded pin digests, while scenario JSON and validator/contract files remain byte-unchanged.

These digests verify offline software reproducibility and archived file identity only; they do not establish scientific, biological, longevity, ocular-delivery, flight, habitation, or clinical suitability.
