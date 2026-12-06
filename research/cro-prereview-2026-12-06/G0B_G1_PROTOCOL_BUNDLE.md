# Gate G0b & Phase-1 (G1–G3) Technical Protocol & Schema-1.1 Deliverable Bundle (Pre-Review Draft)

> **Framing & Provenance Disclaimer:** Personal hobby and learning computational research — **AI-assisted pre-review draft for owner review**. This document is **not** an institutional protocol, clinical dosing specification, or employment proposal, and makes **zero** solo-authorship claims. All numerical criteria labeled `PROPOSED` await owner confirmation; `$0` spend and `0` quotes have been sent.
>
> **Frozen Criteria Rule:** `analysis/gate_criteria.json`, `analysis/g0b_gate_criteria.json`, and `analysis/evaluate_gates.py` are **read-only contracts**. Facility/CRO deliverables must conform to the schema-1.1 adapter rules documented below without modifying frozen criteria files.

---

## 1. Bundle Overview

This bundle specifies the exact experimental controls, analytical calculations, and strict JSON reporting schemas required for:
1. **Gate G0b (Pre-G1 Ocular Esterase Prodrug & Melanin-Binding Screen):** `4` gates (`8` declared criterion templates expanding across `per_compound` lists to **`19` evaluated `PROPOSED` criteria** in [`analysis/g0b_gate_criteria.json`](../../analysis/g0b_gate_criteria.json)).
2. **Phase-1 Feasibility Gates (G1–G3):** `3` gates (`10` declared criterion templates — `8` `CONFIRMED`, `2` `PROPOSED` — expanding across `gate_2`'s `3` required compounds to **`18` evaluated outcomes** in [`analysis/gate_criteria.json`](../../analysis/gate_criteria.json)).

Both gate suites execute mechanically through the identical, unmodified [`analysis/evaluate_gates.py`](../../analysis/evaluate_gates.py) engine (`v1.1.0`, `REPORT_SCHEMA_VERSION = "1.1"`).

---

## 2. Gate G0b Technical Specification (Matrices A, B, C — 19 `PROPOSED` Criteria)

### 2.1 Mandatory Experimental Controls & Analytical Formulas

1. **Matrix A — Chemical Stability (`gate_g0b_1_chemical_stability`):**
   - Required compounds (`per_compound: true`): `thiamidol_bis_acetate`, `kt939_bis_acetate`, `thiamidol_mono4_ethyl_carbonate`.
   - Conditions: Formulated drop vehicle at room temperature (`24 h`) and artificial tear fluid (`pH 7.4`, `35 °C`, `2 h`, plus `0, 0.5, 6, 24 h` timepoints in BSS at `37 °C`).
   - Formula: `intact_pct(t) = 100 * C_bis_or_mono_parent_prodrug(t) / C_nominal(0)`.

2. **Matrix B — Human Ocular Tissue S9 & Isoform Species Guard (`gate_g0b_2_human_ocular_unmasking` & `gate_g0b_3_human_isoform_species_guard`):**
   - Primary matrices: Postmortem human donor **corneal epithelium/stroma S9** and **human iris-ciliary body S9** (pooled `>= 3` donors), validated in every batch with `4-nitrophenyl acetate`, `D-luciferin methyl ester` (`CES1`), `dipivefrin`, and `latanoprost` positive controls plus heat-inactivated S9 negative controls.
   - Isoform attribution panel: Recombinant human **`CES1`**, **`CES2`**, **`ESD`**, and **`PON2`** with selective inhibitors (`digitonin` for `CES1`, `loperamide`/`diltiazem` for `CES2`).
   - **Mandatory `AADAC` species guard:** Rabbit ocular homogenates MUST NOT be used to advance or rank prodrugs ([Hammid et al., 2022](https://pubmed.ncbi.nlm.nih.gov/36195336/); [Li et al., 2025](https://pubmed.ncbi.nlm.nih.gov/40896888/) proved `AADAC` hydrolase activity is rabbit-only and absent in human ocular tissues).
   - **Triple-analyte LC-MS/MS mass balance (`0, 5, 15, 30, 60, 120, 240 min`):**
     - Track intact diester $C_{\text{bis}}(t)$, mono-ester intermediate $C_{\text{mono}}(t)$ (to detect stalled mono-ester leaves that keep one resorcinol phenol blocked), and free active parent $C_{\text{parent}}(t)$.
     - Required mass balance: `(C_bis + C_mono + C_parent) / C_nominal(0) * 100 >= 85.0%`.
     - Free parent conversion at `60 min`: `C_parent(60 min) / C_nominal(0) * 100 >= 50.0%`.

3. **Matrix C — Rapid Equilibrium Dialysis Melanin Binding (`gate_g0b_4_melanin_binding_reversibility`):**
   - Required compounds (`per_compound: true`): `thiamidol_parent`, `kt939_parent`.
   - Matrix: `1 mg/mL` synthetic sepia or bovine uveal melanin at `pH 7.4` and `pH 5.5–6.5`, with `propranolol` (high-binding positive control) and `penicillin G` (low-binding negative control).
   - Threshold: Unbound fraction `f_u = C_buffer / C_melanin_chamber >= 0.05` (`fraction` unit). Compounds with `f_u < 0.05` are flagged as high-retention washout risks rather than fast-reversing leads.

### 2.2 Complete Gate G0b Criteria Table (`analysis/g0b_gate_criteria.json`)

| Gate ID (`{gate_id}.json`) | Scope / Required Compounds | Criterion ID | Target & Comparator | Exact Unit | Status |
| --- | --- | --- | --- | --- | --- |
| `gate_g0b_1_chemical_stability` | `per_compound`: `thiamidol_bis_acetate`, `kt939_bis_acetate`, `thiamidol_mono4_ethyl_carbonate` (3 × 2 = 6 evals) | `c1_formulated_24h_intact_pct` | `>= 90.0` | `%` | `PROPOSED` |
| `gate_g0b_1_chemical_stability` | *(same 3 compounds)* | `c2_artificial_tear_2h_intact_pct` | `>= 80.0` | `%` | `PROPOSED` |
| `gate_g0b_2_human_ocular_unmasking` | `per_compound`: `thiamidol_bis_acetate`, `kt939_bis_acetate`, `thiamidol_mono4_ethyl_carbonate` (3 × 3 = 9 evals) | `c1_free_parent_conversion_60m_pct` | `>= 50.0` | `%` | `PROPOSED` |
| `gate_g0b_2_human_ocular_unmasking` | *(same 3 compounds)* | `c2_enzymatic_over_heat_inactivated_fold` | `>= 5.0` | `fold` | `PROPOSED` |
| `gate_g0b_2_human_ocular_unmasking` | *(same 3 compounds)* | `c3_triple_analyte_mass_balance_pct` | `>= 85.0` | `%` | `PROPOSED` |
| `gate_g0b_3_human_isoform_species_guard` | `per_compound: false` (2 evals) | `c1_human_ocular_s9_validated` | `== true` | `boolean` | `PROPOSED` |
| `gate_g0b_3_human_isoform_species_guard` | `per_compound: false` | `c2_human_isoform_confirmed_non_rabbit_aadac` | `== true` | `boolean` | `PROPOSED` |
| `gate_g0b_4_melanin_binding_reversibility` | `per_compound`: `thiamidol_parent`, `kt939_parent` (2 × 1 = 2 evals) | `c1_unbound_fraction_fu` | `>= 0.05` | `fraction` | `PROPOSED` |

---

## 3. Phase-1 Feasibility Gates (G1–G3) Technical Specification

### 3.1 Mandatory `[13C]`-Tyrosine Isotope Separation Rule

In every candidate washout design (full, reduced, or minimal), **`old_fraction`** (heavy-isotope pre-labeled starting melanin divided by total melanin) is **mandatory**. Synthetic diagnostics in `analysis/washout-paired-design-simulation-run-2026-11-15/` and `analysis/rfq-reduced-matrix-option.md` show that dropping isotope separation collapses `m_old0`/`m_new0` identifiability (~199×/231× CI inflation in earlier single-arm heuristics; up to `264.85×`/`297.63×` median CI width ratios and frequent covariance failures in full/reduced/minimal paired diagnostics). No-isotope fits are diagnostic negative controls only. Gate 1 validates this separation in live pigmented human melanocytes (`[U-13C]-L-tyrosine` pre-label followed by light-medium 7-day chase) before Stage 2 begins.

### 3.2 Complete Phase-1 Criteria Table (`analysis/gate_criteria.json`)

| Gate ID (`{gate_id}.json` or `_report.json`) | Scope / Required Compounds | Criterion ID | Target & Comparator | Exact Unit | Status |
| --- | --- | --- | --- | --- | --- |
| `gate_1_old_pigment_labeling` | `per_compound: false` (3 evals) | `c1_baseline_separation` | `== true` | `boolean` | `CONFIRMED` |
| `gate_1_old_pigment_labeling` | `per_compound: false` | `c2_old_pool_fraction_lod` | `<= 0.10` | `fraction_of_total` | `PROPOSED` |
| `gate_1_old_pigment_labeling` | `per_compound: false` | `c3_chemical_melanin_agreement` | `<= 15.0` | `%` | `CONFIRMED` |
| `gate_2_free_compound_validation` | `per_compound`: `KT-939`, `Thiamidol`, `Ampyrone` (3 × 4 = 12 evals) | `c1_spike_recovery` | `range [80.0, 120.0]` | `%` | `CONFIRMED` |
| `gate_2_free_compound_validation` | *(same 3 compounds)* | `c2_calibration_r2` | `>= 0.99` | `unitless` | `CONFIRMED` |
| `gate_2_free_compound_validation` | *(same 3 compounds)* | `c3_intra_day_cv` | `< 15.0` | `%` | `CONFIRMED` |
| `gate_2_free_compound_validation` | *(same 3 compounds)* | `c4_freeze_thaw_stability` | `== true` | `boolean` | `CONFIRMED` |
| `gate_3_ampyrone_solubility` | `per_compound: false`, top-level `"compound": "Ampyrone"` required (3 evals) | `c1_no_visible_precipitate` | **`== false`** *(see §4 polarity rule!)* | `boolean` | `CONFIRMED` |
| `gate_3_ampyrone_solubility` | `compound: "Ampyrone"` | `c2_concentration_drop` | `<= 10.0` | `%` | `CONFIRMED` |
| `gate_3_ampyrone_solubility` | `compound: "Ampyrone"` | `c3_cell_viability` | `>= 70.0` | `%` | `PROPOSED` |

---

## 4. CRITICAL Adapter Contract: `c1_no_visible_precipitate` Boolean Polarity & Schema-1.1 Rules

### 4.1 The `c1_no_visible_precipitate` `"target": false` Polarity Convention

In the frozen criteria file [`analysis/gate_criteria.json`](../../analysis/gate_criteria.json) (lines 85–91), Gate 3 specifies:
```json
"c1_no_visible_precipitate": {
  "description": "No visible precipitate",
  "comparator": "==",
  "target": false,
  "unit": "boolean",
  "provenance": "RFQ §5 Gate 3",
  "status": "CONFIRMED"
}
```
And the reference passing synthetic fixture [`analysis/gate-evaluator-fixtures/valid-synthetic/gate_3_ampyrone_solubility_report.json`](../../analysis/gate-evaluator-fixtures/valid-synthetic/gate_3_ampyrone_solubility_report.json) passes `"value": false` to match `"target": false`.

**Why this matters for CRO / ETL JSON adapters:**
- Although the criterion key is named `c1_no_visible_precipitate` and its description reads `"No visible precipitate"`, the frozen evaluator (`analysis/evaluate_gates.py:207`) checks strict identity `observed is target` (`observed is False`).
- **Because `analysis/gate_criteria.json` is frozen and MUST NOT be edited**, any CRO data-conversion script MUST treat the JSON field value as answering **"Was visible precipitate observed?"** (`false` = clear solution / PASS; `true` = precipitate present / FAIL).
- If a naive adapter instead maps `"No precipitate? -> true"`, `evaluate_gates.py` will mechanically **FAIL** a clear solution (`observed=True, target=False`).

| Physical Bench Observation | CRO Raw TSV Column (`precipitate_observed`) | Schema-1.1 JSON `c1_no_visible_precipitate.value` | `evaluate_gates.py` Outcome (`target: false`) |
| --- | --- | --- | --- |
| Solution clear (no visible precipitate) | `false` (`absent`) | **`false`** | **`pass`** |
| Visible precipitate present | `true` (`present`) | **`true`** | **`fail`** |
| Observation not recorded / invalid | `NA` | **`null`** | **`not_evaluable`** (exit `1`) |

### 4.2 Strict Schema-1.1 JSON Deliverable Rules (`analysis/README_gates_input_format.md`)

1. **Filenames & directory hygiene:** Place one JSON file per gate in a single `--report` directory, named `{gate_id}.json` or `{gate_id}_report.json` (never both for the same gate; zero unrecognized `*.json` files allowed — unknown JSON files cause exit `2` fail-closed rejection).
2. **Exact top-level fields:**
   - Required on all files: `"report_version": "1.1"`, `"gate_id"`, `"facility_id"`, `"run_id"`, `"data_kind"`, `"provenance"`, and either `"observations"` (`per_compound: false`) or `"compounds"` (`per_compound: true`).
   - Required additionally on Gate 3 only: `"compound": "Ampyrone"`.
   - Zero extra/unknown keys and zero duplicate JSON keys allowed.
   - `facility_id`, `run_id`, and `data_kind` MUST be identical across all files in a run directory.
3. **Provenance coupling (`measured` vs. `synthetic`):**
   - For **real facility deliverables**: `"data_kind": "measured"`, `"provenance": {"source_kind": "facility_measurement", "source_reference": "<TSV/report batch ID>", "raw_data_reference": "<instrument .raw/.wiff/.d manifest ID>"}`.
   - For **dry-run test fixtures**: `"data_kind": "synthetic"`, `"provenance": {"source_kind": "synthetic_fixture", "source_reference": "<fixture ID>"}` (`raw_data_reference` forbidden on `synthetic`).
4. **Observation wrappers & strict types:**
   - Every criterion must be `{"value": <val>, "unit": "<exact_unit>"}`. Direct scalar values are rejected.
   - Units must match the criteria JSON character-for-character (`%`, `fold`, `fraction`, `fraction_of_total`, `unitless`, `boolean`).
   - Booleans must be JSON `true`/`false` (no `"true"`, `0`, `1`). Numbers must be finite JSON numbers (no `NaN`, `Infinity`, or quoted strings). Missing measurements must be explicit `null` (evaluates as `not_evaluable`, never silently passed or omitted).
5. **Exit codes:** `0` = all criteria pass; `1` = `>= 1` criterion failed or `not_evaluable`; `2` = invocation or malformed-input error (no output directory created).

### 4.3 Valid Minimal `measured` Schema-1.1 Example Snippets

**Example A — `gate_g0b_3_human_isoform_species_guard.json` (`per_compound: false`, `measured`):**
```json
{
  "report_version": "1.1",
  "gate_id": "gate_g0b_3_human_isoform_species_guard",
  "facility_id": "EXAMPLE-FACILITY-ID",
  "run_id": "g0b-run-2026-xx-01",
  "data_kind": "measured",
  "provenance": {
    "source_kind": "facility_measurement",
    "source_reference": "s9-hydrolase-summary-batch01.tsv",
    "raw_data_reference": "lcms-manifest-batch01.txt"
  },
  "observations": {
    "c1_human_ocular_s9_validated": {"value": true, "unit": "boolean"},
    "c2_human_isoform_confirmed_non_rabbit_aadac": {"value": true, "unit": "boolean"}
  }
}
```

**Example B — `gate_3_ampyrone_solubility_report.json` (`compound: "Ampyrone"`, `measured`, showing `false` = clear):**
```json
{
  "report_version": "1.1",
  "gate_id": "gate_3_ampyrone_solubility",
  "facility_id": "EXAMPLE-FACILITY-ID",
  "run_id": "phase1-run-2026-xx-01",
  "data_kind": "measured",
  "compound": "Ampyrone",
  "provenance": {
    "source_kind": "facility_measurement",
    "source_reference": "ampyrone-solubility-6d-batch01.tsv",
    "raw_data_reference": "lcms-solubility-manifest-01.txt"
  },
  "observations": {
    "c1_no_visible_precipitate": {"value": false, "unit": "boolean"},
    "c2_concentration_drop": {"value": 4.2, "unit": "%"},
    "c3_cell_viability": {"value": 88.5, "unit": "%"}
  }
}
```

---

## 5. Automated Verification & Dry-Run Commands (`analysis/evaluate_gates.py`)

Facilities and reviewers can validate any candidate JSON directory locally using standard-library Python (`>= 3.11`) against fresh (non-existing) `--out` directories:

```bash
# 1. Dry-run Gate G0b pass fixture (expects exit 0: 19 pass, 0 fail, 0 not evaluable)
python3 -B analysis/evaluate_gates.py \
  --report analysis/g0b-gate-fixtures/pass_all_synthetic \
  --criteria analysis/g0b_gate_criteria.json \
  --out /tmp/g0b-pass-check

# 2. Dry-run Gate G0b slow-unmasking failure fixture (expects exit 1: 17 pass, 2 fail)
python3 -B analysis/evaluate_gates.py \
  --report analysis/g0b-gate-fixtures/fail_slow_unmask_synthetic \
  --criteria analysis/g0b_gate_criteria.json \
  --out /tmp/g0b-slow-fail-check

# 3. Dry-run Gate G0b rabbit-AADAC species-guard failure fixture (expects exit 1: 18 pass, 1 fail)
python3 -B analysis/evaluate_gates.py \
  --report analysis/g0b-gate-fixtures/fail_species_guard_synthetic \
  --criteria analysis/g0b_gate_criteria.json \
  --out /tmp/g0b-species-fail-check

# 4. Dry-run Phase-1 Gates G1–G3 valid synthetic fixture (expects exit 0: 18 pass, 0 fail, 0 not evaluable)
python3 -B analysis/evaluate_gates.py \
  --report analysis/gate-evaluator-fixtures/valid-synthetic \
  --criteria analysis/gate_criteria.json \
  --out /tmp/phase1-valid-check
```

Each run writes `gate_evaluation.json`, `EVALUATION_REPORT.md`, and a SHA-256-pinned `receipt.json`. Passing `evaluate_gates.py` verifies schema compliance and mechanical threshold checks; it does **not** authenticate raw instrument files or establish biological/clinical validity.

---

## 6. External Research, Dataset & Open-Source Software Credits

- **External Primary Literature:** Hammid et al., 2022 ([PMID 36195336](https://pubmed.ncbi.nlm.nih.gov/36195336/)); Li et al., 2025 ([PMID 40896888](https://pubmed.ncbi.nlm.nih.gov/40896888/)); Chen et al., 2021 ([PMID 33549605](https://pubmed.ncbi.nlm.nih.gov/33549605/)); Hou et al., 2025 ([PMC12569736](https://pmc.ncbi.nlm.nih.gov/articles/PMC12569736/)); Mann et al., 2018 ([PMID 29427586](https://pubmed.ncbi.nlm.nih.gov/29427586/)); Dolinska et al., 2026 ([DOI 10.1172/jci.insight.202947](https://doi.org/10.1172/jci.insight.202947)); Gerndt et al., 2020 ([PMID 32167471](https://pubmed.ncbi.nlm.nih.gov/32167471/)); Netcharoensirisuk et al., 2021 ([PMID 33875769](https://pubmed.ncbi.nlm.nih.gov/33875769/)); Ambrosio et al., 2016 ([PMID 27140606](https://pubmed.ncbi.nlm.nih.gov/27140606/)).
- **Public Datasets:** `GSE199013` / CZI CellxGene adult human iris snRNA-seq atlas (`57,422` nuclei); RCSB PDB (`5M8Q`, `6NQ0`–`6NQ2`, `8OUO`, `6E7Z`, `7MGL`, `9EKS`); AlphaFold DB (`AF-P14679-F1`); Sarna & Swartz (1988) melanin extinction spectra (NPSG/OMLC); CIE 1931 2° & D65 tables (`CC BY-SA 4.0`).
- **Open-Source Software:** `Python 3.12` (stdlib `json`, `hashlib`, `argparse`, `pathlib`, `unittest`), `RDKit`, `SciPy`, `NumPy`, `AnnData`, `Matplotlib`.
