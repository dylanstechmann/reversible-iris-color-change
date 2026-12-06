# Consolidated External CRO / Core-Facility Request for Quotation (Pre-Review Draft)

> **Framing & Provenance Disclaimer:** Personal hobby and learning computational research — **AI-assisted pre-review draft for owner review**. This document is **not** an institutional grant, clinical trial proposal, treatment protocol, dosing instruction, or employment pitch, and makes **zero** solo-authorship claims. All work in `reversible-iris-color-change` (legacy slug `iris-color-without-contacts`) is theoretical/in-silico planning pending owner authorization.
>
> **Current Authorization & Spend Status:** Committed spend = **`$0`** · Quotes sent = **`0`** · Contracts signed = **`0`** · Facility contacts initiated = **`0`** · Owner confirmation of proposed thresholds = **`false`** (`PENDING`). No vendor contact, contract, or spending is authorized by this draft.

---

## 1. Purpose and Staged Program Architecture

This consolidated RFQ merges two previously separate planning tracks into a single staged scope for external academic core facilities or non-clinical CROs:

1. **Stage 0b (Pre-G1 Gate G0b — Track A1 Ocular Prodrug & Melanin-Binding Screen):** Cell-free chemical stability, postmortem human ocular S9 (`cornea` + `iris-ciliary body`) esterase unmasking with human isoform attribution (`CES1`/`CES2`/`ESD`/`PON2`) and an explicit **non-rabbit `AADAC` species guard**, plus rapid equilibrium dialysis melanin-binding reversibility (`f_u`) ([`research/g0-g1-ocular-esterase-prodrug-addendum.md`](../g0-g1-ocular-esterase-prodrug-addendum.md)).
2. **Stage 1 (Phase 1 Feasibility Gates G1–G3):** Bounded analytical and solubility gating for the cellular paired washout program — Gate 1 (`[13C]`-tyrosine old/new melanin separation), Gate 2 (intracellular free-compound LC-MS/MS assay validation), and Gate 3 (ampyrone millimolar medium solubility & viability) ([`research/core-facility-quote-request.md`](../core-facility-quote-request.md) §5).
3. **Stage 2 (Phase 2 Paired Exposure & Withdrawal Matrix):** Six-arm (plus optional Arm 7 SIK comparator) exposure and withdrawal kinetics across `MNT-1` (WT and `TPC2`-knockout), `>= 3` primary human melanocyte donors, and human 3D reconstructed epidermis, tracking old vs. new pigment separately from intracellular free drug and cell-population accounting ([`research/core-facility-quote-request.md`](../core-facility-quote-request.md) §2–3; [`research/paired-exposure-withdrawal-protocol.md`](../paired-exposure-withdrawal-protocol.md)).

### Why this staging is non-negotiable

- **Identifiability requirement:** Our analytical counterexample ([`analysis/withdrawal-and-recovery.md`](../../analysis/withdrawal-and-recovery.md)) proves that total pigment alone cannot distinguish a fixed persistent pool (`p = 0.2`), partial production suppression (`f = 0.2`), and added pigment loss (`a = 0.8*lambda`) — three distinct mechanisms sharing the exact curve `0.2 + 0.8 exp(-lambda * t)`. Separating old pigment (`old_fraction` via heavy-isotope L-tyrosine pre-labeling), new synthesis rate, and intracellular free drug breaks this symmetry.
- **Why Stage 0b precedes Stage 1/2 for prodrugs:** Intact resorcinyl-thiazole phenolic diesters (`thiamidol_bis_acetate`, `kt939_bis_acetate`) have zero free phenolic `-OH` groups and cannot chelate human TYR's dinuclear copper site ([`analysis/structural-modeling-2026-12-06/STRUCTURAL_MODELING_REPORT.md`](../../analysis/structural-modeling-2026-12-06/STRUCTURAL_MODELING_REPORT.md)). Slow unmasking (`k_hyd/k_aq <= 0.1`, e.g., dipivalate) performs *worse* than unmasked parent in our 9-state ODE (`Peak E = 0.512` vs `0.591`; coupled `ΔE00 = 12.28` vs `18.88`), while human ocular proteomics ([Hammid et al., 2022](https://pubmed.ncbi.nlm.nih.gov/36195336/); [Li et al., 2025](https://pubmed.ncbi.nlm.nih.gov/40896888/)) show `AADAC` hydrolytic activity is **rabbit-only** and undetectable in human eyes (`GSE199013` human iris `AADAC` = `0.08–0.23%`).
- **Severable stop-gates:** Each stage is quoted and contracted independently. A gate failure triggers its predeclared fallback or pauses the program without obligation to fund downstream stages.

---

## 2. Stage 0b Scope: Gate G0b Human Ocular Esterase & Melanin-Binding Screen

*Note: Stage 0b applies specifically if Track A1 phenolic-ester prodrugs are included alongside parent inhibitors; cell-free S9/equilibrium-dialysis matrices may be quoted separately from cell-culture Stage 1/2.*

### 2.1 Candidate Panel (Starter Matrix)

| Role | Candidate ID | Substitution / Class | Screening Purpose |
| --- | --- | --- | --- |
| Active parent references | `thiamidol_parent`, `kt939_parent` | Unmasked resorcinyl-thiazoles | LC-MS/MS calibration standards; baseline solubility & melanin-binding (`f_u`) anchors |
| Primary fast-ester leads | `thiamidol_bis_acetate`, `kt939_bis_acetate` | Bis-acetate (`HBD = 1`) | Primary Track A1 leads inside `dipivefrin`/`latanoprost` ester property box |
| Soft-carbonate / propionate comparator | `thiamidol_mono4_ethyl_carbonate` (or `thiamidol_bis_propionate`) | Mono-carbonate / bis-propionate | Tests intermediate polarity (`HBD = 2` or `1`) and alternative `CES1`/`PON2` cleavage kinetics |
| Steric / negative cleavage controls | `thiamidol_bis_pivalate`, `thiamidol_bis_dimethyl_carbamate` | Bis-pivalate / bis-carbamate | Internal slow-unmasking trap control and negative cleavage control |
| Approved ophthalmic controls | `dipivefrin` (CID 3105), `latanoprost` (CID 5311221) | Ophthalmic Rx esters | Verifies active human ocular esterase competence in every tissue batch |

### 2.2 Stage 0b Experimental Matrices

- **Matrix A — Non-Enzymatic Chemical Stability:** Artificial tear fluid (`pH 7.4`, `35 °C`) and balanced salt solution (`BSS`, `37 °C`), plus room-temperature formulated vehicle over `0, 0.5, 2, 6, 24 h` (LC-MS/MS intact fraction).
- **Matrix B — Human Ocular Tissue S9 & Isoform Attribution:**
  - *Primary tissues (mandatory):* Postmortem human donor **corneal epithelium/stroma S9** and **human iris-ciliary body S9** (pooled `>= 3` donors; batch-validated with `4-nitrophenyl acetate`, `D-luciferin methyl ester` [`CES1`], and `latanoprost`).
  - *Recombinant human isoform attribution:* Recombinant human **`CES1`**, **`CES2`**, **`ESD`**, and **`PON2`**, with selective chemical inhibitors (`digitonin` for `CES1`; `loperamide`/`diltiazem` for `CES2`) and heat-inactivated negative controls.
  - *Species guardrail (mandatory):* **Never** rank or advance a prodrug using rabbit ocular homogenate hydrolysis alone (`AADAC` is rabbit-only). If cynomolgus monkey ocular S9 is added as an optional preclinical bridge, it supplements rather than replaces human S9.
  - *Triple-analyte LC-MS/MS time course (`0, 5, 15, 30, 60, 120, 240 min`):* Quantify (1) intact bis-prodrug disappearance $C_{\text{bis}}(t)$, (2) mono-ester intermediate formation and clearance $C_{\text{mono}}(t)$, and (3) stoichiometric free active parent appearance $C_{\text{parent}}(t)$, with mass balance $C_{\text{bis}} + C_{\text{mono}} + C_{\text{parent}} \ge 85\%$ of nominal input.
- **Matrix C — Rapid Equilibrium Dialysis (RED) Melanin-Binding Screen:** Measure unbound fraction $f_u$ of `thiamidol_parent`, `kt939_parent` (and lead unmasked prodrug if applicable) in `1 mg/mL` synthetic sepia or bovine uveal melanin suspension at `pH 7.4` and melanosomal `pH 5.5–6.5`, alongside `propranolol` (high-binding positive control) and `penicillin G` (low-binding negative control). Directly addresses the Wave 1–3 MST structural domain gap (`max Morgan Tanimoto <= 0.231`; binding cannot be inferred from structure).

---

## 3. Stage 1 Scope: Phase 1 Feasibility Gates (G1–G3)

Facilities are asked to quote Stage 1 as a bounded, standalone deliverable prior to committing Stage 2:

| Gate | Scope | Predeclared Pass Criterion | Declared Fallback if Failed |
| --- | --- | --- | --- |
| **Gate 1 — Old-pigment pre-labeling** | Demonstrate heavy/light melanin isotope-ratio separation in pigmented human melanocytes (`[U-13C]-L-tyrosine` pre-label -> light-medium 7-day chase) | Quantifiable baseline heavy/light separation (`true`); old-pool fraction detectable above LOD after 7-day chase (`<= 0.10` fraction of total, `PROPOSED`); agreement with total chemical melanin (`<= 15%` tolerance) | Replace old/new separation with electron-microscopy pulse-chase melanosome counting; record old-pool term as unidentified in washout model |
| **Gate 2 — Intracellular free-compound assay validation** | Validate LC-MS/MS intracellular quantification in MNT-1 or primary melanocyte lysate for `KT-939`, `Thiamidol`, and `Ampyrone` (expandable to `TPC2-A1-P`, `MT-8`, `UM-9` if staged) | Spike recovery `80–120%` in lysate matrix; linearity `R² >= 0.99`; intra-day `CV < 15%` at LOQ; freeze-thaw stability (`>= 1` cycle = `true`) | Exclude failed compound from free-compound-corrected washout fitting for that arm |
| **Gate 3 — Ampyrone solubility window** | Confirm ampyrone remains in solution at millimolar working scale in culture medium (+ carrier/DMSO) at `37 °C` for `6 days` | No visible precipitate (`precipitate observed = false`); `<= 10%` nominal concentration drop at day 6 by LC-MS/MS; cell viability `>= 70%` of vehicle (`PROPOSED`) | Run ampyrone at highest soluble concentration with limitation declared; defer 21-day mature-pigment ampyrone arm |

**Staging rule:** Gate 1 and Gate 2 may run in parallel during method development; Gate 3 may also parallelize if medium-analysis resources are independent. Stage 2 is authorized only after Stage 1 deliverables pass owner review.

---

## 4. Stage 2 Scope: Six-Arm Paired Exposure & Withdrawal Matrix

### 4.1 Experiment Arms & Concentration Ladders

Each arm runs a 4-concentration ladder + matched vehicle control in parallel across a primary **6-day exposure** and a staged/parallel **21-day exposure**, followed by compound-free medium washout sampling at **days 0, 1, 3, 5, 7, 9, 11, 14, and 21**:

| Arm | Candidate | Expected Direction | Concentration Ladder & Anchor Rationale |
| --- | --- | --- | --- |
| **1 (Primary down)** | **KT-939** | Lower pigment | `0.036, 0.36, 1.08, 3.6 μM` (`0.1×, 1×, 3×, 10×` 6-day MNT-1 melanin IC50 = `0.36 μM`, Hou et al., 2025; spans `1 μM` washout anchor) |
| **2 (Primary down)** | **Thiamidol** | Lower pigment | `0.13, 1.3, 3.9, 13 μM` (`0.1×, 1×, 3×, 10×` 6-day MNT-1 melanin IC50 = `1.3 μM`, Hou et al., 2025; Mann et al., 2018) |
| **3 (Production-up)** | **Ampyrone** | Raise pigment | Brackets recombinant human TYR EC50 (`0.67 mM`, Dolinska et al., 2026) within Gate 3 demonstrated solubility |
| **4 (pH branch down)** | **TPC2-A1-P** | Lower pigment | Exploratory `1.05–105 μM` (`0.1×–10×` HEK293 whole-cell Ca²⁺ EC50 `10.5 μM`, Gerndt et al., 2020; upper `105 μM` subject to solubility/cytotoxicity gating; excised-patch Na⁺ EC50 = `0.6 μM`) |
| **5 (pH branch up)** | **MT-8** | Raise pigment | `0.26, 2.6, 7.8, 26 μM` (`0.1×, 1×, 3×, 10×` TPC2 IC50 = `2.6 μM`, Netcharoensirisuk et al., 2021) |
| **6 (pH branch up)** | **UM-9** | Raise pigment | `0.95, 9.5, 28.5, 95 μM` (`0.1×, 1×, 3×, 10×` TPC2 IC50 = `9.5 μM`, Netcharoensirisuk et al., 2021) |
| **7 (Optional comparator)** | **SIK inhibitor series** | Raise pigment | Separately quoted optional arm (YKL 06-061/062 precedent, Mujahid et al., 2017) |

### 4.2 Cell Systems & Exclusions

1. **Primary platform:** `MNT-1` human melanoma cells (wild-type and `TPC2`-knockout sublines for on-target specificity in Arms 4–6).
2. **Required secondary:** Primary normal human melanocytes from **`>= 3` independent donors** (primary-melanocyte and 3D-tissue results override `MNT-1` wherever they disagree).
3. **Translation check:** Human **3D reconstructed epidermis** (endpoint day 6 and day 21 for ampyrone and TPC2 arms).
4. **Declared future extension (excluded from base RFQ):** Primary human iris stromal melanocytes (not commercially available per [`research/iris-cell-sourcing-note.md`](../iris-cell-sourcing-note.md); excluded unless separately sourced under G5 Option B).
5. **Explicit exclusions:** **Zero** mushroom-tyrosinase-only assays; **zero** living-eye or donor-eye tissue in Phases 1–2.

### 4.3 Mandatory Readouts, Replication & Statistical Rules

- **Mandatory isotope old/new separation (`old_fraction`):** Pre-label cultures with heavy-isotope `[U-13C]-L-tyrosine` before exposure, switch to light medium at exposure start, and quantify heavy vs. light melanin fractions at every washout timepoint by LC-MS/MS ([Chen et al., 2021](https://pubmed.ncbi.nlm.nih.gov/33549605/)). Also measure de novo synthesis via a pulse-window isotope incorporation relative to each culture's own pretreatment pulse.
- **Intracellular free compound & target activity:** LC-MS/MS intracellular free parent (and metabolites) + 405 nm dopachrome lysate tyrosinase activity at every washout timepoint (`0 h` defines initial decay).
- **Melanosomal pH (TPC2 arms 4–6 only):** Calibrated in-situ ratiometric pH probe (`days 0, 3, 7, 14`) in WT vs. `TPC2`-KO `MNT-1` ([Ambrosio et al., 2016](https://pubmed.ncbi.nlm.nih.gov/27140606/); note `TPC2-A1-P` Na⁺-selective opening showed no lysosomal alkalinization in HEK293, so WT-vs-KO pigment specificity is decisive).
- **Cell-population accounting:** Automated cell counts, total protein per well, division markers (`EdU`/`Ki-67` at days 0, 7, 21), and spent-medium extracellular melanin at every timepoint so dilution by division or export is never confounded with intracellular loss.
- **3D epidermis endpoint:** Standardized photography, 400–700 nm reflectance spectrophotometry, and NaOH-solubilized chemical melanin extraction.
- **Replication:** `>= 3` replicate wells per condition per donor/line per timepoint (6-day arm; `>= 2` if material-limited for 21-day arm); donor/line modeled as a random effect in mixed-effects repeated-measures analysis (no unacknowledged cross-donor pooling).

---

## 5. Deliverables, Timeline Assumptions & Non-Binding Budget Context

### 5.1 Requested Facility Deliverables

1. **Vendor-native raw data** (`.raw`, `.wiff`, `.d`, or agreed open format) + microscopy/plate-read files with run/batch IDs.
2. **Processed `.tsv` tables** with column metadata (heavy/light `old_fraction`, free compound `pg/cell` or `ng/mg protein`, 405 nm melanin normalized to protein & cell count, calibrated pH, cell counts/protein/medium melanin).
3. **LC-MS/MS method documentation** (PDF + method export: column, gradient, MRM/DIA transitions, internal standards, matrix LOD/LOQ, linearity, precision) + **Isotope-ratio validation report** (PDF).
4. **Schema-1.1 Gate Evaluation JSON reports** formatted per `G0B_G1_PROTOCOL_BUNDLE.md` (`analysis/README_gates_input_format.md`), enabling automated intake by `analysis/evaluate_gates.py`.

### 5.2 Timeline & Planning-Grade Budget Context

- **Facility queue assumption:** `4–8 weeks` after written quote acceptance (non-binding planning assumption per [`research/core-facility-quote-request.md`](../core-facility-quote-request.md) §7).
- **Stage durations (indicative):**
  - *Stage 0b (if included):* `3–5 weeks` (S9/recombinant hydrolase + RED melanin binding).
  - *Stage 1 Method Development (Gates 1 & 2):* `4–6 weeks`; *Gate 3:* `1–2 weeks`; *Owner gate review buffer:* `1 week`.
  - *Stage 2 Full Matrix:* `6–8 weeks` (6-day arm) + `8–10 weeks` (staged 21-day arm) + `2–3 weeks` QC/delivery.
- **Non-binding planning-grade budget ranges** ([`research/milestone-budget-ledger.md`](../milestone-budget-ledger.md)):
  - **Phase 1 — Feasibility Gates (G1–G3):** **`$8,000–30,000`** (plus separate itemized quote if Stage 0b S9/RED is bundled).
  - **Phase 2 — Paired Washout Matrix:** **`$20,000–75,000`** (scales with arms × timepoints × donors × 3D tissue; KT-939/thiamidol pairing lands first).
  - **Superseding rule:** `$0` is committed today (`0` quotes sent). Any written facility quote supersedes these planning ranges; the owner retains sole authority to accept, narrow scope, or pause at any gate without penalty beyond work already performed.

### 5.3 Shortlist Alignment Note

Per [`research/core-facility-shortlist.md`](../core-facility-shortlist.md), all six shortlisted US academic MS cores (`Weill Cornell`, `Albert Einstein SIMC`, `Whitehead/MIT`, `Salk MASS`, `University of Iowa`, `Bascom Palmer / Miami`) are **`CONFIRMED`** for LC-MS/MS and external fee-for-service acceptance (5/6 `CONFIRMED` for general stable-isotope tracing; `Weill Cornell` has institutional Zippin-lab precedent for [Chen et al., 2021](https://pubmed.ncbi.nlm.nih.gov/33549605/) heavy-tyrosine melanin tracing), **but all six are marked `VERIFY` for in-house human melanocyte culture and 3D pigmented skin production**. Vendors quoting this RFQ must state clearly whether cell culture / 3D tissue is executed in-house, via an institutional partner, or via sample-submission split.

---

## 6. External Research, Dataset & Open-Source Software Credits

- **External Primary Literature:** Hou et al., 2025 ([PMC12569736](https://pmc.ncbi.nlm.nih.gov/articles/PMC12569736/)); Mann et al., 2018 ([PMID 29427586](https://pubmed.ncbi.nlm.nih.gov/29427586/)); Dolinska et al., 2026 ([DOI 10.1172/jci.insight.202947](https://doi.org/10.1172/jci.insight.202947)); Gerndt et al., 2020 ([PMID 32167471](https://pubmed.ncbi.nlm.nih.gov/32167471/)); Netcharoensirisuk et al., 2021 ([PMID 33875769](https://pubmed.ncbi.nlm.nih.gov/33875769/)); Mujahid et al., 2017 ([PMC5549921](https://pmc.ncbi.nlm.nih.gov/articles/PMC5549921/)); Chen et al., 2021 ([PMID 33549605](https://pubmed.ncbi.nlm.nih.gov/33549605/)); Ambrosio et al., 2016 ([PMID 27140606](https://pubmed.ncbi.nlm.nih.gov/27140606/)); Hammid et al., 2022 ([PMID 36195336](https://pubmed.ncbi.nlm.nih.gov/36195336/)); Li et al., 2025 ([PMID 40896888](https://pubmed.ncbi.nlm.nih.gov/40896888/)).
- **Public Datasets:** `GSE199013` / CZI CellxGene adult human iris snRNA-seq atlas (57,422 nuclei); RCSB PDB (`5M8Q`, `6NQ0`, `6NQ1`, `6NQ2`, `8OUO`, `6E7Z`, `7MGL`, `9EKS`, `7F4H`, `7F4I`, `9K3P`, `5XPR`, `1T46`); AlphaFold DB (`AF-P14679-F1`, `AF-P42127-F1`); Sarna & Swartz (1988) melanin extinction tables via NPSG/OMLC; CIE 1931 2° & D65 tables (`CC BY-SA 4.0`).
- **Open-Source Software:** `Python 3.12`, `RDKit`, `SciPy`, `NumPy`, `AnnData`, `Matplotlib`.
