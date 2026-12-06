# Pre-G1 Addendum (Gate G0b): Human Ocular Esterase Prodrug Unmasking & Species-Control Screen

*Created 2026-12-06. Strictly additive protocol addendum complementing [paired-exposure-withdrawal-protocol.md](paired-exposure-withdrawal-protocol.md) without modifying any pinned `evidence-gap-matrix.md` or `settlement-006`/`007` baseline file. Personal hobby and learning project; AI-drafted theoretical preclinical assay design for discussion with qualified investigators/CROs — not a clinical dosing regimen or approved study.*

## 1. Why Gate G0b is required before testing Track A1 prodrugs in G1 washout

Waves 1–3 computational and literature findings converged on three decisive gating facts for Track A1 phenolic-ester prodrugs of `thiamidol` and `KT-939` ([PRODRUG_PK_REPORT.md](../analysis/prodrug-ocular-pk-run-2026-12-06/PRODRUG_PK_REPORT.md), [PRODRUG_LIBRARY_REPORT.md](../analysis/ocular-prodrug-library-2026-12-06/PRODRUG_LIBRARY_REPORT.md), [EDNRB_OCULAR_REPORT.md](ednrb-ocular-deep-dive-2026-12-06/EDNRB_OCULAR_REPORT.md)):

1. **Intact diesters cannot inhibit human TYR:** Masking both resorcinol phenols removes the `Cu²⁺`-chelating OH groups (`0` free phenolic OH) and expands 3D span by `+2.0–3.2 Å` relative to `thiamidol`.
2. **Slow unmasking performs *worse* than the unmasked parent:** Our 9-state ocular-PK ODE shows that if $k_{\text{hyd}}/k_{\text{aq}} \le 0.1$ (e.g., an overly hindered dipivalate), >90% of intact prodrug washes out via aqueous turnover before activation, dropping peak target engagement (`0.512`) and coupled optical shift (`ΔE00 = 12.28` vs `18.88`) below fast-unmasking esters.
3. **The Rabbit `AADAC` Translation Trap (Critical Species Guardrail):**
   - [Hammid et al., 2022](https://pubmed.ncbi.nlm.nih.gov/36195336/) (DMD, PMID `36195336`) showed human **`CES1` protein expression and hydrolytic activity peak >10-fold in retina and iris-ciliary body**, `CES2` is lower/uniform, and **`AADAC` is undetectable in human ocular tissues**.
   - [Li et al., 2025](https://pubmed.ncbi.nlm.nih.gov/40896888/) (DMD, PMID `40896888`) confirmed active `CES1`, `CES2`, `PON`, and `FAAH` in human eyes while proving **`AADAC` hydrolytic activity is rabbit-only** (and cynomolgus monkey best mirrors human 24-hour ocular hydrolase profiles).
   - Our `GSE199013` iris snRNA-seq scan ([ANTERIOR_SELECTIVITY_REPORT.md](../analysis/iris-anterior-selectivity-2026-12-06/ANTERIOR_SELECTIVITY_REPORT.md)) independently confirmed near-zero human iris `AADAC` (`0.08–0.23%`) alongside `CES1`/`CES2` in epithelial/stromal compartments and broad `ESD`/`PON2` (`12.5–56.1%`).
   - **Rule:** **Never advance or rank a Track A1 ocular prodrug based on albino/pigmented rabbit ocular homogenate hydrolysis alone.** Any candidate unmasked predominantly by rabbit `AADAC` risks complete clinical failure in human anterior-segment tissue.

---

## 2. Candidate Panel for Gate G0b Screening (from `ocular-prodrug-library-2026-12-06`)

Select a compact 6-compound starter matrix spanning both scaffolds, promoiety classes, and built-in controls (zero basic amines to prevent the melanin-depot double-squeeze):

| Role | Candidate ID | Substitution | Rationale |
| --- | --- | --- | --- |
| Active parent refs | `thiamidol_parent`, `kt939_parent` | Unmasked | LC-MS/MS calibration standards & baseline solubility/melanin-binding anchors |
| Primary fast-ester leads | `thiamidol_bis_acetate`, `kt939_bis_acetate` | Bis-acetate | Low HBD (`1`), squarely inside `dipivefrin`/`latanoprost` ester property box |
| Soft-carbonate comparator | `thiamidol_mono4_ethyl_carbonate` (or `thiamidol_bis_propionate`) | Mono-carbonate / bis-propionate | Ranked #2/#3 inside G0b ester box; tests intermediate polarity & alternative `CES1`/`PON2` cleavage kinetics |
| Steric/slow-cleavage controls | `thiamidol_bis_pivalate` & `thiamidol_bis_dimethyl_carbamate` | Pivalate / carbamate | Internal slow-unmasking and negative-cleavage controls |
| Approved assay positive controls | `dipivefrin` (dipivalate) & `latanoprost` (isopropyl ester) | Ophthalmic Rx | Verifies functional human ocular esterase activity in every tissue batch |

---

## 3. Experimental Design & Mandatory Readouts

### Matrix A — Chemical Stability (Non-Enzymatic Control)
- **Media:** Artificial tear fluid (`pH 7.4`, 35 °C ocular surface temperature) and balanced salt solution (BSS, 37 °C) over `0, 0.5, 2, 6, 24 h`.
- **Criterion:** Spontaneous non-enzymatic hydrolysis must stay slow enough for drop formulation stability (`t1/2,buffer >= 24 h` at formulated pH, or documented controlled-hydrolysis behavior).

### Matrix B — Human Ocular Tissue & Isoform-Attributed Enzymatic Unmasking
- **Primary matrices (mandatory):** Postmortem human donor **corneal epithelium/stroma S9** and **human iris-ciliary body S9** (pooled across >= 3 donors; batch validated with `4-nitrophenyl acetate`, `D-luciferin methyl ester` [`CES1`], and `latanoprost` positive controls).
- **Isoform attribution arm:** Recombinant human **`CES1`**, **`CES2`**, **`ESD`**, and **`PON2`** (with selective inhibitors: `digitonin` for `CES1`, `loperamide`/`diltiazem` for `CES2`, heat-inactivated negative control).
- **Preclinical bridge (optional, only if in-vivo PK follows):** **Cynomolgus monkey** ocular S9 (NOT rabbit-only; if rabbit tissue is ever run, explicitly test `AADAC` inhibitor control to confirm non-AADAC human relevance).
- **Mandatory triple-analyte LC-MS/MS tracking (`t = 0, 5, 15, 30, 60, 120, 240 min`):**
  1. Disappearance of intact **bis-prodrug** ($C_{\text{bis}}(t)$),
  2. Formation & clearance of **mono-ester intermediate** ($C_{\text{mono}}(t)$ — critical because stalled mono-ester leaves one phenol blocked!),
  3. Stoichiometric appearance of **free active parent** (`thiamidol` or `KT-939`, mass balance $C_{\text{bis}} + C_{\text{mono}} + C_{\text{parent}} \ge 85\%$ of initial nominal load).

### Matrix C — Rapid Equilibrium Dialysis Melanin-Binding Sanity Check
- Measure unbound fraction $f_u$ of active parent (`thiamidol`, `KT-939`) and lead unmasked prodrug in synthetic sepia/bovine uveal melanin suspension (`1 mg/mL`, `pH 7.4` and melanosomal `pH 5.5`—`6.5`) alongside `propranolol` (high-binding positive control) and `penicillin G` (low-binding negative control).
- Directly tests the Wave 1/2 MST domain gap (`max Morgan Tanimoto <= 0.231` — binding cannot be predicted from structure alone) and checks whether $C$ stays in the reversible washout window (`C <= 2–5` normalized regime).

---

## 4. Predeclared Go / No-Go Transfer Criteria into Paired G1 Washout

| Gate | Pass criterion (proposed, awaiting owner confirmation) | Failure action |
| --- | --- | --- |
| **G0b-1 (Chemical stability)** | Formulated stability `>= 90%` intact over `24 h` at room temp & `>= 80%` intact at `2 h` in pH 7.4 artificial tear buffer | Exclude unstable diester; test propionate/isobutyrate or soft carbonate |
| **G0b-2 (Human ocular unmasking)** | `>= 50%` stoichiometric conversion to **free active parent** (`bis -> mono -> parent` without mono-ester stall) within `<= 60 min` in human cornea + iris-ciliary S9, exceeding heat-inactivated control by `>= 5x` | Flag slow-unmasking trap (same failure mode as `dipivalate` in ODE); do not advance to G1 |
| **G0b-3 (Species control)** | Confirmed activity via human `CES1`/`CES2`/`ESD`/`PON2` (not rabbit-only `AADAC`) | Block rabbit-only translation |
| **G0b-4 (Melanin-binding reversibility check)** | Parent unbound fraction `f_u` consistent with reversible washout (not irreversible chloroquine-like retention); flag any strong binding (`f_u < 0.05`) for explicit paired G1 washout extension | Keep as washout-risk flagged comparator only |
