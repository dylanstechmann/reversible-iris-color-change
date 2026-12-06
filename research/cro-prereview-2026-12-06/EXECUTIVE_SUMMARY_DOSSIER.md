# Executive Summary Dossier: Reversible Iris Color Change Pre-Review Package

> **Framing & Provenance Disclaimer:** Personal hobby and learning computational research — **AI-assisted pre-review draft for owner review**. This dossier is **not** an institutional proposal, clinical trial dossier, treatment recommendation, or employment pitch, and makes **zero** solo-authorship claims. All models, ODE trajectories, structural alignments, and gene-atlas reanalyses are theoretical/in-silico hypotheses unless explicitly tagged as registered external literature.
>
> **Current Program Ledger Status:** Committed spend = **`$0`** · Quotes sent = **`0`** · Contracts signed = **`0`** · Facility contacts initiated = **`0`** · Owner confirmation of proposed thresholds = **`false`** (`PENDING`) · Human intervention authorized = **`false`**.

---

## 1. Biological Rationale & Why Total Melanin Alone Is Non-Identifiable

The project's theoretical objective is reversible, non-surgical cosmetic iris color modulation (**blue -> dark brown -> the same person's original blue**) with preserved tissue function. In a simplified compartment balance, visible iris color change depends on three coupled pillars: **pigment production**, **pigment persistence** (native loss + any added clearance vs. fixed/persistent pools), and **iris optics** linking stromal/epithelial melanin inventory to perceptual color (`CIELAB ΔE00`).

### Why paired isotope-resolved washout experiments are mandatory

Our analytical identifiability calculation ([`analysis/withdrawal-and-recovery.md`](../../analysis/withdrawal-and-recovery.md)) proves that measuring bulk total melanin alone cannot separate three distinct biological mechanisms:

| Constructed Mechanism (`dm/dt = f*k0 - (k0 + a)*m`, `P = p + (1-p)*m`) | Fixed Pool (`p`) | Residual Synthesis (`f`) | Native Loss (`k0`) | Added Loss (`a`) | Total Curve On-Action | 7-Yr Post-Withdrawal `P` (`λ = ln(2)/3 yr⁻¹`) |
| --- | ---: | ---: | ---: | ---: | --- | --- |
| **Case A:** Fixed persistent pool, complete suppression | `0.2` | `0` | `λ` | `0` | `0.2 + 0.8 e^(-λt)` | `0.87276` (after reaching `0.35874`) |
| **Case B:** Partial production suppression | `0` | `0.2` | `λ` | `0` | `0.2 + 0.8 e^(-λt)` | `0.87276` (identical to A) |
| **Case C:** Added pigment loss, full synthesis maintained | `0` | `1` | `0.2 λ` | `0.8 λ` | `0.2 + 0.8 e^(-λt)` | `0.53596` (**5× slower recovery**) |

Even noiseless total-melanin curves leave Cases A, B, and C indistinguishable during exposure, and leave Cases A and B identical after withdrawal. Breaking that symmetry requires the four paired readouts built into [`CONSOLIDATED_RFQ.md`](CONSOLIDATED_RFQ.md):
1. Pre-labeled **`[U-13C]-L-tyrosine` heavy/light melanin ratio (`old_fraction`)** to separate surviving starting pigment from newly synthesized polymer (`Gate 1` / `G2`);
2. **De novo synthesis pulse** normalized to each culture's own pretreatment baseline;
3. **Intracellular free drug LC-MS/MS** (`Gate 2`) + lysate tyrosinase activity at every washout timepoint so slow compound washout is never mistaken for persistent biological memory;
4. **Cell-population accounting** (cell counts, total protein, `EdU`/`Ki-67`, spent-medium melanin).

*(Note: Synthetic design diagnostics in `analysis/washout-paired-design-simulation-run-2026-11-15/` confirm that omitting `old_fraction` causes severe `m_old0`/`m_new0` non-identifiability and frequent covariance failures across full, reduced, and minimal designs.)*

---

## 2. Why Fast-Unmasking Track A1 Diesters & Gate G0b Precede Gate G1

1. **Primary paired parent leads (`KT-939` & `Thiamidol`):** Same-study `MNT-1` comparisons ([Hou et al., 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12569736/)) establish `KT-939` potency (`0.07 μM` lysate; `0.36 μM` 6-day pigment) vs. `Thiamidol` (`0.33 μM` lysate; `1.3 μM` 6-day pigment), with `KT-939` washout recovery by day 7 (`1 μM`) or day 11 (`10 μM`), while [Mann et al., 2018](https://pubmed.ncbi.nlm.nih.gov/29427586/) demonstrated reversible thiamidol behavior in donor melanocytes. However, no published study tracks both compounds side-by-side through washout in one human system.
2. **Intact diesters are pharmacologically inactive until unmasked:** Using AlphaFold human TYR (`AF-P14679-F1`, strictly tagged `non_experimental_alphafold_hypothesis_only`) aligned to experimental human TYRP1 (`5M8Q`/`9EY5`/`9EY7`, `0.95 Å` core RMSD, `6/6` conserved metal histidines, `5` divergent gatekeepers), intact phenolic diesters (`thiamidol_bis_acetate`, `kt939_bis_acetate`) carry **`0` free phenolic `-OH` groups** and expand 3D span by `+1.99–3.21 Å`, ablating `Cu²⁺` active-site chelation ([`STRUCTURAL_MODELING_REPORT.md`](../../analysis/structural-modeling-2026-12-06/STRUCTURAL_MODELING_REPORT.md)).
3. **Slow unmasking underperforms unmasked parent; cationic binding creates a double-squeeze:** Our 9-state ocular-PK ODE ([`PRODRUG_PK_REPORT.md`](../../analysis/prodrug-ocular-pk-run-2026-12-06/PRODRUG_PK_REPORT.md), `max_rel_err = 3.64e-15`) satisfies the reversible efficacy window in only **`6/63`** grid cells (requiring `k_hyd/k_aq >= 1–2` and low melanin binding `C <= 2–5`). Slow unmasking (`dipivalate`, `k_hyd/k_aq = 0.1`) loses `90.9%` of prodrug to aqueous turnover (`Peak E = 0.512` < unmasked parent `0.591`), while high melanin binding (`C = 100`) simultaneously blunts peak free engagement (`0.110`) and stretches washout (`224.21` units).
4. **RDKit G0b ophthalmic-ester library (`13/24` pass):** Across `24` unsynthesized `thiamidol` and pinned oxetane-`kt939` prodrug designs ([`PRODRUG_LIBRARY_REPORT.md`](../../analysis/ocular-prodrug-library-2026-12-06/PRODRUG_LIBRARY_REPORT.md)), `13/24` pass the `dipivefrin`/`latanoprost` ester property box (`0 PAINS`, `0 basic amines`), led by `thiamidol_bis_acetate`, `thiamidol_bis_propionate`, `thiamidol_mono4_ethyl_carbonate`, and `kt939_bis_propionate`/`kt939_bis_acetate`. Every Track A scaffold lies outside the 11-drug MST melanin-binding domain (`max Morgan Tanimoto <= 0.188` in library; `<= 0.231` across broader probes; `affinity_predicted: false`), requiring direct equilibrium-dialysis `f_u` measurement.
5. **The Rabbit `AADAC` Species Guard (why Gate G0b precedes G1):** Human ocular proteomics ([Hammid et al., 2022](https://pubmed.ncbi.nlm.nih.gov/36195336/); [Li et al., 2025](https://pubmed.ncbi.nlm.nih.gov/40896888/)) demonstrate `CES1` peaks >10-fold in retina and iris-ciliary body alongside active `CES2`/`PON`/`FAAH`, whereas **`AADAC` hydrolytic activity is rabbit-only** and undetectable in human eyes (independently matching `GSE199013` human iris `AADAC = 0.08–0.23%` vs. `ESD` `12.5–29.9%` and `PON2` `17.0–56.1%`). Advancing prodrugs on rabbit ocular homogenates risks clinical unmasking failure; Gate G0b therefore mandates human donor cornea + iris-ciliary S9, recombinant `CES1`/`CES2`/`ESD`/`PON2` attribution, triple-analyte mass balance (`>= 85%`), and RED melanin `f_u` before cellular G1 washout.

---

## 3. Coupled PK-Optics Archetypes & Wave 5 LHS/PRCC Uncertainty Takeaways

### 3.1 Deterministic Coupled PK -> Measured-Melanin Optics Benchmarks (Waves 3)

Wiring the 9-state ODE into the pinned Sarna & Swartz (1988) `OpticsV1Model` ([`COUPLED_PK_OPTICS_REPORT.md`](../../analysis/coupled-pk-optics-run-2026-12-06/COUPLED_PK_OPTICS_REPORT.md), `max_rel_err = 3.03e-15`) yields clear mechanistic separations on the hypothetical `dark_brown` baseline (all times normalized; magnitudes uncalibrated):
- **`diacetate_synthesis_only`:** Slow native turnover (`h0 = 100`) limits lightening over 60 loading units to `min pigment = 0.699` and **`ΔE00 = 4.85`** (below `ΔE00 = 5.0`).
- **`diacetate_plus_disposal`:** Adding reversible clearance (`h_added = 20`) reaches `min pigment = 0.128`, **`Peak ΔE00 = 18.88`**, and `50%` optical recovery in `75.0` units (`ΔE00 = 0.97` at end).
- **`diacetate_plus_disposal_persistent25`:** A 25% persistent stromal pool caps shift at **`ΔE00 = 11.97`**.
- **`dipivalate_slow_unmask_plus_disposal`:** Slow hydrolysis (`k_hyd/k_aq = 0.1`) drops shift to **`ΔE00 = 12.28`**.
- **`cationic_depot_C100_plus_disposal`:** High melanin sequestration delays peak lightening to **`t = 285.0`** (225 units *after* stopping dosing at `t = 60`) with `ΔE00 = 9.78` still unrecovered at `t = 460`.

### 3.2 Wave 5 Parameter Uncertainty & PRCC Sensitivity Takeaways

Wave 5 ([`analysis/pk-optics-uncertainty-run-2026-12-06/UNCERTAINTY_REPORT.md`](../../analysis/pk-optics-uncertainty-run-2026-12-06/UNCERTAINTY_REPORT.md), [`summary.json`](../../analysis/pk-optics-uncertainty-run-2026-12-06/summary.json)) runs a deterministic Latin Hypercube Sampling (`seed = 20261206`, `128` samples × `2` regimens = `256` PK ODE solves × `2` optical baselines = `512` evaluation rows) across 7 uncalibrated priors, with fail-closed mass conservation (`max_relative_mass_residual = 5.91e-15`, `min_state_value = -1.65e-15`). **All outputs below represent sensitivity over hypothetical prior ranges, NOT clinical probability.**

| Baseline | Regimen | Peak ΔE00 `p50 [p5, p95]` | End ΔE00 `p50 [p5, p95]` | Time of Peak `p50 [p5, p95]` | 50% Recovery `p50 [p5, p95]` | Evaluable / N (`Censored Frac`) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| `dark_brown` | `diacetate_plus_disposal` | **9.71** `[4.28, 16.00]` | **2.02** `[0.25, 4.78]` | **90.0** `[65.0, 214.5]` | **180.0** `[85.0, 347.25]` | `112/128` (`0.125`) |
| `dark_brown` | `cationic_depot_plus_disposal` | **12.09** `[4.28, 18.66]` | **4.60** `[1.62, 9.01]` | **145.0** `[70.0, 450.0]` | **265.0** `[124.0, 386.0]` | `77/128` (`0.398`) |
| `hazel_light_brown` | `diacetate_plus_disposal` | **7.81** `[3.26, 12.27]` | **1.41** `[0.17, 3.70]` | **90.0** `[65.0, 214.5]` | **185.0** `[85.0, 365.0]` | `116/128` (`0.094`) |
| `hazel_light_brown` | `cationic_depot_plus_disposal` | **9.58** `[3.26, 13.97]` | **3.54** `[1.12, 7.27]` | **145.0** `[70.0, 450.0]` | **260.0** `[133.5, 380.0]` | `75/128` (`0.414`) |

- **Censoring behavior (`recovery_50pct_time`):** When `50%` color recovery is not reached within the `400.0`-unit withdrawal horizon, rows are explicitly censored (`null` / `""`, never coerced to `0` or `400.0`). On the `cationic_depot_plus_disposal` regimen, **`39.8%` (`51/128`, `dark_brown`) to `41.4%` (`53/128`, `hazel_light_brown`)** of prior samples fail to recover 50% within the window, versus **`9.4%–12.5%`** (`12/128`–`16/128`) for `diacetate_plus_disposal`.
- **Top PRCC drivers of optical shift magnitude (`peak_delta_E00`):** Across both baselines (monotonic optical scaling preserves rank-order sensitivity), `diacetate_plus_disposal` peak shift is driven by **`hypothetical_added_disposal_half_time`** (`PRCC = -0.846`, `rho = -0.548`), **`hydrolysis_to_aqueous_ratio`** (`PRCC = +0.830`, `rho = +0.464`), **`persistent_fraction`** (`PRCC = -0.802`, `rho = -0.464`), and **`corneal_uptake_fraction`** (`PRCC = +0.749`, `rho = +0.291`). For `cationic_depot_plus_disposal` (where `hydrolysis_to_aqueous_ratio` is `null`/fixed and guarded as `undefined_zero_variance`), top drivers are **`persistent_fraction`** (`PRCC = -0.813`, `rho = -0.628`), **`corneal_uptake_fraction`** (`PRCC = +0.706`, `rho = +0.515`), and **`hypothetical_added_disposal_half_time`** (`PRCC = -0.678`, `rho = -0.528`).
- **Top PRCC drivers of washout delay (`end_delta_E00`):** Residual unrecovered shift at window end is governed by **`hypothetical_native_pigment_half_time`** (`PRCC = +0.908` diacetate / `+0.692` cationic depot) and **`melanin_capacity`** (`PRCC = +0.814` diacetate / `+0.744` cationic depot), partially offset by **`base_binding_Kd`** (`PRCC = -0.753` diacetate / `-0.306` cationic depot). Post-stop peak delay (`time_of_peak_delta_E00`) is likewise dominated by **`melanin_capacity`** (`PRCC = +0.873` diacetate / `+0.894` cationic depot).
- **Direct experimental implication:** Optical shift magnitude and washout reversibility decouple onto distinct biophysical axes—directly justifying Gate G0b's `k_hyd/k_aq` human ocular S9 unmasking screen (`Matrix B`), Gate G0b's melanin-binding `f_u` screen (`Matrix C`), and Gate 1's `[13C]`-tyrosine `old_fraction` persistent-pool measurement before scaling up Stage 2 cell assays.

---

## 4. Target Selectivity (`TPCN2` vs. `EDNRB`), Cryo-EM Readiness & `HERC2` Genomic Audit

### 4.1 Anterior-Stroma Selectivity & Cryo-EM Target Readiness

| Target / Axis | `GSE199013` `Uveal_Mel%` | `Iris_PPE%` | `Vasc_Endo%` | Experimental Cryo-EM / Crystal Status | Strategic Takeaway for CRO / Collaborator Review |
| --- | ---: | ---: | ---: | --- | --- |
| **`TPCN2` (`TPC2`)** | `8.73%` | `0.93%` (**`9.4×`** anterior) | **`0.00%`** | `6NQ0`/`6NQ1`/`6NQ2` + `8OUO` `(S)-SG-094` | Distinct pore/S6 antagonist site (`0` shared contacts with `PI(3,5)P2`); bidirectional `TPC2-A1-P` / `MT-8` / `UM-9` pharmacology with `MNT-1` WT/KO controls; snRNA-seq ion-channel dropout caveat applies. |
| **`MCOLN1` (`TRPML1`)** | `4.97%` | `4.69%` (`1.1×`) | `7.02%` | `5WJ5` + `6E7Z`/`9EKS`/`7MGL` | Agonists (`ML-SA1`/`ML2-SA1`) & antagonist (`ML-SI3`) share `6` S5–S6 pocket residues; non-selective across anterior/posterior compartments, so local/targeted delivery required to spare IPE. |
| **`EDNRB` (`ETB`)** | `85.29%` | `7.44%` (>11×) | **`45.61%`** | `5XPR` (`bosentan`, 17 contacts) | Paracrine `Iris_Fibro` `ECE1` (`92.14%`)/`EDN3` (`26.69%`) -> `EDNRB` loop, **but `45.61%` vascular endothelial overlap**, unopposed ETA vasoconstriction risk for selective ETB blockers, and zero baseline depigmentation evidence keep it Tier-4 secondary. |
| **`MC1R` (Track B)** | `0.02%` (`4/17,811`) | `0.06%` | `0.00%` | `7F4H`, `7F4I`, **`9K3P`** (`unliganded Gs`) | `9K3P` constitutive active state (`1.329 Å` RMSD to `7F4H`) proves neutral antagonists are insufficient (inverse agonism like ASIP `1Y7J` required); Track B peptides (`800–1207 Da`, `TPSA 247–388 Å²`) fail blood-aqueous barrier heuristics; snRNA-seq GPCR dropout caveat applies. |
| **Strict Anterior Markers (`30` genes)** | `30.5–93.7%` | `<= 10%` | `<= 15%` | `0` PDBs for `OCA2`/`SLC45A2`/`GPRC5B` | Unbiased 59,413-gene screen nominates `PAX3` (`93.7%`), `LZTS1` (`74.0%`), `ABCC11` (`62.2%`), `CDH1` (`49.0%`), `IRF4` (`31.5%`), `GPRC5B` (`38.9%`), avoiding `EDNRB`'s vascular overlap and `SOX10`'s `57.03%` Schwann overlap. |

### 4.2 `HERC2` Intron 86 (`rs12913832`) Editing & CRISPRi Findings

Audit of GRCh38 `chr15:28120472` (`...TCATTTGAGCATTAA[A/G]TGTCAAGTTCTGCAC...`, [`HERC2_EDITING_REPORT.md`](../../analysis/herc2-editing-audit-2026-12-06/HERC2_EDITING_REPORT.md)):
- **`0` canonical `SpCas9-NGG` base-editing PAMs** exist for either `A->G` ABE (`0/5`) or `G->A` CBE reversal (`0/5`).
- **`3'-end AAA` homopolymer bystander trap:** Placing `rs12913832` at the 3'-end of `T-A-A-[A]-T` causes bystander `A` edits in the sole `SpG-NGN` ABE guide (`CGC`, `pos 6`: `0/1` clean in `ABE8e` and `ABE8e-Y149V`). Bystander-clean ABE (`CTA` `pos 4`, `GCT` `pos 5`) and CBE (`ACT`, `AAC`, `AAA`) windows exist only with near-PAMless `SpRY-NYN`/`NRN` variants (elevating genome-wide off-target risk).
- **Reversible `dCas9-KRAB` CRISPRi contrast:** `9` canonical `SpCas9-NGG` guides (`8` allele-invariant) tile `±60 bp` with `45–60%` GC and `0` poly-T terminators—still limited by unknown epigenetic silencing durability in post-mitotic stromal melanocytes, posterior `HERC2`/`OCA2` co-expression (`60.62%` in `Iris_PPE`), and intracameral delivery.

---

## 5. Candidate Facility Shortlist Summary (`research/core-facility-shortlist.md`)

All six surveyed US academic mass-spectrometry cores are uncontacted (`0` quotes sent); public capability flags follow strict `CONFIRMED` (explicitly stated on public page) vs. `VERIFY` (plausible/unconfirmed) rules:

| # | Facility | 1. Melanocyte Culture & 3D Skin | 2. Stable-Isotope Tracing | 3. LC-MS/MS Small-Mol & Metabolomics | 4. External Non-Academic Acceptance | Key Differentiator / Caveat |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | **Weill Cornell Medicine** (Proteomics & Metabolomics Core) | **VERIFY** | **CONFIRMED** | **CONFIRMED** | **CONFIRMED** | Institutional Zippin-lab precedent for heavy-tyrosine melanin LC-MS/MS (Chen et al., 2021); check individual-sponsor contract terms. |
| 2 | **Albert Einstein College of Medicine** (SIMC) | **VERIFY** | **CONFIRMED** | **CONFIRMED** | **CONFIRMED** | Published outside pricing; external users retain FFS result ownership. |
| 3 | **Whitehead Institute / MIT** (Metabolomics Core) | **VERIFY** | **CONFIRMED** | **CONFIRMED** | **CONFIRMED** | Extensive isotope-tracing experience; external capacity is limited (direct inquiry required). |
| 4 | **Salk Institute** (MASS Core) | **VERIFY** | **CONFIRMED** | **CONFIRMED** | **CONFIRMED** | Published external non-profit & for-profit (~2.4×) rates; Director meeting required. |
| 5 | **University of Iowa** (Metabolomics Core) | **VERIFY** | **CONFIRMED** | **CONFIRMED** | **CONFIRMED** | Explicitly traces `13C`/`15N`/`2H`/`18O`; expects frozen investigator-submitted samples. |
| 6 | **Univ. of Miami / Bascom Palmer Eye Inst.** (MS Core) | **VERIFY** | **VERIFY** | **CONFIRMED** | **CONFIRMED** | Ophthalmic institute proximity (separate Ocular Oncology Lab); outside charges match internal UM rates. |

**Hardest operational gap:** None of the six MS cores advertises in-house human melanocyte culture or 3D pigmented skin equivalents (`VERIFY` across all 6). Execution requires either pairing an analytical MS core with a skin/melanocyte culture partner or engaging an integrated skin-biology CRO that subcontracts heavy-tyrosine LC-MS/MS. Separately, under Gate G5 ([`research/iris-cell-sourcing-note.md`](../iris-cell-sourcing-note.md)), **zero commercial vendors sell human anterior iris stromal melanocytes** (vendors sell posterior `HIPEpiC`, fibroblasts, or skin melanocytes).

---

## 6. Frontier vs. Established Claim Boundaries

Per [`docs/FRONTIER_VS_ESTABLISHED.md`](../../docs/FRONTIER_VS_ESTABLISHED.md):
- **Software & Computational Verification Established:** `verify_artifacts.py` (`120/120` pinned historical artifacts), `verify_wave_receipts.py` (cryptographic SHA-256 verification across additive `2026-12-06` runs and byte-deterministic `docs/iris-research-explorer.html`), `evaluate_gates.py` fail-closed schema-1.1 checks (`G1–G3` and `G0b` synthetic fixtures), `36/36` exact `GSE199013` anchor count matches, and ODE mass-conservation (`< 1e-14` relative error).
- **Experimentally Unestablished (Frontier):** Zero wet-lab measurements, zero human ocular S9 esterase rates, zero equilibrium-dialysis melanin `f_u` values, zero paired `KT-939`/`Thiamidol` or `Ampyrone`/`TPC2` washout datasets, zero calibrated human iris reflectance spectra (`G3` unevaluated pending paywalled/donor spectra), zero commercial human iris stromal melanocyte lines (`G5` Option A vs. B pending), and zero clinical efficacy, ocular safety, or dosing claims.

---

## 7. External Research, Dataset & Open-Source Software Credits

- **External Literature:** Hou et al., 2025 ([PMC12569736](https://pmc.ncbi.nlm.nih.gov/articles/PMC12569736/)); Mann et al., 2018 ([PMID 29427586](https://pubmed.ncbi.nlm.nih.gov/29427586/)); Dolinska et al., 2026 ([DOI 10.1172/jci.insight.202947](https://doi.org/10.1172/jci.insight.202947)); Gerndt et al., 2020 ([PMID 32167471](https://pubmed.ncbi.nlm.nih.gov/32167471/)); Netcharoensirisuk et al., 2021 ([PMID 33875769](https://pubmed.ncbi.nlm.nih.gov/33875769/)); Mujahid et al., 2017 ([PMC5549921](https://pmc.ncbi.nlm.nih.gov/articles/PMC5549921/)); Chen et al., 2021 ([PMID 33549605](https://pubmed.ncbi.nlm.nih.gov/33549605/)); Ambrosio et al., 2016 ([PMID 27140606](https://pubmed.ncbi.nlm.nih.gov/27140606/)); Hammid et al., 2022 ([PMID 36195336](https://pubmed.ncbi.nlm.nih.gov/36195336/)); Li et al., 2025 ([PMID 40896888](https://pubmed.ncbi.nlm.nih.gov/40896888/)); Sharif & Crider, 2011 ([PMID 21501081](https://pubmed.ncbi.nlm.nih.gov/21501081/)); Resch et al., 2009 ([PMID 18719081](https://pubmed.ncbi.nlm.nih.gov/18719081/)); Sturm et al., 2008 ([PMID 18252222](https://pubmed.ncbi.nlm.nih.gov/18252222/)); Visser et al., 2012 ([PMID 22234890](https://pubmed.ncbi.nlm.nih.gov/22234890/)); Patel et al., 2010 ([PMID 20831872](https://pubmed.ncbi.nlm.nih.gov/20831872/)); Sharma, Wu & Dalal, 2005 (CIEDE2000).
- **Public Datasets:** `GSE199013` / CZI CellxGene adult human iris snRNA-seq atlas (`57,422` nuclei, `6` overlapping donor/pooled labels); RCSB PDB (`5M8Q`, `9EY5`, `9EY7`, `7RK7`, `6NQ0`–`6NQ2`, `8OUO`, `5WJ5`, `6E7Z`, `7MGL`, `9EKS`, `7F4H`, `7F4I`, `9K3P`, `1Y7J`, `1Y7K`, `5XPR`, `1T46`); AlphaFold DB (`AF-P14679-F1`, `AF-P42127-F1`); Ensembl GRCh38 (`chr15:28120372..28120572`); Sarna & Swartz (1988) melanin extinction coefficients (NPSG/OMLC); CIE 1931 2° & D65 tables (`CC BY-SA 4.0`).
- **Open-Source Software:** `Python 3.12`, `RDKit`, `SciPy`, `NumPy`, `AnnData`, `Matplotlib`.
