# Evidence-gap and gate matrix

*Created: 2026-11-28. Project: iris-color-without-contacts.*

*AI-assisted planning document. This is a personal hobby and learning project; it is not a treatment program. No entry authorizes facility contact, spending, design adoption, gate passage, or any clinical/ocular claim. Every owner decision below remains **PENDING**.*

---

## Purpose and sources

This matrix maps the named candidate/evidence gaps to the feasibility gates and milestones already defined in the repository. It adds no new measurements, vendor claims, or thresholds.

Facts were cross-checked against:

- [`research/milestone-budget-ledger.md`](milestone-budget-ledger.md) — milestone status, budget envelope, empty quote-and-spend log, pending owner actions.
- [`research/rfq-reduced-matrix-option.md`](rfq-reduced-matrix-option.md) — paired synthetic full/reduced/minimal results, mandatory readouts, and the no-isotope identifiability warning.
- [`research/feasibility-verdict-v2.md`](feasibility-verdict-v2.md) — predeclared, owner-unconfirmed G1/G2/G3/G4/G5 thresholds and the five-branch re-ranking skeleton.
- [`docs/FRONTIER_VS_ESTABLISHED.md`](../docs/FRONTIER_VS_ESTABLISHED.md) — what the archived software/archive checks do and do not establish.

Gate and milestone definitions come from [`research/expansion-plan.md`](expansion-plan.md). The request names G1, G2, G4, and G5; optics calibration is **G3** in that plan, so it is mapped to G3 rather than forced into an unrelated gate. All six rows also feed the integrated verdict, **G7/M6**.

**Evidence-class rule (from verdict v2):** `measured` > `registered` > `none`. The paired November 15 run is a synthetic software simulation, not `measured` biological data. Registered rows and modeled optics remain below measured project data until actual measurements exist.

---

## Matrix

| # | Named candidate / evidence gap | Gate(s) | Milestone(s) | What exists now (cited) | Missing evidence | Owner decision |
| ---: | --- | --- | --- | --- | --- | --- |
| 1 | **KT-939 / thiamidol paired exposure and withdrawal** | **G1** (primary comparison); also G2 for old/new tracking and G5 for an iris-cell bridge | **M1, M2, M6** | Same-study IC50 ratios are 4.71 (MNT-1 lysate activity) and 3.61 (six-day accumulated pigment/protein), but only KT-939 was followed after withdrawal, so comparative recovery is unresolved ([`analysis/kt939-thiamidol-comparison.md`](../analysis/kt939-thiamidol-comparison.md)). Proposed G1 thresholds are a <50% half-time difference and >=80% day-14 synthesis-flux recovery ([`feasibility-verdict-v2.md`](feasibility-verdict-v2.md)). The November 15 full/reduced/minimal run is synthetic, uses generic non-calibrated arms, and selects no design ([`rfq-reduced-matrix-option.md`](rfq-reduced-matrix-option.md)). A 2026 re-measurement of five shared MST melanin-binding comparators is now pinned and quantified; it sharpens binding-context deltas but supplies no withdrawal data ([`analysis/mst-cross-source-run-2026-12-11/REPORT.md`](../analysis/mst-cross-source-run-2026-12-11/REPORT.md)). | Paired exposure-and-withdrawal data for both compounds in one human pigment-cell system, with free-compound-corrected synthesis-flux fits from at least three independent lines/donors and the scaffold-retention outcome ([`expansion-plan.md`](expansion-plan.md) G1; [`milestone-budget-ledger.md`](milestone-budget-ledger.md) M2). | **PENDING:** confirm thresholds; authorize any Phase-1/2 quote, contract, contact, or spend. None has occurred. |
| 2 | **Ampyrone washout absence and enzyme-product identity** | **G4** (production-up on/off cycle); G5 for iris translation | **M3, M6** | The 2026 ampyrone study reports human TYR, melanocyte-line, and 3D-epidermis effects, with 3D darkening roughly half the positive control, but no washout, withdrawal, or recovery experiment anywhere ([`mechanism-shortlist.md`](mechanism-shortlist.md); [`feasibility-verdict-v2.md`](feasibility-verdict-v2.md)). A separate analytical study shows 4-aminoantipyrine can form a colored product with a TYR-generated catechol quinone; the same reaction/interference under the human-cell conditions is unresolved ([`analysis/ampyrone-readout-review.md`](../analysis/ampyrone-readout-review.md)). Production-up candidates are deferred in the reduced-matrix option ([`rfq-reduced-matrix-option.md`](rfq-reduced-matrix-option.md)). | At least one measured production-up on/off cycle (ampyrone or the SIK comparator) in human cells or 3D tissue with free-compound accounting ([`milestone-budget-ledger.md`](milestone-budget-ledger.md) M3), plus a product-specific human-cell readout and direct enzyme product identity ([`analysis/ampyrone-readout-review.md`](../analysis/ampyrone-readout-review.md)). | **PENDING:** decide whether/when to stage the production-up arm; no contact or spend authorized. |
| 3 | **TPC2/OCA2 retention motivation versus calculated properties** | **G1, G4, G5** (verdict v2 also lists G3 and G7 for this branch) | **M1, M5, M6** | The OCA2–TPC2 branch is ranked 2 and has bidirectional small-molecule, human-cell, and ocular-phenotype motivation, but no washout data and no adult-iris pharmacology ([`feasibility-verdict-v2.md`](feasibility-verdict-v2.md); [`mechanism-shortlist.md`](mechanism-shortlist.md)). TPC2-A1-P, MT-8, and UM-9 are named candidates with concentration ladders set from registered active ranges ([`research/core-facility-quote-request.md`](core-facility-quote-request.md)); the ledger records the TPC2-A1-P ladder at M0 ([`milestone-budget-ledger.md`](milestone-budget-ledger.md)). Structural differences motivate measuring retention; calculated properties do not establish it ([`README.md`](../README.md)), and the seven-compound calculated-descriptor table does not include the TPC2 modulators ([`analysis/workbench-comparison-2026-10-17/compounds.csv`](../analysis/workbench-comparison-2026-10-17/compounds.csv)). | Adult iris-cell pharmacology, measured free exposure/retention, and a paired washout cycle for the named TPC2 modulators; calculated descriptors alone cannot close this gap ([`analysis/kt939-thiamidol-comparison.md`](../analysis/kt939-thiamidol-comparison.md)). | **PENDING:** G5 Option A/B; whether/when to stage TPC2 arms. No contact or spend authorized. |
| 4 | **Stored-pigment old/new tracking** | **G2** (also required by G1) | **M1, M2, M6** | Isotope `old_fraction` is mandatory in every candidate design; no-isotope fits are diagnostic negative controls only and make `m_old0`/`m_new0` non-identifiable, with about 199x/231x CI inflation in the earlier single-arm heuristic ([`rfq-reduced-matrix-option.md`](rfq-reduced-matrix-option.md)). The November 15 synthetic run retains total melanin, `old_fraction`, and free compound in full/reduced/minimal and labels no-isotope controls as identifiability diagnostics, not assay LOD ([`analysis/README.md`](../analysis/README.md)). The proposed old-pigment detection threshold is <=10% of total melanin signal, with a declared pulse-chase fallback ([`feasibility-verdict-v2.md`](feasibility-verdict-v2.md); [`expansion-plan.md`](expansion-plan.md) G2). | Heavy/light melanin isotope-ratio separation demonstrated in pigmented human melanocytes, with stated detection limits ([`expansion-plan.md`](expansion-plan.md) G2), before the <=10% threshold can be evaluated. | **PENDING:** validate/confirm the isotope gate and its detection-limit criterion. No spend or contact authorized. |
| 5 | **Iris-cell sourcing (G5)** | **G5** | **M5, M6** | The literature-first sweep registered seven primary studies and found no commercial iris stromal melanocyte line; Option A (registered evidence) versus Option B (academic/eye-bank isolation) is pending owner decision ([`milestone-budget-ledger.md`](milestone-budget-ledger.md) M5; [`research/iris-cell-sourcing-note.md`](iris-cell-sourcing-note.md)). Current cell results are melanoma- or skin-derived; the fixed atlas panel covers 57,422 nuclei, with TYR detected in 93.3%/76.4% and OCA2 in 54.7%/87.4% of the labeled melanocyte/posterior pigment epithelial nuclei ([`mechanism-shortlist.md`](mechanism-shortlist.md)). | A recorded G5 decision: registered native iris-melanocyte evidence, or a sourced iris-derived line with a declared OCA2/TPC2/TYR atlas extension and QC ([`expansion-plan.md`](expansion-plan.md) G5; [`feasibility-verdict-v2.md`](feasibility-verdict-v2.md) >=67% pass-rate proposal). | **PENDING:** choose Option A or B. No eye-bank/facility contact and no spend authorized. |
| 6 | **Optics calibration** | **G3** (not in the G1/G2/G4/G5 set; defined as the optics gate) | **M4, M6** | Optics v1 and the measured-melanin variants are implemented, but the calibration gate is unevaluated pending accessible published iris spectra; the proposed tolerance is DeltaE*ab <=5.0 ([`analysis/README.md`](../analysis/README.md); [`feasibility-verdict-v2.md`](feasibility-verdict-v2.md)). Hue-window results remain hypothetical spectral calculations, not measured iris color ([`analysis/README.md`](../analysis/README.md)). | Published calibration spectra (and donor-eye measurements only if tissue access is secured), with stated residuals and uncertainty ([`expansion-plan.md`](expansion-plan.md) G3; [`milestone-budget-ledger.md`](milestone-budget-ledger.md) M4). | **PENDING:** data-access route and any optional donor-eye work. No spend or contact authorized. |

---

### Binding-comparator note (2026-12-11)

The 2026 Vanhanen et al. MST melanin-binding re-measurement of five Hellinen 2020 comparators is now pinned (CC BY 4.0, DOI `10.1016/j.ijpharm.2026.126964`) and quantified in the [cross-source benchmark](../analysis/mst-cross-source-run-2026-12-11/REPORT.md). It adds numeric method-delta context only: source classes still agree 5/5 after a transparent extreme→high mapping, but that agreement is largely a literature/transcription check because the 2026 `Previous classification` column repeats prior-literature labels (4/5 cite Hellinen 2020 via refs 1,2), Kd ratios span 0.35–10.7, the bootstrap interval is wide, and the panels share method lineage (n=5). No gate status or threshold changes, and no affinity or iris prediction is claimed.

---

## Gate-to-milestone crosswalk

| Gate | Milestone that carries it | Matrix rows | Status language |
| --- | --- | --- | --- |
| **G1** Comparative recovery resolved | **M1** gate documentation/protocol/contract decision; **M2** primary comparison landed; **M6** integrated verdict | 1, 3, 4 | Not started; proposed thresholds unconfirmed; no contract. |
| **G2** Old-pigment tracking validated | **M1** gate documentation; **M2** scaffold-retention outcome needs old/new tracking; **M6** verdict | 1, 4 | Not started; isotope readout mandatory in design and simulation only. |
| **G4** Production-up on/off cycle measured | **M1** gate documentation; **M3** production-up cycle; **M6** verdict | 2, 3 | Not started; ampyrone has no washout data. |
| **G5** Human iris-cell foundation | **M5** sourcing/registration decision; **M6** verdict | 1, 2, 3, 5 | Literature sweep recorded; owner Option A/B decision pending. |
| **G3** Appearance relation quantified | **M4** optics calibration; **M6** verdict | 6 | Model exists; calibration gate unevaluated. |
| **G7** Integrated verdict | **M6** integrated verdict v2 | All | Thresholds pre-proposed; owner confirmation pending; no verdict. |

Milestone status is "Not started" for M1–M6 in the ledger except for recorded agent-side groundwork and the M5 literature sweep; M0 remains in progress with owner actions pending ([`milestone-budget-ledger.md`](milestone-budget-ledger.md)).

---

## Owner decision register (all PENDING)

| Decision | Current state | What is explicitly not authorized |
| --- | --- | --- |
| Confirm or revise the proposed G1/G2/G3/G4/G5 thresholds in verdict v2 | **PENDING** — all thresholds are marked "PROPOSED (owner to confirm)" | No threshold is a go/no-go criterion or formal equivalence claim. |
| Authorize any facility quote, contract, contact, or spend | **PENDING** — quote-and-spend log is empty; M0 quote requests are "NOT yet sent" | No facility contact, no spending, no committed budget. |
| Adopt full, reduced, or minimal G1 design | **PENDING** — the paired run selects no preferred design; reduced-matrix language is historical/provenance after the November 15 update | No design adoption, no cost claim, no staging decision. |
| Choose G5 Option A (registered evidence) or Option B (academic/eye-bank isolation) | **PENDING** | No eye-bank or academic contact; no sourcing spend. |
| Choose the optics calibration/data-access route (and optional donor-eye work) | **PENDING** — calibration gate unevaluated | No tissue request, contact, or spend. |
| Record any M6 go/no-go decision | **PENDING** — no verdicts recorded | No gate passage, program go/no-go, or clinical/ocular conclusion. |

---

## Reporting invariants carried through

- The isotope old/new `old_fraction` readout is **mandatory in every candidate design**. No-isotope fits are diagnostic negative controls only and never authorize dropping it.
- Counts are **descriptive per scenario and per exact system/design**; correlated, nested, and common-random-number records are not independent observations. No Wilson intervals, pooled-scenario aggregates, significance tests, probabilities, independent-replication claims, or preferred-design claims.
- The synthetic November 15 results and all software checks establish file identity and tested behavior, not biological or clinical validity ([`docs/FRONTIER_VS_ESTABLISHED.md`](../docs/FRONTIER_VS_ESTABLISHED.md)).
- This matrix records evidence gaps and pending decisions only. It does not contact facilities, authorize spend, adopt a design, pass a gate, or make any treatment/clinical claim.

---

## Document control

| Date | Change | Author |
| --- | --- | --- |
| 2026-11-28 | Matrix created from the named candidate gaps, gate/milestone definitions, and the four cross-check documents; all owner decisions left pending | AI-assisted, owner review pending |
