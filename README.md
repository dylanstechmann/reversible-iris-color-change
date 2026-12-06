# Reversible cosmetic iris color change

> **Repository name:** `reversible-iris-color-change` (renamed 2026-12-06 from `iris-color-without-contacts`; GitHub redirects the old URL). Versioned schema IDs, campaign IDs and `repo` fields in saved receipts and cross-repository contracts intentionally keep the legacy slug `iris-color-without-contacts`, because pinned records and `regen-workbench` checks match on it.

A theoretical research project about reversible cosmetic iris-color change without contacts or surgery. The lead question is whether sustained, reversible modulation of melanin production could gradually lighten an iris over months or years, and permit repigmentation after stopping. This is a personal hobby and learning project with AI-assisted synthesis.

The earlier bidirectional goal remains: **blue → dark brown → the same person's original blue**. Lightening a naturally brown iris and reversing a drug-induced darkening are related questions with potentially different kinetics.

## Melanin-inhibition theory sweep (2026-12-06)

An AI-run `regen-workbench` Research Desk sweep (47 jobs: literature searches across PubMed/Europe PMC/OpenAlex, PubChem lookups, analog enumeration, and RDKit descriptor comparisons) evaluated chemical-structure hypotheses across **iris-local** and **systemic ("opposite of melanotan")** melanin-inhibition routes. All structure proposals and rankings are **AI-generated hypotheses, not owner-reviewed or scientifically validated**:

- **Iris-local routes (Track A):** Reversible human-tyrosinase (TYR) inhibition remains the strongest local lead, extended to phenol-masked ester prodrugs of resorcinyl-thiazoles (thiamidol/KT-939 class) as eyedrop hypotheses and anterior-chamber sustained-release or TYR/OCA2 oligonucleotide depots. Oral/topical melanin-affinity designs (e.g., cationic-amine TYR probes) face a direct reversibility and phototoxicity trade-off from slow release. Permanent `TYR`/`OCA2` knockouts conflict with reversibility; reversible knockdown (antisense/siRNA or transient CRISPRi) fits better than an effectively permanent, genotype-dependent `HERC2` `rs12913832` base edit. An iris-selective subcutaneous peptide ranks lowest due to blood-aqueous barrier limits (computed MW 800–1250 Da, TPSA 247–391 Å²).
- **Systemic "opposite of melanotan" (Track B):** Replacing D-Phe with D-Nal(2')/D-Phe(pI) yields MC1R-selective antagonist tetrapeptides (`LTT1-44`, Ericson et al., 2023) alongside an MC4R hyperphagia liability if selectivity is lost. Follow-up adult-iris snRNA-seq reanalysis of GSE199013 ([IRIS_SIGNALING_REPORT.md](analysis/iris-signaling-extension-run-2026-12-06/IRIS_SIGNALING_REPORT.md), 57,422 nuclei) detected `MC1R` in only **0.02% (4/17,811)** of anterior stromal `Uveal_Melanocyte` nuclei (matching background, subject to snRNA-seq GPCR dropout), whereas `EDNRB` reached **85.29%** vs **7.44%** in posterior `Iris_PPE` (>11× anterior enrichment, with `45.61%` vascular endothelial detection) and `PTGFR` was ~9× enriched in `Iris_Fibro` (`10.37%` vs `1.20%`). Separately, the experimental RCSB/RDKit follow-up ([CHEMISTRY_FOLLOWUP_REPORT.md](analysis/melanin-chemistry-followup-2026-12-06/CHEMISTRY_FOLLOWUP_REPORT.md)) confirms `7F4I` (SHU9119–MC1R–Gs active state) and `9K3P` (constitutive unliganded MC1R–Gs, implying inverse-agonism requirements), re-verifies zero experimental catalytic structures for human `TYR`/`OCA2`, and shows all Track A probes sit outside the 11-drug measured MST melanin-binding domain (max Morgan Tanimoto `0.119–0.231`).

Full write-up, follow-up analyses, descriptors, and provenance: [THEORY_REPORT.md](research/melanin-inhibition-theory-2026-12-06/THEORY_REPORT.md) · [IRIS_SIGNALING_REPORT.md](analysis/iris-signaling-extension-run-2026-12-06/IRIS_SIGNALING_REPORT.md) · [CHEMISTRY_FOLLOWUP_REPORT.md](analysis/melanin-chemistry-followup-2026-12-06/CHEMISTRY_FOLLOWUP_REPORT.md) · [candidates.csv](research/melanin-inhibition-theory-2026-12-06/candidates.csv) · [desk-run-index.json](research/melanin-inhibition-theory-2026-12-06/desk-run-index.json).

## Latest completed exploration

In the [AI-run paired G1 washout simulation](analysis/washout-paired-design-simulation-run-2026-11-15/MODEL_REPORT.md), the full design produced estimates on both sides of the proposed cutoff when the true synthetic half-time ratio was 1.50. Four of nine fitted pairs fell below 1.50. The fits share modeled system effects, so the count describes this synthetic scenario only.

The artifact verifier checks the two outputs, frozen assumptions and four runtime sources. From the repository root, use the saved run or a fresh version 2 run.

```bash
python3 analysis/verify_artifacts.py --paired-washout analysis/washout-paired-design-simulation-run-2026-11-15 --compare-nested --ratio-cutoff 1.497
```

The comparison matches records by synthetic system and replicate within each scenario. At the 1.50 boundary, each smaller design retained four full-design pairs. Two of the retained pairs stayed below the cutoff and two stayed at or above it in all three fits. The other five full-design fits were outside that matched comparison. Across the four scenarios, the median absolute ratio change from full to minimal ranged from 0.0078 to 0.0109 on the retained pairs. These descriptive results use one saved set of shared synthetic observations.

The ratio-only sensitivity compares the saved fits at the proposed cutoff and 0.01 on either side. It also reports the exact cutoff range for each disagreement. Because the comparison is strict (`ratio < cutoff`), the lower edge is excluded and the upper edge is included. In the synthetic 1.50 scenario, the example cutoff of 1.497 splits the full and minimal fits for one pair. Its full-design estimate is about 1.49506 and its minimal-design estimate about 1.49951. `--ratio-cutoff` can be repeated to inspect other illustrative cutoffs using the same fitted data.

The `three_design_ratio_agreement` section compares full, reduced and minimal
fits on one common denominator per scenario. For each cutoff it counts pairs
with all three ratios below it, all three at or above it, or disagreement.
`pairs_in_any_design` counts distinct system/replicate pairs observed at least
once. For each design, `coverage_by_design` counts pairs observed and absent
among that total. Its `observed_outside_match` counts pairs present in this
design and missing from at least one other design. Matched pairs with an
unevaluable fit are counted separately. The counts describe the stored
synthetic fits and use the strict `ratio < cutoff` comparison.
Each entry in `excluded_from_ratio_agreement` names one omitted synthetic pair
and lists which designs lack the record and which have an unevaluable fit.
A pair can have both reasons across different designs.

Add `--scenario-summary` alongside `--compare-nested` to report observed and
shared evaluable pair counts per scenario and per exact system identity. The
scenario `by_system` counts reconcile to scenario totals. Nested comparisons
also provide `by_system` matched/baseline-only and evaluable paired-ratio
counts, condition transitions, and strict-cutoff below/disagreement counts
using the same decision logic. In every archived scenario, MNT-1 and
synthetic_donor_1 each have 3/2/2 full/reduced/minimal observed pairs and two
shared evaluable pairs; synthetic_donor_2 has 3/0/0 and no shared pairs. The
single full-to-minimal disagreement at cutoff 1.497 in the ratio-1.50 scenario
is MNT-1 replicate 0, consistent with its reported pair window. Absence and
unevaluable fits remain separate. These descriptive counts reuse nested,
correlated, common-random-number observations; they are not independent
replication, pooled-scenario inference, or evidence for a preferred design.
The isotope old/new `old_fraction` readout remains mandatory.

Omit `--compare-nested` for the receipt check alone. Use `--assumptions PATH` if the run used a different input file.

### Synthetic strata reporting audit and Research Desk receipt export

Two stdlib-only scripts extend read-only reporting checks without modifying the pinned evidence-gap matrix or archived paired-washout run:

```bash
python3 -B analysis/audit_strata_reporting.py
python3 -B analysis/export_desk_receipt.py
```

- `analysis/audit_strata_reporting.py` validates `analysis/strata-reporting-fixture.json` (`iris-strata-reporting-fixture/1`, synthetic only) across three scenarios covering `evaluable`, `unevaluable` (with explicit `exclusion_reason`, including exploratory upper-end 105 uM TPC2-A1-P solubility/cytotoxicity gate trips), and `missing` (uncollected, never coerced to zero) strata. It fails closed if the mandatory `old_fraction` isotope readout is absent, an unknown status appears, an `unevaluable` record omits `exclusion_reason`, or pooled-scenario / Wilson-interval statistics are injected or requested, emitting `iris-strata-reporting-audit/1` with descriptive per-scenario counts only.
- `analysis/export_desk_receipt.py` combines the read-only paired-washout verification (`analysis/verify_artifacts.py`), the strata-reporting audit, and the exact SHA-256 pin of `research/evidence-gap-matrix.md` to emit a deterministic provenance receipt (`iris-color-without-contacts/desk-receipt/1` by default for pinned-receipt compatibility, or `--schema-version 2` for canonical `reversible-iris-color-change/desk-receipt/2` with `legacy_project_id`) for Research Desk (`regen-workbench`) and inert barcode/evidence logistics (`humanoid-robotics`), with `human_intervention_authorized: false`, `owner_wet_lab_gates_pending: true`, and `scientific_review: "not_established_by_this_tool"`. The receipt's strata summary now carries the evaluable/unevaluable/missing distinction as separate per-status counts and entry lists (`status_carriage`), so a missing stratum is never conflated with an unevaluable one or with zero, and an unevaluable entry keeps its exclusion reason and mandatory `old_fraction` flag.
- `analysis/settlement_contribution.py` builds a read-only ocular-evidence boundary summary (`iris-color-without-contacts/ocular-evidence-boundary-summary/1`) over the verified paired-washout, strata-audit, coverage-audit, and gap-matrix pins and emits the synthetic [`examples/settlement-001/contribution.json`](examples/settlement-001/contribution.json) (`settlement-contribution/1`, zone `medical-research`). All nine physical settlement resources stay honestly `not_assessed` (`null`, never imputed), `BG-001..015` stay UNRESOLVED, and `sustainability` stays `not_assessed`; see [Settlement-001 contribution notes](docs/settlement-001.md).
- `analysis/settlement_multisite.py` reuses `build_ocular_evidence_boundary_summary()` read-only (plus the pinned Sarna & Swartz 1988 melanin extinction spectra) to emit the 7-site synthetic [`examples/settlement-002/contribution.json`](examples/settlement-002/contribution.json) (`settlement-contribution/2`, `evidence_or_dimensionless_only` with all nine resources `not_assessed` across all seven sites) and Research Desk handoff packet [`examples/settlement-002/desk-handoff.json`](examples/settlement-002/desk-handoff.json) (`settlement-desk-handoff/1`, `scientific_review: "unrecorded_in_catalog"`, `confirmatory_claim_allowed: false`); see [Settlement-002 multi-site contribution notes](docs/settlement-002.md).
- `analysis/settlement_operations_contribution.py` (`emit-settlement-003`) uses the vendored `analysis/settlement_operations.py` validator and read-only ocular-evidence pins to emit [`examples/settlement-003/operations-contribution.json`](examples/settlement-003/operations-contribution.json) (`operations-contribution/1`, zone `medical-research`, 3 synthetic `data_review_evidence` tasks across the 6 crewed research sites, empty `capabilities` and `longevity_links` with an explicit non-clinical / no-aging-hallmark `longevity_note`); see [Settlement-003 operations contribution notes](docs/settlement-003.md).
- `analysis/settlement_004_contribution.py` (`emit-settlement-004`) uses the vendored `analysis/settlement_004_contract.py` validator and read-only ocular-evidence pins to emit [`examples/settlement-004/operations-contribution.json`](examples/settlement-004/operations-contribution.json) (`operations-contribution/2`, zone `medical-research`, the same 3 non-clinical `data_review_evidence` tasks across the 6 enclosed habitats plus `deep-space-ship` for offline archive/washout verification, empty `capabilities` and `longevity_links` with an explicit no-aging-hallmark `longevity_note`, cross-linking `regen-benchmark-kit` grouped-split audit discipline and `regen-workbench` evidence desk); see [Settlement-004 operations contribution notes](docs/settlement-004.md).
- `analysis/settlement_005_contribution.py` (`emit-settlement-005`) uses the vendored `analysis/settlement_005_contract.py` validator and read-only ocular-evidence, Sarna & Swartz (1988) melanin-spectra, and CIE 1931 colorimetry pins to emit [`examples/settlement-005/operations-contribution.json`](examples/settlement-005/operations-contribution.json) (`operations-contribution/3`, zone `medical-research`, 4 non-clinical `data_review_evidence` tasks including internalized `measured-melanin-optics-and-gate-qc` across the 6 enclosed habitats plus `deep-space-ship`, empty `capabilities` and `longevity_links` with an explicit zero-aging-hallmark `longevity_note`, dropping retired `regen-benchmark-kit` and linking active counterparties `base-editing-evidence`, `geroscience-compound-atlas`, `habitat-resource-sandbox`, `humanoid-robotics`, and `regen-workbench`); see [Settlement-005 operations contribution notes](docs/settlement-005.md).
- `analysis/gate_readiness_summary.py` (`emit` / `check`) and `analysis/settlement_006_contribution.py` (`emit-settlement-006` / `check`) use the vendored `analysis/settlement_006_contract.py` validator to emit the read-only `G1..G5, G7` / `M0..M6` gate-readiness summary [`examples/settlement-006/gate-readiness-summary.json`](examples/settlement-006/gate-readiness-summary.json) (`not_started`, `owner_thresholds_confirmed: false`, `$0` committed spend, `0` quotes sent, 6 pinned research/optics/gate artifacts + 6 optical/washout reference pins, and link-only exploratory `in_silico_or_synthetic_only` virtual-cell triage hooks referencing `regen-workbench`'s `CellGemma`, `Arc State ST/SE`, `Tahoe-x1`, and `LUNA (EPFL MLBio)` under `G0..G7 not_met`) and [`examples/settlement-006/operations-contribution.json`](examples/settlement-006/operations-contribution.json) (`operations-contribution/4`, `longevity_links: []`, `longevity_hallmarks: []`, `human_intervention_authorized: false`, `confirmatory_claim_allowed: false`); see [Settlement-006 gate-readiness & operations contribution notes](docs/settlement-006.md).

The optics model melanin spectral shapes now use pinned measured Sarna & Swartz 1988 extinction coefficients (see [analysis/optics-v1-measured-melanin-run-2026-11-09/](analysis/optics-v1-measured-melanin-run-2026-11-09/) and [analysis/hue-window-measured-melanin-run-2026-11-09/](analysis/hue-window-measured-melanin-run-2026-11-09/)). The qualitative finding from the hue-window re-run is unchanged versus the earlier power-law assumption: orange and purple CIELAB windows remain unreachable over a dark pigment-epithelium back, and a strong translucent-red back return is still required.

The [KT-939 and thiamidol comparison](analysis/kt939-thiamidol-comparison.md) now extracts paired measurements from one study and checks the compounds' related structures. KT-939 has a lower reported IC50 in both the lysate and six-day cell-pigment assays. Its withdrawal study has no thiamidol arm, so comparative recovery remains unresolved. The comparison adds reproducible tables, a figure and source hashes. The earlier [withdrawal analysis](analysis/withdrawal-and-recovery.md) explains why pigment recovery alone cannot identify drug washout or old-pigment loss; the [mechanism shortlist](research/mechanism-shortlist.md) connects these findings to the reversible-color goal.

The November 9, 2026 mechanism-shortlist refresh swept all five prioritized branches for new or missed evidence, verified every added citation against publisher or PubMed records, and appended twenty rows to the [pigment evidence register](research/pigment-evidence-register.md). The sweep confirms the paired KT-939/thiamidol exposure-and-withdrawal study does not exist in the accessible literature, and elevates melanosomal pH (OCA2–TPC2) as the strongest alternative production controller after new digenic-genetics, small-molecule, human-cell, and ocular-phenotype evidence.

## Current research direction

Start with **pigment production, pigment persistence, and optics**. Build explicit hypotheses, calculate their consequences, and use targeted searches to check the assumptions that matter most. Slow change and maintenance over years are within scope.

The lead hypothesis is simple: reduce new melanin production while existing pigment undergoes net loss. That can lower the pigment inventory without replacing cells. It depends on loss continuing at a useful rate. A persistent pigment fraction, incomplete suppression, or a different optical response could limit the change.

The [reasoning and drug-modulation note](research/chronic-pharmacologic-modulation.md) contains:

- foundations, assumptions, and alternative mechanism combinations;
- hypothetical models for synthesis, pigment loss, persistent stores, and withdrawal;
- specific questions and search strings for each missing link;
- existing drug evidence as checks on those premises.

The models do not predict a seven-year biological renewal interval or a compulsory brown → green → blue sequence. Drug activity, color change, and recovery may follow different timescales.

## Next

Seek paired KT-939/thiamidol exposure and withdrawal observations in one human pigment-cell system, with free active compound, target activity and cell-population accounting. The November 9, 2026 sweep confirms no such study exists yet; new 2024–2026 analog work adds potency, not withdrawal data. Ampyrone still has no washout experiment anywhere, and its enzyme-product identity question stands, while SIK inhibitors and forskolin supply measured reversible production-up precedent in mice. The OCA2–TPC2 branch gained bidirectional small-molecule control and a human ocular phenotype, making TPC2 modulators named candidates for the same paired exposure/withdrawal design. Their structural difference motivates measuring retention; calculated properties do not establish it. Pair new synthesis with stored-pigment tracking before fitting recovery rates. The [identifiability calculation](analysis/withdrawal-and-recovery.md#which-added-observations-answer-which-question) explains which added observations are informative; the [analysis methods](analysis/README.md) document completed runs. A concrete proposed design for the paired series is drafted in the [paired exposure/withdrawal protocol](research/paired-exposure-withdrawal-protocol.md).

The primary cosmetic objective is repeatable living-eye appearance change with preserved function and recovery. A noninvasive color measure can track appearance; chemistry addresses pigment mechanisms. Archived records, cell models, donor-eye calibration, and automation are supporting options chosen for a defined question.

## Research map

- [Melanin-inhibition theory sweep (2026-12-06)](research/melanin-inhibition-theory-2026-12-06/THEORY_REPORT.md) — AI-run Research Desk hypotheses across local (eyedrop prodrugs, melanin-affinity oral/topical, intracameral depot, gene-level, SC peptide) and systemic ("anti-melanotan" MC1R antagonist) routes, with [GSE199013 16-gene signaling check](analysis/iris-signaling-extension-run-2026-12-06/IRIS_SIGNALING_REPORT.md), [RCSB/RDKit chemistry follow-up](analysis/melanin-chemistry-followup-2026-12-06/CHEMISTRY_FOLLOWUP_REPORT.md), [RDKit descriptors](research/melanin-inhibition-theory-2026-12-06/candidates.csv), and [run provenance](research/melanin-inhibition-theory-2026-12-06/desk-run-index.json); owner review pending.
- [Expansion plan](research/expansion-plan.md) — goals, phases, resources, budget ranges and milestones from evidence gaps to a bidirectional feasibility verdict.
- [Feasibility verdict v2 (skeleton)](research/feasibility-verdict-v2.md) — predeclared G7 re-ranking structure and go/no-go criteria; no verdicts recorded.
- [Milestone and budget ledger](research/milestone-budget-ledger.md) — living milestone tracker, quote-and-spend log, and go/no-go review record.
- [Evidence-gap and gate matrix](research/evidence-gap-matrix.md) — named candidate gaps mapped to gates G1–G5 and milestones M1–M6, with all owner decisions pending and no contact or spend authorized.
- [Mechanism shortlist](research/mechanism-shortlist.md) — current prioritization, completed computation and next discriminating questions.
- [Computational analysis](analysis/README.md) — reproducible models, human iris data checks and workbench runs.
- [Settlement-001 contribution notes](docs/settlement-001.md) — synthetic `medical-research` contribution (`examples/settlement-001/contribution.json`), non-clinical boundary summary, pinned SHA-256 digests, and reproducible CLI checks.
- [Settlement-002 multi-site contribution notes](docs/settlement-002.md) — synthetic 7-site ocular lighting/UV/radiation boundary contribution (`examples/settlement-002/contribution.json`, `settlement-contribution/2`) and Research Desk handoff packet (`examples/settlement-002/desk-handoff.json`, `settlement-desk-handoff/1`).
- [Settlement-003 operations contribution notes](docs/settlement-003.md) — synthetic `medical-research` weekly evidence-auditing contribution (`examples/settlement-003/operations-contribution.json`, `operations-contribution/1`) with vendored `settlement_operations.py` validator, empty `capabilities`/`longevity_links`, and honest non-clinical / no-aging-hallmark `longevity_note`.
- [Settlement-004 operations contribution notes](docs/settlement-004.md) — synthetic `medical-research` weekly evidence-auditing contribution (`examples/settlement-004/operations-contribution.json`, `operations-contribution/2`) extending the 3 non-clinical tasks to the 6 enclosed habitats plus `deep-space-ship` (offline archive/washout verification) with vendored `settlement_004_contract.py`, empty `capabilities`/`longevity_links`, honest no-aging-hallmark `longevity_note`, and `regen-benchmark-kit`/`regen-workbench` cross-links.
- [Settlement-005 operations contribution notes](docs/settlement-005.md) — synthetic `medical-research` weekly evidence-auditing contribution (`examples/settlement-005/operations-contribution.json`, `operations-contribution/3`) with vendored `settlement_005_contract.py`, internalized `measured-melanin-optics-and-gate-qc` (`S0_software_only`), empty `capabilities`/`longevity_links`, honest zero-aging-hallmark `longevity_note`, retired `regen-benchmark-kit` dropped, and active counterparty links (`base-editing-evidence`, `geroscience-compound-atlas`, `habitat-resource-sandbox`, `humanoid-robotics`, `regen-workbench`).
- [Settlement-006 gate-readiness & operations contribution notes](docs/settlement-006.md) — read-only `G1..G5, G7` / `M0..M6` gate-readiness summary (`examples/settlement-006/gate-readiness-summary.json`, `not_started`, `owner_thresholds_confirmed: false`, `$0` committed spend, `0` quotes sent, 6 pinned research/optics/gate artifacts, and link-only exploratory `in_silico_or_synthetic_only` virtual-cell triage hooks for `CellGemma`, `Arc State ST/SE`, `Tahoe-x1`, and `LUNA (EPFL MLBio)` via `regen-workbench` under `G0..G7 not_met`) and `operations-contribution/4` (`examples/settlement-006/operations-contribution.json`, `longevity_links: []`, `longevity_hallmarks: []`).
- [Settlement-007 virtual-cell dry-run fixtures & operations contribution notes](docs/settlement-007.md) — offline `in_silico_or_synthetic_only` GSE199013 melanocyte virtual-cell dry-run fixtures (`examples/settlement-007/virtual-cell-fixtures/manifest.json`) and `operations-contribution/5` (`examples/settlement-007/operations-contribution.json`).
- [Phase-1 gate evaluator input contract](analysis/README_gates_input_format.md) — strict software checks for units, compound/readout declarations, provenance and shared run metadata; only synthetic fixtures are included, with no facility result or feasibility verdict recorded.
- [Chronic drug modulation](research/chronic-pharmacologic-modulation.md) — lead track: foundations, hypothetical combinations, sensitivity models, and targeted questions.
- [Bidirectional iris reversibility](research/bidirectional-reversibility.md) — blue-to-brown-to-baseline goal and evidence requirements.
- [Paired exposure/withdrawal protocol](research/paired-exposure-withdrawal-protocol.md) — proposed discriminating cell study across the named candidates.
- [Optics-model specification](research/optics-model-specification.md) — inventory→appearance model architecture, calibration data requirements, and tolerances.
- [Pigment evidence register](research/pigment-evidence-register.md) — study models, outcomes, and limits.
- [Core-facility quote-request package](research/core-facility-quote-request.md) — RFQ package for the paired exposure/withdrawal study, with separately quoted feasibility gates.
- [Core-facility shortlist](research/core-facility-shortlist.md) — researched candidate facilities with confirmed/VERIFY capability markers, pending owner verification and contact.
- [Tissue pigment atlas](research/tissue-pigment-atlas.md) — broader background for eyes, skin, gums, hair, and other compartments.
- [Selective-clearance framework](research/selective-clearance-framework.md) — pigment-fate concepts across tissues.
- [Donor-eye measurement proposal](research/iris-measurement-validation-proposal.md) — optional optical/chemical calibration study.
- [Iris-cell sourcing note](research/iris-cell-sourcing-note.md) — G5 literature-first outcome: seven registered iris-melanocyte studies and the finding that no commercial iris stromal melanocyte line exists.
- [Automated lab concept](research/automated-lab-operating-model.md) — optional logistics and cost planning for tissue work.
- [Hair scope](research/hair-scope.md) — separate question for follicle pigmentation.
- [Sidequest: purple or orange human irises](research/sidequest-purple-orange-eyes.md) — hue question beyond the light-to-dark axis, with a toy CIELAB calculation; in that model melanin over a dark back reaches at best a dark orange-brown and never purple.
- [CRISPR & base-editing reference (`base-editing-hub`)](https://github.com/dylanstechmann/base-editing-hub/blob/main/applications/iris-color-change.md) — link-only sibling hub comparing permanent DNA base edits (`HERC2` `rs12913832`, `TYR`, `OCA2`) against reversible CRISPRi, epigenetic silencing, ADAR RNA editing, and small-molecule tyrosinase modulation.

## Scope

Literature review and conceptual analysis for cosmetic pharmacology. The repository does not provide a treatment regimen or establish clinical suitability. Evidence from existing medicines, cell culture, animal studies, and patents is labeled by type.

*Latest theory sweep: December 6, 2026. Latest mechanism-shortlist refresh: November 9, 2026 (expanded December 6, 2026). Latest focused comparison: October 22, 2026. Personal hobby and learning project; AI-assisted synthesis.*
