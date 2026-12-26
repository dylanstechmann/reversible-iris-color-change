# Wave 26 program cost planning (2026-12-24)

Status: `PROGRAM_COST_PLANNING_ONLY_NO_PURCHASE`

This is an additive, deterministic cost-planning dossier for a hypothetical iris pigmentation program. It is not a quote, purchase, contract, assay, tissue request, animal protocol or clinical claim. No cell, tissue, animal or human work occurred.

## Authorization scope

Institutional requirements are ignored for planning/computational design/cost research only and remain relevant to execution. Google Colab compute credits are authorized for future computational work, but this wave makes no credit purchase and records no usage. Vendor purchaser restrictions remain in force for execution.

No purchases, vendor contacts, experiments, animal work, Colab jobs, credit purchases, or external orders were made. `clinical=false`, `animal_ready=false`, `hosted_model_inference=false`. The native gate is unchanged.

## Research input and validation

The orchestrator's four research-agent summaries reported 836 reviewed result slots (180 synthesis/procurement, 240 biochemical/cellular, 306 tissue/animal, 110 Colab). These are research leads, not independently validated sources and not a source count. Every source cited below was re-fetched or retrieved as a public snippet; the exact validation level is recorded per source in `source_register.json`. Exceptions are the Wave23 historical baseline pin (retained by its exact receipt hash), the 2016 eye-globe paper (paywalled full text; abstract plus indexed cost sentence retrieved), and S20 Colab signup pricing (official page is login-gated; public official snippet only). Unvalidated leads were omitted rather than converted into prices.

Cited sources: 23; revalidated public sources: 21; limited-validation sources: 1; historical baseline pins: 1.

## Wave23 baseline (unchanged)

| Item | USD | Scope |
| --- | ---: | --- |
| Initial three-compound chemical subtotal including stated US chemical shipping | 312.00 | Historical Wave23 baseline; not re-quoted in Wave26. |
| BACE2-only reagent catalog subtotal (SensoLyte 520 BACE2 kit plus recombinant human BACE2) | 1,138.00 | Excludes plates, shipping, tax and duty. |
| Matched BACE1+BACE2 reagent catalog subtotal | 1,750.00 | Excludes plates, shipping, tax and duty. |
| Compound6 minimum observed exact list price | 1,142.90 | Not included in the initial three-compound subtotal. |
| BPS 71656 BACE1 assay kit, lower-cost non-matched readout alternative | 555.00 | Ex/Em 320/405 nm is not matched to the AnaSpec 490/520 readout. |

The initial three-compound observation retains the TargetMol restriction: no sales to individuals; institutional purchaser required. The all-in delivered total remains null. These prices are historical Wave23 receipt pins, not Wave26 re-quotes.

## Synthesis planning

| Example | Status | Amount | Unit | Source |
| --- | --- | ---: | --- | --- |
| One reference BACE inhibitor, UTHSC 5-step 20-50 mg example | observed_public_price | 2,985.00 | per 5-step project, 20-50 mg | S02 |
| One reference BACE inhibitor, UNT 1.0 g baseline example | observed_public_price | 2,465.00 | per compound at 1.0 g | S03 |
| One reference BACE inhibitor, UNT 2.5 g baseline example | observed_public_price | 3,664.00 | per compound at 2.5 g | S03 |
| 24-compound prodrug library, inferred from public academic per-compound examples | inferred_arithmetic | 59,160.00 - 87,936.00 | per 24-compound library | S03 |
| Commercial custom synthesis of one reference BACE inhibitor or 24-compound library | quote_only |  | per project | none |

The public academic examples support a one-compound planning range of roughly $2,465-$3,664 (UNT 1-2.5 g) and a $2,985 five-step 20-50 mg example plus starting materials (UTHSC). The 24-compound $59,160-$87,936 figure is inferred arithmetic from those public examples, not a quote. Commercial step-tier and $48k-$180k library leads were not validated against a public rate card and remain quote-only.

## Assay, cell and ocular benchmarks

| Item | Status | Amount | Currency | Unit | Source |
| --- | --- | ---: | --- | --- | --- |
| OSU HTS assay adaptation setup fee | observed_public_price | 10,000.00 | USD | per assay adaptation | S04 |
| OSU HTS execution per 384-well plate well | observed_public_price | 2.50 | USD | per well | S04 |
| ICCB-Longwood screening setup, academic | observed_public_price | 6,541.00 | USD | per screen setup | S05 |
| ICCB-Longwood up to 5k experimental wells, academic | observed_public_price | 3,271.00 | USD | per up to 5,000 wells | S05 |
| Texas A&M HTS per 384-well plate, non-TAMU academic customer assay | observed_public_price | 2,000.00 | USD | per 384-well plate | S06 |
| MSK HTS assay optimization in 384-well plate | observed_public_price | 1,400.00 | USD | per assay optimization | S07 |
| MSK HTS data analysis | observed_public_price | 1,400.00 | USD | per analysis | S07 |
| UCSC pay-per-assay base price, external academic | observed_public_price | 1,160.93 | USD | per assay plate base price | S08 |
| CeMM assay development, collaborative price | observed_public_price | 7,440.00 | EUR | per assay development | S11 |
| CeMM assay adaptation, collaborative price | observed_public_price | 930.00 | EUR | per assay adaptation | S11 |
| ORYL aggregation Starter tier, 1-15 compounds | observed_public_price | 1,500.00 | USD | flat project fee for 1-15 compounds | S09 |
| ECU LC-MS/MS method development, external | observed_public_price | 6,300.00 | USD | per project | S10 |
| ScienCell human iris pigment epithelial cells, one vial | observed_public_price | 944.00 | USD | per vial | S12 |
| ScienCell human iris fibroblasts, one vial | observed_public_price | 871.00 | USD | per vial | S13 |
| Northwestern primary human epidermal melanocytes, one vial, external academic | observed_public_price | 547.20 | USD | per vial | S14 |
| RayBiotech human PMEL ELISA kit, one plate | observed_public_price | 479.00 | USD | per 1-plate kit | S15 |
| MelanoDerm MEL-300-A, 24 tissues, Asian donor | observed_public_price | 434,000 | JPY | per 24-tissue kit | S16 |
| MelanoDerm MEL-300-B, 24 tissues, Black donor | observed_public_price | 436,000 | JPY | per 24-tissue kit | S16 |
| Kurabo shipping per delivery | observed_public_price | 40,000 | JPY | per delivery | S16 |
| EpiOcular six-tissue OCL-606 kit | quote_only |  |  | per 6-tissue kit | S16 |

These are public facility proxies, not BACE2-specific CRO quotes. ScienCell requires institutional and university customers; its iris pigment epithelial and iris fibroblast vials are not iris stromal melanocytes. Northwestern melanocytes are epidermal, not iris. MelanoDerm is a skin model; its JPY prices are kept separate and are not converted to USD.

## Tissue and animal future costing

| Item | Status | Amount | Currency | Unit | Source |
| --- | --- | ---: | --- | --- | --- |
| Purdue rodent studies fee per animal, external nonprofit | observed_public_price | 1,962.05 | USD | per animal | S18 |
| Purdue study protocol and IACUC submission, external nonprofit | observed_public_price | 3,144.08 | USD | per service | S18 |
| UNT animal anesthesia | observed_public_price | 30.00 | USD | per animal | S03 |
| UNT fundus imaging | observed_public_price | 150.00 | USD | per animal | S03 |
| UNT eye dissection | observed_public_price | 50.00 | USD | per animal | S03 |
| UNT intraocular injection | observed_public_price | 100.00 | USD | per animal | S03 |
| UNT PERG/VEP in rat, including baseline and one testing session | observed_public_price | 250.00 | USD | per animal | S03 |
| UNT PERG/VEP in mouse, including baseline and one testing session | observed_public_price | 250.00 | USD | per animal | S03 |
| UNT greater-than-weekly IOP measurement | observed_public_price | 100.00 | USD | per animal measurement beyond weekly | S03 |
| UW paraffin sectioning per slide, nonprofit | observed_public_price | 13.94 | USD | per slide | S17 |
| UW immunohistochemistry per slide, nonprofit | observed_public_price | 47.08 | USD | per slide | S17 |
| 2016 invoice-based research eye globe benchmark | dated_planning_range | 400.00 | USD | per globe | S19 |
| Current human iris donor tissue | quote_only |  |  | per donor or globe | none |
| Custom human iris stromal melanocyte isolation | quote_only |  |  | per isolation | none |
| Full animal study, including housing, procedures, histology and repeats | not_estimated |  |  | per study | none |

Animal work is not ready or authorized. The UNT intraocular injection ($100), PERG/VEP rat and mouse ($250 each) and greater-than-weekly IOP ($100) rates are present on the source page but deliberately excluded from the current scoped subtotal. The 2016 $400/globe figure is a historical invoice-based benchmark with itemized donor costs in the paywalled article; it is not a current eye-bank quote. Current iris-only donor tissue and custom iris stromal melanocyte isolation remain quote-only. No full animal study is designed and no all-in animal total is given.

## Compute credit ledger

The ledger is empty: `sessions=[]`, `purchases=[]`, `actual_usage_rows=0`, `units_purchased=0`, `units_consumed=0`. Published plan prices are recorded in the cost register only as reference plan prices, not as spend or usage. Colab does not publish runtime burn rates and does not guarantee hardware. The 15% or at least 20 unit reserve, CPU retry multiplier <= 1.15 and GPU retry multiplier <= 1.5 are internal program policy, not Google terms. The Google AI Plus $4.99/50-unit price is region-dependent and was not visible on the rendered official page; it is retained only as a caveated official indexed snippet. No runtime cost forecast is made; purchases require separate owner action.

## Stage totals

All-in program total: null. Currencies are never mixed and quote-only gaps are never treated as zero.

| Stage total | Currency | Low | High | Additive | Gate |
| --- | --- | ---: | ---: | --- | --- |
| Initial three-compound chemical subtotal | USD | 312.00 | 312.00 | true | planning_only_no_order |
| BACE2-only reagent catalog subtotal | USD | 1,138.00 | 1,138.00 | true | planning_only_no_order |
| Matched BACE1+BACE2 reagent catalog subtotal | USD | 1,750.00 | 1,750.00 | true | planning_only_no_order |
| Compound6 minimum exact list price | USD | 1,142.90 | 1,142.90 | true | planning_only_no_order |
| BPS 71656 BACE1 kit alternative | USD | 555.00 | 555.00 | true | planning_only_no_order |
| One reference synthesis, UNT 1.0 g academic example | USD | 2,465.00 | 2,465.00 | true | planning_only_no_order |
| One reference synthesis, UNT 2.5 g academic example | USD | 3,664.00 | 3,664.00 | true | planning_only_no_order |
| One reference synthesis, UTHSC 5-step 20-50 mg example | USD | 2,985.00 | 2,985.00 | true | planning_only_no_order |
| One reference synthesis academic envelope | USD | 2,465.00 | 3,664.00 | false | planning_only_no_order |
| 24-compound library inferred from public academic examples | USD | 59,160.00 | 87,936.00 | false | planning_only_no_order |
| MSK assay optimization plus data analysis | USD | 2,800.00 | 2,800.00 | true | planning_only_no_order |
| ICCB academic setup plus first 5k wells | USD | 9,812.00 | 9,812.00 | true | planning_only_no_order |
| ICCB industry setup plus first 5k wells | USD | 22,078.00 | 22,078.00 | true | planning_only_no_order |
| TAMU four 384-well plates, academic customer assay | USD | 8,000.00 | 8,000.00 | true | planning_only_no_order |
| OSU setup plus four 384-well plates | USD | 13,840.00 | 13,840.00 | true | planning_only_no_order |
| Assay single-facility proxy envelope | USD | 2,800.00 | 22,078.00 | false | planning_only_no_order |
| One-vial cell and PMEL readout bundle | USD | 2,841.20 | 2,841.20 | true | planning_only_no_order |
| Purdue rodent study plus protocol, nonprofit unit scenario | USD | 5,106.13 | 5,106.13 | true | animal_not_ready_not_authorized |
| Purdue rodent study plus protocol, for-profit unit scenario | USD | 5,756.59 | 5,756.59 | true | animal_not_ready_not_authorized |
| UNT selected eye procedure bundle | USD | 230.00 | 230.00 | true | animal_not_ready_not_authorized |
| 2016 historical research globe benchmark | USD | 400.00 | 400.00 | true | planning_only_no_tissue_request |
| CeMM assay development plus adaptation | EUR | 8,370.00 | 8,370.00 | true | planning_only_no_order |
| MelanoDerm 24-tissue kit plus delivery, Asian donor | JPY | 474,000 | 474,000 | true | planning_only_no_order |
| MelanoDerm 24-tissue kit plus delivery, Black donor | JPY | 476,000 | 476,000 | true | planning_only_no_order |
| Full animal study | not estimated |  |  | false | animal_not_ready_not_authorized |

## Missing-cost register

| Cost ID | Item | Status |
| --- | --- | --- |
| C010 | Commercial custom synthesis of one reference BACE inhibitor or 24-compound library | quote_only |
| C040 | EpiOcular six-tissue OCL-606 kit | quote_only |
| C055 | Current human iris donor tissue | quote_only |
| C056 | Custom human iris stromal melanocyte isolation | quote_only |
| C057 | Full animal study, including housing, procedures, histology and repeats | not_estimated |
| C058 | Tax, duty and unstated shipping | not_estimated |
| C059 | Plates, tips, DMSO, media, antibodies, assay kits and general consumables | not_estimated |
| C060 | Internal scientific labor, data analysis and project management | not_estimated |
| C061 | Independent repeats, failed syntheses and confirmatory runs | not_estimated |
| C062 | BACE2-specific assay development and validation | quote_only |
| C063 | BACE-specific CRO setup, selectivity counterscreens and orthogonal confirmation | quote_only |
| C064 | Foreign-exchange conversion | not_estimated |

## Scientific gate (unchanged)

Native gate cleared: `false`. Unresolved structural blockers: 19. Wave12 planned native configurations: 80; actual native runs: 0. Eligible receptor states: 0. Candidate promotions: 0. Unified historical accounting remains 14 runs / 85 outputs / 21 tracked input pins; the additive Wave26 dossier is outside that count.

## Source validation limitations

- S01 (Wave23 baseline) is a historical receipt pin, not a Wave26 re-quote; it remains the program baseline and was not replaced.
- S19 (2016 eye globe) is an indexed full-text snippet from a paywalled article; it is a dated historical benchmark, not a current quote.
- S20 (Colab signup pricing) is an official login-gated page; its plan prices and 90-day expiry are from the official public search-result snippet only.
- S21 (Google AI plans) was re-fetched, but the Google AI Plus $4.99/50-unit price is region-dependent and was not visible on the rendered page; it is retained only as a caveated official indexed snippet.
- S22/S23 (Colab FAQ and Enterprise pricing) are public official pages; Enterprise per-hour rates are not consumer compute-unit rates.
- Public assay, histology and animal rates are facility proxies, not BACE2-specific CRO quotes.
- No FX conversion is performed; USD, EUR and JPY remain separate.

## Lead validation log

| Lead | Outcome | Action |
| --- | --- | --- |
| OSU HTS setup $7,500 and $1.00/well | not_confirmed_superseded | Used current observed values; did not use the stale lead. |
| CeMM assay development EUR 6,400 and adaptation EUR 800 (2025) | not_confirmed_superseded | Used current 2026 values; kept EUR separate. |
| MEDINA generic enzymatic assay EUR 910/EUR 1,300/EUR 1,600 | not_validated_omitted | Omitted MEDINA from cost totals; used other public assay benchmarks. |
| TAMU plate reader $41.25 external UH | not_validated_omitted | Omitted the UH plate-reader rate; used UCSC's published hourly rates instead. |
| ECU quantitative LC-MS/MS $155/sample plus $6,300 method development | partially_confirmed | Used method development only; omitted the unconfirmed per-sample rate. |
| EpiOcular six tissues JPY 251,000 | not_confirmed_quote_only | Used MelanoDerm prices and marked EpiOcular six-tissue as quote-only. |
| UNT intraocular injection $100, PERG/VEP $250, greater-than-weekly IOP $100 | confirmed_but_excluded_from_scoped_subtotal | Added the confirmed rates to the cost register but excluded them from the current scoped subtotal; no nonconfirmation claim is made. |
| Arizona external IACUC review $3,000/$3,500 | not_validated_omitted | Omitted the Arizona IACUC fee; used Purdue's published protocol/IACUC service fee as a unit example. |
| Commercial synthesis step tiers $1.5k-$40k and $48k-$180k library envelope | not_validated_omitted | Kept commercial synthesis quote-only; used only public academic-core examples and labeled the 24-compound figure inferred. |
| MB Research OECD 492 $3,520/$1,760 and OECD 437 tiers | not_validated_omitted | Omitted the MB Research tier prices. |

## Verification

Regenerate with `python3 -B analysis/run_program_cost_planning.py --out-dir analysis/program-cost-planning-run-2026-12-24`. Verify with `WAVE26_PIN=$(sha256sum analysis/program-cost-planning-run-2026-12-24/receipt.json | awk '{print $1}') && python3 -B analysis/verify_program_cost_planning.py --offline --receipt-sha256 $WAVE26_PIN --mutation-tests --json` (against the external pin in `.github/workflows/wave-analysis-checks.yml`). Mutation checks cover erased purchaser restrictions, flipped purchase/vendor/animal flags, mixed-currency sums, fabricated all-in totals, unsupported Colab spend or usage, changed historical receipt hashes and changed scientific gate values.

