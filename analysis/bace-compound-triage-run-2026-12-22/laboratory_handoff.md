# Wave 22 laboratory handoff — assay calibration/control panel and staged ocular path

**Status: `diagnostic_after_failed_proxy_control` — diagnostic only after a failed proxy control.** The historical native receptor gate remains UNSATISFIED and all 19 Wave13 blockers remain unresolved. Candidate screening, four-seed diagnostic repeatability and the panel below were retained as exploratory artifacts; `decision_grade=false`, `candidate_promotion_allowed=false`. No compound was purchased. No animal dose or animal-ready claim is made.

## Assay calibration/control panel

This is an **assay_calibration_panel**, not a set of new validated eye-drug candidates. `commercial_availability_verified=false`; `vendor_quote_and_identity_purity_review_required=true`; `animal_ready=false`. Literature roles are context only; measured activity and selectivity must come from future assays.

| Compound | Literature context / control role | Citations |
|---|---|---|
| NB-360 | literature dual BACE1/BACE2 inhibitor and PMEL/hair-depigmentation positive control | https://doi.org/10.1038/srep21917 |
| CNP520 / umibecestat | BACE1-selective pigmentation-sparing comparator | https://doi.org/10.15252/emmm.201809316 ; https://doi.org/10.1021/acs.jmedchem.1c01300 |
| compound6 | exact paired BACE1/BACE2 structural control; no pigmentation role inferred | no pigmentation role inferred here; measured activity requires future assay |
| verubecestat | exact paired structural control; no selectivity inference from proxy scores | measured activity/selectivity requires future assay |

## Low-budget staged sequence

1. **Vendor/QC:** verify identity, purity and certificates for the panel; obtain quotes before purchase (no purchase has been made).
2. **Recombinant BACE2/BACE1 concentration-response:** run recombinant enzyme concentration-response assays with BACE1 counter-screen and include interference, aggregation/detergent-sensitivity and aspartyl-protease control checks. A computational score is not measured affinity.
3. **Pigmented-cell PMEL/melanin/viability/washout:** use pigmented cells with PMEL, melanin content, viability and washout readouts, plus BACE2-dependence controls. Do not treat a proxy score or literature role as demonstrated pigmentation activity.
4. **Primary adult human iris stromal melanocytes or human iris organ culture:** only after biochemical and pigmented-cell signal; use qualified providers and appropriate donor consent/ethics for human tissue.
5. **Formulation/exposure/melanin-binding/ocular tolerance:** evaluate formulation compatibility, exposure, melanin binding and ocular tolerance. OECD TG437 (BCOP) and TG438 (ICE) are acute corneal irritation assays, **not iris efficacy assays**.
6. **IACUC-approved in vivo study with ARRIVE/3Rs:** only after earlier gates; use species-appropriate ocular plan, IACUC/ethics approval, ARRIVE reporting and NC3Rs 3Rs. No animal dose is derived from this computation; require qualified providers for tissue/animal work.

## Interpretation cautions

- Species differences matter; rodent, rabbit, non-human primate and human ocular responses are not interchangeable.
- Reversibility may be slow or uncertain; washout and durability require direct measurement.
- Gross iris color is not an adequate early endpoint by itself; use molecular, cellular and pigment readouts before relying on appearance.
- BCOP OECD TG437 and ICE TG438 are acute corneal irritation tests, not iris efficacy or pigmentation assays.
- No direct animal dosing, animal-ready status, efficacy, safety, selectivity, clinical or human-use claim follows from the computation.

## Authoritative citations

- Rochin 2013: https://doi.org/10.1073/pnas.1220748110
- Shimshek 2016: https://doi.org/10.1038/srep21917
- Cebers 2016: https://doi.org/10.14283/jpad.2016.119
- Neumann 2018: https://doi.org/10.15252/emmm.201809316
- J. Med. Chem. discovery paper: https://doi.org/10.1021/acs.jmedchem.1c01300
- Pigmentation methods: https://pmc.ncbi.nlm.nih.gov/articles/PMC6986772/
- Human iris organ culture: https://doi.org/10.1001/archopht.119.6.853
- OECD TG437: https://doi.org/10.1787/9789264203846-en
- OECD TG438: https://doi.org/10.1787/9789264203860-en
- ARRIVE guidelines: https://arriveguidelines.org/
- NC3Rs 3Rs: https://nc3rs.org.uk/who-we-are/3rs
- NIH OLAW protocol review: https://grants.nih.gov/policy-and-compliance/policy-topics/animal-welfare/compliance-topics/protocol-review
