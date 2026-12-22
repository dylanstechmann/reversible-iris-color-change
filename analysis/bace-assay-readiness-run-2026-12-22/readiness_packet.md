# Wave 23 BACE assay readiness packet — 2026-12-22

**Status: `designed_not_executed`.** Additive AI-assisted design dossier for a budget-first BACE2/BACE1 fluorimetric pilot. No quotes have been sent, no vendor has been contacted, no purchase has been made, no assay has been run, and no animal work has been performed.

## Claim boundary and hard flags

| Field | Value |
|---|---|
| `quotes_sent` | `0` |
| `vendor_contacted` | `false` |
| `purchase_made` | `false` |
| `committed_spend_usd` | `0` |
| `assay_executed` | `false` |
| `measured_ic50_count` | `0` |
| `animal_work` | `false` |
| `animal_ready` | `false` |
| `candidate_promotion_allowed` | `false` |
| `commercial_availability_verified` | `false` |
| `activity_status` | `designed_not_executed` |

- Public listings are **observed list prices, not quotes or verified purchasing availability**.
- **No selectivity, efficacy, pigmentation, clinical, human-use or animal-dose claim** is made.
- **Never silently substitute salt forms.** Any salt/free-base change needs owner-approved quote and COA review.
- Historical preservation: Wave 12 remains **80 planned / 0 actual native configurations**; **19 unresolved structural blockers** remain unresolved; Wave 22 receipt SHA-256 `065ad64d6c6979c5bece21afee1c0758b3d77140f30ee631a7dd8cddda828a76` is unchanged.

## Budget gates (separate subtotals — not an all-in delivered total)

| Bucket | Amount (USD) | Scope |
|---|---:|---|
| Initial 3-compound chemical (incl. stated US chemical shipping) | 312.00 | NB-360 + CNP520 + verubecestat; excludes tax/duty and compound6 |
| BACE2-only reagent catalog | 1138.00 | AS-72225 kit + mandatory R&D 4097-ASB-020 enzyme; excludes reagent shipping/tax/plates |
| Matched BACE1+BACE2 reagent catalog | 1750.00 | adds AS-71144 BACE1 kit; excludes reagent shipping/tax/plates |
| AdooQ fallback (if TargetMol institutional ordering blocked) | 320.00 | 3 compounds + $35 shared US shipping; purity not shown; COA required; not in initial subtotal |
| Compound6 gated expansion minimum observed exact-list price | 1142.90 | Aladdin N609393 5 mg; availability/purity/shipping unresolved; not in initial subtotal |

- **All-in delivered total: not computed (`null`).** Do not sum separate subtotals as an all-in delivered total; reagent shipping, tax/duty, consumables, repeats, interference/orthogonal stages, CRO setup and labor are excluded/unknown.
- Excluded/unknown: reagent shipping; tax and duty; 96-well assay plates; plate reader access; tips; DMSO; compound6 purchase; independent repeat kits/enzyme; interference assays: compound-only autofluorescence, free-fluorophore quench/inner-filter, absorbance pre-read; aggregation sensitivity: +/-0.01% Triton X-100; time-dependence and enzyme-linearity pilot; cathepsin D counter-screen; orthogonal LC-MS or absorbance follow-up; labor; CRO setup.
- Lower-cost alternative not in matched subtotal: BPS 71656 BACE1 kit $555.00/96 reactions, Ex/Em 320/405 (non-matched readout).
- CRO options are quote-only: Reaction Biology public BACE1 IC50 service/custom BACE2 inquiry; BPS protease screening. No public BACE2 CRO price/standard service found; keep unknown.

## Compound sourcing (observed 2026-12-22; USD; listings are not quotes)

| Compound | Vendor catalog | Pack | List price | Purity as listed | Shipping/terms | Quote/COA | URL |
|---|---|---|---:|---|---|---|---|
| NB-360 (NB360) | TargetMol T12188 | 1 mg | $67.00 | 99.72% | TargetMol inhibitor shipping $50; no sales to individuals; institutional purchaser required.; Not separately stated; tax/duty excluded.; No sales to individuals; institutional purchaser required. | quote+COA required | https://www.targetmol.com/compound/nb-360 |
| NB-360 (NB360) | AdooQ A78233 | 1 mg | $90.00 | not shown | AdooQ $35 US shipping; shared once per order if all three fallback compounds are ordered together. | quote+COA required | https://www.adooq.com/nb-360.html |
| umibecestat (CNP520) free base (CNP520) | GlpBio GC65361 | 1 mg | $126.00 | >99% | US shipping $35; tax/duty extra.; Tax/duty extra (excluded from subtotal). | quote+COA required | https://www.glbpio.com/umibecestat.html |
| umibecestat (CNP520) free base (CNP520) | AdooQ A18987 | 1 mg | $170.00 | not shown | AdooQ $35 US shipping; shared once per order if all three fallback compounds are ordered together. | quote+COA required | https://www.adooq.com/umibecestat-cnp520.html |
| verubecestat free base (verubecestat) | TargetMol T7011 | 2 mg | $34.00 | 99.55% | TargetMol inhibitor shipping $50; no sales to individuals; institutional purchaser required.; Not separately stated; tax/duty excluded.; No sales to individuals; institutional purchaser required. | quote+COA required | https://www.targetmol.com/compound/verubecestat |
| verubecestat free base (verubecestat) | AdooQ A16113 | 2 mg | $25.00 | not shown | AdooQ $35 US shipping; shared once per order if all three fallback compounds are ordered together. | quote+COA required | https://www.adooq.com/verubecestat.html |
| compound6 (beta-Secretase Inhibitor III, exact small molecule) (compound6) | Aladdin N609393 | 5 mg | $1142.90 | not stated | Shipping not resolved. | quote+COA required | https://www.aladdinsci.com/us_en/n-3-4r-5r-6r-2-amino-5-fluoro-4-6-dimethyl-5-6-dihydro-4h-1-3-thiazin-4-yl-4-fluorophenyl-2-3-dihydro-1-4-dioxino-2-3-c-pyridine-7-carboxamide-aladdin-scientific-n609393.html |
| compound6 (beta-Secretase Inhibitor III, exact small molecule) (compound6) | MCE HY-139720 | MOQ 100 mg | quote/inquiry | 99.98% | Shipping not resolved; quote required. | quote+COA required | https://www.medchemexpress.com/%CE%B2-secretase-inhibitor-iii.html |
| compound6 (beta-Secretase Inhibitor III, exact small molecule) (compound6) | BOC Sciences 380221 | not stated | quote/inquiry | not stated | Shipping not resolved; price inquiry. | quote+COA required | https://www.bocsci.com/product/secretase-inhibitor-iii-380221.html |
| compound6 (beta-Secretase Inhibitor III, exact small molecule) (compound6) | TargetMol T62455 | 25 mg | $1520.00 | not stated | Shipping not resolved for this listing.; No sales to individuals; institutional purchaser required (TargetMol terms; confirm for this listing). | quote+COA required | https://www.targetmol.com/compound/%ce%b2-secretase_inhibitor_iii |
| WRONG STRUCTURE WARNING: beta-Secretase Inhibitor III peptide (compound6_WRONG_STRUCTURE_PEPTIDE) | Calbiochem/Millipore 565780 | not recorded | quote/inquiry | not applicable | not applicable | excluded | (no URL; excluded warning) |

**Wrong-structure warning:** Do NOT confuse the exact small-molecule beta-Secretase Inhibitor III (compound6; InChIKey LQVIUEMPEFSVOL-CPRIZNHFSA-N, CAS 2760674-85-7, PubChem CID 162366968, PDB ligand 0QQ, MW 434.468) with the Calbiochem/Millipore 565780 peptide (MW 963.09). Verify exact InChIKey/structure and COA before any substitution.

### Gated compound6 expansion

- Exact compound6 identity: CAS `2760674-85-7`, InChIKey `LQVIUEMPEFSVOL-CPRIZNHFSA-N`, PubChem CID `162366968`, PDB ligand `0QQ`, MW 434.468.
- Exact-InChIKey/structure offers: Aladdin N609393 (5 mg, $1142.90, numeric purity not stated, availability/lead/shipping unresolved); MCE HY-139720 (MOQ 100 mg, Get Quote, stated 99.98%); BOC 380221 (price inquiry, exact InChIKey).
- TargetMol T62455: 25 mg $1520, 10-14 week lead, **no published CAS/InChIKey/SMILES — remains identity-unconfirmed** and cannot be used as exact compound6 without vendor identity confirmation.
- MCE and BOC quotes are unknown; compound6 is a separate gated expansion and is not in the initial chemical subtotal.

## Reagent sourcing (observed 2026-12-22; USD; list prices not quotes)

| Reagent key | Vendor catalog | Description | Pack | List price | Key specification | URL |
|---|---|---|---|---:|---|---|
| ANASPEC_AS-71144 | AnaSpec AS-71144 | SensoLyte 520 BACE1 activity assay kit, fluorimetric | 100 assays | $612.00 | Includes BACE1 enzyme, substrate, LY2886721 reference inhibitor and HiLyte488 reference; Ex/Em 490/520 nm; DMSO<=1%. | https://www.anaspec.com/en/catalog/sensolyte-520-%C3%9F-secretase-bace1-activity-assay-kit-fluorimetric-1-kit~c4c8e303-8bbe-489c-a4ab-626d5bba2edf |
| ANASPEC_AS-72225 | AnaSpec AS-72225 | SensoLyte 520 BACE2 activity assay kit, fluorimetric | 100 assays | $611.00 | Includes substrate, buffer, beta-secretase inhibitor IV reference inhibitor and HiLyte488 reference; NO BACE2 enzyme; TDS names R&D4097-AS-020 at 100 ng/well; DMSO<=1%; Ex/Em 490/520 nm. | https://www.anaspec.com/en/catalog/sensolyte-520-bace2-activity-assay-kit-fluorimetric-1-kit~ecc498a1-3877-4639-96dd-1cd1e8950fbe |
| RND_4097-ASB-020 | R&D Systems 4097-ASB-020 | Recombinant human BACE2 protein, CF | 20 ug | $527.00 | Carrier free; stated 70 pmol/min/ug specific activity; 20 ug pack. | https://www.rndsystems.com/products/recombinant-human-bace-2-protein-cf_4097-asb |
| BPS_71656 | BPS Bioscience 71656 | BACE1 assay kit | 96 reactions | $555.00 | Includes BACE1 enzyme and plate; Ex/Em 320/405 nm (non-matched readout vs AnaSpec 490/520). | https://bpsbioscience.com/bace1-assay-kit-71656 |
| CRO_REACTION_BIOLOGY_BACE1 | Reaction Biology  | Public BACE1 IC50 service; custom BACE2 inquiry | service | quote/unknown | Public BACE1 IC50 service; BACE2 is custom inquiry only; no public BACE2 CRO price/standard service found. | https://www.reactionbiology.com/datasheet/bace1-_protea_malvern/ |
| CRO_BPS_PROTEASE_SCREENING | BPS Bioscience  | Protease screening and profiling services | service | quote/unknown | Quote-only protease screening; no public BACE2 CRO price/standard service found. | https://bpsbioscience.com/screening-profiling-services/protease |
| CATHEPSIN_D_COUNTERSCREEN_REAGENTS | not yet sourced  | Cathepsin D enzyme, fluorogenic substrate, matched buffer and inhibitor control | not quoted | quote/unknown | Separate enzyme/substrate/buffer system; NOT supplied by BACE1/BACE2 kits. | (not yet sourced) |
| ORTHOGONAL_LCMS_ABSORBANCE | not yet sourced  | LC-MS method/access or orthogonal absorbance assay reagents and standards | not quoted | quote/unknown | Orthogonal LC-MS substrate/product detection or absorbance-based assay; NOT supplied by BACE kits. | (not yet sourced) |
| TRITON_X100 | not yet sourced  | Triton X-100 detergent for +/-0.01% aggregation sensitivity | not quoted | quote/unknown | Detergent-sensitivity control at 0.01% Triton X-100; NOT supplied by BACE kits. | (not yet sourced) |
| CONSUMABLES_PLATES_TIPS_DMSO | not yet sourced  | 96-well assay plates, tips and DMSO | not quoted | quote/unknown | Plates, tips, DMSO and general consumables; check which kit formats supply plates (BPS 71656 includes plate; AnaSpec kit plate inclusion not stated). | (not yet sourced) |
| FREE_FLUOROPHORE_QUENCH_REAGENTS | kit HiLyte488 reference quantity to confirm; additional free fluorophore/plates not yet sourced  | Free HiLyte488 or equivalent free fluorophore, black plates and buffer for quench/inner-filter testing | not quoted | quote/unknown | Free fluorophore for compound quench/inner-filter control; do not assume kit HiLyte488 reference quantity supports this panel. | (not yet sourced) |

- **BACE2 enzyme is mandatory:** AnaSpec AS-72225 contains NO enzyme; R&D Systems 4097-ASB-020 recombinant human BACE2 (20 ug, $527, NS0-derived, >=95%, stated 70 pmol/min/ug, carrier free) is mandatory in addition.
- AS-72225 TDS names R&D4097-AS-020 at 100 ng/well; loading is provisional pending enzyme-linearity confirmation.
- BACE1 AS-71144 and BACE2 AS-72225 are the matched Ex/Em 490/520 readout pair; DMSO <=1%. BPS 71656 is a lower-cost non-matched-readout alternative.
- If supplied reference inhibitor quantity is insufficient for an 8-point duplicate curve or fixed control, require vendor/TDS confirmation rather than assuming.

## Assay design: 96-well maps and controls

- Pilot: 3 compounds (NB360, CNP520, verubecestat) + kit-reference curve = 64 curve wells; 32 control wells; BACE2 and BACE1 plates.
- Later compound6 expansion: 4 compound curves (adds compound6) = 64 curve wells; 32 control wells; BACE2 and BACE1 plates; gated on compound6 identity/COA/purity/availability/solubility.
- Dilution series: 8-point 3-fold, duplicate wells, nominal top 10 uM only after solubility and stock/DMSO feasibility (1 mM stock needed for 10 uM at 1% DMSO). Constant final DMSO 1.0% in all wells; never >1%. Actual enzyme/substrate concentrations controlled by kit instructions and enzyme linearity.
- Series (uM): 10.0, 3.333333, 1.111111, 0.37037, 0.123457, 0.041152, 0.013717, 0.004572.
- Controls per plate (columns 9-12): vehicle 8, no-enzyme 8, substrate blank 8, fixed kit-reference/assay control 8.
- Raw data schema requires: reader files, per-well CSV, plate map, enzyme/substrate/reagent lots, buffer/pH, DMSO, time/temp logs and fit/QC table (see assay_design.json).

### Plate `pilot_bace2` — BACE2 (pilot)

Kit: AnaSpec AS-72225; enzyme source: R&D Systems 4097-ASB-020 (mandatory add-on); reference inhibitor: beta-secretase inhibitor IV; readout Ex/Em 490/520 nm; DMSO 1.0%.

| Row | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| A | NB360_p1_r1 | NB360_p1_r2 | CNP520_p1_r1 | CNP520_p1_r2 | verubecestat_p1_r1 | verubecestat_p1_r2 | kitref_p1_r1 | kitref_p1_r2 | vehicle_control | no_enzyme_control | substrate_blank | reference_control |
| B | NB360_p2_r1 | NB360_p2_r2 | CNP520_p2_r1 | CNP520_p2_r2 | verubecestat_p2_r1 | verubecestat_p2_r2 | kitref_p2_r1 | kitref_p2_r2 | vehicle_control | no_enzyme_control | substrate_blank | reference_control |
| C | NB360_p3_r1 | NB360_p3_r2 | CNP520_p3_r1 | CNP520_p3_r2 | verubecestat_p3_r1 | verubecestat_p3_r2 | kitref_p3_r1 | kitref_p3_r2 | vehicle_control | no_enzyme_control | substrate_blank | reference_control |
| D | NB360_p4_r1 | NB360_p4_r2 | CNP520_p4_r1 | CNP520_p4_r2 | verubecestat_p4_r1 | verubecestat_p4_r2 | kitref_p4_r1 | kitref_p4_r2 | vehicle_control | no_enzyme_control | substrate_blank | reference_control |
| E | NB360_p5_r1 | NB360_p5_r2 | CNP520_p5_r1 | CNP520_p5_r2 | verubecestat_p5_r1 | verubecestat_p5_r2 | kitref_p5_r1 | kitref_p5_r2 | vehicle_control | no_enzyme_control | substrate_blank | reference_control |
| F | NB360_p6_r1 | NB360_p6_r2 | CNP520_p6_r1 | CNP520_p6_r2 | verubecestat_p6_r1 | verubecestat_p6_r2 | kitref_p6_r1 | kitref_p6_r2 | vehicle_control | no_enzyme_control | substrate_blank | reference_control |
| G | NB360_p7_r1 | NB360_p7_r2 | CNP520_p7_r1 | CNP520_p7_r2 | verubecestat_p7_r1 | verubecestat_p7_r2 | kitref_p7_r1 | kitref_p7_r2 | vehicle_control | no_enzyme_control | substrate_blank | reference_control |
| H | NB360_p8_r1 | NB360_p8_r2 | CNP520_p8_r1 | CNP520_p8_r2 | verubecestat_p8_r1 | verubecestat_p8_r2 | kitref_p8_r1 | kitref_p8_r2 | vehicle_control | no_enzyme_control | substrate_blank | reference_control |

### Plate `pilot_bace1` — BACE1 (pilot)

Kit: AnaSpec AS-71144; enzyme source: included in AS-71144 kit; reference inhibitor: LY2886721; readout Ex/Em 490/520 nm; DMSO 1.0%.

| Row | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| A | NB360_p1_r1 | NB360_p1_r2 | CNP520_p1_r1 | CNP520_p1_r2 | verubecestat_p1_r1 | verubecestat_p1_r2 | kitref_p1_r1 | kitref_p1_r2 | vehicle_control | no_enzyme_control | substrate_blank | reference_control |
| B | NB360_p2_r1 | NB360_p2_r2 | CNP520_p2_r1 | CNP520_p2_r2 | verubecestat_p2_r1 | verubecestat_p2_r2 | kitref_p2_r1 | kitref_p2_r2 | vehicle_control | no_enzyme_control | substrate_blank | reference_control |
| C | NB360_p3_r1 | NB360_p3_r2 | CNP520_p3_r1 | CNP520_p3_r2 | verubecestat_p3_r1 | verubecestat_p3_r2 | kitref_p3_r1 | kitref_p3_r2 | vehicle_control | no_enzyme_control | substrate_blank | reference_control |
| D | NB360_p4_r1 | NB360_p4_r2 | CNP520_p4_r1 | CNP520_p4_r2 | verubecestat_p4_r1 | verubecestat_p4_r2 | kitref_p4_r1 | kitref_p4_r2 | vehicle_control | no_enzyme_control | substrate_blank | reference_control |
| E | NB360_p5_r1 | NB360_p5_r2 | CNP520_p5_r1 | CNP520_p5_r2 | verubecestat_p5_r1 | verubecestat_p5_r2 | kitref_p5_r1 | kitref_p5_r2 | vehicle_control | no_enzyme_control | substrate_blank | reference_control |
| F | NB360_p6_r1 | NB360_p6_r2 | CNP520_p6_r1 | CNP520_p6_r2 | verubecestat_p6_r1 | verubecestat_p6_r2 | kitref_p6_r1 | kitref_p6_r2 | vehicle_control | no_enzyme_control | substrate_blank | reference_control |
| G | NB360_p7_r1 | NB360_p7_r2 | CNP520_p7_r1 | CNP520_p7_r2 | verubecestat_p7_r1 | verubecestat_p7_r2 | kitref_p7_r1 | kitref_p7_r2 | vehicle_control | no_enzyme_control | substrate_blank | reference_control |
| H | NB360_p8_r1 | NB360_p8_r2 | CNP520_p8_r1 | CNP520_p8_r2 | verubecestat_p8_r1 | verubecestat_p8_r2 | kitref_p8_r1 | kitref_p8_r2 | vehicle_control | no_enzyme_control | substrate_blank | reference_control |

### Plate `compound6_expansion_bace2` — BACE2 (compound6_expansion)

Kit: AnaSpec AS-72225; enzyme source: R&D Systems 4097-ASB-020 (mandatory add-on); reference inhibitor: beta-secretase inhibitor IV; readout Ex/Em 490/520 nm; DMSO 1.0%.

| Row | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| A | NB360_p1_r1 | NB360_p1_r2 | CNP520_p1_r1 | CNP520_p1_r2 | verubecestat_p1_r1 | verubecestat_p1_r2 | compound6_p1_r1 | compound6_p1_r2 | vehicle_control | no_enzyme_control | substrate_blank | reference_control |
| B | NB360_p2_r1 | NB360_p2_r2 | CNP520_p2_r1 | CNP520_p2_r2 | verubecestat_p2_r1 | verubecestat_p2_r2 | compound6_p2_r1 | compound6_p2_r2 | vehicle_control | no_enzyme_control | substrate_blank | reference_control |
| C | NB360_p3_r1 | NB360_p3_r2 | CNP520_p3_r1 | CNP520_p3_r2 | verubecestat_p3_r1 | verubecestat_p3_r2 | compound6_p3_r1 | compound6_p3_r2 | vehicle_control | no_enzyme_control | substrate_blank | reference_control |
| D | NB360_p4_r1 | NB360_p4_r2 | CNP520_p4_r1 | CNP520_p4_r2 | verubecestat_p4_r1 | verubecestat_p4_r2 | compound6_p4_r1 | compound6_p4_r2 | vehicle_control | no_enzyme_control | substrate_blank | reference_control |
| E | NB360_p5_r1 | NB360_p5_r2 | CNP520_p5_r1 | CNP520_p5_r2 | verubecestat_p5_r1 | verubecestat_p5_r2 | compound6_p5_r1 | compound6_p5_r2 | vehicle_control | no_enzyme_control | substrate_blank | reference_control |
| F | NB360_p6_r1 | NB360_p6_r2 | CNP520_p6_r1 | CNP520_p6_r2 | verubecestat_p6_r1 | verubecestat_p6_r2 | compound6_p6_r1 | compound6_p6_r2 | vehicle_control | no_enzyme_control | substrate_blank | reference_control |
| G | NB360_p7_r1 | NB360_p7_r2 | CNP520_p7_r1 | CNP520_p7_r2 | verubecestat_p7_r1 | verubecestat_p7_r2 | compound6_p7_r1 | compound6_p7_r2 | vehicle_control | no_enzyme_control | substrate_blank | reference_control |
| H | NB360_p8_r1 | NB360_p8_r2 | CNP520_p8_r1 | CNP520_p8_r2 | verubecestat_p8_r1 | verubecestat_p8_r2 | compound6_p8_r1 | compound6_p8_r2 | vehicle_control | no_enzyme_control | substrate_blank | reference_control |

### Plate `compound6_expansion_bace1` — BACE1 (compound6_expansion)

Kit: AnaSpec AS-71144; enzyme source: included in AS-71144 kit; reference inhibitor: LY2886721; readout Ex/Em 490/520 nm; DMSO 1.0%.

| Row | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| A | NB360_p1_r1 | NB360_p1_r2 | CNP520_p1_r1 | CNP520_p1_r2 | verubecestat_p1_r1 | verubecestat_p1_r2 | compound6_p1_r1 | compound6_p1_r2 | vehicle_control | no_enzyme_control | substrate_blank | reference_control |
| B | NB360_p2_r1 | NB360_p2_r2 | CNP520_p2_r1 | CNP520_p2_r2 | verubecestat_p2_r1 | verubecestat_p2_r2 | compound6_p2_r1 | compound6_p2_r2 | vehicle_control | no_enzyme_control | substrate_blank | reference_control |
| C | NB360_p3_r1 | NB360_p3_r2 | CNP520_p3_r1 | CNP520_p3_r2 | verubecestat_p3_r1 | verubecestat_p3_r2 | compound6_p3_r1 | compound6_p3_r2 | vehicle_control | no_enzyme_control | substrate_blank | reference_control |
| D | NB360_p4_r1 | NB360_p4_r2 | CNP520_p4_r1 | CNP520_p4_r2 | verubecestat_p4_r1 | verubecestat_p4_r2 | compound6_p4_r1 | compound6_p4_r2 | vehicle_control | no_enzyme_control | substrate_blank | reference_control |
| E | NB360_p5_r1 | NB360_p5_r2 | CNP520_p5_r1 | CNP520_p5_r2 | verubecestat_p5_r1 | verubecestat_p5_r2 | compound6_p5_r1 | compound6_p5_r2 | vehicle_control | no_enzyme_control | substrate_blank | reference_control |
| F | NB360_p6_r1 | NB360_p6_r2 | CNP520_p6_r1 | CNP520_p6_r2 | verubecestat_p6_r1 | verubecestat_p6_r2 | compound6_p6_r1 | compound6_p6_r2 | vehicle_control | no_enzyme_control | substrate_blank | reference_control |
| G | NB360_p7_r1 | NB360_p7_r2 | CNP520_p7_r1 | CNP520_p7_r2 | verubecestat_p7_r1 | verubecestat_p7_r2 | compound6_p7_r1 | compound6_p7_r2 | vehicle_control | no_enzyme_control | substrate_blank | reference_control |
| H | NB360_p8_r1 | NB360_p8_r2 | CNP520_p8_r1 | CNP520_p8_r2 | verubecestat_p8_r1 | verubecestat_p8_r2 | compound6_p8_r1 | compound6_p8_r2 | vehicle_control | no_enzyme_control | substrate_blank | reference_control |

## Required separate stages (each with its own reagent needs)

| # | Stage | Status | Reagents needed | Not supplied by BACE kits |
|---:|---|---|---|---|
| 1 | `preflight_solubility_stock_dmso_enzyme_linearity` | `designed_not_executed` | pilot compounds NB360/CNP520/verubecestat (identity/COA verified); DMSO; assay buffer; BACE2 kit AS-72225 + R&D 4097-ASB-020; BACE1 kit AS-71144; assay plates | compound solubility measurement capability; DMSO stock preparation/QC |
| 2 | `pilot_primary_bace2` | `designed_not_executed` | AnaSpec AS-72225 BACE2 kit; R&D Systems 4097-ASB-020 BACE2 enzyme (mandatory add-on); pilot compounds; 96-well plates | none |
| 3 | `pilot_bace1_counter_screen` | `designed_not_executed` | AnaSpec AS-71144 BACE1 kit (includes BACE1 enzyme); pilot compounds; 96-well plates | none |
| 4 | `independent_repeat` | `designed_not_executed` | additional AS-72225 kits; additional R&D 4097-ASB-020 enzyme; additional AS-71144 kits; fresh assay plates; fresh DMSO/substrate/enzyme lots | additional kits/enzyme beyond initial catalog subtotal |
| 5 | `compound_only_autofluorescence` | `designed_not_executed` | pilot compounds; assay buffer; black 96-well plates; DMSO | black plates; compound-only assay buffer plates (no enzyme/substrate) |
| 6 | `free_fluorophore_quench_inner_filter` | `designed_not_executed` | free HiLyte488 or equivalent fluorophore (confirm kit reference quantity); pilot compounds; assay buffer; black plates | quantity of free fluorophore sufficient for a full quench panel must be confirmed/sourced |
| 7 | `absorbance_pre_read` | `designed_not_executed` | pilot compounds; assay buffer; 96-well plates; plate reader absorbance optics | absorbance reader/access |
| 8 | `triton_aggregation_sensitivity` | `designed_not_executed` | pilot compounds; Triton X-100; extra AS-72225/AS-71144 kits or matching enzyme/substrate; R&D 4097-ASB-020 enzyme; extra plates | Triton X-100; extra enzyme/substrate/plates |
| 9 | `time_dependence` | `designed_not_executed` | BACE2 AS-72225 + R&D enzyme; BACE1 AS-71144; pilot compounds; kinetic reader access; extra plates | kinetic reader access |
| 10 | `cathepsin_d_counter_screen` | `designed_not_executed` | cathepsin D enzyme; cathepsin D fluorogenic substrate; matched cathepsin D buffer; reference inhibitor; plates | cathepsin D enzyme; cathepsin D substrate; matched buffer |
| 11 | `orthogonal_lcms_absorbance_confirmation` | `designed_not_executed` | LC-MS method/instrument access or orthogonal absorbance assay; substrate/product standards; compounds; reagents for orthogonal method | LC-MS access/standards or orthogonal absorbance assay |
| 12 | `compound6_expansion_bace2_bace1` | `designed_not_executed` | compound6 exact identity lot with COA; additional AS-72225 + R&D 4097-ASB-020; additional AS-71144; pilot compounds; fresh plates | compound6; additional kits/enzyme/plates |

**Do not claim one kit supports the full program.** Interference controls (compound-only autofluorescence, free-fluorophore quench/inner-filter, absorbance pre-read), +/-0.01% Triton X-100 aggregation sensitivity, time-dependence, cathepsin D counter-screen and orthogonal LC-MS/absorbance follow-up are separate required stages.

## Acceptance and QC gates

- Z' >= 0.5; S/B >= 3.0.
- Replicate CV: duplicate wells <= 25.0%; control wells <= 20.0%.
- Fit: 4PL with 95% CI for IC50 and Hill slope; R^2 >= 0.9; at least 6 valid concentrations.
- No IC50 reported when maximum inhibition < 50.0%; report 'IC50 not determined' with max inhibition.
- Interference: Flag compound-only autofluorescence, free-fluorophore quench/inner-filter or absorbance pre-read if signal differs from matched vehicle/buffer control by >20% or >3 SD; resolve flagged compounds before activity or selectivity claims.
- Aggregation/time: Flag aggregation if +/-0.01% Triton X-100 shifts fitted IC50 >3-fold or changes signal >20%, or if time-dependence/progress curves are non-linear; orthogonal confirmation required before claiming activity or selectivity.
- Orthogonal confirmation is required before any activity or selectivity claim; no selectivity/efficacy/animal-dose claim is made here.

## Raw data and QC schema requirements

- Required files: reader_files, per_well.csv, plate_map.csv, reagent_lot_log.csv, buffer_ph_log.csv, assay_metadata.json, fit_qc_table.csv.
- Required metadata fields: reader_files, per_well_csv, plate_map, enzyme_lot, substrate_lot, reagent_lots, buffer_name, buffer_pH, dmso_percent, assay_timepoints_min, temperature_C, fit_qc_table.
- Fit/QC table fields include IC50, 95% CI, Hill slope, Z', S/B, CV, interference/aggregation/time-dependence flags and QC status.

## UNSENT RFQ templates

> **STATUS: UNSENT — DO NOT SEND WITHOUT OWNER APPROVAL.** `quotes_sent=0`; `vendor_contacted=false`. These are templates only; no message has been sent and no account created.

### UNSENT RFQ-A — compound6 exact identity / COA / purity / lead time

```text
STATUS: UNSENT — DO NOT SEND WITHOUT OWNER APPROVAL
To: [Aladdin / MCE / BOC Sciences vendor contact — obtain via owner-approved channel]
Subject: UNSENT quote request — exact small-molecule beta-Secretase Inhibitor III / compound6

Please confirm supply of the exact small molecule below. We are NOT requesting the peptide product Calbiochem/Millipore 565780 (MW 963.09).
  Name: compound6 (beta-Secretase Inhibitor III small molecule)
  CAS: 2760674-85-7
  InChIKey: LQVIUEMPEFSVOL-CPRIZNHFSA-N
  PubChem CID: 162366968
  PDB ligand: 0QQ
  Molecular weight: 434.468
  Required form: exact structure; do not substitute a salt form without written confirmation.

Please provide:
1. Catalog number, pack size (e.g., 5 mg or 100 mg), list price and formal quote in USD.
2. Certificate of Analysis (COA) and numeric purity (HPLC/LC-MS; NMR if available) for the lot.
3. Identity confirmation (exact InChIKey/structure) and storage conditions.
4. Current availability, lead time, shipping cost and any institutional-purchaser requirement.
5. Confirmation that the offering is not the peptide (Calbiochem/Millipore 565780, MW 963.09).
```

### UNSENT RFQ-B — CRO BACE2 assay method / interference / raw-data terms

```text
STATUS: UNSENT — DO NOT SEND WITHOUT OWNER APPROVAL
To: [CRO BACE2 assay contact — custom BACE2 inquiry; no public BACE2 standard price found]
Subject: UNSENT quote request — BACE2 biochemical assay with method, interference controls and raw data

Please quote a BACE2 biochemical assay for 3-4 compounds with matched BACE1 counter-screen follow-up.
Required method and data terms:
- Recombinant human BACE2 enzyme source/catalog/lot, substrate, buffer identity, buffer pH, DMSO <=1% constant, time/temp.
- 8-point 3-fold dilution series in duplicate; top nominal 10 uM only after solubility/stock feasibility; vehicle, no-enzyme, substrate blank and reference inhibitor controls.
- QC/acceptance: Z' >= 0.5, S/B >= 3, predefined replicate CV thresholds, 4PL with 95% CI and Hill slope; no IC50 reported when max inhibition <50%.
- Interference/aggregation controls: compound-only autofluorescence, free-fluorophore quench/inner-filter, absorbance pre-read, +/-0.01% Triton X-100 aggregation sensitivity, time-dependence.
- Cathepsin D counter-screen and orthogonal LC-MS or absorbance confirmation options/prices.
- Independent repeat option and raw-data deliverables: reader files, per-well CSV, plate map, enzyme/substrate/reagent lots, buffer/pH, DMSO, time/temp and fit/QC table.
- Total quote USD, timeline, sample shipping requirements, and whether an institutional agreement is required.
```

## Method citations

- M1 fluorescence interference: https://www.ncbi.nlm.nih.gov/books/NBK343429/ — Fluorescence interference, autofluorescence, quench/inner-filter and absorbance controls.
- M2 aggregation: https://www.ncbi.nlm.nih.gov/books/NBK442297/ — Detergent-sensitivity aggregation control design.
- M3 AnaSpec AS-71144 TDS: https://www.anaspec.com/assets/52f62b4a-cb05-4634-b32a-b4845a0b9a40/tds-en-as-71144-sensolyte-520-beta-secretase-bace1-activity-assay-kit-fluorimetric.pdf — BACE1 kit instructions, reference inhibitor and readout.
- M4 AnaSpec AS-72225 TDS: https://www.anaspec.com/assets/c4cfb94d-d3b4-4ab5-86ab-e25b1a68b1fb/tds-en-as-72225-sensolyte-520-beta-secretase-bace2-activity-assay-kit-fluorimetric.pdf — BACE2 kit instructions, no-enzyme status, R&D4097-AS-020 100 ng/well reference.
- M5 aggregation protocol: https://www.nature.com/articles/nprot.2006.77 — +/-0.01% Triton X-100 aggregation sensitivity protocol.

## Limitations

- All activity/status fields are designed_not_executed; measured_ic50_count=0; no selectivity, efficacy or animal-dose claim is made.
- Public listings are observed list prices, not quotes or verified purchasing availability; institutional purchaser/COA/quote confirmation is required.
- BACE2 kit AS-72225 contains NO enzyme; R&D Systems 4097-ASB-020 is mandatory in addition.
- Nominal top 10 uM is gated on solubility and stock/DMSO feasibility; final DMSO is constant and <=1%.
- Kit reference inhibitor quantity for a full curve requires vendor/TDS confirmation; do not assume sufficient material.
- The lower-cost BPS 71656 BACE1 kit is a non-matched Ex/Em 320/405 alternative and is not included in matched-readout subtotals.
- One 20 ug R&D BACE2 vial is nominally only 9.6 ug per 96-well plate at 100 ng/well before dead volume; repeat/expansion quantities are not in the catalog subtotal.

Evidence record access date: 2026-12-22. Evidence entries: 21. All direct vendor URLs are recorded in `public_source_evidence.json`.

