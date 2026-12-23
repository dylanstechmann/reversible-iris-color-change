#!/usr/bin/env python3
"""Deterministic builder for the additive Wave 24 BACE2/PMEL prior-art dossier.

Reads the six preserved Exa research payloads, consolidates search provenance,
deduplicates canonical sources, applies explicit retention filters, and writes
the machine-readable dossier plus its hash-pinned receipt. Standard library only.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import re
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
POLICY_REL = "analysis/bace2_pmel_prior_art_policy.json"
DOSSIER_REL = "research/bace2-pmel-prior-art-2026-12-22"
BUILDER_REL = "analysis/build_bace2_pmel_prior_art.py"
WAVE23_RECEIPT_REL = "analysis/bace-assay-readiness-run-2026-12-22/receipt.json"
WAVE23_RECEIPT_SHA256 = "f803cfe667f20c0026d3237c360ac9b8f5d502c592091a9c7ec0add85f1a2182"
WAVE22_RECEIPT_REL = "analysis/bace-compound-triage-run-2026-12-22/receipt.json"
WAVE22_RECEIPT_SHA256 = "725611cdfb84abab3464f309e59eaa69efb206ac4e75f3bc3dc064c864ef92fc"
DATE = "2026-12-22"
BRANCH = "wave24-bace2-pmel-prior-art-2026-12-22"
BASE_COMMIT = "356da59dd436ed6db70d7f212fe6465d035e9164"
STATUS = "BACE2_PMEL_PRIOR_ART_REVIEWED_NO_NEW_EXPERIMENTS"

PAYLOAD_FILES = (
    "exact-compounds.json",
    "mechanism.json",
    "ocular-clinical.json",
    "alternatives.json",
    "patents-trials.json",
    "validation.json",
)

WORKSTREAM_PRIORITY = (
    "validation",
    "exact-compounds",
    "mechanism",
    "ocular-clinical",
    "alternatives",
    "patents-trials",
)

DOI_DISPLAY = {
    "10.1056/nejmoa1706441": "10.1056/NEJMoa1706441",
    "10.1056/nejmoa1812840": "10.1056/NEJMoa1812840",
    "10.3233/jad-200735": "10.3233/JAD-200735",
    "10.1172/jci170550": "10.1172/JCI170550",
}

URL_OVERRIDES = {
    "nct:NCT01739348": "https://www.clinicaltrialsregister.eu/ctr-search/trial/2011-003151-20/results",
    "patent:US20260286365A1": "https://patents.google.com/patent/US20260286365A1/en",
    "patent:US6359001B1": "https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/6359001",
    "patent:US9744237B2": "https://patents.google.com/patent/US9744237B2/en",
}

ALTERNATE_URLS = {
    "nct:NCT01739348": "https://clinicaltrials.gov/study/NCT01739348; https://www.nature.com/articles/srep21917",
    "patent:US20260286365A1": "https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/20260286365",
    "patent:US6359001B1": "https://patents.google.com/patent/US6359001B1/en",
    "patent:US9744237B2": "https://patents.google.com/patent/US9744237B2/en",
}

EXCLUSIONS = {
    "patent:US20110280909A1": "low_quality_prophetic_anecdotal_no_measured_endpoint",
    "doi:10.1002/alz.14237": "off_topic_no_pigment_or_ocular_endpoint",
    "pmid:31670965": "generic_non_BACE_specific_melanin_binding_context",
}

SOURCE_OVERRIDES: dict[str, dict[str, str]] = {
    "doi:10.1038/srep21917": {
        "model_n": "C57BL/6J and APP-transgenic (APP51/APP23/APPPS1) mice; Bace1-/- and Bace2-/- mice; B16-F0 and human MNT-1 melanocytes; Bace2-/- eye histology n=14 (7/8 males and 3/6 females affected); eye EM substudy n=1 vehicle and n=2 treated",
        "route_dose_duration": "Oral NB-360 20 or 100 umol/kg/day for 5 days to 6 months; eye substudy 100 umol/kg/day for 6 weeks in adult female wild-type APP51-line C57BL/6 mice; cell assays 24 h to 9 days with washout; hair washout ~100 days",
        "measured_outcome": "BACE2 processes PMEL17; NB-360 caused dose-dependent hair depigmentation; constitutive Bace2-/- reduced iris and ciliary-body melanin and produced focal choroid melanin thinning (7/8 males, 3/6 females) with RPE normal in Shimshek (discordant with Rochin 2013); six-week adult oral NB-360 did not change uveal melanin, retinal thickness, RPE lysosomal/lipofuscin markers, or RPE/Bruch ultrastructure. This is not adult drug-induced iris lightening.",
        "iris_specificity": "Direct mouse iris/ciliary-body and choroid histology in Bace2-/-; drug-treated uvea assessed but iris not separately quantified.",
        "reversibility": "Hair depigmentation persisted >100 days (>2 hair cycles); plucked grey hair regrew black. Shimshek tested 3-day NB-360 exposure, 3-day exposure plus a 6-day washout (which recovered), and 9-day exposure (melanin ~40% of control); no 9-day washout arm was tested. No iris-specific recovery test.",
        "ocular_safety": "No RPE/Bruch ultrastructural change or lipofuscin in 6-week NB-360 mice (eye EM n=1 vehicle/n=2 treated); no retinal thickness change; no ERG or visual-function test; ~5% body-weight increase at 100 umol/kg.",
        "limitations": "Mouse histology, not human iris color; eye EM only n=1 vehicle and n=2 treated; 6-week high-dose adult substudy in one APP51-line female wild-type strain; iris not separately quantified in drug-treated mice; constitutive/germline knockout; iris histology at 5-6 months; studies do not distinguish developmental from adult-maintenance effects; Shimshek reported no RPE change and no visible fur-color difference, discordant with Rochin 2013 abnormal RPE/skin melanosomes (unresolved discordance); 10/14 examined were affected.",
        "supporting_quote": "In the eye, changes were observed only in the pigmented uvea structures that consisted of focal areas of thinning of the choroid melanin and reduced melanin in the iris and ciliary body in 7 out of 8 males and 3 out of 6 females analyzed (Fig. 3B). | In particular, the melanin pigments in the uvea and thickness of the retina was unchanged in NB-360 treated animals (female wildtype C57BL/6 mice of the APP51 line) for 6 weeks compared to controls and there was no sign of lysosomal perturbation, lipofuscin accumulation or other changes in the RPE (Supp. Fig. 6).",
    },
    "doi:10.1073/pnas.1220748110": {
        "model_n": "C57BL/6 Bace2-/- and Bace1-/- mice; human MNT1 melanoma cells; recombinant PMEL/BACE2; mouse eye/RPE at 3 months n=4",
        "route_dose_duration": "Germline Bace2 knockout; BACE2 siRNA (~75% depletion), overexpression/rescue, recombinant biochemistry; no drug dosing",
        "measured_outcome": "BACE2 directly cleaves PMEL to form the melanosome amyloid matrix; Bace2-/- but not Bace1-/- mice had a silvery coat and abnormal RPE/skin melanosome morphology (47% vs 29% round RPE profiles; >80% skin melanosomes abnormal); MNT1 siRNA reduced fibrillar stage II/III melanosomes 3-fold and CTF 60%; BACE2 re-expression rescued CTF. No iris endpoint; RPE/skin abnormalities are discordant with Shimshek 2016 (no RPE change/no visible fur-color difference; unresolved discordance).",
        "iris_specificity": "No iris measurement; eye evidence is RPE and skin melanosome ultrastructure, not iris pigment.",
        "reversibility": "No washout; BACE2 re-expression rescued PMEL CTF in depleted MNT1 cells; constitutive/germline knockout.",
        "ocular_safety": "Abnormal RPE melanosome morphology; no visual function or iris data; total melanin after siRNA was not significantly reduced in MNT1.",
        "limitations": "RPE not iris; human melanoma cell line; constitutive/germline knockout; small mouse n; no human iris-color endpoint; Rochin reported abnormal RPE/skin melanosomes whereas Shimshek 2016 reported no RPE change and no visible fur-color difference (unresolved discordance).",
        "supporting_quote": "Consistently, morphological analysis by conventional EM of the retinal pigment epithelium (RPE) and skin melanocytes of Bace2-/- mice revealed abnormal melanosome morphology (Fig. 1 B and Fig. S1 D), particularly in the RPE, in which melanosomes form during a limited developmental period.",
    },
    "doi:10.14283/jpad.2016.119": {
        "model_n": "Long-Evans rats N=68; Beagle dogs N=36 (13 weeks young), N=64 (39 weeks), N=32 (older 13 weeks); human epidermal melanocytes and reconstituted epidermis; Phase 1 Part 2 patients N=16",
        "route_dose_duration": "Oral AZD3293 (lanabecestat) 13-39 weeks in rats/dogs; humans up to 150 mg/day for 12 days (13 doses over 14 days); 4-13 week animal recovery",
        "measured_outcome": "Species-specific depigmentation confined to skin, hair and oral mucosa in rats/dogs with no effects on other pigmented tissues including eyes/RPE; full microscopic recovery and at least partial macroscopic recovery by 12 weeks; no human skin melanin or morphology change after short Phase 1 exposure (n=16); no iris endpoint.",
        "iris_specificity": "Other pigmented tissues including eyes/RPE examined histologically; iris not separately quantified or imaged.",
        "reversibility": "Animal skin/hair/mucosal depigmentation reversible: full microscopic recovery and at least partial macroscopic recovery by the 12-week recovery period; human recovery not tested because no pigment change occurred.",
        "ocular_safety": "Ocular histology/ophthalmology in rats and dogs showed no depigmentation or other changes outside skin/hair/oral mucosa; no iris-specific pigment measurement; no human ocular data reported.",
        "limitations": "No iris endpoint; human exposure short (12/14 days, n=16); species-specific animal toxicity; industry-sponsored.",
        "supporting_quote": "Depigmentation in rats and dogs was limited to skin, hair, and mucosa with no effects on other pigmented tissues. | Full recovery of melanization was observed at the microscopic (cellular) level and at least partial recovery was seen in the macroscopic appearance of animals by the end of the 12-week recovery period in both rats and dogs.",
    },
    "doi:10.1001/jamaneurol.2019.3988": {
        "year": "2020",
        "model_n": "AMARANTH N=2,218 randomized; DAYBREAK-ALZ N=1,722 randomized; humans with early AD or mild AD dementia",
        "route_dose_duration": "Oral lanabecestat 20 or 50 mg once daily; planned 104 weeks (AMARANTH) or 78 weeks (DAYBREAK-ALZ); terminated early for futility",
        "measured_outcome": "Hair color changes in AMARANTH 2.0% (15/736, 20 mg) and 2.9% (21/735, 50 mg) vs 0.1% (1/738) placebo; DAYBREAK-ALZ 0.3% (2/588) and 2.6% (15/568) vs 0; targeted hair hypopigmentation 3.8% (19/497) at 50 mg vs 1.0% (5/494) placebo; eye examinations performed but no numerical iris or ocular pigment outcome reported.",
        "iris_specificity": "Human hair-color adverse events only; no iris or eye-color endpoint.",
        "reversibility": "No formal hair-color recovery/washout assessment; no ocular/iris recovery result.",
        "ocular_safety": "Eye examinations included among safety assessments; no ocular signal or numerical ocular results reported in main trial paper; no iris imaging.",
        "limitations": "No iris/ocular pigment endpoint; hair color is a MedDRA preferred term without melanin quantification; trials terminated early; no recovery data.",
        "supporting_quote": "In DAYBREAK-ALZ, in which greater than expected hair graying or whitening was specifically queried as part of the dermatological examination, treatment-emergent hair hypopigmentation was greater in the 50-mg lanabecestat group (3.8% [19 of 497]) compared with the placebo group (1.0% [5 of 494]).",
    },
    "doi:10.15252/emmm.201809316": {
        "model_n": "C57BL/6 mice n=8/group (8-week hair study); rats/dogs including 9-month dog toxicology; 335 healthy human participants exposed across five early studies including a 3-month Phase 2a",
        "route_dose_duration": "Oral CNP520; mice 8 weeks at doses giving >90% brain Abeta40 reduction; long-term rat/dog toxicology including 9 months in dogs; humans up to 3 months (Phase 2a up to 85 mg)",
        "measured_outcome": "CNP520 showed no hair depigmentation and no histopathologic changes in hair follicle, choroid or RPE in mice despite only 3-fold BACE1/BACE2 selectivity; no depigmentation or retinal degeneration in long-term rat/dog studies including 9-month dogs; no ophthalmological alterations (visual acuity/visual field only) in 335 exposed healthy adults; no iris endpoint. Skin exposure was lower than NB-360 (free skin concentration/BACE2 IC50 ~1.6-4.6 vs 17-114 for NB-360).",
        "iris_specificity": "No iris-specific endpoint; choroid/RPE histopathology and human visual acuity/visual field only.",
        "reversibility": "No treatment-related pigment/eye change to reverse; no iris recovery tested.",
        "ocular_safety": "No retinal degeneration or RPE/choroid histopathology in animals; human ophthalmology (visual acuity/visual field) normal; not absolute BACE1 specificity (only 3-fold over BACE2).",
        "limitations": "Only 3-fold BACE1/BACE2 selectivity; lower skin distribution than NB-360; no iris imaging/histology; early human exposure short (~3 months) and ophthalmology limited to visual acuity/visual field; industry-sponsored.",
        "supporting_quote": "Neither did we observe any changes in other pigmented organs (hair follicle, choroid, and retina pigmented epithelium evaluated by histopathology). | No alterations were found during the ophthalmological evaluation (assessed by visual acuity and visual field). | Although CNP520 displays only a threefold selectivity for BACE-1 over BACE-2 in vitro, long-term treatment did not result in hair depigmentation in mice or dogs.",
    },
    "doi:10.1056/NEJMoa1706441": {
        "identifiers": "DOI:10.1056/NEJMoa1706441; PMID:29719179; NCT:NCT01739348",
        "model_n": "NEJM primary report: N=1,958 randomized (653 at 12 mg, 652 at 40 mg, 653 placebo); mild-to-moderate Alzheimer's disease",
        "route_dose_duration": "Oral verubecestat 12 or 40 mg/day for 78 weeks; terminated early for futility",
        "measured_outcome": "No cognitive or functional benefit; hair-color change 1.8% (12) and 2.5% (16) vs 0% placebo; no iris endpoint; ocular outcomes reported separately.",
        "iris_specificity": "No iris endpoint; hair-color adverse event only.",
        "reversibility": "No washout or recovery assessment reported.",
        "ocular_safety": "Ocular safety not reported in the primary report; companion safety/OCT analyses published separately; hair-color changes and other adverse events reported.",
        "limitations": "No iris/ocular-pigment endpoint; terminated early; hair color is adverse-event reporting, not melanin quantification.",
        "supporting_quote": "Hair-color change | 12 (1.8) | 16 (2.5) | 0 | Treatment-related adverse events included hair-color change.",
    },
    "doi:10.1186/s13195-019-0520-1": {
        "model_n": "Safety analysis: N=1,957 treated; EPOCH mild-to-moderate Alzheimer's disease",
        "route_dose_duration": "Oral verubecestat 12 or 40 mg/day for 78 weeks",
        "measured_outcome": "Hair-color change 1.8% and 2.5% vs 0%; skin hypopigmentation composite 2.5%/2.5% vs 2.1% with no difference; comprehensive dermatologic and ophthalmologic exams showed no significant aggregate treatment effects; no iris-specific numerical result reported.",
        "iris_specificity": "No iris-specific endpoint or result; aggregate ophthalmic exam statement only.",
        "reversibility": "No formal recovery analysis.",
        "ocular_safety": "Comprehensive ophthalmic exams showed no significant treatment effects; detailed ophthalmological report deferred; no iris quantification.",
        "limitations": "Provides only an aggregate ophthalmological statement, not iris-specific numbers or endpoints; separate ophthalmology report was not located; trial terminated early.",
        "supporting_quote": "The ophthalmological findings will be the subject of a separate report, but there were no significant treatment effects. | Hair color change was reported in 1.8% and 2.5% of participants on verubecestat 12 mg and 40 mg, respectively, versus no participants on placebo.",
    },
    "doi:10.1056/NEJMoa1812840": {
        "model_n": "N=1,454 enrolled; 485/484/485 assigned; prodromal Alzheimer's disease",
        "route_dose_duration": "Oral verubecestat 12 or 40 mg/day for 104 weeks; terminated for futility",
        "measured_outcome": "CDR-SB worsened at 40 mg; hair-color change 2.5% (12/483) at 12 mg and 5.0% (24/484) at 40 mg vs 0% placebo; no iris endpoint.",
        "iris_specificity": "No iris endpoint; hair-color adverse event only.",
        "reversibility": "No washout or recovery assessment reported.",
        "ocular_safety": "Not reported in the primary report.",
        "limitations": "No iris/ocular pigment endpoint; early futility termination; no recovery data.",
        "supporting_quote": "A change in hair color was observed in both the 12-mg group (2.5%) and the 40-mg group (5.0%) but not in the placebo group.",
    },
    "doi:10.3233/JAD-200735": {
        "model_n": "N=1,785 EPOCH participants with mild-to-moderate Alzheimer's disease",
        "route_dose_duration": "Oral verubecestat 12 or 40 mg/day for 78 weeks",
        "measured_outcome": "No significant treatment difference in retinal thickness, RPE metrics, macular RNFL, central subfield thickness or macular volume vs placebo; no iris measurement.",
        "iris_specificity": "Retina/RPE only; no iris endpoint or imaging.",
        "reversibility": "Not applicable; no washout assessment.",
        "ocular_safety": "No adverse retinal thickness effect; does not assess iris melanin or visual function.",
        "limitations": "Exploratory structural OCT only; retina not iris; OCT cannot assess iris melanin; disease and treatment limited to 78 weeks.",
        "supporting_quote": "Verubecestat did not significantly alter retinal thickness during the trial compared with placebo.",
    },
    "nct:NCT01739348": {
        "identifiers": "NCT:NCT01739348; EudraCT:2011-003151-20; Sponsor protocol:MK-8931-017-10",
        "model_n": "Registry Part I: 2,211 randomized/2,210 treated; NEJM primary report: 1,958 randomized (653 at 12 mg, 652 at 40 mg, 653 placebo); safety analysis: 1,957 treated; 78 weeks Part I plus optional Part II extension",
        "route_dose_duration": "Oral verubecestat 12 mg or 40 mg daily (initial 60 mg arm later dropped); 78 weeks",
        "measured_outcome": "Protocol Amendment 05 (24 Jun 2013) added ophthalmologic assessments to monitor the iris and potential complications of iris pigment loss; Amendment 10 (19 Feb 2015) discontinued iris and intraocular-pressure monitoring; Amendment 13 (6 May 2015) discontinued ophthalmic monitoring. No numerical iris-specific outcome was reported.",
        "iris_specificity": "Protocol-level iris monitoring only; no numerical iris result found.",
        "reversibility": "Not reported; iris recovery not assessed.",
        "ocular_safety": "Monitoring discontinuation proves neither safety nor harm; no iris-specific result; aggregate ophthalmic statements are in separate publications.",
        "limitations": "Protocol/monitoring history is not an outcome report; no iris measurements, grading or images retrieved; stopping of iris/IOP monitoring limits later ascertainment; reasons not stated beyond amendment purpose.",
        "supporting_quote": "24 June 2013 Amendment 05: The primary purpose of this amendment was to add ophthalmologic assessments to monitor the iris and potential complications of iris pigment loss in the Safety and Main Cohorts. | 19 February 2015 Amendment 10: The primary purpose of this amendment was to: 1) discontinue iris and intraocular pressure monitoring; and 2) remove routine MRI safety monitoring in response to updated Food and Drug Administration (FDA) guidance. | 06 May 2015 Amendment 13: The primary purpose of this amendment was to discontinue ophthalmic monitoring and remove opthamology-related exclusion criteria for new participants at the recommendation of the eDMC.",
    },
    "doi:10.1021/acs.jmedchem.1c00359": {
        "model_n": "In vitro BACE1/BACE2 assays, cocrystal structures and in vivo Abeta reduction; species and n not reported in accessible abstract",
        "route_dose_duration": "Preclinical medicinal chemistry; dose and duration not reported in accessible abstract",
        "measured_outcome": "Compound 6 (CAS 2760674-85-7) is a fused-pyridine BACE1-selective inhibitor with high selectivity over BACE2 through 10s-loop interactions and significant in vivo Abeta reduction; no pigmentation, ocular, recovery or clinical outcome was retrieved.",
        "iris_specificity": "No iris or pigment endpoint.",
        "reversibility": "None reported.",
        "ocular_safety": "None reported; no ocular study retrieved.",
        "limitations": "Accessible abstract and landing page only; full text and SI paywalled; no compound-6 pigmentation, ocular, recovery or clinical study found; CAS mapping is from the prompt and other papers use compound 6 for unrelated molecules.",
        "supporting_quote": "Recent evidence points to the importance of avoiding BACE2 inhibition along with careful dose titration. | By leveraging the difference, we designed fused pyridine analogues that could reach the 10s loop, leading to 6 with high selectivity and significant Abeta reduction.",
    },
    "doi:10.1093/hmg/ddy429": {
        "model_n": "Two PDS/PG pedigrees; three PDS/PG cohorts n=394; HeLa PMEL processing; zebrafish pmela",
        "route_dose_duration": "Germline heterozygous rare PMEL missense variants; no treatment",
        "measured_outcome": "Nine heterozygous non-synonymous PMEL variants in 13 PDS/PG patients; five altered PMEL processing and pseudomelanosome fibrils; a pigment-dispersion/pigmentary-glaucoma disease phenotype, not normal iris-color modulation.",
        "iris_specificity": "Iris pigment-dispersion/pigmentary-glaucoma disease phenotype; no normal eye-color association.",
        "reversibility": "Germline variants; no treatment or reversal tested.",
        "ocular_safety": "Pigment dispersion and pigmentary glaucoma; disease mechanism not drug safety.",
        "limitations": "Rare disease phenotype rather than normal iris-color trait/GWAS; small families and reduced penetrance; HeLa not iris melanocytes; zebrafish developmental phenotype.",
        "supporting_quote": "We used whole exome sequencing of two independent pedigrees to identify two premelanosome protein (PMEL) variants associated with heritable PDS/PG. | While PMEL mutations have previously been shown to cause pigmentation and ocular defects in animals, this research is the first report of mutations in PMEL causing human disease.",
    },
    "doi:10.1016/j.devcel.2018.04.025": {
        "model_n": "Zebrafish bace2hu3332, ZMEL1 melanoma cells, dct:Bace2 rescue; no iris",
        "route_dose_duration": "Genetic bace2 nonsense allele, morpholino, BACE2 inhibitor PF-06663195 and dct-driven rescue; zebrafish to 108 hpf",
        "measured_outcome": "BACE2 cleaves the insulin receptor and restrains PI3Kgamma/mTOR; bace2 loss caused hyperdendritic, hyperproliferative, hypermigratory melanophores; Pmela is also cleaved but pmela knockout/knockdown did not phenocopy overgrowth; transgenic Bace2 and pathway inhibitors rescued; no iris or ocular measurement.",
        "iris_specificity": "Zebrafish melanophore patterning/morphology; no iris.",
        "reversibility": "Transgenic Bace2 rescue and chemical pathway rescue; inhibitor effect persisted after washout to 108 hpf.",
        "ocular_safety": "No ocular endpoint; non-PMEL substrate liability.",
        "limitations": "Zebrafish pigment patterning not mammalian iris; insulin-receptor mechanism not tested in iris; inhibitor selectivity.",
        "supporting_quote": "This suggests a Pmel-independent role for Bace2 in melanophore patterning and morphology.",
    },
    "doi:10.1172/JCI170550": {
        "model_n": "Bace2 KO, Bace1 KO and double-KO mice; human lymphatic endothelial cells; zebrafish; NHP and human plasma",
        "route_dose_duration": "Genetic BACE2 deficiency/inactivation; no drug dosing",
        "measured_outcome": "Plasma VEGFR3 was ~8-fold lower in Bace2 KO vs WT, not Bace1 KO; BACE2 inactivation reduced VEGFR3 shedding, increased full-length VEGFR3 signaling and enhanced lymphatic endothelial migration in zebrafish; no ocular endpoint.",
        "iris_specificity": "No iris endpoint.",
        "reversibility": "Not reported.",
        "ocular_safety": "No ocular endpoint; vascular/lymphatic safety substrate and plasma pharmacodynamic marker.",
        "limitations": "Vascular/lymphatic rather than ocular; no iris; genetic KO rather than clinical inhibitor.",
        "supporting_quote": "a single protein, the receptor tyrosine kinase (RTK) VEGFR3, showed a significant, approximately 8-fold reduction in Bace2-KO compared with WT plasma",
    },
    "doi:10.1038/ncomms13042": {
        "model_n": "Human ARPE-19 RPE cells; rats n=4-6/cohort; dogs n=2; BACE1 KO mice; BACE inhibitors including PF-9283",
        "route_dose_duration": "Daily systemic dosing for 7-29 days; PF-9283 80 mg/kg/day in rats; route not stated in excerpt",
        "measured_outcome": "BACE1-knockout mice had normal retinal histology; Cathepsin D was the principal off-target in live RPE cells; cellular CatD occupancy predicted RPE autofluorescent granules and retinal toxicity; >80% CatD inhibition for 14 days was associated with ocular toxicity; BACE1/BACE2 inhibition did not correlate; CatD-sparing inhibitors had no findings at 29 days. This is RPE/retinal toxicity, not iris, and does not equal iris or functional safety.",
        "iris_specificity": "No iris endpoint; RPE/retina only.",
        "reversibility": "No recovery arm; avoiding CatD inhibition prevented toxicity over 14-29 days.",
        "ocular_safety": "RPE autofluorescent granules and retinal toxicity; cathepsin-D off-target mechanism; not BACE2-specific.",
        "limitations": "Exploratory toxicology with small n; focus on BACE1 inhibitors and other compounds; not iris; other off-targets not excluded.",
        "supporting_quote": "Taken together, our findings designate off-target inhibition of CatD as a principal driver of ocular toxicity for BACE1 inhibitors. | Overall, our results suggest that effecting >80% CatD inhibition for 14 days leads to ocular toxicity.",
    },
    "pmid:9986745": {
        "model_n": "Human uveal melanocytes from 5 brown and 3 brown-blue iris strains; n=8 cell strains",
        "route_dose_duration": "In vitro alpha-methyl-tyrosine 10^-5 M with latanoprost 10^-7 to 10^-5 M; duration not reported in abstract",
        "measured_outcome": "Latanoprost increased melanin and tyrosinase activity; alpha-methyl-tyrosine completely prevented latanoprost-induced stimulation of melanin production in uveal melanocytes derived from both iris colors. This attenuates induced melanogenesis; it does not establish reversal of established adult pigment.",
        "iris_specificity": "Cultured human iris melanocytes; indirect (no iris tissue or color).",
        "reversibility": "Not tested; no washout.",
        "ocular_safety": "Not assessed.",
        "limitations": "Cell-only, no iris tissue or color, abstract-level data, no in vivo validation, no recovery or safety data; same dataset underlies US6359001.",
        "supporting_quote": "The adding of alpha-methyl-p-tyrosine completely prevented latanoprost-induced stimulation of melanin production in uveal melanocytes derived from irides of both colors.",
    },
    "doi:10.1016/j.heliyon.2022.e11485": {
        "model_n": "12 pigmented rabbits, n=3 per group (pink, red, blue, green); split-eye design",
        "route_dose_duration": "Topical latanoprost nightly then alpha-methyl-DL-tyrosine 0.5%, 1% or 2% 5 min later; 6 months; no washout",
        "measured_outcome": "Blue group co-treated iris melanin 9.560+/-0.750 vs latanoprost-only 13.730+/-1.062 µg/g, p=0.022; red and pink differences not significant. Inhibitor-only green group had an observer-reported decrease, but chemical melanin was 9.932 vs 10.287 µg/g (p=0.099); no untreated control, baseline tissue melanin, or washout. Attenuates induced iris hyperpigmentation; does not establish reversal of established adult pigment; n=3/group.",
        "iris_specificity": "Direct intact rabbit iris chemical melanin (NaOH/OD475), photographs and histology.",
        "reversibility": "No washout; rabbits sacrificed at 6 months; no recovery phase.",
        "ocular_safety": "No stromal malignancy, hemorrhage, mitosis, inflammation or atypical melanocytes; occasional mild hyperemia and corneal haze; inhibitor-only green group had lethargy, anorexia, rough dry skin and ataxia; premature births in latanoprost groups.",
        "limitations": "n=3/group; no baseline tissue melanin; paired eyes receive different treatment; observer grading not clearly masked; abstract/table value discrepancy (3.730 vs 13.730 µg/g); no recovery; no human data.",
        "supporting_quote": "The alpha-methyl-DL-tyrosine significantly inhibited latanoprost-induced iridal pigmentation without causing any histopathological changes at a 2% dose.",
    },
    "patent:US20260286365A1": {
        "model_n": "Ex vivo mouse iris explants n=9 (6 OCA2 siRNA, 3 scrambled); B16-F10 cells",
        "route_dose_duration": "Ex vivo 50 or 100 nM OCA2 siRNA with Lipofectamine RNAiMAX, transfections days 1, 4, 8 and 11; imaging/histology day 14",
        "measured_outcome": "Ex vivo mouse iris n=9 (6 OCA2 siRNA, 3 scrambled): OCA2 siRNA produced a larger iris color-saturation change and histologically less-pigmented irises; displayed group means 48.30 to 67.19 and 49.42 to 52.90 imply +39.1% and +7.0%, whereas +41.31% and +10.78% are reported mean individual changes (not a ratio of group means); no iris chemical melanin (a separate B16-F10 chemical assay exists), no p-value, and no in-vivo experiment; in-vivo examples are prophetic.",
        "iris_specificity": "Direct ex vivo mouse iris image/histology; not in vivo or human.",
        "reversibility": "Only asserted: gradual return to original hue if treatment stopped; not experimentally tested; day-14 irises remained on treatment.",
        "ocular_safety": "Explant viability maintained with no significant group difference; no in vivo ocular safety data.",
        "limitations": "Patent application, tiny ex vivo iris n=9, image-based endpoint not straightforwardly lightness, no iris chemical melanin or statistics, no recovery, no in-vivo experiment; separate B16-F10 chemical assay exists; in-vivo examples are prophetic; percentages mix group-mean ratios and mean individual changes.",
        "supporting_quote": "If the treatment is significantly reduced or halted, melanocytes in the iris regain their ability to synthesize melanin, initiating a gradual return to the iris original hue.",
    },
    "doi:10.1177/0192623314553804": {
        "model_n": "Sprague-Dawley rats; BACE1-knockout rats had normal retinal morphology; BACE1-inhibitor rats n not stated in abstract",
        "route_dose_duration": "Daily dosing for 1 month followed by 2-month treatment-free recovery; route and dose not stated in abstract",
        "measured_outcome": "BACE1-knockout rats had normal retinal morphology, whereas BACE1-inhibitor rats showed RPE autofluorescent granules by day 5 (no light-microscopic neuroretinal or ophthalmoscopic change at day 28), ERG changes by day 14 (before histologic photoreceptor loss), and outer-nuclear-layer thinning after a two-month treatment-free recovery.",
        "reversibility": "Post-treatment progression: retinal thinning/photoreceptor loss became significant during the two-month treatment-free recovery after dosing stopped; no reversal.",
        "limitations": "Abstract-level detail; no n, dose or route; single compound; off-target mechanism inferred; no iris or inflammation assessment; post-treatment progression during recovery.",
    },
    "doi:10.1002/emmm.201101084": {
        "model_n": "Bace1-/-, Bace2-/- and double-knockout mice; primary human RPE; laser-induced choroidal neovascularization mice; mice n=4-6/group; knockout ages 4-12 months; in vitro n=6",
        "route_dose_duration": "Genetic knockout; intravitreal BACE1 inhibitor IV or BACE1 siRNA in mice; in vitro 0.5-10 uM inhibitor",
        "measured_outcome": "Cai 2012 reported retinal thinning, RPE atrophy/thinning, increased lipofuscin, reduced retinal vascular density and reduced photopic ERG with unchanged scotopic ERG in Bace1-/- mice; intravitreal BACE1 inhibitor IV or siRNA increased choroidal neovascularization and siRNA increased lipofuscin in some RPE; Bace2-/- had disrupted choroid, 1.5-fold lipofuscin and milder neural-retinal changes. Other BACE1 knockout rodent studies reported normal retinal histology; the retinal evidence is contested.",
        "iris_specificity": "Direct animal eye morphology/function and local-delivery study; no iris endpoint",
        "reversibility": "Bace1-/- retinal pathology did not progress after 4 months of age; no reversal experiments",
        "ocular_safety": "Retinal degeneration and neovascularization in animal models; contested by other BACE1 KO rodent studies reporting normal retinal histology",
        "limitations": "Constitutive/germline knockouts; conflicting BACE1-/- retinal findings across studies; in vivo inhibitor dose not specified; no iris data",
    },
    "doi:10.12659/MSM.895086": {
        "reversibility": "Persistent at the 60-day endpoint; no longer follow-up or recovery phase; permanence not established.",
        "limitations": "Rabbit only; small n; 60-day endpoint with no longer follow-up; histologic score not chemical melanin; cosmetic laser and destructive; permanence not established.",
    },
}


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def json_bytes(data: Any) -> bytes:
    return (json.dumps(data, indent=2, sort_keys=True, ensure_ascii=False) + "\n").encode("utf-8")


def csv_bytes(rows: list[dict[str, Any]], fieldnames: list[str]) -> bytes:
    handle = io.StringIO(newline="")
    writer = csv.DictWriter(handle, fieldnames=fieldnames, lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow({key: row.get(key, "") for key in fieldnames})
    return handle.getvalue().encode("utf-8")


def load_payloads(dossier: Path) -> dict[str, dict[str, Any]]:
    payloads: dict[str, dict[str, Any]] = {}
    for name in PAYLOAD_FILES:
        path = dossier / "payloads" / name
        if not path.is_file():
            raise FileNotFoundError(path)
        payloads[name] = json.loads(path.read_text(encoding="utf-8"))
    return payloads


def normalize_doi(doi: str) -> str:
    cleaned = doi.strip().rstrip(").,;")
    key = cleaned.lower()
    return DOI_DISPLAY.get(key, cleaned)


def extract_ids(record: dict[str, Any]) -> dict[str, Any]:
    dois: list[str] = []
    pmids: list[str] = []
    pmcids: list[str] = []
    ncts: list[str] = []
    patents: list[str] = []
    eudracts: list[str] = []

    ids = record.get("ids")
    if isinstance(ids, dict):
        if ids.get("doi"):
            dois.append(normalize_doi(str(ids["doi"])))
        if ids.get("pmid"):
            match = re.search(r"\d+", str(ids["pmid"]))
            if match:
                pmids.append(match.group(0))
        if ids.get("pmcid"):
            match = re.search(r"PMC\d+", str(ids["pmcid"]))
            if match:
                pmcids.append(match.group(0))
        if ids.get("nct"):
            values = ids["nct"] if isinstance(ids["nct"], list) else [ids["nct"]]
            for value in values:
                ncts.extend(re.findall(r"NCT\d+", str(value)))
        if ids.get("eudract"):
            eudracts.append(str(ids["eudract"]).strip())
        for key in ("patent", "patents"):
            if ids.get(key):
                values = ids[key] if isinstance(ids[key], list) else [ids[key]]
                for value in values:
                    patents.extend(re.findall(r"US\d+[A-Z]\d+|US\d+A\d+", str(value)))

    texts: list[str] = []
    for key in ("ids", "doi_pmid", "doi_pmid_nct", "id", "url"):
        value = record.get(key)
        if isinstance(value, str):
            texts.append(value)
    combined = " ".join(texts)
    for value in re.findall(r"10\.\d{4,9}/[^\s;,|]+", combined):
        dois.append(normalize_doi(value))
    for match in re.finditer(r"(?i)PMID[:\s]*(\d+)", combined):
        pmids.append(match.group(1))
    for value in re.findall(r"PMC\d+", combined):
        pmcids.append(value)
    for value in re.findall(r"NCT\d+", combined):
        ncts.append(value)
    for value in re.findall(r"US\d+[A-Z]\d+|US\d+A\d+", combined):
        patents.append(value)
    for match in re.finditer(r"EudraCT[:\s]*([\d-]+)", combined):
        eudracts.append(match.group(1).strip())

    def unique(values: list[str]) -> list[str]:
        seen: set[str] = set()
        output: list[str] = []
        for value in values:
            if value and value not in seen:
                seen.add(value)
                output.append(value)
        return output

    return {
        "doi": unique(dois),
        "pmid": unique(pmids),
        "pmcid": unique(pmcids),
        "nct": unique(ncts),
        "patent": unique(patents),
        "eudract": unique(eudracts),
    }


def canonical_key(ids: dict[str, Any], url: str) -> str:
    if ids["doi"]:
        return "doi:" + ids["doi"][0].lower()
    if ids["pmid"]:
        return "pmid:" + ids["pmid"][0]
    if ids["nct"]:
        return "nct:" + ids["nct"][0].upper()
    if ids["patent"]:
        return "patent:" + ids["patent"][0].upper()
    if ids["eudract"]:
        return "eudract:" + ids["eudract"][0]
    return "url:" + url


def display_source_id(ids: dict[str, Any], url: str) -> str:
    if ids["doi"]:
        return "doi:" + ids["doi"][0]
    if ids["pmid"]:
        return "pmid:" + ids["pmid"][0]
    if ids["nct"]:
        return "nct:" + ids["nct"][0].upper()
    if ids["patent"]:
        return "patent:" + ids["patent"][0].upper()
    if ids["eudract"]:
        return "eudract:" + ids["eudract"][0]
    return "url:" + url


def format_identifiers(ids: dict[str, Any]) -> str:
    parts: list[str] = []
    for doi in ids["doi"]:
        parts.append("DOI:" + doi)
    for pmid in ids["pmid"]:
        parts.append("PMID:" + pmid)
    for pmcid in ids["pmcid"]:
        parts.append("PMCID:" + pmcid)
    for nct in ids["nct"]:
        parts.append("NCT:" + nct.upper())
    for eudract in ids["eudract"]:
        parts.append("EudraCT:" + eudract)
    for patent in ids["patent"]:
        parts.append("Patent:" + patent.upper())
    return "; ".join(parts)


def canonical_url(source_id: str, ids: dict[str, Any], raw_urls: list[str]) -> str:
    if source_id in URL_OVERRIDES:
        return URL_OVERRIDES[source_id]
    if ids["doi"]:
        return "https://doi.org/" + ids["doi"][0]
    if ids["pmid"]:
        return "https://pubmed.ncbi.nlm.nih.gov/" + ids["pmid"][0] + "/"
    if ids["nct"]:
        return "https://clinicaltrials.gov/study/" + ids["nct"][0].upper()
    for url in raw_urls:
        if url:
            return url
    return ""


def merge_ids(group: list[dict[str, Any]]) -> dict[str, Any]:
    merged: dict[str, list[str]] = {key: [] for key in ("doi", "pmid", "pmcid", "nct", "patent", "eudract")}
    for item in group:
        for key, values in item["ids"].items():
            for value in values:
                if value not in merged[key]:
                    merged[key].append(value)
    return merged


def collect_groups(payloads: dict[str, dict[str, Any]]) -> tuple[dict[str, list[dict[str, Any]]], dict[str, tuple[str, str, str]]]:
    groups: dict[str, list[dict[str, Any]]] = {}
    metadata: dict[str, tuple[str, str, str]] = {}
    for name in PAYLOAD_FILES:
        workstream = name[:-5]
        payload = payloads[name]
        records = payload.get("records", payload.get("sources", []))
        for index, record in enumerate(records):
            ids = extract_ids(record)
            raw_url = str(record.get("url", ""))
            key = canonical_key(ids, raw_url)
            source_id = display_source_id(ids, raw_url)
            groups.setdefault(key, []).append({
                "workstream": workstream,
                "index": index,
                "record": record,
                "ids": ids,
            })
            metadata.setdefault(key, (source_id, raw_url, raw_url))
    return groups, metadata


def ordered_records(item: list[dict[str, Any]]) -> list[dict[str, Any]]:
    priority = {name: idx for idx, name in enumerate(WORKSTREAM_PRIORITY)}
    return sorted(item, key=lambda entry: priority.get(entry["workstream"], 99))


def first_value(records: list[dict[str, Any]], keys: tuple[str, ...]) -> str:
    for record in records:
        for key in keys:
            value = record.get(key)
            if value is None:
                continue
            if isinstance(value, str) and value.strip():
                return value.strip()
            if isinstance(value, (int, float)):
                return str(value)
            if isinstance(value, list) and value:
                return "; ".join(str(v) for v in value)
    return ""


def all_text(records: list[dict[str, Any]], keys: tuple[str, ...]) -> list[str]:
    values: list[str] = []
    for record in records:
        for key in keys:
            value = record.get(key)
            if isinstance(value, str) and value.strip() and value.strip() not in values:
                values.append(value.strip())
    return values


def quality_grade(quality: str) -> str:
    lowered = quality.lower()
    if "very low" in lowered:
        return "very_low"
    if "low-moderate" in lowered or "moderate-low" in lowered:
        return "low_moderate"
    if lowered.startswith("low") or "low:" in lowered:
        return "low"
    if "moderate-high" in lowered or "high_but" in lowered:
        return "moderate_high"
    if "high" in lowered:
        return "high"
    if "moderate" in lowered:
        return "moderate"
    return "not_graded"


def build_ledger_row(source_key: str, entries: list[dict[str, Any]], source_id: str, raw_urls: list[str]) -> dict[str, str]:
    ordered = ordered_records(entries)
    all_records = [entry["record"] for entry in ordered]
    ids = merge_ids(entries)
    url = canonical_url(source_id, ids, raw_urls)
    alternate = ALTERNATE_URLS.get(source_id, "")
    if not alternate:
        alternate_urls = []
        for url_value in raw_urls:
            if url_value and url_value != url and url_value not in alternate_urls:
                alternate_urls.append(url_value)
        alternate = "; ".join(alternate_urls)

    title = first_value(all_records, ("canonical_title", "title"))
    year = first_value(all_records, ("year",))
    if not year or year == "None":
        year = ""
    source_type = first_value(all_records, ("source_type", "type"))
    evidence_type = first_value(all_records, ("evidence_depth", "exact_model_intervention", "type"))
    if not source_type:
        if evidence_type.lower().startswith("primary") or "peer-reviewed" in evidence_type.lower():
            source_type = "peer-reviewed primary/record"
        else:
            source_type = "record"
    quality = first_value(all_records, ("quality",))
    if not quality:
        quality = "not graded in retrieved record"
    grade = quality_grade(quality)

    model = first_value(all_records, ("model", "exact_model_intervention"))
    sample = first_value(all_records, ("n", "sample_size"))
    if model and sample:
        model_n = f"{model}; n: {sample}"
    elif model:
        model_n = model
    elif sample:
        model_n = f"n: {sample}"
    else:
        model_n = "Not reported in retrieved record"

    route = first_value(all_records, ("route_dose_duration", "route_exposure"))
    if not route:
        intervention = first_value(all_records, ("intervention", "perturbation"))
        duration = first_value(all_records, ("duration",))
        route_parts = [part for part in (intervention, duration) if part]
        route = "; ".join(route_parts)
    if not route:
        route = "Not reported in retrieved record"

    outcome = first_value(all_records, ("exact_outcome", "measured_eye_or_pigment_outcome", "outcome", "measured_outcome", "iris_outcome", "results", "claimed_vs_measured"))
    quantitative = first_value(all_records, ("quantitative_outcome", "results"))
    if quantitative and quantitative not in outcome and quantitative not in ("", None):
        outcome = f"{outcome} {quantitative}".strip()
    if not outcome:
        outcome = "Not reported in retrieved record"

    iris = first_value(all_records, ("directness", "outcome_site", "iris_endpoint"))
    if not iris:
        iris = "Not reported in retrieved record"
    reversibility = first_value(all_records, ("reversibility",))
    if not reversibility:
        reversibility = "Not reported in retrieved record"
    ocular_safety = first_value(all_records, ("ocular_safety", "ocular_relevance", "adverse_events"))
    if not ocular_safety:
        ocular_safety = "Not reported in retrieved record"
    limitations = first_value(all_records, ("limitations",))
    if not limitations:
        limitations = "Not reported in retrieved record"
    quote = first_value(all_records, ("supporting_quote",))

    row = {
        "source_id": source_id,
        "title": title,
        "year": year,
        "identifiers": format_identifiers(ids),
        "url": url,
        "alternate_urls": alternate,
        "source_type": source_type,
        "evidence_type": evidence_type or "not stated in retrieved record",
        "quality": quality,
        "quality_grade": grade,
        "model_n": model_n,
        "route_dose_duration": route,
        "measured_outcome": outcome,
        "iris_specificity": iris,
        "reversibility": reversibility,
        "ocular_safety": ocular_safety,
        "limitations": limitations,
        "supporting_quote": quote,
        "workstreams": "; ".join(sorted({entry["workstream"] for entry in entries})),
    }
    if source_id in SOURCE_OVERRIDES:
        row.update(SOURCE_OVERRIDES[source_id])
    return row


def build_search_log(payloads: dict[str, dict[str, Any]], groups: dict[str, list[dict[str, Any]]], metadata: dict[str, tuple[str, str, str]]) -> dict[str, Any]:
    workstream_specs = [
        ("exact-compounds", "exact-compounds.json", "list_direct"),
        ("mechanism", "mechanism.json", "mechanism_calls"),
        ("ocular-clinical", "ocular-clinical.json", "list_direct"),
        ("alternatives", "alternatives.json", "list_direct"),
        ("patents-trials", "patents-trials.json", "patents_calls"),
        ("validation", "validation.json", "list_direct"),
    ]
    calls: list[dict[str, Any]] = []
    workstreams: dict[str, Any] = {}
    global_index = 0
    for workstream, filename, shape in workstream_specs:
        payload = payloads[filename]
        if shape == "mechanism_calls":
            raw_calls = payload["search_log"]["calls"]
        elif shape == "patents_calls":
            raw_calls = payload["search_log"]["web_search_exa_calls"]
        else:
            raw_calls = payload["search_log"]
        workstream_calls: list[dict[str, Any]] = []
        for local_index, raw in enumerate(raw_calls, start=1):
            global_index += 1
            entry: dict[str, Any] = {
                "global_call": global_index,
                "workstream": workstream,
                "local_call": raw.get("call", local_index),
                "query": raw["query"],
                "numResults": int(raw["numResults"]),
                "retrieval_date": DATE,
            }
            for key in ("returned", "retry", "focus", "angle", "role", "note", "results_returned", "kept_for_records", "outcome"):
                if key in raw:
                    entry[key] = raw[key]
            calls.append(entry)
            workstream_calls.append(entry)
        records = payload.get("records", payload.get("sources", []))
        workstreams[workstream] = {
            "payload_file": f"payloads/{filename}",
            "payload_sha256": "",
            "call_count": len(workstream_calls),
            "numResults_sum": sum(entry["numResults"] for entry in workstream_calls),
            "record_rows": len(records),
            "calls": workstream_calls,
        }

    excluded_rows: list[dict[str, str]] = []
    retained_ids: list[str] = []
    for key, entries in groups.items():
        source_id = metadata[key][0]
        ordered = ordered_records(entries)
        title = first_value([e["record"] for e in ordered], ("canonical_title", "title"))
        if key in EXCLUSIONS:
            excluded_rows.append({"source_id": source_id, "title": title, "canonical_key": key, "reason": EXCLUSIONS[key]})
        else:
            retained_ids.append(source_id)
    excluded_rows.sort(key=lambda row: row["source_id"])
    retained_ids.sort()

    total_calls = len(calls)
    total_num_results = sum(call["numResults"] for call in calls)
    raw_record_rows = sum(ws["record_rows"] for ws in workstreams.values())
    unique_sources = len(groups)
    excluded_count = len(excluded_rows)
    retained_count = len(retained_ids)

    expected = (31, 280, 80, 54, 3, 51)
    actual = (total_calls, total_num_results, raw_record_rows, unique_sources, excluded_count, retained_count)
    if actual != expected:
        raise AssertionError(f"unexpected consolidated counts: {actual} != {expected}")

    search_log = {
        "schema": "reversible-iris-color-change/bace2-pmel-prior-art-search-log/1",
        "date": DATE,
        "retrieval_date": DATE,
        "engine": "Exa web_search_exa",
        "total_calls": total_calls,
        "total_numResults": total_num_results,
        "workstreams": workstreams,
        "calls": calls,
        "totals": {
            "total_exa_calls": total_calls,
            "requested_search_result_slots": total_num_results,
            "raw_record_rows": raw_record_rows,
            "unique_canonical_sources": unique_sources,
            "duplicate_rows_removed": raw_record_rows - unique_sources,
            "excluded_low_quality_or_off_topic": excluded_count,
            "unique_retained_evidence_records": retained_count,
        },
        "counts": {
            "total_exa_calls": total_calls,
            "total_numResults": total_num_results,
            "raw_record_rows": raw_record_rows,
            "unique_canonical_sources": unique_sources,
            "duplicate_rows_removed": raw_record_rows - unique_sources,
            "excluded_source_count": excluded_count,
            "retained_unique_sources": retained_count,
        },
        "dedupe": {
            "canonical_priority": ["doi", "pmid", "nct", "patent", "eudract", "url"],
            "normalization": "DOI compared case-insensitively while preserving display case; PMID digits, NCT/patent identifiers uppercased for the dedupe key; one row retained per canonical work with duplicates merged across workstreams.",
            "raw_record_rows": raw_record_rows,
            "unique_canonical_sources": unique_sources,
            "duplicate_rows_removed": raw_record_rows - unique_sources,
            "retained_source_ids": retained_ids,
            "excluded_sources": excluded_rows,
        },
        "filtering": {
            "rules": [
                "Deduplicate by canonical DOI/PMID/NCT/patent/EudraCT/URL; merge duplicate observations from all six workstreams.",
                "Retain sources with direct or indirect BACE2/PMEL, BACE-inhibitor ocular/pigment, clinical/regulatory, or alternative iris-pigment-modulation relevance.",
                "Exclude very-low-quality prophetic/anecdotal records without a measured iris color or melanin endpoint.",
                "Exclude high-quality records with no pigment or ocular endpoint that add no BACE2/PMEL or alternative-iris mechanism boundary.",
                "Exclude generic non-BACE-specific melanin-binding context records that do not measure a named BACE inhibitor or iris tissue.",
            ],
            "excluded_count": excluded_count,
            "excluded_sources": excluded_rows,
            "retained_unique_evidence_records": retained_count,
        },
        "notes": [
            "The six JSON files under payloads/ are preserved research working notes; decisive claims were validated against primary sources and short supporting quotes are retained in evidence_ledger.csv.",
            "No additional broad search was run; primary-source retrieval was used only for citation verification.",
            "Counts are computed from the preserved payloads and the retained ledger, not invented.",
        ],
    }
    for workstream, filename, _ in workstream_specs:
        path = Path("payloads") / filename
        search_log["workstreams"][workstream]["payload_sha256"] = ""
        entry = search_log["workstreams"][workstream]
        entry["payload_file"] = f"payloads/{filename}"
    return search_log


OUTCOME_MATRIX = [
    {
        "approach_or_compound": "BACE2 constitutive knockout (mouse)",
        "genetic_evidence": "Direct: germline Bace2-/- vs Bace1-/- and WT mice",
        "adult_pharmacologic_evidence": "Not applicable (constitutive/germline knockout)",
        "human_evidence": "None",
        "iris_outcome": "Reduced melanin in iris and ciliary body with focal choroid melanin thinning (7/8 male, 3/6 female; 10/14 examined); RPE normal in Shimshek (discordant with Rochin RPE/skin abnormalities)",
        "recovery": "Constitutive/germline phenotype; iris histology at 5-6 months; no washout or reversal; developmental vs adult-maintenance roles not distinguished",
        "safety": "RPE normal by light and EM in Shimshek, discordant with Rochin abnormal RPE/skin melanosomes; no ERG or visual-function test; knockout is not adult drug exposure",
        "key_source_ids": "doi:10.1038/srep21917; doi:10.1073/pnas.1220748110",
    },
    {
        "approach_or_compound": "NB-360 (dual BACE1/BACE2)",
        "genetic_evidence": "No; knockout comparator above",
        "adult_pharmacologic_evidence": "Oral 20 or 100 umol/kg/day, 5 days to 6 months in mice; 6-week eye substudy 100 umol/kg/day in adult female wild-type APP51-line C57BL/6",
        "human_evidence": "None (not clinical)",
        "iris_outcome": "No change in uveal melanin in 6-week adult substudy; iris not separately quantified; not adult drug-induced iris lightening",
        "recovery": "Hair depigmentation persisted >100 days despite washout and regrew black only after plucking; in vitro 3-day exposure recovered after 6-day withdrawal; 9-day exposure fell to ~40% of control and no 9-day washout was tested; no iris recovery test",
        "safety": "No RPE/Bruch ultrastructural change or lipofuscin (eye EM n=1 vehicle/n=2 treated), no retinal thickness change; no ERG/visual-function test; ~5% body-weight increase at 100 umol/kg",
        "key_source_ids": "doi:10.1038/srep21917",
    },
    {
        "approach_or_compound": "Lanabecestat / AZD3293",
        "genetic_evidence": "No",
        "adult_pharmacologic_evidence": "Oral rats N=68 and Beagle dogs N=36/64/32 for 13-39 weeks",
        "human_evidence": "Phase 1 N=16 skin biopsies after 12 days/13 doses up to 150 mg/day; AMARANTH N=2,218 and DAYBREAK-ALZ N=1,722 trials",
        "iris_outcome": "No iris-specific endpoint; eye/RPE histology unaffected in animals; no numerical iris result in trials; hair-color adverse events only",
        "recovery": "Animal skin/hair/mucosal depigmentation reversible: full microscopic and at least partial macroscopic recovery by 12 weeks; human hair recovery not formally reported; no iris recovery",
        "safety": "No RPE or eye depigmentation in animal histology; no human ocular signal reported in main trial paper; hair-color changes/hypopigmentation increased in trials; short human exposure",
        "key_source_ids": "doi:10.14283/jpad.2016.119; doi:10.1001/jamaneurol.2019.3988",
    },
    {
        "approach_or_compound": "Umibecestat / CNP520",
        "genetic_evidence": "No",
        "adult_pharmacologic_evidence": "Oral mice 8 weeks (n=8/group); rats/dogs including 9-month dog toxicology",
        "human_evidence": "335 healthy volunteers across five early studies including 3-month Phase 2a; no pigment or iris endpoint",
        "iris_outcome": "No iris endpoint; no hair depigmentation or choroid/RPE histopathology in mice; no retinal degeneration in rats/dogs; human ophthalmology (visual acuity/visual field) normal",
        "recovery": "No treatment-related pigment or eye change to reverse",
        "safety": "Pigment-sparing comparator, not absolute BACE1 specificity (only 3-fold BACE1/BACE2 selectivity) and lower skin exposure than NB-360; no iris imaging; short human exposure and limited ophthalmology",
        "key_source_ids": "doi:10.15252/emmm.201809316",
    },
    {
        "approach_or_compound": "Verubecestat / MK-8931",
        "genetic_evidence": "No",
        "adult_pharmacologic_evidence": "Preclinical rabbits/mice fur hypopigmentation but not monkeys",
        "human_evidence": "EPOCH registry Part I: 2,211 randomized/2,210 treated; NEJM primary report: 1,958 randomized (653 at 12 mg, 652 at 40 mg, 653 placebo); safety analysis: 1,957 treated; APECS prodromal N=1,454 enrolled; EPOCH OCT substudy N=1,785",
        "iris_outcome": "No numerical iris outcome; EPOCH Amendment 05 added iris/potential pigment-loss monitoring, Amendment 10 stopped iris/IOP monitoring, Amendment 13 stopped ophthalmic monitoring; aggregate ophthalmic exams showed no significant treatment effects",
        "recovery": "No iris or hair recovery assessment reported",
        "safety": "OCT retinal thickness/RPE metrics unchanged, but retinal OCT is not iris or functional safety; hair-color change 1.8%/2.5% vs 0 EPOCH and 2.5%/5.0% vs 0 APECS; conjunctivitis at 40 mg; monitoring discontinuation proves neither safety nor harm",
        "key_source_ids": "nct:NCT01739348; doi:10.1056/NEJMoa1706441; doi:10.1186/s13195-019-0520-1; doi:10.1056/NEJMoa1812840; doi:10.3233/JAD-200735; doi:10.1126/scitranslmed.aad9704",
    },
    {
        "approach_or_compound": "Compound 6 (BACE1-selective)",
        "genetic_evidence": "No",
        "adult_pharmacologic_evidence": "Preclinical medicinal chemistry and in vivo Abeta reduction; no ocular dosing study",
        "human_evidence": "None",
        "iris_outcome": "No retrieved pigmentation or iris outcome",
        "recovery": "None reported",
        "safety": "No retrieved pigmentation, ocular, recovery or clinical outcome; medicinal-chemistry/structural control only",
        "key_source_ids": "doi:10.1021/acs.jmedchem.1c00359",
    },
    {
        "approach_or_compound": "PF-06751979, AM-6494, elenbecestat (BACE1-selective / BACE2-sparing comparators)",
        "genetic_evidence": "No",
        "adult_pharmacologic_evidence": "Dog (PF-06751979 up to 9 months), 13-day mouse (AM-6494), monkey/TgrasH2 mouse (elenbecestat) preclinical studies",
        "human_evidence": "MissionAD1 NCT02956486 registry results",
        "iris_outcome": "No iris endpoint; no hair/coat hypopigmentation reported preclinically; no retinal/iris results in registry summary",
        "recovery": "No pigment change to reverse in preclinical studies",
        "safety": "No eye histology or functional endpoints for PF-06751979/AM-6494; elenbecestat cataract serious adverse events 3/1,099 vs 1/1,105; no iris data",
        "key_source_ids": "doi:10.1021/acs.jmedchem.8b00246; doi:10.1021/acs.jmedchem.9b01034; doi:10.1016/j.jalz.2017.06.1850; nct:NCT02956486",
    },
    {
        "approach_or_compound": "BACE2-selective inhibitors (NB-109; P1-106 series)",
        "genetic_evidence": "No (Bace2 knockout separate)",
        "adult_pharmacologic_evidence": "Chronic pigmented mouse dosing and human MelanoDerm 3D skin; doses/route/duration not stated in abstract",
        "human_evidence": "None",
        "iris_outcome": "Skin/coat hypopigmentation and melanosome ultrastructure changes; eyes not reported",
        "recovery": "Not reported",
        "safety": "No eye or iris data; conference abstract without n or dose",
        "key_source_ids": "doi:10.1016/j.jalz.2016.06.854; doi:10.1038/srep21917",
    },
    {
        "approach_or_compound": "BACE1 loss/inhibition retinal evidence (contested)",
        "genetic_evidence": "Cai 2012 reported retinal thinning, RPE atrophy, vascular changes, lipofuscin and reduced photopic ERG in Bace1-/- mice; AMG-8718 reported BACE1-knockout rats had normal retinal morphology; cathepsin D work reported normal retinal histology in BACE1-knockout mice",
        "adult_pharmacologic_evidence": "BACE1-inhibitor rats showed RPE autofluorescent granules by day 5, ERG changes by day 14, and outer-nuclear-layer thinning after a two-month treatment-free recovery; intravitreal BACE1 inhibitor/siRNA in mice",
        "human_evidence": "None",
        "iris_outcome": "No iris endpoint; retinal/RPE/vascular findings only",
        "recovery": "Post-treatment progression: outer-nuclear-layer thinning became significant after the two-month treatment-free recovery; Bace1-/- pathology did not progress after 4 months of age; formal reversal not tested",
        "safety": "BACE1 loss/inhibition retinal evidence is contested: Cai 2012 abnormalities versus BACE1-knockout rat/mouse normal retinal morphology/histology; BACE1-inhibitor rat retinal toxicity and CatD off-target mechanism; RPE/retina is not iris or functional safety",
        "key_source_ids": "doi:10.1002/emmm.201101084; doi:10.1177/0192623314553804; doi:10.1038/ncomms13042; doi:10.1038/srep21917",
    },
    {
        "approach_or_compound": "Cathepsin D off-target (class context)",
        "genetic_evidence": "BACE1 KO mice; not BACE2 genetic",
        "adult_pharmacologic_evidence": "Rats n=4-6/cohort and dogs n=2 with several BACE1 inhibitors; PF-9283 80 mg/kg/day",
        "human_evidence": "None",
        "iris_outcome": "Not iris; RPE autofluorescent granules and retinal toxicity",
        "recovery": "No recovery arm; avoiding CatD inhibition prevented toxicity over 14-29 days",
        "safety": "CatD inhibition >80% for 14 days associated with RPE/retinal toxicity; BACE1/BACE2 inhibition did not correlate; RPE/retinal not iris or functional safety",
        "key_source_ids": "doi:10.1038/ncomms13042",
    },
    {
        "approach_or_compound": "PMEL rare variants (human disease)",
        "genetic_evidence": "Human rare heterozygous PMEL variants; zebrafish and equine PMEL models",
        "adult_pharmacologic_evidence": "None",
        "human_evidence": "13 PDS/PG patients; 394 PDS/PG cohort; WES and functional assays",
        "iris_outcome": "Pigment-dispersion/pigmentary-glaucoma disease phenotype, not normal iris-color modulation",
        "recovery": "Germline disease; no treatment or reversal tested",
        "safety": "Pigment dispersion/pigmentary glaucoma; disease mechanism, not drug safety",
        "key_source_ids": "doi:10.1093/hmg/ddy429; doi:10.1371/journal.pone.0075639; doi:10.3390/ijms241914423",
    },
    {
        "approach_or_compound": "BACE2 non-PMEL substrates (insulin receptor, VEGFR3, beta-cell/IAPP)",
        "genetic_evidence": "Bace2 KO/loss-of-function mouse, zebrafish and cell models",
        "adult_pharmacologic_evidence": "Not applicable or not tested for these substrates",
        "human_evidence": "None",
        "iris_outcome": "No iris endpoint",
        "recovery": "Transgenic rescue for zebrafish pigmentation; otherwise not reported",
        "safety": "Insulin receptor/PI3K-mTOR pigmentation and metabolic signaling; VEGFR3 ~8-fold lower plasma in Bace2 KO and lymphatic signaling; TMEM27/IAPP/proteomic beta-cell substrates; systemic liabilities not ocular safety",
        "key_source_ids": "doi:10.1016/j.devcel.2018.04.025; doi:10.1172/JCI170550; doi:10.1016/j.cmet.2011.06.018; doi:10.1074/jbc.m112.444703; doi:10.1371/journal.pone.0147254",
    },
    {
        "approach_or_compound": "Alpha-methyl-tyrosine / Drago 1999",
        "genetic_evidence": "No",
        "adult_pharmacologic_evidence": "None",
        "human_evidence": "Cultured human uveal melanocytes from 8 donor strains; no tissue or clinical endpoint",
        "iris_outcome": "Completely prevented latanoprost-induced melanin/tyrosinase increase; attenuation of induced melanogenesis; does not establish reversal of established adult pigment",
        "recovery": "Not tested; no washout",
        "safety": "Not assessed",
        "key_source_ids": "pmid:9986745; patent:US6359001B1",
    },
    {
        "approach_or_compound": "Alpha-methyl-DL-tyrosine + latanoprost / Sadiq 2022",
        "genetic_evidence": "No",
        "adult_pharmacologic_evidence": "Topical rabbit 6 months, n=3/group, split-eye; no washout",
        "human_evidence": "None",
        "iris_outcome": "Attenuated induced iris hyperpigmentation; blue iris chemical melanin 9.560 vs 13.730 µg/g, p=0.022; does not establish reversal of established adult pigment. Inhibitor-only green group had an observer-reported decrease, but chemical melanin 9.932 vs 10.287 µg/g, p=0.099; no untreated control, baseline tissue melanin, or washout",
        "recovery": "No washout; sacrificed at 6 months",
        "safety": "Mild hyperemia/corneal haze; inhibitor-only green systemic signs (lethargy, anorexia, rough dry skin, ataxia); small n (n=3/group), no untreated control, no baseline tissue melanin, no washout",
        "key_source_ids": "doi:10.1016/j.heliyon.2022.e11485",
    },
    {
        "approach_or_compound": "OCA2 siRNA / US20260286365A1",
        "genetic_evidence": "Ex vivo OCA2 knockdown in mouse iris explants",
        "adult_pharmacologic_evidence": "None in vivo",
        "human_evidence": "None",
        "iris_outcome": "Displayed group means 48.30 to 67.19 and 49.42 to 52.90 imply +39.1%/+7.0%, whereas +41.31%/+10.78% are reported mean individual changes; less-pigmented histology; no iris chemical melanin (separate B16-F10 chemical assay), no p-value; in-vivo examples prophetic",
        "recovery": "Only asserted gradual return to original hue; not experimentally tested; in-vivo examples prophetic",
        "safety": "Explant viability maintained; no in-vivo ocular safety",
        "key_source_ids": "patent:US20260286365A1; doi:10.34133/2020/1658678",
    },
    {
        "approach_or_compound": "Prostaglandin comparator (latanoprost)",
        "genetic_evidence": "No",
        "adult_pharmacologic_evidence": "Cynomolgus monkey 25-38 weeks, paired eyes",
        "human_evidence": "Clinical cohorts and long-term case follow-up",
        "iris_outcome": "Darkens iris (eumelanin 3-7x in monkey); persistence comparator, not lightening efficacy",
        "recovery": "Induced darkening persists 1.5-5 years after stopping",
        "safety": "No pigment dispersion into anterior chamber; occasional hypertrichosis/chemosis/lid hyperpigmentation in cohorts; not a lightening safety benchmark",
        "key_source_ids": "doi:10.1034/j.1600-0749.2000.130305.x; doi:10.1097/00061198-200002000-00016; pmid:9154289; doi:10.1038/sj.eye.6701663; doi:10.1089/jop.2007.0054",
    },
    {
        "approach_or_compound": "Other pigmentation pathways (TPC2, IP3R2/melanophagy, MC1R, KIT/EDNRB)",
        "genetic_evidence": "Germline TPC2 gain-of-function; TPC2/IP3R2 knockdown; ES-derived iris graft",
        "adult_pharmacologic_evidence": "Limited/none; no reversible adult iris drug study",
        "human_evidence": "None with measured iris color/melanin",
        "iris_outcome": "No direct reversible iris lightening endpoint; whole-eye melanin, skin/melanoma, zebrafish or graft cell-count evidence only",
        "recovery": "Genetic/mRNA rescue only; no drug washout",
        "safety": "Limited or not assessed",
        "key_source_ids": "doi:10.1038/s41467-023-35786-9; doi:10.1073/pnas.1600108113; doi:10.1371/journal.pbio.3003971; doi:10.1167/iovs.06-0391; doi:10.1002/dvdy.21656",
    },
    {
        "approach_or_compound": "KT-939 (skin tyrosinase inhibitor)",
        "genetic_evidence": "No",
        "adult_pharmacologic_evidence": "None",
        "human_evidence": "MNT-1 melanoma cells and separate skin clinical study; no iris endpoint",
        "iris_outcome": "Skin melanoma melanin suppression only; no iris endpoint",
        "recovery": "Melanin returned to baseline by day 7-11 after withdrawal in MNT-1; not iris",
        "safety": "No ocular safety data",
        "key_source_ids": "doi:10.1111/jocd.70510",
    },
    {
        "approach_or_compound": "Nd:YAG laser benchmark (destructive)",
        "genetic_evidence": "No",
        "adult_pharmacologic_evidence": "Rabbit iris laser, n=6 per energy group, 60-day endpoint",
        "human_evidence": "None",
        "iris_outcome": "Anterior stromal pigment reduction/histologic lightening; destructive melanocyte loss, not reversible modulation",
        "recovery": "Persistent at the 60-day endpoint; no longer follow-up or recovery phase; permanence not established",
        "safety": "Transient grade 1 anterior chamber cells/flare and mild injection; no major structural injury at 60 days",
        "key_source_ids": "doi:10.12659/MSM.895086",
    },
    {
        "approach_or_compound": "Patents US9744237B2 and US6359001B1",
        "genetic_evidence": "No",
        "adult_pharmacologic_evidence": "None in vivo",
        "human_evidence": "No controlled human measured color endpoint",
        "iris_outcome": "US9744237B2 claims iris lightening with inulavosin and lists Pmel17 blockade as optional co-agent; US6359001B1 claims prevention of prostaglandin-induced iris pigmentation; no BACE2 measured iris outcome",
        "recovery": "Not measured; US9744237B2 asserts sustained lightening/maintenance",
        "safety": "No controlled safety data",
        "key_source_ids": "patent:US9744237B2; patent:US6359001B1",
    },
]

LEDGER_FIELDS = [
    "source_id", "title", "year", "identifiers", "url", "alternate_urls",
    "source_type", "evidence_type", "quality", "quality_grade", "model_n",
    "route_dose_duration", "measured_outcome", "iris_specificity", "reversibility",
    "ocular_safety", "limitations", "supporting_quote", "workstreams",
]
OUTCOME_FIELDS = [
    "approach_or_compound", "genetic_evidence", "adult_pharmacologic_evidence",
    "human_evidence", "iris_outcome", "recovery", "safety", "key_source_ids",
]

REVIEW_MD = """# Wave 24 — BACE2/PMEL prior-art review (2026-12-22)

**Status:** Additive, cited prior-art research wave. No new experiments, purchases, animal work, or wet-lab measurements were made (`new_experiments=0`, `purchases=0`, `animal_work=0`). This is a literature and clinical/patent evidence reconciliation, not a new assay result.

## Direct answer

This exact BACE2/PMEL iris-lightening program has not already been completed, but important components have been done. BACE2 directly processes PMEL, and constitutive `bace2-/-` mice show reduced iris/ciliary-body melanin; however, adult pharmacological BACE2/BACE1 inhibition has not been shown to lighten adult iris pigment. No reviewed record demonstrates safe reversible lightening of a pre-existing pigmented adult iris with measured color/melanin plus post-treatment recovery.

- `direct_genetic_mouse_iris_evidence=true`: the direct genetic iris finding is mouse `bace2-/-` histology, not a drug result.
- `adult_pharmacologic_iris_lightening_found=false`: six-week adult oral NB-360 did not change uveal melanin; this is not adult drug-induced iris lightening.
- `reported_human_bace_iris_outcome_found=false`: no reported human BACE2/PMEL/BACE-inhibitor iris-color or iris-melanin outcome was found. This is not a claim that no human iris outcome of any kind exists: prostaglandin-induced darkening and PMEL pigment-dispersion/pigmentary-glaucoma disease are separate human iris outcomes.
- `iris_reversibility_found=false`: no iris-specific reversibility/washout result was found.

## Methods and reproducibility

Six completed Exa workstreams (`exact-compounds`, `mechanism`, `ocular-clinical`, `alternatives`, `patents-trials`, `validation`) provide **31 exact Exa calls** and **280 requested search-result slots** (retrieval date 2026-12-22). The six payload JSON files are preserved under `payloads/` as research working notes; `search_log.json` records every exact query, `numResults`, workstream, and computed count. No additional broad search was run and generic web search was not used as an Exa fallback; primary-source retrieval was used only for citation verification.

Consolidation merged **80 raw record rows** into **54 unique canonical sources** by canonical DOI/PMID/NCT/patent/EudraCT/URL, removing **26 duplicate rows**. Applying the documented retention filters excluded **3** records (a very-low-quality prophetic/anecdotal patent, a non-pigment/ocular umibecestat cognitive-washout report, and a non-BACE-specific generic melanin-binding context study), leaving **51 unique retained evidence records** in `evidence_ledger.csv`. Decisive claims were checked against primary sources; the ledger preserves source/evidence type and quality, model/n, route/dose/duration, measured outcome, iris specificity, reversibility, ocular safety, limitations, and short supporting quotes. The exact counts and manifest are hash-pinned in `receipt.json`.

## Deduplicated outcomes

### 1. BACE2 directly processes PMEL; direct genetic iris evidence is mouse only

Rochin 2013 (DOI 10.1073/pnas.1220748110) shows BACE2 directly processes PMEL to form the melanosome amyloid matrix. `Bace2-/-` but not `Bace1-/-` mice had a silvery coat and abnormal RPE/skin melanosome morphology (47% vs 29% round RPE profiles; >80% skin melanosomes with abnormal deposits). RPE/skin melanosomes; iris was not studied: no iris histology or iris-pigment result was reported. Shimshek 2016 later reported no RPE change and no visible fur-color difference in its knockout colony, an unresolved discordance with Rochin's abnormal RPE/skin melanosome morphology.

Shimshek 2016 (DOI 10.1038/srep21917) provides the direct genetic iris evidence. Constitutive `bace2-/-` mice showed focal choroid melanin thinning and reduced melanin in the iris and ciliary body in **7/8 male and 3/6 female** mice analyzed (10/14), with RPE unchanged by light and electron microscopy in Shimshek's colony (discordant with Rochin 2013). In contrast, six-week oral NB-360 at 100 umol/kg/day in adult female wild-type APP51-line C57BL/6 mice did **not** change uveal melanin, retinal thickness, RPE lysosomal/lipofuscin markers, or RPE/Bruch ultrastructure. Eye EM was only **n=1 vehicle/n=2 treated**. This is not adult drug-induced iris lightening: the positive iris finding is constitutive/germline knockout, while the adult pharmacological eye substudy was negative for uveal pigment change. Iris histology was at 5-6 months, the studies do not distinguish developmental from adult-maintenance effects, the adult drug substudy was short and in one female wild-type strain, and no iris-specific quantification, ERG, or visual-function testing was reported.

### 2. NB-360, lanabecestat/AZD3293, and clinical hair-color findings are not iris outcomes

NB-360 caused dose-dependent mouse hair depigmentation that persisted for more than **100 days** (>2 hair cycles) during washout; grey hair did not repigment, although plucked hair regrew pigmented. Shimshek tested 3-day in-vitro exposure, 3-day exposure plus a 6-day washout (which recovered), and 9-day exposure (melanin ~40% of control); no 9-day washout was tested. These are hair and melanoma-cell results, not iris reversal.

Lanabecestat/AZD3293 (DOI 10.14283/jpad.2016.119) caused species-specific depigmentation confined to skin, hair, and oral mucosa in rats and dogs, with no effects on other pigmented tissues including eyes/RPE. Full microscopic recovery and at least partial macroscopic recovery occurred by the 12-week recovery period. Human Phase 1 skin biopsies were negative after short exposure (N=16; 12 days/13 doses over 14 days up to 150 mg/day), but there was no iris endpoint. The large lanabecestat trials (AMARANTH N=2,218; DAYBREAK-ALZ N=1,722; DOI 10.1001/jamaneurol.2019.3988) reported hair-color changes/hypopigmentation (up to 3.8% targeted hair hypopigmentation at 50 mg vs 1.0% placebo in DAYBREAK-ALZ), not iris outcomes.

### 3. Verubecestat EPOCH adds, then stops, iris monitoring without a numerical iris result

EPOCH (NCT01739348; EudraCT 2011-003151-20) added ophthalmologic assessments to monitor the iris and potential complications of iris pigment loss in **Amendment 05** (24 June 2013), discontinued iris and intraocular-pressure monitoring in **Amendment 10** (19 February 2015), and discontinued ophthalmic monitoring in **Amendment 13** (6 May 2015). No numerical iris result was found in the retrieved trial record. Monitoring discontinuation proves neither safety nor harm; the protocol history is not an outcome report. Cohort scopes are distinct: the registry Part I record has **2,211 randomized/2,210 treated**, the NEJM primary report has **1,958 randomized (653 at 12 mg, 652 at 40 mg, 653 placebo)**, and the safety analysis has **1,957 treated**.

Egan 2019 safety (DOI 10.1186/s13195-019-0520-1, N=1,957 treated) reported no significant aggregate ophthalmologic treatment effects and hair-color changes (1.8% and 2.5% vs 0% placebo); detailed ophthalmologic findings were deferred to a separate report and no iris-specific numbers were given. The EPOCH OCT substudy (DOI 10.3233/JAD-200735, N=1,785) found unchanged retinal thickness/RPE metrics, not iris safety. The separate prodromal trial APECS (DOI 10.1056/NEJMoa1812840, N=1,454) reported hair-color change in 2.5% (12/483) at 12 mg and 5.0% (24/484) at 40 mg vs 0% placebo; it did not report an iris endpoint. Hair-color adverse events and unchanged retinal OCT do not establish iris safety or iris efficacy.

### 4. Umibecestat/CNP520 and compound 6 are comparators, not iris proof

Umibecestat/CNP520 (DOI 10.15252/emmm.201809316) is a pigment-sparing/ocular comparator, not proof of iris efficacy or absolute BACE1 specificity. In mice, CNP520 produced no hair depigmentation and no choroid/RPE histopathology; long-term rat/dog toxicology including 9 months in dogs showed no depigmentation or retinal degeneration; 335 healthy volunteers across five early studies including a 3-month Phase 2a showed no ophthalmological alterations, but human ophthalmology assessed only visual acuity and visual field. Actual limitations: CNP520 has only **3-fold BACE1/BACE2 selectivity in vitro**, lower skin exposure than NB-360 (estimated free skin concentration/BACE2 IC50 ~1.6-4.6 vs 17-114 for NB-360), no iris imaging or histology, and short human exposure. It cannot be called absolutely BACE1-specific.

Compound 6 (DOI 10.1021/acs.jmedchem.1c00359, CAS 2760674-85-7) is a BACE1-selective fused-pyridine medicinal-chemistry/structural control (10s-loop interactions) with no retrieved pigmentation, ocular, recovery, or clinical outcome. Its accessible abstract/landing page reports potency, selectivity, cocrystal structures, and in vivo Abeta reduction only.

### 5. PMEL variants and BACE2 non-PMEL/cathepsin-D liabilities bound the program

PMEL rare variants (DOI 10.1093/hmg/ddy429) cause human ocular pigment dispersion and pigmentary glaucoma (13 patients; 394 PDS/PG cohort; nine heterozygous variants, five functionally defective), a disease phenotype rather than normal iris-color modulation. Equine and zebrafish PMEL models add developmental/structural ocular phenotypes, not normal adult iris-color control.

BACE2 has non-PMEL liabilities: it cleaves the insulin receptor and regulates zebrafish pigmentation through PI3Kgamma/mTOR independently of PMEL (DOI 10.1016/j.devcel.2018.04.025); it cleaves VEGFR3, with ~8-fold lower plasma VEGFR3 in `Bace2` knockout mice and altered lymphatic signaling (DOI 10.1172/JCI170550); and beta-cell/IAPP substrates add metabolic context. BACE1 loss/inhibition retinal evidence is contested: Cai 2012 (DOI 10.1002/emmm.201101084) reported retinal thinning, RPE atrophy, vascular changes, lipofuscin accumulation, and reduced photopic ERG in `Bace1-/-` mice; AMG-8718 rat toxicity (DOI 10.1177/0192623314553804) reported BACE1-knockout rats with normal retinal morphology, whereas BACE1-inhibitor rats showed RPE autofluorescent granules by day 5, ERG changes by day 14, and outer-nuclear-layer thinning after a two-month treatment-free recovery (post-treatment progression); cathepsin D off-target work (DOI 10.1038/ncomms13042) reported normal retinal histology in BACE1-knockout mice and identified CatD off-target inhibition (>80% CatD inhibition for 14 days associated with ocular toxicity; BACE1/BACE2 inhibition did not correlate) as a principal driver of RPE/retinal toxicity for BACE1 inhibitors. Do not equate RPE morphology or retinal OCT with iris or functional safety; cathepsin D is an off-target retinal safety boundary, not an iris result.

### 6. Closest alternative prior art still does not demonstrate reversible adult iris lightening

Drago 1999 (PMID 9986745) showed alpha-methyl-tyrosine completely prevented latanoprost-induced stimulation of melanin production in cultured human uveal melanocytes from 8 donor strains; there was no washout, tissue, color, or safety assessment. Drago 1999 does not establish reversal of established adult pigment. Sadiq 2022 (DOI 10.1016/j.heliyon.2022.e11485) attenuated latanoprost-induced iris hyperpigmentation in rabbits (blue-group chemical melanin 9.560 vs 13.730 µg/g, p=0.022), but had **n=3/group**, no baseline tissue melanin, and **no washout**; Sadiq 2022 does not establish reversal of established adult pigment. The inhibitor-only green group had an observer-reported decrease, but chemical melanin was 9.932 vs 10.287 µg/g (p=0.099), with no untreated control, baseline tissue melanin, or washout. Both attenuate induced melanogenesis; neither establishes reversal of established adult pigment.

The OCA2 siRNA patent US20260286365A1 reports ex-vivo mouse iris image/histology changes (n=9: 6 OCA2 siRNA vs 3 scrambled; displayed group means 48.30 to 67.19 and 49.42 to 52.90 imply +39.1%/+7.0%, whereas +41.31%/+10.78% are reported mean individual changes). The iris experiment lacks iris chemical melanin (a separate B16-F10 chemical assay exists), in-vivo examples are prophetic, and there is no p-value or recovery test; recovery is only asserted ("gradual return to the iris original hue"). Prostaglandin darkening (e.g. latanoprost) is a persistence comparator, not lightening efficacy: eumelanin increased 3-7-fold in monkey iris, and human darkening persisted 1.5-5 years after cessation. Nd:YAG pigment reduction persisted at the 60-day endpoint with no longer follow-up or recovery phase; permanence is not established. Other reviewed pathways (TPC2, IP3R2/melanophagy, MC1R, KIT/EDNRB, KT-939 skin washout) lack a safe adult reversible iris endpoint. No reviewed record demonstrates safe reversible lightening of a pre-existing pigmented adult iris with measured color/melanin plus post-treatment recovery.

## Claim-boundary checks

- **Knockout/drug boundary:** `bace2-/-` reduced iris/ciliary-body melanin; six-week adult oral NB-360 did not change uveal melanin. This is not adult drug-induced iris lightening.
- **Human boundary:** no reported human BACE2/PMEL/BACE-inhibitor iris-color or iris-melanin outcome was found; human hair-color changes are not iris outcomes. This is not a claim that no human iris outcome of any kind exists: prostaglandin-induced darkening and PMEL PDS/PG are separate human outcomes.
- **Reversibility boundary:** no iris-specific reversibility/washout result was found; hair/skin recovery and in vitro melanoma-cell recovery are not iris recovery.
- **EPOCH monitoring limitation:** EPOCH Amendment 05 added iris/potential iris-pigment-loss monitoring, Amendment 10 discontinued iris/IOP monitoring, and Amendment 13 discontinued ophthalmic monitoring; no numerical iris result was found and monitoring discontinuation proves neither safety nor harm.
- **Cathepsin-D safety:** cathepsin D off-target activity drives RPE/retinal toxicity of some BACE inhibitors (DOI 10.1038/ncomms13042); BACE1 loss/inhibition retinal evidence is contested (Cai 2012 vs other BACE1 KO normal histology); RPE morphology or retinal OCT is not iris or functional safety.
- **Alternative prior art:** Drago 1999 and Sadiq 2022 attenuate induced iris melanogenesis and neither establishes reversal of established adult pigment; Sadiq has n=3/group, p=0.099 for the inhibitor-only green group, and no washout; US20260286365A1 reports ex-vivo mouse iris image/histology changes and only asserts recovery.

## Implications for Wave 23 and next experiments

- Wave 23 BACE assay readiness remains a designed-not-executed biochemical BACE1/BACE2 selectivity panel (NB-360, CNP520, verubecestat, compound6); prior art makes paired BACE2-vs-BACE1 potency and orthogonal confirmation necessary before interpreting any pigment effect. CNP520's 3-fold in-vitro selectivity is a comparator limitation, not a clean BACE1-only control.
- The next biological gate is not another hair/skin or RPE/OCT study. It needs adult pigmented iris tissue with separately measured iris melanin and color, plus a drug-free recovery phase, using short and longer exposure arms. BACE2-PMEL processing should be measured alongside chemical melanin and viability.
- A cellular first step should use pigmented human iris melanocytes or iris organ/explant culture with PMEL processing and chemical melanin endpoints, including washout. The reviewed alternative evidence (Drago, Sadiq, OCA2 patent) shows how easily prevention/attenuation or ex-vivo image changes are mistaken for reversal; a recovery arm with baseline and post-treatment measurement is required.
- In vivo adult dosing must measure iris separately from RPE/choroid, include adequate n (Shimshek eye EM was n=1 vehicle/n=2 treated), both sexes, and functional/structural ocular safety (including ERG/visual function where feasible). Constitutive/germline `bace2-/-` iris data (histology at 5-6 months; developmental vs adult-maintenance roles not distinguished) do not establish adult drug reversibility.
- Route-specific iris exposure/melanin binding is unmeasured for the named BACE inhibitors; generic melanin-binding IVIVC only provides plausibility. Cathepsin D and non-PMEL BACE2 substrates (insulin receptor, VEGFR3) remain separate safety/selectivity boundaries.
- No efficacy, reversibility, human iris outcome, dosing, or safety claim is established by this review; negative findings are search-scoped to the six workstreams and retained sources, not proof of global absence.

## Limits of this review

Most records are abstracts, full-text excerpts, trial registry/protocol text, or industry-authored studies; human pigment data are largely hair-color adverse events; only one mouse knockout histology dataset directly addresses iris melanin; the Rochin 2013 versus Shimshek 2016 knockout-colony RPE/fur discordance is unresolved; BACE1 loss/inhibition retinal findings are contested across studies; eye EM and some substudies are very small; no direct iris drug-concentration or melanin-binding measurement was found for any named BACE inhibitor; no human BACE2/PMEL/BACE-inhibitor iris-color grading or imaging result was found (separate prostaglandin and PMEL disease outcomes exist); and no iris-specific washout/reversibility study was identified. These limitations bound all conclusions and keep the program frontier, not established.
"""


def build_outcome_rows(retained_ids: set[str]) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for row in OUTCOME_MATRIX:
        for source_id in row["key_source_ids"].split("; "):
            if source_id not in retained_ids:
                raise AssertionError(f"outcome matrix references unretained source: {source_id}")
        rows.append(dict(row))
    return rows


def build_receipt(
    repo_root: Path,
    dossier: Path,
    policy_path: Path,
    script_path: Path,
    search_log: dict[str, Any],
    ledger_rows: list[dict[str, str]],
    outcome_rows: list[dict[str, str]],
    payload_hashes: dict[str, dict[str, Any]],
    output_hashes: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    policy_bytes = policy_path.read_bytes()
    script_bytes = script_path.read_bytes()
    retained_ids = [row["source_id"] for row in ledger_rows]
    excluded_ids = [row["source_id"] for row in search_log["dedupe"]["excluded_sources"]]
    expected_files = sorted(
        list(output_hashes.keys())
        + [f"payloads/{name}" for name in PAYLOAD_FILES]
        + ["receipt.json"]
    )
    receipt = {
        "schema": "reversible-iris-color-change/bace2-pmel-prior-art-receipt/1",
        "wave": 24,
        "date": DATE,
        "branch": BRANCH,
        "base_commit": BASE_COMMIT,
        "status": STATUS,
        "direct_genetic_mouse_iris_evidence": True,
        "adult_pharmacologic_iris_lightening_found": False,
        "reported_human_bace_iris_outcome_found": False,
        "iris_reversibility_found": False,
        "new_experiments": 0,
        "purchases": 0,
        "animal_work": 0,
        "claim_flag_definitions": {
            "direct_genetic_mouse_iris_evidence": "Direct mouse genetic iris/ciliary-body melanin histology exists (bace2-/-); not an adult pharmacologic result.",
            "adult_pharmacologic_iris_lightening_found": "No adult pharmacologic BACE2/PMEL/BACE-inhibitor iris lightening was found; six-week adult NB-360 did not change uveal melanin.",
            "reported_human_bace_iris_outcome_found": "No reported human iris-color or iris-melanin outcome for a BACE2/PMEL/BACE-inhibitor exposure; excludes prostaglandin-induced darkening and PMEL pigment-dispersion/pigmentary-glaucoma disease phenotypes.",
            "iris_reversibility_found": "No iris-specific post-treatment recovery/washout result for BACE2/PMEL/BACE-inhibitor lightening; hair, skin, melanoma-cell, and ex-vivo image changes are separate.",
            "new_experiments": "No new experiments were run in this review wave.",
            "purchases": "No purchases were made in this review wave.",
            "animal_work": "No animal work was performed in this review wave.",
        },
        "policy": POLICY_REL,
        "policy_sha256": sha256_bytes(policy_bytes),
        "script": BUILDER_REL,
        "script_sha256": sha256_bytes(script_bytes),
        "analysis_sources": {
            POLICY_REL: sha256_bytes(policy_bytes),
            BUILDER_REL: sha256_bytes(script_bytes),
        },
        "historical_preservation": {
            "preserved_unchanged": True,
            "wave22_receipt": WAVE22_RECEIPT_REL,
            "wave22_receipt_sha256": WAVE22_RECEIPT_SHA256,
            "wave23_receipt": WAVE23_RECEIPT_REL,
            "wave23_receipt_sha256": WAVE23_RECEIPT_SHA256,
            "unified_historical_counts": {"runs": 14, "outputs": 85, "tracked_input_pins": 21},
            "unified_counts_unchanged": True,
        },
        "counts": {
            "total_exa_calls": search_log["totals"]["total_exa_calls"],
            "total_numResults": search_log["totals"]["requested_search_result_slots"],
            "raw_record_rows": search_log["totals"]["raw_record_rows"],
            "unique_canonical_sources": search_log["totals"]["unique_canonical_sources"],
            "duplicate_rows_removed": search_log["totals"]["duplicate_rows_removed"],
            "excluded_low_quality_or_off_topic": search_log["totals"]["excluded_low_quality_or_off_topic"],
            "unique_retained_evidence_records": len(ledger_rows),
            "ledger_rows": len(ledger_rows),
            "outcome_matrix_rows": len(outcome_rows),
            "payload_files": len(PAYLOAD_FILES),
            "new_experiments": 0,
            "purchases": 0,
            "animal_work": 0,
        },
        "source_manifest": {
            "canonical_priority": ["doi", "pmid", "nct", "patent", "eudract", "url"],
            "payload_files": payload_hashes,
            "retained_source_ids": sorted(retained_ids),
            "excluded_source_ids": sorted(excluded_ids),
            "unique_canonical_sources": 54,
            "unique_retained_evidence_records": len(ledger_rows),
        },
        "outputs": output_hashes,
        "payload_sources": payload_hashes,
        "expected_artifact_files": sorted(output_hashes.keys()),
        "expected_payload_files": [f"payloads/{name}" for name in sorted(PAYLOAD_FILES)],
        "expected_file_inventory": expected_files,
        "deterministic_regeneration": {
            "enabled": True,
            "command": f"python3 -B {BUILDER_REL} --out-dir {DOSSIER_REL}",
            "canonical_serialization": "JSON indent=2 sort_keys=True UTF-8 newline; CSV lineterminator=\\n",
            "no_wall_clock_or_environment_fields": True,
            "verified_by": "python3 -B analysis/verify_bace2_pmel_prior_art.py --offline --receipt-sha256 <pinned> --mutation-tests --json",
        },
    }
    return receipt


def build_all(repo_root: Path = REPO_ROOT, out_dir: Path | None = None) -> dict[str, Any]:
    dossier = out_dir if out_dir is not None else repo_root / DOSSIER_REL
    dossier.mkdir(parents=True, exist_ok=True)
    payloads = load_payloads(dossier)
    groups, metadata = collect_groups(payloads)
    search_log = build_search_log(payloads, groups, metadata)
    for name in PAYLOAD_FILES:
        workstream = name[:-5]
        payload_path = dossier / "payloads" / name
        search_log["workstreams"][workstream]["payload_sha256"] = sha256_file(payload_path)

    ordered_keys = sorted(groups.keys())
    ledger_rows: list[dict[str, str]] = []
    for key in ordered_keys:
        if key in EXCLUSIONS:
            continue
        entries = groups[key]
        source_id, raw_url, _ = metadata[key]
        raw_urls = [entry["record"].get("url", "") for entry in entries]
        ledger_rows.append(build_ledger_row(key, entries, source_id, raw_urls))
    retained_ids = {row["source_id"] for row in ledger_rows}
    if len(ledger_rows) != 51:
        raise AssertionError(f"expected 51 ledger rows, got {len(ledger_rows)}")
    if len(set(row["source_id"] for row in ledger_rows)) != len(ledger_rows):
        raise AssertionError("duplicate source_id in ledger")
    outcome_rows = build_outcome_rows(retained_ids)

    files = {
        "PRIOR_ART_REVIEW.md": REVIEW_MD.encode("utf-8"),
        "evidence_ledger.csv": csv_bytes(ledger_rows, LEDGER_FIELDS),
        "outcome_matrix.csv": csv_bytes(outcome_rows, OUTCOME_FIELDS),
        "search_log.json": json_bytes(search_log),
    }
    for name, data in files.items():
        (dossier / name).write_bytes(data)

    payload_hashes: dict[str, dict[str, Any]] = {}
    for name in PAYLOAD_FILES:
        path = dossier / "payloads" / name
        payload_hashes[f"payloads/{name}"] = {"bytes": path.stat().st_size, "sha256": sha256_file(path)}
    output_hashes: dict[str, dict[str, Any]] = {}
    for name in sorted(files):
        path = dossier / name
        output_hashes[name] = {"bytes": path.stat().st_size, "sha256": sha256_file(path)}

    policy_path = repo_root / POLICY_REL
    script_path = repo_root / BUILDER_REL
    receipt = build_receipt(repo_root, dossier, policy_path, script_path, search_log, ledger_rows, outcome_rows, payload_hashes, output_hashes)
    (dossier / "receipt.json").write_bytes(json_bytes(receipt))
    return {
        "dossier": str(dossier),
        "counts": receipt["counts"],
        "receipt_sha256": sha256_file(dossier / "receipt.json"),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=REPO_ROOT)
    parser.add_argument("--out-dir", type=Path, default=None)
    args = parser.parse_args(argv)
    result = build_all(args.repo_root.resolve(), args.out_dir.resolve() if args.out_dir else None)
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
