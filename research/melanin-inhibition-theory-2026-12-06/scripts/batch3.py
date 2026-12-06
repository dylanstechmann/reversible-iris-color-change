import json
from desk_driver import call
runs=json.load(open('runs.json')); bid=runs['blueprint']['id']
r1=json.load(open('results.json')); r2=json.load(open('results2.json'))
allhits=[h for r in list(r1.values())+list(r2.values()) for h in r.get('result',{}).get('hits',[])]
def url(sub):
    for h in allhits:
        if sub.lower() in h['title'].lower(): return h['url']
    raise SystemExit("missing "+sub)
N=[
 ("Uveal melanocytes do not respond to or express receptors for alpha-melanocyte-stimulating hormone","paper","contradicts",
  "Cultured human iris- and choroid-derived melanocytes showed no proliferative or melanogenic response to alpha-MSH (0.1-100 uM) and no MC1R expression by Northern blot; ocular pigmented tissue lacked alpha-MSH by immunocytochemistry. If reproduced, a systemic MC1R antagonist (the 'opposite of melanotan') would be expected to leave iris pigment unchanged.",
  "Human cultured uveal (iris, choroid) melanocytes","Single laboratory; Northern blot is insensitive for low-abundance GPCR transcripts; cadaveric adult donors; no in vivo iris phenotype tested. RT-qPCR/single-cell confirmation needed."),
 ("Discovery of a Pan-Melanocortin Receptor Antagonist","paper","mixed",
  "Tetrapeptide antagonists built on Ac-DPhe(pI)-Arg-Nal(2')-X-NH2: the Orn analogue is a pan-antagonist (MC1R/MC3R/MC4R/MC5R) that increased feeding in mice; Ac-DPhe(pI)-DArg-Nal(2')-Arg-NH2 was reported as a 40-fold selective mouse MC1R antagonist (80 nM). Gives a concrete structural template for an anti-melanotan, and a documented MC4R appetite liability if selectivity is lost.",
  "Mouse receptors/in vivo feeding; abstract-level reading","Mouse MC1R potency does not establish human MC1R potency or any iris effect; peptide permeability/stability not addressed; full text not reviewed."),
 ("In-vivo inhibition of latanoprost induced iridal hyperpigmentation in rabbits","paper","supports",
  "Topical alpha-methyl-DL-tyrosine (0.5-2%) reduced latanoprost-induced iris darkening and melanin content in rabbits without reported histopathology. The only iris-local pharmacological pigment-suppression precedent found in this search.",
  "Rabbit (colour-named groups)","Prevention of induced darkening, not lightening of baseline pigment; small colour-observer assessment; unusual group design; abstract only; metyrosine also inhibits tyrosine hydroxylase (catecholamine effects)."),
 ("KT-939: A Next-Generation Human Tyrosinase Inhibitor","paper","supports",
  "Human tyrosinase inhibitor reported with lower IC50 than thiamidol in the same study; supplies a resorcinol-class scaffold for an iris-local prodrug programme. Existing repo analysis already compares it with thiamidol.",
  "Cell lysate / MNT-1 / clinical-cosmetic skin context","Skin cosmetic context; no iris or ocular exposure data; washout in iris cells unknown."),
 ("Inhibition of Human Tyrosinase Requires Molecular Motifs Distinctively Different from Mushroom Tyrosinase","paper","supports",
  "Establishes thiamidol as a reversible human-tyrosinase inhibitor and warns that mushroom-tyrosinase potency does not transfer to the human enzyme.",
  "Human enzyme, human skin melanocytes","Skin; not iris; assays on recombinant/cell systems."),
 ("Latanoprost-induced pigmentation in human iridial melanocytes is fibroblast dependent","paper","mixed",
  "Iris pigmentation by a prostaglandin analogue required fibroblast co-culture, indicating a paracrine stroma-to-melanocyte route. Implies iris pigment suppression may also be achievable by targeting stromal signalling rather than melanocytes directly.",
  "Human iridial melanocyte/fibroblast co-culture","Direction is pigment induction; translation to suppression of baseline pigment untested."),
 ("Spherical Nucleic Acids for Topical Treatment of Hyperpigmentation","paper","supports",
  "Antisense oligonucleotide plus tyrosinase-inhibitor prodrug on a spherical nucleic acid reduced melanin in B16F10 cells and in a UVB hyperpigmentation mouse model. Precedent for reversible oligonucleotide-level TYR knockdown.",
  "Mouse melanoma cells; mouse skin","Skin delivery; melanoma line; not iris; durability and reversibility not characterised here."),
 ("Self-Delivering RNAi Compounds for Reduction of Hyperpigmentation","paper","supports",
  "Self-delivering TYR-targeting RNAi (INTASYL RXI-231) reduced TYR mRNA, dopachrome formation and melanin in normal human melanocytes and a 3D epidermal model.",
  "Human melanocytes; 3D epidermis","Epidermis only; ocular safety and delivery not evaluated."),
 ("Imatinib mesylate causes hypopigmentation in the skin","paper","supports",
  "Clinical precedent that KIT-axis inhibition lightens skin and hair systemically; reported as reversible after stopping in clinical literature (reversibility claim needs primary-source check). A non-MC1R systemic route in principle.",
  "Human patients (case reports)","Cancer drug with substantial toxicity; iris effect not documented in the retrieved record; KIT dependence of adult iris melanocytes unverified."),
 ("Comprehensive Pharmacokinetic Evaluation of High Melanin Binder Levofloxacin in Rabbits","paper","supports",
  "High-melanin-binding drug dosed as eye drops gave prolonged exposure in pigmented ocular tissue, supporting melanin affinity as an iris/uveal depot mechanism - and a reversibility risk because release is slow.",
  "Rabbit (pigmented)","Antibiotic not a pigment modulator; iris-specific concentrations not extracted from abstract."),
 ("Bimatoprost Intracameral Implant","other","supports",
  "Approved intracameral sustained-release implants (bimatoprost, travoprost) show a regulatory/clinical precedent for months-long anterior-chamber depot delivery, the most plausible physical route for an iris-targeted inhibitor.",
  "Human glaucoma patients","Delivery precedent only; no pigment-inhibitor payload; implant exchange and endothelial safety limit cosmetic use."),
 ("A comparative GWAS of eye colour in light and dark eye genetic backgrounds defined by HERC2 rs12913832","paper","mixed",
  "HERC2 rs12913832 defines light vs dark genetic backgrounds in which different loci modulate eye colour, so an enhancer edit would produce a genotype-dependent shift rather than a fixed outcome.",
  "Human cohort GWAS","Association study; no editing evidence; effect sizes depend on ancestry/background."),
]
out=[]
for sub,kind,direction,claim,species,conf in N:
    try: u=url(sub)
    except SystemExit:
        u=""
    out.append(call("/api/notes",{"blueprint_id":bid,"title":sub[:200],"url":u,"claim":claim,"species":species,"confounders":conf,"kind":kind,"direction":direction}))
print(len(out))
CAMP=[
 ("Local resorcinyl-thiazole tyrosinase-inhibitor prodrug eyedrop","Human tyrosinase (TYR) in iris stromal melanocytes","Human iridial melanocytes; porcine/human iris explants; 3D pigmented models","Iris stroma","A phenol-masked ester prodrug of a reversible resorcinyl-thiazole TYR inhibitor (thiamidol/KT-939 class) may cross cornea, be unmasked in aqueous/iris, and lower new melanin synthesis without killing melanocytes.","Melanin content, TYR activity (dopachrome), viability, free intracellular compound and washout recovery half-time in iris melanocytes.","No iris-melanocyte TYR inhibition at non-cytotoxic exposure, no unmasking of the prodrug in ocular tissue, or irreversible loss of melanocytes.","Hypothesis only","Paired exposure/withdrawal matrix in iris melanocytes and ex vivo iris; prodrug stability in aqueous humour surrogate","https://doi.org/10.1016/j.jid.2018.01.019"),
 ("Intracameral sustained-release TYR inhibitor or TYR/OCA2 oligonucleotide","TYR or OCA2 activity/mRNA","Human iridial melanocytes; pigmented ex vivo anterior segment","Iris stroma via anterior chamber","A depot (polymer implant or oligonucleotide conjugate) in the anterior chamber maintains local suppression for months and is reversible when the depot is exhausted or removed.","Iris melanin per tissue mass, TYR/OCA2 transcript and protein, endothelial cell density, intraocular pressure, depot release kinetics.","Corneal endothelium toxicity, inflammation, or no tissue-level melanin change over a physiologically relevant interval.","Hypothesis only","Release-kinetics and tissue-uptake study in pigmented animal/ex vivo model","https://doi.org/10.1021/jacs.0c12044"),
 ("HERC2 enhancer (rs12913832) base edit or CRISPRi to lower OCA2","HERC2 intron-86 enhancer / OCA2 promoter","Cultured human melanocytes by genotype; iris organ culture","Iris stromal melanocytes","Converting the brown-associated A allele to the blue-associated G allele (ABE) or silencing the enhancer (dCas9-KRAB) lowers OCA2 and melanin in a genotype-dependent way; transient CRISPRi or re-editing gives a route back.","OCA2 mRNA, melanosome pH, melanin content by genotype; on/off-target edits; durability and reversibility after dCas9 loss.","No OCA2 or melanin shift in melanocytes homozygous for the brown allele, or edits cannot be delivered to adult iris melanocytes.","Hypothesis only","Genotyped melanocyte lines; guide/PAM feasibility audit","https://doi.org/10.1038/s41598-026-44580-8"),
 ("Systemic MC1R antagonist peptide ('opposite of melanotan')","MC1R (cAMP-PKA-MITF) antagonism/inverse agonism","Human melanocytes by anatomical origin (skin vs iris vs choroid)","Systemic; iris reached via circulation","Antagonists built on D-Nal(2')/D-Phe(pI)-Arg motifs, ideally MC1R-selective (LTT1-44 class) and long-acting, would lighten skin/hair; whether they lighten the iris depends on iris melanocyte MC1R.","MC1R transcript/protein and cAMP response in human iris melanocytes; antagonist pigment effect in iris vs skin melanocytes; MC3R/MC4R selectivity panel.","Iris melanocytes lack functional MC1R (as reported in Li 2006): no iris effect expected even if skin lightens; or MC4R antagonism causes appetite increase.","Hypothesis only","Receptor expression and cAMP assay panel before any peptide work","https://doi.org/10.1021/acs.jmedchem.3c00432"),
 ("Melanin-affinity iris depot (eyedrop or oral)","Drug-melanin binding as selectivity mechanism","Pigmented vs albino models; iris melanocytes","Iris/uveal melanin","A TYR inhibitor engineered with a basic lipophilic amine accumulates in iris melanin, sustaining local exposure at low systemic dose.","Melanin-binding fraction, iris:plasma ratio in pigmented vs albino tissue, release kinetics after withdrawal.","Retention is so slow that reversibility is lost, or bound drug causes phototoxicity/uveitis.","Hypothesis only","Melanin binding assay; cassette PK in pigmented vs albino models","https://doi.org/10.1167/iovs.65.12.14"),
 ("Non-MC1R routes: KIT/SCF axis and stromal paracrine signals","KIT, FP-receptor/fibroblast paracrine route, cAMP inputs other than MC1R","Human iridial melanocytes with/without fibroblast co-culture","Iris stroma","If iris melanocytes lack MC1R, partial and transient modulation of KIT or stromal paracrine signals may be the practical systemic or local lever, with melanocyte survival as the constraint.","Melanin and viability vs KIT-pathway inhibition dose in iris melanocyte/fibroblast co-culture; recovery after withdrawal.","Loss of melanocyte survival or no pigment change at tolerated exposure.","Hypothesis only","Iris melanocyte-fibroblast co-culture panel","https://doi.org/10.1016/j.exer.2003.12.003"),
 ("Iris-selective subcutaneous peptide via blood-aqueous barrier access","Targeting/permeation of anterior-chamber melanocytes from blood","Pigmented animal ocular distribution; ex vivo iris","Iris (anterior segment)","A peptide would need albumin binding for long half-life, enough free fraction to cross the blood-aqueous barrier, and melanin or melanocyte affinity to concentrate; computed size/polarity suggest passive entry is unlikely.","Aqueous-humour and iris concentration after systemic dosing in pigmented vs albino animals; free fraction.","No measurable iris exposure above plasma-equivalent levels; non-specific uptake in skin/choroid/inner ear melanocytes.","Hypothesis only","Distribution study; compare with computed MW/TPSA table","https://doi.org/10.1167/iovs.65.12.14"),
]
for t,tgt,sp,ti,hyp,ep,fal,st,sd,ref in CAMP:
    c=call("/api/campaigns",{"blueprint_id":bid,"title":t,"target":tgt,"species":sp,"tissue":ti,"hypothesis":hyp,"endpoint":ep,"falsifier":fal,"evidence_stage":st,"study_design":sd,"reference_url":ref})
    print(c['id'][:8],t[:60])
