# Theories for reversible melanin suppression in the iris: local and systemic routes

*Created 2026-12-06. Project: reversible-iris-color-change (formerly iris-color-without-contacts). Personal hobby and learning project. The literature searches and descriptor calculations were run by an AI agent (Antigravity, Claude) through the regen-workbench Research Desk; the structure proposals are the agent's hypotheses. Nothing here has been reviewed by the owner or by a scientist, and it is not a treatment, a dosing plan or evidence of clinical suitability.*

## Bottom line

1. **The most defensible iris-local theory is reversible human-tyrosinase (TYR) inhibition delivered locally**: a phenol-masked prodrug of a resorcinyl-thiazole inhibitor (thiamidol/KT-939 class) as an eyedrop, or the same payload (or a TYR/OCA2 oligonucleotide) in an anterior-chamber depot. It keeps melanocytes alive, and its effect ends when the drug is cleared.
2. **A systemic "opposite of melanotan" (MC1R antagonist) faces both an iris-biology falsifier and a structural inverse-agonism barrier.** Human iridial melanocyte responsiveness to α-MSH is contested and culture-medium-dependent in vitro ([Li et al., 2006](https://pubmed.ncbi.nlm.nih.gov/17003446/) negative vs [Smith-Thomas et al., 2001](https://pubmed.ncbi.nlm.nih.gov/11549114/) positive in Green's medium and negative in MCDB153). Our follow-up 16-gene reanalysis of 57,422 adult human iris nuclei ([IRIS_SIGNALING_REPORT.md](../../analysis/iris-signaling-extension-run-2026-12-06/IRIS_SIGNALING_REPORT.md), GSE199013) detected `MC1R` in only **0.02% (4/17,811)** of anterior stromal `Uveal_Melanocyte` nuclei—matching non-melanocyte background (`0.02%` in `Iris_Fibro`, `0.06%` in `Iris_PPE`) while `TYR` (93.27%) and the GPCR `EDNRB` (85.29%) were robustly detected in the same nuclei (snRNA-seq GPCR dropout caveat still applies). Separately, RCSB cryo-EM structure `9K3P` (Aug 2025) resolves **unliganded human MC1R–Gs**, demonstrating constitutive basal signaling that neutral antagonism alone may not silence.
3. **The antagonist chemistry is real and specific.** Melanotan II becomes an antagonist with one residue swap (D-Phe to D-Nal(2')), and 2023 tetrapeptides built on D-Phe(pI)-Arg-Nal(2')-X include a reported 40-fold MC1R-selective antagonist. Losing MC4R selectivity causes a documented appetite increase in mice.
4. **An iris-selective subcutaneous peptide is the weakest idea.** The computed peptides have molecular weight 800 to 1250 Da and polar surface area 250 to 390 Å², so passive entry across the blood-aqueous barrier is unlikely. Selectivity would have to come from melanin binding or a receptor, and neither has been shown for a peptide.
5. **Gene-level edits split into two kinds.** Permanent knockouts of TYR or OCA2 defeat reversibility. A base edit at the HERC2 enhancer (rs12913832) mimics the natural blue-eye switch. Reversible gene-level suppression (antisense or siRNA against TYR, or transient CRISPRi) is the more consistent option.

## What the iris colour question demands

- Iris colour is set mainly by melanin in stromal melanocytes. The posterior iris pigment epithelium (PPE/IPE) is pigmented in everyone and is not a realistic lightening target. Crucially, this repo's prior reanalysis of the 57,422-nucleus adult human iris atlas ([IRIS_TARGET_REPORT.md](../../analysis/iris-atlas-run-2026-10-17/IRIS_TARGET_REPORT.md)) detected `TYR` in 93.3% of stromal `Uveal_Melanocyte` nuclei and 76.4% of posterior `Iris_PPE` nuclei, and `OCA2` in 54.7% and 87.4% respectively — meaning enzyme selectivity does not equal anterior-compartment selectivity. The practical ceiling is therefore a lighter stromal pigment load, not a different eye.
- The repo's balance model shows why a synthesis inhibitor alone may be slow. It gives 79.5% of pigment remaining after seven years at 5% production with a 20-year pigment half-life ([mechanism-shortlist.md](../mechanism-shortlist.md)). Routes that also remove pigment are covered there.
- Reversibility rules out melanocytotoxic chemistry. Hydroquinone, monobenzone and other cytotoxic depigmenters are listed below only as exclusions.

## Evidence tiers used below

| Tier | Meaning |
| --- | --- |
| T1 | Human clinical data in a pigment indication |
| T2 | Human cells or tissue in vitro |
| T3 | Animal data |
| T4 | Mechanistic reasoning or computation only |

Every route below is T4 for the iris unless stated.

## Track A. Iris-local routes

### A1. Eyedrop: reversible TYR inhibitors and their prodrugs (strongest)

Reference inhibitors already in the repo's shortlist are thiamidol (T1 to T2, skin) and 4-butylresorcinol. The Desk added KT-939, reported with a lower IC50 than thiamidol in the same study (2025, skin-cosmetic context).

**Proposed structures (hypotheses, not synthesised).** The aim is to raise corneal permeation by masking the two phenols, which carry most of the polarity, while keeping the resorcinol pharmacophore for after unmasking.

| Design | SMILES | MW | cLogP | TPSA (Å²) | HBD |
| --- | --- | ---: | ---: | ---: | ---: |
| Thiamidol (reference) | `CC(C)C(=O)Nc1nc(-c2ccc(O)cc2O)cs1` | 278.3 | 2.82 | 82.5 | 3 |
| Thiamidol diacetate | `CC(C)C(=O)Nc1nc(-c2ccc(OC(C)=O)cc2OC(C)=O)cs1` | 362.4 | 3.26 | 94.6 | 1 |
| Thiamidol dipivalate | `CC(C)C(=O)Nc1nc(-c2ccc(OC(=O)C(C)(C)C)cc2OC(=O)C(C)(C)C)cs1` | 446.6 | 5.31 | 94.6 | 1 |
| 4-Butylresorcinol (reference) | `CCCCc1ccc(O)cc1O` | 166.2 | 2.44 | 40.5 | 2 |
| 4-Butylresorcinol diacetate | `CCCCc1ccc(OC(C)=O)cc1OC(C)=O` | 250.3 | 2.88 | 52.6 | 0 |
| Phenylethyl resorcinol | `CC(c1ccccc1)c1ccc(O)cc1O` | 214.3 | 3.25 | 40.5 | 2 |
| Oxyresveratrol | `Oc1ccc(/C=C/c2cc(O)cc(O)c2)c(O)c1` | 244.2 | 2.68 | 80.9 | 4 |

The values are RDKit calculations from the SMILES ([candidates.csv](candidates.csv)). They are not measured permeability, stability or potency. The diacetate lowers hydrogen-bond donors from 3 to 1 with only a modest rise in polar surface area. The dipivalate is more lipophilic and slower to hydrolyse, which suits a depot but risks incomplete unmasking. Ester hydrolysis in cornea, aqueous humour and iris is the key unknown, and the Desk's prodrug search returned no usable literature on it.

**Analog neighbourhood from the Desk.** Single fluoro, methyl or hydroxy substitutions at each free aromatic C-H of thiamidol (12 variants) and 4-butylresorcinol (9 variants) were enumerated within the stated property filter (MW ≤ 450, TPSA ≤ 110). They are structural neighbours only and carry no activity information. See the `variants:` runs in [desk-run-index.json](desk-run-index.json).

**Weak iris-local pharmacological precedents (already registered in this repo).** Two studies test α-methyl-tyrosine (metyrosine) against latanoprost-induced melanogenesis rather than baseline lightening:
- [Drago et al., 1999](https://pubmed.ncbi.nlm.nih.gov/9986745/) (T2, cultured human uveal melanocytes from brown and brown-blue irides): α-methyl-p-tyrosine prevented latanoprost-induced melanin and tyrosinase increases; iris-specific target selectivity and clearance of pre-existing pigment were not established.
- [Sadiq et al., 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9674870/) (Heliyon 2022, T3, 12 rabbits, 3 per cohort): topical α-methyl-DL-tyrosine (0.5–2%) reduced latanoprost-induced iris darkening in one co-treated cohort ("blue" is an ear-mark label, not blue irides; the abstract and results table conflict on the control value, 3.73 vs 13.73 µg/g). Inhibitor-only eyes showed no significant baseline melanin difference, and systemic signs were reported in the inhibitor-only cohort; metyrosine also inhibits tyrosine hydroxylase (catecholamine confounder). See full critique in [pigment-evidence-register.md](../pigment-evidence-register.md).

**Falsifier.** No iris-melanocyte TYR inhibition at non-cytotoxic exposure; no prodrug unmasking in ocular tissue; or irreversible melanocyte loss.

### A2. Oral drug with iris selectivity through melanin binding

Basic lipophilic amines (chloroquine-type) and several oral/topical drugs bind anionic melanin and accumulate in pigmented uveal tissue. Three concrete ocular-PK precedents frame both the opportunity and the trap:
- **Topical enrichment:** [Fukuda & Sasaki, 1994](https://pubmed.ncbi.nlm.nih.gov/8090430/) (already registered) showed topical sparfloxacin uptake in iris-ciliary tissue ranked brown > blue > albino rabbits, and [Bahrpeyma et al., 2024](https://pubmed.ncbi.nlm.nih.gov/39382881/) (IOVS, PMID 39382881, T3) reported that topical levofloxacin eye drops yielded **255- to 951-fold higher AUC** in pigmented versus albino rabbit ocular tissues with weeks-long retention.
- **Oral ocular enrichment:** [Boyer et al., 2022](https://pubmed.ncbi.nlm.nih.gov/36301553/) (TVST, PMID 36301553, T3) showed that oral danicopan (a complement factor D inhibitor) cleared from most tissues within 24 hours in rats while retaining high, sustained exposure in pigmented ocular tissues via melanin binding.

- **Theory:** a TYR-inhibitor pharmacophore carrying a basic amine side chain would concentrate in iris melanin from a low systemic or topical dose. A candidate probe is the amino-amide analogue `CN(C)CCCC(=O)Nc1nc(-c2ccc(O)cc2O)cs1` (MW 321.4, cLogP 2.50, TPSA 85.7), which is not synthesised.
- **Conflict with the project goal:** melanin binding creates a slow-release reservoir — and as shown in this repo's [exposure and pigment-feedback model](../../analysis/exposure-run-2026-10-17/MODEL_REPORT.md), strong pigment binding can cause prolonged post-withdrawal suppression or slow washout, while chloroquine-type retention is associated with ocular phototoxicity and retinopathy. Melanin binding is a trade-off to measure, not a free benefit.
- **Falsifier:** retention so slow that washout recovery fails, or measurable photo-toxicity or uveitis signals.

### A3. Anterior-chamber depot (intracameral)

Intracameral sustained-release implants for bimatoprost and travoprost are approved glaucoma products, so months-long depot delivery to the iris has clinical precedent (T1 for delivery only). Two payload theories:

- **Small-molecule TYR inhibitor** (A1 structures) in a polymer depot.
- **Oligonucleotide against TYR or OCA2.** Skin precedents include a bifunctional spherical nucleic acid (TYR antisense + tyrosinase-inhibitor prodrug) that lowered melanin in B16F10 cells and a UVB mouse model ([Fang et al., 2021](https://pubmed.ncbi.nlm.nih.gov/33433203/), JACS, PMID 33433203) and the self-delivering TYR RNAi compound RXI-231 in normal human melanocytes and 3D epidermis ([Maxwell et al., 2024](https://pubmed.ncbi.nlm.nih.gov/39741580/), CCID, PMID 39741580, T2). An earlier non-peer-reviewed patent already in this repo's register ([Greenberg / Aurora Pharmaceuticals, WO2024201471A1](https://patents.google.com/patent/WO2024201471A1/en)) also discloses OCA2-siRNA in 14-day ex-vivo mouse iris explants, though without chemical melanin mass, same-sample OCA2 knockdown verification, or repigmentation testing. Oligonucleotides are cleared over time, so reversibility is built in.
- **Constraints:** endothelial cell toxicity, intraocular inflammation and pressure, and implant exchange make this a clinical-grade procedure, not a cosmetic one.

### A4. CRISPR and other gene-level routes

| Option | Mechanism | Reversible? | Assessment |
| --- | --- | --- | --- |
| **Base edit at HERC2 rs12913832** (A to G with an adenine base editor) | The enhancer in HERC2 intron 86 loops to the OCA2 promoter ([Sturm et al., 2008](https://pmc.ncbi.nlm.nih.gov/articles/PMC2427173/); [Visser et al., 2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC3290780/) in epidermal melanocytes). The G allele is the blue-associated one and lowers OCA2 expression; note cross-trait skin/hair association ([Branicki et al., 2009](https://pubmed.ncbi.nlm.nih.gov/19208107/)). | Only by re-editing (a cytosine base editor could reverse G to A). | Best-supported genetic lever, but the outcome depends on genotype and background ([Abbatangelo et al., 2026](https://pubmed.ncbi.nlm.nih.gov/41872255/), Sci Rep, PMID 41872255). It lowers OCA2 and does not abolish it. PAM availability, guide design, and delivery to adult iris melanocytes are unresolved. |
| **dCas9-KRAB (CRISPRi) at the enhancer** | Silences the enhancer without cutting DNA. | In principle, when dCas9 expression ends. KRAB can leave durable epigenetic memory, so reversibility is unproven. | Reasonable in cultured melanocytes. No iris delivery evidence. |
| **Antisense or siRNA against TYR or OCA2** | Lowers transcript, no DNA change. | Yes, with oligonucleotide clearance. | Most consistent with the goal. Skin precedents exist (above). |
| **Knockout of TYR, OCA2, SLC45A2** | Albinism-like loss of pigment. | No. | Rejected: permanent, with photophobia and glare costs. |
| **Knockdown of MITF** | Master regulator. | Risky. | Rejected: melanocyte survival depends on MITF. |

Delivery is the shared weak point. AAV tropism for stromal melanocytes is poor, lipid nanoparticles are not proven for the iris, and the only access route is intracameral injection.

### A5. Iris-selective subcutaneous peptide

The user's third local idea. The Desk's computed values argue against passive entry:

| Peptide (literature sequence) | MW | cLogP | TPSA (Å²) | HBD |
| --- | ---: | ---: | ---: | ---: |
| Ac-DPhe(pI)-DArg-Nal(2')-Arg-NH₂ (selective MC1R antagonist class) | 841.8 | 0.20 | 283.3 | 11 |
| Ac-DPhe(pI)-Arg-Nal(2')-Orn-NH₂ (pan-melanocortin antagonist) | 799.7 | 0.68 | 247.4 | 9 |
| Nonapeptide-1 (vendor MC1R antagonist; free N-terminus corrected in [extended_descriptors.csv](../../analysis/melanin-chemistry-followup-2026-12-06/extended_descriptors.csv), prior N-acetylated model was 1248.6 Da) | 1206.5 | 0.70 | 388.0 | 13 |

Iris vessels and the ciliary epithelium form the blood-aqueous barrier. For a subcutaneous peptide to act in the iris it would need (a) a long half-life, for example albumin binding or lipidation, (b) enough free fraction, (c) a transport or entry route into aqueous humour, and (d) affinity to concentrate in iris melanocytes or melanin. None of that has evidence here. A peptide that also concentrates in skin, choroid and inner-ear melanocytes would carry off-target depigmentation. **Verdict:** test as a pigmented-animal distribution question, and prefer local routes for the iris.

## Track B. Systemic "opposite of melanotan"

### B1. What melanotan does and what reversing it means

- **Melanotan I (afamelanotide, NDP-α-MSH):** Ac-Ser-Tyr-Ser-Nle-Glu-His-D-Phe-Arg-Trp-Gly-Lys-Pro-Val-NH₂.
- **Melanotan II:** Ac-Nle-cyclo[Asp-His-D-Phe-Arg-Trp-Lys]-NH₂ (MW 1024). Both are MC1R agonists that raise cAMP and drive MITF and TYR.
- **Opposite strategies:** block MC1R (antagonist), suppress MC1R's constitutive signal (inverse agonist), or act downstream.

### B2. Antagonist and inverse-agonist structures (ranked)

1. **D-Nal(2') switch peptides.** Replacing D-Phe with D-Nal(2') in melanotan II gives SHU9119, an antagonist at MC3R/MC4R—but crucially **not** at MC1R: cryo-EM structure `7F4I` (audited in [CHEMISTRY_FOLLOWUP_REPORT.md](../../analysis/melanin-chemistry-followup-2026-12-06/CHEMISTRY_FOLLOWUP_REPORT.md)) resolves SHU9119 bound inside the **active Gs-coupled human MC1R pocket**, sharing 18 of 20 contact residues and the `GLU94`/`ASP117`/`ASP121` `Ca²⁺` bridge with afamelanotide (`7F4H`). Furthermore, `9K3P` (Aug 2025) resolves **unliganded constitutive MC1R–Gs**, implying that silencing MC1R requires inverse agonism rather than neutral antagonism. [Ericson et al., 2023](https://europepmc.org/article/MED/37307241) (J Med Chem, PMID 37307241, abstract-level reading) extend the scaffold on tetrapeptides: `Ac-DPhe(pI)-Arg-Nal(2')-Orn-NH₂` is a pan-antagonist (MC1R, MC3R, MC4R, MC5R) that increased feeding in mice, while compound 8 (`LTT1-44`, `Ac-DPhe(pI)-DArg-Nal(2')-Arg-NH₂`) had 80 nM mouse MC1R antagonist potency and ≥40-fold selectivity over mouse MC3R, MC4R, and MC5R (human MC1R potency not established in the abstract). **This is the cleanest anti-melanotan template**, and it comes with a built-in selectivity problem (see B4). Check the PubChem SHU9119 record before using it for modelling: its SMILES depicts the D-Nal residue as a partly saturated indoline, a database depiction issue.
2. **AgRP/ASIP-derived peptides.** ASIP is the endogenous MC1R antagonist and inverse agonist; in murine melanocytes ([Le Pape et al., 2008](https://pubmed.ncbi.nlm.nih.gov/18627531/), already registered), ASIP switched melanin synthesis off within one day and lightened cells via turnover dilution without destroying existing melanin. By contrast, AgRP(83–132) acts as an inverse agonist primarily at MC4R, and the β-hairpin octapeptide `c[Pro-Arg-Phe-Phe-Dap-Ala-Phe-DPro]` ([Ericson et al., 2015](https://pubmed.ncbi.nlm.nih.gov/25898270/), J Med Chem, PMID 25898270) is sub-nanomolar and >160-fold **mMC4R-selective** — illustrating that AgRP mimetics point the wrong way on selectivity unless specifically re-engineered from ASIP for MC1R over MC4R.
3. **Nonapeptide-1 (Melanostatine-5).** A cosmetic MC1R antagonist peptide. Treat its potency claims as vendor-level until the primary data are checked.
4. **Do not use β-defensin 3 as an antagonist.** Human and mouse β-defensin 1 and 3 act as full micromolar **agonists** at melanocortin receptors ([Ericson et al., 2018](https://europepmc.org/article/MED/29578343), PMID 29578343), and the canine black-coat trait comes from a β-defensin variant that shifts dogs toward eumelanin. It is not a lightening tool.

### B3. Non-MC1R systemic routes

| Route | Why it is relevant | Limits |
| --- | --- | --- |
| **KIT/SCF inhibition** (imatinib-class) | Clinical skin and hair hypopigmentation is documented, reported as reversible on stopping (needs a primary-source check). | Cancer drugs with real toxicity. Dependence of adult iris melanocytes on KIT is unverified. |
| **Oral tranexamic acid** | Lightens melasma in trials. | Acts through the keratinocyte/UV axis, so iris relevance is not supported. |
| **Oral TYR inhibitor** | Would reach melanocytes through the circulation. | No validated oral human TYR inhibitor. Phenylthiourea is a tool compound only (thyroid effects). |
| **Downstream cAMP/PKA blockade** | Lowers the MC1R signal. | Not selective. |
| **Prostaglandin/FP, EP₂, ETB, and β-adrenergic axes** | Latanoprost darkens the iris in a fibroblast-dependent manner ([Smith-Thomas et al., 2004](https://pubmed.ncbi.nlm.nih.gov/15051478/)); meanwhile [Sharif & Crider, 2011](https://pubmed.ncbi.nlm.nih.gov/21405953/) (already registered) showed cultured human iridial melanocytes lack functional FP receptors but express functional ETB (ET-1) receptors and cAMP responses to PGE₂ (EP₂) and isoproterenol (β-adrenergic). | Evidence is for induction or acute signaling, not baseline iris pigment suppression; systemic β- or ETB-blockade carries major cardiovascular/ocular effects. |

### B4. Systemic risks to carry through any systemic idea

- **MC4R off-target:** hyperphagia and weight gain (feeding increase shown in mice for the pan-antagonist).
- **Photoprotection loss:** MC1R loss of function is the red-hair phenotype, with higher UV sensitivity and melanoma association.
- **Other pigmented tissues:** skin and hair lightening (the intended effect), plus choroid and RPE melanin, inner-ear melanocytes and leptomeningeal melanocytes.
- **Peptide issues:** immunogenicity, short half-life, injection-site effects.

## The central falsifier for Track B

Primary human-iris evidence on MC1R/α-MSH is **conflicted and culture-condition-dependent** (both studies are already registered in [pigment-evidence-register.md](../pigment-evidence-register.md) and summarized in [iris-cell-sourcing-note.md](../iris-cell-sourcing-note.md)):

- **[Li et al., 2006](https://pubmed.ncbi.nlm.nih.gov/17003446/) (IOVS 47:4507, PMID 17003446):** cultured human iris- and choroid-derived melanocytes from five adult cadaveric donors showed no proliferation or melanogenic response to α-MSH (0.01–100 µM), TYR, TRP-1 and TRP-2 were unchanged, MC1R was not detected by Northern blot, and pigmented ocular tissue lacked α-MSH by immunocytochemistry. The authors concluded that ocular pigmentation does not appear to be regulated by melanocyte-stimulating hormone.
- **[Smith-Thomas et al., 2001](https://pubmed.ncbi.nlm.nih.gov/11549114/) (Pigment Cell Res 14:298, PMID 11549114):** cultured human choroidal (3 of 3 cultures) and iridial (2 of 3 cultures) melanocytes *did* show increased DOPA-oxidase activity to α-MSH when grown in Green's medium, whereas the *same* cells grown in MCDB153 were unresponsive to α-MSH.

- **Why it matters:** if adult human iris stromal melanocytes lack functional MC1R signaling in vivo (as Li et al. conclude, consistent with clinical afamelanotide / tanning-peptide experience darkening skin rather than irides), then a systemic MC1R antagonist would lighten skin and hair while leaving iris colour unchanged. Conversely, if MC1R is expressed conditionally or at low copy number (below Northern blot sensitivity), receptor blockade might only blunt stimulated signaling rather than baseline pigment.
- **Completed in-silico check (GSE199013, 57,422 adult human iris nuclei; [IRIS_SIGNALING_REPORT.md](../../analysis/iris-signaling-extension-run-2026-12-06/IRIS_SIGNALING_REPORT.md)):**
  - `MC1R` was detected in only **0.02% (4/17,811)** of anterior stromal `Uveal_Melanocyte` nuclei (matching background: `0.02%` in `Iris_Fibro`, `0.06%` in `Iris_PPE`), with `POMC` at `0.42%` and `ASIP` at `1.17%`. While single-nucleus 10x 3' RNA-seq under-detects low-copy intronless GPCRs, the result aligns with Li et al. (2006) rather than high constitutive `MC1R` transcription.
  - By contrast, in the same nuclei: **`EDNRB` (ETB receptor)** was detected in **85.29% (15,191/17,811)** of anterior stromal `Uveal_Melanocyte` nuclei (`86.98%` of `TYR+` nuclei) versus only **7.44%** of posterior `Iris_PPE` (>11× anterior-stroma enrichment, though `Vasc_Endo` also shows `45.61%`, creating a vascular-safety caveat); **`PTGFR` (FP)** was enriched ~9× in `Iris_Fibro` (`10.37%`) over `Uveal_Melanocyte` (`1.20%`, directly mirroring fibroblast-dependent latanoprost action); and **`KIT`** was detected in `1.69%` of stromal melanocytes (`1.43%` PPE; `KITLG` `16.26%` in `Iris_Fibro`).
- **Remaining wet-lab check and sourcing constraint:** confirming functional protein/pharmacology (RT-qPCR + α-MSH/NDP-MSH cAMP dose-response, or ETB/KIT modulation) still requires real human anterior iris stromal melanocytes. Per [iris-cell-sourcing-note.md](../iris-cell-sourcing-note.md), **no commercial vendor sells human iris stromal melanocytes** (commercial "iris cells" are posterior IPE or stromal fibroblasts), so functional testing requires eye-bank donor isolation or an academic collaboration.
- **Computational chemistry, structural & Wave 2 follow-ups (2026-12-06):**
  - [CHEMISTRY_FOLLOWUP_REPORT.md](../../analysis/melanin-chemistry-followup-2026-12-06/CHEMISTRY_FOLLOWUP_REPORT.md): experimental RCSB pocket-contact audit (`7F4H`/`7F4I`/`9K3P` MC1R, `5M8Q`/`9EY5`/`9EY7` TYRP1 Zn²⁺ homolog, `7RK7` TYR rejection, `0` OCA2 structures, `5XPR` EDNRB, `1T46` KIT) and 11-drug MST melanin-binding structural coverage benchmark (all Track A probes outside measured MST domain, max Morgan Tanimoto `0.119–0.231`).
  - [EDNRB_OCULAR_REPORT.md](../ednrb-ocular-deep-dive-2026-12-06/EDNRB_OCULAR_REPORT.md) & [ANTERIOR_SELECTIVITY_REPORT.md](../../analysis/iris-anterior-selectivity-2026-12-06/ANTERIOR_SELECTIVITY_REPORT.md): Research Desk EDNRB/ocular-esterase deep dive (`Sharif & Crider 2011` PMID `21501081`, `Resch 2009` PMID `18719081`, `Hammid 2022` PMID `36195336`, `Li 2025` PMID `40896888`) plus 59,413-gene `GSE199013` scan revealing a stromal `Iris_Fibro` `EDN3` (`26.69%`) + `ECE1` (`92.14%`) → `Uveal_Melanocyte` `EDNRB` (`85.29%`) paracrine circuit, confirming near-zero human iris `AADAC` (`0.08–0.23%`, matching rabbit-only proteomics) alongside ubiquitous `ESD`/`PON2`, and nominating **30 strict anterior-stroma markers** (`PAX3` `93.7%`, `LZTS1` `74.0%`, `ABCC11` `62.2%`, `CDH1` `49.0%`, `IRF4` `31.5%`, `GPRC5B` `38.9%`) that avoid `EDNRB`'s `45.61%` `Vasc_Endo` overlap.
  - [PRODRUG_PK_REPORT.md](../../analysis/prodrug-ocular-pk-run-2026-12-06/PRODRUG_PK_REPORT.md): additive 9-state Radau ocular-PK ODE (`max_rel_err = 3.64e-15`) quantifying why fast-unmasking diacetates widen peak engagement while slow-hydrolyzing dipivalates underperform the unmasked parent (`0.512` vs `0.591`) and high melanin capacity (`C = 100`) imposes a double-squeeze (blunting free `Peak E` to `0.110` during finite loading while stretching washout to `224.21` units).
  - [HERC2_EDITING_REPORT.md](../../analysis/herc2-editing-audit-2026-12-06/HERC2_EDITING_REPORT.md): GRCh38 `chr15:28120472` (`...CATTAA[A/G]TGTC...`) audit showing `0` canonical `SpCas9-NGG` PAMs for base editing, bystander `A`s in the sole `SpG-NGN` ABE guide (`pos 6`, `CGC`), bystander-clean `A->G` windows only at low-efficiency `SpRY-NYN` PAMs (`CTA`/`GCT`), vs `9` canonical `SpCas9-NGG` CRISPRi guides (`8` allele-invariant) within `±60 bp` (and `HERC2 & OCA2` co-detection higher in posterior `Iris_PPE` `60.62%` than `Uveal_Melanocyte` `30.78%`).
  - [STRUCTURAL_MODELING_REPORT.md](../../analysis/structural-modeling-2026-12-06/STRUCTURAL_MODELING_REPORT.md): MC1R active-state conservation (`9K3P` unliganded/Ca²⁺-free aligns to `7F4H` at `1.329 Å` RMSD, `R142–T242` opening `12.766 Å`), human ASIP `1Y7J` 5-disulfide `R117-F118-F119` + C-terminal `125–132` selectivity loop, and `non_experimental_alphafold_hypothesis_only` Kabsch alignment of `AF-P14679-F1` human TYR onto `5M8Q`/`9EY5`/`9EY7` TYRP1 (`0.95 Å` core RMSD, `6/6` conserved Cu/Zn histidines, `5` divergent second-shell gatekeepers including `GLY389->SER375` and `LEU382->ILE368`).
  - **Wave 3 follow-ups (2026-12-06):** [COUPLED_PK_OPTICS_REPORT.md](../../analysis/coupled-pk-optics-run-2026-12-06/COUPLED_PK_OPTICS_REPORT.md) (coupled 9-state PK/disposal ODE → pinned Sarna & Swartz 1988 optics: synthesis-only `ΔE00 = 4.85` vs synthesis+disposal `18.88` vs `C=100` post-stop drift to `t=285`), [TPC2_MELANOPHAGY_REPORT.md](../../analysis/tpc2-melanophagy-anterior-run-2026-12-06/TPC2_MELANOPHAGY_REPORT.md) (human `TPC2` `8OUO`/`6NQ0` and `TRPML1` `6E7Z`/`7MGL`/`9EKS` cryo-EM pockets + `GSE199013` `TPCN2` `9.4×` anterior enrichment), [PRODRUG_LIBRARY_REPORT.md](../../analysis/ocular-prodrug-library-2026-12-06/PRODRUG_LIBRARY_REPORT.md) (`13/24` G0b-envelope-passing `thiamidol`/oxetane-`kt939` designs, `0` PAINS), [g0-g1-ocular-esterase-prodrug-addendum.md](../g0-g1-ocular-esterase-prodrug-addendum.md) (human cornea/iris-ciliary Gate G0b esterase protocol, no rabbit `AADAC`), and offline explorer [docs/iris-research-explorer.html](../../docs/iris-research-explorer.html).

## Prioritised theories

| Rank | Theory | Reversibility | Iris reach | Main risk | Next test |
| ---: | --- | --- | --- | --- | --- |
| 1 | Local resorcinyl-thiazole TYR-inhibitor prodrug eyedrop (diacetate > dipivalate) | High | Moderate (cornea, aqueous) | Human ocular esterase unmasking (`CES1`/`ESD`/`PON2`, not rabbit `AADAC`), permeation | Human cornea/iris-ciliary homogenate unmasking + paired exposure/withdrawal in iris melanocytes (repo gate G1) |
| 2 | Anterior-chamber depot of the same payload or a TYR/OCA2 oligonucleotide | High (depot-limited) | High | Endothelium, inflammation | Release kinetics and tissue uptake |
| 3 | Reversible gene-level suppression (TYR/OCA2 antisense or `dCas9-KRAB` CRISPRi; 9 canonical NGG guides ±60 bp of `rs12913832`) | Moderate to high | Delivery-limited | Epigenetic durability, posterior `Iris_PPE` overlap | Cultured-melanocyte knockdown vs recovery + anterior-stroma-restricted (`PAX3`/`CDH1`/`IRF4` lineage) delivery check |
| 4 | `HERC2` `rs12913832` base edit (re-editable) | Low to moderate | Delivery-limited | `0` canonical NGG PAMs; `SpG-NGN` has `AAA` bystanders; clean ABE requires `SpRY-NYN`; posterior `Iris_PPE` overlap (`60.6%` `HERC2+OCA2+`) | Genotyped melanocyte lines; evaluate `SpRY-NYN` off-target cost vs CRISPRi/RNAi |
| 5 | Melanin-affinity depot design | Uncertain | High | Finite-dosing free-drug buffering + >20× slower washout double-squeeze; phototoxicity | Direct equilibrium dialysis / MST melanin-binding assay, pigmented vs albino PK |
| 6 | Non-MC1R modulation (`EDNRB` / `KIT` / stromal paracrine) | Moderate | High (`EDNRB` `85.3%` anterior vs `7.4%` PPE) | Endothelial `EDNRB` (`45.6%` `Vasc_Endo` vasoconstriction risk for selective ETB blockade); KIT toxicity; no baseline depigmentation data | Ex vivo / primary human iris melanocyte ETB baseline-pigment & vascular safety panel |
| 7 | Systemic MC1R-selective antagonist/inverse-agonist peptide | Moderate | Low/contested (`MC1R` `0.02%` in `GSE199013`; Li 2006 vs Smith-Thomas 2001) | No iris effect in vivo; constitutive MC1R–Gs (`9K3P`) requires inverse agonism; MC4R appetite effect; skin photoprotection loss | Donor iris stromal melanocyte RT-qPCR/cAMP dose-response (only if eye-bank stromal melanocytes are sourced) |
| 8 | Iris-selective subcutaneous peptide | Unknown | Low (blood-aqueous barrier) | No iris exposure | Aqueous/iris concentration in pigmented vs albino animals |

Exclusions (listed only so they are not rediscovered): hydroquinone, monobenzone and phenylthiourea carry melanocytotoxic, permanent or off-target risks that defeat reversibility.

## What the Desk ran and where the record is

- **Blueprint:** "Reversible iris pigment suppression: local vs systemic melanin inhibition" (ID `e76067b152af423186516d038575e59b`) with seven campaigns and twelve source notes tagged supports, contradicts or mixed.
- **Searches:** 24 literature queries across PubMed, Europe PMC and OpenAlex (8 results per provider, up to 24 records per query), 14 PubChem compound lookups, 2 neighbour searches, 2 analog enumerations and 5 structure comparisons, 47 jobs in all. The first HERC2/OCA2 query returned 0 records because it was too long, and a shorter rerun returned 19.
- **Provenance:** [desk-run-index.json](desk-run-index.json) holds every job ID, submission hash, query, and cited record. [scripts/](scripts/) holds the drivers and the descriptor script. The full run folders stay in the local gitignored workbench data.
- **Limits:** the Desk returns bibliographic records and abstracts, not reviewed evidence. Full PubMed abstracts were checked for Li et al. (2006) and Smith-Thomas et al. (2001), and Research Desk Europe PMC abstracts were checked for Ericson et al. (2023), Ericson et al. (2018), the 2024 levofloxacin and 2022 danicopan ocular-PK papers, RXI-231 (2024), JACS 2021 SNA, the 2015 AgRP octapeptide, and the 2025 TYR safety review; full texts remain unreviewed unless already registered in [pigment-evidence-register.md](../pigment-evidence-register.md). The Desk's prodrug-permeation and iris-MC1R queries returned little directly relevant primary data, which is itself a finding.

## Scope and safety

This is a theoretical project. It does not provide dosing, a regimen or a clinical recommendation. Intraocular delivery, gene editing and systemic melanocortin or KIT modulation carry serious risks including vision loss, inflammation, loss of UV protection and appetite change. Any experimental step belongs with qualified investigators and ethics oversight.
