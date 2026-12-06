# Theories for reversible melanin suppression in the iris: local and systemic routes

*Created 2026-12-06. Project: reversible-iris-color-change (formerly iris-color-without-contacts). Personal hobby and learning project. The literature searches and descriptor calculations were run by an AI agent (Antigravity, Claude) through the regen-workbench Research Desk; the structure proposals are the agent's hypotheses. Nothing here has been reviewed by the owner or by a scientist, and it is not a treatment, a dosing plan or evidence of clinical suitability.*

## Bottom line

1. **The most defensible iris-local theory is reversible human-tyrosinase (TYR) inhibition delivered locally**: a phenol-masked prodrug of a resorcinyl-thiazole inhibitor (thiamidol/KT-939 class) as an eyedrop, or the same payload (or a TYR/OCA2 oligonucleotide) in an anterior-chamber depot. It keeps melanocytes alive, and its effect ends when the drug is cleared.
2. **A systemic "opposite of melanotan" (MC1R antagonist) may not work on the iris at all.** One peer-reviewed study of cultured human iris and choroid melanocytes found no MC1R expression and no response to alpha-MSH (Li et al., 2006). If that holds, an MC1R antagonist could lighten skin and hair and leave eye colour unchanged. This is the largest falsifier in this report, and a cheap receptor-expression assay can test it before any peptide is made.
3. **The antagonist chemistry is real and specific.** Melanotan II becomes an antagonist with one residue swap (D-Phe to D-Nal(2')), and 2023 tetrapeptides built on D-Phe(pI)-Arg-Nal(2')-X include a reported 40-fold MC1R-selective antagonist. Losing MC4R selectivity causes a documented appetite increase in mice.
4. **An iris-selective subcutaneous peptide is the weakest idea.** The computed peptides have molecular weight 800 to 1250 Da and polar surface area 250 to 390 Å², so passive entry across the blood-aqueous barrier is unlikely. Selectivity would have to come from melanin binding or a receptor, and neither has been shown for a peptide.
5. **Gene-level edits split into two kinds.** Permanent knockouts of TYR or OCA2 defeat reversibility. A base edit at the HERC2 enhancer (rs12913832) mimics the natural blue-eye switch. Reversible gene-level suppression (antisense or siRNA against TYR, or transient CRISPRi) is the more consistent option.

## What the iris colour question demands

- Iris colour is set mainly by melanin in stromal melanocytes. The posterior iris pigment epithelium is pigmented in everyone and is not a realistic lightening target. The practical ceiling is therefore a lighter stromal pigment load, not a different eye.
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

**Weak iris-local precedent.** Topical alpha-methyl-DL-tyrosine (metyrosine, 0.5 to 2%) reduced latanoprost-induced iris darkening and melanin content in rabbits (Heliyon 2022, T3, abstract only). It prevented induced darkening; it did not lighten baseline pigment. Metyrosine also inhibits tyrosine hydroxylase, so catecholamine effects are a confounder.

**Falsifier.** No iris-melanocyte TYR inhibition at non-cytotoxic exposure; no prodrug unmasking in ocular tissue; or irreversible melanocyte loss.

### A2. Oral drug with iris selectivity through melanin binding

Basic lipophilic amines (chloroquine-type) bind melanin and accumulate in pigmented uveal tissue. Eye drops of the high-melanin binder levofloxacin gave prolonged exposure in pigmented rabbit eyes (IOVS 2024, T3).

- **Theory:** a TYR-inhibitor pharmacophore carrying a basic amine side chain would concentrate in iris melanin from a low systemic dose. A candidate probe is the amino-amide analogue `CN(C)CCCC(=O)Nc1nc(-c2ccc(O)cc2O)cs1` (MW 321.4, cLogP 2.50, TPSA 85.7), which is not synthesised.
- **Conflict with the project goal:** melanin binding creates a slow-release reservoir. That raises iris selectivity but risks losing reversibility, and chloroquine-type retention is associated with phototoxicity and retinopathy. Melanin binding is a trade-off to measure, not a free benefit.
- **Falsifier:** retention so slow that washout recovery fails, or measurable photo-toxicity or uveitis signals.

### A3. Anterior-chamber depot (intracameral)

Intracameral sustained-release implants for bimatoprost and travoprost are approved glaucoma products, so months-long depot delivery to the iris has clinical precedent (T1 for delivery only). Two payload theories:

- **Small-molecule TYR inhibitor** (A1 structures) in a polymer depot.
- **Oligonucleotide against TYR or OCA2.** Antisense plus a tyrosinase-inhibitor prodrug on a spherical nucleic acid lowered melanin in B16F10 cells and a UVB mouse model (JACS 2021), and the self-delivering TYR RNAi compound RXI-231 lowered TYR mRNA, dopachrome and melanin in normal human melanocytes and 3D epidermis (T2, 2024). Both are skin data. Oligonucleotides are cleared over time, so reversibility is built in.
- **Constraints:** endothelial cell toxicity, intraocular inflammation and pressure, and implant exchange make this a clinical-grade procedure, not a cosmetic one.

### A4. CRISPR and other gene-level routes

| Option | Mechanism | Reversible? | Assessment |
| --- | --- | --- | --- |
| **Base edit at HERC2 rs12913832** (A to G with an adenine base editor) | The enhancer in HERC2 intron 86 loops to the OCA2 promoter. The G allele is the blue-associated one and lowers OCA2 expression. | Only by re-editing (a cytosine base editor could reverse G to A). | Best-supported genetic lever, but the outcome depends on genotype and background (2026 GWAS). It lowers OCA2 and does not abolish it. PAM availability, guide design, and delivery to adult iris melanocytes are unresolved. |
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
| Nonapeptide-1 (vendor MC1R antagonist; model N-acetylated, true MW is 42 Da lower) | 1248.6 | 0.88 | 391.1 | 13 |

Iris vessels and the ciliary epithelium form the blood-aqueous barrier. For a subcutaneous peptide to act in the iris it would need (a) a long half-life, for example albumin binding or lipidation, (b) enough free fraction, (c) a transport or entry route into aqueous humour, and (d) affinity to concentrate in iris melanocytes or melanin. None of that has evidence here. A peptide that also concentrates in skin, choroid and inner-ear melanocytes would carry off-target depigmentation. **Verdict:** test as a pigmented-animal distribution question, and prefer local routes for the iris.

## Track B. Systemic "opposite of melanotan"

### B1. What melanotan does and what reversing it means

- **Melanotan I (afamelanotide, NDP-α-MSH):** Ac-Ser-Tyr-Ser-Nle-Glu-His-D-Phe-Arg-Trp-Gly-Lys-Pro-Val-NH₂.
- **Melanotan II:** Ac-Nle-cyclo[Asp-His-D-Phe-Arg-Trp-Lys]-NH₂ (MW 1024). Both are MC1R agonists that raise cAMP and drive MITF and TYR.
- **Opposite strategies:** block MC1R (antagonist), suppress MC1R's constitutive signal (inverse agonist), or act downstream.

### B2. Antagonist and inverse-agonist structures (ranked)

1. **D-Nal(2') switch peptides.** Replacing D-Phe with D-Nal(2') in melanotan II gives SHU9119, a long-known antagonist at MC3R and MC4R. The 2023 J Med Chem tetrapeptides extend this: the Orn analogue is a pan-antagonist (MC1R, MC3R, MC4R, MC5R) that increased feeding in mice; Ac-DPhe(pI)-DArg-Nal(2')-Arg-NH₂ was reported as a 40-fold selective mouse MC1R antagonist with 80 nM potency (abstract-level reading; human potency not shown). **This is the cleanest anti-melanotan template**, and it comes with a built-in selectivity problem (see B4). Check the PubChem SHU9119 record before using it for modelling. Its SMILES depicts the D-Nal residue as a partly saturated indoline, a database depiction issue.
2. **AgRP/ASIP-derived peptides.** ASIP is the endogenous MC1R antagonist and inverse agonist. AgRP(83–132) acts as an inverse agonist at MC4R. The β-hairpin octapeptide c[Pro-Arg-Phe-Phe-Dap-Ala-Phe-DPro] mimics AgRP(87–132). These need MC1R-over-MC4R selectivity work.
3. **Nonapeptide-1 (Melanostatine-5).** A cosmetic MC1R antagonist peptide. Treat its potency claims as vendor-level until the primary data are checked.
4. **Do not use β-defensin 3 as an antagonist.** Human β-defensin 1 and 3 behave as full endogenous agonists at select melanocortin receptors in vitro, and the canine black-coat trait comes from a β-defensin variant that shifts dogs toward eumelanin. It is not a lightening tool.

### B3. Non-MC1R systemic routes

| Route | Why it is relevant | Limits |
| --- | --- | --- |
| **KIT/SCF inhibition** (imatinib-class) | Clinical skin and hair hypopigmentation is documented, reported as reversible on stopping (needs a primary-source check). | Cancer drugs with real toxicity. Dependence of adult iris melanocytes on KIT is unverified. |
| **Oral tranexamic acid** | Lightens melasma in trials. | Acts through the keratinocyte/UV axis, so iris relevance is not supported. |
| **Oral TYR inhibitor** | Would reach melanocytes through the circulation. | No validated oral human TYR inhibitor. Phenylthiourea is a tool compound only (thyroid effects). |
| **Downstream cAMP/PKA blockade** | Lowers the MC1R signal. | Not selective. |
| **Prostaglandin/FP-axis modulation** | Latanoprost darkens the iris, and the effect is fibroblast-dependent in culture, pointing to a stroma-to-melanocyte route. | Evidence is for induction, not suppression. |

### B4. Systemic risks to carry through any systemic idea

- **MC4R off-target:** hyperphagia and weight gain (feeding increase shown in mice for the pan-antagonist).
- **Photoprotection loss:** MC1R loss of function is the red-hair phenotype, with higher UV sensitivity and melanoma association.
- **Other pigmented tissues:** skin and hair lightening (the intended effect), plus choroid and RPE melanin, inner-ear melanocytes and leptomeningeal melanocytes.
- **Peptide issues:** immunogenicity, short half-life, injection-site effects.

## The central falsifier for Track B

Li et al., 2006 (IOVS 47:4507, PMID 17003446): cultured human iris- and choroid-derived melanocytes showed no proliferation or melanogenic response to α-MSH at 0.1 to 100 µM, TYR, TRP-1 and TRP-2 were unchanged, MC1R was not detected by Northern blot, and pigmented ocular tissue lacked α-MSH by immunocytochemistry. The authors concluded that ocular pigmentation does not appear to be regulated by melanocyte-stimulating hormone.

- **Why it matters:** a systemic MC1R antagonist would then not be expected to change iris pigment. This also fits the observation that tanning peptides darken skin, not eyes.
- **Caveats:** one laboratory, adult cadaveric donors, and Northern blot is insensitive for a low-abundance receptor. An unverified web summary claims MC1R transcripts are detectable by RT-PCR in iris. That claim is not confirmed by a primary source retrieved here. The question is cheap to resolve with RT-qPCR, a cAMP assay on α-MSH or NDP-MSH, or a human iris single-cell dataset.

## Prioritised theories

| Rank | Theory | Reversibility | Iris reach | Main risk | Next test |
| ---: | --- | --- | --- | --- | --- |
| 1 | Local resorcinyl-thiazole TYR-inhibitor prodrug eyedrop | High | Moderate (cornea, aqueous) | Prodrug unmasking, permeation | Paired exposure/withdrawal in iris melanocytes and ex vivo iris (repo gate G1) |
| 2 | Anterior-chamber depot of the same payload or a TYR/OCA2 oligonucleotide | High (depot-limited) | High | Endothelium, inflammation | Release kinetics and tissue uptake |
| 3 | Reversible gene-level suppression (TYR/OCA2 antisense or CRISPRi) | Moderate to high | Delivery-limited | Durability unknown | Cultured-melanocyte knockdown vs recovery |
| 4 | HERC2 enhancer base edit (re-editable) | Low to moderate | Delivery-limited | Genotype dependence, permanence | Genotyped melanocyte lines, guide/PAM audit |
| 5 | Melanin-affinity depot design | Uncertain | High | Slow release, phototoxicity | Melanin-binding assay, pigmented vs albino PK |
| 6 | Non-MC1R modulation (KIT, stromal paracrine) | Moderate | Systemic or local | Melanocyte survival | Iris melanocyte/fibroblast co-culture panel |
| 7 | Systemic MC1R-selective antagonist peptide | Moderate | Unlikely if MC1R is absent | No iris effect; MC4R appetite effect | MC1R expression and cAMP assay on iris melanocytes first |
| 8 | Iris-selective subcutaneous peptide | Unknown | Low (blood-aqueous barrier) | No iris exposure | Aqueous/iris concentration in pigmented vs albino animals |

Exclusions (listed only so they are not rediscovered): hydroquinone, monobenzone and phenylthiourea carry melanocytotoxic, permanent or off-target risks that defeat reversibility.

## What the Desk ran and where the record is

- **Blueprint:** "Reversible iris pigment suppression: local vs systemic melanin inhibition" (ID `e76067b152af423186516d038575e59b`) with seven campaigns and twelve source notes tagged supports, contradicts or mixed.
- **Searches:** 24 literature queries across PubMed, Europe PMC and OpenAlex (8 results per provider, up to 24 records per query), 14 PubChem compound lookups, 2 neighbour searches, 2 analog enumerations and 5 structure comparisons, 47 jobs in all. The first HERC2/OCA2 query returned 0 records because it was too long, and a shorter rerun returned 19.
- **Provenance:** [desk-run-index.json](desk-run-index.json) holds every job ID, submission hash, query, and cited record. [scripts/](scripts/) holds the drivers and the descriptor script. The full run folders stay in the local gitignored workbench data.
- **Limits:** the Desk returns bibliographic records and abstracts, not reviewed evidence. Only the Li 2006 abstract was read in full here, via PubMed. Other citations are used at title or abstract level and need primary-source checks before any claim is relied on. The Desk's prodrug-permeation, melanin-binding and iris-MC1R queries returned little directly relevant primary data, which is itself a finding.

## Scope and safety

This is a theoretical project. It does not provide dosing, a regimen or a clinical recommendation. Intraocular delivery, gene editing and systemic melanocortin or KIT modulation carry serious risks including vision loss, inflammation, loss of UV protection and appetite change. Any experimental step belongs with qualified investigators and ethics oversight.
