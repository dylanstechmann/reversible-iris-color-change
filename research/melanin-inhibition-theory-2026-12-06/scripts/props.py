import json, csv
from rdkit import Chem
from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors, Lipinski

# (id, role, route hypothesis, SMILES, evidence note)
CAND = [
 ("thiamidol","reference TYR inhibitor (resorcinyl-thiazole)","topical/ocular reference","CC(C)C(=O)Nc1nc(-c2ccc(O)cc2O)cs1","PubChem CID 71543007"),
 ("4-butylresorcinol","reference TYR inhibitor","topical/ocular reference","CCCCc1ccc(O)cc1O","PubChem CID 205912"),
 ("phenylethyl_resorcinol","resorcinol TYR inhibitor","topical/ocular candidate","CC(c1ccccc1)c1ccc(O)cc1O","known cosmetic TYR inhibitor"),
 ("4-hexylresorcinol","resorcinol TYR inhibitor","topical/ocular candidate","CCCCCCc1ccc(O)cc1O","known resorcinol"),
 ("oxyresveratrol","2,4-dihydroxyphenyl stilbene TYR inhibitor","topical candidate","Oc1ccc(/C=C/c2cc(O)cc(O)c2)c(O)c1","natural product"),
 ("isoliquiritigenin","2,4-dihydroxyphenyl chalcone TYR inhibitor","topical candidate","O=C(/C=C/c1ccc(O)cc1)c1ccc(O)cc1O","natural product"),
 ("thiamidol_diacetate","DESIGN: bis-phenol ester prodrug of thiamidol","eyedrop (corneal permeation hypothesis)","CC(C)C(=O)Nc1nc(-c2ccc(OC(C)=O)cc2OC(C)=O)cs1","not synthesised; hypothesis"),
 ("thiamidol_dipivalate","DESIGN: lipophilic bis-pivalate prodrug","eyedrop / depot (hypothesis)","CC(C)C(=O)Nc1nc(-c2ccc(OC(=O)C(C)(C)C)cc2OC(=O)C(C)(C)C)cs1","not synthesised; hypothesis"),
 ("butylresorcinol_diacetate","DESIGN: bis-phenol ester prodrug","eyedrop (hypothesis)","CCCCc1ccc(OC(C)=O)cc1OC(C)=O","not synthesised; hypothesis"),
 ("thiamidol_cationic_amide","DESIGN: basic-amine amide analogue (melanin-affinity probe)","iris depot via melanin binding (hypothesis)","CN(C)CCCC(=O)Nc1nc(-c2ccc(O)cc2O)cs1","not synthesised; hypothesis"),
 ("metyrosine","alpha-methyl-tyrosine; tyrosine hydroxylase/TYR substrate competitor","eyedrop (rabbit latanoprost model, 2% topical)","C[C@](N)(Cc1ccc(O)cc1)C(O)=O","Heliyon 2022 rabbit study"),
 ("phenylthiourea","Cu-chelating TYR inhibitor (tool; goitrogenic)","tool compound only","NC(=S)Nc1ccccc1","PubChem CID 676454"),
 ("hydroquinone","TYR substrate/melanocytotoxic (irreversible risk)","excluded for reversibility","Oc1ccc(O)cc1","context only"),
 ("monobenzone","melanocytotoxic (permanent vitiligo-like)","excluded for reversibility","Oc1ccc(OCc2ccccc2)cc1","context only"),
 ("tranexamic_acid","plasmin/PAR-2 paracrine; oral melasma","oral (skin-selective evidence only)","NC[C@H]1CC[C@H](CC1)C(O)=O","oral melasma trials"),
 ("azelaic_acid","TYR competitive inhibitor / antiproliferative","topical","OC(=O)CCCCCCCC(O)=O","known"),
]

def peptide_smiles(seq):
    """seq: list of (side_chain_smiles_or_'PRO', 'L'/'D'); N-acetyl, C-amide."""
    s = "CC(=O)"
    for i,(sc,chi) in enumerate(seq):
        tag = "@@" if chi=="L" else "@"
        if sc == "PRO":
            s += "N1CCC[C@@H]1C(=O)" if chi=="L" else "N1CCC[C@H]1C(=O)"
        else:
            s += f"N[C{tag}H]({sc})C(=O)"
    return s + "N"

SC = {"Phe":"Cc1ccccc1","pIPhe":"Cc1ccc(I)cc1","Arg":"CCCNC(N)=N","Nal2":"Cc1ccc2ccccc2c1","Orn":"CCCN","Trp":"Cc1c[nH]c2ccccc12","Lys":"CCCCN","Met":"CCSC","Val":"C(C)C"}
PEPT = [
 ("LTT1-44_like_selective_MC1R_antagonist","DESIGN/literature: Ac-DPhe(pI)-DArg-Nal(2')-Arg-NH2 (40x selective mMC1R antagonist, J Med Chem 2023)","SC peptide candidate", [(SC["pIPhe"],"D"),(SC["Arg"],"D"),(SC["Nal2"],"L"),(SC["Arg"],"L")],"doi:10.1021/acs.jmedchem.3c00432 (abstract-level)"),
 ("pan_MCR_tetrapeptide_antagonist","literature: Ac-DPhe(pI)-Arg-Nal(2')-Orn-NH2 (pan MC1/3/4/5 antagonist; increases feeding in mice)","SC peptide; MC4R hyperphagia liability", [(SC["pIPhe"],"D"),(SC["Arg"],"L"),(SC["Nal2"],"L"),(SC["Orn"],"L")],"doi:10.1021/acs.jmedchem.3c00432"),
 ("nonapeptide-1_melanostatine","literature/vendor: Met-Pro-DPhe-Arg-DTrp-Phe-Lys-Pro-Val-NH2 (MC1R antagonist, cosmetic)","topical cosmetic peptide", [(SC["Met"],"L"),("PRO","L"),(SC["Phe"],"D"),(SC["Arg"],"L"),(SC["Trp"],"D"),(SC["Phe"],"L"),(SC["Lys"],"L"),("PRO","L"),(SC["Val"],"L")],"vendor-level evidence; verify primary data; model is N-acetylated so true MW (free N-terminus) is 42 Da lower"),
]
rows=[]
for cid,role,route,smi,note in CAND:
    m=Chem.MolFromSmiles(smi); assert m, cid
    rows.append(dict(id=cid,role=role,route=route,smiles=smi,mw=round(Descriptors.MolWt(m),2),clogp=round(Crippen.MolLogP(m),2),tpsa=round(rdMolDescriptors.CalcTPSA(m),1),hbd=Lipinski.NumHDonors(m),hba=Lipinski.NumHAcceptors(m),rotb=rdMolDescriptors.CalcNumRotatableBonds(m),note=note))
for cid,role,route,seq,note in PEPT:
    smi=peptide_smiles(seq); m=Chem.MolFromSmiles(smi); assert m, cid
    rows.append(dict(id=cid,role=role,route=route,smiles=smi,mw=round(Descriptors.MolWt(m),2),clogp=round(Crippen.MolLogP(m),2),tpsa=round(rdMolDescriptors.CalcTPSA(m),1),hbd=Lipinski.NumHDonors(m),hba=Lipinski.NumHAcceptors(m),rotb=rdMolDescriptors.CalcNumRotatableBonds(m),note=note))
w=csv.DictWriter(open('candidates.csv','w',newline=''),fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
for r in rows: print(f"{r['id']:42s} MW {r['mw']:8.1f} cLogP {r['clogp']:5.2f} TPSA {r['tpsa']:6.1f} HBD {r['hbd']:2d} rotb {r['rotb']}")
import rdkit; print('rdkit',rdkit.__version__)
