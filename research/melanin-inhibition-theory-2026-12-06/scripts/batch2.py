import json, time, sys
from desk_driver import call, submit
bid = json.load(open('runs.json'))['blueprint']['id']
S = [
 ("herc2_oca2_short", "HERC2 OCA2 enhancer eye colour"),
 ("latanoprost_inhibition", "inhibition of latanoprost induced iris hyperpigmentation"),
 ("kit_inhibitor_hypopig", "imatinib hypopigmentation KIT inhibitor reversible hair skin"),
 ("tyr_sirna", "tyrosinase siRNA antisense oligonucleotide melanin reduction"),
 ("uveal_mc1r", "melanocortin 1 receptor expression uveal melanocytes iris"),
 ("peptide_ocular_penetration", "systemic peptide penetration aqueous humor blood-aqueous barrier"),
 ("melanocyte_targeting", "melanocyte targeted delivery MC1R ligand conjugate nanoparticle"),
 ("iris_color_genetics_tyr_oca2", "iris colour melanin content stromal melanocytes OCA2 expression quantitative"),
 ("mc1r_pan_antagonist_tetrapeptide", "Ac-DPhe(pI)-Arg-Nal(2')-Orn-NH2 pan melanocortin antagonist MC1R"),
 ("tyrosinase_safety", "targeting melanin production safety of tyrosinase inhibition"),
 ("prodrug_ester_cornea", "ester prodrug corneal permeability resorcinol phenol prodrug eye drop"),
 ("pheomelanin_switch", "agouti signaling protein human melanocytes pheomelanin eumelanin ratio reduces melanin"),
]
C = [
 ("neighbors", "thiamidol"), ("neighbors", "4-butylresorcinol"),
]
runs={}
for k,q in S:
    runs[k]=submit({"kind":"search","blueprint_id":bid,"query":q,"providers":["pubmed","europepmc","openalex"],"limit":8})["id"]
for kind,n in C:
    runs[f"{kind}:{n}"]=submit({"kind":kind,"blueprint_id":bid,"name":n,"threshold":85})["id"]
# analog enumeration (single F/Me/OH aromatic substitution) and property comparison
for n,smi in [("thiamidol","CC(C)C(=O)Nc1nc(-c2ccc(O)cc2O)cs1"),("4-butylresorcinol","CCCCc1ccc(O)cc1O")]:
    runs[f"variants:{n}"]=submit({"kind":"variants","blueprint_id":bid,"smiles":smi,"max_mw":450,"max_tpsa":110})["id"]
pairs=[("thiamidol_diacetate","CC(C)C(=O)Nc1nc(-c2ccc(OC(C)=O)cc2OC(C)=O)cs1"),
       ("thiamidol_dipivalate","CC(C)C(=O)Nc1nc(-c2ccc(OC(=O)C(C)(C)C)cc2OC(=O)C(C)(C)C)cs1"),
       ("thiamidol_cationic_variant","CN(C)CCCC(=O)Nc1nc(-c2ccc(O)cc2O)cs1"),
       ("phenylethyl_resorcinol","CC(c1ccccc1)c1ccc(O)cc1O"),
       ("oxyresveratrol","Oc1ccc(/C=C/c2cc(O)cc(O)c2)c(O)c1")]
for n,smi in pairs:
    runs[f"compare:{n}"]=submit({"kind":"compare","blueprint_id":bid,"smiles":"CC(C)C(=O)Nc1nc(-c2ccc(O)cc2O)cs1","candidate":smi})["id"]
json.dump(runs,open('runs2.json','w'),indent=1)
print(len(runs))
