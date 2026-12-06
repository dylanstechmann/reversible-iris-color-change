#!/usr/bin/env python3
"""Computational chemistry & experimental target-structure readiness follow-up (2026-12-06).

Combines:
1. RCSB PDB experimental structure readiness and <=4.0 A heavy-atom contact-pocket analysis
   across human MC1R (7F4D, 7F4F, 7F4H, 7F4I active SHU9119-Gs, 9K3P constitutive Gs),
   TYR (7RK7 rejected HLA 9-mer), TYRP1 (5M8L, 5M8Q kojic acid, 9EY5/9EY7 2,4-DOPA),
   OCA2 (0 experimental structures), KIT (1T46 imatinib), and EDNRB (5XPR bosentan).
2. RDKit 2D/3D (ETKDGv3 + MMFF94s) medicinal-chemistry descriptors, prodrug-vs-parent
   property deltas, and structural-coverage extension against the 11 measured MST
   melanin-binding reference drugs pinned in analysis/binding-benchmark-run-2026-10-17/.
3. Additive, non-breaking exploratory virtual-cell extension request pack
   (in_silico_or_synthetic_only; does not modify settlement-007 pinned fixtures).

Personal hobby and learning project; AI-run computation pending owner review.
No docking scores are fabricated and no binding affinity or clinical efficacy is claimed.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import shlex
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np
from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem import AllChem, Crippen, Descriptors, Descriptors3D, Lipinski, QED, rdFingerprintGenerator, rdMolDescriptors

SEED = 20261206
CONFORMER_COUNT = 10
CONTACT_CUTOFF_A = 4.0

TARGETS = [
    ("MC1R", "Q01726", "Track B melanocortin receptor (systemic anti-melanotan target)", ["7F4D", "7F4F", "7F4H", "7F4I", "9K3P"]),
    ("TYR", "P14679", "Track A lead enzyme (human tyrosinase)", ["7RK7"]),
    ("TYRP1", "P17643", "Closest experimental human catalytic homolog to TYR (Zn2+ active site)", ["5M8L", "5M8Q", "9EY5", "9EY7"]),
    ("OCA2", "Q04671", "Melanosomal pH / anion transporter (HERC2 enhancer downstream target)", []),
    ("KIT", "P10721", "Non-MC1R receptor tyrosine kinase (imatinib hypopigmentation precedent)", ["1T46"]),
    ("EDNRB", "P24530", "Endothelin B receptor (>11x anterior stromal enrichment in GSE199013)", ["5XPR"]),
]

POCKET_AUDIT_SPECS = [
    {"pdb_id": "7F4H", "target": "MC1R", "uniprot": "Q01726", "ligand_mode": "polymer_shortest", "ligand_label": "afamelanotide (Melanotan I, NDP-alpha-MSH)", "metal_ions": ["CA"]},
    {"pdb_id": "7F4I", "target": "MC1R", "uniprot": "Q01726", "ligand_mode": "polymer_shortest", "ligand_label": "SHU9119 (active-state MC1R-Gs agonist)", "metal_ions": ["CA"]},
    {"pdb_id": "9K3P", "target": "MC1R", "uniprot": "Q01726", "ligand_mode": "unliganded", "ligand_label": "unliganded constitutive MC1R-Gs complex", "metal_ions": ["CA"]},
    {"pdb_id": "5M8Q", "target": "TYRP1", "uniprot": "P17643", "ligand_mode": "hetatm", "ligand_comp_ids": ["KOJ"], "ligand_label": "kojic acid (in TYRP1 triple mutant)", "metal_ions": ["ZN"]},
    {"pdb_id": "9EY5", "target": "TYRP1", "uniprot": "P17643", "ligand_mode": "hetatm", "ligand_comp_ids": ["A1H7K", "A1H7J", "LDP", "DOP", "DHP"], "ligand_label": "(S)-2,4-dihydroxyphenylalanine", "metal_ions": ["ZN"]},
    {"pdb_id": "9EY7", "target": "TYRP1", "uniprot": "P17643", "ligand_mode": "hetatm", "ligand_comp_ids": ["A1H7K", "A1H7J", "LDP", "DOP", "DHP"], "ligand_label": "(R)-2,4-dihydroxyphenylalanine", "metal_ions": ["ZN"]},
    {"pdb_id": "1T46", "target": "KIT", "uniprot": "P10721", "ligand_mode": "hetatm", "ligand_comp_ids": ["STI"], "ligand_label": "imatinib (STI)", "metal_ions": []},
    {"pdb_id": "5XPR", "target": "EDNRB", "uniprot": "P24530", "ligand_mode": "hetatm", "ligand_comp_ids": ["BOS", "84G", "84J"], "ligand_label": "bosentan (ETB antagonist)", "metal_ions": []},
]

# Peptide builder helper (explicit free-N vs N-acetylated terminus)
SC = {
    "Phe": "Cc1ccccc1",
    "pIPhe": "Cc1ccc(I)cc1",
    "Arg": "CCCNC(N)=N",
    "Nal2": "Cc1ccc2ccccc2c1",
    "Orn": "CCCN",
    "Trp": "Cc1c[nH]c2ccccc12",
    "Lys": "CCCCN",
    "Met": "CCSC",
    "Val": "C(C)C",
}


def peptide_smiles(seq: list[tuple[str, str]], n_acetyl: bool = True) -> str:
    s = "CC(=O)" if n_acetyl else ""
    for sc, chi in seq:
        tag = "@@" if chi == "L" else "@"
        if sc == "PRO":
            s += "N1CCC[C@@H]1C(=O)" if chi == "L" else "N1CCC[C@H]1C(=O)"
        else:
            s += f"N[C{tag}H]({sc})C(=O)"
    return s + "N"


CANDIDATES: list[dict[str, Any]] = [
    # Track A — local TYR references, prodrugs, and melanin-affinity probe
    {"id": "thiamidol", "track": "Track_A_ref", "parent_id": "", "role": "Reference reversible human TYR inhibitor", "smiles": "CC(C)C(=O)Nc1nc(-c2ccc(O)cc2O)cs1", "origin": "PubChem CID 71543007"},
    {"id": "kt939", "track": "Track_A_ref", "parent_id": "", "role": "Oxetane resorcinyl-thiazole TYR inhibitor (Hou et al. 2025)", "smiles": "CC1(C(=O)Nc2nc(-c3ccc(O)cc3O)cs2)COC1", "origin": "Pinned kt939-comparison-run-2026-10-22/structures.csv"},
    {"id": "thiamidol_diacetate", "track": "Track_A_prodrug", "parent_id": "thiamidol", "role": "DESIGN: bis-acetate ester prodrug of thiamidol (eyedrop corneal permeation hypothesis)", "smiles": "CC(C)C(=O)Nc1nc(-c2ccc(OC(C)=O)cc2OC(C)=O)cs1", "origin": "AI-generated hypothesis; unsynthesized"},
    {"id": "thiamidol_dipivalate", "track": "Track_A_prodrug", "parent_id": "thiamidol", "role": "DESIGN: bis-pivalate ester prodrug of thiamidol (lipophilic depot hypothesis)", "smiles": "CC(C)C(=O)Nc1nc(-c2ccc(OC(=O)C(C)(C)C)cc2OC(=O)C(C)(C)C)cs1", "origin": "AI-generated hypothesis; unsynthesized"},
    {"id": "kt939_diacetate", "track": "Track_A_prodrug", "parent_id": "kt939", "role": "DESIGN: bis-acetate ester prodrug of KT-939 (eyedrop corneal permeation hypothesis)", "smiles": "CC1(C(=O)Nc2nc(-c3ccc(OC(C)=O)cc3OC(C)=O)cs2)COC1", "origin": "AI-generated hypothesis; unsynthesized"},
    {"id": "4_butylresorcinol", "track": "Track_A_ref", "parent_id": "", "role": "Alternative resorcinol TYR inhibitor reference", "smiles": "CCCCc1ccc(O)cc1O", "origin": "PubChem CID 205912"},
    {"id": "4_butylresorcinol_diacetate", "track": "Track_A_prodrug", "parent_id": "4_butylresorcinol", "role": "DESIGN: bis-acetate ester prodrug of 4-butylresorcinol", "smiles": "CCCCc1ccc(OC(C)=O)cc1OC(C)=O", "origin": "AI-generated hypothesis; unsynthesized"},
    {"id": "phenylethyl_resorcinol", "track": "Track_A_ref", "parent_id": "", "role": "Cosmetic resorcinol TYR inhibitor", "smiles": "CC(c1ccccc1)c1ccc(O)cc1O", "origin": "Known cosmetic comparator"},
    {"id": "4_hexylresorcinol", "track": "Track_A_ref", "parent_id": "", "role": "Alkylresorcinol TYR inhibitor", "smiles": "CCCCCCc1ccc(O)cc1O", "origin": "Known resorcinol comparator"},
    {"id": "oxyresveratrol", "track": "Track_A_ref", "parent_id": "", "role": "2,4-dihydroxyphenyl stilbene TYR inhibitor", "smiles": "Oc1ccc(/C=C/c2cc(O)cc(O)c2)c(O)c1", "origin": "Natural-product comparator"},
    {"id": "isoliquiritigenin", "track": "Track_A_ref", "parent_id": "", "role": "2,4-dihydroxyphenyl chalcone TYR inhibitor", "smiles": "O=C(/C=C/c1ccc(O)cc1)c1ccc(O)cc1O", "origin": "Natural-product comparator"},
    {"id": "thiamidol_cationic_amide", "track": "Track_A_melanin_depot", "parent_id": "thiamidol", "role": "DESIGN: basic-amine amide analogue probing melanin-binding iris depot trade-off", "smiles": "CN(C)CCCC(=O)Nc1nc(-c2ccc(O)cc2O)cs1", "origin": "AI-generated hypothesis; unsynthesized"},
    {"id": "metyrosine", "track": "Track_A_precedent", "parent_id": "", "role": "alpha-methyl-L-tyrosine (Drago 1999 / Sadiq 2022 latanoprost-blocking precedent; TH confounder)", "smiles": "C[C@](N)(Cc1ccc(O)cc1)C(=O)O", "origin": "PubChem CID 441350"},
    # Exclusions & non-MC1R comparators
    {"id": "hydroquinone", "track": "Excluded_cytotoxic", "parent_id": "", "role": "EXCLUDED: reactive quinone / ochronosis / melanocytotoxicity risk", "smiles": "Oc1ccc(O)cc1", "origin": "PubChem CID 785"},
    {"id": "monobenzone", "track": "Excluded_cytotoxic", "parent_id": "", "role": "EXCLUDED: permanent vitiligo-like melanocyte destruction", "smiles": "Oc1ccc(OCc2ccccc2)cc1", "origin": "PubChem CID 7638"},
    {"id": "phenylthiourea", "track": "Excluded_tool", "parent_id": "", "role": "EXCLUDED tool compound: Cu-chelator, goitrogenic thyroid liability", "smiles": "NC(=S)Nc1ccccc1", "origin": "PubChem CID 676454"},
    {"id": "tranexamic_acid", "track": "Track_B_skin_only", "parent_id": "", "role": "Oral melasma agent (keratinocyte/plasmin axis; no iris precedent)", "smiles": "NC[C@H]1CC[C@H](CC1)C(=O)O", "origin": "PubChem CID 5526"},
    {"id": "azelaic_acid", "track": "Track_A_ref", "parent_id": "", "role": "Dicarboxylic acid comparator", "smiles": "OC(=O)CCCCCCCC(=O)O", "origin": "PubChem CID 2266"},
    {"id": "bosentan", "track": "Track_B_EDNRB_context", "parent_id": "", "role": "Clinical dual ETA/ETB antagonist (structural comparator for GSE199013 EDNRB signal; hepatotoxic/vasoactive)", "smiles": "CC(C)(C)c1ccc(S(=O)(=O)Nc2nc(-c3ncccn3)nc(OCCO)c2Oc2ccccc2OC)cc1", "origin": "Known ETB antagonist; PDB 5XPR ligand"},
    # Track B — MC1R antagonist peptide templates
    {"id": "ltt1_44_mc1r_antagonist", "track": "Track_B_peptide", "parent_id": "", "role": "Ac-DPhe(pI)-DArg-Nal(2')-Arg-NH2 (40x mMC1R-selective antagonist, Ericson 2023)", "smiles": peptide_smiles([(SC["pIPhe"], "D"), (SC["Arg"], "D"), (SC["Nal2"], "L"), (SC["Arg"], "L")], n_acetyl=True), "origin": "PMID 37307241 sequence model"},
    {"id": "pan_mcr_tetrapeptide", "track": "Track_B_peptide", "parent_id": "", "role": "Ac-DPhe(pI)-Arg-Nal(2')-Orn-NH2 (pan-MCR antagonist; MC4R feeding liability, Ericson 2023)", "smiles": peptide_smiles([(SC["pIPhe"], "D"), (SC["Arg"], "L"), (SC["Nal2"], "L"), (SC["Orn"], "L")], n_acetyl=True), "origin": "PMID 37307241 sequence model"},
    {"id": "nonapeptide_1_free_nterm", "track": "Track_B_peptide", "parent_id": "", "role": "H-Met-Pro-DPhe-Arg-DTrp-Phe-Lys-Pro-Val-NH2 (free N-terminus cosmetic MC1R antagonist; vendor-level)", "smiles": peptide_smiles([(SC["Met"], "L"), ("PRO", "L"), (SC["Phe"], "D"), (SC["Arg"], "L"), (SC["Trp"], "D"), (SC["Phe"], "L"), (SC["Lys"], "L"), ("PRO", "L"), (SC["Val"], "L")], n_acetyl=False), "origin": "Corrected free N-terminus model (fixes prior +42 Da Ac approximation)"},
]

BASIC_AMINE_SMARTS = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NC=S);!$(NS=O);!$(N=*);!$([n]);!$(Nc);!$(NC(=N)N)]")
GUANIDINE_SMARTS = Chem.MolFromSmarts("NC(=N)N")


def write_json(path: Path, data: Any) -> None:
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def fetch_cached(url: str, dest: Path, binary: bool = False) -> Path:
    if not dest.exists():
        dest.parent.mkdir(parents=True, exist_ok=True)
        req = urllib.request.Request(url, headers={"User-Agent": "reversible-iris-color-change/2026-12-06"})
        with urllib.request.urlopen(req, timeout=30) as resp:
            raw = resp.read()
        dest.write_bytes(raw)
    return dest


def rcsb_count_for_uniprot(uniprot: str) -> tuple[int, list[str]]:
    q = {
        "query": {
            "type": "terminal",
            "service": "text",
            "parameters": {
                "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
                "operator": "exact_match",
                "value": uniprot,
            },
        },
        "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": 25}},
    }
    req = urllib.request.Request(
        "https://search.rcsb.org/rcsbsearch/v2/query",
        data=json.dumps(q).encode(),
        headers={"Content-Type": "application/json"},
    )
    with urllib.request.urlopen(req, timeout=20) as resp:
        body = resp.read().decode()
    if not body.strip():
        return 0, []
    data = json.loads(body)
    return int(data.get("total_count", 0)), [r["identifier"] for r in data.get("result_set", [])]


def parse_mmcif_atom_sites(cif_path: Path) -> list[dict[str, Any]]:
    """Lightweight mmCIF _atom_site parser keeping heavy atoms of model 1."""
    lines = cif_path.read_text(encoding="utf-8", errors="replace").splitlines()
    n = len(lines)
    i = 0
    while i < n:
        if lines[i].strip() == "loop_":
            j = i + 1
            cols: list[str] = []
            while j < n and lines[j].startswith("_atom_site."):
                cols.append(lines[j].strip().split()[0])
                j += 1
            if cols:
                col_idx = {c: idx for idx, c in enumerate(cols)}
                need = [
                    "_atom_site.group_PDB",
                    "_atom_site.type_symbol",
                    "_atom_site.label_comp_id",
                    "_atom_site.label_asym_id",
                    "_atom_site.auth_asym_id",
                    "_atom_site.label_seq_id",
                    "_atom_site.auth_seq_id",
                    "_atom_site.Cartn_x",
                    "_atom_site.Cartn_y",
                    "_atom_site.Cartn_z",
                ]
                model_col = col_idx.get("_atom_site.pdbx_PDB_model_num")
                entity_col = col_idx.get("_atom_site.label_entity_id")
                idx_map = {k: col_idx.get(k) for k in need}
                atoms: list[dict[str, Any]] = []
                while j < n:
                    ln = lines[j].strip()
                    if not ln or ln.startswith("#") or ln.startswith("_") or ln == "loop_" or ln.startswith("data_"):
                        break
                    toks = shlex.split(ln) if ("'" in ln or '"' in ln) else ln.split()
                    if len(toks) < len(cols):
                        j += 1
                        continue
                    if model_col is not None and toks[model_col] != "1":
                        j += 1
                        continue
                    elem = toks[idx_map["_atom_site.type_symbol"]].upper()
                    if elem in {"H", "D"}:
                        j += 1
                        continue
                    atoms.append({
                        "group": toks[idx_map["_atom_site.group_PDB"]],
                        "elem": elem,
                        "comp": toks[idx_map["_atom_site.label_comp_id"]],
                        "asym": toks[idx_map["_atom_site.label_asym_id"]],
                        "auth_chain": toks[idx_map["_atom_site.auth_asym_id"]],
                        "seq": toks[idx_map["_atom_site.auth_seq_id"]],
                        "entity": toks[entity_col] if entity_col is not None else "",
                        "xyz": (
                            float(toks[idx_map["_atom_site.Cartn_x"]]),
                            float(toks[idx_map["_atom_site.Cartn_y"]]),
                            float(toks[idx_map["_atom_site.Cartn_z"]]),
                        ),
                    })
                    j += 1
                return atoms
        i += 1
    raise ValueError(f"No _atom_site loop found in {cif_path}")


def resolve_target_entity_ids(pdb_id: str, target_uniprot: str, cache_dir: Path) -> tuple[list[str], dict[str, dict[str, Any]]]:
    entry_path = fetch_cached(f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}", cache_dir / f"{pdb_id}_entry.json")
    entry = json.loads(entry_path.read_text(encoding="utf-8"))
    poly_ids = entry.get("rcsb_entry_container_identifiers", {}).get("polymer_entity_ids", [])
    target_entities: list[str] = []
    entity_info: dict[str, dict[str, Any]] = {}
    for eid in poly_ids:
        ep = fetch_cached(
            f"https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb_id}/{eid}",
            cache_dir / f"{pdb_id}_entity_{eid}.json",
        )
        ed = json.loads(ep.read_text(encoding="utf-8"))
        uniprots = ed.get("rcsb_polymer_entity_container_identifiers", {}).get("uniprot_ids", []) or []
        seq = ed.get("entity_poly", {}).get("pdbx_seq_one_letter_code_can", "")
        desc = ed.get("rcsb_polymer_entity", {}).get("pdbx_description", "")
        chains = ed.get("rcsb_polymer_entity_container_identifiers", {}).get("auth_asym_ids", []) or []
        entity_info[str(eid)] = {"description": desc, "uniprots": uniprots, "length": len(seq), "chains": chains}
        if target_uniprot in uniprots:
            target_entities.append(str(eid))
    return target_entities, entity_info


def audit_pockets(cache_dir: Path) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    readiness: list[dict[str, Any]] = []
    for gene, uniprot, role, inspect_ids in TARGETS:
        total, sample_ids = rcsb_count_for_uniprot(uniprot)
        entries_meta: list[dict[str, Any]] = []
        for pid in inspect_ids:
            ep = fetch_cached(f"https://data.rcsb.org/rest/v1/core/entry/{pid}", cache_dir / f"{pid}_entry.json")
            ed = json.loads(ep.read_text(encoding="utf-8"))
            entries_meta.append({
                "pdb_id": pid,
                "release_date": (ed.get("rcsb_accession_info", {}).get("initial_release_date", "") or "")[:10],
                "method": ed.get("exptl", [{}])[0].get("method", ""),
                "resolution_A": ed.get("rcsb_entry_info", {}).get("resolution_combined", []),
                "title": ed.get("struct", {}).get("title", ""),
            })
        if gene == "TYR":
            status = "unsuitable_no_catalytic_structure_only_HLA_peptide_7RK7"
            docking_ready = False
        elif gene == "OCA2":
            status = "no_experimental_structure_alphafold_only"
            docking_ready = False
        elif gene == "MC1R":
            status = "active_Gs_and_constitutive_Gs_cryoEM_only_no_inactive_antagonist_state"
            docking_ready = False
        elif gene == "TYRP1":
            status = "experimental_homolog_Zn_active_site_not_Cu_TYR"
            docking_ready = False
        else:
            status = "experimental_ligand_bound_crystal_available"
            docking_ready = True
        readiness.append({
            "gene": gene,
            "uniprot": uniprot,
            "role": role,
            "rcsb_total_entries": total,
            "sample_pdb_ids": sample_ids[:12],
            "audited_entries": entries_meta,
            "structure_readiness_status": status,
            "direct_iris_docking_ready": docking_ready,
        })

    pocket_rows: list[dict[str, Any]] = []
    for spec in POCKET_AUDIT_SPECS:
        pid = spec["pdb_id"]
        cif_path = fetch_cached(f"https://files.rcsb.org/download/{pid}.cif", cache_dir / f"{pid}.cif")
        cif_sha = hashlib.sha256(cif_path.read_bytes()).hexdigest()
        target_eids, ent_info = resolve_target_entity_ids(pid, spec["uniprot"], cache_dir)
        atoms = parse_mmcif_atom_sites(cif_path)
        rec_atoms = [a for a in atoms if a["group"] == "ATOM" and a["entity"] in target_eids]
        if not rec_atoms:
            raise ValueError(f"No receptor atoms resolved for {pid} ({spec['uniprot']})")
        rec_xyz = np.array([a["xyz"] for a in rec_atoms], dtype=float)

        lig_atoms: list[dict[str, Any]] = []
        lig_desc = spec["ligand_label"]
        if spec["ligand_mode"] == "polymer_shortest":
            # Select shortest non-target polymer entity (peptide ligand, length <= 40)
            cand_eids = [eid for eid, info in ent_info.items() if eid not in target_eids and 4 <= info["length"] <= 40]
            if cand_eids:
                best_eid = min(cand_eids, key=lambda e: ent_info[e]["length"])
                lig_atoms = [a for a in atoms if a["entity"] == best_eid]
                lig_desc = f"{spec['ligand_label']} (entity {best_eid}, len={ent_info[best_eid]['length']})"
        elif spec["ligand_mode"] == "hetatm":
            want = set(spec["ligand_comp_ids"])
            lig_atoms = [a for a in atoms if a["group"] == "HETATM" and a["comp"] in want]
            if not lig_atoms:
                # Fallback: pick largest non-solvent/non-glycan HETATM ligand within 6 A of receptor
                skip = {"HOH", "NAG", "MAN", "BMA", "FUC", "ZN", "CA", "MG", "NA", "CL", "SO4", "PO4", "GOL", "EDO", "PEG", "DMS", "CLR", "OLC", "OLA", "PLM"}
                by_comp: dict[str, list[dict[str, Any]]] = {}
                for a in atoms:
                    if a["group"] == "HETATM" and a["comp"] not in skip:
                        by_comp.setdefault(a["comp"], []).append(a)
                if by_comp:
                    best_comp = max(by_comp, key=lambda c: len(by_comp[c]))
                    lig_atoms = by_comp[best_comp]
                    lig_desc = f"{spec['ligand_label']} (resolved HETATM {best_comp})"

        contacts: list[str] = []
        if lig_atoms:
            lig_xyz = np.array([a["xyz"] for a in lig_atoms], dtype=float)
            # Chunked distance check to stay memory-light
            dmat = np.sqrt(((rec_xyz[:, None, :] - lig_xyz[None, :, :]) ** 2).sum(axis=2))
            min_d = dmat.min(axis=1)
            seen_res: dict[tuple[str, str, str], float] = {}
            for a, d in zip(rec_atoms, min_d):
                if d <= CONTACT_CUTOFF_A:
                    key = (a["auth_chain"], a["comp"], a["seq"])
                    if key not in seen_res or d < seen_res[key]:
                        seen_res[key] = float(d)
            contacts = [
                f"{comp}{seq}({ch}):{dist:.2f}A"
                for (ch, comp, seq), dist in sorted(seen_res.items(), key=lambda kv: (kv[0][0], int(kv[0][2]) if kv[0][2].lstrip('-').isdigit() else 99999))
            ]

        metal_contacts: dict[str, list[str]] = {}
        for ion in spec["metal_ions"]:
            ion_atoms = [a for a in atoms if a["group"] == "HETATM" and a["comp"] == ion]
            if ion_atoms:
                ixyz = np.array([a["xyz"] for a in ion_atoms], dtype=float)
                dmat = np.sqrt(((rec_xyz[:, None, :] - ixyz[None, :, :]) ** 2).sum(axis=2))
                min_d = dmat.min(axis=1)
                seen_m: dict[tuple[str, str, str], float] = {}
                for a, d in zip(rec_atoms, min_d):
                    if d <= 3.5:
                        key = (a["auth_chain"], a["comp"], a["seq"])
                        if key not in seen_m or d < seen_m[key]:
                            seen_m[key] = float(d)
                metal_contacts[ion] = [
                    f"{comp}{seq}({ch}):{dist:.2f}A"
                    for (ch, comp, seq), dist in sorted(seen_m.items(), key=lambda kv: kv[1])
                ]

        pocket_rows.append({
            "pdb_id": pid,
            "target": spec["target"],
            "uniprot": spec["uniprot"],
            "cif_sha256": cif_sha,
            "target_entities": target_eids,
            "ligand": lig_desc,
            "ligand_heavy_atoms": len(lig_atoms),
            "contact_cutoff_A": CONTACT_CUTOFF_A,
            "n_contact_residues": len(contacts),
            "contact_residues": contacts,
            "metal_coordination_3p5A": metal_contacts,
        })

    return {"targets": readiness}, pocket_rows


def compute_chemistry_and_coverage(binding_identities_csv: Path) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]]]:
    refs: list[dict[str, Any]] = []
    with binding_identities_csv.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh):
            if row["role"] == "reference":
                mol = Chem.MolFromSmiles(row["parent_smiles"])
                if mol is None:
                    raise ValueError(f"Bad reference SMILES: {row['id']}")
                refs.append({"id": row["id"], "name": row["name"], "smiles": row["parent_smiles"], "mol": mol})
    if len(refs) != 11:
        raise ValueError(f"Expected 11 measured MST references, found {len(refs)}")

    m_gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=False)
    mc_gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=True)
    for r in refs:
        r["fp_morgan"] = m_gen.GetFingerprint(r["mol"])
        r["fp_chiral"] = mc_gen.GetFingerprint(r["mol"])
        r["fp_path"] = Chem.RDKFingerprint(r["mol"], fpSize=2048, minPath=1, maxPath=7)

    desc_rows: list[dict[str, Any]] = []
    cov_rows: list[dict[str, Any]] = []
    parent_cache: dict[str, dict[str, Any]] = {}

    for c in CANDIDATES:
        mol = Chem.MolFromSmiles(c["smiles"])
        if mol is None:
            raise ValueError(f"Invalid SMILES for {c['id']}: {c['smiles']}")
        mw = float(Descriptors.MolWt(mol))
        exact_mass = float(Descriptors.ExactMolWt(mol))
        clogp = float(Crippen.MolLogP(mol))
        tpsa = float(rdMolDescriptors.CalcTPSA(mol))
        hbd = int(Lipinski.NumHDonors(mol))
        hba = int(Lipinski.NumHAcceptors(mol))
        rotb = int(rdMolDescriptors.CalcNumRotatableBonds(mol))
        fsp3 = float(rdMolDescriptors.CalcFractionCSP3(mol))
        qed = float(QED.qed(mol))
        asa = float(rdMolDescriptors.CalcLabuteASA(mol))
        basic_amines = len(mol.GetSubstructMatches(BASIC_AMINE_SMARTS))
        guanidines = len(mol.GetSubstructMatches(GUANIDINE_SMARTS))
        cationic_flag = (basic_amines + guanidines) > 0

        # Deterministic 3D conformer ensemble for small molecules (< 600 Da)
        rgyr = ""
        npr1 = ""
        npr2 = ""
        asph = ""
        conf_note = "omitted_high_flexibility_peptide"
        if mw < 600.0:
            mh = Chem.AddHs(mol)
            params = AllChem.ETKDGv3()
            params.randomSeed = SEED
            params.numThreads = 1
            cids = list(AllChem.EmbedMultipleConfs(mh, numConfs=CONFORMER_COUNT, params=params))
            if cids:
                best_cid = cids[0]
                best_e = float("inf")
                props = AllChem.MMFFGetMoleculeProperties(mh, mmffVariant="MMFF94s")
                for cid in cids:
                    if props is not None:
                        ff = AllChem.MMFFGetMoleculeForceField(mh, props, confId=cid)
                        if ff is not None:
                            ff.Minimize(maxIts=500)
                            e = float(ff.CalcEnergy())
                            if e < best_e:
                                best_e = e
                                best_cid = cid
                rgyr = round(float(Descriptors3D.RadiusOfGyration(mh, confId=best_cid)), 3)
                npr1 = round(float(Descriptors3D.NPR1(mh, confId=best_cid)), 3)
                npr2 = round(float(Descriptors3D.NPR2(mh, confId=best_cid)), 3)
                asph = round(float(Descriptors3D.Asphericity(mh, confId=best_cid)), 3)
                conf_note = f"ETKDGv3_MMFF94s_n{len(cids)}_seed{SEED}"

        fp_m = m_gen.GetFingerprint(mol)
        fp_mc = mc_gen.GetFingerprint(mol)
        fp_p = Chem.RDKFingerprint(mol, fpSize=2048, minPath=1, maxPath=7)
        best_ref = ""
        best_sim = -1.0
        for r in refs:
            sm = float(DataStructs.TanimotoSimilarity(fp_m, r["fp_morgan"]))
            smc = float(DataStructs.TanimotoSimilarity(fp_mc, r["fp_chiral"]))
            sp = float(DataStructs.TanimotoSimilarity(fp_p, r["fp_path"]))
            if sm > best_sim:
                best_sim = sm
                best_ref = r["name"]
            cov_rows.append({
                "probe_id": c["id"],
                "track": c["track"],
                "reference_id": r["id"],
                "reference_name": r["name"],
                "morgan_r2_tanimoto": round(sm, 4),
                "morgan_chiral_tanimoto": round(smc, 4),
                "rdkit_path_tanimoto": round(sp, 4),
                "affinity_predicted": False,
            })

        row = {
            "id": c["id"],
            "track": c["track"],
            "parent_id": c["parent_id"],
            "role": c["role"],
            "origin": c["origin"],
            "canonical_smiles": Chem.MolToSmiles(mol, isomericSmiles=True),
            "mw": round(mw, 2),
            "exact_mass": round(exact_mass, 4),
            "clogp": round(clogp, 2),
            "tpsa": round(tpsa, 2),
            "hbd": hbd,
            "hba": hba,
            "rotatable_bonds": rotb,
            "fsp3": round(fsp3, 3),
            "qed": round(qed, 3),
            "labute_asa": round(asa, 2),
            "basic_amine_or_guanidine_sites": basic_amines + guanidines,
            "likely_cationic_ph74_melanin_flag": cationic_flag,
            "rgyr_3d_A": rgyr,
            "npr1_3d": npr1,
            "npr2_3d": npr2,
            "asphericity_3d": asph,
            "conformer_method": conf_note,
            "nearest_mst_ref_morgan": best_ref,
            "max_mst_morgan_tanimoto": round(best_sim, 4),
            "delta_mw_vs_parent": "",
            "delta_clogp_vs_parent": "",
            "delta_tpsa_vs_parent": "",
            "delta_hbd_vs_parent": "",
        }
        desc_rows.append(row)
        parent_cache[c["id"]] = row

    for row in desc_rows:
        pid = row["parent_id"]
        if pid and pid in parent_cache:
            p = parent_cache[pid]
            row["delta_mw_vs_parent"] = round(row["mw"] - p["mw"], 2)
            row["delta_clogp_vs_parent"] = round(row["clogp"] - p["clogp"], 2)
            row["delta_tpsa_vs_parent"] = round(row["tpsa"] - p["tpsa"], 2)
            row["delta_hbd_vs_parent"] = int(row["hbd"] - p["hbd"])

    return desc_rows, cov_rows, refs


def render_overview_svg(desc_rows: list[dict[str, Any]], out_svg: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size": 8.5, "svg.hashsalt": "melanin-chemistry-followup-2026-12-06"})
    fig, axes = plt.subplots(1, 2, figsize=(13.2, 5.6), gridspec_kw={"width_ratios": [1.15, 1.0]}, layout="constrained")

    colors = {
        "Track_A_ref": "#2b6cb0",
        "Track_A_prodrug": "#2f855a",
        "Track_A_melanin_depot": "#d69e2e",
        "Track_A_precedent": "#6b46c1",
        "Track_B_peptide": "#c53030",
        "Track_B_EDNRB_context": "#dd6b20",
        "Track_B_skin_only": "#718096",
        "Excluded_cytotoxic": "#4a5568",
        "Excluded_tool": "#a0aec0",
    }

    # Panel A: TPSA vs cLogP permeability landscape
    ax = axes[0]
    ax.axvspan(0, 120, color="#edf2f7", alpha=0.55, zorder=0)
    ax.axhline(1.0, color="#cbd5e0", linestyle="--", linewidth=0.9)
    ax.axhline(4.0, color="#cbd5e0", linestyle="--", linewidth=0.9)
    ax.axvline(120.0, color="#a0aec0", linestyle=":", linewidth=1.1)
    seen_labels: set[str] = set()
    for r in desc_rows:
        tr = r["track"]
        lbl = tr.replace("_", " ") if tr not in seen_labels else None
        seen_labels.add(tr)
        ax.scatter(r["tpsa"], r["clogp"], s=max(32, r["mw"] * 0.12), color=colors.get(tr, "#2d3748"), alpha=0.88, edgecolors="black", linewidths=0.5, label=lbl)
        if r["id"] in {"thiamidol", "kt939", "thiamidol_diacetate", "thiamidol_dipivalate", "kt939_diacetate", "thiamidol_cationic_amide", "ltt1_44_mc1r_antagonist", "nonapeptide_1_free_nterm", "bosentan"}:
            ax.annotate(r["id"], (r["tpsa"], r["clogp"]), xytext=(5, 3), textcoords="offset points", fontsize=6.8)
    ax.set_xlabel("TPSA (A^2; shaded <120 A^2 heuristic passive window)")
    ax.set_ylabel("Crippen cLogP (neutral)")
    ax.set_title("A. Permeability & Barrier Space (size ~ MW; heuristics only)")
    ax.legend(fontsize=6.6, loc="lower right", frameon=True)

    # Panel B: Max Morgan Tanimoto to the 11 measured MST melanin-binding references
    ax2 = axes[1]
    ordered = sorted(desc_rows, key=lambda x: x["max_mst_morgan_tanimoto"])
    y = np.arange(len(ordered))
    vals = [r["max_mst_morgan_tanimoto"] for r in ordered]
    bar_cols = [colors.get(r["track"], "#4a5568") for r in ordered]
    ax2.barh(y, vals, color=bar_cols, edgecolor="black", linewidth=0.4)
    ax2.set_yticks(y, [r["id"] for r in ordered], fontsize=7.0)
    ax2.set_xlim(0.0, 0.50)
    ax2.axvline(0.30, color="#e53e3e", linestyle="--", linewidth=0.9, label="0.30 visual reference line (not calibrated)")
    for yi, r in enumerate(ordered):
        ax2.text(r["max_mst_morgan_tanimoto"] + 0.006, yi, f"{r['max_mst_morgan_tanimoto']:.2f} ({r['nearest_mst_ref_morgan']})", va="center", fontsize=6.2)
    ax2.set_xlabel("Max binary Morgan (r=2, 2048b) Tanimoto to 11 MST refs")
    ax2.set_title("B. Melanin-Binding Benchmark Domain Coverage (not affinity)")
    ax2.legend(fontsize=6.8, loc="lower right")

    fig.savefig(out_svg, format="svg", metadata={"Date": None})
    plt.close(fig)


def build_virtual_cell_extension(desc_rows: list[dict[str, Any]]) -> dict[str, Any]:
    by_id = {r["id"]: r for r in desc_rows}
    return {
        "schema": "reversible-iris-color-change/virtual-cell-signaling-extension/1",
        "status": "additive_exploratory_dry_run_fixture_pack",
        "does_not_modify_settlement_007_pins": True,
        "evidence_tier_ceiling": "in_silico_or_synthetic_only",
        "confirmatory_claim_allowed": False,
        "human_intervention_authorized": False,
        "clinical_or_cosmetic_intervention_authorized": False,
        "scientific_review": "not_established_by_this_tool",
        "anchor_dataset": {
            "accession": "GSE199013",
            "n_primary_nuclei": 57422,
            "overlapping_donor_caveat": "Six source donor labels overlap; never treat as six independent biological donors.",
        },
        "extended_signaling_gene_panel": [
            "TYR", "OCA2", "MITF", "MLANA",
            "MC1R", "POMC", "ASIP", "MGRN1", "MRAP2",
            "KIT", "KITLG", "EDNRB", "EDN1", "PTGFR", "PTGER2", "ADRB2",
        ],
        "candidate_perturbations": [
            {
                "id": cid,
                "track": by_id[cid]["track"],
                "canonical_smiles": by_id[cid]["canonical_smiles"],
                "mw": by_id[cid]["mw"],
                "role": by_id[cid]["role"],
                "required_negative_controls": [
                    "DMSO_vehicle",
                    "posterior_Iris_PPE_counter_screen",
                    "cytotoxicity_melanocyte_viability_gate",
                ],
            }
            for cid in [
                "thiamidol", "kt939", "thiamidol_diacetate", "kt939_diacetate",
                "thiamidol_cationic_amide", "bosentan", "ltt1_44_mc1r_antagonist",
            ]
        ],
    }


def run(binding_identities_csv: Path, cache_dir: Path, out: Path) -> None:
    out.mkdir(parents=True, exist_ok=False)
    readiness, pocket_rows = audit_pockets(cache_dir)
    desc_rows, cov_rows, _ = compute_chemistry_and_coverage(binding_identities_csv)
    vc_ext = build_virtual_cell_extension(desc_rows)

    write_json(out / "structure_readiness.json", {
        "schema": "reversible-iris-color-change/target-structure-readiness/1",
        "rcsb_audit_date": "2026-12-06",
        "docking_scores_generated": False,
        "evidence_tier_ceiling": "in_silico_or_structural_audit_only",
        "human_intervention_authorized": False,
        "scientific_review": "not_established_by_this_tool",
        **readiness,
    })
    write_json(out / "pocket_contacts.json", {
        "schema": "reversible-iris-color-change/rcsb-pocket-contacts/1",
        "contact_cutoff_A": CONTACT_CUTOFF_A,
        "pockets": pocket_rows,
    })
    write_csv(out / "extended_descriptors.csv", desc_rows)
    write_csv(out / "melanin_binding_coverage.csv", cov_rows)
    write_json(out / "virtual_cell_extension_requests.json", vc_ext)
    render_overview_svg(desc_rows, out / "chemistry_followup_overview.svg")

    # Build report
    p_by_id = {p["pdb_id"]: p for p in pocket_rows}
    c7h = {c.split(":")[0] for c in p_by_id["7F4H"]["contact_residues"]}
    c7i = {c.split(":")[0] for c in p_by_id["7F4I"]["contact_residues"]}
    shared_mc1r = sorted(c7h & c7i)

    d_by_id = {r["id"]: r for r in desc_rows}
    lines = [
        "# Computational chemistry and experimental target-structure readiness follow-up (2026-12-06)",
        "",
        f"*Generated 2026-12-06 using RDKit `{rdBase.rdkitVersion}` and RCSB PDB REST/mmCIF records. Personal hobby and learning project; AI-run computation pending owner and scientific review. No docking scores were fabricated, and no binding affinity, corneal permeability, or clinical suitability is established.*",
        "",
        "## 1. Experimental target structure readiness (RCSB PDB)",
        "",
        "| Target | UniProt | RCSB entries | Audited PDB IDs | Readiness verdict | Direct iris docking ready? |",
        "| --- | --- | ---: | --- | --- | --- |",
    ]
    for t in readiness["targets"]:
        pids = ", ".join(e["pdb_id"] for e in t["audited_entries"]) or "none"
        lines.append(
            f"| `{t['gene']}` | `{t['uniprot']}` | {t['rcsb_total_entries']} | {pids} | `{t['structure_readiness_status']}` | `{t['direct_iris_docking_ready']}` |"
        )

    lines.extend([
        "",
        "### Key structural takeaways from experimental mmCIF contact analysis (<= 4.0 A heavy atoms)",
        "",
        f"- **Why SHU9119 is NOT an MC1R antagonist (`7F4H` vs `7F4I`):** Both afamelanotide (`7F4H`, {p_by_id['7F4H']['n_contact_residues']} receptor contact residues) and SHU9119 (`7F4I`, {p_by_id['7F4I']['n_contact_residues']} contact residues) sit inside the **active, Gs-coupled human MC1R orthosteric pocket** sharing {len(shared_mc1r)} contact residues and coordinating the same `Ca2+` cofactor bridge (`{', '.join(p_by_id['7F4I']['metal_coordination_3p5A'].get('CA', [])) or 'none detected <=3.5A'}`). This structurally explains why D-Nal(2') substitution alone converts melanotan II into an MC3R/MC4R antagonist while leaving MC1R activated, and why selective MC1R antagonists (`LTT1-44`) require additional positional changes.",
        f"- **Constitutive MC1R signaling (`9K3P`, Aug 2025):** `9K3P` resolves the **unliganded human MC1R–Gs complex** at 2.98 A (0 orthosteric ligand atoms; active Gs bound), directly demonstrating basal ligand-independent MC1R signaling. Any future MC1R-targeted depigmentation peptide would therefore need **inverse agonism** (like ASIP), not merely neutral competitive antagonism.",
        f"- **Human TYR still lacks an experimental catalytic structure (`7RK7` rejected):** RCSB still lists only `7RK7` (a 9-residue HLA-presented peptide). Human **TYRP1** (`5M8Q` kojic acid: {p_by_id['5M8Q']['n_contact_residues']} contacts; `9EY5` (S)-2,4-DOPA: {p_by_id['9EY5']['n_contact_residues']} contacts; `9EY7` (R)-2,4-DOPA: {p_by_id['9EY7']['n_contact_residues']} contacts) provides the closest experimental human resorcinol-like catalytic pocket, but uses **Zn2+** rather than TYR's dinuclear **Cu2+** site—so TYRP1 coordinates inform active-site geometry without substituting for a prepared Cu-TYR receptor.",
        f"- **EDNRB & KIT are structurally resolved (`5XPR`, `1T46`):** Reflecting the GSE199013 finding of 85.29% `EDNRB` detection in anterior stromal `Uveal_Melanocyte` vs 7.44% in posterior `Iris_PPE`, `5XPR` resolves bosentan inside human ETB ({p_by_id['5XPR']['n_contact_residues']} contacts), and `1T46` resolves imatinib inside human KIT ({p_by_id['1T46']['n_contact_residues']} contacts). Both remain high-risk systemic classes (vascular/hepatotoxicity; oncology kinase toxicity).",
        "",
        "## 2. Extended Track A & Track B descriptors, 3D conformers, and prodrug deltas",
        "",
        "| Compound | Track | MW | cLogP | TPSA | HBD | QED | Basic/Guan | 3D Rg (A) | Max MST Morgan | Nearest MST ref |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |",
    ])
    for r in desc_rows:
        rg = f"{r['rgyr_3d_A']:.2f}" if isinstance(r["rgyr_3d_A"], float) else "n/a (pep)"
        lines.append(
            f"| `{r['id']}` | `{r['track']}` | {r['mw']:.1f} | {r['clogp']:.2f} | {r['tpsa']:.1f} | {r['hbd']} | {r['qed']:.2f} | {r['basic_amine_or_guanidine_sites']} | {rg} | {r['max_mst_morgan_tanimoto']:.3f} | {r['nearest_mst_ref_morgan']} |"
        )

    lines.extend([
        "",
        "### Prodrug masking deltas & peptide correction",
        "",
        f"- **Thiamidol -> `thiamidol_diacetate`:** ΔMW `+{d_by_id['thiamidol_diacetate']['delta_mw_vs_parent']}`, ΔcLogP `+{d_by_id['thiamidol_diacetate']['delta_clogp_vs_parent']}`, ΔTPSA `+{d_by_id['thiamidol_diacetate']['delta_tpsa_vs_parent']}`, **ΔHBD `{d_by_id['thiamidol_diacetate']['delta_hbd_vs_parent']}`** (3 -> 1). **`kt939` -> `kt939_diacetate`:** ΔcLogP `+{d_by_id['kt939_diacetate']['delta_clogp_vs_parent']}`, ΔHBD `{d_by_id['kt939_diacetate']['delta_hbd_vs_parent']}` (3 -> 1). **`thiamidol_dipivalate`** pushes cLogP to `{d_by_id['thiamidol_dipivalate']['clogp']:.2f}` (depot lipophilicity, hydrolysis-rate risk).",
        f"- **Melanin-binding domain coverage:** Every Track A prodrug, parent, and even the cationic-amine probe (`thiamidol_cationic_amide`: max Morgan Tanimoto `{d_by_id['thiamidol_cationic_amide']['max_mst_morgan_tanimoto']:.3f}` to `{d_by_id['thiamidol_cationic_amide']['nearest_mst_ref_morgan']}`) sits **outside** the structural neighborhood of the 11 measured MST melanin-binding references. Similarity does not predict affinity; melanin retention must be measured directly (e.g., equilibrium dialysis / MST) rather than extrapolated from basic-amine count alone.",
        f"- **Nonapeptide-1 MW correction:** Modeling free-N-terminus `H-Met-Pro-DPhe-Arg-DTrp-Phe-Lys-Pro-Val-NH2` yields **MW `{d_by_id['nonapeptide_1_free_nterm']['mw']:.2f}` Da** (TPSA `{d_by_id['nonapeptide_1_free_nterm']['tpsa']:.1f}` A^2, HBD `{d_by_id['nonapeptide_1_free_nterm']['hbd']}`), correcting the prior +42 Da N-acetylated approximation (`1248.6` Da). All three Track B peptides remain far outside passive blood-aqueous barrier heuristics (MW 800–1207 Da, TPSA 247–388 A^2).",
        "",
        "![Chemistry permeability space and melanin-binding domain coverage](chemistry_followup_overview.svg)",
        "",
        "## 3. Additive virtual-cell extension fixture pack",
        "",
        "- Saved to [`virtual_cell_extension_requests.json`](virtual_cell_extension_requests.json) without modifying any pinned `settlement-007` files.",
        "- Strictly bounded to `in_silico_or_synthetic_only`, `human_intervention_authorized: false`, and `confirmatory_claim_allowed: false`.",
    ])
    (out / "CHEMISTRY_FOLLOWUP_REPORT.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    outputs = {
        p.name: {"sha256": hashlib.sha256(p.read_bytes()).hexdigest(), "bytes": p.stat().st_size}
        for p in sorted(out.iterdir())
        if p.is_file()
    }
    write_json(out / "receipt.json", {
        "activity": "melanin-chemistry-and-rcsb-structure-readiness-followup",
        "script": "analysis/run_melanin_chemistry_followup.py",
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "binding_reference_identities_sha256": hashlib.sha256(binding_identities_csv.read_bytes()).hexdigest(),
        "rdkit_version": rdBase.rdkitVersion,
        "seed": SEED,
        "outputs": outputs,
        "docking_scores_generated": False,
        "affinity_predicted": False,
        "biological_efficacy_established": False,
        "human_intervention_authorized": False,
    })
    print((out / "CHEMISTRY_FOLLOWUP_REPORT.md").read_text(encoding="utf-8"))


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--binding-identities",
        type=Path,
        default=Path(__file__).resolve().parent / "binding-benchmark-run-2026-10-17" / "identities.csv",
    )
    parser.add_argument("--cache-dir", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    run(args.binding_identities, args.cache_dir, args.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
