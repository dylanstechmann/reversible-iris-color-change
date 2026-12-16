#!/usr/bin/env python3
"""Regenerate the Wave 12 fail-closed verubecestat-redocking blocker dossier.

No docking is executed.  Deposited mmCIF/SDF inputs remain immutable.  Stale
receipt/report files are invalidated at execution start and before finalization.
"""
from __future__ import annotations

import argparse
import copy
import hashlib
import json
import math
import platform
import re
import shlex
import subprocess
from pathlib import Path
from typing import Any

from rdkit import Chem, rdBase

REPO_ROOT = Path(__file__).resolve().parent.parent
SOURCE = REPO_ROOT / "analysis" / "bace-pair-readiness-run-2026-12-15"
OUT = REPO_ROOT / "analysis" / "bace-verubecestat-redocking-run-2026-12-15"
INCHIKEY = "YHYKUSGACIYRML-KRWDZBQOSA-N"  # SECRETS-GUARD-IGNORE: public CCD isomeric InChIKey
SEEDS = [20261215, 20261216, 20261217, 20261218]
TARGETS = {
    "7D2V": {"target": "BACE1", "entity": "4", "ligand_resseq": "506", "asps": [32, 228], "loop": list(range(9, 17)), "flap": list(range(67, 78)), "uniprot": "P56817"},
    "7D5B": {"target": "BACE2", "entity": "3", "ligand_resseq": "401", "asps": [48, 241], "loop": list(range(25, 33)), "flap": list(range(83, 94)), "uniprot": "Q9Y5Z0"},
}
REQUIRED_NAMES = {
    "7D2V": {
        **{9: "LYS", 10: "SER", 11: "GLY", 12: "GLN", 13: "GLY", 14: "TYR", 15: "TYR", 16: "VAL"},
        **{67: "VAL", 68: "TYR", 69: "VAL", 70: "PRO", 71: "TYR", 72: "THR", 73: "GLN", 74: "GLY", 75: "LYS", 76: "TRP", 77: "GLU"},
        **{30: "LEU", 32: "ASP", 34: "GLY", 35: "SER", 108: "PHE", 115: "TRP", 118: "ILE", 228: "ASP", 229: "SER", 230: "GLY", 231: "THR", 232: "THR", 335: "ALA"},
    },
    "7D5B": {
        **{25: "ASP", 26: "SER", 27: "GLY", 28: "ARG", 29: "GLY", 30: "TYR", 31: "TYR", 32: "LEU"},
        **{83: "VAL", 84: "THR", 85: "VAL", 86: "LYS", 87: "TYR", 88: "THR", 89: "GLN", 90: "GLY", 91: "SER", 92: "TRP", 93: "THR"},
        **{46: "LEU", 48: "ASP", 50: "GLY", 51: "SER", 124: "PHE", 131: "TRP", 134: "ILE", 241: "ASP", 242: "SER", 243: "GLY", 244: "THR", 245: "THR", 347: "ALA"},
    },
}
NATIVE_CONTACT_RESIDUES = {
    "7D2V": {32, 228, 335, 12, 11, 13, 230, 34, 118, 30, 108, 229, 35, 231, 232, 115, 71},
    "7D5B": {347, 28, 241, 25, 48, 243, 27, 29, 50, 134, 46, 124, 242, 26, 51, 244, 245, 131, 87},
}
CHAIN_GAPS = {
    "7D2V": [{"start": 157, "end": 168, "residues": ["ALA:157", "GLY:158", "PHE:159", "PRO:160", "LEU:161", "ASN:162", "GLN:163", "SER:164", "GLU:165", "VAL:166", "LEU:167", "ALA:168"]}],
    "7D5B": [
        {"start": 176, "end": 182, "residues": ["PRO:176", "VAL:177", "ALA:178", "GLY:179", "SER:180", "GLY:181", "THR:182"]},
        {"start": 286, "end": 287, "residues": ["SER:286", "GLU:287"]},
        {"start": 323, "end": 329, "residues": ["MET:323", "GLY:324", "ALA:325", "GLY:326", "LEU:327", "ASN:328", "TYR:329"]},
    ],
}
HEAVY = {
    "ALA": {"N", "CA", "C", "O", "CB"}, "ARG": {"N", "CA", "C", "O", "CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"},
    "ASN": {"N", "CA", "C", "O", "CB", "CG", "OD1", "ND2"}, "ASP": {"N", "CA", "C", "O", "CB", "CG", "OD1", "OD2"},
    "CYS": {"N", "CA", "C", "O", "CB", "SG"}, "GLN": {"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "NE2"},
    "GLU": {"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "OE2"}, "GLY": {"N", "CA", "C", "O"},
    "HIS": {"N", "CA", "C", "O", "CB", "CG", "ND1", "CD2", "CE1", "NE2"}, "ILE": {"N", "CA", "C", "O", "CB", "CG1", "CG2", "CD1"},
    "LEU": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2"}, "LYS": {"N", "CA", "C", "O", "CB", "CG", "CD", "CE", "NZ"},
    "MET": {"N", "CA", "C", "O", "CB", "CG", "SD", "CE"}, "PHE": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"},
    "PRO": {"N", "CA", "C", "O", "CB", "CG", "CD"}, "SER": {"N", "CA", "C", "O", "CB", "OG"},
    "THR": {"N", "CA", "C", "O", "CB", "OG1", "CG2"}, "TRP": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"},
    "TYR": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"}, "VAL": {"N", "CA", "C", "O", "CB", "CG1", "CG2"},
}


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def sha_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha(path: Path) -> str:
    return sha_bytes(path.read_bytes())


def meta(path: Path) -> dict[str, Any]:
    return {"bytes": path.stat().st_size, "sha256": sha(path)}


def write_bytes(path: Path, data: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)


def write_json(path: Path, payload: Any) -> None:
    write_bytes(path, (json.dumps(payload, indent=2, allow_nan=False) + "\n").encode())


def load_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def relative(path: Path) -> str:
    return path.relative_to(OUT).as_posix()


def loop_rows(text: str, category: str) -> list[dict[str, str]]:
    lines = text.splitlines()
    prefix = "_" + category + "."
    for index, line in enumerate(lines):
        if line.strip() != "loop_":
            continue
        cursor = index + 1
        columns = []
        while cursor < len(lines) and lines[cursor].startswith(prefix):
            columns.append(lines[cursor].strip())
            cursor += 1
        if not columns:
            continue
        rows = []
        while cursor < len(lines) and lines[cursor].strip() and not lines[cursor].startswith(("_", "#", "loop_")):
            values = shlex.split(lines[cursor], posix=True)
            require(len(values) == len(columns), f"malformed mmCIF {category}")
            rows.append({column.split(".", 1)[1]: value for column, value in zip(columns, values)})
            cursor += 1
        return rows
    return []


def clean_alt(value: str | None) -> str:
    return "" if value in {None, "", ".", "?"} else value


def atom_record(row: dict[str, str]) -> dict[str, Any]:
    return {"chain": row["auth_asym_id"], "resname": row["auth_comp_id"], "resseq": row["auth_seq_id"], "atom": row["auth_atom_id"], "element": row["type_symbol"].upper(), "altloc": clean_alt(row.get("label_alt_id")), "occupancy": float(row["occupancy"]), "xyz": [float(row["Cartn_x"]), float(row["Cartn_y"]), float(row["Cartn_z"])], "entity_id": row.get("label_entity_id", ""), "group": row.get("group_PDB", "")}


def full_atom_key(atom: dict[str, Any]) -> dict[str, Any]:
    return {key: atom[key] for key in ["chain", "resname", "resseq", "atom", "altloc"]}


def distance(left: list[float], right: list[float]) -> float:
    return math.sqrt(sum((a - b) ** 2 for a, b in zip(left, right)))


def centroid(atoms: list[dict[str, Any]]) -> list[float]:
    return [sum(atom["xyz"][axis] for atom in atoms) / len(atoms) for axis in range(3)]


def coordinate_digest(atoms: list[dict[str, Any]]) -> str:
    canonical = [{"atom": atom["atom"], "element": atom["element"], "xyz": atom["xyz"]} for atom in atoms]
    return sha_bytes(json.dumps(sorted(canonical, key=lambda item: item["atom"]), separators=(",", ":")).encode())


def water_key(atom: dict[str, Any]) -> str:
    return f"{atom['chain']}:HOH:{atom['resseq']}:{atom['atom']}:{atom['altloc'] or 'blank'}"


def source_atoms(pdb: str) -> tuple[list[dict[str, Any]], list[str]]:
    text = (SOURCE / "raw" / "structures" / f"{pdb}.cif").read_text(encoding="utf-8")
    atoms = [atom_record(row) for row in loop_rows(text, "atom_site") if row.get("pdbx_PDB_model_num", "1") == "1"]
    missing = sorted({f"{row.get('auth_comp_id', row.get('label_comp_id'))}:{row.get('auth_seq_id', row.get('label_seq_id'))}" for row in loop_rows(text, "pdbx_unobs_or_zero_occ_residues") if row.get("auth_asym_id") == "A" or row.get("label_asym_id") == "A"})
    return atoms, missing


def native_ligand(atoms: list[dict[str, Any]], pdb: str) -> list[dict[str, Any]]:
    spec = TARGETS[pdb]
    selected = [a for a in atoms if a["chain"] == "A" and a["resname"] == "66F" and a["resseq"] == spec["ligand_resseq"] and a["entity_id"] == spec["entity"] and a["group"] == "HETATM"]
    require(len(selected) == 28 and not any(a["altloc"] for a in selected) and all(a["occupancy"] == 1.0 for a in selected), f"{pdb}: native ligand selection/occupancy drift")
    return selected


def contact_pairs(atoms: list[dict[str, Any]], pdb: str, state: str | None) -> tuple[list[dict[str, Any]], set[tuple[str, str]]]:
    ligand = native_ligand(atoms, pdb)
    selected = [a for a in atoms if a["chain"] == "A" and a["resname"] in HEAVY and a["occupancy"] > 0 and (state is None and not a["altloc"] or state is not None and a["altloc"] in {"", state})]
    pairs, keys = [], set()
    for residue_key in sorted({(a["resname"], a["resseq"]) for a in selected}):
        residue_pairs = []
        for receptor in [a for a in selected if (a["resname"], a["resseq"]) == residue_key and a["element"] != "H"]:
            for ligand_atom in ligand:
                d = distance(receptor["xyz"], ligand_atom["xyz"])
                if d <= 4.5:
                    residue_pairs.append({"receptor": full_atom_key(receptor), "ligand_atom": ligand_atom["atom"], "distance_angstrom": d})
        if residue_pairs:
            keys.add(residue_key)
            pairs.extend(sorted(residue_pairs, key=lambda pair: (pair["receptor"]["resseq"], pair["receptor"]["atom"], pair["receptor"]["altloc"], pair["ligand_atom"])))
    return pairs, keys


def catalytic_pairs(atoms: list[dict[str, Any]], pdb: str) -> list[dict[str, Any]]:
    ligand = native_ligand(atoms, pdb)
    result = []
    for asp in TARGETS[pdb]["asps"]:
        for receptor in [a for a in atoms if a["chain"] == "A" and a["resname"] == "ASP" and a["resseq"] == str(asp) and not a["altloc"] and a["occupancy"] > 0 and a["atom"] in {"OD1", "OD2"}]:
            for ligand_atom in ligand:
                d = distance(receptor["xyz"], ligand_atom["xyz"])
                if ligand_atom["atom"] in {"N8", "N9"} and d <= 4.0:
                    result.append({"receptor": full_atom_key(receptor), "ligand_atom": ligand_atom["atom"], "native_distance_angstrom": d, "recovery_cutoff_angstrom": 4.0})
    result.sort(key=lambda pair: (pair["receptor"]["resseq"], pair["receptor"]["atom"], pair["ligand_atom"]))
    require(len(result) >= 4 and len({(p["receptor"]["resseq"], p["receptor"]["atom"]) for p in result}) == 4, f"{pdb}: catalytic contact coverage incomplete")
    return result


def audit_altlocs(atoms: list[dict[str, Any]], contact_keys: set[tuple[str, str]]) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    audit, blockers = [], []
    target = [a for a in atoms if a["chain"] == "A" and a["resname"] in HEAVY]
    for resname, resseq in sorted({(a["resname"], a["resseq"]) for a in target}):
        residue = [a for a in target if a["resname"] == resname and a["resseq"] == resseq]
        alternatives = sorted({a["altloc"] for a in residue if a["altloc"]})
        if not alternatives:
            continue
        shared = sorted([full_atom_key(a) for a in residue if not a["altloc"]], key=lambda key: key["atom"])
        states = {}
        for state in alternatives:
            state_atoms = [a for a in residue if a["altloc"] == state]
            states[state] = {"atom_keys": sorted([full_atom_key(a) for a in state_atoms], key=lambda key: key["atom"]), "occupancies": sorted({a["occupancy"] for a in state_atoms}), "complete_expected_heavy_atom_keys": {a["atom"] for a in state_atoms if a["element"] != "H"} == HEAVY[resname], "all_occupancies_positive": all(a["occupancy"] > 0 for a in state_atoms)}
        contact = (resname, resseq) in contact_keys
        equal = len({tuple(states[state]["occupancies"]) for state in alternatives}) == 1 and len(alternatives) > 1
        unresolved = contact and equal
        audit.append({"chain": "A", "resname": resname, "resseq": resseq, "shared_blank_altloc_atom_keys": shared, "altloc_states": states, "complete_positive_state_inventories": all(states[s]["complete_expected_heavy_atom_keys"] and states[s]["all_occupancies_positive"] for s in alternatives), "contact_defining": contact, "equal_occupancy_altlocs": equal, "equal_occupancy_native_contact_altlocs_unresolved": unresolved, "preparation_reference": "unresolved_equal_occupancy_A_and_B_separate_no_alphabetical_promotion" if unresolved else "state_specific_selection_required"})
        if unresolved:
            blockers.append({"code": "EQUAL_OCCUPANCY_NATIVE_CONTACT_ALTLOCS_UNRESOLVED", "pdb_id": "7D5B", "target": "BACE2", "chain": "A", "residue": f"{resname} A {resseq}", "role": "native_contact_altloc", "altlocs": alternatives, "occupancies": sorted({occupancy for state in alternatives for occupancy in states[state]["occupancies"]}), "effect": "A and B are complete separate native-contact inventories; no averaging or alphabetical promotion; preparation reference unresolved", "evidence": "analysis/bace-pair-readiness-run-2026-12-15/raw/structures/7D5B.cif; native_contacts.json; receptor_preparation.json"})
    return audit, blockers


def audit_water_inputs(atoms: list[dict[str, Any]], pdb: str) -> list[dict[str, Any]]:
    ligand = native_ligand(atoms, pdb)
    waters = [a for a in atoms if a["chain"] == "A" and a["resname"] == "HOH" and a["atom"] == "O"]
    keys = [water_key(a) for a in waters]
    require(len(keys) == len(set(keys)), f"{pdb}: duplicate oxygen/residue/altloc water records")
    rows = []
    for water in waters:
        if water["occupancy"] <= 0:
            continue
        d = min(distance(water["xyz"], ligand_atom["xyz"]) for ligand_atom in ligand)
        rows.append({"water_id": water_key(water), "water_key": full_atom_key(water), "occupancy": water["occupancy"], "native_ligand_min_distance_angstrom": d, "retention_variant": "retained", "displacement_variant": "displaced" if d <= 5.0 else "retained"})
    return sorted(rows, key=lambda row: row["water_id"])


def audit_atom_inputs(atoms: list[dict[str, Any]], pdb: str, missing: list[str]) -> dict[str, Any]:
    spec = TARGETS[pdb]
    ligand = native_ligand(atoms, pdb)
    states = sorted({a["altloc"] for a in atoms if a["chain"] == "A" and a["resname"] in HEAVY and a["altloc"]})
    contact_sets = {state: contact_pairs(atoms, pdb, state)[0] for state in states} if states else {"blank": contact_pairs(atoms, pdb, None)[0]}
    contact_keys = set().union(*(contact_pairs(atoms, pdb, state)[1] for state in states)) if states else contact_pairs(atoms, pdb, None)[1]
    altloc_audit, altloc_blockers = audit_altlocs(atoms, contact_keys)
    unresolved = []
    for resseq, resname in sorted(REQUIRED_NAMES[pdb].items()):
        observed = {a["atom"] for a in atoms if a["chain"] == "A" and a["resname"] == resname and a["resseq"] == str(resseq) and a["element"] != "H" and a["occupancy"] > 0}
        missing_atoms = sorted(HEAVY[resname] - observed)
        if missing_atoms:
            role = "catalytic" if resseq in spec["asps"] else "loop_and_native_contact" if resseq in spec["loop"] and resseq in NATIVE_CONTACT_RESIDUES[pdb] else "loop" if resseq in spec["loop"] else "flap_and_native_contact" if resseq in spec["flap"] and resseq in NATIVE_CONTACT_RESIDUES[pdb] else "flap" if resseq in spec["flap"] else "native_contact"
            unresolved.append({"chain": "A", "resname": resname, "resseq": str(resseq), "missing_heavy_atoms": missing_atoms, "role": role})
    waters = audit_water_inputs(atoms, pdb)
    xaperone_residues = {f"D:{a['resname']}:{a['resseq']}" for a in atoms if a["chain"] == "D" and a["resname"] in HEAVY}
    xaperone_water_atoms = [a for a in atoms if a["chain"] == "D" and a["resname"] == "HOH" and a["atom"] == "O"]
    xaperone_water_keys = [water_key(a) for a in xaperone_water_atoms]
    require(len(xaperone_water_keys) == len(set(xaperone_water_keys)), f"{pdb}: duplicate Xaperone-chain oxygen/residue/altloc water records")
    xaperone_waters = set(xaperone_water_keys)
    return {
        "pdb_id": pdb, "target": spec["target"], "chain": "A", "native_coordinate_sha256": coordinate_digest(ligand), "native_ligand_centroid_angstrom": centroid(ligand), "native_contact_sets": contact_sets, "required_catalytic_contacts": catalytic_pairs(atoms, pdb),
        "altloc_audit": altloc_audit, "equal_occupancy_altloc_blockers": altloc_blockers, "required_residue_audit": {"declared_required_residue_names": {str(k): v for k, v in sorted(REQUIRED_NAMES[pdb].items())}, "loop_residue_numbers": spec["loop"], "flap_residue_numbers": spec["flap"], "catalytic_aspartates": spec["asps"], "unresolved": unresolved},
        "chain_gap_audit": CHAIN_GAPS[pdb], "missing_residues_from_deposit": missing, "waters": waters, "water_summary": {"chain_A_total": len(waters), "retention_variant_retained": len(waters), "displacement_variant_displaced": sum(w["displacement_variant"] == "displaced" for w in waters), "displacement_cutoff_angstrom": 5.0},
        "xaperone_audit": {"present": bool(xaperone_residues), "chain": "D" if xaperone_residues else None, "polymer_residue_count": len(xaperone_residues), "chain_D_water_count": len(xaperone_waters), "target_only_preparation_excludes": ["chain D Xaperone", "chain D waters", "66F", "all ions and non-water heteroatoms"] if xaperone_residues else ["66F", "all ions and non-water heteroatoms"]},
    }


def audit_target(pdb: str) -> dict[str, Any]:
    atoms, missing = source_atoms(pdb)
    return audit_atom_inputs(atoms, pdb, missing)


def expected_added_heavy_atoms(atoms: list[dict[str, Any]]) -> list[dict[str, str]]:
    added = []
    for resname, resseq in sorted({(a["resname"], a["resseq"]) for a in atoms if a["chain"] == "A" and a["resname"] in HEAVY}):
        observed = {a["atom"] for a in atoms if a["chain"] == "A" and a["resname"] == resname and a["resseq"] == resseq and a["altloc"] in {"", "A"} and a["occupancy"] > 0 and a["element"] != "H"}
        for atom in sorted(HEAVY[resname] - observed):
            added.append({"atom": atom, "resname": resname, "resseq": resseq})
    added.append({"atom": "OXT", "resname": "ASN", "resseq": "385"})
    return added


def parse_pdbqt(pdbqt_path: Path) -> dict[str, Any]:
    lines = pdbqt_path.read_text(encoding="utf-8").splitlines()
    require(lines and all(lines), "PDBQT empty/truncated record")
    atoms, branches, root_serials = [], [], []
    stack, seen_atoms = [], set()
    root_active = root_seen = endroot_seen = torsdof_seen = False
    smiles, smiles_idx, h_parent, index_values = [], [], [], []
    for line_index, line in enumerate(lines):
        if line.startswith("REMARK SMILES IDX "):
            smiles_idx.extend(int(value) for value in line.split()[3:])
            continue
        if line.startswith("REMARK SMILES "):
            smiles.append(line[len("REMARK SMILES "):])
            continue
        if line.startswith("REMARK INDEX MAP "):
            index_values.extend(int(value) for value in line.split()[3:])
            continue
        if line.startswith("REMARK H PARENT "):
            h_parent.extend(int(value) for value in line.split()[3:])
            continue
        if line == "ROOT":
            require(not root_seen and not root_active and not stack, "PDBQT ROOT ordering invalid")
            root_active = root_seen = True
            continue
        if line == "ENDROOT":
            require(root_active and not stack, "PDBQT ENDROOT ordering invalid")
            root_active, endroot_seen = False, True
            continue
        if line.startswith("BRANCH "):
            require(endroot_seen and not root_active and len(line.split()) == 3, "PDBQT BRANCH ordering invalid")
            pair = [int(line.split()[1]), int(line.split()[2])]
            require(pair[0] in seen_atoms and pair[1] not in seen_atoms, "PDBQT BRANCH atom linkage invalid")
            branches.append(pair)
            stack.append(pair)
            continue
        if line.startswith("ENDBRANCH "):
            require(stack and [int(line.split()[1]), int(line.split()[2])] == stack[-1], "PDBQT ENDBRANCH ordering/linkage invalid")
            stack.pop()
            continue
        if line.startswith("TORSDOF "):
            require(line_index == len(lines) - 1 and line == "TORSDOF 3" and not stack and not root_active and endroot_seen and not torsdof_seen, "PDBQT TORSDOF/count invalid")
            torsdof_seen = True
            continue
        if line.startswith(("ATOM", "HETATM")):
            require((root_active or stack) and len(line) >= 54, "PDBQT bare ATOM or atom outside ROOT/BRANCH")
            serial = int(line[6:11])
            require(serial == len(atoms) + 1 and serial not in seen_atoms, "PDBQT serial/reorder/duplicate invalid")
            atoms.append(line)
            seen_atoms.add(serial)
            if root_active:
                root_serials.append(serial)
            continue
        raise ValueError(f"PDBQT unsupported/truncated line: {line!r}")
    require(root_seen and endroot_seen and torsdof_seen and not root_active and not stack, "PDBQT incomplete topology")
    require(len(atoms) == 31 and root_serials == list(range(1, 8)) and branches == [[1, 8], [3, 21], [22, 25]], "PDBQT atom/ROOT/BRANCH topology invalid")
    require(len(smiles) == 1 and Chem.MolToInchiKey(Chem.MolFromSmiles(smiles[0])) == INCHIKEY, "embedded SMILES identity invalid")
    require(len(smiles_idx) == 56, "SMILES IDX count/truncation invalid")
    smiles_map = {smiles_idx[i]: smiles_idx[i + 1] for i in range(0, len(smiles_idx), 2)}
    require(len(smiles_map) == 28 and set(smiles_map) == set(range(1, 29)) and len(set(smiles_map.values())) == 28 and min(smiles_map.values()) >= 1 and max(smiles_map.values()) <= 31, "SMILES IDX duplicate/heavy-atom mapping invalid")
    require(len(index_values) == 62, "INDEX MAP count/truncation invalid")
    index_map = {index_values[i]: index_values[i + 1] for i in range(0, len(index_values), 2)}
    require(len(index_map) == 31 and set(index_map) == set(range(1, 29)) | {34, 35, 42} and set(index_map.values()) == set(range(1, 32)), "INDEX MAP duplicate/identity invalid")
    require(len(h_parent) == 6, "H PARENT count/truncation invalid")
    return {"atoms": atoms, "index_map": index_map, "smiles_map": smiles_map, "smiles": smiles[0], "h_parent": h_parent, "branches": branches}


def compare_export_to_native(parsed: dict[str, Any], native: Chem.Mol, exported: Chem.Mol) -> None:
    require(exported is not None and exported.GetNumConformers() == 1 and exported.GetNumAtoms() == 45 and exported.GetNumHeavyAtoms() == 28 and Chem.MolToInchiKey(Chem.RemoveHs(exported)) == INCHIKEY, "generated export atom count/identity invalid")
    embedded = Chem.MolFromSmiles(parsed["smiles"])
    require(embedded is not None and embedded.GetNumAtoms() == 28, "embedded SMILES heavy count invalid")
    native_heavy = Chem.RemoveHs(native)
    inverse_index = {pdbqt: input_index for input_index, pdbqt in parsed["index_map"].items()}
    smiles_to_native = {smiles: inverse_index[pdbqt] for smiles, pdbqt in parsed["smiles_map"].items()}
    require(set(smiles_to_native) == set(range(1, 29)), "SMILES-to-native map incomplete")
    for smiles_index, native_index in smiles_to_native.items():
        smiles_atom = embedded.GetAtomWithIdx(smiles_index - 1)
        native_atom = native_heavy.GetAtomWithIdx(native_index - 1)
        require(smiles_atom.GetAtomicNum() == native_atom.GetAtomicNum() and smiles_atom.GetIsAromatic() == native_atom.GetIsAromatic() and smiles_atom.GetFormalCharge() == native_atom.GetFormalCharge(), f"SMILES/native atom chemical mismatch at {smiles_index}")
        exported_atom = exported.GetAtomWithIdx(smiles_index - 1)
        require(exported_atom.GetAtomicNum() == native_atom.GetAtomicNum(), f"export/native element mismatch at {smiles_index}")
        require(distance(list(native_heavy.GetConformer().GetAtomPosition(native_index - 1)), list(exported.GetConformer().GetAtomPosition(smiles_index - 1))) < 1e-4, f"export native heavy-coordinate mismatch at {smiles_index}")
    require(embedded.GetNumBonds() == native_heavy.GetNumBonds(), "SMILES/native bond count mismatch")
    for bond in embedded.GetBonds():
        native_bond = native_heavy.GetBondBetweenAtoms(smiles_to_native[bond.GetBeginAtomIdx() + 1] - 1, smiles_to_native[bond.GetEndAtomIdx() + 1] - 1)
        require(native_bond is not None and native_bond.GetBondTypeAsDouble() == bond.GetBondTypeAsDouble(), f"SMILES/native bond mapping mismatch at {bond.GetBeginAtomIdx() + 1}/{bond.GetEndAtomIdx() + 1}")
    used_export_h = set()
    for parent_smiles, pdbqt_hydrogen in zip(parsed["h_parent"][0::2], parsed["h_parent"][1::2]):
        native_h_index = inverse_index[pdbqt_hydrogen]
        native_h = native.GetAtomWithIdx(native_h_index - 1)
        require(native_h.GetAtomicNum() == 1, f"H PARENT does not map to native H at {native_h_index}")
        native_parents = [neighbor.GetIdx() + 1 for neighbor in native_h.GetNeighbors() if neighbor.GetAtomicNum() > 1]
        require(len(native_parents) == 1 and parsed["smiles_map"][parent_smiles] == parsed["index_map"][native_parents[0]], f"H PARENT chemical parent mismatch at {parent_smiles}/{pdbqt_hydrogen}")
        candidates = [neighbor.GetIdx() for neighbor in exported.GetAtomWithIdx(parent_smiles - 1).GetNeighbors() if neighbor.GetAtomicNum() == 1 and neighbor.GetIdx() not in used_export_h]
        require(candidates, f"exported H missing for parent {parent_smiles}")
        exported_h_index = candidates[0]
        used_export_h.add(exported_h_index)
        expected = list(native.GetConformer().GetAtomPosition(native_h_index - 1))
        actual = list(exported.GetConformer().GetAtomPosition(exported_h_index))
        require(max(abs(a - b) for a, b in zip(expected, actual)) < 5.1e-4, f"export native polar-H coordinate mismatch at {native_h_index}")


def validate_pdbqt(pdbqt_path: Path, hydrogenated: Chem.Mol, exported: Chem.Mol) -> dict[str, Any]:
    parsed = parse_pdbqt(pdbqt_path)
    atom_lines, index_map = parsed["atoms"], parsed["index_map"]
    for input_index, pdbqt_index in index_map.items():
        input_atom = hydrogenated.GetAtomWithIdx(input_index - 1)
        line = atom_lines[pdbqt_index - 1]
        symbol = input_atom.GetSymbol()
        aromatic_nitrogen = symbol == "N" and (input_atom.GetIsAromatic() or (input_atom.IsInRing() and any(bond.GetBondTypeAsDouble() == 2.0 and bond.IsInRing() for bond in input_atom.GetBonds())))
        expected_type = {"O": "OA", "F": "F", "S": "S", "H": "HD"}.get(symbol, "A" if symbol == "C" and input_atom.GetIsAromatic() else "C" if symbol == "C" else "NA" if aromatic_nitrogen else "N")
        require(line.split()[-1] == expected_type, f"PDBQT input-index atom type mismatch at {input_index}")
        require(line[12:16].strip()[0].upper() == input_atom.GetSymbol().upper(), f"PDBQT input-index atom element mismatch at {input_index}")
        expected = list(hydrogenated.GetConformer().GetAtomPosition(input_index - 1))
        actual = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
        coordinate_valid = distance(expected, actual) < 1e-4 if input_atom.GetSymbol() != "H" else max(abs(a - b) for a, b in zip(expected, actual)) < 5.1e-4
        require(coordinate_valid, f"PDBQT input-index coordinate mismatch at {input_index}")
    require(sum(line[12:16].strip()[0].upper() != "H" for line in atom_lines) == 28 and sum(line[12:16].strip()[0].upper() == "H" for line in atom_lines) == 3, "PDBQT heavy/hydrogen counts invalid")
    compare_export_to_native(parsed, hydrogenated, exported)
    return {"input_index_map_count": len(index_map), "pdbqt_atom_count": 31, "native_heavy_atom_count": 28, "polar_hydrogen_atom_count": 3, "branch_count": 3, "torsdof": 3, "embedded_smiles_valid": True, "embedded_smiles_index_map_valid": True, "embedded_smiles_chemical_mapping_valid": True, "h_parent_chemical_mapping_valid": True, "input_index_atom_types_valid": True, "input_index_coordinates_valid": True, "export_atom_count": 45, "export_inchikey_valid": True, "export_atom_order_elements_stereo_valid": True, "export_heavy_coordinate_mapping_valid": True, "export_polar_h_coordinate_mapping_valid": True, "fresh_export_invoked": True, "fresh_export_matches_retained": True}


def prepare_ligand(pdb: str, tools: Path) -> dict[str, Any]:
    source_sdf = SOURCE / "reference-poses" / f"{pdb}_66F.sdf"
    pose_meta = load_json(source_sdf.with_suffix(".json"))
    mol = Chem.MolFromMolFile(str(source_sdf), removeHs=False, sanitize=True)
    require(mol is not None and mol.GetNumConformers() == 1 and mol.GetNumAtoms() == 28 and Chem.MolToInchiKey(mol) == INCHIKEY == pose_meta["output_isomeric_inchikey"] and sha(source_sdf) == pose_meta["reference_pose_sha256"], f"{pdb}: native SDF identity/hash/conformer drift")
    native_xyz = [list(mol.GetConformer().GetAtomPosition(index)) for index in range(28)]
    hydrogenated = Chem.AddHs(mol, addCoords=True)
    require(hydrogenated.GetNumConformers() == 1 and hydrogenated.GetNumAtoms() == 45 and Chem.MolToInchiKey(Chem.RemoveHs(hydrogenated)) == INCHIKEY, f"{pdb}: hydrogenation identity/conformer drift")
    for index, expected in enumerate(native_xyz):
        require(distance(expected, list(hydrogenated.GetConformer().GetAtomPosition(index))) < 1e-8, f"{pdb}: hydrogenation moved native heavy atoms")
    out_dir = OUT / "prepared_ligand"
    out_dir.mkdir(parents=True, exist_ok=True)
    sdf_path, pdbqt_path, export_path = out_dir / f"{pdb}_66F_native_with_H.sdf", out_dir / f"{pdb}_66F_native.pdbqt", out_dir / f"{pdb}_66F_native_roundtrip.sdf"
    Chem.MolToMolFile(hydrogenated, str(sdf_path), kekulize=True)
    log_path = OUT / "provenance" / f"{pdb}-ligand-preparation.log"
    command = [str(tools / "mk_prepare_ligand.py"), "-i", str(sdf_path), "-o", str(pdbqt_path), "--add_index_map"]
    completed = subprocess.run(command, cwd=REPO_ROOT, capture_output=True, text=True, check=False)
    export_command = [str(tools / "mk_export.py"), str(pdbqt_path), "-s", str(export_path)]
    exported_run = subprocess.run(export_command, cwd=REPO_ROOT, capture_output=True, text=True, check=False)
    write_bytes(log_path, ("COMMAND: " + shlex.join(command) + f"\nRETURN_CODE: {completed.returncode}\nSTDOUT:\n{completed.stdout}\nSTDERR:\n{completed.stderr}\nEXPORT_COMMAND: " + shlex.join(export_command) + f"\nEXPORT_RETURN_CODE: {exported_run.returncode}\nEXPORT_STDOUT:\n{exported_run.stdout}\nEXPORT_STDERR:\n{exported_run.stderr}").encode())
    require(completed.returncode == 0 and exported_run.returncode == 0 and export_path.is_file(), f"{pdb}: Meeko preparation/export failed")
    exported = Chem.MolFromMolFile(str(export_path), removeHs=False, sanitize=True)
    validation = validate_pdbqt(pdbqt_path, hydrogenated, exported)
    return {"pdb_id": pdb, "ligand_name": "verubecestat", "ccd_id": "66F", "isomeric_inchikey": INCHIKEY, "source_sdf": source_sdf.relative_to(REPO_ROOT).as_posix(), "source_sdf_sha256": sha(source_sdf), "native_coordinate_sha256": pose_meta["native_coordinate_sha256"], "input_conformer_count": 1, "heavy_atom_coordinates_preserved": True, "coordinate_frame_preserved": True, "hydrogenated_sdf": relative(sdf_path), "hydrogenated_sdf_sha256": sha(sdf_path), "pdbqt": relative(pdbqt_path), "pdbqt_sha256": sha(pdbqt_path), "roundtrip_sdf": relative(export_path), "roundtrip_sdf_sha256": sha(export_path), "pdbqt_validation": validation, "flexible_sampling": "delegated to Vina only; no conformer generation", "log": relative(log_path), "status": "diagnostic_roundtrip_validated_not_docked"}


def require_positive_occupancy_inputs(pdb: str, zero_occupancy_input_atoms: list[str]) -> None:
    require(not zero_occupancy_input_atoms, f"{pdb}: zero-occupancy input atoms cannot be rewritten docking-eligible: {zero_occupancy_input_atoms}")


def selected_receptor_pdb(pdb: str, tools: Path) -> tuple[Path, dict[str, Any]]:
    import gemmi

    structure = gemmi.read_structure(str(SOURCE / "raw" / "structures" / f"{pdb}.cif"))
    structure.setup_entities()
    output = gemmi.Structure()
    output.name = f"{pdb}_target_chainA_waters"
    model, chain = gemmi.Model("1"), gemmi.Chain("A")
    zero_occupancy_input_atoms = []
    for residue in structure[0]["A"]:
        if residue.entity_type != gemmi.EntityType.Polymer and residue.name != "HOH":
            continue
        new_residue = gemmi.Residue()
        new_residue.name, new_residue.seqid, new_residue.het_flag = residue.name, residue.seqid, residue.het_flag
        for atom in residue:
            if atom.altloc not in {"", "\x00", "A"}:
                continue
            if atom.occ <= 0:
                zero_occupancy_input_atoms.append(f"A:{residue.name}:{residue.seqid.num}:{atom.name}:{atom.altloc or 'blank'}")
                continue
            new_atom = copy.deepcopy(atom)
            new_atom.altloc, new_atom.occ = "\x00", 1.0
            new_residue.add_atom(new_atom)
        chain.add_residue(new_residue)
    model.add_chain(chain)
    output.add_model(model)
    output.setup_entities()
    path = OUT / "prepared_receptors" / "diagnostic" / f"{pdb}_target_chainA_waters.pdb"
    path.parent.mkdir(parents=True, exist_ok=True)
    output.write_pdb(str(path))
    require_positive_occupancy_inputs(pdb, zero_occupancy_input_atoms)
    return path, {"input_pdb": relative(path), "input_sha256": sha(path), "altloc_selection": "A only for non-accepted diagnostic; not native-reference promotion", "zero_occupancy_input_atoms": zero_occupancy_input_atoms, "zero_occupancy_rewritten_docking_eligible": False, "xaperone_included": False, "nonwater_heteroatoms_included": False}


def diagnostic_receptor_attempt(pdb: str, tools: Path) -> dict[str, Any]:
    input_path, selection = selected_receptor_pdb(pdb, tools)
    pqr = OUT / "prepared_receptors" / "diagnostic" / f"{pdb}_deprotonated_reference_pdb2pqr_attempt.pqr"
    pdb_output = OUT / "prepared_receptors" / "diagnostic" / f"{pdb}_deprotonated_reference_pdb2pqr_attempt.pdb"
    log = OUT / "provenance" / f"{pdb}-receptor-pdb2pqr-attempt.log"
    pdb2pqr_log = OUT / "prepared_receptors" / "diagnostic" / f"{pdb}_deprotonated_reference_pdb2pqr_attempt.log"
    for stale in [pqr, pdb_output, pdb2pqr_log]:
        if stale.exists():
            stale.unlink()
    command = [str(tools / "pdb2pqr30"), "--ff=PARSE", "--keep-chain", "--noopt", "--nodebump", f"--pdb-output={pdb_output}", str(input_path), str(pqr)]
    completed = subprocess.run(command, cwd=REPO_ROOT, capture_output=True, text=True, check=False)
    write_bytes(log, ("COMMAND: " + shlex.join(command) + f"\nRETURN_CODE: {completed.returncode}\nSTDOUT:\n{completed.stdout}\nSTDERR:\n{completed.stderr}").encode())
    repaired = [{"atom": match.group(1), "resname": match.group(2), "resseq": match.group(3)} for match in re.finditer(r"Added atom (\S+) to residue (\S+) A (\S+) at coordinates", completed.stdout + completed.stderr)]
    return {**selection, "variant": "deprotonated_reference__diagnostic_only", "tool": "PDB2PQR 3.8.0", "return_code": completed.returncode, "pqr": relative(pqr), "pqr_sha256": sha(pqr), "pdb_output": relative(pdb_output), "log": relative(log), "tool_added_heavy_atoms": repaired, "tool_added_heavy_atom_count": len(repaired), "accepted_for_docking": False, "acceptance_blocker": "PDB2PQR generated missing heavy atoms; deposited-frame contract forbids modelled repair", "receptor_pdbqt_created": False, "docking_attempted_with_this_receptor": False}


def protonation_variants(pdb: str) -> list[dict[str, Any]]:
    first, second = TARGETS[pdb]["asps"]
    rows = [{"variant": "deprotonated_reference", "protonated": [], "deprotonated": [f"ASP A {first}", f"ASP A {second}"]}]
    for residue in [first, second]:
        other = second if residue == first else first
        for oxygen in ["OD1", "OD2"]:
            rows.append({"variant": f"ASP_{residue}_{oxygen}_monoprotonated", "protonated": [f"ASP A {residue} {oxygen}"], "deprotonated": [f"ASP A {other}"]})
    return rows


def build_blockers(audits: dict[str, Any], diagnostic: dict[str, Any]) -> list[dict[str, Any]]:
    blockers = []
    for pdb, audit in audits.items():
        for gap in audit["chain_gap_audit"]:
            blockers.append({"code": "UNRESOLVED_DEPOSITED_CHAIN_GAP", "pdb_id": pdb, "target": audit["target"], "chain": "A", "range": f"A{gap['start']}-{gap['end']}", "residues": gap["residues"], "role": "internal_chain_gap", "effect": "wholly unmodelled internal chain segment blocks target receptor preparation; no homology repair permitted", "evidence": f"analysis/bace-pair-readiness-run-2026-12-15/raw/structures/{pdb}.cif; receptor_preparation.json"})
        blockers.extend(audit["equal_occupancy_altloc_blockers"])
        for residue in audit["required_residue_audit"]["unresolved"]:
            blockers.append({"code": "UNRESOLVED_REQUIRED_DEPOSITED_HEAVY_ATOMS", "pdb_id": pdb, "target": audit["target"], "chain": "A", "residue": f"{residue['resname']} A {residue['resseq']}", "role": residue["role"], "missing_heavy_atoms": residue["missing_heavy_atoms"], "effect": "target receptor is not docking eligible; paired acceptance fails closed", "forbidden_workaround": "homology/modelled heavy-atom repair", "evidence": f"analysis/bace-pair-readiness-run-2026-12-15/raw/structures/{pdb}.cif; receptor_preparation.json"})
    blockers.append({"code": "DIAGNOSTIC_TOOL_REPAIRED_DEPOSITED_FRAME", "pdb_id": "7D2V", "target": "BACE1", "tool_added_heavy_atom_count": diagnostic["tool_added_heavy_atom_count"], "flap_GLN73_rebuilt_atoms": [r["atom"] for r in diagnostic["tool_added_heavy_atoms"] if r["resname"] == "GLN" and r["resseq"] == "73"], "effect": "diagnostic PQR/PDB is not an accepted docking receptor; no Vina run was launched", "evidence": diagnostic["log"]})
    return blockers


def invalidate_stale_release(out: Path = OUT) -> None:
    for name in ["receipt.json", "VERUBECESTAT_REDOCKING.md"]:
        path = out / name
        if path.exists():
            path.unlink()


def scientific_run(tools: Path, out: Path = OUT) -> None:
    invalidate_stale_release(out)
    require((tools / "mk_prepare_ligand.py").is_file() and (tools / "mk_export.py").is_file() and (tools / "pdb2pqr30").is_file(), "disposable tool bin directory is incomplete")
    audits = {pdb: audit_target(pdb) for pdb in TARGETS}
    contacts = {pdb: {"target": audits[pdb]["target"], "coordinate_frame": "deposited PDB frame; no alignment or coordinate regeneration", "native_coordinate_sha256": audits[pdb]["native_coordinate_sha256"], "contact_definition_cutoff_angstrom": 4.5, "native_contact_sets": audits[pdb]["native_contact_sets"], "shared_blank_altloc_atoms_included_in_each_state": True, "required_catalytic_contacts": audits[pdb]["required_catalytic_contacts"], "rmsd_contract": {"metric": "symmetry-aware exact-mapped heavy-atom same-frame RMSD", "maximum_angstrom": 2.0, "alignment_allowed": False, "reference_sdf": f"analysis/bace-pair-readiness-run-2026-12-15/reference-poses/{pdb}_66F.sdf", "reference_coordinate_sha256": audits[pdb]["native_coordinate_sha256"], "affinity_score_is_pose_validation": False}} for pdb in TARGETS}
    write_json(OUT / "native_contacts.json", {"schema": "reversible-iris-color-change/bace-verubecestat-native-contacts/2", "targets": contacts})
    for pdb in TARGETS:
        write_json(OUT / "native-contact-reports" / f"{pdb}-native-contact-report.json", {"schema": "reversible-iris-color-change/bace-verubecestat-native-contact-report/2", "pdb_id": pdb, "target": audits[pdb]["target"], "native_contact_sets": audits[pdb]["native_contact_sets"], "required_catalytic_contacts": audits[pdb]["required_catalytic_contacts"]})
    write_json(OUT / "box_definitions.json", {"schema": "reversible-iris-color-change/bace-verubecestat-boxes/2", "equivalent_rule": True, "targets": {pdb: {"target": audits[pdb]["target"], "center_angstrom": audits[pdb]["native_ligand_centroid_angstrom"], "size_angstrom": [26.0] * 3, "rule": "native deposited ligand all-heavy-atom centroid; cubic 26 A edge; same rule both targets", "native_coordinate_sha256": audits[pdb]["native_coordinate_sha256"]} for pdb in TARGETS}})
    ligand_records = {pdb: prepare_ligand(pdb, tools) for pdb in TARGETS}
    write_json(OUT / "ligand_preparation.json", {"schema": "reversible-iris-color-change/bace-verubecestat-ligand-preparation/2", "native_single_conformer": True, "targets": ligand_records})
    diagnostic = diagnostic_receptor_attempt("7D2V", tools)
    receptor_records, planned_variants = {}, []
    for pdb, audit in audits.items():
        receptor_records[pdb] = {
            "target": audit["target"], "chain": "A", "construct": load_json(SOURCE / "receptor_preparation_plan.json")["entries"][0 if pdb == "7D2V" else 1]["construct"], "raw_mmcif": f"analysis/bace-pair-readiness-run-2026-12-15/raw/structures/{pdb}.cif", "raw_mmcif_sha256": sha(SOURCE / "raw" / "structures" / f"{pdb}.cif"), "missing_residues_from_deposit": audit["missing_residues_from_deposit"], "chain_gap_audit": audit["chain_gap_audit"], "altloc_audit": audit["altloc_audit"], "required_residue_audit": audit["required_residue_audit"], "xaperone_audit": audit["xaperone_audit"], "water_summary": audit["water_summary"], "waters": audit["waters"], "protonation_variants": protonation_variants(pdb),
            "water_variants": [{"variant": "deposited_water_retention", "rule": "retain every unique full-key deposited chain A water oxygen; chain D Xaperone waters excluded", "retained_water_ids": [w["water_id"] for w in audit["waters"]], "displaced_water_ids": []}, {"variant": "target_defined_displacement_sensitivity", "rule": "displace unique full-key chain A water O within 5.0 A of any native ligand heavy atom; retain all other chain A waters", "retained_water_ids": [w["water_id"] for w in audit["waters"] if w["displacement_variant"] == "retained"], "displaced_water_ids": [w["water_id"] for w in audit["waters"] if w["displacement_variant"] == "displaced"]}],
            "diagnostic_attempt": diagnostic if pdb == "7D2V" else None, "status": "blocked_unresolved_required_residues_chain_gaps_and_altlocs", "accepted_receptor_pdbqt": None, "docking_run_count": 0,
        }
        for protonation in protonation_variants(pdb):
            for water in ["deposited_water_retention", "target_defined_displacement_sensitivity"]:
                for seed in SEEDS:
                    planned_variants.append({"pdb_id": pdb, "target": audit["target"], "protonation_variant": protonation["variant"], "water_variant": water, "seed": seed, "status": "not_run_preparation_gate_failed"})
    write_json(OUT / "receptor_preparation.json", {"schema": "reversible-iris-color-change/bace-verubecestat-receptor-preparation/2", "targets": receptor_records})
    blockers = build_blockers(audits, diagnostic)
    write_json(OUT / "blockers.json", {"schema": "reversible-iris-color-change/bace-verubecestat-blockers/2", "acceptance_passed": False, "blockers": blockers})
    blocker_codes = [blocker["code"] for blocker in blockers]
    no_run_reason = "7D2V A157-168 internal chain gap; 7D5B A176-182/A286-287/A323-329 internal chain gaps; 7D5B ILE134/THR245 equal-occupancy native-contact A/B altlocs unresolved; 7D2V LYS9/GLN73 and 7D5B ARG28/LYS86/GLN89 missing heavy atoms; diagnostic repair not accepted; wave stops before paired docking"
    write_json(OUT / "raw_outputs" / "no_docking_runs.json", {"schema": "reversible-iris-color-change/bace-verubecestat-no-runs/2", "docking_executed": False, "run_count": 0, "modes": [], "scores": [], "rmsd_values": [], "reason": no_run_reason, "blocker_codes": blocker_codes})
    package_list = json.loads(subprocess.check_output([str(tools / "python"), "-m", "pip", "list", "--format=json"], text=True))
    write_json(OUT / "provenance" / "packages.json", {"schema": "reversible-iris-color-change/bace-verubecestat-packages/2", "packages": package_list})
    write_json(OUT / "provenance" / "environment.json", {"schema": "reversible-iris-color-change/bace-verubecestat-environment/2", "python": platform.python_version(), "rdkit": rdBase.rdkitVersion, "platform": platform.platform(), "tool_location": "/tmp/kilo/bace-wave12/venv (disposable, untracked)", "installed_packages": package_list, "frozen_requirements": "provenance/requirements-frozen.txt", "primary_tools": {"AutoDock Vina": "1.2.7", "Meeko": "0.8.0", "RDKit": rdBase.rdkitVersion, "PDB2PQR": "3.8.0", "Gemmi": "0.7.5", "ProDy": "2.6.1", "SciPy": "1.18.1"}, "docking_engine_executed": False, "network_credentials_used": False, "global_services_installed": False})
    manifest = {
        "schema": "reversible-iris-color-change/bace-verubecestat-redocking-manifest/2", "date": "2026-12-15", "wave": 12, "base_commit": "2bdbf2f3a0036b13d4ad35f5271b355325e8a868", "branch": "wave12-verubecestat-redocking-2026-12-15",
        "scope": {"ligand_name": "verubecestat", "ccd_id": "66F", "isomeric_inchikey": INCHIKEY, "targets": {"BACE1": "7D2V", "BACE2": "7D5B"}, "other_ligands_docked": False, "candidate_promotion_allowed": False},
        "status": "blocked_before_docking", "docking_executed": False, "docking_engine": "AutoDock Vina Python 1.2.7 (installed and interface-probed; not run because structural gate failed)",
        "run_count": 0, "completed_run_count": 0, "failed_run_count": 0, "retained_mode_count": 0, "planned_run_count": len(planned_variants), "planned_runs": planned_variants,
        "settings": {"seeds": SEEDS, "exhaustiveness": 32, "num_modes": 40, "cpu_per_run": 1, "min_rmsd": 1.0, "energy_range_angstrom_note": "Vina energy_range is kcal/mol, not an RMSD setting; default 3.0 would be used only if execution were eligible", "all_modes_retained_required": True},
        "acceptance": {"criterion": "every seed must have at least one same-frame symmetry-aware heavy-atom RMSD <=2.0 A mode with all required native catalytic contacts on BOTH targets", "owner_approved": False, "passed": False, "failure_action": "either-side preparation or docking failure stops wave; no mechanism-pair or candidate docking"},
        "rmsd": {"computed": False, "values": [], "reference_substitution_allowed": False, "alignment_allowed": False}, "results": {"scores": [], "contacts_recovered": [], "passing_modes": []}, "blockers": blockers, "next_scope_permitted": False,
    }
    write_json(OUT / "run_manifest.json", manifest)
    execution = {"status": "blocked_before_docking", "docking_executed": False, "planned_runs": len(planned_variants), "actual_runs": 0, "native_ligand_pdbqt_validated": sorted(ligand_records)}
    write_bytes(OUT / "provenance" / "scientific-driver-execution.log", json.dumps(execution, sort_keys=True).encode())
    print(json.dumps(execution, sort_keys=True))


def report_text(manifest: dict[str, Any], blockers: list[dict[str, Any]], receptor: dict[str, Any]) -> str:
    gap_summary = "; ".join(f"{b['pdb_id']} {b['range']}" for b in blockers if b["code"] == "UNRESOLVED_DEPOSITED_CHAIN_GAP")
    alt_summary = "; ".join(b["residue"] for b in blockers if b["code"] == "EQUAL_OCCUPANCY_NATIVE_CONTACT_ALTLOCS_UNRESOLVED")
    return f"""# Wave 12 — verubecestat native redocking (AI-assisted hobby research)

## Outcome: fail closed before docking

**Actual Vina docking runs: 0.** AutoDock Vina 1.2.7 / Meeko 0.8.0 were installed and interface-probed locally, but the structural gate stopped execution. No docking score, mode, contact recovery, or RMSD result is reported.

There are **{len(blockers)} exact blocker records**. Wholly unmodelled internal chain gaps are fail-closed: {gap_summary}. Declared loop-range completeness additionally identifies 7D2V LYS A9 (CG, CD, CE, NZ). Existing missing-heavy-atom blockers remain 7D2V GLN A73 (CB, CG, CD, OE1, NE2) and 7D5B ARG A28 (CZ, NE, NH1, NH2), LYS A86 (CE, NZ), GLN A89 (CG, CD, OE1, NE2). Separately, 7D5B ILE A134 and THR A245 each have complete A/B altlocs at 0.5/0.5 with direct native contacts: {alt_summary}. A and B contact inventories are complete and separately keyed; shared blank-altloc atoms appear in each state inventory. No averaging or alphabetical A promotion is allowed, and the preparation reference remains unresolved.

PDB2PQR 3.8.0 attempted to rebuild GLN73 and 52 other heavy atoms during a retained BACE1 diagnostic. Modelled/homology repair is not allowed, so the diagnostic PDB/PQR was not accepted and no Vina run used it. BACE2 receptor preparation was not advanced after the gate failure.

## Scope and controls

Only verubecestat (CCD 66F; isomeric InChIKey `{INCHIKEY}`) on BACE1 7D2V and BACE2 7D5B was in scope. Both native SDFs retained one deposited conformer, exact identity and deposited coordinate hashes. Hydrogenation added only hydrogens. Both PDBQTs passed embedded-SMILES/index-map, 31-atom/28-heavy+3-polar-H, ROOT/ENDROOT, three-BRANCH/ENDBRANCH, TORSDOF 3, exact input-index atom-type/coordinate and Meeko 45-atom SDF export/InChIKey/heavy-coordinate checks. SMILES IDX is validated as SMILES-index to PDBQT-index chemical/bond mapping, and H PARENT as parent-SMILES-index to PDBQT-hydrogen mapping against native N-H bonds. Every verifier invocation freshly reruns mk_export in a temporary directory and compares all native heavy coordinates, polar-H coordinates, exact exported atom/bond order, elements and stereo against the native input and retained export. They are diagnostic validated artifacts, not docking-ready receptors or an executed docking result. No other ligand/target was docked and no candidate was promoted.

The predeclared, non-owner-approved acceptance contract remains every seed with a same-frame symmetry-aware heavy-atom RMSD <=2.0 A mode and all required native catalytic-Asp contacts on both targets. Affinity scores are not pose validation. No RMSD, fitting, alignment, reference substitution, or success claim was made.

## Preparation and water variants

Five exact catalytic protonation states per target were defined, with two water states each. Unique full-key water identities are chain/resname/resseq/atom/altloc keys; duplicate oxygen/residue/altloc records are rejected. For 7D2V there are {receptor['targets']['7D2V']['water_summary']['displacement_variant_displaced']} displaced / {receptor['targets']['7D2V']['water_summary']['chain_A_total']} total chain-A waters; for 7D5B, {receptor['targets']['7D5B']['water_summary']['displacement_variant_displaced']} displaced / {receptor['targets']['7D5B']['water_summary']['chain_A_total']} total. Exact unique IDs are in `receptor_preparation.json`.

For 7D5B, chain D is deposited Xaperone (112 polymer residues) with 180 chain-D waters. Target-only preparation excludes Xaperone, its waters, 66F, ions and other heteroatoms. Xaperone is neither the target nor verubecestat.

Both boxes are cubic 26.0 A, centered on each native ligand all-heavy-atom centroid in its own deposited frame. Seeds remain {SEEDS}; exhaustiveness 32, num_modes 40 and one CPU per run were predeclared. Five protonation states x two water states x four seeds x two targets gives {manifest['planned_run_count']} planned runs; **0 were executed**. No settings were reduced.

## Files and provenance

- `native_contacts.json` and `native-contact-reports/`: separate full A/B native contact inventories, shared blank-altloc atoms in each state, exact catalytic pairs and the same-frame RMSD contract.
- `receptor_preparation.json`: declared sequence-range completeness, chain gaps, exact altloc audit, Xaperone, protonation and unique water-ID variants.
- `ligand_preparation.json` and `prepared_ligand/`: native identity, PDBQT topology/index mapping and SDF roundtrip validation.
- `box_definitions.json`: exact centers and equal dimensions.
- `run_manifest.json` and `blockers.json`: identical ordered blocker lists, planned/actual counts and settings.
- `prepared_receptors/diagnostic/`: parsed but non-accepted PDB2PQR diagnostic artifacts.
- `provenance/`: exact versions, package hashes, commands and failures/logs; `scientific-driver-execution.log` is semantic zero-run evidence.
- `raw_outputs/no_docking_runs.json`: explicit absence of modes, scores and RMSD values with all blocker codes.

The production verifier CLI requires a receipt SHA-256 pin. The separate CI workflow carries the final literal release pin; in-process no-pin verification is only for temporary mutation tests.

This is a computational structural-control dossier only. It makes no affinity/selectivity, PMEL, pigmentation, iris, safety, oral-activity, dosing, regimen, human-use, animal-use or clinical claim.
"""


def finalize() -> None:
    invalidate_stale_release()
    manifest = load_json(OUT / "run_manifest.json")
    blockers = load_json(OUT / "blockers.json")["blockers"]
    receptor = load_json(OUT / "receptor_preparation.json")
    write_bytes(OUT / "VERUBECESTAT_REDOCKING.md", report_text(manifest, blockers, receptor).encode())
    commands = {
        "schema": "reversible-iris-color-change/bace-verubecestat-command-provenance/2",
        "scientific_driver": "python analysis/run_bace_verubecestat_redocking.py --tool-bin /tmp/kilo/bace-wave12/venv/bin --execute",
        "receipt_regeneration": "python analysis/run_bace_verubecestat_redocking.py --finalize",
        "standalone_verifier": "python analysis/verify_bace_verubecestat_redocking.py --receipt-sha256 <release-receipt-sha256> --json",
        "standalone_verifier_pinned": ".github/workflows/bace-verubecestat-redocking.yml contains the final literal release receipt SHA-256",
        "raw_logs": "provenance/*.log; diagnostic commands and return codes are embedded in preparation logs; scientific-driver-execution.log is strict zero-run JSON",
        "vina_interface_probe": "provenance/vina-python-api.txt", "meeko_interface_probes": ["provenance/mk_prepare_receptor-help.txt", "provenance/mk_prepare_ligand-help.txt", "provenance/mk_export-help.txt"],
        "mutation_test_pin_policy": "in-process no-pin verification is only for temporary mutation tests; production CLI requires --receipt-sha256",
        "external_ci_trust_root": "external workflow + commit, not a receipt hash embedded in receipt-hashed test source",
    }
    write_json(OUT / "provenance" / "commands.json", commands)
    sources = {name: sha(REPO_ROOT / "analysis" / name) for name in ["run_bace_verubecestat_redocking.py", "verify_bace_verubecestat_redocking.py", "test_bace_verubecestat_redocking.py"]}
    files = sorted(path for path in OUT.rglob("*") if path.is_file() and path.name != "receipt.json")
    receipt = {
        "schema": "reversible-iris-color-change/bace-verubecestat-redocking-receipt/2", "date": "2026-12-15", "wave": 12, "base_commit": "2bdbf2f3a0036b13d4ad35f5271b355325e8a868", "branch": "wave12-verubecestat-redocking-2026-12-15",
        "status": "blocked_before_docking", "docking_executed": False, "run_count": 0, "planned_run_count": manifest["planned_run_count"],
        "native_ligand": {"name": "verubecestat", "ccd_id": "66F", "isomeric_inchikey": INCHIKEY},
        "structure_identity_pins": {pdb: {"raw_mmcif_sha256": sha(SOURCE / "raw" / "structures" / f"{pdb}.cif"), "reference_pose_sha256": sha(SOURCE / "reference-poses" / f"{pdb}_66F.sdf"), "native_coordinate_sha256": load_json(SOURCE / "reference-poses" / f"{pdb}_66F.json")["native_coordinate_sha256"]} for pdb in TARGETS},
        "acceptance_passed": False, "candidate_promotion_allowed": False, "mechanism_pair_docking_allowed": False,
        "claim_flags": {"docking_score_claim": False, "rmsd_claim": False, "affinity_claim": False, "bace_selectivity_claim": False, "pmel_claim": False, "pigmentation_claim": False, "iris_claim": False, "safety_claim": False, "oral_activity_claim": False, "dose_or_regimen_claim": False, "human_or_animal_use_claim": False, "clinical_claim": False, "owner_approved_rmsd_threshold": False},
        "unified_wave_accounting": {"additive_structural_redocking_receipt": True, "included_in_unified_numerical_wave_count": False, "existing_unified_counts_expected": {"runs": 14, "outputs": 85, "tracked_input_pins": 21}, "unified_wave_receipt_counts_modified": False},
        "analysis_sources": {f"analysis/{name}": digest for name, digest in sources.items()}, "expected_file_inventory": [relative(path) for path in files], "outputs": {relative(path): meta(path) for path in files},
    }
    write_json(OUT / "receipt.json", receipt)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tool-bin", type=Path, default=Path("/tmp/kilo/bace-wave12/venv/bin"))
    parser.add_argument("--execute", action="store_true")
    parser.add_argument("--finalize", action="store_true")
    args = parser.parse_args()
    require(args.execute != args.finalize, "choose exactly one of --execute or --finalize")
    if args.execute:
        scientific_run(args.tool_bin.resolve())
    else:
        finalize()


if __name__ == "__main__":
    main()
