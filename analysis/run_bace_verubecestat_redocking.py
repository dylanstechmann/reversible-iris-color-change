#!/usr/bin/env python3
"""Fail-closed Wave 12 verubecestat native-redocking preparation/run driver.

The deposited SDFs and mmCIFs are immutable inputs.  Docking is attempted only
when every target passes the structural gate.  Diagnostic receptor preparation
outputs are never accepted when the tool repairs unresolved deposited atoms.
"""
from __future__ import annotations

import argparse
import contextlib
import datetime
import hashlib
import json
import math
import os
import platform
import re
import shlex
import subprocess
import sys
from pathlib import Path
from typing import Any

from rdkit import Chem, rdBase

REPO_ROOT = Path(__file__).resolve().parent.parent
SOURCE = REPO_ROOT / "analysis" / "bace-pair-readiness-run-2026-12-15"
OUT = REPO_ROOT / "analysis" / "bace-verubecestat-redocking-run-2026-12-15"
INCHIKEY = "YHYKUSGACIYRML-KRWDZBQOSA-N"  # SECRETS-GUARD-IGNORE: public CCD isomeric InChIKey
SEEDS = [20261215, 20261216, 20261217, 20261218]
EXHAUSTIVENESS = 32
NUM_MODES = 40
BOX_EDGE = 26.0
NATIVE_CONTACT_CUTOFF = 4.5
CATALYTIC_CONTACT_CUTOFF = 4.0
WATER_DISPLACEMENT_CUTOFF = 5.0
TARGETS = {
    "7D2V": {"target": "BACE1", "entity": "4", "ligand_resseq": "506", "asps": [32, 228], "flap": list(range(67, 78)), "flap_tyrosine": 71, "uniprot": "P56817"},
    "7D5B": {"target": "BACE2", "entity": "3", "ligand_resseq": "401", "asps": [48, 241], "flap": list(range(83, 94)), "flap_tyrosine": 87, "uniprot": "Q9Y5Z0"},
}
HEAVY = {
    "ALA": {"N", "CA", "C", "O", "CB"},
    "ARG": {"N", "CA", "C", "O", "CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"},
    "ASN": {"N", "CA", "C", "O", "CB", "CG", "OD1", "ND2"},
    "ASP": {"N", "CA", "C", "O", "CB", "CG", "OD1", "OD2"},
    "CYS": {"N", "CA", "C", "O", "CB", "SG"},
    "GLN": {"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "NE2"},
    "GLU": {"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "OE2"},
    "GLY": {"N", "CA", "C", "O"},
    "HIS": {"N", "CA", "C", "O", "CB", "CG", "ND1", "CD2", "CE1", "NE2"},
    "ILE": {"N", "CA", "C", "O", "CB", "CG1", "CG2", "CD1"},
    "LEU": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2"},
    "LYS": {"N", "CA", "C", "O", "CB", "CG", "CD", "CE", "NZ"},
    "MET": {"N", "CA", "C", "O", "CB", "CG", "SD", "CE"},
    "PHE": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"},
    "PRO": {"N", "CA", "C", "O", "CB", "CG", "CD"},
    "SER": {"N", "CA", "C", "O", "CB", "OG"},
    "THR": {"N", "CA", "C", "O", "CB", "OG1", "CG2"},
    "TRP": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"},
    "TYR": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"},
    "VAL": {"N", "CA", "C", "O", "CB", "CG1", "CG2"},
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
    return {
        "chain": row["auth_asym_id"], "resname": row["auth_comp_id"], "resseq": row["auth_seq_id"],
        "atom": row["auth_atom_id"], "element": row["type_symbol"].upper(),
        "altloc": clean_alt(row.get("label_alt_id")), "occupancy": float(row["occupancy"]),
        "xyz": [float(row["Cartn_x"]), float(row["Cartn_y"]), float(row["Cartn_z"])],
        "entity_id": row.get("label_entity_id", ""), "group": row.get("group_PDB", ""),
    }


def distance(left: list[float], right: list[float]) -> float:
    return math.sqrt(sum((a - b) ** 2 for a, b in zip(left, right)))


def centroid(atoms: list[dict[str, Any]]) -> list[float]:
    return [sum(atom["xyz"][axis] for atom in atoms) / len(atoms) for axis in range(3)]


def coordinate_digest(atoms: list[dict[str, Any]]) -> str:
    canonical = [{"atom": a["atom"], "element": a["element"], "xyz": a["xyz"]} for a in atoms]
    return sha_bytes(json.dumps(sorted(canonical, key=lambda item: item["atom"]), separators=(",", ":")).encode())


def source_atoms(pdb: str) -> tuple[list[dict[str, Any]], list[str]]:
    text = (SOURCE / "raw" / "structures" / f"{pdb}.cif").read_text(encoding="utf-8")
    atoms = [atom_record(row) for row in loop_rows(text, "atom_site") if row.get("pdbx_PDB_model_num", "1") == "1"]
    missing = sorted({f"{row.get('auth_comp_id', row.get('label_comp_id'))}:{row.get('auth_seq_id', row.get('label_seq_id'))}" for row in loop_rows(text, "pdbx_unobs_or_zero_occ_residues") if row.get("auth_asym_id") == "A" or row.get("label_asym_id") == "A"})
    return atoms, missing


def chosen_atoms(atoms: list[dict[str, Any]], chain: str, polymer: bool | None = None) -> list[dict[str, Any]]:
    """Choose complete A altlocs deterministically; retain the full audit separately."""
    result = []
    for atom in atoms:
        if atom["chain"] != chain or atom["altloc"] not in {"", "A"}:
            continue
        if polymer is True and atom["resname"] not in HEAVY:
            continue
        if polymer is False and atom["resname"] in HEAVY:
            continue
        result.append(atom)
    return result


def native_ligand(atoms: list[dict[str, Any]], pdb: str) -> list[dict[str, Any]]:
    spec = TARGETS[pdb]
    selected = [a for a in atoms if a["chain"] == "A" and a["resname"] == "66F" and a["resseq"] == spec["ligand_resseq"] and a["entity_id"] == spec["entity"] and a["group"] == "HETATM"]
    require(len(selected) == 28 and not any(a["altloc"] for a in selected), f"{pdb}: native ligand selection/altloc drift")
    require(all(a["occupancy"] == 1.0 for a in selected), f"{pdb}: native ligand occupancy drift")
    return selected


def audit_target(pdb: str) -> dict[str, Any]:
    spec = TARGETS[pdb]
    atoms, missing = source_atoms(pdb)
    ligand = native_ligand(atoms, pdb)
    target_atoms = [a for a in atoms if a["chain"] == "A" and a["resname"] in HEAVY]
    contact_keys = set()
    contacts = []
    for residue_key in sorted({(a["resname"], a["resseq"]) for a in target_atoms}):
        residue_atoms = [a for a in chosen_atoms(target_atoms, "A") if (a["resname"], a["resseq"]) == residue_key and a["element"] != "H"]
        pairs = []
        for receptor_atom in residue_atoms:
            for ligand_atom in ligand:
                d = distance(receptor_atom["xyz"], ligand_atom["xyz"])
                if d <= NATIVE_CONTACT_CUTOFF:
                    pairs.append({"receptor": {k: receptor_atom[k] for k in ["chain", "resname", "resseq", "atom", "altloc"]}, "ligand_atom": ligand_atom["atom"], "distance_angstrom": d})
        if pairs:
            contact_keys.add(residue_key)
            contacts.extend(sorted(pairs, key=lambda p: (p["receptor"]["resseq"], p["receptor"]["atom"], p["ligand_atom"])))
    catalytic_pairs = []
    for asp in spec["asps"]:
        residue_atoms = [a for a in chosen_atoms(target_atoms, "A") if a["resname"] == "ASP" and a["resseq"] == str(asp) and a["atom"] in {"OD1", "OD2"}]
        require(len(residue_atoms) == 2, f"{pdb}: catalytic Asp{asp} unresolved")
        for receptor_atom in residue_atoms:
            for ligand_atom in ligand:
                d = distance(receptor_atom["xyz"], ligand_atom["xyz"])
                if ligand_atom["atom"] in {"N8", "N9"} and d <= CATALYTIC_CONTACT_CUTOFF:
                    catalytic_pairs.append({"receptor": {k: receptor_atom[k] for k in ["chain", "resname", "resseq", "atom", "altloc"]}, "ligand_atom": ligand_atom["atom"], "native_distance_angstrom": d, "recovery_cutoff_angstrom": CATALYTIC_CONTACT_CUTOFF})
    require(len(catalytic_pairs) >= 4 and len({(p["receptor"]["resseq"], p["receptor"]["atom"]) for p in catalytic_pairs}) == 4, f"{pdb}: native catalytic OD1/OD2 contact coverage incomplete")
    required_keys = contact_keys | {("ASP", str(n)) for n in spec["asps"]} | {(a["resname"], a["resseq"]) for a in target_atoms if a["resseq"].isdigit() and int(a["resseq"]) in spec["flap"]}
    unresolved = []
    for resname, resseq in sorted(required_keys):
        observed = {a["atom"] for a in chosen_atoms(target_atoms, "A") if a["resname"] == resname and a["resseq"] == resseq and a["element"] != "H"}
        missing_atoms = sorted(HEAVY[resname] - observed)
        if missing_atoms:
            unresolved.append({"chain": "A", "resname": resname, "resseq": resseq, "missing_heavy_atoms": missing_atoms, "role": "catalytic" if resname == "ASP" and resseq.isdigit() and int(resseq) in spec["asps"] else "flap" if resseq.isdigit() and int(resseq) in spec["flap"] else "native_contact"})
    altloc_audit = []
    for resname, resseq in sorted({(a["resname"], a["resseq"]) for a in target_atoms}):
        residue = [a for a in target_atoms if a["resname"] == resname and a["resseq"] == resseq]
        alternatives = sorted({a["altloc"] for a in residue if a["altloc"]})
        if alternatives:
            altloc_audit.append({"chain": "A", "resname": resname, "resseq": resseq, "altlocs": alternatives, "occupancies": sorted({a["occupancy"] for a in residue if a["altloc"]}), "complete_A_and_B": all({a["atom"] for a in residue if a["altloc"] == alt} == {a["atom"] for a in residue if not a["altloc"]} | {a["atom"] for a in residue if a["altloc"] == "A"} for alt in alternatives), "contact_defining": (resname, resseq) in contact_keys, "selected_for_contact_audit": "A"})
    waters = [a for a in atoms if a["chain"] == "A" and a["resname"] == "HOH" and a["atom"] == "O"]
    water_rows = []
    for water in waters:
        d = min(distance(water["xyz"], ligand_atom["xyz"]) for ligand_atom in ligand)
        water_rows.append({"chain": "A", "resname": "HOH", "resseq": water["resseq"], "native_ligand_min_distance_angstrom": d, "retention_variant": "retained", "displacement_variant": "displaced" if d <= WATER_DISPLACEMENT_CUTOFF else "retained"})
    xaperone_residues = {a["resseq"] for a in atoms if a["chain"] == "D" and a["resname"] in HEAVY}
    xaperone_waters = {a["resseq"] for a in atoms if a["chain"] == "D" and a["resname"] == "HOH"}
    return {
        "pdb_id": pdb, "target": spec["target"], "chain": "A", "ligand_entity_id": spec["entity"], "uniprot": spec["uniprot"],
        "coordinate_frame": "deposited PDB frame; no alignment or coordinate regeneration", "native_coordinate_sha256": coordinate_digest(ligand),
        "native_ligand_centroid_angstrom": centroid(ligand), "native_contact_cutoff_angstrom": NATIVE_CONTACT_CUTOFF,
        "native_contacts": contacts, "native_contact_residues": sorted([f"{r}:{n}" for r, n in contact_keys]),
        "catalytic_contacts": sorted(catalytic_pairs, key=lambda p: (p["receptor"]["resseq"], p["receptor"]["atom"], p["ligand_atom"])),
        "required_residue_audit": {"flap_residue_numbers": spec["flap"], "flap_tyrosine": spec["flap_tyrosine"], "catalytic_aspartates": spec["asps"], "unresolved": unresolved},
        "altloc_audit": altloc_audit, "missing_residues_from_deposit": missing,
        "waters": sorted(water_rows, key=lambda w: int(w["resseq"])),
        "water_summary": {"chain_A_total": len(water_rows), "retention_variant_retained": len(water_rows), "displacement_variant_displaced": sum(w["displacement_variant"] == "displaced" for w in water_rows), "displacement_cutoff_angstrom": WATER_DISPLACEMENT_CUTOFF},
        "xaperone_audit": {"present": bool(xaperone_residues), "chain": "D" if xaperone_residues else None, "polymer_residue_count": len(xaperone_residues), "chain_D_water_count": len(xaperone_waters), "target_only_preparation_excludes": ["chain D Xaperone", "chain D waters", "66F", "all ions and non-water heteroatoms"] if xaperone_residues else ["66F", "all ions and non-water heteroatoms"]},
    }


def prepare_ligand(pdb: str, tools: Path) -> dict[str, Any]:
    source_sdf = SOURCE / "reference-poses" / f"{pdb}_66F.sdf"
    pose_meta = load_json(source_sdf.with_suffix(".json"))
    mol = Chem.MolFromMolFile(str(source_sdf), removeHs=False, sanitize=True)
    require(mol is not None and mol.GetNumConformers() == 1 and mol.GetNumAtoms() == 28, f"{pdb}: native SDF/conformer drift")
    require(Chem.MolToInchiKey(mol) == INCHIKEY == pose_meta["output_isomeric_inchikey"], f"{pdb}: identity drift")
    require(sha(source_sdf) == pose_meta["reference_pose_sha256"], f"{pdb}: deposited SDF hash drift")
    native_xyz = [list(mol.GetConformer().GetAtomPosition(i)) for i in range(mol.GetNumAtoms())]
    hydrogenated = Chem.AddHs(mol, addCoords=True)
    require(hydrogenated.GetNumConformers() == 1 and Chem.MolToInchiKey(Chem.RemoveHs(hydrogenated)) == INCHIKEY, f"{pdb}: hydrogenation changed identity/conformer")
    for index, expected in enumerate(native_xyz):
        actual = list(hydrogenated.GetConformer().GetAtomPosition(index))
        require(max(abs(a - b) for a, b in zip(actual, expected)) < 1e-8, f"{pdb}: heavy coordinate changed by hydrogenation")
    out_dir = OUT / "prepared_ligand"
    sdf_path = out_dir / f"{pdb}_66F_native_with_H.sdf"
    pdbqt_path = out_dir / f"{pdb}_66F_native.pdbqt"
    sdf_path.parent.mkdir(parents=True, exist_ok=True)
    Chem.MolToMolFile(hydrogenated, str(sdf_path), kekulize=True)
    log_path = OUT / "provenance" / f"{pdb}-ligand-preparation.log"
    command = [str(tools / "mk_prepare_ligand.py"), "-i", str(sdf_path), "-o", str(pdbqt_path), "--add_index_map"]
    completed = subprocess.run(command, cwd=REPO_ROOT, capture_output=True, text=True, check=False)
    write_bytes(log_path, ("COMMAND: " + shlex.join(command) + f"\nRETURN_CODE: {completed.returncode}\nSTDOUT:\n{completed.stdout}\nSTDERR:\n{completed.stderr}").encode())
    require(completed.returncode == 0 and pdbqt_path.is_file() and pdbqt_path.stat().st_size > 0, f"{pdb}: Meeko ligand PDBQT preparation failed; see {relative(log_path)}")
    pdbqt_xyz = []
    for line in pdbqt_path.read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")):
            pdbqt_xyz.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    for expected in native_xyz:
        require(any(distance(expected, actual) < 1e-4 for actual in pdbqt_xyz), f"{pdb}: native heavy coordinate absent from PDBQT")
    return {
        "pdb_id": pdb, "ligand_name": "verubecestat", "ccd_id": "66F", "isomeric_inchikey": INCHIKEY,
        "source_sdf": source_sdf.relative_to(REPO_ROOT).as_posix(), "source_sdf_sha256": sha(source_sdf),
        "native_coordinate_sha256": pose_meta["native_coordinate_sha256"], "input_conformer_count": 1,
        "heavy_atom_coordinates_preserved": True, "coordinate_frame_preserved": True,
        "hydrogenated_sdf": relative(sdf_path), "hydrogenated_sdf_sha256": sha(sdf_path),
        "pdbqt": relative(pdbqt_path), "pdbqt_sha256": sha(pdbqt_path), "pdbqt_native_heavy_coordinates_present": True,
        "flexible_sampling": "delegated to Vina only; no conformer generation", "log": relative(log_path), "status": "prepared_not_docked",
    }


def selected_receptor_pdb(pdb: str, tools: Path) -> tuple[Path, dict[str, Any]]:
    """Write deposited target atoms and waters only, selecting complete A altlocs."""
    import copy
    import gemmi

    source_path = SOURCE / "raw" / "structures" / f"{pdb}.cif"
    structure = gemmi.read_structure(str(source_path))
    structure.setup_entities()
    output = gemmi.Structure()
    output.name = f"{pdb}_target_chainA_waters"
    model = gemmi.Model("1")
    chain = gemmi.Chain("A")
    for residue in structure[0]["A"]:
        if residue.entity_type != gemmi.EntityType.Polymer and residue.name != "HOH":
            continue
        new_residue = gemmi.Residue()
        new_residue.name = residue.name
        new_residue.seqid = residue.seqid
        new_residue.het_flag = residue.het_flag
        for atom in residue:
            if atom.altloc not in {"", "\x00", "A"}:
                continue
            new_atom = copy.deepcopy(atom)
            new_atom.altloc = "\x00"
            new_atom.occ = 1.0
            new_residue.add_atom(new_atom)
        chain.add_residue(new_residue)
    model.add_chain(chain)
    output.add_model(model)
    output.setup_entities()
    path = OUT / "prepared_receptors" / "diagnostic" / f"{pdb}_target_chainA_waters.pdb"
    path.parent.mkdir(parents=True, exist_ok=True)
    output.write_pdb(str(path))
    return path, {"input_pdb": relative(path), "input_sha256": sha(path), "altloc_selection": "complete A altloc where present; blank otherwise", "xaperone_included": False, "nonwater_heteroatoms_included": False}


def diagnostic_receptor_attempt(pdb: str, tools: Path) -> dict[str, Any]:
    input_path, selection = selected_receptor_pdb(pdb, tools)
    pqr = OUT / "prepared_receptors" / "diagnostic" / f"{pdb}_deprotonated_reference_pdb2pqr_attempt.pqr"
    pdb_output = OUT / "prepared_receptors" / "diagnostic" / f"{pdb}_deprotonated_reference_pdb2pqr_attempt.pdb"
    log = OUT / "provenance" / f"{pdb}-receptor-pdb2pqr-attempt.log"
    command = [str(tools / "pdb2pqr30"), "--ff=PARSE", "--keep-chain", "--noopt", "--nodebump", f"--pdb-output={pdb_output}", str(input_path), str(pqr)]
    completed = subprocess.run(command, cwd=REPO_ROOT, capture_output=True, text=True, check=False)
    write_bytes(log, ("COMMAND: " + shlex.join(command) + f"\nRETURN_CODE: {completed.returncode}\nSTDOUT:\n{completed.stdout}\nSTDERR:\n{completed.stderr}").encode())
    text = completed.stdout + completed.stderr
    repaired = []
    for match in re.finditer(r"Added atom (\S+) to residue (\S+) A (\S+) at coordinates", text):
        repaired.append({"atom": match.group(1), "resname": match.group(2), "resseq": match.group(3)})
    return {
        **selection, "variant": "deprotonated_reference__diagnostic_only", "tool": "PDB2PQR 3.8.0", "return_code": completed.returncode,
        "pqr": relative(pqr) if pqr.exists() else None, "pqr_sha256": sha(pqr) if pqr.exists() else None,
        "pdb_output": relative(pdb_output) if pdb_output.exists() else None, "log": relative(log),
        "tool_added_heavy_atoms": repaired, "tool_added_heavy_atom_count": len(repaired),
        "accepted_for_docking": False, "acceptance_blocker": "PDB2PQR generated missing heavy atoms; deposited-frame contract forbids modelled repair",
        "receptor_pdbqt_created": False, "docking_attempted_with_this_receptor": False,
    }


def protonation_variants(pdb: str) -> list[dict[str, Any]]:
    first, second = TARGETS[pdb]["asps"]
    rows = [{"variant": "deprotonated_reference", "protonated": [], "deprotonated": [f"ASP A {first}", f"ASP A {second}"]}]
    for residue in [first, second]:
        other = second if residue == first else first
        for oxygen in ["OD1", "OD2"]:
            rows.append({"variant": f"ASP_{residue}_{oxygen}_monoprotonated", "protonated": [f"ASP A {residue} {oxygen}"], "deprotonated": [f"ASP A {other}"]})
    return rows


def scientific_run(tools: Path) -> None:
    require((tools / "mk_prepare_ligand.py").is_file() and (tools / "pdb2pqr30").is_file(), "disposable tool bin directory is incomplete")
    audits = {pdb: audit_target(pdb) for pdb in TARGETS}
    contacts = {pdb: {"target": audits[pdb]["target"], "coordinate_frame": audits[pdb]["coordinate_frame"], "native_coordinate_sha256": audits[pdb]["native_coordinate_sha256"], "contact_definition_cutoff_angstrom": NATIVE_CONTACT_CUTOFF, "native_contacts": audits[pdb]["native_contacts"], "required_catalytic_contacts": audits[pdb]["catalytic_contacts"], "rmsd_contract": {"metric": "symmetry-aware exact-mapped heavy-atom same-frame RMSD", "maximum_angstrom": 2.0, "alignment_allowed": False, "reference_sdf": f"analysis/bace-pair-readiness-run-2026-12-15/reference-poses/{pdb}_66F.sdf", "reference_coordinate_sha256": audits[pdb]["native_coordinate_sha256"], "affinity_score_is_pose_validation": False}} for pdb in TARGETS}
    write_json(OUT / "native_contacts.json", {"schema": "reversible-iris-color-change/bace-verubecestat-native-contacts/1", "targets": contacts})
    boxes = {pdb: {"target": audits[pdb]["target"], "center_angstrom": audits[pdb]["native_ligand_centroid_angstrom"], "size_angstrom": [BOX_EDGE] * 3, "rule": "native deposited ligand all-heavy-atom centroid; cubic 26 A edge; same rule both targets", "native_coordinate_sha256": audits[pdb]["native_coordinate_sha256"]} for pdb in TARGETS}
    write_json(OUT / "box_definitions.json", {"schema": "reversible-iris-color-change/bace-verubecestat-boxes/1", "equivalent_rule": True, "targets": boxes})
    ligand_records = {pdb: prepare_ligand(pdb, tools) for pdb in TARGETS}
    write_json(OUT / "ligand_preparation.json", {"schema": "reversible-iris-color-change/bace-verubecestat-ligand-preparation/1", "native_single_conformer": True, "targets": ligand_records})
    # A diagnostic is useful only on the side that already has a structural blocker;
    # it is never promoted to a valid receptor or used to imply a docking attempt.
    diagnostic = diagnostic_receptor_attempt("7D2V", tools)
    receptor_records = {}
    planned_variants = []
    for pdb, audit in audits.items():
        unresolved = audit["required_residue_audit"]["unresolved"]
        receptor_records[pdb] = {
            "target": audit["target"], "chain": "A", "construct": load_json(SOURCE / "receptor_preparation_plan.json")["entries"][0 if pdb == "7D2V" else 1]["construct"],
            "raw_mmcif": f"analysis/bace-pair-readiness-run-2026-12-15/raw/structures/{pdb}.cif", "raw_mmcif_sha256": sha(SOURCE / "raw" / "structures" / f"{pdb}.cif"),
            "missing_residues_from_deposit": audit["missing_residues_from_deposit"], "altloc_audit": audit["altloc_audit"], "required_residue_audit": audit["required_residue_audit"],
            "xaperone_audit": audit["xaperone_audit"], "water_summary": audit["water_summary"], "waters": audit["waters"],
            "protonation_variants": protonation_variants(pdb),
            "water_variants": [{"variant": "deposited_water_retention", "rule": "retain every deposited chain A water; chain D Xaperone waters excluded", "retained_water_ids": [w["resseq"] for w in audit["waters"]], "displaced_water_ids": []}, {"variant": "target_defined_displacement_sensitivity", "rule": f"displace chain A water O within {WATER_DISPLACEMENT_CUTOFF} A of any native ligand heavy atom; retain all other chain A waters", "retained_water_ids": [w["resseq"] for w in audit["waters"] if w["displacement_variant"] == "retained"], "displaced_water_ids": [w["resseq"] for w in audit["waters"] if w["displacement_variant"] == "displaced"]}],
            "diagnostic_attempt": diagnostic if pdb == "7D2V" else None,
            "status": "blocked_unresolved_required_residues" if unresolved else "not_prepared_wave_stopped_on_BACE1_gate",
            "accepted_receptor_pdbqt": None, "docking_run_count": 0,
        }
        for protonation in protonation_variants(pdb):
            for water in ["deposited_water_retention", "target_defined_displacement_sensitivity"]:
                for seed in SEEDS:
                    planned_variants.append({"pdb_id": pdb, "target": audit["target"], "protonation_variant": protonation["variant"], "water_variant": water, "seed": seed, "status": "not_run_preparation_gate_failed"})
    write_json(OUT / "receptor_preparation.json", {"schema": "reversible-iris-color-change/bace-verubecestat-receptor-preparation/1", "targets": receptor_records})
    blockers = []
    for pdb, audit in audits.items():
        for residue in audit["required_residue_audit"]["unresolved"]:
            blockers.append({"code": "UNRESOLVED_REQUIRED_DEPOSITED_HEAVY_ATOMS", "pdb_id": pdb, "target": audit["target"], "chain": "A", "residue": f"{residue['resname']} A {residue['resseq']}", "role": residue["role"], "missing_heavy_atoms": residue["missing_heavy_atoms"], "effect": "target receptor is not docking eligible; paired acceptance fails closed", "forbidden_workaround": "homology/modelled heavy-atom repair", "evidence": "raw deposited mmCIF and receptor_preparation.json"})
    blockers.append({"code": "DIAGNOSTIC_TOOL_REPAIRED_DEPOSITED_FRAME", "pdb_id": "7D2V", "target": "BACE1", "tool_added_heavy_atom_count": diagnostic["tool_added_heavy_atom_count"], "flap_GLN73_rebuilt_atoms": [r["atom"] for r in diagnostic["tool_added_heavy_atoms"] if r["resname"] == "GLN" and r["resseq"] == "73"], "effect": "diagnostic PQR/PDB is not an accepted docking receptor; no Vina run was launched", "evidence": diagnostic["log"]})
    write_json(OUT / "blockers.json", {"schema": "reversible-iris-color-change/bace-verubecestat-blockers/1", "acceptance_passed": False, "blockers": blockers})
    write_json(OUT / "raw_outputs" / "no_docking_runs.json", {"schema": "reversible-iris-color-change/bace-verubecestat-no-runs/1", "docking_executed": False, "run_count": 0, "modes": [], "scores": [], "rmsd_values": [], "reason": "7D2V unresolved flap GLN A73 heavy atoms; diagnostic tool repair is not accepted; wave stops before paired docking"})
    environment = {
        "schema": "reversible-iris-color-change/bace-verubecestat-environment/1", "python": platform.python_version(), "rdkit": rdBase.rdkitVersion,
        "platform": platform.platform(), "tool_location": "/tmp/kilo/bace-wave12/venv (disposable, untracked)",
        "installed_packages": load_json(OUT / "provenance" / "packages.json"),
        "frozen_requirements": "provenance/requirements-frozen.txt",
        "primary_tools": {"AutoDock Vina": "1.2.7", "Meeko": "0.8.0", "RDKit": rdBase.rdkitVersion, "PDB2PQR": "3.8.0", "Gemmi": "0.7.5", "ProDy": "2.6.1", "SciPy": "1.18.1"},
        "docking_engine_executed": False, "network_credentials_used": False, "global_services_installed": False,
    }
    write_json(OUT / "provenance" / "environment.json", environment)
    manifest = {
        "schema": "reversible-iris-color-change/bace-verubecestat-redocking-manifest/1", "date": "2026-12-15", "wave": 12,
        "base_commit": "2bdbf2f3a0036b13d4ad35f5271b355325e8a868", "branch": "wave12-verubecestat-redocking-2026-12-15",
        "scope": {"ligand_name": "verubecestat", "ccd_id": "66F", "isomeric_inchikey": INCHIKEY, "targets": {"BACE1": "7D2V", "BACE2": "7D5B"}, "other_ligands_docked": False, "candidate_promotion_allowed": False},
        "status": "blocked_before_docking", "docking_executed": False, "docking_engine": "AutoDock Vina Python 1.2.7 (installed and interface-probed; not run because structural gate failed)",
        "run_count": 0, "completed_run_count": 0, "failed_run_count": 0, "retained_mode_count": 0, "planned_run_count": len(planned_variants), "planned_runs": planned_variants,
        "settings": {"seeds": SEEDS, "exhaustiveness": EXHAUSTIVENESS, "num_modes": NUM_MODES, "cpu_per_run": 1, "min_rmsd": 1.0, "energy_range_angstrom_note": "Vina energy_range is kcal/mol, not an RMSD setting; default 3.0 would be used only if execution were eligible", "all_modes_retained_required": True},
        "acceptance": {"criterion": "every seed must have at least one same-frame symmetry-aware heavy-atom RMSD <=2.0 A mode with all required native catalytic contacts on BOTH targets", "owner_approved": False, "passed": False, "failure_action": "either-side preparation or docking failure stops wave; no mechanism-pair or candidate docking"},
        "rmsd": {"computed": False, "values": [], "reference_substitution_allowed": False, "alignment_allowed": False},
        "results": {"scores": [], "contacts_recovered": [], "passing_modes": []},
        "blockers": blockers, "next_scope_permitted": False,
    }
    write_json(OUT / "run_manifest.json", manifest)
    print(json.dumps({"status": "blocked_before_docking", "docking_executed": False, "planned_runs": len(planned_variants), "actual_runs": 0, "native_ligand_pdbqt_prepared": sorted(ligand_records)}, sort_keys=True))


def finalize() -> None:
    manifest = load_json(OUT / "run_manifest.json")
    blockers = load_json(OUT / "blockers.json")
    receptor = load_json(OUT / "receptor_preparation.json")
    ligand = load_json(OUT / "ligand_preparation.json")
    missing = receptor["targets"]["7D2V"]["required_residue_audit"]["unresolved"]
    report = f"""# Wave 12 — verubecestat native redocking (AI-assisted hobby research)

## Outcome: fail closed before docking

**Actual Vina docking runs: 0.** The exact native ligand PDBQT inputs were prepared, and AutoDock Vina 1.2.7 / Meeko 0.8.0 were installed and interface-probed locally, but the structural gate stopped execution. No docking score, mode, contact recovery, or RMSD result is reported.

The BACE1 blocker is **7D2V GLN A73**, a flap residue with deposited heavy atoms missing: {', '.join(missing[0]['missing_heavy_atoms'])}. The BACE2 audit independently found unresolved **7D5B ARG A28** (native-contact residue; CZ, NE, NH1 and NH2 absent), **LYS A86** (flap; CE and NZ absent), and **GLN A89** (flap; CG, CD, OE1 and NE2 absent). Thus both deposited targets fail the gate. PDB2PQR 3.8.0 attempted to rebuild GLN73 and other missing heavy atoms during a retained BACE1 diagnostic preparation. Modelled/homology repair is not allowed, so that PQR/PDB was **not** accepted as a receptor and no Vina run used it. BACE2 receptor preparation was not advanced after the BACE1 either-side gate failure.

## Scope and controls

Only verubecestat (CCD 66F; isomeric InChIKey `{INCHIKEY}`) on BACE1 7D2V and BACE2 7D5B was in scope. Both native SDFs retained one deposited conformer, exact identity and deposited coordinate hashes. Hydrogenation added only hydrogens; all 28 native heavy-atom coordinates per target were verified in the Meeko PDBQT inputs. No other ligand/target was docked and no candidate was promoted.

The predeclared, non-owner-approved acceptance contract remains every seed with a same-frame symmetry-aware heavy-atom RMSD <=2.0 A mode **and** all required native catalytic-Asp contacts on both targets. Affinity scores are not pose validation. No RMSD, fitting, alignment, reference substitution, or success claim was made.

## Preparation and water variants

Five exact catalytic protonation states per target were enumerated: both catalytic Asp residues deprotonated, plus each individual Asp monoprotonated separately at OD1 or OD2 with the other Asp deprotonated. Two water states were paired with each: all deposited target-chain A waters retained, or only native-ligand-proximal waters displaced using a {WATER_DISPLACEMENT_CUTOFF:.1f} A rule. For 7D2V this defines {receptor['targets']['7D2V']['water_summary']['displacement_variant_displaced']} displaced / {receptor['targets']['7D2V']['water_summary']['chain_A_total']} total chain-A waters; for 7D5B, {receptor['targets']['7D5B']['water_summary']['displacement_variant_displaced']} displaced / {receptor['targets']['7D5B']['water_summary']['chain_A_total']} total. Exact IDs are in `receptor_preparation.json`.

For 7D5B, chain D is the deposited Xaperone (112 polymer residues) and chain D waters are separate. Target-only preparation excludes Xaperone, its waters, 66F, ions and other heteroatoms. Xaperone is neither the target nor verubecestat.

Both boxes are cubic 26.0 A, centered on each native ligand all-heavy-atom centroid in its own deposited frame. The four seeds remain {SEEDS}; exhaustiveness 32, num_modes 40 and one CPU per run were predeclared. Five protonation states x two water states x four seeds x two targets gives {manifest['planned_run_count']} planned runs; **0 were executed** because the gate failed. No settings were reduced.

## Files and provenance

- `native_contacts.json`: exact native catalytic pairs, all 4.5 A native contact pairs, atom/residue IDs, distances and the same-frame RMSD contract.
- `receptor_preparation.json`: chain/construct/missing-residue/altloc audits, Xaperone handling, protonation and exact water-ID variants.
- `ligand_preparation.json` and `prepared_ligand/`: exact native input identities, hashes and PDBQT preparation records.
- `box_definitions.json`: realized target-defined centers and equal dimensions.
- `run_manifest.json` and `blockers.json`: planned/actual counts, settings, acceptance and precise blockers.
- `prepared_receptors/diagnostic/`: non-accepted PDB2PQR diagnostic artifacts; not docking receptors.
- `provenance/`: exact versions, package hashes, commands and complete installation/preparation failures/logs.
- `raw_outputs/no_docking_runs.json`: explicit absence of modes, scores and RMSD values.

This is a computational structural-control dossier only. It makes no affinity/selectivity, PMEL, pigmentation, iris, safety, oral-activity, dosing, regimen, human-use, animal-use or clinical claim.
"""
    (OUT / "VERUBECESTAT_REDOCKING.md").write_text(report, encoding="utf-8")
    commands = {
        "schema": "reversible-iris-color-change/bace-verubecestat-command-provenance/1",
        "scientific_driver": "python analysis/run_bace_verubecestat_redocking.py --tool-bin /tmp/kilo/bace-wave12/venv/bin --execute",
        "receipt_regeneration": "python analysis/run_bace_verubecestat_redocking.py --finalize",
        "standalone_verifier": "python analysis/verify_bace_verubecestat_redocking.py --json",
        "raw_logs": "provenance/*.log; diagnostic commands and return codes are embedded at the start of generated preparation logs",
        "vina_interface_probe": "provenance/vina-python-api.txt", "meeko_interface_probes": ["provenance/mk_prepare_receptor-help.txt", "provenance/mk_prepare_ligand-help.txt", "provenance/mk_export-help.txt"],
    }
    write_json(OUT / "provenance" / "commands.json", commands)
    sources = {name: sha(REPO_ROOT / "analysis" / name) for name in ["run_bace_verubecestat_redocking.py", "verify_bace_verubecestat_redocking.py", "test_bace_verubecestat_redocking.py"]}
    files = sorted(path for path in OUT.rglob("*") if path.is_file() and path.name != "receipt.json")
    receipt = {
        "schema": "reversible-iris-color-change/bace-verubecestat-redocking-receipt/1", "date": "2026-12-15", "wave": 12,
        "base_commit": "2bdbf2f3a0036b13d4ad35f5271b355325e8a868", "branch": "wave12-verubecestat-redocking-2026-12-15",
        "status": "blocked_before_docking", "docking_executed": False, "run_count": 0, "planned_run_count": manifest["planned_run_count"],
        "native_ligand": {"name": "verubecestat", "ccd_id": "66F", "isomeric_inchikey": INCHIKEY},
        "structure_identity_pins": {pdb: {"raw_mmcif_sha256": sha(SOURCE / "raw" / "structures" / f"{pdb}.cif"), "reference_pose_sha256": sha(SOURCE / "reference-poses" / f"{pdb}_66F.sdf"), "native_coordinate_sha256": load_json(SOURCE / "reference-poses" / f"{pdb}_66F.json")["native_coordinate_sha256"]} for pdb in TARGETS},
        "acceptance_passed": False, "candidate_promotion_allowed": False, "mechanism_pair_docking_allowed": False,
        "claim_flags": {"docking_score_claim": False, "rmsd_claim": False, "affinity_claim": False, "bace_selectivity_claim": False, "pmel_claim": False, "pigmentation_claim": False, "iris_claim": False, "safety_claim": False, "oral_activity_claim": False, "dose_or_regimen_claim": False, "human_or_animal_use_claim": False, "clinical_claim": False, "owner_approved_rmsd_threshold": False},
        "unified_wave_accounting": {"additive_structural_redocking_receipt": True, "included_in_unified_numerical_wave_count": False, "existing_unified_counts_expected": {"runs": 14, "outputs": 85, "tracked_input_pins": 21}, "unified_wave_receipt_counts_modified": False},
        "analysis_sources": {f"analysis/{name}": digest for name, digest in sources.items()},
        "expected_file_inventory": [relative(path) for path in files], "outputs": {relative(path): meta(path) for path in files},
    }
    write_json(OUT / "receipt.json", receipt)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tool-bin", type=Path, default=Path("/tmp/kilo/bace-wave12/venv/bin"))
    parser.add_argument("--execute", action="store_true", help="prepare exact inputs and run only if all structural gates pass")
    parser.add_argument("--finalize", action="store_true", help="regenerate deterministic report and receipt from retained artifacts")
    args = parser.parse_args()
    require(args.execute != args.finalize, "choose exactly one of --execute or --finalize")
    if args.execute:
        scientific_run(args.tool_bin.resolve())
    else:
        finalize()


if __name__ == "__main__":
    main()
