#!/usr/bin/env python3
"""Generate the offline, additive Wave 14 BACE template-feasibility dossier.

Only committed raw mmCIF and prior Wave 11-13 artifacts are read. No network,
package installation, coordinate modeling, receptor repair, docking, or new
structure download is performed. The output is deterministic and fails closed.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import shlex
import shutil
import subprocess
import sys
import tempfile
from functools import lru_cache
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
SOURCE = REPO_ROOT / "analysis" / "bace-pair-readiness-run-2026-12-15"
WAVE12 = REPO_ROOT / "analysis" / "bace-verubecestat-redocking-run-2026-12-15"
WAVE13 = REPO_ROOT / "analysis" / "bace-receptor-state-policy-run-2026-12-16"
OUT = REPO_ROOT / "analysis" / "bace-template-feasibility-run-2026-12-16"
BASE_COMMIT = "f68014fdb2caa2c36f64ee506a319239859e3f7f"
BRANCH = "wave14-template-feasibility-2026-12-16"  # SECRETS-GUARD-IGNORE: public wave branch label
WAVE13_MANIFEST_SHA256 = "ebee50c05ae8a4a3cc28970372daf2d0d46e07bf8754aa19270b857937c0a43c"
WAVE13_RECEIPT_SHA256 = "c6c8476d725a6a58759f976311bcb72aec8d847411cc7889e7eb656ad9cad2fe"
SEEDS = [20261215, 20261216, 20261217, 20261218]
MODELING_SEEDS = [20261219, 20261220, 20261221]
HIGH_B = 80.0
PDBS = ["7D2V", "7D5A", "7F1D", "7B1Q", "6JSN", "6PZ4", "6EQM", "7D5B", "6JSZ", "7D5U", "7F1G"]
BACE1 = ["7D2V", "7D5A", "7F1D", "7B1Q", "6JSN", "6PZ4", "6EQM"]
BACE2 = ["7D5B", "6JSZ", "7D5U", "7F1G"]
TARGET_OF = {pdb: "BACE1" for pdb in BACE1} | {pdb: "BACE2" for pdb in BACE2}
UNIPROT = {"BACE1": "P56817", "BACE2": "Q9Y5Z0"}
RAW_SHA256 = {
    "7D2V": "2ae0b06b2f2f787eb5e6e1c1daea7b858e239c47c68c5179e345d6b17ae9735c",
    "7D5A": "44dc5b3c991c71b96056eef2083df145a608bd14b1a3c96734ae37bcdd4cb8ce",
    "7F1D": "1f7fa29e943b88208e07cb007adfddbacf720ce8c6b060f92b99be6e06be719a",
    "7B1Q": "59d823c56b7e021ced8fed2f9ad6161fb5dd96158b1f28770ea17d385439ff2b",
    "6JSN": "a341a3df30aa3448b5b2ecc377d70a2e25c042e9a58c959e996bdd2d2813b6c6",
    "6PZ4": "a3f5eb8bfa258cac6eec36282d50bd358066ec4785102f6fe80a62815055fca1",
    "6EQM": "672c5d326c99a32d2efcf51673f4e7f93443b54bd157b19420134b258c875313",
    "7D5B": "0e65b557e095a3b19adcee48d97f87897c329ea953090bcba555d30331098f6f",
    "6JSZ": "902758c08ba46b74202fe3ee7970dfb86ff0dd03204539254313ebbb1bd83983",
    "7D5U": "98a72ac5d8e055bae5754ed6afae1b78e04a97bce7f502206d444eb7f9f4a3a7",
    "7F1G": "36ddc6fd6dd7a2d9adb6246159d19dc2524ad45260af9422863dc87c0639c622",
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
REGIONS = {
    "7D2V_A157-168": {"target_pdb_id": "7D2V", "target": "BACE1", "start": 157, "end": 168, "donors": BACE1},
    "7D5B_A176-182": {"target_pdb_id": "7D5B", "target": "BACE2", "start": 176, "end": 182, "donors": BACE2},
    "7D5B_A286-287": {"target_pdb_id": "7D5B", "target": "BACE2", "start": 286, "end": 287, "donors": BACE2},
    "7D5B_A323-329": {"target_pdb_id": "7D5B", "target": "BACE2", "start": 323, "end": 329, "donors": BACE2},
}
BACE1_ATOMS = {9: "LYS", 73: "GLN", 310: "GLU"}
BACE2_ATOMS = {28: "ARG", 63: "TYR", 86: "LYS", 89: "GLN", 122: "GLU", 126: "LEU", 130: "LYS", 340: "THR"}
PARTIAL_WATER_IDS = ["501", "636", "684", "702", "756", "779", "798", "800", "801", "807", "821", "850", "854"]
OTHER_ALTLOCS = ["A:GLU:33", "A:ILE:36", "A:GLN:44", "A:VAL:101", "A:SER:110", "A:THR:141", "A:SER:148", "A:THR:158", "A:MET:168", "A:SER:265", "A:ARG:307", "A:GLN:320", "A:GLU:373"]
STATE_IDS = {
    "AA": "7D5B__ILE134-A__THR245-A", "AB": "7D5B__ILE134-A__THR245-B",
    "BA": "7D5B__ILE134-B__THR245-A", "BB": "7D5B__ILE134-B__THR245-B",
}


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sha_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def meta(path: Path) -> dict[str, Any]:
    return {"bytes": path.stat().st_size, "sha256": sha(path)}


def write_bytes(path: Path, data: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)


def write_json(path: Path, payload: Any) -> None:
    write_bytes(path, (json.dumps(payload, indent=2, allow_nan=False) + "\n").encode())


def load_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def rel(path: Path, out: Path) -> str:
    return path.relative_to(out).as_posix()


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


def scalar_rows(text: str, category: str) -> list[dict[str, str]]:
    prefix = "_" + category + "."
    values = {}
    for line in text.splitlines():
        if line.startswith(prefix):
            fields = shlex.split(line, posix=True)
            require(len(fields) == 2, f"malformed scalar mmCIF {category}")
            values[fields[0].split(".", 1)[1]] = fields[1]
    return [values] if values else []


def clean(value: str | None) -> str:
    return "" if value in {None, "", ".", "?"} else value


def atom_record(row: dict[str, str]) -> dict[str, Any]:
    return {
        "chain": row["auth_asym_id"], "label_chain": row["label_asym_id"], "resname": row["auth_comp_id"],
        "resseq": row["auth_seq_id"], "label_seq": clean(row.get("label_seq_id")),
        "atom": row["auth_atom_id"], "element": row["type_symbol"].upper(), "altloc": clean(row.get("label_alt_id")),
        "occupancy": float(row["occupancy"]), "b_factor": float(row["B_iso_or_equiv"]),
        "xyz": [float(row["Cartn_x"]), float(row["Cartn_y"]), float(row["Cartn_z"])],
        "entity_id": row.get("label_entity_id", ""), "group": row.get("group_PDB", ""),
    }


def distance(left: list[float], right: list[float]) -> float:
    return math.sqrt(sum((a - b) ** 2 for a, b in zip(left, right)))


def tree_record(root: Path) -> dict[str, Any]:
    files = sorted(path for path in root.rglob("*") if path.is_file())
    digest = sha_bytes("".join(f"{path.relative_to(root).as_posix()}\0{sha(path)}\n" for path in files).encode())
    return {"file_count": len(files), "tree_sha256": digest}


@lru_cache(maxsize=None)
def source_data(pdb: str) -> dict[str, Any]:
    path = SOURCE / "raw" / "structures" / f"{pdb}.cif"
    require(sha(path) == RAW_SHA256[pdb], f"{pdb}: raw mmCIF hash drift")
    text = path.read_text(encoding="utf-8")
    atoms = [atom_record(row) for row in loop_rows(text, "atom_site") if row.get("pdbx_PDB_model_num", "1") == "1"]
    sequence = [row["mon_id"] for row in loop_rows(text, "entity_poly_seq") if row.get("entity_id") == "1" and row.get("hetero", "n").lower() == "n"]
    expected_length = 402 if pdb in {"7B1Q", "6EQM"} else 411 if pdb == "6PZ4" else 416 if pdb in BACE1 else 386
    require(len(sequence) == expected_length and all(name in HEAVY for name in sequence), f"{pdb}: entity-1 sequence identity/length drift")
    refs = loop_rows(text, "struct_ref_seq") or scalar_rows(text, "struct_ref_seq")
    refs = [row for row in refs if row.get("pdbx_strand_id") == "A"]
    require(len(refs) == 1 and refs[0].get("pdbx_db_accession") == UNIPROT[TARGET_OF[pdb]] and refs[0].get("pdbx_PDB_id_code", pdb).upper() == pdb, f"{pdb}: chain-A UniProt/entity mapping drift")
    return {"pdb_id": pdb, "atoms": atoms, "sequence": sequence, "sequence_sha256": sha_bytes(",".join(sequence).encode()), "struct_ref": refs[0]}


@lru_cache(maxsize=None)
def label_auth_for_pdb(pdb: str) -> dict[int, set[int]]:
    result: dict[int, set[int]] = {}
    for atom in source_data(pdb)["atoms"]:
        if atom["label_chain"] == "A" and atom["entity_id"] == "1" and atom["group"] == "ATOM" and atom["label_seq"]:
            result.setdefault(int(atom["label_seq"]), set()).add(int(atom["resseq"]))
    return result


def alignment_map(target: list[str], donor: list[str]) -> dict[int, int | None]:
    """Deterministic full-construct Needleman-Wunsch map of one-based labels."""
    n, m = len(target), len(donor)
    scores = [[0] * (m + 1) for _ in range(n + 1)]
    moves = [[""] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        scores[i][0], moves[i][0] = -2 * i, "U"
    for j in range(1, m + 1):
        scores[0][j], moves[0][j] = -2 * j, "L"
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            options = [(scores[i - 1][j - 1] + (2 if target[i - 1] == donor[j - 1] else -1), "D"), (scores[i - 1][j] - 2, "U"), (scores[i][j - 1] - 2, "L")]
            scores[i][j], moves[i][j] = max(options, key=lambda item: (item[0], {"D": 0, "U": 1, "L": 2}[item[1]]))
    result: dict[int, int | None] = {}
    i, j = n, m
    while i or j:
        move = moves[i][j]
        if move == "D":
            result[i] = j
            i, j = i - 1, j - 1
        elif move == "U":
            result[i] = None
            i -= 1
        else:
            j -= 1
    return result


def target_label(target_pdb: str, number: int) -> int:
    if target_pdb == "7D2V":
        if number in BACE1_ATOMS:
            return {9: 32, 73: 96, 310: 333}[number]
        require(157 <= number <= 168, f"unmapped 7D2V target residue {number}")
        return 180 + number - 157
    if number in BACE2_ATOMS:
        return {28: 16, 63: 51, 86: 74, 89: 77, 122: 110, 126: 114, 130: 118, 340: 328}[number]
    if 176 <= number <= 182:
        return 164 + number - 176
    if 286 <= number <= 287:
        return 274 + number - 286
    require(323 <= number <= 329, f"unmapped 7D5B target residue {number}")
    return 311 + number - 323


@lru_cache(maxsize=None)
def cached_alignment(target_pdb: str, pdb: str) -> dict[int, int | None]:
    return alignment_map(source_data(target_pdb)["sequence"], source_data(pdb)["sequence"])


def donor_labels(target_pdb: str, pdb: str, target_numbers: list[int]) -> dict[int, int]:
    target_data, donor_data = source_data(target_pdb), source_data(pdb)
    target_labels = {number: target_label(target_pdb, number) for number in target_numbers}
    full_map = cached_alignment(target_pdb, pdb)
    result = {}
    for number in target_numbers:
        label = target_labels[number]
        donor_label = full_map.get(label)
        require(donor_label is not None and target_data["sequence"][label - 1] == donor_data["sequence"][donor_label - 1], f"{target_pdb}->{pdb} {number}: full-sequence mapping failure")
        result[number] = donor_label
    return result


def donor_auth(pdb: str, target_number: int, kind: str) -> int:
    if pdb in {"7D2V", "7D5A", "7F1D", "7B1Q", "6EQM", "7D5B", "6JSZ", "7D5U", "7F1G"}:
        return target_number
    if pdb == "6JSN":
        return target_number + 24
    if pdb == "6PZ4":
        if kind == "loop":
            return target_number + 61
        return {9: 70, 73: 134, 310: 371}[target_number]
    raise AssertionError(pdb)


def residue_atoms(data: dict[str, Any], auth_number: int) -> list[dict[str, Any]]:
    return [atom for atom in data["atoms"] if atom["chain"] == "A" and atom["entity_id"] == "1" and atom["group"] == "ATOM" and atom["resname"] in HEAVY and atom["element"] != "H" and int(atom["resseq"]) == auth_number]


def state_completeness(atoms: list[dict[str, Any]], resname: str) -> dict[str, Any]:
    states = {}
    for state in sorted({atom["altloc"] for atom in atoms}):
        selected = [atom for atom in atoms if atom["altloc"] == state]
        positive = {atom["atom"] for atom in selected if atom["occupancy"] > 0}
        states[state or "blank"] = {
            "deposited_atom_names": sorted({atom["atom"] for atom in selected}),
            "positive_occupancy_atom_names": sorted(positive),
            "zero_occupancy_atom_names": sorted({atom["atom"] for atom in selected if atom["occupancy"] <= 0}),
            "missing_standard_heavy_atoms": sorted(HEAVY[resname] - positive),
            "occupancies": sorted({atom["occupancy"] for atom in selected}),
            "complete_standard_heavy_atoms": positive == HEAVY[resname] and len(selected) == len(HEAVY[resname]),
        }
    return states


def quality(atoms: list[dict[str, Any]]) -> dict[str, Any]:
    positive = [atom for atom in atoms if atom["occupancy"] > 0]
    factors = [atom["b_factor"] for atom in positive]
    return {
        "deposited_heavy_atom_record_count": len(atoms), "positive_occupancy_heavy_atom_count": len(positive),
        "zero_occupancy_heavy_atom_count": len(atoms) - len(positive),
        "altlocs": sorted({atom["altloc"] for atom in atoms if atom["altloc"]}),
        "B_factor_min": min(factors) if factors else None, "B_factor_max": max(factors) if factors else None,
        "B_factor_mean": sum(factors) / len(factors) if factors else None,
        "atoms_with_B_ge_80": sum(value >= HIGH_B for value in factors),
        "very_high_B_factor_flag": any(value >= HIGH_B for value in factors),
        "B_factor_flag_is_not_a_validation_cutoff": True,
    }


def context(data: dict[str, Any], segment: list[dict[str, Any]], start: int, end: int) -> dict[str, Any]:
    ligand_resseq = "506" if data["pdb_id"] == "7D2V" else "401"
    ligand_name = "66F" if data["pdb_id"] in {"7D2V", "7D5B"} else "GX6" if data["pdb_id"] in {"7D5A", "7D5U"} else "C7O" if data["pdb_id"] in {"6JSN", "6JSZ"} else "0QQ" if data["pdb_id"] in {"7F1D", "7F1G"} else "SLK" if data["pdb_id"] == "7B1Q" else "P6J" if data["pdb_id"] == "6PZ4" else "BUH"
    ligand = [atom for atom in data["atoms"] if atom["chain"] == "A" and atom["resname"] == ligand_name and atom["resseq"] == ligand_resseq and atom["element"] != "H"]
    waters = [atom for atom in data["atoms"] if atom["chain"] == "A" and atom["resname"] == "HOH" and atom["atom"] == "O" and atom["occupancy"] > 0]
    flanks = {}
    for label, number in [("before", start - 1), ("after", end + 1)]:
        atoms = residue_atoms(data, number)
        distances = [distance(atom["xyz"], other["xyz"]) for atom in segment for other in atoms]
        flanks[label] = {"resseq": number, "deposited": bool(atoms), "minimum_segment_distance_angstrom": min(distances) if distances else None, "segment_contacts_4_5A": sum(value <= 4.5 for value in distances)}
    ligand_distances = [distance(atom["xyz"], other["xyz"]) for atom in segment for other in ligand]
    water_distances = [(distance(atom["xyz"], water["xyz"]), water["resseq"]) for atom in segment for water in waters]
    return {
        "ligand": {"ccd_id": ligand_name, "resseq": ligand_resseq, "minimum_segment_distance_angstrom": min(ligand_distances) if ligand_distances else None, "segment_contacts_4_5A": sum(value <= 4.5 for value in ligand_distances)},
        "waters": {"minimum_segment_distance_angstrom": min((value for value, _ in water_distances), default=None), "contact_water_ids_4_5A": sorted({number for value, number in water_distances if value <= 4.5}, key=int)},
        "immediate_flanks": flanks, "context_does_not_validate_donor_geometry": True,
    }


def coverage_record(raw: dict[str, Any], region_id: str, region: dict[str, Any], pdb: str) -> dict[str, Any]:
    data = raw[pdb]
    target_numbers = list(range(region["start"], region["end"] + 1))
    labels = donor_labels(region["target_pdb_id"], pdb, target_numbers)
    target_sequence = raw[region["target_pdb_id"]]["sequence"]
    donor_map = {}
    states_by_residue = {}
    quality_by_residue = {}
    all_segment_atoms = []
    for number in target_numbers:
        target_label_seq = target_label(region["target_pdb_id"], number)
        donor_label = labels[number]
        auth = donor_auth(pdb, number, "loop")
        atoms = residue_atoms(data, auth)
        resname = target_sequence[target_label_seq - 1]
        require(data["sequence"][donor_label - 1] == resname and (not atoms or all(atom["resname"] == resname for atom in atoms)), f"{pdb} {number}: mapped donor residue identity drift")
        observed_auth = label_auth_for_pdb(pdb).get(donor_label, set())
        require(not observed_auth or observed_auth == {auth}, f"{pdb} {number}: author/label mapping drift")
        donor_map[str(number)] = {"target_label_seq": target_label_seq, "donor_label_seq": donor_label, "donor_auth_seq": auth, "resname": resname}
        states_by_residue[str(number)] = state_completeness(atoms, resname)
        quality_by_residue[str(number)] = quality(atoms)
        all_segment_atoms.extend(atoms)
    deposited = [number for number in target_numbers if states_by_residue[str(number)]]
    positive = [number for number in target_numbers if any(state["positive_occupancy_atom_names"] for state in states_by_residue[str(number)].values())]
    complete = [number for number in target_numbers if any(state["complete_standard_heavy_atoms"] for state in states_by_residue[str(number)].values())]
    record = {
        "pdb_id": pdb, "target": region["target"], "target_pdb_id": region["target_pdb_id"], "target_range": f"A{region['start']}-{region['end']}",
        "target_residue_count": len(target_numbers), "target_entity_id": "1", "donor_entity_id": "1", "chain": "A",
        "target_template_residue_map": donor_map, "per_residue_altloc_completeness": states_by_residue, "per_residue_quality": quality_by_residue,
        "deposited_fragment_residues": deposited, "positive_occupancy_fragment_residues": positive, "atom_complete_fragment_residues": complete,
        "deposited_fragment_count": len(deposited), "positive_occupancy_fragment_count": len(positive), "atom_complete_fragment_count": len(complete),
        "complete_local_donor_for_full_segment": len(complete) == len(target_numbers),
        "native_loop_or_target_segment_claim_allowed": False, "template_coordinates_are_target_native": False,
        "validation_status": "atom_complete_segment_candidate_requires_modeling_and_independent_validation" if len(complete) == len(target_numbers) else "fragment_only_not_a_native_segment",
        **quality(all_segment_atoms),
    }
    if pdb == "7D5U" and region_id == "7D5B_A286-287":
        record["ligand_water_flank_context"] = context(data, [atom for atom in all_segment_atoms if atom["occupancy"] > 0], region["start"], region["end"])
    return record


def atom_donation_record(data: dict[str, Any], pdb: str, target_pdb: str, number: int, resname: str) -> dict[str, Any]:
    target_label_seq = target_label(target_pdb, number)
    donor_label = donor_labels(target_pdb, pdb, [number])[number]
    auth = donor_auth(pdb, number, "atom")
    atoms = residue_atoms(data, auth)
    require(data["sequence"][donor_label - 1] == resname and (not atoms or all(atom["resname"] == resname for atom in atoms)), f"{pdb} {number}: atom donor identity drift")
    observed_auth = label_auth_for_pdb(pdb).get(donor_label, set())
    require(not observed_auth or observed_auth == {auth}, f"{pdb} {number}: atom-donor author mapping drift")
    states = state_completeness(atoms, resname)
    complete_states = [state for state, row in states.items() if row["complete_standard_heavy_atoms"]]
    return {
        "pdb_id": pdb, "target": TARGET_OF[pdb], "target_pdb_id": target_pdb, "target_residue": f"A:{resname}:{number}",
        "target_label_seq": target_label_seq, "donor_label_seq": donor_label, "donor_auth_seq": auth, "donor_entity_id": "1", "chain": "A",
        "altloc_states": states, "complete_altloc_states": complete_states, "atom_donation_candidate": bool(complete_states),
        "explicit_altloc_handling_required": any(state != "blank" for state in complete_states),
        "validated_rotamer_or_native_coordinate_claim": False, "donor_to_target_native_relabeling_allowed": False,
        "local_fitting_multiple_states_geometry_clash_contact_water_review_required": True,
        **quality(atoms),
    }


def mapping_document(raw: dict[str, Any]) -> dict[str, Any]:
    structures = {}
    mappings = []
    for pdb in PDBS:
        data = raw[pdb]
        structures[pdb] = {"target": TARGET_OF[pdb], "chain": "A", "entity_id": "1", "uniprot": UNIPROT[TARGET_OF[pdb]], "entity_sequence_length": len(data["sequence"]), "entity_sequence_sha256": data["sequence_sha256"], "raw_mmcif_sha256": RAW_SHA256[pdb], "struct_ref_seq": data["struct_ref"]}
    for target_pdb, donors, atom_spec in [("7D2V", BACE1, BACE1_ATOMS), ("7D5B", BACE2, BACE2_ATOMS)]:
        for pdb in donors:
            aligned = cached_alignment(target_pdb, pdb)
            aligned_pairs = sum(value is not None for value in aligned.values())
            identical_pairs = sum(value is not None and raw[target_pdb]["sequence"][label - 1] == raw[pdb]["sequence"][value - 1] for label, value in aligned.items())
            maps = {}
            region_numbers = range(157, 169) if target_pdb == "7D2V" else list(range(176, 183)) + list(range(286, 288)) + list(range(323, 330))
            for number, kind in [(number, "loop") for number in region_numbers] + [(number, "atom") for number in atom_spec]:
                target_label_seq = target_label(target_pdb, number)
                donor_label = donor_labels(target_pdb, pdb, [number])[number]
                maps[f"{kind}:{number}"] = {"target_label_seq": target_label_seq, "donor_label_seq": donor_label, "donor_auth_seq": donor_auth(pdb, number, kind), "resname": raw[target_pdb]["sequence"][target_label_seq - 1]}
            mappings.append({"target_pdb_id": target_pdb, "donor_pdb_id": pdb, "target": TARGET_OF[pdb], "full_construct_alignment": "Needleman-Wunsch; match=2 mismatch=-1 gap=-2; deterministic diagonal/up/left tie order; label and author identifiers separately checked", "aligned_label_pair_count": aligned_pairs, "identical_label_pair_count": identical_pairs, "full_label_map_sha256": sha_bytes(json.dumps(aligned, sort_keys=True, separators=(",", ":")).encode()), "explicit_residue_mappings": maps, "author_number_or_short_motif_alone_sufficient": False})
    return {"schema": "reversible-iris-color-change/bace-target-template-mappings/1", "mapping_policy": "full entity-1 construct sequence alignment plus explicit target-label/donor-label/donor-author residue maps; never author number or short motif alone", "structures": structures, "mappings": mappings}


def assert_scientific_findings(coverage: dict[str, Any], atoms: dict[str, Any]) -> None:
    rows = {(region["target_range"], row["pdb_id"]): row for region in coverage["regions"] for row in region["donors"]}
    expected_counts = {
        ("A157-168", "7D2V"): (0, 0), ("A157-168", "7D5A"): (0, 0), ("A157-168", "7F1D"): (1, 1),
        ("A157-168", "7B1Q"): (4, 4), ("A157-168", "6JSN"): (3, 3), ("A157-168", "6PZ4"): (4, 4), ("A157-168", "6EQM"): (2, 2),
        ("A176-182", "7D5B"): (0, 0), ("A176-182", "6JSZ"): (0, 0), ("A176-182", "7D5U"): (0, 0), ("A176-182", "7F1G"): (0, 0),
        ("A286-287", "7D5U"): (2, 2), ("A323-329", "6JSZ"): (1, 1), ("A323-329", "7D5U"): (3, 1), ("A323-329", "7F1G"): (0, 0),
    }
    for key, counts in expected_counts.items():
        require((rows[key]["deposited_fragment_count"], rows[key]["atom_complete_fragment_count"]) == counts, f"coverage finding drift: {key}")
    require(all(not row["native_loop_or_target_segment_claim_allowed"] and not row["template_coordinates_are_target_native"] for row in rows.values()), "fragment/native-coordinate boundary drift")
    require(all(not row["complete_local_donor_for_full_segment"] for key, row in rows.items() if key[0] != "A286-287"), "unexpected complete local segment donor")
    require(rows[("A286-287", "7D5U")]["complete_local_donor_for_full_segment"], "7D5U atom-complete segment candidate missing")
    require(rows[("A323-329", "6JSZ")]["deposited_fragment_residues"] == [329] and rows[("A323-329", "7D5U")]["deposited_fragment_residues"] == [327, 328, 329] and rows[("A323-329", "7D5U")]["atom_complete_fragment_residues"] == [329], "A323-329 fragment partition drift")
    require(all(not any(number in rows[("A323-329", pdb)]["deposited_fragment_residues"] for pdb in BACE2) for number in range(323, 327)), "A323-326 unexpectedly observed")
    high = rows[("A286-287", "7D5U")]
    require(high["very_high_B_factor_flag"] and high["B_factor_max"] == 177.44 and "ligand_water_flank_context" in high, "7D5U high-B/context flag drift")
    atom_rows = {(row["target_residue"], row["pdb_id"]): row for row in atoms["residues"]}
    for residue in ["A:LYS:9", "A:GLN:73", "A:GLU:310"]:
        require({pdb for pdb in BACE1 if atom_rows[(residue, pdb)]["atom_donation_candidate"]} == {"6EQM", "6PZ4", "7B1Q"}, f"BACE1 donor partition drift: {residue}")
    require(atom_rows[("A:LYS:9", "7B1Q")]["complete_altloc_states"] == ["A", "B"] and atom_rows[("A:LYS:9", "7B1Q")]["explicit_altloc_handling_required"], "7B1Q alternate-state donor drift")
    expected_bace2 = {"A:ARG:28": set(), "A:TYR:63": set(), "A:LYS:86": set(), "A:GLN:89": set(), "A:GLU:122": set(), "A:LEU:126": {"6JSZ", "7F1G"}, "A:LYS:130": {"6JSZ"}, "A:THR:340": {"6JSZ", "7D5U", "7F1G"}}
    for residue, donors in expected_bace2.items():
        require({pdb for pdb in BACE2 if atom_rows[(residue, pdb)]["atom_donation_candidate"]} == donors, f"BACE2 donor partition drift: {residue}")


def model_policy() -> dict[str, Any]:
    return {
        "schema": "reversible-iris-color-change/bace-model-uncertainty-policy/1", "status": "TEMPLATE_FEASIBILITY_BLOCKED", "executed": False,
        "atom_origin_vocabulary": ["observed_deposited", "observed_deposited_altloc", "unobserved_not_modeled", "modeled_loop", "modeled_sidechain", "template_derived", "relaxed", "synthetic", "H"],
        "atom_level_origin_ledger_required": True, "observed_atoms_fixed_unless_separately_labeled": True, "missing_native_distances": None,
        "template_coordinates_target_native_by_default": False, "modeled_contacts_native_contact_recovery": False,
        "conditional_future_model_contract": {"maximum_template_lineages": 2, "modeling_seeds_per_lineage": 3, "modeling_seeds": MODELING_SEEDS, "model_counts": {"7D2V": 6, "7D5B_AA": 6, "7D5B_AB": 6, "7D5B_BA": 6, "7D5B_BB": 6}, "absolute_model_cap": 30, "docking_cartesian_expansion_allowed": False, "all_failures_retained": True, "model_spread_retained": True},
        "serious_loop_and_sidechain_modeling_required": True,
        "independent_geometry_validation_required": ["topology", "continuity", "closure", "anchors", "bonds", "angles", "chirality", "cis-trans", "Ramachandran", "rotamer", "Cbeta", "all-atom clashes", "ligand", "water", "observed-displacement"],
        "independent_MolProbity_or_PHENIX_class_validator_required": True, "package_installation_alone_activates_modeling": False,
        "activation_requirements": ["validated serious loop/sidechain modeler", "independent MolProbity/PHENIX-class geometry validator", "explicit template and atom-origin ledgers", "multiple states and failure/spread retention", "separate modeling authorization and validation review"],
        "generated_models": [], "generated_model_count": 0, "eligible_state_count": 0, "candidate_promotion_allowed": False,
    }


def toolchain_inventory() -> dict[str, Any]:
    roles = {
        "PDB2PQR": "diagnostic repair/debump only; not internal-loop modeling or independent geometry validation",
        "RDKit": "molecular graph/chemistry toolkit; not a receptor loop/sidechain modeler or independent protein-geometry validator",
        "Gemmi": "structure parsing/manipulation; not loop/sidechain modeling or independent validation",
        "ProDy": "structure analysis; not loop/sidechain modeling or independent validation",
        "scipy": "numerical algorithms; not loop/sidechain modeling or independent validation",
        "Vina": "docking engine; not a receptor modeler or independent validator", "Meeko": "ligand/receptor preparation; not a receptor modeler or independent validator",
        "MODELLER_or_equivalent": "required serious modeling role; installation alone would not validate or activate it",
        "MolProbity_or_PHENIX_class": "required independent geometry-validation role",
    }
    return {"schema": "reversible-iris-color-change/bace-template-toolchain/1", "inspection_scope": "deterministic Wave 14 capability contract; no host package or executable presence is recorded and no claim is made about uninspected external systems", "deterministic_capabilities": {"offline_raw_mmcif_recomputation": "Python standard library", "full_construct_sequence_mapping": "Python standard library", "receipt_and_hash_verification": "Python standard library", "third_party_packages_required": False}, "role_boundaries": roles, "validated_modeling_and_independent_validation_toolchain_provisioned": False, "modeling_activation_allowed": False, "software_installed_by_wave14": False}


def redocking_gates() -> dict[str, Any]:
    return {"same_frame_symmetry_aware_exact_mapped_native_heavy_atom_RMSD_max_angstrom": 2.0, "alignment_allowed": False, "reference_substitution_allowed": False, "seed_relaxation_allowed": False, "all_required_native_catalytic_contacts_both_targets": True, "every_seed": SEEDS, "affinity_score_is_pose_validation": False}


def run_manifest_document() -> dict[str, Any]:
    model = model_policy()
    return {"schema": "reversible-iris-color-change/bace-template-feasibility-run-manifest/1", "wave": 14, "date": "2026-12-16", "base_commit": BASE_COMMIT, "branch": BRANCH, "status": "TEMPLATE_FEASIBILITY_BLOCKED", "generated_model_count": 0, "generated_models": [], "eligible_state_count": 0, "conditional_future_model_cap": 30, "conditional_future_model_counts": model["conditional_future_model_contract"]["model_counts"], "executable_planned_docking_run_count": 0, "planned_docking_runs": [], "actual_docking_run_count": 0, "completed_docking_run_count": 0, "failed_docking_run_count": 0, "docking_executed": False, "docking_engine_invoked": False, "scores": [], "rmsd_values": [], "candidate_promotion_allowed": False, "acceptance": redocking_gates() | {"passed": False}, "historical_wave13": {"manifest_sha256": WAVE13_MANIFEST_SHA256, "receipt_sha256": WAVE13_RECEIPT_SHA256, "independent_structural_blocker_count": 19, "candidate_state_count": 4, "eligible_state_count": 0, "actual_run_count": 0, "manifest_unchanged": True}, "next_scope_permitted": False}


def verify_wave13_semantics() -> dict[str, Any]:
    require(sha(WAVE13 / "receipt.json") == WAVE13_RECEIPT_SHA256 and sha(WAVE13 / "run_manifest.json") == WAVE13_MANIFEST_SHA256, "Wave 13 historical pins drift")
    command = [sys.executable, "-B", "-S", str(REPO_ROOT / "analysis" / "verify_bace_receptor_state_policy.py"), "--dossier", str(WAVE13), "--receipt-sha256", WAVE13_RECEIPT_SHA256, "--json"]
    completed = subprocess.run(command, capture_output=True, text=True, check=False)
    require(completed.returncode == 0, f"pinned Wave 13 semantic verification failed: {completed.stderr.strip()}")
    result = json.loads(completed.stdout)
    require(result.get("ok") is True and result.get("status") == "PREPARATION_BLOCKED" and [result.get(key) for key in ["candidate_states", "eligible_states", "executable_planned_runs", "actual_runs", "blockers_verified"]] == [4, 0, 0, 0, 19], "Wave 13 verifier result semantics drift")
    return {"command": "python -B -S analysis/verify_bace_receptor_state_policy.py --receipt-sha256 c6c8476d725a6a58759f976311bcb72aec8d847411cc7889e7eb656ad9cad2fe --json", "receipt_sha256": WAVE13_RECEIPT_SHA256, "status": "PREPARATION_BLOCKED", "candidate_states": 4, "eligible_states": 0, "actual_runs": 0, "blockers_verified": 19}


def state_reference_policy() -> dict[str, Any]:
    wave13_native = load_json(WAVE13 / "native_contact_inventory.json")
    wave13_verification = verify_wave13_semantics()
    states = {}
    for state, state_id in STATE_IDS.items():
        relative = f"candidate-states/{state_id}.json"
        path = WAVE13 / relative
        document = load_json(path)
        require(document["candidate_state_id"] == state_id and not document["eligible"] and document["docking_run_count"] == 0, f"Wave 13 {state} state semantics drift")
        states[state] = {"reference_path": f"analysis/bace-receptor-state-policy-run-2026-12-16/{relative}", "reference_sha256": sha(path), "native_contact_inventory_path": "analysis/bace-receptor-state-policy-run-2026-12-16/native_contact_inventory.json", "native_contact_inventory_sha256": sha(WAVE13 / "native_contact_inventory.json"), "native_coordinate_sha256": wave13_native["targets"]["7D5B"]["native_coordinate_sha256"], "modeled_contacts_are_native_recovery": False, "template_waters_target_native": False, "eligible": False}
    require(len(set(row["reference_sha256"] for row in states.values())) == 4, "AA/AB/BA/BB reference substitution")
    return {"schema": "reversible-iris-color-change/bace-template-state-references/1", "deposited_ligand": "66F", "deposited_reference_frames": "Wave 11/13 deposited frames only", "wave13_pinned_verification": wave13_verification, "state_specific_AA_AB_BA_BB_inventories": states, "other_13_altloc_residues_unresolved": OTHER_ALTLOCS, "partial_water_ids_excluded_by_identity": PARTIAL_WATER_IDS, "partial_water_occupancy_promotion_allowed": False, "template_waters_target_native": False, "unchanged_redocking_gates": redocking_gates()}


def historical_preservation() -> dict[str, Any]:
    wave13_blockers = load_json(WAVE13 / "blockers.json")
    wave13_manifest = load_json(WAVE13 / "run_manifest.json")
    require(wave13_blockers["independent_structural_blocker_count"] == len(wave13_blockers["blockers"]) == 19 and wave13_manifest["status"] == "PREPARATION_BLOCKED" and wave13_manifest["actual_run_count"] == 0, "Wave 13 blocker/no-run semantics drift")
    return {"schema": "reversible-iris-color-change/bace-template-historical-preservation/1", "wave11": tree_record(SOURCE), "wave12": tree_record(WAVE12), "wave13": tree_record(WAVE13), "wave11_wave13_artifacts_modified": False, "wave13_independent_blocker_count": 19, "wave13_blockers": wave13_blockers["blockers"], "all_19_blockers_independently_unresolved": True}


def report_text(coverage: dict[str, Any], atoms: dict[str, Any], historical: dict[str, Any]) -> str:
    rows = {(region["target_range"], row["pdb_id"]): row for region in coverage["regions"] for row in region["donors"]}
    high = rows[("A286-287", "7D5U")]
    return f"""# Wave 14 — BACE template/model feasibility

## Status: TEMPLATE_FEASIBILITY_BLOCKED

This offline additive AI-assisted hobby-research dossier inventories template feasibility only. **Generated models: 0; eligible states: 0; executable planned docking runs: 0; actual docking runs: 0; candidate promotions: 0.** No coordinate modeling, receptor repair, docking, network access, package installation, or new structure download occurred.

All **{historical['wave13_independent_blocker_count']} Wave 13 blockers remain independently unresolved**. Wave 11-13 artifacts and receipts are preserved byte-for-byte; unified `14/85/21` receipt accounting is unchanged.

## Raw-mmCIF template coverage (7D2V A157-168)

No complete local donor covers all 12 residues, and A161-165 LNQSE are unobserved in every same-target deposit. Target-numbered fragment coverage is: **7D5A 0/12; 7F1D A157 only; 7B1Q A157-160; 6JSN A157-158/A168 via A181-182/A192; 6PZ4 A157/A166-168 via A218/A227-229; 6EQM A167-168**. These fragments cannot be called a native loop. Complete-loop donor count: **0**.

## Raw-mmCIF template coverage (7D5B)

- **A176-182:** zero same-target residue coverage in 6JSZ, 7D5U and 7F1G; complete-segment donors: **0**.
- **A286-287:** one atom-complete candidate, 7D5U S286-E287. Its maximum B factor is **{high['B_factor_max']:.2f} A^2** with {high['atoms_with_B_ge_80']} positive-occupancy atoms at B >= 80. The exact GX6/water/immediate-flank context is recorded, not omitted; this candidate is **unvalidated**, not native target geometry.
- **A323-329:** 6JSZ only Y329; 7D5U partial L327/N328 plus complete Y329; 7F1G none. A323-326 are absent everywhere local. Complete-segment donors: **0**.

## Atom-donation candidates

- **BACE1:** LYS9, GLN73 and GLU310 have complete standard heavy-atom sets in 6EQM and 6PZ4. 7B1Q also has complete sets, with LYS9 complete alternate A/B states requiring explicit altloc handling; GLN73 and GLU310 are blank-altloc complete. Other same-target structures are partial as independently derived, not assumed. These are atom-donation candidates only, never validated rotamers or target-native coordinates.
- **BACE2:** no complete same-target donor exists for ARG28, TYR63, LYS86, GLN89 or GLU122. LEU126 CD1/CD2 donors are 6JSZ and 7F1G; LYS130 NZ donor is 6JSZ; THR340 donors are 6JSZ, 7F1G and 7D5U. Every candidate still requires local fitting, multiple states, geometry/clash/contact/water review. Author residue numbers and short motifs alone are never mapping evidence.

## Conditional future modeling contract — not executed

Atom-level origins must distinguish `observed_deposited`, `observed_deposited_altloc`, `unobserved_not_modeled`, `modeled_loop`, `modeled_sidechain`, `template_derived`, `relaxed`, `synthetic` and `H`. Observed atoms remain fixed unless separately labeled; missing native distances are null. The conditional cap is two template lineages x three modeling seeds: **6 7D2V models plus 6 per 7D5B AA/AB/BA/BB state = absolute cap 30**, with no docking Cartesian expansion. All failures and model spread must be retained.

Serious loop/sidechain modeling and independent MolProbity/PHENIX-class geometry validation are required: topology, continuity, closure, anchors, bonds, angles, chirality, cis-trans, Ramachandran, rotamer, Cbeta, all-atom clashes, ligand, water and observed-displacement checks. Package installation alone cannot activate modeling. No validated modeling+independent-validation toolchain is provisioned for Wave 14. PDB2PQR repair/debump is not internal-loop modeling or independent validation; RDKit/Gemmi/ProDy/scipy are not substitutes; Vina/Meeko are not modelers. This is not an exhaustive claim about tools outside the inspected/provisioned environment.

## Deposited state references and unchanged gates

State-specific deposited 66F ligand/contact/water references remain separate for AA, AB, BA and BB. The pinned Wave 13 verifier independently revalidates all four native-contact and water semantics before these references are accepted. Modeled contacts are never native-contact recovery. The other 13 altlocs remain unresolved; partial waters are excluded by identity; template waters are never target-native. The unchanged future redocking gates are same-frame symmetry-aware exact-mapped heavy-atom RMSD <=2.0 A for every seed {SEEDS}, all required native catalytic contacts on both targets, and no alignment/reference substitution/seed relaxation/affinity-as-pose-validation.

## Dossier and verification

- `template_coverage_inventory.json`, `atom_donation_inventory.json`: exact per-residue, per-altloc, occupancy/B-factor and context inventories recomputed from all 11 pinned raw mmCIF files.
- `target_template_mappings.json`, `source_provenance.json`, `historical-preservation.json`: full-construct/entity mappings, hashes and unchanged Wave 11-13 evidence.
- `model_uncertainty_policy.json`, `toolchain_inventory.json`, `state_reference_policy.json`, `blockers.json`, `run_manifest.json`: conditional contract, inspected-tool boundary, state-specific references, 19 unresolved blockers and exact zero counts.
- `receipt.json`: complete output and analysis-source hashes. The standalone verifier independently reparses raw structures and requires an external receipt SHA-256. Generation is standard-library/no-site-packages deterministic, validates disjoint output paths, stages in a sibling directory, and atomically replaces only a validated Wave 14 dossier. Adversarial tests cover mapping, occupancy, altloc, high-B/context, native-relabeling, coordinated Wave 13 state substitution, stale success, gate drift, safe output and clean regeneration.

**Claim boundary:** template feasibility is blocked. No models, eligible states, docking, pose recovery, affinity, selectivity, iris efficacy, safety, reversibility, PK, clinical readiness, dose/regimen or human/animal-use recommendation is established.
"""


def _generate_dossier(out: Path) -> None:
    raw = {pdb: source_data(pdb) for pdb in PDBS}
    mappings = mapping_document(raw)
    coverage = {"schema": "reversible-iris-color-change/bace-template-coverage/1", "completeness_policy": "standard deposited amino-acid heavy atoms; zero occupancy unobserved; each altloc separate; no altloc union, averaging or promotion", "B_factor_policy": f"record exact values and flag any B >= {HIGH_B:.1f}; flag is contextual and not a validation cutoff", "regions": []}
    for region_id, region in REGIONS.items():
        coverage["regions"].append({"region_id": region_id, "target_range": f"A{region['start']}-{region['end']}", "target_pdb_id": region["target_pdb_id"], "target": region["target"], "donors": [coverage_record(raw, region_id, region, pdb) for pdb in region["donors"]]})
    atom_rows = []
    for target_pdb, donors, spec in [("7D2V", BACE1, BACE1_ATOMS), ("7D5B", BACE2, BACE2_ATOMS)]:
        for number, resname in spec.items():
            for pdb in donors:
                atom_rows.append(atom_donation_record(raw[pdb], pdb, target_pdb, number, resname))
    atoms = {"schema": "reversible-iris-color-change/bace-atom-donation-inventory/1", "completeness_policy": "complete means one explicitly retained altloc state contains every standard heavy atom at positive occupancy; no cross-altloc union", "residues": atom_rows}
    assert_scientific_findings(coverage, atoms)
    historical = historical_preservation()
    states = state_reference_policy()
    model = model_policy()
    tools = toolchain_inventory()
    blockers = {"schema": "reversible-iris-color-change/bace-template-feasibility-blockers/1", "status": "TEMPLATE_FEASIBILITY_BLOCKED", "acceptance_passed": False, "wave13_independent_structural_blocker_count": 19, "all_19_blockers_independently_unresolved": True, "wave13_blockers": historical["wave13_blockers"], "template_feasibility_findings": ["7D2V_A157-168_NO_COMPLETE_LOCAL_DONOR", "7D5B_A176-182_NO_SAME_TARGET_COVERAGE", "7D5B_A286-287_HIGH_B_UNVALIDATED_SINGLE_CANDIDATE", "7D5B_A323-329_INCOMPLETE_NO_A323-326_COVERAGE", "NO_VALIDATED_MODELING_AND_INDEPENDENT_VALIDATION_TOOLCHAIN"], "generated_model_count": 0, "eligible_state_count": 0, "candidate_promotion_allowed": False}
    manifest = run_manifest_document()
    no_runs = {"schema": "reversible-iris-color-change/bace-template-no-models-or-docking/1", "status": "TEMPLATE_FEASIBILITY_BLOCKED", "generated_model_count": 0, "eligible_state_count": 0, "executable_planned_docking_run_count": 0, "actual_docking_run_count": 0, "docking_executed": False, "models": [], "scores": [], "rmsd_values": [], "reason": "template coverage is fragmentary or unvalidated, all 19 Wave 13 blockers remain unresolved, and no validated modeling plus independent-validation toolchain is provisioned"}
    provenance = {"schema": "reversible-iris-color-change/bace-template-source-provenance/1", "structures": {pdb: {"raw_mmcif": f"analysis/bace-pair-readiness-run-2026-12-15/raw/structures/{pdb}.cif", "raw_mmcif_sha256": RAW_SHA256[pdb], "entity_id": "1", "chain": "A", "entity_sequence_sha256": raw[pdb]["sequence_sha256"], "coordinates_modeled": False} for pdb in PDBS}, "wave13_manifest_sha256": WAVE13_MANIFEST_SHA256, "wave13_receipt_sha256": WAVE13_RECEIPT_SHA256, "wave11_wave13_artifacts_modified": False, "raw_structure_modifications": False, "network_access": False, "software_installed": False, "new_structure_downloads": False, "coordinate_modeling_invoked": False, "receptor_repair_or_conversion_invoked": False, "docking_engine_invoked": False}
    environment = {"schema": "reversible-iris-color-change/bace-template-environment/1", "runtime_contract": "Python standard library with site-packages disabled; no host package presence or Python patch version is semantic", "third_party_packages_required": False, "network_access": False, "software_installed": False, "coordinate_modeling_invoked": False, "receptor_repair_or_conversion_invoked": False, "docking_engine_invoked": False, "other_repositories_modified": False}
    commands = expected_commands()
    execution = {"status": "TEMPLATE_FEASIBILITY_BLOCKED", "generated_models": 0, "eligible_states": 0, "executable_planned_docking_runs": 0, "actual_docking_runs": 0, "coordinate_modeling_invoked": False, "receptor_repair_or_conversion_invoked": False, "docking_executed": False, "software_installed": False, "network_access": False, "wave13_blockers_retained": 19}
    for relative, document in [("target_template_mappings.json", mappings), ("template_coverage_inventory.json", coverage), ("atom_donation_inventory.json", atoms), ("model_uncertainty_policy.json", model), ("toolchain_inventory.json", tools), ("state_reference_policy.json", states), ("historical-preservation.json", historical), ("blockers.json", blockers), ("run_manifest.json", manifest), ("raw_outputs/no_models_or_docking.json", no_runs), ("source_provenance.json", provenance), ("provenance/environment.json", environment), ("provenance/commands.json", commands)]:
        write_json(out / relative, document)
    write_bytes(out / "provenance" / "scientific-driver-execution.log", (json.dumps(execution, sort_keys=True) + "\n").encode())
    write_bytes(out / "BACE_TEMPLATE_FEASIBILITY.md", report_text(coverage, atoms, historical).encode())
    print(json.dumps(execution, sort_keys=True))


def expected_commands() -> dict[str, Any]:
    return {"schema": "reversible-iris-color-change/bace-template-commands/1", "scientific_driver": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/run_bace_template_feasibility.py --execute", "receipt_regeneration": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/run_bace_template_feasibility.py --finalize", "standalone_verifier": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_bace_template_feasibility.py --receipt-sha256 <release-receipt-sha256> --json", "focused_tests": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -m unittest analysis.test_bace_template_feasibility -v", "historical_wave13_verifier": "python -B -S analysis/verify_bace_receptor_state_policy.py --receipt-sha256 c6c8476d725a6a58759f976311bcb72aec8d847411cc7889e7eb656ad9cad2fe --json", "historical_wave13_tests": "python -B -m unittest analysis.test_bace_receptor_state_policy -v", "unified_receipt_verifier": "python -B analysis/verify_wave_receipts.py --check-explorer --json", "unified_receipt_tests": "python -B -m unittest analysis.test_verify_wave_receipts -v", "external_pin": ".github/workflows/bace-template-feasibility.yml contains the final literal receipt SHA-256", "mutation_test_pin_policy": "in-process no-pin calls are temporary mutation tests only; production CLI always requires --receipt-sha256"}


GENERATED_FILES = {
    "BACE_TEMPLATE_FEASIBILITY.md", "atom_donation_inventory.json", "blockers.json", "historical-preservation.json",
    "model_uncertainty_policy.json", "provenance/commands.json", "provenance/environment.json",
    "provenance/scientific-driver-execution.log", "raw_outputs/no_models_or_docking.json", "run_manifest.json",
    "source_provenance.json", "state_reference_policy.json", "target_template_mappings.json",
    "template_coverage_inventory.json", "toolchain_inventory.json",
}


def validate_output_path(out: Path) -> Path:
    out = out.resolve()
    require(out != REPO_ROOT and not REPO_ROOT.is_relative_to(out), "output must not equal or contain the repository")
    for input_root in [SOURCE, WAVE12, WAVE13]:
        input_root = input_root.resolve()
        require(out != input_root, f"output must be disjoint from input/history: {input_root}")
        require(not out.is_relative_to(input_root), f"output must not be inside input/history: {input_root}")
        require(not input_root.is_relative_to(out), f"output must not contain input/history: {input_root}")
    return out


def validate_existing_source_provenance(document: Any) -> None:
    keys = {"schema", "structures", "wave13_manifest_sha256", "wave13_receipt_sha256", "wave11_wave13_artifacts_modified", "raw_structure_modifications", "network_access", "software_installed", "new_structure_downloads", "coordinate_modeling_invoked", "receptor_repair_or_conversion_invoked", "docking_engine_invoked"}
    require(isinstance(document, dict) and set(document) == keys and document.get("schema") == "reversible-iris-color-change/bace-template-source-provenance/1", "existing source-provenance keys/schema drift")
    require(document["wave13_manifest_sha256"] == WAVE13_MANIFEST_SHA256 and document["wave13_receipt_sha256"] == WAVE13_RECEIPT_SHA256, "existing source-provenance Wave 13 identity drift")
    for key in ["wave11_wave13_artifacts_modified", "raw_structure_modifications", "network_access", "software_installed", "new_structure_downloads", "coordinate_modeling_invoked", "receptor_repair_or_conversion_invoked", "docking_engine_invoked"]:
        require(document[key] is False, f"existing source-provenance execution flag drift: {key}")
    require(set(document["structures"]) == set(PDBS), "existing source-provenance structure inventory drift")
    for pdb in PDBS:
        row = document["structures"][pdb]
        expected_path = f"analysis/bace-pair-readiness-run-2026-12-15/raw/structures/{pdb}.cif"
        require(set(row) == {"raw_mmcif", "raw_mmcif_sha256", "entity_id", "chain", "entity_sequence_sha256", "coordinates_modeled"} and row["raw_mmcif"] == expected_path and row["raw_mmcif_sha256"] == RAW_SHA256[pdb] and row["entity_id"] == "1" and row["chain"] == "A" and row["coordinates_modeled"] is False, f"existing source-provenance identity drift: {pdb}")
        require(row["entity_sequence_sha256"] == source_data(pdb)["sequence_sha256"], f"existing source-provenance sequence identity drift: {pdb}")


def validate_existing_wave14_output(out: Path, check_analysis_sources: bool = True) -> None:
    if not out.exists():
        return
    require(out.is_dir(), "existing output is not a directory")
    actual_files = {path.relative_to(out).as_posix() for path in out.rglob("*") if path.is_file()}
    actual_directories = {path.relative_to(out).as_posix() for path in out.rglob("*") if path.is_dir()}
    receipt_path = out / "receipt.json"
    expected_files = GENERATED_FILES | ({"receipt.json"} if receipt_path.exists() else set())
    require(actual_files == expected_files, "existing Wave 14 exact file inventory drift")
    require(actual_directories == {"provenance", "raw_outputs"}, "existing Wave 14 directory inventory drift")
    manifest = load_json(out / "run_manifest.json")
    require(manifest == run_manifest_document(), "existing complete Wave 14 manifest/source identity drift")
    validate_existing_source_provenance(load_json(out / "source_provenance.json"))
    if not receipt_path.exists():
        return
    receipt = load_json(receipt_path)
    require(isinstance(receipt, dict) and receipt.get("schema") == "reversible-iris-color-change/bace-template-feasibility-receipt/1" and receipt.get("wave") == 14 and receipt.get("date") == "2026-12-16" and receipt.get("base_commit") == BASE_COMMIT and receipt.get("branch") == BRANCH and receipt.get("status") == "TEMPLATE_FEASIBILITY_BLOCKED", "existing receipt identity drift")
    require(receipt.get("acceptance_passed") is False and receipt.get("claim_flags") == claim_flags() and receipt.get("candidate_promotion_allowed") is False, "existing receipt acceptance/claim semantics drift")
    require([receipt.get(key) for key in ["generated_model_count", "eligible_state_count", "executable_planned_docking_run_count", "actual_docking_run_count"]] == [0, 0, 0, 0] and receipt.get("docking_executed") is False, "existing receipt model/docking counts drift")
    require(receipt.get("historical_wave13") == {"manifest_sha256": WAVE13_MANIFEST_SHA256, "receipt_sha256": WAVE13_RECEIPT_SHA256, "independent_structural_blocker_count": 19, "manifest_unchanged": True}, "existing receipt Wave 13 identity drift")
    require(receipt.get("structure_identity_pins") == {pdb: {"raw_mmcif_sha256": RAW_SHA256[pdb]} for pdb in PDBS}, "existing receipt raw structure identity drift")
    require(receipt.get("expected_file_inventory") == sorted(GENERATED_FILES) and set(receipt.get("outputs", {})) == GENERATED_FILES, "existing receipt file inventory drift")
    for relative, expected in receipt["outputs"].items():
        path = (out / relative).resolve()
        require(not Path(relative).is_absolute() and ".." not in Path(relative).parts and path.is_relative_to(out) and path.is_file(), f"existing receipt output path drift: {relative}")
        require(expected == meta(path), f"existing receipt-bound output hash drift: {relative}")
    source_names = {"analysis/run_bace_template_feasibility.py", "analysis/verify_bace_template_feasibility.py", "analysis/test_bace_template_feasibility.py"}
    require(set(receipt.get("analysis_sources", {})) == source_names, "existing receipt analysis-source inventory drift")
    if check_analysis_sources:
        for relative, digest in receipt["analysis_sources"].items():
            require(sha(REPO_ROOT / relative) == digest, f"existing receipt analysis-source hash drift: {relative}")


def validate_generated_stage(stage: Path) -> None:
    actual = {path.relative_to(stage).as_posix() for path in stage.rglob("*") if path.is_file() and path != stage / "receipt.json"}
    require(actual == GENERATED_FILES, "generated stage file inventory drift")
    manifest = load_json(stage / "run_manifest.json")
    require(manifest == run_manifest_document(), "generated stage complete manifest/source identity drift")


def scientific_run(out: Path = OUT) -> None:
    out = validate_output_path(out)
    validate_existing_wave14_output(out)
    existed = out.exists()
    if existed:
        for name in ["receipt.json", "BACE_TEMPLATE_FEASIBILITY.md"]:
            path = out / name
            if path.exists():
                path.unlink()
    out.parent.mkdir(parents=True, exist_ok=True)
    stage = Path(tempfile.mkdtemp(prefix=f".{out.name}.stage-", dir=out.parent))
    backup = None
    try:
        _generate_dossier(stage)
        validate_generated_stage(stage)
        if existed:
            backup = Path(tempfile.mkdtemp(prefix=f".{out.name}.backup-", dir=out.parent))
            backup.rmdir()
            os.replace(out, backup)
        try:
            os.replace(stage, out)
        except Exception:
            if backup is not None and backup.exists() and not out.exists():
                os.replace(backup, out)
                backup = None
            raise
        if backup is not None:
            shutil.rmtree(backup)
            backup = None
    finally:
        if stage.exists():
            shutil.rmtree(stage)
        if backup is not None and backup.exists() and not out.exists():
            os.replace(backup, out)


def claim_flags() -> dict[str, Any]:
    return {"template_feasibility_inventory_defined": True, "models": False, "generated_models": False, "eligible_states": False, "candidate_promotion": False, "model_geometry_validation": False, "docking": False, "executable_planned_docking_runs": False, "actual_docking_runs": False, "pose_recovery": False, "native_contact_recovery": False, "affinity": False, "selectivity": False, "iris_efficacy": False, "safety": False, "reversibility": False, "pharmacokinetics": False, "clinical_readiness": False, "dose_or_regimen": False, "human_or_animal_use_recommendation": False}


def finalize(out: Path = OUT) -> None:
    out = validate_output_path(out)
    validate_existing_wave14_output(out, check_analysis_sources=False)
    receipt_path = out / "receipt.json"
    manifest = load_json(out / "run_manifest.json")
    historical = load_json(out / "historical-preservation.json")
    validate_generated_stage(out)
    files = sorted(path for path in out.rglob("*") if path.is_file() and path != receipt_path)
    sources = {f"analysis/{name}": sha(REPO_ROOT / "analysis" / name) for name in ["run_bace_template_feasibility.py", "verify_bace_template_feasibility.py", "test_bace_template_feasibility.py"]}
    receipt = {"schema": "reversible-iris-color-change/bace-template-feasibility-receipt/1", "wave": 14, "date": "2026-12-16", "base_commit": BASE_COMMIT, "branch": BRANCH, "status": "TEMPLATE_FEASIBILITY_BLOCKED", "generated_model_count": 0, "eligible_state_count": 0, "executable_planned_docking_run_count": 0, "actual_docking_run_count": 0, "docking_executed": False, "candidate_promotion_allowed": False, "acceptance_passed": False, "conditional_future_model_cap": 30, "historical_wave13": {"manifest_sha256": WAVE13_MANIFEST_SHA256, "receipt_sha256": WAVE13_RECEIPT_SHA256, "independent_structural_blocker_count": 19, "manifest_unchanged": True}, "structure_identity_pins": {pdb: {"raw_mmcif_sha256": RAW_SHA256[pdb]} for pdb in PDBS}, "historical_preservation": {wave: historical[wave] for wave in ["wave11", "wave12", "wave13"]}, "claim_flags": claim_flags(), "unified_wave_accounting": {"additive_template_feasibility_receipt": True, "included_in_unified_numerical_wave_count": False, "existing_unified_counts_expected": {"runs": 14, "outputs": 85, "tracked_input_pins": 21}, "unified_wave_receipt_counts_modified": False}, "wave13_independent_structural_blocker_count": 19, "analysis_sources": sources, "expected_file_inventory": [rel(path, out) for path in files], "outputs": {rel(path, out): meta(path) for path in files}}
    require(manifest["generated_model_count"] == manifest["eligible_state_count"] == manifest["executable_planned_docking_run_count"] == manifest["actual_docking_run_count"] == 0 and historical["all_19_blockers_independently_unresolved"], "finalization manifest/historical semantics drift")
    descriptor, temporary_name = tempfile.mkstemp(prefix=".receipt-", dir=out)
    os.close(descriptor)
    temporary = Path(temporary_name)
    try:
        write_json(temporary, receipt)
        os.replace(temporary, receipt_path)
    finally:
        if temporary.exists():
            temporary.unlink()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--execute", action="store_true")
    parser.add_argument("--finalize", action="store_true")
    args = parser.parse_args()
    require(args.execute != args.finalize, "choose exactly one of --execute or --finalize")
    if args.execute:
        scientific_run(args.out.resolve())
    else:
        finalize(args.out.resolve())


if __name__ == "__main__":
    main()
