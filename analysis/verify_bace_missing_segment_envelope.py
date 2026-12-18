#!/usr/bin/env python3
"""Independent offline verifier for the additive Wave 18 envelope dossier.

Recomputes every graph, anchor, shortest path, hydrogen extension, exact AABB
margin, classification and blocker derivative from repository-relative raw
sources. The generator is never imported. No network or third-party package is
used and both --online and --offline are explicitly local/no-network modes.
"""
from __future__ import annotations

import argparse
import copy
import csv
import hashlib
import heapq
import io
import json
import math
import os
import re
import shlex
import shutil
import socket
import tempfile
import types
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
RAW = REPO_ROOT / "analysis/bace-pair-readiness-run-2026-12-15/raw/structures/7D5B.cif"
NATIVE_SDF = REPO_ROOT / "analysis/bace-pair-readiness-run-2026-12-15/reference-poses/7D5B_66F.sdf"
REALIZED_BOX = REPO_ROOT / "analysis/bace-verubecestat-redocking-run-2026-12-15/box_definitions.json"
WAVE13 = REPO_ROOT / "analysis/bace-receptor-state-policy-run-2026-12-16"
WAVE17 = REPO_ROOT / "analysis/bace2-donor-census-run-2026-12-18"
OUT = REPO_ROOT / "analysis/bace-missing-segment-envelope-run-2026-12-18"
OUT_REL = "analysis/bace-missing-segment-envelope-run-2026-12-18"
BASE_COMMIT = "842ef6e48273e168f605ee9b108e8fc38fd2d2f7"
BRANCH = "wave18-bace-gap-envelope-2026-12-18"  # SECRETS-GUARD-IGNORE: public wave branch label
STATUS = "PREPARATION_BLOCKED"
BOND_UPPER_ANGSTROM = 2.0
HYDROGEN_EXTENSION_ANGSTROM = 1.3
SENSITIVITY_ANGSTROM = 1.0
FLOAT_TOLERANCE_ANGSTROM = 1.0e-9
RAW_SHA256 = "0e65b557e095a3b19adcee48d97f87897c329ea953090bcba555d30331098f6f"
NATIVE_SDF_SHA256 = "43670fc866441d40e64bc415c68ebfb4837d641dedd8c2b23652b537115dc037"
NATIVE_COORDINATE_SHA256 = "448c9e6ab823bd38d022e1440ad9656b7440a7fabc712bb4e00d3c314ef1a4e0"
BOX_SHA256 = "043961d946738bba688aefa2e2854728bd6547ce9ce915ab0a4740f1d9d8c335"
WAVE13_SHA256 = {
    "policy.json": "0fdefc58cb44942e957d019a0d571598f0ecb34d6090c31079ae29ab77750e47",
    "blockers.json": "0f9760a1f4260437785ac233a6c0ba008870a8cfab0db4dcd5971d9826294524",
    "completeness_inventory.json": "565d747b45b09d747179bc86298d916650942a61716145175880f2c8e2202cc1",
    "receipt.json": "c6c8476d725a6a58759f976311bcb72aec8d847411cc7889e7eb656ad9cad2fe",
}
WAVE17_RECEIPT_SHA256 = "7b1bc4d384cdf96b5b98ba007cb1e68e02966e841e24dd5114432777943882dc"
SEEDS = [20261215, 20261216, 20261217, 20261218]
GAPS = (
    {"range": "A176-182", "sequence": "PVAGSGT", "residues": ((176, "PRO"), (177, "VAL"), (178, "ALA"), (179, "GLY"), (180, "SER"), (181, "GLY"), (182, "THR")), "control": True},
    {"range": "A286-287", "sequence": "SE", "residues": ((286, "SER"), (287, "GLU")), "control": False},
    {"range": "A323-329", "sequence": "MGAGLNY", "residues": ((323, "MET"), (324, "GLY"), (325, "ALA"), (326, "GLY"), (327, "LEU"), (328, "ASN"), (329, "TYR")), "control": True},
)
EXPECTED_FLANKS = {
    "A176-182": {"N": (175, "LEU", "C"), "C": (183, "ASN", "N")},
    "A286-287": {"N": (285, "ASN", "C"), "C": (288, "THR", "N")},
    "A323-329": {"N": (322, "MET", "C"), "C": (330, "GLU", "N")},
}
ATOMS = {
    "ALA": ("N", "CA", "C", "O", "CB"),
    "ARG": ("N", "CA", "C", "O", "CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"),
    "ASN": ("N", "CA", "C", "O", "CB", "CG", "OD1", "ND2"),
    "ASP": ("N", "CA", "C", "O", "CB", "CG", "OD1", "OD2"),
    "CYS": ("N", "CA", "C", "O", "CB", "SG"),
    "GLN": ("N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "NE2"),
    "GLU": ("N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "OE2"),
    "GLY": ("N", "CA", "C", "O"),
    "HIS": ("N", "CA", "C", "O", "CB", "CG", "ND1", "CD2", "CE1", "NE2"),
    "ILE": ("N", "CA", "C", "O", "CB", "CG1", "CG2", "CD1"),
    "LEU": ("N", "CA", "C", "O", "CB", "CG", "CD1", "CD2"),
    "LYS": ("N", "CA", "C", "O", "CB", "CG", "CD", "CE", "NZ"),
    "MET": ("N", "CA", "C", "O", "CB", "CG", "SD", "CE"),
    "PHE": ("N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"),
    "PRO": ("N", "CA", "C", "O", "CB", "CG", "CD"),
    "SER": ("N", "CA", "C", "O", "CB", "OG"),
    "THR": ("N", "CA", "C", "O", "CB", "OG1", "CG2"),
    "TRP": ("N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"),
    "TYR": ("N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"),
    "VAL": ("N", "CA", "C", "O", "CB", "CG1", "CG2"),
}
BACKBONE = (("N", "CA"), ("CA", "C"), ("C", "O"))
SIDECHAIN = {
    "ALA": (("CA", "CB"),),
    "ARG": (("CA", "CB"), ("CB", "CG"), ("CG", "CD"), ("CD", "NE"), ("NE", "CZ"), ("CZ", "NH1"), ("CZ", "NH2")),
    "ASN": (("CA", "CB"), ("CB", "CG"), ("CG", "OD1"), ("CG", "ND2")),
    "ASP": (("CA", "CB"), ("CB", "CG"), ("CG", "OD1"), ("CG", "OD2")),
    "CYS": (("CA", "CB"), ("CB", "SG"),),
    "GLN": (("CA", "CB"), ("CB", "CG"), ("CG", "CD"), ("CD", "OE1"), ("CD", "NE2")),
    "GLU": (("CA", "CB"), ("CB", "CG"), ("CG", "CD"), ("CD", "OE1"), ("CD", "OE2")),
    "GLY": (),
    "HIS": (("CA", "CB"), ("CB", "CG"), ("CG", "ND1"), ("CG", "CD2"), ("ND1", "CE1"), ("CE1", "NE2"), ("NE2", "CD2")),
    "ILE": (("CA", "CB"), ("CB", "CG1"), ("CB", "CG2"), ("CG1", "CD1")),
    "LEU": (("CA", "CB"), ("CB", "CG"), ("CG", "CD1"), ("CG", "CD2")),
    "LYS": (("CA", "CB"), ("CB", "CG"), ("CG", "CD"), ("CD", "CE"), ("CE", "NZ")),
    "MET": (("CA", "CB"), ("CB", "CG"), ("CG", "SD"), ("SD", "CE")),
    "PHE": (("CA", "CB"), ("CB", "CG"), ("CG", "CD1"), ("CG", "CD2"), ("CD1", "CE1"), ("CD2", "CE2"), ("CE1", "CZ"), ("CE2", "CZ")),
    "PRO": (("CA", "CB"), ("CB", "CG"), ("CG", "CD"), ("CD", "N")),
    "SER": (("CA", "CB"), ("CB", "OG")),
    "THR": (("CA", "CB"), ("CB", "OG1"), ("CB", "CG2")),
    "TRP": (("CA", "CB"), ("CB", "CG"), ("CG", "CD1"), ("CG", "CD2"), ("CD1", "NE1"), ("NE1", "CE2"), ("CD2", "CE2"), ("CD2", "CE3"), ("CE2", "CZ2"), ("CE3", "CZ3"), ("CZ2", "CH2"), ("CZ3", "CH2")),
    "TYR": (("CA", "CB"), ("CB", "CG"), ("CG", "CD1"), ("CG", "CD2"), ("CD1", "CE1"), ("CD2", "CE2"), ("CE1", "CZ"), ("CE2", "CZ"), ("CZ", "OH")),
    "VAL": (("CA", "CB"), ("CB", "CG1"), ("CB", "CG2")),
}

def methyl(prefix: str) -> list[str]:
    return [prefix + "1", prefix + "2", prefix + "3"]


def pair(prefix: str) -> list[str]:
    return [prefix + "2", prefix + "3"]


HYDROGEN_SIDE = {
    "ALA": {"CB": methyl("HB")},
    "ARG": {"CB": pair("HB"), "CG": pair("HG"), "CD": pair("HD"), "NE": ["HE"], "NH1": ["HH11", "HH12"], "NH2": ["HH21", "HH22"]},
    "ASN": {"CB": pair("HB"), "ND2": ["HD21", "HD22"]},
    "ASP": {"CB": pair("HB")},
    "CYS": {"CB": pair("HB"), "SG": ["HG"]},
    "GLN": {"CB": pair("HB"), "CG": pair("HG"), "NE2": ["HE21", "HE22"]},
    "GLU": {"CB": pair("HB"), "CG": pair("HG"), "OE2": ["HE2"]},
    "GLY": {},
    "HIS": {"CB": pair("HB"), "ND1": ["HD1"], "CD2": ["HD2"], "CE1": ["HE1"], "NE2": ["HE2"]},
    "ILE": {"CB": ["HB"], "CG1": ["HG12", "HG13"], "CG2": methyl("HG2"), "CD1": methyl("HD1")},
    "LEU": {"CB": pair("HB"), "CG": ["HG"], "CD1": methyl("HD1"), "CD2": methyl("HD2")},
    "LYS": {"CB": pair("HB"), "CG": pair("HG"), "CD": pair("HD"), "CE": pair("HE"), "NZ": ["HZ1", "HZ2", "HZ3"]},
    "MET": {"CB": pair("HB"), "CG": pair("HG"), "CE": methyl("HE")},
    "PHE": {"CB": pair("HB"), "CD1": ["HD1"], "CD2": ["HD2"], "CE1": ["HE1"], "CE2": ["HE2"], "CZ": ["HZ"]},
    "PRO": {"CB": pair("HB"), "CG": pair("HG"), "CD": pair("HD")},
    "SER": {"CB": pair("HB"), "OG": ["HG"]},
    "THR": {"CB": ["HB"], "OG1": ["HG1"], "CG2": methyl("HG2")},
    "TRP": {"CB": pair("HB"), "CD1": ["HD1"], "NE1": ["HE1"], "CE3": ["HE3"], "CZ2": ["HZ2"], "CZ3": ["HZ3"], "CH2": ["HH2"]},
    "TYR": {"CB": pair("HB"), "CD1": ["HD1"], "CD2": ["HD2"], "CE1": ["HE1"], "CE2": ["HE2"], "OH": ["HH"]},
    "VAL": {"CB": ["HB"], "CG1": methyl("HG1"), "CG2": methyl("HG2")},
}


def hydrogens(resname: str, atom: str) -> tuple[str, ...]:
    if atom == "N":
        return () if resname == "PRO" else ("H",)
    if atom == "CA":
        return ("HA2", "HA3") if resname == "GLY" else ("HA",)
    return tuple(HYDROGEN_SIDE[resname].get(atom, ()))


def require(condition: bool, message: str = "requirement failed") -> None:
    if not condition:
        raise ValueError(message)


def sha_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha(path: Path) -> str:
    return sha_bytes(path.read_bytes())


def meta(path: Path) -> dict[str, Any]:
    return {"bytes": path.stat().st_size, "sha256": sha(path)}


def no_duplicate_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    result: dict[str, Any] = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key: {key}")
        result[key] = value
    return result


def no_nonfinite_constant(token: str) -> None:
    raise ValueError(f"nonfinite JSON constant: {token}")


def load(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=no_duplicate_keys, parse_constant=no_nonfinite_constant)


def write_bytes(path: Path, data: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)


def json_bytes(value: Any) -> bytes:
    return (json.dumps(value, indent=2, allow_nan=False) + "\n").encode()


def tree_record(root: Path) -> dict[str, Any]:
    files = sorted(path for path in root.rglob("*") if path.is_file())
    digest = sha_bytes("".join(f"{p.relative_to(root).as_posix()}\0{sha(p)}\n" for p in files).encode())
    return {"file_count": len(files), "tree_sha256": digest}


def clean(value: str | None) -> str:
    return "" if value in (None, "", ".", "?") else value


def cif_rows(text: str, category: str) -> list[dict[str, str]]:
    lines = text.splitlines()
    prefix = "_" + category + "."
    found = []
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
        found.extend(rows)
    return found


def atom_record(row: dict[str, str]) -> dict[str, Any]:
    return {
        "model": clean(row.get("pdbx_PDB_model_num")) or "1", "group": row.get("group_PDB", ""),
        "chain": row["auth_asym_id"], "resname": row["auth_comp_id"], "resseq": row["auth_seq_id"],
        "inscode": clean(row.get("PDB_ins_code")), "atom": row["auth_atom_id"],
        "element": row["type_symbol"].upper(), "altloc": clean(row.get("label_alt_id")),
        "occupancy": float(row["occupancy"]), "xyz": [float(row["Cartn_x"]), float(row["Cartn_y"]), float(row["Cartn_z"])],
        "entity": clean(row.get("label_entity_id")),
    }


def coordinate_digest(atoms: list[dict[str, Any]]) -> str:
    canonical = [{"atom": a["atom"], "element": a["element"], "xyz": a["xyz"]} for a in atoms]
    return sha_bytes(json.dumps(sorted(canonical, key=lambda item: item["atom"]), separators=(",", ":")).encode())


def validate_chemical_templates(text: str, residue_names: list[str]) -> list[dict[str, Any]]:
    atom_rows = cif_rows(text, "chem_comp_atom")
    bond_rows = cif_rows(text, "chem_comp_bond")
    audit = []
    for resname in residue_names:
        component_atoms = [row for row in atom_rows if clean(row.get("comp_id")) == resname]
        component_bonds = [row for row in bond_rows if clean(row.get("comp_id")) == resname]
        heavy = sorted(clean(row.get("atom_id")) for row in component_atoms if clean(row.get("type_symbol")).upper() not in {"H", "D"} and clean(row.get("atom_id")) != "OXT")
        require(heavy and set(heavy) == set(ATOMS[resname]), f"{resname}: raw chemical-component heavy-atom inventory mismatch")
        raw_heavy_bonds = set()
        for row in component_bonds:
            left, right = clean(row.get("atom_id_1")), clean(row.get("atom_id_2"))
            if left in heavy and right in heavy:
                raw_heavy_bonds.add(tuple(sorted((left, right))))
        expected_heavy_bonds = {tuple(sorted((left, right))) for left, right in BACKBONE + SIDECHAIN[resname]}
        require(raw_heavy_bonds == expected_heavy_bonds, f"{resname}: raw chemical-component heavy-atom bond graph mismatch")
        raw_hydrogens = {atom: [] for atom in heavy}
        for row in component_bonds:
            left, right = clean(row.get("atom_id_1")), clean(row.get("atom_id_2"))
            if "OXT" in {left, right} or "HXT" in {left, right}:
                continue
            if left in heavy and right not in heavy:
                raw_hydrogens[left].append(right)
            elif right in heavy and left not in heavy:
                raw_hydrogens[right].append(left)
        raw_hydrogens["N"] = [name for name in raw_hydrogens["N"] if name not in {"H2", "H3"}]
        if resname == "PRO":
            raw_hydrogens["N"] = [name for name in raw_hydrogens["N"] if name != "H"]
        for atom in heavy:
            require(tuple(sorted(raw_hydrogens[atom])) == tuple(sorted(hydrogens(resname, atom))), f"{resname} {atom}: raw chemical-component attached-H inventory mismatch")
        audit.append({
            "resname": resname, "raw_chemical_component_atom_record_count": len(component_atoms),
            "raw_chemical_component_bond_record_count": len(component_bonds),
            "standard_heavy_atom_count": len(heavy), "heavy_heavy_bond_count": len(raw_heavy_bonds),
            "attached_hydrogen_count": sum(len(values) for values in raw_hydrogens.values()),
            "attached_hydrogen_by_parent": {atom: sorted(raw_hydrogens[atom]) for atom in heavy},
            "terminal_OXT_and_HXT_excluded_from_internal_scope": True,
            "internal_peptide_terminal_N_H2_H3_excluded": True,
            "internal_proline_N_H_replaced_by_peptide_bond": resname == "PRO",
            "exact_raw_named_atom_bond_and_H_inventory_match": True,
        })
    return audit


def source_atoms(raw_path: Path = RAW) -> list[dict[str, Any]]:
    require(sha(raw_path) == RAW_SHA256, "7D5B raw mmCIF hash drift")
    atoms = [atom_record(row) for row in cif_rows(raw_path.read_text(encoding="utf-8"), "atom_site")]
    require(atoms, "empty 7D5B atom_site")
    return atoms


def native_box(atoms: list[dict[str, Any]], native_sdf_path: Path = NATIVE_SDF, realized_box_path: Path = REALIZED_BOX) -> dict[str, Any]:
    ligand = [a for a in atoms if a["model"] == "1" and a["chain"] == "A" and a["resname"] == "66F" and a["resseq"] == "401" and a["entity"] == "3" and a["group"] == "HETATM"]
    require(len(ligand) == 28 and all(a["altloc"] == "" and a["occupancy"] == 1.0 and a["element"] not in {"H", "D"} for a in ligand), "native 66F identity/occupancy drift")
    require(all(math.isfinite(v) for a in ligand for v in a["xyz"]), "nonfinite native 66F coordinate")
    require(coordinate_digest(ligand) == NATIVE_COORDINATE_SHA256, "native 66F coordinate hash drift")
    require(sha(native_sdf_path) == NATIVE_SDF_SHA256, "native 66F SDF hash drift")
    lines = native_sdf_path.read_text(encoding="utf-8").splitlines()
    count = int(lines[3][0:3])
    require(count == 28, "native 66F SDF atom count drift")
    sdf_xyz = [[float(lines[4 + i][0:10]), float(lines[4 + i][10:20]), float(lines[4 + i][20:30])] for i in range(count)]
    require(all(math.dist(sdf_xyz[i], ligand[i]["xyz"]) < 1e-9 for i in range(28)), "native 66F SDF/mmCIF coordinate mismatch")
    center = [sum(a["xyz"][axis] for a in ligand) / 28 for axis in range(3)]
    require(sha(realized_box_path) == BOX_SHA256, "realized box definition hash drift")
    realized = load(realized_box_path)["targets"]["7D5B"]
    require(realized["center_angstrom"] == center and realized["size_angstrom"] == [26.0, 26.0, 26.0], "recomputed native 66F box does not agree with realized box")
    require(realized["native_coordinate_sha256"] == NATIVE_COORDINATE_SHA256, "realized native coordinate pin drift")
    lower = [value - 13.0 for value in center]
    upper = [value + 13.0 for value in center]
    return {
        "schema": "reversible-iris-color-change/bace-wave18-native-box/1", "pdb_id": "7D5B", "chain": "A", "model": 1,
        "ligand": "66F", "ligand_heavy_atom_count": 28, "center_angstrom": center, "size_angstrom": [26.0, 26.0, 26.0],
        "bounds_angstrom": {"lower": lower, "upper": upper}, "native_coordinate_sha256": NATIVE_COORDINATE_SHA256,
        "native_sdf_sha256": NATIVE_SDF_SHA256, "realized_box_sha256": BOX_SHA256,
        "recomputed_from_native": True, "exact_realized_box_agreement": True, "box_shrunk": False,
    }


def node_id(resseq: int, atom: str) -> str:
    return f"A{resseq}:{atom}"


def build_graph(residues: tuple[tuple[int, str], ...]) -> dict[str, Any]:
    nodes = [node_id(number, atom) for number, resname in residues for atom in ATOMS[resname]]
    names = {node_id(number, atom): (number, resname, atom) for number, resname in residues for atom in ATOMS[resname]}
    edges: set[tuple[str, str]] = set()
    for number, resname in residues:
        for left, right in BACKBONE + SIDECHAIN[resname]:
            a, b = node_id(number, left), node_id(number, right)
            require(a in names and b in names, f"unknown graph atom {resname} {left}/{right}")
            edges.add(tuple(sorted((a, b))))
    internal_peptide = []
    for (left_number, _), (right_number, _) in zip(residues, residues[1:]):
        require(right_number == left_number + 1, "nonconsecutive missing residue scope")
        a, b = node_id(left_number, "C"), node_id(right_number, "N")
        edges.add(tuple(sorted((a, b))))
        internal_peptide.append([a, b])
    adjacency = {node: [] for node in nodes}
    for a, b in sorted(edges):
        adjacency[a].append((b, BOND_UPPER_ANGSTROM))
        adjacency[b].append((a, BOND_UPPER_ANGSTROM))
    expected = {node_id(number, atom) for number, resname in residues for atom in ATOMS[resname]}
    require(set(adjacency) == expected and len(adjacency) == len(nodes), "incomplete or duplicate heavy-atom graph")
    require(all(adjacency[node] for node in adjacency), "isolated heavy atom in graph")
    return {
        "nodes": nodes, "edges": [list(edge) for edge in sorted(edges)], "adjacency": adjacency,
        "internal_peptide_edges": internal_peptide, "heavy_atom_count": len(nodes),
        "atom_names": names, "complete": True, "uniform_bond_upper_angstrom": BOND_UPPER_ANGSTROM,
    }


def shortest(graph: dict[str, Any], start: str, initial: float) -> dict[str, dict[str, Any]]:
    require(start in graph["adjacency"] and math.isfinite(initial) and initial >= 0, "invalid shortest-path start")
    distances = {start: initial}
    paths = {start: ["OBSERVED_ANCHOR", start]}
    queue = [(initial, start)]
    while queue:
        distance, node = heapq.heappop(queue)
        if distance != distances[node]:
            continue
        for neighbor, weight in sorted(graph["adjacency"][node]):
            require(math.isfinite(weight) and weight > 0, "nonfinite graph edge weight")
            candidate = distance + weight
            if neighbor not in distances or candidate < distances[neighbor]:
                distances[neighbor] = candidate
                paths[neighbor] = paths[node] + [neighbor]
                heapq.heappush(queue, (candidate, neighbor))
    return {node: {"graph_distance_angstrom": distances.get(node), "path": paths.get(node)} for node in graph["nodes"]}


def anchor_candidates(atoms: list[dict[str, Any]], spec: tuple[int, str, str], direction: str, gap_range: str) -> list[dict[str, Any]]:
    number, resname, atom_name = spec
    selected = [a for a in atoms if a["model"] == "1" and a["group"] == "ATOM" and a["chain"] == "A" and a["resseq"] == str(number) and a["resname"] == resname and a["atom"] == atom_name and a["inscode"] == ""]
    positive = [a for a in selected if a["occupancy"] > 0]
    require(positive, f"{gap_range} {direction}: missing/nonpositive immediate anchor")
    altlocs = sorted(a["altloc"] for a in positive)
    require(len(altlocs) == len(set(altlocs)), f"{gap_range} {direction}: duplicate anchor state")
    require(not ("" in altlocs and len(altlocs) > 1), f"{gap_range} {direction}: mixed blank/alternate anchor is ambiguous")
    records = []
    for index, atom in enumerate(sorted(positive, key=lambda a: a["altloc"])):
        require(all(math.isfinite(v) for v in atom["xyz"]) and math.isfinite(atom["occupancy"]), f"{gap_range} {direction}: nonfinite anchor")
        records.append({
            "hypothesis_id": f"{direction}:{atom['altloc'] or 'blank'}", "direction": direction,
            "pdb_id": "7D5B", "model": 1, "chain": "A", "resseq": number, "resname": resname,
            "atom": atom_name, "inscode": "", "altloc": atom["altloc"], "occupancy": atom["occupancy"],
            "xyz_angstrom": atom["xyz"], "coordinate_averaged": False, "eligible": True,
        })
    return records


def build_anchor_combinations(anchors: dict[str, list[dict[str, Any]]]) -> list[dict[str, Any]]:
    combinations = []
    for n_anchor in anchors["N"]:
        for c_anchor in anchors["C"]:
            pair_id = f"N:{n_anchor['altloc'] or 'blank'}|C:{c_anchor['altloc'] or 'blank'}"
            combinations.append({"coherent_state_id": pair_id, "N": n_anchor, "C": c_anchor})
    require(len({combo["coherent_state_id"] for combo in combinations}) == len(combinations), "duplicate N/C anchor-pair identity")
    return combinations


def synthetic_gap_anchor_atoms(repo_root: Path, gap_range: str, state_positions: dict[str, list[tuple[str, str]]]) -> list[dict[str, Any]]:
    """Test-only atom records for driving the real derive_analysis constructor."""
    raw_path = repo_root / "analysis" / "bace-pair-readiness-run-2026-12-15" / "raw" / "structures" / "7D5B.cif"
    atoms = source_atoms(raw_path)
    center = native_box(atoms)["center_angstrom"]
    filtered = [atom for atom in atoms if not any(atom["resseq"] == str(EXPECTED_FLANKS[gap_range][direction][0]) and atom["resname"] == EXPECTED_FLANKS[gap_range][direction][1] and atom["atom"] == EXPECTED_FLANKS[gap_range][direction][2] for direction in ("N", "C"))]
    for direction in ("N", "C"):
        resseq, resname, atom_name = EXPECTED_FLANKS[gap_range][direction]
        template = next(atom for atom in atoms if atom["resseq"] == str(resseq) and atom["resname"] == resname and atom["atom"] == atom_name)
        for altloc, placement in state_positions[direction]:
            xyz = list(center) if placement == "near" else [1000.0, 1000.0, 1000.0]
            filtered.append(dict(template, altloc=altloc, occupancy=1.0, xyz=xyz))
    return filtered


def aabb_measure(xyz: list[float], box: dict[str, Any]) -> dict[str, Any]:
    require(len(xyz) == 3 and all(math.isfinite(v) for v in xyz), "nonfinite point for AABB distance")
    lower, upper = box["bounds_angstrom"]["lower"], box["bounds_angstrom"]["upper"]
    closest = [min(max(xyz[i], lower[i]), upper[i]) for i in range(3)]
    delta = [xyz[i] - closest[i] for i in range(3)]
    distance = math.sqrt(sum(value * value for value in delta))
    require(math.isfinite(distance), "nonfinite AABB distance")
    return {"closest_point_angstrom": closest, "distance_angstrom": distance}


def coherent_pair_ids_for_bound(row: dict[str, Any], combinations: list[dict[str, Any]]) -> list[str]:
    direction = row["direction"]
    return [combo["coherent_state_id"] for combo in combinations if row["anchor_hypothesis_id"] == combo[direction]["hypothesis_id"]]


def coherent_pair_atom_best(bounds: list[dict[str, Any]], combo: dict[str, Any], number: int, atom_name: str) -> dict[str, Any] | None:
    candidates = []
    for row in bounds:
        direction = row["direction"]
        if row["anchor_hypothesis_id"] == combo[direction]["hypothesis_id"] and row["resseq"] == number and row["atom"] == atom_name and row["status"] == "CERTIFIED_SEPARATION":
            candidates.append(row)
    return max(candidates, key=lambda row: (row["inflated_clearance_angstrom"], row["direction"], row["anchor_hypothesis_id"])) if candidates else None


def coherent_atom_best(bounds: list[dict[str, Any]], combinations: list[dict[str, Any]], number: int, atom_name: str) -> dict[str, Any] | None:
    per_state = [coherent_pair_atom_best(bounds, combo, number, atom_name) for combo in combinations]
    return min(per_state, key=lambda row: row["inflated_clearance_angstrom"]) if per_state and all(row is not None for row in per_state) else None


def no_action_fields() -> dict[str, Any]:
    return {
        "status": STATUS, "native_segment_geometry_established": False, "missing_coordinates_assigned": False,
        "coordinate_transfer_invoked": False, "model_generation_invoked": False, "refinement_invoked": False,
        "receptor_conversion_invoked": False, "conformer_generation_invoked": False, "alignment_invoked": False,
        "donor_or_template_coordinates_read": False, "docking_engine_invoked": False, "network_access": False,
        "generated_model_count": 0, "new_wave18_models": 0, "models_consumed_total": 10, "global_model_cap": 30,
        "models_remaining": 20, "eligible_state_count": 0, "actual_docking_run_count": 0,
        "candidate_promotion_count": 0, "candidate_promotion_allowed": False, "next_modeling_scope": "not_authorized",
        "native_7D5B_geometry_established": False, "loop_closure_established": False, "steric_validation_established": False,
        "binding_or_biological_claim": False, "redocking_gates_unchanged": True,
    }


def redocking_gates() -> dict[str, Any]:
    return {
        "same_frame_symmetry_aware_exact_mapped_native_heavy_atom_RMSD_max_angstrom": 2.0,
        "alignment_allowed": False, "reference_substitution_allowed": False, "seed_relaxation_allowed": False,
        "all_required_native_catalytic_contacts_both_targets": True, "every_seed": SEEDS,
        "affinity_score_is_pose_validation": False, "passed": False,
    }


def derive_analysis(repo_root: Path = REPO_ROOT, atoms_override: list[dict[str, Any]] | None = None) -> dict[str, Any]:
    repo_root = repo_root.resolve()
    wave13 = repo_root / "analysis" / "bace-receptor-state-policy-run-2026-12-16"
    wave17 = repo_root / "analysis" / "bace2-donor-census-run-2026-12-18"
    for name, digest in WAVE13_SHA256.items():
        require(sha(wave13 / name) == digest, f"Wave13 {name} hash drift")
    require(sha(wave17 / "receipt.json") == WAVE17_RECEIPT_SHA256, "Wave17 receipt hash drift")
    raw_path = repo_root / "analysis" / "bace-pair-readiness-run-2026-12-15" / "raw" / "structures" / "7D5B.cif"
    require(sha(raw_path) == RAW_SHA256, "7D5B raw mmCIF hash drift")
    atoms = source_atoms(raw_path) if atoms_override is None else atoms_override
    template_names = list(dict.fromkeys(resname for spec in GAPS for _, resname in spec["residues"]))
    template_audit = validate_chemical_templates(raw_path.read_text(encoding="utf-8"), template_names)
    box = native_box(atoms, repo_root / "analysis" / "bace-pair-readiness-run-2026-12-15" / "reference-poses" / "7D5B_66F.sdf", repo_root / "analysis" / "bace-verubecestat-redocking-run-2026-12-15" / "box_definitions.json")
    gaps = []
    for spec in GAPS:
        gap_range, residues = spec["range"], spec["residues"]
        graph = build_graph(residues)
        anchors = {direction: anchor_candidates(atoms, EXPECTED_FLANKS[gap_range][direction], direction, gap_range) for direction in ("N", "C")}
        combinations = build_anchor_combinations(anchors)
        for anchor in anchors["N"] + anchors["C"]:
            anchor["box_measure"] = aabb_measure(anchor["xyz_angstrom"], box)
        bounds = []
        for direction in ("N", "C"):
            start_number, start_atom = (residues[0][0], "N") if direction == "N" else (residues[-1][0], "C")
            paths = shortest(graph, node_id(start_number, start_atom), BOND_UPPER_ANGSTROM)
            for anchor in anchors[direction]:
                for number, resname in residues:
                    for atom_name in ATOMS[resname]:
                        node = node_id(number, atom_name)
                        path = paths[node]
                        h_names = list(hydrogens(resname, atom_name))
                        h_extension = HYDROGEN_EXTENSION_ANGSTROM if h_names else 0.0
                        distance = path["graph_distance_angstrom"]
                        if distance is None or not math.isfinite(distance) or path["path"] is None:
                            status = "UNKNOWN_INVALID"
                            inflated = None
                            margin = None
                        else:
                            inflated = distance + h_extension + SENSITIVITY_ANGSTROM + FLOAT_TOLERANCE_ANGSTROM
                            margin = anchor["box_measure"]["distance_angstrom"] - inflated
                            status = "CERTIFIED_SEPARATION" if math.isfinite(margin) and margin > 0 else "OVERLAP_OR_TANGENT" if math.isfinite(margin) else "UNKNOWN_INVALID"
                        bounds.append({
                            "gap_range": gap_range, "resseq": number, "resname": resname, "atom": atom_name, "node_id": node,
                            "direction": direction, "anchor_hypothesis_id": anchor["hypothesis_id"],
                            "coherent_pair_ids": [combo["coherent_state_id"] for combo in combinations if anchor["hypothesis_id"] == combo[direction]["hypothesis_id"]],
                            "anchor_identity": {k: anchor[k] for k in ("pdb_id", "model", "chain", "resseq", "resname", "atom", "inscode", "altloc", "occupancy")},
                            "anchor_xyz_angstrom": anchor["xyz_angstrom"], "anchor_box_closest_point_angstrom": anchor["box_measure"]["closest_point_angstrom"],
                            "anchor_box_distance_angstrom": anchor["box_measure"]["distance_angstrom"], "path": path["path"],
                            "graph_distance_angstrom": distance, "uniform_bond_upper_angstrom": BOND_UPPER_ANGSTROM,
                            "attached_hydrogen_names": h_names, "attached_hydrogen_count": len(h_names),
                            "hydrogen_extension_angstrom": h_extension, "sensitivity_angstrom": SENSITIVITY_ANGSTROM,
                            "floating_point_tolerance_angstrom": FLOAT_TOLERANCE_ANGSTROM, "inflated_radius_angstrom": inflated,
                            "inflated_clearance_angstrom": margin, "status": status, "true_position_contained_in_ball_when_valid": status != "UNKNOWN_INVALID",
                        })
        state_results = []
        for combo in combinations:
            state_id = combo["coherent_state_id"]
            per_atom = {}
            uncleared = []
            for number, resname in residues:
                for atom_name in ATOMS[resname]:
                    selected = coherent_pair_atom_best(bounds, combo, number, atom_name)
                    per_atom[(number, atom_name)] = selected
                    if selected is None:
                        uncleared.append(node_id(number, atom_name))
            state_worst = min((row["inflated_clearance_angstrom"] for row in per_atom.values() if row is not None), default=None)
            state_results.append({
                "coherent_state_id": state_id, "N_anchor_hypothesis_id": combo["N"]["hypothesis_id"], "C_anchor_hypothesis_id": combo["C"]["hypothesis_id"],
                "classification": "DISJOINT_UNDER_ASSUMPTIONS" if not uncleared else "UNKNOWN",
                "cleared_atom_count": len(per_atom) - len(uncleared), "uncleared_atom_count": len(uncleared), "uncleared_atoms": uncleared,
                "worst_inflated_clearance_angstrom": state_worst if not uncleared else None,
            })
        best = []
        for number, resname in residues:
            for atom_name in ATOMS[resname]:
                selected = coherent_atom_best(bounds, combinations, number, atom_name)
                best.append({
                    "gap_range": gap_range, "resseq": number, "resname": resname, "atom": atom_name,
                    "classification": "CERTIFIED_SEPARATION" if selected else "UNKNOWN",
                    "best_anchor_hypothesis_id": selected["anchor_hypothesis_id"] if selected else None,
                    "best_direction": selected["direction"] if selected else None,
                    "best_inflated_clearance_angstrom": selected["inflated_clearance_angstrom"] if selected else None,
                    "coherent_state_combination_count": len(combinations),
                    "all_anchor_hypotheses_evaluated": True,
                    "reason": None if selected else "not every coherent N/C altloc-state combination has a valid N- or C-side exclusion with strictly positive inflated box clearance",
                })
        heavy_count = sum(len(ATOMS[resname]) for _, resname in residues)
        hydrogen_count = sum(len(hydrogens(resname, atom)) for _, resname in residues for atom in ATOMS[resname])
        disjoint = all(row["classification"] == "CERTIFIED_SEPARATION" for row in best)
        worst = min((row for row in best if row["best_inflated_clearance_angstrom"] is not None), key=lambda row: row["best_inflated_clearance_angstrom"], default=None)
        sensitivity = []
        for value in (0.0, 1.0, 2.0):
            adjusted = [dict(row, best_inflated_clearance_angstrom=row["best_inflated_clearance_angstrom"] + SENSITIVITY_ANGSTROM - value) if row["best_inflated_clearance_angstrom"] is not None else row for row in best]
            passed = all(row["best_inflated_clearance_angstrom"] is not None and row["best_inflated_clearance_angstrom"] > 0 for row in adjusted)
            margins = [row["best_inflated_clearance_angstrom"] for row in adjusted if row["best_inflated_clearance_angstrom"] is not None]
            sensitivity.append({"sensitivity_angstrom": value, "classification": "DISJOINT_UNDER_ASSUMPTIONS" if passed else "UNKNOWN", "worst_inflated_clearance_angstrom": min(margins) if passed and margins else None})
        h_coverage = []
        for number, resname in residues:
            for atom_name in ATOMS[resname]:
                names = list(hydrogens(resname, atom_name))
                best_row = next(row for row in best if row["resseq"] == number and row["atom"] == atom_name)
                h_coverage.append({"gap_range": gap_range, "resseq": number, "resname": resname, "parent_atom": atom_name, "hydrogen_names": names, "hydrogen_count": len(names), "extension_per_hydrogen_angstrom": HYDROGEN_EXTENSION_ANGSTROM if names else 0.0, "covered_by_parent_ball": True, "parent_best_clearance_including_hydrogen_angstrom": best_row["best_inflated_clearance_angstrom"]})
        public_graph = {k: v for k, v in graph.items() if k not in {"adjacency", "atom_names"}}
        public_graph.update({"terminal_connections": {"N": [f"OBSERVED:{EXPECTED_FLANKS[gap_range]['N'][0]}:C", node_id(residues[0][0], "N")], "C": [node_id(residues[-1][0], "C"), f"OBSERVED:{EXPECTED_FLANKS[gap_range]['C'][0]}:N"]}, "all_standard_heavy_atoms_present": True, "disconnected_or_nonfinite_atoms_are_unknown": True})
        gaps.append({
            "gap_range": gap_range, "pdb_id": "7D5B", "chain": "A", "sequence": spec["sequence"], "unresolved_control": spec["control"],
            "residues": [{"resseq": number, "resname": resname, "standard_heavy_atom_count": len(ATOMS[resname]), "standard_attached_hydrogen_count": sum(len(hydrogens(resname, atom)) for atom in ATOMS[resname])} for number, resname in residues],
            "heavy_atom_count": heavy_count, "attached_hydrogen_count": hydrogen_count,
            "classification": "DISJOINT_UNDER_ASSUMPTIONS" if disjoint else "UNKNOWN",
            "worst_inflated_clearance_angstrom": worst["best_inflated_clearance_angstrom"] if disjoint and worst else None,
            "worst_atom": None if not disjoint or not worst else {"resseq": worst["resseq"], "resname": worst["resname"], "atom": worst["atom"], "direction": worst["best_direction"], "anchor_hypothesis_id": worst["best_anchor_hypothesis_id"]},
            "graph": public_graph, "anchors": anchors["N"] + anchors["C"], "atom_anchor_bounds": bounds,
            "coherent_state_combination_count": len(combinations), "coherent_state_classifications": state_results,
            "coherent_altloc_rule": "full Cartesian product of admitted positive-occupancy N states × C states with unique pair identities; every directional bound is evaluated by exact N/C anchor-hypothesis membership in every pair; every pair must clear every atom",
            "atom_best_bounds": best, "hydrogen_coverage": h_coverage, "sensitivity_controls": sensitivity,
            "interpretation": "box exclusion under declared covalent-length and hydrogen-extension assumptions only; not native geometry, loop closure, steric validation, binding or biology",
            "overlap_or_unknown_is_not_a_real_clash_or_biological_negative": True,
        })
    return {
        "schema": "reversible-iris-color-change/bace-wave18-analysis-results/1", "wave": 18, "date": "2026-12-18",
        "parameters": {"uniform_per_covalent_bond_upper_angstrom": BOND_UPPER_ANGSTROM, "hydrogen_extension_angstrom": HYDROGEN_EXTENSION_ANGSTROM, "sensitivity_angstrom": SENSITIVITY_ANGSTROM, "floating_point_tolerance_angstrom": FLOAT_TOLERANCE_ANGSTROM, "box_edge_angstrom": 26.0, "radius_shrinking_allowed": False, "box_shrinking_allowed": False, "strict_positive_margin_required": True},
        "chemical_template_audit": template_audit,
        "box": box, "gaps": gaps,
        "totals": {"gap_count": len(gaps), "residue_count": sum(len(spec["residues"]) for spec in GAPS), "heavy_atom_count": sum(gap["heavy_atom_count"] for gap in gaps), "attached_hydrogen_count": sum(gap["attached_hydrogen_count"] for gap in gaps), "atom_anchor_bound_count": sum(len(gap["atom_anchor_bounds"]) for gap in gaps)},
        "method": "raw chemical-component-validated named heavy-atom graphs and per-parent hydrogen inventories; observed immediate-flank peptide anchors; weighted shortest paths; per-parent 1.3 A hydrogen extension; exact clamped-point AABB distances; 1.0 A sensitivity plus 1e-9 A tolerance; every N-anchor-state × C-anchor-state pair must clear every atom; all other outcomes UNKNOWN/INVALID",
    }


def derive_blockers(analysis: dict[str, Any], repo_root: Path = REPO_ROOT) -> dict[str, Any]:
    historical = load(repo_root / "analysis" / "bace-receptor-state-policy-run-2026-12-16" / "blockers.json")
    require(historical["independent_structural_blocker_count"] == len(historical["blockers"]) == 19, "historical 19-blocker receipt drift")
    passed = {gap["gap_range"] for gap in analysis["gaps"] if gap["classification"] == "DISJOINT_UNDER_ASSUMPTIONS"}
    require(passed <= {"A286-287"}, "control gap was improperly cleared")
    removed, retained = [], []
    for blocker in historical["blockers"]:
        if blocker["code"] == "INTERNAL_CHAIN_GAP_NO_CONSERVATIVE_ENVELOPE" and blocker["pdb_id"] == "7D5B" and blocker.get("range") in passed:
            removed.append(blocker)
        else:
            retained.append(blocker)
    require(len(removed) == len(passed) and len(retained) == 19 - len(passed), "derivative blocker partition drift")
    return {
        "schema": "reversible-iris-color-change/bace-wave18-derivative-blockers/1", "status": STATUS,
        "historical_wave13_blocker_count": 19, "derivative_blocker_count": len(retained),
        "blockers": retained, "cleared_gap_blockers": removed,
        "all_other_blockers_byte_and_meaning_equivalent": True,
        "clearance_scope": "only the exact 7D5B A286-287 INTERNAL_CHAIN_GAP_NO_CONSERVATIVE_ENVELOPE record when independently certified; no preparation, geometry-assignment, docking or biological clearance",
        "historical_wave13_and_wave17_expected_count_remains": 19,
    }


def verification_summary(analysis: dict[str, Any], repo_root: Path = REPO_ROOT) -> dict[str, Any]:
    blockers = derive_blockers(analysis, repo_root)
    outcomes = {gap["gap_range"]: {"classification": gap["classification"], "worst_inflated_clearance_angstrom": gap["worst_inflated_clearance_angstrom"], "worst_atom": gap["worst_atom"]} for gap in analysis["gaps"]}
    require(all(gap["classification"] == "UNKNOWN" for gap in analysis["gaps"]) and blockers["derivative_blocker_count"] == 19, "all gaps must remain UNKNOWN with 19 blockers")
    require(analysis["totals"] == {"gap_count": 3, "residue_count": 16, "heavy_atom_count": 104, "attached_hydrogen_count": 97, "atom_anchor_bound_count": 208}, "analysis total drift")
    require(len(analysis["chemical_template_audit"]) == 11 and all(row["exact_raw_named_atom_bond_and_H_inventory_match"] for row in analysis["chemical_template_audit"]), "raw chemical-template audit drift")
    glu = next(row for row in analysis["chemical_template_audit"] if row["resname"] == "GLU")
    tyr = next(row for row in analysis["chemical_template_audit"] if row["resname"] == "TYR")
    require(glu["attached_hydrogen_by_parent"]["OE2"] == ["HE2"] and tyr["attached_hydrogen_by_parent"]["CZ"] == [] and tyr["attached_hydrogen_by_parent"]["OH"] == ["HH"], "acidic/aromatic attached-H inventory drift")
    return {
        "schema": "reversible-iris-color-change/bace-wave18-independent-verification/1", "ok": True,
        "network_access": False, "raw_mmcif_sha256": RAW_SHA256, "native_coordinate_sha256": NATIVE_COORDINATE_SHA256,
        "native_sdf_sha256": NATIVE_SDF_SHA256, "realized_box_sha256": BOX_SHA256,
        "gap_outcomes": outcomes, **analysis["totals"], "derivative_blocker_count": 19,
        "certified_gap_count": 0, "chemical_template_residues_validated": 11,
        "full_cartesian_N_by_C_altloc_pairs_verified": True,
        "directional_anchor_pair_membership_recomputed": True,
        "synthetic_anchor_derive_bound_construction_regressions": True,
        "raw_mmCIF_and_native_ligand_reparsed": True, "graphs_and_H_coverage_recomputed": True,
        "box_radii_margins_classifications_recomputed": True, "all_208_atom_anchor_bounds_recomputed": True,
        "historical_wave13_blockers": 19, "historical_wave17_blockers": 19,
        "model_accounting": {"consumed_total": 10, "global_model_cap": 30, "remaining_global_cap": 20, "new_wave18_models": 0},
        **no_action_fields(),
    }


def margin_status(margin: float) -> str:
    if not math.isfinite(margin):
        return "UNKNOWN_INVALID"
    return "CERTIFIED_SEPARATION" if margin > 0 else "OVERLAP_OR_TANGENT"


def expect_failure(function, fragment: str) -> str:
    try:
        function()
    except (ValueError, KeyError, TypeError) as exc:
        require(fragment in str(exc), f"failure {fragment!r} was not detected: {exc}")
        return fragment
    raise ValueError(f"failure {fragment!r} was not detected")


def primary_analysis_comparison_source_mutation(dossier: Path = OUT, repo_root: Path = REPO_ROOT) -> dict[str, Any]:
    source_path = Path(__file__).resolve()
    source = source_path.read_text(encoding="utf-8")
    needle = "        " + 'require(load(dossier / "analysis_results.json") == fresh, "independently recomputed analysis_results drift")'
    require(source.count(needle) == 1, "primary analysis comparison source needle drift")
    mutated_source = source.replace(needle, '        require(True, "independently recomputed analysis_results drift")')
    module = types.ModuleType("wave18_primary_comparison_disabled")
    module.__file__ = str(source_path)
    exec(compile(mutated_source, str(source_path), "exec"), module.__dict__)
    try:
        module.run_semantic_mutations(dossier, repo_root, only={"radius_tamper"})
    except ValueError as exc:
        require("targeted semantic error not detected" in str(exc) or "semantic mutation was not detected" in str(exc), f"primary comparison source mutation did not fail the regression: {exc}")
    else:
        raise ValueError("primary comparison source mutation unexpectedly passed")
    return {"case": "primary_analysis_comparison_source_mutation", "detected": True, "evidence": "disabling the primary analysis_results equality comparison makes the semantic regression fail", "passed": True}


SEMANTIC_MUTATION_ERRORS = {
    "radius_tamper": "independently recomputed analysis_results drift",
    "box_size_tamper": "independently recomputed analysis_results drift",
    "box_center_tamper": "independently recomputed analysis_results drift",
    "tolerance_tamper": "independently recomputed analysis_results drift",
    "swapped_anchor_identity": "independently recomputed analysis_results drift",
    "omitted_atom_UNKNOWN": "independently recomputed analysis_results drift",
    "other_blocker_tamper": "independently recomputed derivative blocker drift",
}


def apply_semantic_mutation(dossier: Path, case: str) -> str:
    relative = "blockers.json" if case == "other_blocker_tamper" else "analysis_results.json"
    path = dossier / relative
    value = load(path)
    if case == "radius_tamper":
        bound = next(gap for gap in value["gaps"] if gap["gap_range"] == "A286-287")["atom_anchor_bounds"][0]
        bound["inflated_radius_angstrom"] += 2.0
        bound["inflated_clearance_angstrom"] -= 2.0
    elif case == "box_size_tamper":
        value["box"]["bounds_angstrom"]["lower"] = [item - 2.0 for item in value["box"]["bounds_angstrom"]["lower"]]
        value["box"]["bounds_angstrom"]["upper"] = [item + 2.0 for item in value["box"]["bounds_angstrom"]["upper"]]
    elif case == "box_center_tamper":
        value["box"]["center_angstrom"] = [item + 2.0 for item in value["box"]["center_angstrom"]]
    elif case == "tolerance_tamper":
        value["parameters"]["floating_point_tolerance_angstrom"] += 2.0
    elif case == "swapped_anchor_identity":
        for gap in value["gaps"]:
            gap["anchors"][0]["resseq"], gap["anchors"][1]["resseq"] = gap["anchors"][1]["resseq"], gap["anchors"][0]["resseq"]
    elif case == "omitted_atom_UNKNOWN":
        next(gap for gap in value["gaps"] if gap["gap_range"] == "A286-287")["atom_best_bounds"].pop(0)
    elif case == "other_blocker_tamper":
        value["blockers"].pop(0)
        value["derivative_blocker_count"] = 18
    else:
        raise ValueError(f"unknown semantic mutation: {case}")
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return relative


def run_semantic_mutations(dossier: Path = OUT, repo_root: Path = REPO_ROOT, only: set[str] | None = None) -> list[dict[str, Any]]:
    cases = [name for name in SEMANTIC_MUTATION_ERRORS if only is None or name in only]
    require(len(cases) == (7 if only is None else len(only)), "semantic mutation scope drift")
    results = []
    for case in cases:
        with tempfile.TemporaryDirectory(prefix=f"wave18-semantic-{case}-") as temporary:
            mutant = Path(temporary) / "dossier"
            shutil.copytree(dossier, mutant)
            relative = apply_semantic_mutation(mutant, case)
            receipt_path = mutant / "receipt.json"
            receipt = load(receipt_path)
            changed = mutant / relative
            receipt["outputs"][relative] = meta(changed)
            receipt_path.write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n", encoding="utf-8")
            expected_pin = sha(receipt_path)
            previous_pin = OUTPUT_SHA256[relative]
            OUTPUT_SHA256[relative] = sha(changed)
            expected_error = SEMANTIC_MUTATION_ERRORS[case]
            try:
                verify_dossier(mutant, repo_root, expected_pin, network_mode="offline", execute_semantic=False, public_receipt_sha256=sha(dossier / "receipt.json"))
            except ValueError as exc:
                require(expected_error in str(exc), f"{case}: targeted semantic error not detected: {exc}")
            else:
                raise ValueError(f"{case}: semantic mutation was not detected")
            finally:
                OUTPUT_SHA256[relative] = previous_pin
        results.append({"case": case, "detected": True, "semantic_error": expected_error, "passed": True})
    return results


def run_mutation_tests(repo_root: Path = REPO_ROOT, dossier: Path = OUT) -> dict[str, Any]:
    analysis = derive_analysis(repo_root)
    cases: list[dict[str, Any]] = []

    def record(name: str, evidence: str) -> None:
        cases.append({"case": name, "detected": True, "evidence": evidence, "passed": True})

    ser_glu = ((286, "SER"), (287, "GLU"))
    graph = build_graph(ser_glu)
    require(graph["heavy_atom_count"] == 15 and len(graph["internal_peptide_edges"]) == 1 and graph["internal_peptide_edges"][0] == ["A286:C", "A287:N"])
    record("straight_graph_and_internal_peptide", "15 named heavy atoms and the exact A286:C-A287:N peptide edge")

    for gap in analysis["gaps"]:
        terminals = gap["graph"]["terminal_connections"]
        require(terminals["N"][1] == node_id(gap["residues"][0]["resseq"], "N") and terminals["C"][0] == node_id(gap["residues"][-1]["resseq"], "C"))
    record("terminal_peptide_connections", "N-flank carbonyl-C-to-first-N and last-C-to-C-flank-N connections are explicit")

    control_graph = build_graph(GAPS[0]["residues"])
    require(control_graph["heavy_atom_count"] == 40 and {node_id(176, "N"), node_id(176, "CG")} <= {neighbor for neighbor, _ in control_graph["adjacency"][node_id(176, "CD")]} and {node_id(177, "CG1"), node_id(177, "CG2")} <= {neighbor for neighbor, _ in control_graph["adjacency"][node_id(177, "CB")]})
    record("branched_graph_and_proline_ring", "40 atoms including VAL branches and PRO CD-N ring closure")

    n_paths = shortest(graph, "A286:N", 2.0)
    c_paths = shortest(graph, "A287:C", 2.0)
    require([n_paths[node_id(286, atom)]["graph_distance_angstrom"] for atom in ATOMS["SER"]] == [2.0, 4.0, 6.0, 8.0, 6.0, 8.0])
    require(c_paths["A287:OE1"]["graph_distance_angstrom"] == 12.0 and n_paths["A287:OE1"]["graph_distance_angstrom"] == 18.0)
    record("both_direction_shortest_paths", "N and C directional weighted distances differ and match exact graph expectations")

    expect_failure(lambda: build_graph(((286, "SER"), (288, "THR"))), "nonconsecutive missing residue scope")
    record("off_by_one_residue_edge", "nonconsecutive residue input fails closed")

    require(hydrogens("SER", "OG") == ("HG",) and hydrogens("SER", "CB") == ("HB2", "HB3") and hydrogens("GLY", "CA") == ("HA2", "HA3"))
    require(sum(len(gap["hydrogen_coverage"]) for gap in analysis["gaps"]) == 104 and analysis["totals"]["attached_hydrogen_count"] == 97)
    require(all(row["hydrogen_count"] > 0 and row["extension_per_hydrogen_angstrom"] >= 1.3 for gap in analysis["gaps"] for row in gap["hydrogen_coverage"] if row["hydrogen_names"]))
    record("sidechain_and_attached_H_coverage", "97 named standard attached hydrogens are covered by their 104 parent balls")

    base_anchor = {"model": "1", "group": "ATOM", "chain": "A", "resseq": "285", "resname": "ASN", "atom": "C", "inscode": "", "altloc": "", "occupancy": 1.0, "xyz": [0.0, 0.0, 0.0], "entity": "1"}
    zero = dict(base_anchor, occupancy=0.0)
    expect_failure(lambda: anchor_candidates([zero], (285, "ASN", "C"), "N", "A286-287"), "missing/nonpositive immediate anchor")
    record("zero_occupancy_anchor", "zero occupancy is not observed and yields no valid anchor")

    alternate = dict(base_anchor, altloc="A")
    expect_failure(lambda: anchor_candidates([base_anchor, alternate], (285, "ASN", "C"), "N", "A286-287"), "mixed blank/alternate anchor is ambiguous")
    record("mixed_altloc_anchor", "mixed blank/alternate anchor is rejected rather than averaged")

    expect_failure(lambda: anchor_candidates([], (285, "ASN", "C"), "N", "A286-287"), "missing/nonpositive immediate anchor")
    record("partial_or_missing_anchor", "missing immediate anchor fails closed")

    nonfinite = dict(base_anchor, xyz=[math.nan, 0.0, 0.0])
    expect_failure(lambda: anchor_candidates([nonfinite], (285, "ASN", "C"), "N", "A286-287"), "nonfinite anchor")
    record("nonfinite_anchor", "NaN anchor coordinates fail closed")

    test_box = {"bounds_angstrom": {"lower": [-1.0, -1.0, -1.0], "upper": [1.0, 1.0, 1.0]}}
    face = aabb_measure([3.0, 0.0, 0.0], test_box)
    require(face["distance_angstrom"] == 2.0 and face["closest_point_angstrom"] == [1.0, 0.0, 0.0])
    record("face_box_distance", "face clamp and exact 2.0 A distance")

    edge = aabb_measure([3.0, 4.0, 0.0], test_box)
    require(math.isclose(edge["distance_angstrom"], math.sqrt(13.0)) and edge["closest_point_angstrom"] == [1.0, 1.0, 0.0])
    record("edge_box_distance", "edge clamp and sqrt(13) distance")

    corner = aabb_measure([4.0, 5.0, 6.0], test_box)
    require(math.isclose(corner["distance_angstrom"], math.sqrt(50.0)) and corner["closest_point_angstrom"] == [1.0, 1.0, 1.0])
    record("corner_box_distance", "corner clamp and sqrt(50) distance")

    require(margin_status(0.0) == "OVERLAP_OR_TANGENT" and margin_status(math.nan) == "UNKNOWN_INVALID" and margin_status(1.0) == "CERTIFIED_SEPARATION")
    record("tangent_NaN_and_positive_margins", "tangent is not positive; NaN is UNKNOWN_INVALID; strictly positive certifies")

    disconnected = copy.deepcopy(graph)
    disconnected["adjacency"]["A286:N"] = []
    disconnected_paths = shortest(disconnected, "A286:N", 2.0)
    require(disconnected_paths["A287:OE1"]["graph_distance_angstrom"] is None and margin_status(math.nan) == "UNKNOWN_INVALID")
    record("disconnected_graph_UNKNOWN", "disconnected graph yields no finite path and cannot certify")

    expect_failure(lambda: build_graph(((286, "MSE"),)), "'MSE'")
    record("nonstandard_residue_UNKNOWN", "nonstandard residue inventory fails closed rather than being guessed")

    require(hydrogens("GLU", "OE2") == ("HE2",) and hydrogens("TYR", "CZ") == () and hydrogens("TYR", "OH") == ("HH",))
    require(next(gap for gap in analysis["gaps"] if gap["gap_range"] == "A286-287")["attached_hydrogen_count"] == 12)
    require(next(gap for gap in analysis["gaps"] if gap["gap_range"] == "A323-329")["attached_hydrogen_count"] == 46)
    require(next(row for row in next(gap for gap in analysis["gaps"] if gap["gap_range"] == "A323-329")["residues"] if row["resseq"] == 329)["standard_attached_hydrogen_count"] == 9)
    record("raw_template_acidic_and_polar_H", "raw GLU OE2-HE2 and TYR CZ-OH/OH-HH bonds validate every named-H inventory; A286=12, A323=46, TYR329=9")

    all_clear_atoms = synthetic_gap_anchor_atoms(repo_root, "A286-287", {"N": [("A", "far"), ("B", "far")], "C": [("A", "far"), ("B", "far")]})
    all_clear_analysis = derive_analysis(repo_root, atoms_override=all_clear_atoms)
    all_clear = next(gap for gap in all_clear_analysis["gaps"] if gap["gap_range"] == "A286-287")
    require(all_clear["classification"] == "DISJOINT_UNDER_ASSUMPTIONS" and all_clear["coherent_state_combination_count"] == 4)
    require([(row["coherent_state_id"], row["classification"], row["cleared_atom_count"]) for row in all_clear["coherent_state_classifications"]] == [("N:A|C:A", "DISJOINT_UNDER_ASSUMPTIONS", 15), ("N:A|C:B", "DISJOINT_UNDER_ASSUMPTIONS", 15), ("N:B|C:A", "DISJOINT_UNDER_ASSUMPTIONS", 15), ("N:B|C:B", "DISJOINT_UNDER_ASSUMPTIONS", 15)])
    require(all(len(row["coherent_pair_ids"]) == 2 for row in all_clear["atom_anchor_bounds"]))
    record("derive_all_four_pairs_clear", "actual derive_analysis bound construction: all four pairs and overall clear with 15/15 atoms per pair")

    n_a = next(row for row in all_clear["atom_anchor_bounds"] if row["direction"] == "N" and row["anchor_hypothesis_id"] == "N:A")
    legacy_last = {}
    for combo in build_anchor_combinations({"N": [row for row in all_clear["anchors"] if row["direction"] == "N"], "C": [row for row in all_clear["anchors"] if row["direction"] == "C"]}):
        for direction in ("N", "C"):
            legacy_last[(direction, combo[direction]["hypothesis_id"])] = combo["coherent_state_id"]
    require(legacy_last[("N", "N:A")] == "N:A|C:B" and n_a["coherent_pair_ids"] == ["N:A|C:A", "N:A|C:B"] and n_a["coherent_pair_ids"] != [legacy_last[("N", "N:A")]])
    record("derive_last_pair_overwrite_detected", "former last-pair map would drop N:A|C:A; actual derive memberships retain both N:A pairs")

    cross_atoms = synthetic_gap_anchor_atoms(repo_root, "A286-287", {"N": [("A", "near"), ("B", "far")], "C": [("A", "far"), ("B", "near")]})
    cross_analysis = derive_analysis(repo_root, atoms_override=cross_atoms)
    cross = next(gap for gap in cross_analysis["gaps"] if gap["gap_range"] == "A286-287")
    states = {row["coherent_state_id"]: row for row in cross["coherent_state_classifications"]}
    require((states["N:A|C:A"]["classification"], states["N:A|C:A"]["cleared_atom_count"]) == ("DISJOINT_UNDER_ASSUMPTIONS", 15))
    require((states["N:B|C:B"]["classification"], states["N:B|C:B"]["cleared_atom_count"]) == ("DISJOINT_UNDER_ASSUMPTIONS", 15))
    require((states["N:A|C:B"]["classification"], states["N:A|C:B"]["cleared_atom_count"]) == ("UNKNOWN", 0) and cross["classification"] == "UNKNOWN")
    record("derive_AA_BB_clear_AB_overlap", "actual derive_analysis: AA/BB clear 15/15, AB clears 0/15 and overall UNKNOWN")

    unmatched_atoms = synthetic_gap_anchor_atoms(repo_root, "A286-287", {"N": [("A", "near")], "C": [("B", "far")]})
    unmatched_analysis = derive_analysis(repo_root, atoms_override=unmatched_atoms)
    unmatched = next(gap for gap in unmatched_analysis["gaps"] if gap["gap_range"] == "A286-287")
    require(unmatched["coherent_state_combination_count"] == 1 and unmatched["coherent_state_classifications"][0]["coherent_state_id"] == "N:A|C:B" and unmatched["coherent_state_classifications"][0]["cleared_atom_count"] == 15 and unmatched["classification"] == "DISJOINT_UNDER_ASSUMPTIONS")
    record("derive_unmatched_altloc_evaluated", "actual derive_analysis evaluates N:A/C:B and clears through the valid C:B side")

    blank = derive_analysis(repo_root)
    require(all(gap["coherent_state_combination_count"] == 1 and gap["coherent_state_classifications"][0]["coherent_state_id"] == "N:blank|C:blank" and gap["classification"] == "UNKNOWN" for gap in blank["gaps"]))
    record("derive_blank_one_pair_unchanged", "actual blank anchors remain one pair and all actual gaps remain UNKNOWN")

    cases.append(primary_analysis_comparison_source_mutation(dossier, repo_root))

    semantic_results = run_semantic_mutations(dossier, repo_root)
    cases.extend(semantic_results)

    controls = copy.deepcopy(analysis)
    next(gap for gap in controls["gaps"] if gap["gap_range"] == "A176-182")["classification"] = "DISJOINT_UNDER_ASSUMPTIONS"
    expect_failure(lambda: derive_blockers(controls, repo_root), "control gap was improperly cleared")
    record("control_clearance_tamper", "A176-182 control cannot be promoted without independent proof")

    require(len(cases) == 31 and all(row["passed"] for row in cases), "31-case mutation/coverage partition drift")
    return {
        "schema": "reversible-iris-color-change/bace-wave18-mutation-results/1", "baseline_verification_ok": True,
        "case_count": 31, "passed_count": 31, "all_passed": True, "cases": cases,
        "semantic_mutations": semantic_results,
        "raw_sources_modified": False, "historical_artifacts_modified": False, "model_or_docking_action": False,
    }


GENERATED_FILES = {
    "BACE_MISSING_SEGMENT_ENVELOPE.md", "analysis_results.json", "atom_margins.csv", "blockers.json", "box_recomputed.json",
    "covalent_graphs.json", "chemical_template_audit.json", "gap_summary.csv", "historical_preservation.json", "hydrogen_coverage.json", "residue_coverage.csv",
    "sensitivity_controls.json", "source_provenance.json", "summary.json", "run_manifest.json",
    "gap_evidence/A176-182.json", "gap_evidence/A176-182.csv", "gap_evidence/A286-287.json", "gap_evidence/A286-287.csv",
    "gap_evidence/A323-329.json", "gap_evidence/A323-329.csv", "raw_outputs/no_models_or_docking.json",
    "provenance/commands.json", "provenance/environment.json", "provenance/scientific-driver-execution.log",
    "verification/independent_verification.json", "verification/mutation_results.json",
}
SOURCE_SCRIPTS = {"analysis/run_bace_missing_segment_envelope.py", "analysis/verify_bace_missing_segment_envelope.py", "analysis/test_bace_missing_segment_envelope.py"}
OUTPUT_SHA256: dict[str, str] = {
    "BACE_MISSING_SEGMENT_ENVELOPE.md": "801c19fbdc1515024f94d6cf1d262231be43e6f6e1c476c92970312a75c5b063",
    "analysis_results.json": "a96f751614c7f1b675798213f1c666d1888800334f0036066a0d8cb043cea2d6",
    "atom_margins.csv": "8c178e29a776989ae5fbbf8699bb851c9e99bf8fb9910c0b73c54470f4bc9c63",
    "blockers.json": "43ebe51732c46eb93bf842dd2d43619f3dd9248b612f3cd8df51f2986c18961b",
    "box_recomputed.json": "fe49eb01ae7f466a634aded80598f94e234ba03fe46fdc9e266408726e30039f",
    "chemical_template_audit.json": "75854c9e713aaba2ea920fea0af6078cef122c66cdf366c7051268c0dcfdd99a",
    "covalent_graphs.json": "7c22cf30247b4cf6d14720faeda760c675b08a22ce8265bdcf07bcf9864b12b8",
    "gap_evidence/A176-182.csv": "910a4b38dbc3d2297a72fd8f959ff518a16d91737591d75bc7de82df10a7ff4b",
    "gap_evidence/A176-182.json": "5b2701fb8e8ccf730ecc16252b59b34456d62cea66178f7c5d61e023b4f0d17b",
    "gap_evidence/A286-287.csv": "b73b16f19322037c4f5509fbbcf5fdf812785e6ecb4e1cc949fad209151b2c0a",
    "gap_evidence/A286-287.json": "21bbc4cc617908757e866738e329264914206084dca3f1e14d324c74768430df",
    "gap_evidence/A323-329.csv": "2ef2434d127fa909d050b8313148677055d4c06f2eff28845c0ba28d01850f32",
    "gap_evidence/A323-329.json": "f8acfaa70f712593b3a03e68cb490076bd227be98ea6dd2eb2c046db041e01b8",
    "gap_summary.csv": "03430b3daed69cce54093c35d8682ee87a6b5d9edb67c9e41950c3cc9933ea81",
    "historical_preservation.json": "5dfb58aef39e2f8fba6af55267f037d0727eb23efebab45873425eb056d2a5d1",
    "hydrogen_coverage.json": "b858b99b83ec27ebae57e031c3312daa6325705fff8026c6cbb3e1688b765b98",
    "provenance/commands.json": "2333200055d0e40ded936e3feefb1f8e927e475b453b90353e13c218f5cede87",
    "provenance/environment.json": "f07438b707affa3d40a6dc4f796907b9d331ee5ae38eebf63ec584f5aaf5f618",
    "provenance/scientific-driver-execution.log": "5e9aeded7f8706146146202f57ef3425917077705851a6657e045ef2371b735f",
    "raw_outputs/no_models_or_docking.json": "dd64449d39c1d7bc46b3b74468d4e1602ff5dbd2734911e48dc3511470682a91",
    "residue_coverage.csv": "91beed4c3ec0ab3d380a93b0549a781c2e53f2a2f4056de3bf1c7ca9646c4456",
    "run_manifest.json": "7db1232c13dc51917604a566e3564afff47d048add50a02248ba7913a38719d9",
    "sensitivity_controls.json": "22ac37d71385a332d23456510fd3e8c4bfb40d0a051d0201df3413660faf575f",
    "source_provenance.json": "336f697162724e641b6b721e7ede840a0e7da6b61624e9f3a8e3e37f05ca142c",
    "summary.json": "288bc7e16bbfdb0ac0032428d4a010b06cfee87816211324b5aaa65da4961dc3",
    "verification/independent_verification.json": "8f41dbd54482dfff058339355e26fbf7a21c9496011229daaa29b723d19c74cb",
    "verification/mutation_results.json": "a68d6cddd7414bda28fbf0a62f8fca0b5a34a59dd2f77bba0529d99fd8a0ae47",
}
EXPECTED_REPORT_SHA256 = OUTPUT_SHA256["BACE_MISSING_SEGMENT_ENVELOPE.md"]
HEX64 = re.compile(r"^[0-9a-f]{64}$")


def valid_hash(value: Any) -> bool:
    return isinstance(value, str) and HEX64.fullmatch(value) is not None


def validate_receipt(receipt: dict[str, Any]) -> None:
    require(receipt.get("schema") == "reversible-iris-color-change/bace-wave18-receipt/1", "receipt schema drift")
    require(receipt.get("wave") == 18 and receipt.get("date") == "2026-12-18" and receipt.get("base_commit") == BASE_COMMIT and receipt.get("branch") == BRANCH and receipt.get("status") == STATUS, "stale receipt identity/status drift")
    for key, expected in no_action_fields().items():
        require(receipt.get(key) == expected, f"receipt no-action claim drift: {key}")
    require(receipt.get("model_accounting") == {"consumed_total": 10, "global_model_cap": 30, "remaining_global_cap": 20, "new_wave18_models": 0}, "receipt model accounting drift")
    require(receipt.get("gap_count") == 3 and receipt.get("residue_count") == 16 and receipt.get("heavy_atom_count") == 104 and receipt.get("attached_hydrogen_count") == 97 and receipt.get("atom_anchor_bound_count") == 208, "receipt graph/count accounting drift")
    require(receipt.get("gap_classifications") == {"A176-182": "UNKNOWN", "A286-287": "UNKNOWN", "A323-329": "UNKNOWN"}, "receipt gap classification drift")
    require(receipt.get("derivative_blocker_count") == 19 and receipt.get("historical_wave13_blockers") == receipt.get("historical_wave17_blockers") == 19, "receipt blocker accounting drift")
    require(receipt.get("acceptance") == redocking_gates(), "receipt redocking gate drift")
    require(receipt.get("unified_wave_accounting") == {"additive_wave18_envelope_receipt": True, "included_in_unified_numerical_wave_count": False, "existing_unified_counts_expected": {"runs": 14, "outputs": 85, "tracked_input_pins": 21}, "unified_wave_receipt_counts_modified": False}, "receipt unified accounting drift")


def validate_public_integration(repo_root: Path, receipt_sha256: str) -> None:
    root_readme = (repo_root / "README.md").read_text(encoding="utf-8")
    analysis_readme = (repo_root / "analysis" / "README.md").read_text(encoding="utf-8")
    workflow = (repo_root / ".github" / "workflows" / "bace-missing-segment-envelope.yml").read_text(encoding="utf-8")
    unified = (repo_root / "analysis" / "verify_wave_receipts.py").read_text(encoding="utf-8")
    require("(analysis/bace-missing-segment-envelope-run-2026-12-18/BACE_MISSING_SEGMENT_ENVELOPE.md)" in root_readme and "Wave18 missing-segment-envelope lane" in root_readme, "root README Wave18 integration drift")
    require("(bace-missing-segment-envelope-run-2026-12-18/BACE_MISSING_SEGMENT_ENVELOPE.md)" in analysis_readme and "Wave18 missing-segment-envelope lane" in analysis_readme and "analysis.test_bace_missing_segment_envelope" in analysis_readme and receipt_sha256 in analysis_readme, "analysis README Wave18 integration/pin drift")
    require(workflow.count("run: python -m pip install numpy rdkit") == 1 and workflow.count('run: python -B -c "import rdkit; from rdkit import Chem; from rdkit.Chem import inchi; print(rdkit.__version__)"') == 1, "CI NumPy/RDKit declaration drift")
    require(workflow.count(f"run: python -B analysis/verify_bace_missing_segment_envelope.py --offline --receipt-sha256 {receipt_sha256} --json") == 1, "CI verifier/receipt pin drift")
    require(workflow.count("run: python -B -m unittest discover -s analysis -p 'test_bace_missing_segment_envelope.py' -v") == 1, "CI focused-test lane drift")
    require(workflow.count("run: python -B analysis/verify_wave_receipts.py --check-explorer --json") == 1 and workflow.count("run: python -B -m unittest discover -s analysis -p 'test_verify_wave_receipts.py' -v") == 1, "CI unified lane drift")
    require(f"branches: [main, {BRANCH}]" in workflow and "PENDING" not in workflow, "CI branch/pending drift")
    require('"run": "bace-missing-segment-envelope-run-2026-12-18"' in unified and '"verifier": "verify_bace_missing_segment_envelope.py"' in unified and receipt_sha256 in unified, "unified Wave18 integration/pin drift")


def offline_guard():
    class Guard:
        def __enter__(self):
            self.original_socket, self.original_create = socket.socket, socket.create_connection
            def forbidden(*args, **kwargs):
                raise ValueError("local-only verifier attempted network access")
            socket.socket, socket.create_connection = forbidden, forbidden
        def __exit__(self, exc_type, exc, traceback):
            socket.socket, socket.create_connection = self.original_socket, self.original_create
    return Guard()


def verify_dossier(dossier: Path = OUT, repo_root: Path = REPO_ROOT, expected_receipt_sha256: str | None = None, network_mode: str = "offline", execute_semantic: bool = True, public_receipt_sha256: str | None = None) -> dict[str, Any]:
    dossier, repo_root = dossier.resolve(), repo_root.resolve()
    require(network_mode in {"online", "offline"}, "network mode must be online or offline")
    require(expected_receipt_sha256 is not None and valid_hash(expected_receipt_sha256), "literal receipt SHA-256 required")
    receipt_path = dossier / "receipt.json"
    actual_receipt_sha = sha(receipt_path)
    require(actual_receipt_sha == expected_receipt_sha256, "receipt SHA-256 mismatch")
    receipt = load(receipt_path)
    validate_receipt(receipt)
    actual = {path.relative_to(dossier).as_posix() for path in dossier.rglob("*") if path.is_file() and path != receipt_path}
    require(actual == GENERATED_FILES == set(OUTPUT_SHA256), "verifier-owned canonical output inventory/pin drift")
    require(receipt["expected_file_inventory"] == sorted(actual) and set(receipt["outputs"]) == actual, "receipt canonical inventory drift")
    for relative in sorted(actual):
        path = dossier / relative
        require(path.is_file() and path.stat().st_size > 0 and receipt["outputs"][relative] == meta(path), f"missing/empty/hash-drift output: {relative}")
        require(sha(path) == OUTPUT_SHA256[relative], f"independent canonical output pin mismatch: {relative}")
    require(set(receipt["analysis_sources"]) == SOURCE_SCRIPTS, "analysis source inventory drift")
    for relative, digest in receipt["analysis_sources"].items():
        require(valid_hash(digest) and sha(repo_root / relative) == digest, f"analysis source hash drift: {relative}")
    require(valid_hash(EXPECTED_REPORT_SHA256) and sha(dossier / "BACE_MISSING_SEGMENT_ENVELOPE.md") == EXPECTED_REPORT_SHA256, "canonical report hash drift")
    validate_public_integration(repo_root, public_receipt_sha256 or expected_receipt_sha256)
    for relative in sorted(actual):
        if relative.endswith(".json") or relative.endswith(".log"):
            load(dossier / relative)
    with offline_guard():
        fresh = derive_analysis(repo_root)
        require(load(dossier / "analysis_results.json") == fresh, "independently recomputed analysis_results drift")
        blockers = derive_blockers(fresh, repo_root)
        require(load(dossier / "blockers.json") == blockers, "independently recomputed derivative blocker drift")
        require(load(dossier / "verification" / "independent_verification.json") == verification_summary(fresh, repo_root), "independent verification output drift")
        require(load(dossier / "box_recomputed.json") == fresh["box"], "recomputed native box drift")
        require(load(dossier / "chemical_template_audit.json") == {"schema": "reversible-iris-color-change/bace-wave18-chemical-template-audit/1", "residues": fresh["chemical_template_audit"]}, "raw chemical-template audit output drift")
        wave13 = repo_root / "analysis" / "bace-receptor-state-policy-run-2026-12-16"
        wave17 = repo_root / "analysis" / "bace2-donor-census-run-2026-12-18"
        historical = load(dossier / "historical_preservation.json")
        require(historical["wave13_tree"] == tree_record(wave13) and historical["wave17_tree"] == tree_record(wave17), "Wave13/17 historical tree drift")
        require(load(wave13 / "blockers.json")["independent_structural_blocker_count"] == load(wave17 / "blockers.json")["wave13_blockers_remaining"] == 19, "live historical 19-blocker drift")
    with (dossier / "atom_margins.csv").open(newline="", encoding="utf-8") as handle:
        atom_rows = list(csv.DictReader(handle))
    require(len(atom_rows) == 208, "atom margin CSV count drift")
    require(sum(row["status"] == "CERTIFIED_SEPARATION" for row in atom_rows if row["gap_range"] == "A286-287") == 23, "A286 atom-direction clearance partition drift")
    require(all(math.isfinite(float(row["inflated_clearance_angstrom"])) for row in atom_rows), "nonfinite atom-direction margin")
    require(sum(row["classification"] == "CERTIFIED_SEPARATION" and row["best_inflated_clearance_angstrom"] > 0 for gap in fresh["gaps"] if gap["gap_range"] == "A286-287" for row in gap["atom_best_bounds"]) == 14, "A286 best-valid-margin partition drift")
    with (dossier / "residue_coverage.csv").open(newline="", encoding="utf-8") as handle:
        require(len(list(csv.DictReader(handle))) == 16, "residue CSV count drift")
    with (dossier / "gap_summary.csv").open(newline="", encoding="utf-8") as handle:
        gap_rows = list(csv.DictReader(handle))
    require(len(gap_rows) == 3 and all(row["classification"] == "UNKNOWN" for row in gap_rows), "gap CSV classification drift")
    for gap in fresh["gaps"]:
        require(load(dossier / "gap_evidence" / f"{gap['gap_range']}.json") == gap, f"gap evidence drift: {gap['gap_range']}")
    mutations = load(dossier / "verification" / "mutation_results.json")
    require(mutations["case_count"] == mutations["passed_count"] == 31 and mutations["all_passed"] and len(mutations["cases"]) == 31 and all(row["passed"] for row in mutations["cases"]), "canonical mutation output drift")
    require(all(gap["coherent_state_combination_count"] == 1 and gap["coherent_state_classifications"][0]["coherent_state_id"] == "N:blank|C:blank" for gap in fresh["gaps"]), "present blank/full-occupancy anchor pair was hidden")
    semantic_results = []
    if network_mode == "offline" and execute_semantic:
        semantic_results = run_semantic_mutations(dossier, repo_root)
        require(semantic_results == mutations["semantic_mutations"], "semantic mutation receipt/output drift")
    result = {
        "ok": True, "receipt_sha256": actual_receipt_sha, "status": STATUS, "network_mode": network_mode,
        "network_fetch_performed": False, "repo_root": str(repo_root), "dossier_root": str(dossier),
        "gap_count": 3, "residue_count": 16, "heavy_atom_count": 104, "attached_hydrogen_count": 97,
        "atom_anchor_bound_count": 208, "canonical_files_verified": len(actual) + 1,
        "mutation_cases_documented": 31, "semantic_mutations_executed": len(semantic_results),
        "gap_classifications": {gap["gap_range"]: gap["classification"] for gap in fresh["gaps"]},
        "gap_worst_inflated_clearance_angstrom": {gap["gap_range"]: gap["worst_inflated_clearance_angstrom"] for gap in fresh["gaps"]},
        "derivative_blocker_count": 19, "certified_gap_count": 0, "historical_wave13_blockers": 19, "historical_wave17_blockers": 19,
        "models_consumed_total": 10, "model_cap": 30, "models_remaining": 20,
        "generated_models": 0, "eligible_states": 0, "docking_runs": 0, "candidate_promotions": 0,
        "next_modeling_scope": "not_authorized",
    }
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dossier", type=Path, default=OUT)
    parser.add_argument("--repo-root", type=Path, default=REPO_ROOT)
    parser.add_argument("--receipt-sha256", required=True)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--online", action="store_true")
    mode.add_argument("--offline", action="store_true")
    parser.add_argument("--mutation-tests", action="store_true")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()
    network_mode = "online" if args.online else "offline"
    result = verify_dossier(args.dossier, args.repo_root, args.receipt_sha256, network_mode)
    if args.mutation_tests:
        result["mutation_tests"] = run_mutation_tests(args.repo_root)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
