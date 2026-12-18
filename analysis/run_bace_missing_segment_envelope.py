#!/usr/bin/env python3
"""Deterministic additive Wave 18 missing-segment-envelope geometry analysis.

Only deposited 7D5B model-1 coordinates, the deposited 66F pose, the realized
26 A box and Wave 13 policy/completeness/blocker records are read. No donor or
model coordinates, alignments, coordinate transfer, modeling, refinement,
receptor conversion, docking, network access or third-party packages are used.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import heapq
import io
import json
import math
import os
import shlex
import shutil
import tempfile
from pathlib import Path
from typing import Any

import verify_bace_missing_segment_envelope as independent

REPO_ROOT = Path(__file__).resolve().parent.parent
RAW = REPO_ROOT / "analysis/bace-pair-readiness-run-2026-12-15/raw/structures/7D5B.cif"
NATIVE_SDF = REPO_ROOT / "analysis/bace-pair-readiness-run-2026-12-15/reference-poses/7D5B_66F.sdf"
REALIZED_BOX = REPO_ROOT / "analysis/bace-verubecestat-redocking-run-2026-12-15/box_definitions.json"
WAVE13 = REPO_ROOT / "analysis/bace-receptor-state-policy-run-2026-12-16"
WAVE17 = REPO_ROOT / "analysis/bace2-donor-census-run-2026-12-18"
OUT = REPO_ROOT / "analysis/bace-missing-segment-envelope-run-2026-12-18"
OUT_REL = "analysis/bace-missing-segment-envelope-run-2026-12-18"
REVIEW_HISTORY = REPO_ROOT / "analysis" / "wave18-review-history-2026-12-18"
INITIAL_WAVE18_COMMIT = "43db68d71bfcae3a779526df8d67915231ba6b8d"
INITIAL_WAVE18_RECEIPT_SHA256 = "719d77c1086e3f37e63d7d72f1b5d3d209c432eb1ef9f302738dd6f256c0c1e9"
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


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def sha_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha(path: Path) -> str:
    return sha_bytes(path.read_bytes())


def meta(path: Path) -> dict[str, Any]:
    return {"bytes": path.stat().st_size, "sha256": sha(path)}


def load(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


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


def source_atoms() -> list[dict[str, Any]]:
    require(sha(RAW) == RAW_SHA256, "7D5B raw mmCIF hash drift")
    atoms = [atom_record(row) for row in cif_rows(RAW.read_text(encoding="utf-8"), "atom_site")]
    require(atoms, "empty 7D5B atom_site")
    return atoms


def native_box(atoms: list[dict[str, Any]]) -> dict[str, Any]:
    ligand = [a for a in atoms if a["model"] == "1" and a["chain"] == "A" and a["resname"] == "66F" and a["resseq"] == "401" and a["entity"] == "3" and a["group"] == "HETATM"]
    require(len(ligand) == 28 and all(a["altloc"] == "" and a["occupancy"] == 1.0 and a["element"] not in {"H", "D"} for a in ligand), "native 66F identity/occupancy drift")
    require(all(math.isfinite(v) for a in ligand for v in a["xyz"]), "nonfinite native 66F coordinate")
    require(coordinate_digest(ligand) == NATIVE_COORDINATE_SHA256, "native 66F coordinate hash drift")
    require(sha(NATIVE_SDF) == NATIVE_SDF_SHA256, "native 66F SDF hash drift")
    lines = NATIVE_SDF.read_text(encoding="utf-8").splitlines()
    count = int(lines[3][0:3])
    require(count == 28, "native 66F SDF atom count drift")
    sdf_xyz = [[float(lines[4 + i][0:10]), float(lines[4 + i][10:20]), float(lines[4 + i][20:30])] for i in range(count)]
    require(all(math.dist(sdf_xyz[i], ligand[i]["xyz"]) < 1e-9 for i in range(28)), "native 66F SDF/mmCIF coordinate mismatch")
    center = [sum(a["xyz"][axis] for a in ligand) / 28 for axis in range(3)]
    require(sha(REALIZED_BOX) == BOX_SHA256, "realized box definition hash drift")
    realized = load(REALIZED_BOX)["targets"]["7D5B"]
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


def compute_analysis(repo_root: Path = REPO_ROOT, atoms_override: list[dict[str, Any]] | None = None) -> dict[str, Any]:
    require(repo_root.resolve() == REPO_ROOT.resolve(), "analysis root mismatch")
    for name, digest in WAVE13_SHA256.items():
        require(sha(WAVE13 / name) == digest, f"Wave13 {name} hash drift")
    require(sha(WAVE17 / "receipt.json") == WAVE17_RECEIPT_SHA256, "Wave17 receipt hash drift")
    require(sha(RAW) == RAW_SHA256, "7D5B raw mmCIF hash drift")
    atoms = source_atoms() if atoms_override is None else atoms_override
    template_names = list(dict.fromkeys(resname for spec in GAPS for _, resname in spec["residues"]))
    template_audit = validate_chemical_templates(RAW.read_text(encoding="utf-8"), template_names)
    box = native_box(atoms)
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


def csv_bytes(fields: list[str], rows: list[dict[str, Any]]) -> bytes:
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(buffer, fieldnames=fields, lineterminator="\r\n", extrasaction="ignore")
    writer.writeheader()
    writer.writerows(rows)
    return buffer.getvalue().encode()


BOUND_FIELDS = ["gap_range", "resseq", "resname", "atom", "direction", "anchor_hypothesis_id", "anchor_resseq", "anchor_resname", "anchor_atom", "anchor_altloc", "anchor_occupancy", "anchor_x", "anchor_y", "anchor_z", "anchor_box_distance_angstrom", "graph_distance_angstrom", "attached_hydrogen_count", "hydrogen_extension_angstrom", "sensitivity_angstrom", "floating_point_tolerance_angstrom", "inflated_radius_angstrom", "inflated_clearance_angstrom", "status", "path_json"]


def bound_csv_rows(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    result = []
    for row in rows:
        xyz = row["anchor_xyz_angstrom"]
        result.append(dict(row,
            anchor_resseq=row["anchor_identity"]["resseq"], anchor_resname=row["anchor_identity"]["resname"], anchor_atom=row["anchor_identity"]["atom"], anchor_altloc=row["anchor_identity"]["altloc"], anchor_occupancy=row["anchor_identity"]["occupancy"],
            anchor_x=xyz[0], anchor_y=xyz[1], anchor_z=xyz[2], path_json=json.dumps(row["path"], separators=(",", ":"))))
    return result


def derivative_blockers(analysis: dict[str, Any]) -> dict[str, Any]:
    historical = load(WAVE13 / "blockers.json")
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


def source_document() -> dict[str, Any]:
    return {
        "schema": "reversible-iris-color-change/bace-wave18-source-provenance/1",
        "sources": {
            "raw_7D5B_mmcif": {"path": "analysis/bace-pair-readiness-run-2026-12-15/raw/structures/7D5B.cif", "sha256": RAW_SHA256},
            "native_66F_sdf": {"path": "analysis/bace-pair-readiness-run-2026-12-15/reference-poses/7D5B_66F.sdf", "sha256": NATIVE_SDF_SHA256, "native_coordinate_sha256": NATIVE_COORDINATE_SHA256},
            "realized_box": {"path": "analysis/bace-verubecestat-redocking-run-2026-12-15/box_definitions.json", "sha256": BOX_SHA256},
            "wave13_policy": {"path": "analysis/bace-receptor-state-policy-run-2026-12-16/policy.json", "sha256": WAVE13_SHA256["policy.json"]},
            "wave13_blockers": {"path": "analysis/bace-receptor-state-policy-run-2026-12-16/blockers.json", "sha256": WAVE13_SHA256["blockers.json"]},
            "wave13_completeness": {"path": "analysis/bace-receptor-state-policy-run-2026-12-16/completeness_inventory.json", "sha256": WAVE13_SHA256["completeness_inventory.json"]},
            "wave17_receipt": {"path": "analysis/bace2-donor-census-run-2026-12-18/receipt.json", "sha256": WAVE17_RECEIPT_SHA256},
        },
        "raw_mmcif_sha256": RAW_SHA256, "native_coordinate_sha256": NATIVE_COORDINATE_SHA256,
        "chemical_component_atom_and_bond_records_revalidated_for_every_residue": True,
        "initial_review_history": "analysis/wave18-review-history-2026-12-18",
        "other_repositories_modified": False, "credentials_or_research_desk_used": False,
        **no_action_fields(),
    }


def historical_document() -> dict[str, Any]:
    return {
        "schema": "reversible-iris-color-change/bace-wave18-historical-preservation/1",
        "historical_artifacts_modified": False,
        "wave13_expected_blockers": 19, "wave17_expected_blockers": 19,
        "wave13_receipt_sha256": WAVE13_SHA256["receipt.json"], "wave17_receipt_sha256": WAVE17_RECEIPT_SHA256,
        "wave13_tree": tree_record(WAVE13), "wave17_tree": tree_record(WAVE17),
        "unified_historical_counts": {"runs": 14, "outputs": 85, "tracked_input_pins": 21},
        "additive_wave18_receipt": True, "included_in_unified_numerical_wave_count": False,
        "initial_wave18_review_history": {
            "commit": INITIAL_WAVE18_COMMIT, "receipt_sha256": INITIAL_WAVE18_RECEIPT_SHA256,
            "path": "analysis/wave18-review-history-2026-12-18", "initial_A286_clearance_superseded": True,
            "corrections": ["GLU OE2-HE2 restored from raw chemical template", "nonexistent TYR CZ-HZ removed", "coherent N/C altloc combinations required", "seven semantic mutations execute full offline verification", "full Cartesian N×C altloc pairs and primary-comparison source mutation recorded in cross-altloc-and-primary-comparison-correction.json", "directional pair membership correction recorded in altloc-pair-membership-correction.json", "actual derive_analysis synthetic-anchor regressions recorded in altloc-derive-level-coverage-correction.json"],
        },
        "origin_main_modified": False, "other_repositories_modified": False,
    }


def summary_document(analysis: dict[str, Any], blockers: dict[str, Any]) -> dict[str, Any]:
    outcomes = {gap["gap_range"]: {"sequence": gap["sequence"], "classification": gap["classification"], "worst_inflated_clearance_angstrom": gap["worst_inflated_clearance_angstrom"], "worst_atom": gap["worst_atom"], "heavy_atom_count": gap["heavy_atom_count"], "attached_hydrogen_count": gap["attached_hydrogen_count"], "unresolved_control": gap["unresolved_control"]} for gap in analysis["gaps"]}
    return {
        "schema": "reversible-iris-color-change/bace-wave18-summary/1", "wave": 18, "date": "2026-12-18",
        "gap_outcomes": outcomes, "derivative_blocker_count": blockers["derivative_blocker_count"],
        "certified_gap_count": sum(gap["classification"] == "DISJOINT_UNDER_ASSUMPTIONS" for gap in analysis["gaps"]),
        "initial_positive_clearance_superseded": True,
        "initial_review_history": "analysis/wave18-review-history-2026-12-18",
        "box_exclusion_only": True, "clearance_is_not_native_geometry_or_biology": True,
        **analysis["totals"], **no_action_fields(),
    }


def manifest_document(analysis: dict[str, Any], blockers: dict[str, Any], mutation_count: int) -> dict[str, Any]:
    return {
        "schema": "reversible-iris-color-change/bace-wave18-run-manifest/1", "wave": 18, "date": "2026-12-18",
        "base_commit": BASE_COMMIT, "branch": BRANCH, **no_action_fields(),
        **analysis["totals"], "mutation_case_count": mutation_count, "semantic_mutation_count": 7,
        "chemical_template_residue_count": len(analysis["chemical_template_audit"]),
        "certified_gap_count": sum(gap["classification"] == "DISJOINT_UNDER_ASSUMPTIONS" for gap in analysis["gaps"]),
        "gap_classifications": {gap["gap_range"]: gap["classification"] for gap in analysis["gaps"]},
        "derivative_blocker_count": blockers["derivative_blocker_count"], "acceptance": redocking_gates(),
        "model_accounting": {"consumed_total": 10, "global_model_cap": 30, "remaining_global_cap": 20, "new_wave18_models": 0},
        "native_segment_geometry_established": False, "missing_coordinates_assigned": False,
        "coordinate_transfer_invoked": False, "model_generation_invoked": False,
        "next_modeling_scope": "not_authorized", "next_scope_permitted": False,
    }


def report_text(analysis: dict[str, Any], blockers: dict[str, Any]) -> str:
    oe2_c = next(row for gap in analysis["gaps"] if gap["gap_range"] == "A286-287" for row in gap["atom_anchor_bounds"] if row["resseq"] == 287 and row["atom"] == "OE2" and row["direction"] == "C")
    oe2_n = next(row for gap in analysis["gaps"] if gap["gap_range"] == "A286-287" for row in gap["atom_anchor_bounds"] if row["resseq"] == 287 and row["atom"] == "OE2" and row["direction"] == "N")
    require(oe2_c["inflated_clearance_angstrom"] < 0 and oe2_n["inflated_clearance_angstrom"] < 0, "corrected GLU OE2 must fail both directions")
    lines = [
        "# Wave 18 — 7D5B missing-segment covalent-envelope box analysis", "", "## Status: PREPARATION_BLOCKED", "",
        f"Independent-review correction: raw 7D5B chemical-component records prove GLU OE2–HE2 and TYR CZ–OH/OH–HH; GLU HE2 is now included and nonexistent TYR CZ–HZ is removed. Corrected GLU287 OE2 has C-side radius {oe2_c['inflated_radius_angstrom']:.9f} A, anchor-box distance {oe2_c['anchor_box_distance_angstrom']:.12f} A and 1 A sensitivity margin {oe2_c['inflated_clearance_angstrom']:.12f} A; N-side margin is also negative. Therefore A286–287 is UNKNOWN and its blocker remains. The initial positive-clearance result is superseded but preserved under analysis/wave18-review-history-2026-12-18.", "",
        "This additive AI-assisted geometry-only packet analyzes exactly 7D5B chain-A A176–182 (PVAGSGT), A286–287 (SE), and A323–329 (MGAGLNY). A176 and A323 are unresolved controls. No donor/template coordinates, alignments, coordinate transfer, conformer generation, PDB2PQR, MODELLER, ESMFold, refinement, receptor conversion, docking, network/model calls, or biological inference were used.", "",
        "Every standard heavy atom is represented in an exact named amino-acid covalent graph. Every internal residue heavy-atom graph and every per-parent named-H inventory is independently checked against raw chemical-component atom/bond records; terminal OXT/HXT and internal peptide N-terminal hydrogens are handled explicitly. Every internal peptide bond and both observed immediate-flank peptide connections use a documented uniform 2.0 A upper length, including chemistry margin. Weighted shortest paths start at the actual positive-occupancy model-1 N-side carbonyl C or C-side amide N. Each heavy-atom ball also covers all standard attached hydrogens by an explicit 1.3 A extension. Radii are analytically inflated by 1.0 A sensitivity plus 1e-9 A floating-point tolerance; neither radii nor box are shrunk.", "",
        "Anchor altlocs are evaluated as the full Cartesian product of every admitted positive-occupancy N-anchor state × every admitted C-anchor state, with unique N:/C: pair identities. Each directional bound is evaluated by exact N/C anchor-hypothesis membership in every pair, never by a last-pair map. Every pair must provide at least one valid N- or C-side exclusion for every atom; one clearing pair cannot hide another overlapping pair. The present six anchors form the explicit N:blank|C:blank pair and no actual state is hidden.", "",
        "For every atom/direction/anchor state, the exact anchor-to-box distance uses the clamped closest point on the unchanged 26 A AABB. A strictly positive distance-minus-inflated-radius margin certifies that one ball is disjoint from the box. The best valid N/C result is selected within each coherent state, and the worst admitted state determines the atom outcome; pairwise ball overlap, averaged radii, tangency, missing atoms, nonfinite values, disconnected graphs and ineligible anchors never certify clearance.", "",
        "## Actual outcomes", "",
    ]
    for gap in analysis["gaps"]:
        margin = gap["worst_inflated_clearance_angstrom"]
        rendered = "not applicable (UNKNOWN)" if margin is None else f"{margin:.12f} A"
        lines.append(f"- **{gap['gap_range']} / {gap['sequence']}:** `{gap['classification']}`; {gap['heavy_atom_count']} standard heavy atoms and {gap['attached_hydrogen_count']} named standard attached hydrogens covered; worst required-margin: {rendered}.")
    blocker_summary = "The derivative blocker list contains all **19** historical records; **zero gap blockers are cleared**." if not blockers["cleared_gap_blockers"] else f"The derivative blocker list contains **{blockers['derivative_blocker_count']}** records after removing only independently certified gap records."
    lines += ["",
        blocker_summary + " Historical Wave13 and Wave17 packets and their expected 19-blocker receipts are unchanged. Any overlap/tangent/UNKNOWN is a failure to certify exclusion, not evidence of a real clash or a biological negative.", "",
        "## Claim boundary", "",
        "Clearance means only box exclusion under the declared graph-length, hydrogen and sensitivity assumptions. It does not establish observed/native segment geometry, loop closure, steric validity, binding, pose recovery, affinity, selectivity, iris efficacy, safety, reversibility, pharmacokinetics, clinical readiness, dose/regimen, or human/animal-use recommendations. `native_segment_geometry_established=false` and `missing_coordinates_assigned=false`.", "",
        "Model accounting remains 10/30 consumed and 20 remaining; Wave18 consumed zero slots. Eligible states, docking runs and candidate promotions remain zero. `coordinate_transfer_invoked=false`, `model_generation_invoked=false`, next modeling is `not_authorized`, and every redocking gate is unchanged.", "",
                "The standalone standard-library verifier independently reparses raw mmCIF and native SDF, recomputes the box, raw-template-validated graphs and named-H inventories, coherent altloc combinations, paths, radii, exact AABB distances, per-atom margins, classifications and derivative blockers. Thirty-one focused synthetic/adversarial checks cover straight/branched graphs, both directions, peptide/off-by-one edges, raw acidic/polar templates, omitted sidechains/hydrogens/atoms, occupancy/full-Cartesian-altloc/partial anchors, face/edge/corner/tangent boxes, NaN/disconnected graphs, radius/box/center/tolerance tampering, swapped anchors, control-clearing and unrelated-blocker edits. Synthetic anchor records are driven through the actual derive_analysis bound constructor to assert pair memberships, per-pair classifications/cleared counts and overall outcomes for all-four-pair clearance, AA/BB-clear with AB-overlap, unmatched N:A/C:B and unchanged blank-pair membership. A former last-pair-overwrite regression loses required memberships, and a verifier-source mutation disables the primary analysis comparison to ensure the semantic regression fails. Seven semantic mutations execute full offline dossier verification with consistently updated receipt/canonical pins; byte-hash rejection is separate. Deterministic clean regeneration, offline and no-network online-labelled verification, relocated exact archives, historical 14/85/21 unified accounting and additive Wave18 integration are required.",
 "",
    ]
    return "\n".join(lines)


def build_documents(analysis: dict[str, Any], verification: dict[str, Any], mutations: dict[str, Any]) -> dict[str, bytes]:
    blockers = derivative_blockers(analysis)
    summary = summary_document(analysis, blockers)
    manifest = manifest_document(analysis, blockers, mutations["case_count"])
    outputs: dict[str, bytes] = {}
    documents = {
        "analysis_results.json": analysis,
        "covalent_graphs.json": {"schema": "reversible-iris-color-change/bace-wave18-covalent-graphs/1", "graphs": [{"gap_range": gap["gap_range"], **gap["graph"]} for gap in analysis["gaps"]]},
        "chemical_template_audit.json": {"schema": "reversible-iris-color-change/bace-wave18-chemical-template-audit/1", "residues": analysis["chemical_template_audit"]},
        "hydrogen_coverage.json": {"schema": "reversible-iris-color-change/bace-wave18-hydrogen-coverage/1", "coverage": [row for gap in analysis["gaps"] for row in gap["hydrogen_coverage"]]},
        "box_recomputed.json": analysis["box"],
        "sensitivity_controls.json": {"schema": "reversible-iris-color-change/bace-wave18-sensitivity/1", "controls": [{"gap_range": gap["gap_range"], "results": gap["sensitivity_controls"]} for gap in analysis["gaps"]]},
        "source_provenance.json": source_document(), "historical_preservation.json": historical_document(),
        "summary.json": summary, "run_manifest.json": manifest, "blockers.json": blockers,
        "raw_outputs/no_models_or_docking.json": {"schema": "reversible-iris-color-change/bace-wave18-no-actions/1", **no_action_fields()},
        "provenance/environment.json": {"schema": "reversible-iris-color-change/bace-wave18-environment/1", "runtime": "Python standard library only", "third_party_packages_required": False, **no_action_fields()},
        "provenance/commands.json": {
            "schema": "reversible-iris-color-change/bace-wave18-commands/1",
            "scientific_driver": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -S analysis/run_bace_missing_segment_envelope.py --execute",
            "receipt_regeneration": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -S analysis/run_bace_missing_segment_envelope.py --finalize",
            "offline_verifier": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_bace_missing_segment_envelope.py --offline --receipt-sha256 <release-receipt-sha256> --json",
            "online_verifier": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_bace_missing_segment_envelope.py --online --receipt-sha256 <release-receipt-sha256> --json",
            "focused_tests": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -m unittest analysis.test_bace_missing_segment_envelope -v",
            "mutation_tests": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_bace_missing_segment_envelope.py --offline --receipt-sha256 <release-receipt-sha256> --mutation-tests --json",
            "unified": "python -B analysis/verify_wave_receipts.py --check-explorer --json",
            "online_policy": "online mode is an explicitly labelled no-network verification: committed raw local sources make network access unnecessary",
        },
        "verification/independent_verification.json": verification, "verification/mutation_results.json": mutations,
    }
    for name, value in documents.items():
        outputs[name] = json_bytes(value)
    outputs["provenance/scientific-driver-execution.log"] = (json.dumps({**no_action_fields(), "mutation_case_count": mutations["case_count"], "derivative_blocker_count": blockers["derivative_blocker_count"]}, sort_keys=True) + "\n").encode()
    outputs["BACE_MISSING_SEGMENT_ENVELOPE.md"] = report_text(analysis, blockers).encode()
    all_bounds = [row for gap in analysis["gaps"] for row in gap["atom_anchor_bounds"]]
    outputs["atom_margins.csv"] = csv_bytes(BOUND_FIELDS, bound_csv_rows(all_bounds))
    for gap in analysis["gaps"]:
        outputs[f"gap_evidence/{gap['gap_range']}.json"] = json_bytes(gap)
        outputs[f"gap_evidence/{gap['gap_range']}.csv"] = csv_bytes(BOUND_FIELDS, bound_csv_rows(gap["atom_anchor_bounds"]))
    residue_fields = ["gap_range", "resseq", "resname", "standard_heavy_atom_count", "standard_attached_hydrogen_count"]
    outputs["residue_coverage.csv"] = csv_bytes(residue_fields, [dict(row, gap_range=gap["gap_range"]) for gap in analysis["gaps"] for row in gap["residues"]])
    gap_fields = ["gap_range", "sequence", "classification", "heavy_atom_count", "attached_hydrogen_count", "worst_inflated_clearance_angstrom", "unresolved_control"]
    outputs["gap_summary.csv"] = csv_bytes(gap_fields, [{key: gap[key] for key in gap_fields} for gap in analysis["gaps"]])
    return outputs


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


def validate_output_path(out: Path) -> Path:
    out = out.resolve()
    require(out != REPO_ROOT and not REPO_ROOT.is_relative_to(out), "output must not equal/contain repository")
    for root in (RAW.parent.parent.parent, REALIZED_BOX.parent, WAVE13, WAVE17):
        root = root.resolve()
        require(out != root and not out.is_relative_to(root) and not root.is_relative_to(out), f"unsafe output/input overlap: {root}")
    return out


def validate_existing_output(out: Path) -> None:
    if not out.exists():
        return
    require(out.is_dir(), "existing output is not a directory")
    actual = {p.relative_to(out).as_posix() for p in out.rglob("*") if p.is_file()}
    require(actual == GENERATED_FILES | ({"receipt.json"} if (out / "receipt.json").exists() else set()), "existing Wave18 exact inventory drift")
    if (out / "receipt.json").exists():
        receipt = load(out / "receipt.json")
        require(receipt.get("wave") == 18 and receipt.get("base_commit") == BASE_COMMIT and receipt.get("status") == STATUS, "existing receipt identity drift")
        for relative, expected in receipt["outputs"].items():
            require(meta(out / relative) == expected, f"existing receipt output drift: {relative}")


def scientific_run(out: Path = OUT) -> None:
    out = validate_output_path(out)
    validate_existing_output(out)
    existed = out.exists()
    out.parent.mkdir(parents=True, exist_ok=True)
    stage = Path(tempfile.mkdtemp(prefix=f".{out.name}.stage-", dir=out.parent))
    backup = None
    try:
        analysis = compute_analysis()
        independent_analysis = independent.derive_analysis(REPO_ROOT)
        require(analysis == independent_analysis, "independent raw recomputation disagrees with generator")
        verification = independent.verification_summary(independent_analysis)
        mutations = independent.run_mutation_tests(REPO_ROOT)
        for relative, data in build_documents(analysis, verification, mutations).items():
            write_bytes(stage / relative, data)
        actual = {p.relative_to(stage).as_posix() for p in stage.rglob("*") if p.is_file()}
        require(actual == GENERATED_FILES, "generated stage inventory drift")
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


def finalize(out: Path = OUT) -> None:
    out = validate_output_path(out)
    validate_existing_output(out)
    files = sorted(p for p in out.rglob("*") if p.is_file() and p.name != "receipt.json")
    require({p.relative_to(out).as_posix() for p in files} == GENERATED_FILES, "finalization inventory drift")
    analysis = load(out / "analysis_results.json")
    blockers = load(out / "blockers.json")
    receipt = {
        "schema": "reversible-iris-color-change/bace-wave18-receipt/1", "wave": 18, "date": "2026-12-18",
        "base_commit": BASE_COMMIT, "branch": BRANCH, **no_action_fields(), **analysis["totals"],
        "gap_classifications": {gap["gap_range"]: gap["classification"] for gap in analysis["gaps"]},
        "gap_worst_inflated_clearance_angstrom": {gap["gap_range"]: gap["worst_inflated_clearance_angstrom"] for gap in analysis["gaps"]},
        "derivative_blocker_count": blockers["derivative_blocker_count"], "historical_wave13_blockers": 19, "historical_wave17_blockers": 19,
        "model_accounting": {"consumed_total": 10, "global_model_cap": 30, "remaining_global_cap": 20, "new_wave18_models": 0},
        "acceptance": redocking_gates(), "historical_preservation": historical_document(),
        "native_coordinate_sha256": NATIVE_COORDINATE_SHA256, "raw_mmcif_sha256": RAW_SHA256,
        "analysis_sources": {relative: sha(REPO_ROOT / relative) for relative in sorted(SOURCE_SCRIPTS)},
        "unified_wave_accounting": {"additive_wave18_envelope_receipt": True, "included_in_unified_numerical_wave_count": False, "existing_unified_counts_expected": {"runs": 14, "outputs": 85, "tracked_input_pins": 21}, "unified_wave_receipt_counts_modified": False},
        "expected_file_inventory": [p.relative_to(out).as_posix() for p in files],
        "outputs": {p.relative_to(out).as_posix(): meta(p) for p in files},
    }
    temporary = out / ".receipt.tmp"
    write_bytes(temporary, json_bytes(receipt))
    os.replace(temporary, out / "receipt.json")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--execute", action="store_true")
    parser.add_argument("--finalize", action="store_true")
    args = parser.parse_args()
    require(args.execute != args.finalize, "choose exactly one of --execute or --finalize")
    if args.execute:
        scientific_run(args.out.resolve())
        print(json.dumps({"status": STATUS, "new_models": 0, "docking_runs": 0}, sort_keys=True))
    else:
        finalize(args.out.resolve())
        print(json.dumps({"status": STATUS, "receipt_sha256": sha(args.out.resolve() / "receipt.json")}, sort_keys=True))


if __name__ == "__main__":
    main()
