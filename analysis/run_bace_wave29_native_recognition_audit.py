#!/usr/bin/env python3
"""Local-only Wave29 native-recognition and preparation-attribution audit.

Reads committed Wave27/Wave28 artifacts and policy inputs, writes deterministic
JSON/Markdown dossier outputs, and performs no docking, protonation, structure
generation, candidate promotion, network access, or mutation of source lanes.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import sys
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
POLICY_REL = "analysis/bace_wave29_native_recognition_audit_policy.json"
DEFAULT_DOSSIER_REL = "analysis/bace-wave29-native-recognition-audit-run-2026-12-25"
GENERATOR_REL = "analysis/run_bace_wave29_native_recognition_audit.py"
VERIFIER_REL = "analysis/verify_bace_wave29_native_recognition_audit.py"
STATES = ("AA", "AB", "BA", "BB")
SEEDS = (20261215, 20261216, 20261217, 20261218)
TARGET_ORDER = ("7D2V", "7D5B")
REQUIRED_WORDING = "Distance contacts are not H-bond validation."
SCHEMA_ROOT = "reversible-iris-color-change/bace-wave29"
FORBIDDEN_EXTENSIONS = (".pdb", ".sdf", ".pdbqt", ".pqr", ".cif", ".zip")


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def json_bytes(obj: Any) -> bytes:
    return (json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=True) + "\n").encode("utf-8")


def write_json(path: Path, obj: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_bytes(json_bytes(obj))
    tmp.replace(path)


def write_bytes(path: Path, data: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_bytes(data)
    tmp.replace(path)


def strict_json_load(path: Path) -> Any:
    def reject(value: str):
        raise ValueError(f"non-finite JSON constant: {value}")

    def pairs_hook(pairs):
        out = {}
        for key, value in pairs:
            if key in out:
                raise ValueError(f"duplicate JSON key: {key}")
            out[key] = value
        return out

    return json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=pairs_hook, parse_constant=reject)


def input_paths(policy: dict[str, Any]) -> dict[str, str]:
    return {item["path"]: item["sha256"] for item in policy["inputs"]}


def pinned(policy: dict[str, Any], rel: str) -> str:
    pins = input_paths(policy)
    if rel not in pins:
        raise ValueError(f"input is not pinned by Wave29 policy: {rel}")
    return rel


def abs_input(repo: Path, policy: dict[str, Any], rel: str) -> Path:
    pinned(policy, rel)
    path = repo / rel
    if not path.is_file():
        raise ValueError(f"pinned input is missing: {rel}")
    return path


def parse_sdf(path: Path) -> dict[str, Any]:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    if len(lines) < 5:
        raise ValueError(f"SDF is too short: {path.name}")
    counts = lines[3]
    atom_count = int(counts[0:3])
    bond_count = int(counts[3:6])
    atoms = []
    for offset in range(atom_count):
        line = lines[4 + offset]
        atoms.append({
            "sdf_index": offset + 1,
            "x": float(line[0:10]),
            "y": float(line[10:20]),
            "z": float(line[20:30]),
            "element": line[31:34].strip().upper(),
        })
    bonds = []
    start = 4 + atom_count
    for offset in range(bond_count):
        line = lines[start + offset]
        bonds.append({
            "a": int(line[0:3]),
            "b": int(line[3:6]),
            "order": int(line[6:9]),
        })
    return {"atom_count": atom_count, "bond_count": bond_count, "atoms": atoms, "bonds": bonds}


def sdf_attached_hydrogens(sdf: dict[str, Any], atom_index: int) -> list[int]:
    elements = {atom["sdf_index"]: atom["element"] for atom in sdf["atoms"]}
    attached = []
    for bond in sdf["bonds"]:
        if atom_index not in (bond["a"], bond["b"]):
            continue
        other = bond["b"] if bond["a"] == atom_index else bond["a"]
        if elements.get(other) == "H":
            attached.append(other)
    return sorted(set(attached))


def sdf_bonded_parent(sdf: dict[str, Any], atom_index: int) -> int | None:
    elements = {atom["sdf_index"]: atom["element"] for atom in sdf["atoms"]}
    parents = []
    for bond in sdf["bonds"]:
        if atom_index not in (bond["a"], bond["b"]):
            continue
        other = bond["b"] if bond["a"] == atom_index else bond["a"]
        if elements.get(other) != "H":
            parents.append(other)
    if len(parents) != 1:
        raise ValueError(f"expected one heavy-atom parent for SDF atom {atom_index}, got {parents}")
    return parents[0]


def parse_ligand_pdbqt(path: Path) -> dict[str, Any]:
    serial_to_sdf: dict[int, int] = {}
    atoms = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("REMARK INDEX MAP"):
            values = [int(token) for token in line.split()[3:]]
            if len(values) % 2 != 0:
                raise ValueError("odd ligand REMARK INDEX MAP token count")
            for sdf_index, serial in zip(values[0::2], values[1::2]):
                if serial in serial_to_sdf:
                    raise ValueError(f"duplicate ligand INDEX MAP serial: {serial}")
                serial_to_sdf[serial] = sdf_index
        elif line.startswith(("ATOM", "HETATM")):
            tokens = line.split()
            if len(tokens) < 12:
                raise ValueError("malformed ligand PDBQT atom line")
            atoms.append({
                "serial": int(tokens[1]),
                "name": tokens[2],
                "x": float(tokens[5]),
                "y": float(tokens[6]),
                "z": float(tokens[7]),
                "charge": float(tokens[10]),
                "charge_token": tokens[10],
                "ad_type": tokens[11],
            })
    serials = [atom["serial"] for atom in atoms]
    if serials != list(range(1, len(atoms) + 1)):
        raise ValueError("ligand PDBQT serials are not contiguous 1..N")
    if set(serial_to_sdf) != set(serials):
        raise ValueError("ligand PDBQT INDEX MAP does not cover every serial")
    if len(set(serial_to_sdf.values())) != len(serial_to_sdf):
        raise ValueError("ligand PDBQT INDEX MAP is not injective")
    return {"serial_to_sdf": serial_to_sdf, "sdf_to_serial": {v: k for k, v in serial_to_sdf.items()}, "atoms": atoms}


def distance(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    return math.dist(a, b)


def coords(atom: dict[str, Any]) -> tuple[float, float, float]:
    return atom["x"], atom["y"], atom["z"]


def parse_mmcif_atom_site(path: Path) -> list[dict[str, str]]:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    start = None
    for index, line in enumerate(lines):
        if line.strip() == "_atom_site.group_PDB":
            start = index
            break
    if start is None:
        raise ValueError(f"no _atom_site group_PDB header in {path.name}")
    columns = []
    index = start
    while index < len(lines) and lines[index].strip().startswith("_atom_site."):
        columns.append(lines[index].strip().split(".", 1)[1])
        index += 1
    rows = []
    while index < len(lines):
        stripped = lines[index].strip()
        if stripped.startswith("#"):
            break
        if stripped.startswith(("ATOM ", "HETATM ")):
            parts = stripped.split()
            if len(parts) != len(columns):
                raise ValueError(f"unexpected atom_site row width in {path.name}")
            rows.append(dict(zip(columns, parts)))
        index += 1
    return rows


def water_id(row: dict[str, str]) -> str:
    ins = row.get("pdbx_PDB_ins_code", "?")
    ins = "blank" if ins in ("?", ".", "") else ins
    return f"{row['auth_asym_id']}:{row['auth_comp_id']}:{row['auth_seq_id']}:{row['label_atom_id']}:{ins}"


def parse_cif_water_rows(path: Path) -> list[dict[str, Any]]:
    waters = []
    for row in parse_mmcif_atom_site(path):
        if row.get("pdbx_PDB_model_num") != "1":
            continue
        if row.get("auth_comp_id") != "HOH" or row.get("label_atom_id") != "O":
            continue
        if row.get("auth_asym_id") not in ("A", "D"):
            continue
        waters.append({
            "id": water_id(row),
            "chain": row["auth_asym_id"],
            "resseq": int(row["auth_seq_id"]),
            "occupancy": float(row["occupancy"]),
            "x": float(row["Cartn_x"]),
            "y": float(row["Cartn_y"]),
            "z": float(row["Cartn_z"]),
        })
    return waters


def build_ligand_audit(repo: Path, policy: dict[str, Any]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for target in TARGET_ORDER:
        ref_rel = pinned(policy, f"analysis/bace-pair-readiness-run-2026-12-15/reference-poses/{target}_66F.sdf")
        h_rel = pinned(policy, f"analysis/bace-verubecestat-redocking-run-2026-12-15/prepared_ligand/{target}_66F_native_with_H.sdf")
        pdbqt_rel = pinned(policy, f"analysis/bace-verubecestat-redocking-run-2026-12-15/prepared_ligand/{target}_66F_native.pdbqt")
        ref = parse_sdf(repo / ref_rel)
        explicit_h = parse_sdf(repo / h_rel)
        lig = parse_ligand_pdbqt(repo / pdbqt_rel)
        if ref["atom_count"] != 28 or explicit_h["atom_count"] != 45 or len(lig["atoms"]) != 31:
            raise ValueError(f"{target}: unexpected ligand atom counts")
        if sum(1 for atom in explicit_h["atoms"] if atom["element"] == "H") != 17:
            raise ValueError(f"{target}: explicit-H SDF must contain exactly 17 hydrogens and 28 heavy atoms")
        if len(set(lig["serial_to_sdf"].values())) != 31:
            raise ValueError(f"{target}: INDEX MAP must cover 31 distinct reference/SDF-H atoms")
        if set(range(1, 29)) - set(lig["serial_to_sdf"].values()):
            raise ValueError(f"{target}: INDEX MAP does not cover all 28 reference heavy atoms")
        heavy_delta = 0.0
        for index in range(1, 29):
            serial = lig["sdf_to_serial"].get(index)
            if serial is None:
                raise ValueError(f"{target}: no PDBQT serial for reference SDF index {index}")
            pdbqt_atom = next(atom for atom in lig["atoms"] if atom["serial"] == serial)
            heavy_delta = max(heavy_delta, distance(coords(ref["atoms"][index - 1]), coords(pdbqt_atom)))
            heavy_delta = max(heavy_delta, distance(coords(ref["atoms"][index - 1]), coords(explicit_h["atoms"][index - 1])))
        if heavy_delta > 1e-9:
            raise ValueError(f"{target}: heavy-atom coordinate identity drift {heavy_delta}")
        by_serial = {atom["serial"]: atom for atom in lig["atoms"]}
        net_charge = round(sum(atom["charge"] for atom in lig["atoms"]), 6)
        if abs(net_charge) > 1e-6:
            raise ValueError(f"{target}: net ligand charge {net_charge} is not zero")

        def describe(atom_index: int, label: str) -> tuple[dict[str, Any], set[int]]:
            if ref["atoms"][atom_index - 1]["element"] != "N":
                raise ValueError(f"{target}: {label} is not nitrogen")
            serial = lig["sdf_to_serial"].get(atom_index)
            if serial is None:
                raise ValueError(f"{target}: {label} missing from PDBQT INDEX MAP")
            pdbqt_atom = by_serial[serial]
            attached_sdf = sdf_attached_hydrogens(explicit_h, atom_index)
            attached_serials = []
            for sdf_index in attached_sdf:
                h_serial = lig["sdf_to_serial"].get(sdf_index)
                if h_serial is None:
                    raise ValueError(f"{target}: attached H SDF {sdf_index} missing from INDEX MAP")
                if not by_serial[h_serial]["ad_type"].upper().startswith("H"):
                    raise ValueError(f"{target}: attached H serial {h_serial} has non-H type")
                attached_serials.append(h_serial)
            attached_serials.sort()
            record = {
                "heavy_reference_sdf_index": atom_index,
                "explicit_h_sdf_index": atom_index,
                "pdbqt_serial": serial,
                "pdbqt_type": pdbqt_atom["ad_type"],
                "charge": round(pdbqt_atom["charge"], 6),
                "explicit_h_attached_hydrogen_count": len(attached_sdf),
                "pdbqt_polar_hydrogen_count": len(attached_serials),
                "pdbqt_hydrogen_serials": attached_serials,
                "pdbqt_hydrogen_types": [by_serial[s]["ad_type"] for s in attached_serials],
                "pdbqt_hydrogen_charges": [round(by_serial[s]["charge"], 6) for s in attached_serials],
            }
            return record, set(attached_serials)

        n8, n8_h = describe(8, "N8")
        n9, n9_h = describe(9, "N9")
        polar_h_serials = sorted(
            atom["serial"] for atom in lig["atoms"] if atom["ad_type"].upper().startswith("HD")
        )
        extra_h = sorted(set(polar_h_serials) - n8_h - n9_h)
        if len(extra_h) != 1:
            raise ValueError(f"{target}: expected one non-N8/N9 polar hydrogen, got {extra_h}")
        extra_serial = extra_h[0]
        extra_atom = by_serial[extra_serial]
        extra_sdf = lig["serial_to_sdf"][extra_serial]
        parent_sdf = sdf_bonded_parent(explicit_h, extra_sdf)
        if explicit_h["atoms"][extra_sdf - 1]["element"] != "H":
            raise ValueError(f"{target}: third polar PDBQT H does not map to explicit SDF H")
        if parent_sdf > 28:
            raise ValueError(f"{target}: third polar hydrogen parent is not in the heavy reference prefix")
        third_h = {
            "pdbqt_serial": extra_serial,
            "pdbqt_type": extra_atom["ad_type"],
            "charge": round(extra_atom["charge"], 6),
            "explicit_h_sdf_index": extra_sdf,
            "explicit_h_parent_sdf_index": parent_sdf,
            "parent_heavy_reference_sdf_index": parent_sdf,
        }
        expected = policy["hypotheses"]["ligand"][target]
        for label, actual in (("N8", n8), ("N9", n9)):
            expected_atom = expected[label]
            for key in (
                "heavy_reference_sdf_index", "explicit_h_sdf_index", "pdbqt_serial", "pdbqt_type",
                "explicit_h_attached_hydrogen_count", "pdbqt_polar_hydrogen_count",
                "pdbqt_hydrogen_serials", "pdbqt_hydrogen_types",
            ):
                if actual[key] != expected_atom[key]:
                    raise ValueError(f"{target} {label} {key} drift: {actual[key]} != {expected_atom[key]}")
            if abs(actual["charge"] - expected_atom["charge"]) > 1e-9:
                raise ValueError(f"{target} {label} charge drift")
            if len(actual["pdbqt_hydrogen_charges"]) != len(expected_atom["pdbqt_hydrogen_charges"]):
                raise ValueError(f"{target} {label} hydrogen charge count drift")
            for got, want in zip(actual["pdbqt_hydrogen_charges"], expected_atom["pdbqt_hydrogen_charges"]):
                if abs(got - want) > 1e-9:
                    raise ValueError(f"{target} {label} hydrogen charge drift")
        if abs(net_charge - expected["net_charge"]) > 1e-9:
            raise ValueError(f"{target}: net charge hypothesis drift")
        out[target] = {
            "reference_sdf": {"path": ref_rel, "heavy_atom_count": 28},
            "explicit_h_sdf": {
                "path": h_rel,
                "total_atom_count": 45,
                "heavy_reference_atom_count": 28,
                "hydrogen_count": 17,
            },
            "native_ligand_pdbqt": {"path": pdbqt_rel, "atom_count": 31, "polar_hydrogen_atom_count": 3},
            "pdbqt_serial_to_heavy_reference_sdf_index": {
                str(serial): sdf_index
                for serial, sdf_index in sorted(lig["serial_to_sdf"].items())
                if sdf_index <= 28
            },
            "pdbqt_serial_to_explicit_h_sdf_index": {
                str(serial): sdf_index
                for serial, sdf_index in sorted(lig["serial_to_sdf"].items())
            },
            "explicit_h_heavy_prefix_matches_reference_atom_order": True,
            "heavy_atom_identity_max_abs_delta_angstrom": round(heavy_delta, 6),
            "net_charge": net_charge,
            "N8": n8,
            "N9": n9,
            "third_polar_hydrogen": third_h,
        }
    return out


def build_water_audit(repo: Path, policy: dict[str, Any], ligands: dict[str, Any]) -> dict[str, Any]:
    water_policy_rel = pinned(policy, "analysis/bace-receptor-state-policy-run-2026-12-16/water_policy.json")
    water_policy = strict_json_load(repo / water_policy_rel)
    out: dict[str, Any] = {}
    for target in TARGET_ORDER:
        cif_rel = pinned(policy, f"analysis/bace-pair-readiness-run-2026-12-15/raw/structures/{target}.cif")
        ref = parse_sdf(repo / pinned(policy, f"analysis/bace-pair-readiness-run-2026-12-15/reference-poses/{target}_66F.sdf"))
        rows = parse_cif_water_rows(repo / cif_rel)
        chain_a = [row for row in rows if row["chain"] == "A"]
        chain_d = [row for row in rows if row["chain"] == "D"]
        full = [row for row in chain_a if row["occupancy"] == 1.0]
        partial = [row for row in chain_a if 0.0 < row["occupancy"] < 1.0]
        zero = [row for row in chain_a if row["occupancy"] == 0.0]
        heavy_coords = [coords(atom) for atom in ref["atoms"]]
        within_cutoff = []
        for row in full:
            minimum = min(distance(coords(row), ligand_atom) for ligand_atom in heavy_coords)
            if minimum <= 5.0:
                within_cutoff.append(row)
        within_cutoff.sort(key=lambda row: row["resseq"])
        variant = water_policy["targets"][target]["variants"]["full_occupancy_water_displacement_sensitivity"]
        policy_ids = sorted(variant["displaced_water_ids"], key=lambda item: int(item.split(":")[2]))
        hypothesis_ids = policy["hypotheses"]["waters"][target]["expected_ids"]
        computed_ids = [row["id"] for row in within_cutoff]
        if computed_ids != policy_ids or computed_ids != hypothesis_ids:
            raise ValueError(f"{target}: raw-CIF water recognition does not reproduce policy/hypothesis IDs")
        if sorted(row["id"] for row in partial) != sorted(variant["excluded_partial_occupancy_water_ids"]):
            raise ValueError(f"{target}: partial-occupancy water exclusions drift")
        summary = water_policy["targets"][target]["summary"]
        if len(chain_a) != summary["chain_A_positive_water_count"]:
            raise ValueError(f"{target}: chain A water count drift")
        if len(full) != summary["full_occupancy_count"] or len(partial) != summary["partial_occupancy_count"]:
            raise ValueError(f"{target}: occupancy counts drift")
        if len(zero) != summary["zero_occupancy_count"]:
            raise ValueError(f"{target}: zero occupancy count drift")
        if summary["displacement_cutoff_angstrom"] != 5.0:
            raise ValueError(f"{target}: water displacement cutoff drift")
        out[target] = {
            "raw_cif": cif_rel,
            "water_policy": water_policy_rel,
            "model": 1,
            "auth_chain_selected": "A",
            "auth_comp_id": "HOH",
            "auth_atom_id": "O",
            "selection_rule": "raw model-1 auth-chain-A HOH O with occupancy == 1.0 and minimum O-ligand heavy-atom distance <= 5.0 A in the deposited frame",
            "displacement_cutoff_angstrom": 5.0,
            "chain_a_water_oxygen_rows": len(chain_a),
            "full_occupancy_count": len(full),
            "partial_occupancy_excluded_count": len(partial),
            "zero_occupancy_count": len(zero),
            "chain_d_water_oxygen_rows_excluded": len(chain_d),
            "selected_water_count": len(within_cutoff),
            "selected_waters": [
                {
                    "water_id": row["id"],
                    "resseq": row["resseq"],
                    "occupancy": row["occupancy"],
                }
                for row in within_cutoff
            ],
            "raw_cif_selection_matches_water_policy": True,
        }
    return out

def ligand_atom_label(sdf_index: int) -> str:
    if sdf_index == 8:
        return "N8"
    if sdf_index == 9:
        return "N9"
    return f"heavySDF:{sdf_index}"


def nearest_ligand(point: tuple[float, float, float], ligand: dict[str, Any], decimals: int) -> dict[str, Any]:
    best_distance = None
    best_atom = None
    for atom in ligand["atoms"]:
        candidate = distance(point, coords(atom))
        if best_distance is None or (candidate, atom["sdf_index"]) < (best_distance, best_atom["sdf_index"]):
            best_distance = candidate
            best_atom = atom
    assert best_distance is not None and best_atom is not None
    return {
        "distance_angstrom": round(best_distance, decimals),
        "ligand_atom": ligand_atom_label(best_atom["sdf_index"]),
        "ligand_heavy_reference_sdf_index": best_atom["sdf_index"],
        "ligand_element": best_atom["element"],
    }


def parse_pdb_atoms(path: Path) -> list[dict[str, Any]]:
    atoms = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")) or len(line) < 54:
            continue
        name = line[12:16].strip()
        resname = line[17:20].strip()
        chain = line[21:22].strip()
        resseq = int(line[22:26])
        element = line[76:78].strip().upper() if len(line) >= 78 else ""
        if not element:
            element = re.sub(r"[^A-Za-z]", "", name)[:1].upper()
        occupancy = float(line[54:60]) if len(line) >= 60 and line[54:60].strip() else None
        atoms.append({
            "name": name, "resname": resname, "chain": chain, "resseq": resseq,
            "element": element, "x": float(line[30:38]), "y": float(line[38:46]),
            "z": float(line[46:54]), "occupancy": occupancy,
            "key": (chain, resseq, resname, name),
        })
    return atoms


def parse_pdbqt_receptor(path: Path) -> list[dict[str, Any]]:
    atoms = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.startswith("ATOM"):
            continue
        tokens = line.split()
        if len(tokens) < 12:
            continue
        atoms.append({
            "serial": int(tokens[1]), "name": tokens[2], "resname": tokens[3],
            "chain": tokens[4], "resseq": int(tokens[5]),
            "x": float(tokens[6]), "y": float(tokens[7]), "z": float(tokens[8]),
            "occupancy": tokens[9], "charge": float(tokens[11]), "charge_token": tokens[11],
            "ad_type": tokens[12],
            "key": (tokens[4], int(tokens[5]), tokens[3], tokens[2]),
        })
    return atoms


def index_atoms(atoms: list[dict[str, Any]], label: str) -> dict[tuple[str, int, str, str], dict[str, Any]]:
    out = {}
    for atom in atoms:
        if atom["key"] in out:
            raise ValueError(f"{label}: duplicate atom identity {atom['key']}")
        out[atom["key"]] = atom
    return out


def state_prefix(state: str) -> str:
    directory = "smoke" if state == "AA" else state
    return f"analysis/bace-wave28-four-state-control-run-2026-12-25/native_controls/{directory}/7D5B_{state}"


def build_receptor_contact_audit(repo: Path, policy: dict[str, Any], ligands: dict[str, Any]) -> dict[str, Any]:
    ref = parse_sdf(repo / pinned(policy, "analysis/bace-pair-readiness-run-2026-12-15/reference-poses/7D5B_66F.sdf"))
    pairs = policy["hypotheses"]["preparation"]["required_catalytic_contact_pairs"]
    required_receptors = policy["hypotheses"]["preparation"]["unique_required_catalytic_contact_receptors"]
    states_out: dict[str, Any] = {}
    for state in STATES:
        prefix = state_prefix(state)
        pdbqt_rel = pinned(policy, f"{prefix}.pdbqt")
        pdb_rel = pinned(policy, f"{prefix}_hydrogenated.pdb")
        selected_rel = pinned(policy, f"{prefix}_selected_input.pdb")
        origin_rel = pinned(policy, f"{prefix}_atom_origin_ledger.json")
        rebuilt_rel = pinned(policy, f"{prefix}_rebuilt_atoms_ledger.json")
        pdbqt_atoms = parse_pdbqt_receptor(repo / pdbqt_rel)
        pdb_atoms = parse_pdb_atoms(repo / pdb_rel)
        selected_atoms = parse_pdb_atoms(repo / selected_rel)
        pdbqt_by_key = index_atoms(pdbqt_atoms, f"{state} PDBQT")
        pdb_by_key = index_atoms(pdb_atoms, f"{state} hydrogenated PDB")
        selected_by_key = index_atoms(selected_atoms, f"{state} selected PDB")
        origin = strict_json_load(repo / origin_rel)
        rebuilt = strict_json_load(repo / rebuilt_rel)
        origin_lookup = {
            (atom["resseq"], atom["resname"], atom["atom"]): atom for atom in origin["atoms"]
        }
        moved_ids = {
            f"{atom['resname']}:{atom['resseq']}:{atom['atom']}"
            for atom in rebuilt["pdb2pqr_moved_retained_heavy_atoms"]
        }
        rebuilt_ids = {
            f"{atom['resname']}:{atom['resseq']}:{atom['atom']}"
            for atom in rebuilt["pdb2pqr_rebuilt_missing_heavy_atoms"]
        }
        oxt_ids = set(rebuilt["pdb2pqr_added_oxt"])
        contact_atoms = []
        for receptor in required_receptors:
            resname, resseq_text, atom_name = receptor.split(":")
            resseq = int(resseq_text)
            key = ("A", resseq, resname, atom_name)
            if key not in pdbqt_by_key or key not in pdb_by_key or key not in selected_by_key:
                raise ValueError(f"{state}: missing required receptor atom {receptor}")
            pdbqt_atom = pdbqt_by_key[key]
            pdb_atom = pdb_by_key[key]
            selected_atom = selected_by_key[key]
            expected_charge = -0.548 if atom_name == "OD1" else -0.549
            if pdbqt_atom["ad_type"] != "OA" or abs(pdbqt_atom["charge"] - expected_charge) > 1e-9:
                raise ValueError(f"{state}: {receptor} type/charge drift")
            if pdbqt_atom["occupancy"] != "1.00":
                raise ValueError(f"{state}: {receptor} PDBQT occupancy drift")
            h_distances = [
                distance(coords(pdb_atom), coords(h_atom))
                for h_atom in pdb_atoms if h_atom["element"] == "H"
            ]
            attached_h = sum(1 for value in h_distances if value <= 1.3)
            if attached_h != 0:
                raise ValueError(f"{state}: {receptor} unexpectedly has attached hydrogens")
            delta_sh = distance(coords(selected_atom), coords(pdb_atom))
            delta_hp = distance(coords(pdb_atom), coords(pdbqt_atom))
            if delta_sh > 1e-9 or delta_hp > 1e-9:
                raise ValueError(f"{state}: {receptor} coordinate preservation drift")
            origin_atom = origin_lookup.get((resseq, resname, atom_name))
            if origin_atom is None or origin_atom["origin"] != "deposited_selected_retained":
                raise ValueError(f"{state}: {receptor} origin is not deposited_selected_retained")
            if float(origin_atom["displacement_angstrom"]) > 1e-9:
                raise ValueError(f"{state}: {receptor} origin displacement drift")
            if receptor in moved_ids or receptor in rebuilt_ids or receptor in oxt_ids:
                raise ValueError(f"{state}: {receptor} appears in rebuilt/moved/OXT ledgers")
            contact_atoms.append({
                "receptor": receptor,
                "pdbqt_ad_type": pdbqt_atom["ad_type"],
                "pdbqt_charge": round(pdbqt_atom["charge"], 6),
                "pdbqt_occupancy": pdbqt_atom["occupancy"],
                "attached_hydrogen_count": attached_h,
                "minimum_hydrogen_distance_angstrom": round(min(h_distances), 4),
                "preparation_origin": origin_atom["origin"],
                "selected_to_hydrogenated_delta_angstrom": round(delta_sh, 6),
                "hydrogenated_to_pdbqt_delta_angstrom": round(delta_hp, 6),
            })
        ligand_by_label = {"N8": ref["atoms"][7], "N9": ref["atoms"][8]}
        contact_records = []
        for pair in pairs:
            ligand_label = pair["ligand_atom"]
            receptor = pair["receptor"]
            resname, resseq_text, atom_name = receptor.split(":")
            receptor_atom = pdbqt_by_key[("A", int(resseq_text), resname, atom_name)]
            contact_records.append({
                "ligand_atom": ligand_label,
                "receptor": receptor,
                "distance_angstrom": round(distance(coords(ligand_by_label[ligand_label]), coords(receptor_atom)), 4),
            })
        states_out[state] = {
            "receptor_pdbqt": {"path": pdbqt_rel, "atom_count": len(pdbqt_atoms), "heavy_atom_count": sum(1 for a in pdbqt_atoms if not a["ad_type"].upper().startswith("H"))},
            "receptor_hydrogenated_pdb": {"path": pdb_rel, "atom_count": len(pdb_atoms)},
            "receptor_selected_input_pdb": {"path": selected_rel, "heavy_atom_count": len(selected_atoms)},
            "contact_atoms": contact_atoms,
            "catalytic_contact_distances": contact_records,
            "required_contact_pair_count": len(contact_records),
            "required_contact_receptor_count": len(contact_atoms),
        }
    return {
        "target": "7D5B",
        "states": states_out,
        "required_pair_count": 6,
        "unique_required_receptor_count": 4,
        "required_wording": REQUIRED_WORDING,
        "distance_contacts_are_not_hbond_validation": True,
        "donor_acceptor_or_hbond_validation_performed": False,
        "existing_2A_rmsd_plus_six_4A_contact_gate": "unchanged; not relaxed and not used as H-bond validation",
        "contact_gate_relaxed": False,
    }


def atom_identity(key: tuple[str, int, str, str]) -> str:
    chain, resseq, resname, atom = key
    return f"{chain}:{resname}:{resseq}:{atom}" if chain != "A" else f"{resname}:{resseq}:{atom}"


def derive_preparation_from_raw(selected_atoms: list[dict[str, Any]], pdb_atoms: list[dict[str, Any]], pdbqt_atoms: list[dict[str, Any]], state: str) -> dict[str, Any]:
    selected_heavy = {atom["key"]: atom for atom in selected_atoms if atom["element"] != "H"}
    hyd_heavy = {atom["key"]: atom for atom in pdb_atoms if atom["element"] != "H"}
    hyd_h = [atom for atom in pdb_atoms if atom["element"] == "H"]
    pdbqt_heavy = {atom["key"]: atom for atom in pdbqt_atoms if not atom["ad_type"].upper().startswith("H")}
    pdbqt_h = [atom for atom in pdbqt_atoms if atom["ad_type"].upper().startswith("H")]
    if len(selected_heavy) != len(selected_atoms) or any(atom["element"] == "H" for atom in selected_atoms):
        raise ValueError(f"{state}: selected_input.pdb is not heavy-atom only")
    if set(selected_heavy) - set(hyd_heavy):
        raise ValueError(f"{state}: selected heavy atom keys are absent from hydrogenated PDB")
    if set(hyd_heavy) != set(pdbqt_heavy):
        raise ValueError(f"{state}: PDBQT heavy atom identity set differs from hydrogenated PDB")
    added_keys = set(hyd_heavy) - set(selected_heavy)
    oxt_keys = sorted(key for key in added_keys if key[3] == "OXT")
    if len(oxt_keys) != 1:
        raise ValueError(f"{state}: raw atom-key derivation found {len(oxt_keys)} OXT atoms, expected 1")
    oxt_key = oxt_keys[0]
    rebuilt_keys = sorted(key for key in added_keys if key != oxt_key)
    retained_keys = []
    moved_keys = []
    for key in sorted(selected_heavy):
        displacement = distance(coords(selected_heavy[key]), coords(hyd_heavy[key]))
        if displacement > 0.001:
            moved_keys.append(key)
        else:
            retained_keys.append(key)
    if len(added_keys) != len(rebuilt_keys) + len(oxt_keys):
        raise ValueError(f"{state}: added-heavy arithmetic drift")
    if len(retained_keys) + len(moved_keys) != len(selected_heavy):
        raise ValueError(f"{state}: retained/moved arithmetic drift")
    return {
        "selected_heavy": len(selected_heavy),
        "hydrogenated_heavy": len(hyd_heavy),
        "hydrogenated_hydrogen": len(hyd_h),
        "pdbqt_atom": len(pdbqt_atoms),
        "pdbqt_heavy": len(pdbqt_heavy),
        "pdbqt_polar_hydrogen": len(pdbqt_h),
        "retained_heavy": len(retained_keys),
        "moved_heavy_gt_0.001A": len(moved_keys),
        "added_heavy": len(added_keys),
        "rebuilt_heavy_excluding_oxt": len(rebuilt_keys),
        "added_oxt": len(oxt_keys),
        "oxt_key": oxt_key,
        "oxt_identity": atom_identity(oxt_key),
        "rebuilt_keys": rebuilt_keys,
        "moved_keys": moved_keys,
        "pdbqt_heavy_by_key": pdbqt_heavy,
        "hyd_heavy_by_key": hyd_heavy,
    }


def build_preparation_audit(repo: Path, policy: dict[str, Any], ligands: dict[str, Any]) -> dict[str, Any]:
    ref = parse_sdf(repo / pinned(policy, "analysis/bace-pair-readiness-run-2026-12-15/reference-poses/7D5B_66F.sdf"))
    expected_counts = policy["hypotheses"]["preparation"]["counts"]
    expected_prediction = policy["hypotheses"]["preparation"]["attribution_prediction"]
    states_out: dict[str, Any] = {}
    for state in STATES:
        prefix = state_prefix(state)
        atom_rel = pinned(policy, f"{prefix}_atom_origin_ledger.json")
        rebuilt_rel = pinned(policy, f"{prefix}_rebuilt_atoms_ledger.json")
        occupancy_rel = pinned(policy, f"{prefix}_occupancy_ledger.json")
        pdbqt_rel = pinned(policy, f"{prefix}.pdbqt")
        pdb_rel = pinned(policy, f"{prefix}_hydrogenated.pdb")
        selected_rel = pinned(policy, f"{prefix}_selected_input.pdb")
        origin = strict_json_load(repo / atom_rel)
        rebuilt = strict_json_load(repo / rebuilt_rel)
        occupancy = strict_json_load(repo / occupancy_rel)
        pdb_atoms = parse_pdb_atoms(repo / pdb_rel)
        pdbqt_atoms = parse_pdbqt_receptor(repo / pdbqt_rel)
        selected_atoms = parse_pdb_atoms(repo / selected_rel)
        pdb_by_key = index_atoms(pdb_atoms, f"{state} hydrogenated PDB")
        pdbqt_by_key = index_atoms(pdbqt_atoms, f"{state} PDBQT")
        raw = derive_preparation_from_raw(selected_atoms, pdb_atoms, pdbqt_atoms, state)
        expected_origin_counts = {
            "deposited_selected_retained": raw["retained_heavy"],
            "deposited_selected_moved": raw["moved_heavy_gt_0.001A"],
            "pdb2pqr_added_oxt": raw["added_oxt"],
            "pdb2pqr_rebuilt_missing_heavy": raw["rebuilt_heavy_excluding_oxt"],
            "pdb2pqr_added_hydrogen": raw["hydrogenated_hydrogen"],
        }
        if origin["origin_counts"] != expected_origin_counts:
            raise ValueError(f"{state}: origin ledger counts differ from raw atom-key derivation")
        origin_summary = {}
        for atom in origin["atoms"]:
            origin_summary[atom["origin"]] = origin_summary.get(atom["origin"], 0) + 1
        if origin_summary != origin["origin_counts"] or len(origin["atoms"]) != sum(origin_summary.values()):
            raise ValueError(f"{state}: origin ledger atom counts do not sum")
        if (
            origin["selected_input_heavy_atom_count"] != raw["selected_heavy"]
            or origin["hydrogenated_heavy_atom_count"] != raw["hydrogenated_heavy"]
            or origin["receptor_pdbqt_heavy_atom_count"] != raw["pdbqt_heavy"]
            or origin["receptor_pdbqt_atom_count"] != raw["pdbqt_atom"]
            or origin["pdb2pqr_hydrogen_count"] != raw["hydrogenated_hydrogen"]
        ):
            raise ValueError(f"{state}: atom-origin ledger count headers differ from raw derivation")
        if (
            rebuilt["pdb2pqr_rebuilt_missing_heavy_atom_count_excluding_oxt"] != raw["rebuilt_heavy_excluding_oxt"]
            or rebuilt["pdb2pqr_moved_retained_heavy_atom_count_gt_0.001A"] != raw["moved_heavy_gt_0.001A"]
            or rebuilt["pdb2pqr_added_oxt_count"] != raw["added_oxt"]
            or rebuilt["pdb2pqr_hydrogen_count"] != raw["hydrogenated_hydrogen"]
            or len(rebuilt["pdb2pqr_rebuilt_missing_heavy_atoms"]) != raw["rebuilt_heavy_excluding_oxt"]
            or len(rebuilt["pdb2pqr_moved_retained_heavy_atoms"]) != raw["moved_heavy_gt_0.001A"]
            or len(rebuilt["pdb2pqr_added_oxt"]) != raw["added_oxt"]
        ):
            raise ValueError(f"{state}: rebuilt-atoms ledger counts differ from raw derivation")
        ledger_moved_ids = {
            f"{atom['resname']}:{atom['resseq']}:{atom['atom']}"
            for atom in rebuilt["pdb2pqr_moved_retained_heavy_atoms"]
        }
        ledger_rebuilt_ids = {
            f"{atom['resname']}:{atom['resseq']}:{atom['atom']}"
            for atom in rebuilt["pdb2pqr_rebuilt_missing_heavy_atoms"]
        }
        raw_moved_ids = {atom_identity(key) for key in raw["moved_keys"]}
        raw_rebuilt_ids = {atom_identity(key) for key in raw["rebuilt_keys"]}
        if ledger_moved_ids != raw_moved_ids:
            raise ValueError(f"{state}: ledger moved identities differ from raw derivation")
        if ledger_rebuilt_ids != raw_rebuilt_ids:
            raise ValueError(f"{state}: ledger rebuilt identities differ from raw derivation")
        if rebuilt["pdb2pqr_added_oxt"] != [raw["oxt_identity"]]:
            raise ValueError(f"{state}: ledger OXT identity differs from raw derivation")
        counts = {
            "added_hydrogen": raw["hydrogenated_hydrogen"],
            "added_oxt": raw["added_oxt"],
            "added_oxt_identity": raw["oxt_identity"],
            "moved_retained_heavy_gt_0.001A": raw["moved_heavy_gt_0.001A"],
            "rebuilt_missing_heavy_excluding_oxt": raw["rebuilt_heavy_excluding_oxt"],
            "receptor_heavy": raw["pdbqt_heavy"],
            "receptor_pdbqt_atom_count": raw["pdbqt_atom"],
            "retained_heavy": raw["retained_heavy"],
            "selected_heavy": raw["selected_heavy"],
        }
        reconciliation = {
            "retained_plus_moved": counts["retained_heavy"] + counts["moved_retained_heavy_gt_0.001A"],
            "retained_plus_moved_plus_rebuilt_plus_oxt": counts["retained_heavy"] + counts["moved_retained_heavy_gt_0.001A"] + counts["rebuilt_missing_heavy_excluding_oxt"] + counts["added_oxt"],
        }
        if counts != expected_counts:
            raise ValueError(f"{state}: preparation counts differ from policy")
        if reconciliation != policy["hypotheses"]["preparation"]["reconciliation"]:
            raise ValueError(f"{state}: preparation reconciliation differs from policy")
        pdb_heavy = [atom for atom in pdb_atoms if atom["element"] != "H"]
        pdb_h = [atom for atom in pdb_atoms if atom["element"] == "H"]
        pdbqt_heavy = [atom for atom in pdbqt_atoms if not atom["ad_type"].upper().startswith("H")]
        selected_heavy = [atom for atom in selected_atoms if atom["element"] != "H"]
        if len(pdb_heavy) != 2860 or len(pdbqt_heavy) != 2860 or len(pdbqt_atoms) != 3453:
            raise ValueError(f"{state}: parsed receptor heavy/total count drift")
        if len(selected_heavy) != 2804 or len(selected_atoms) != 2804:
            raise ValueError(f"{state}: parsed selected-input heavy count drift")
        if len(pdb_h) != 2784:
            raise ValueError(f"{state}: parsed hydrogenated PDB hydrogen count drift")
        if occupancy["occupancy_promotion"] is not False or occupancy["occupancy_rewritten_by_preparation"] is not True:
            raise ValueError(f"{state}: occupancy disclosure drift")
        if occupancy["receptor_pdbqt_unique_occupancies"] != ["1.00"]:
            raise ValueError(f"{state}: receptor PDBQT occupancy drift")

        rebuilt_records = []
        for key in raw["rebuilt_keys"]:
            identity = atom_identity(key)
            atom = raw["hyd_heavy_by_key"][key]
            nearest = nearest_ligand(coords(atom), ref, 4)
            rebuilt_records.append({"atom": identity, **nearest})
        ledger_moved_by_id = {
            f"{record['resname']}:{record['resseq']}:{record['atom']}": record
            for record in rebuilt["pdb2pqr_moved_retained_heavy_atoms"]
        }
        moved_records = []
        for key in raw["moved_keys"]:
            identity = atom_identity(key)
            atom = raw["hyd_heavy_by_key"][key]
            ledger_xyz = tuple(float(v) for v in ledger_moved_by_id[identity]["pdb2pqr_xyz"])
            if distance(ledger_xyz, coords(atom)) > 1e-3:
                raise ValueError(f"{state}: moved atom {identity} hydrogenated coordinates differ from ledger")
            nearest = nearest_ligand(coords(atom), ref, 4)
            moved_records.append({"atom": identity, **nearest})
        oxt_identity = raw["oxt_identity"]
        oxt_atom = raw["hyd_heavy_by_key"][raw["oxt_key"]]
        oxt_record = {"atom": oxt_identity, **nearest_ligand(coords(oxt_atom), ref, 4)}
        rebuilt_records.sort(key=lambda item: item["atom"])
        moved_records.sort(key=lambda item: item["atom"])
        within_8 = sorted(
            [item for item in rebuilt_records if item["distance_angstrom"] <= 8.0],
            key=lambda item: (item["distance_angstrom"], item["atom"]),
        )
        within_45 = sorted(
            [item for item in rebuilt_records if item["distance_angstrom"] <= 4.5],
            key=lambda item: (item["distance_angstrom"], item["atom"]),
        )
        closest_moved = min(moved_records, key=lambda item: (item["distance_angstrom"], item["atom"]))
        rebuilt_names_8 = [item["atom"] for item in within_8]
        rebuilt_names_45 = [item["atom"] for item in within_45]
        if rebuilt_names_8 != expected_prediction["rebuilt_within_8A"]:
            raise ValueError(f"{state}: rebuilt <=8A attribution drift: {rebuilt_names_8}")
        if rebuilt_names_45 != expected_prediction["rebuilt_within_4.5A"]:
            raise ValueError(f"{state}: rebuilt <=4.5A attribution drift: {rebuilt_names_45}")
        for atom_name, wanted in (("LEU:126:CD1", expected_prediction["LEU:126:CD1"]), ("LEU:126:CD2", expected_prediction["LEU:126:CD2"])):
            actual = next(item["distance_angstrom"] for item in within_8 if item["atom"] == atom_name)
            if round(actual, 4) != round(wanted, 4):
                raise ValueError(f"{state}: {atom_name} attribution drift: {actual} != {wanted}")
        if closest_moved["atom"] != expected_prediction["closest_moved_atom"]:
            raise ValueError(f"{state}: closest moved atom drift")
        if round(closest_moved["distance_angstrom"], 4) != round(expected_prediction["closest_moved_distance_angstrom"], 4):
            raise ValueError(f"{state}: closest moved distance drift")
        if oxt_record["atom"] != expected_prediction["OXT_atom"]:
            raise ValueError(f"{state}: OXT identity drift")
        if round(oxt_record["distance_angstrom"], 4) != round(expected_prediction["OXT_distance_angstrom"], 4):
            raise ValueError(f"{state}: OXT distance drift")
        states_out[state] = {
            "ledgers": {
                "atom_origin": atom_rel,
                "rebuilt_atoms": rebuilt_rel,
                "occupancy": occupancy_rel,
            },
            "counts": counts,
            "reconciliation": reconciliation,
            "raw_derivation": {
                "method": "atom-keyed coordinate comparison of selected_input.pdb, hydrogenated.pdb and receptor .pdbqt",
                "moved_threshold_angstrom": 0.001,
                "selected_heavy": raw["selected_heavy"],
                "hydrogenated_heavy": raw["hydrogenated_heavy"],
                "hydrogenated_hydrogen": raw["hydrogenated_hydrogen"],
                "pdbqt_atom": raw["pdbqt_atom"],
                "pdbqt_heavy": raw["pdbqt_heavy"],
                "pdbqt_polar_hydrogen": raw["pdbqt_polar_hydrogen"],
                "retained_heavy": raw["retained_heavy"],
                "moved_heavy_gt_0.001A": raw["moved_heavy_gt_0.001A"],
                "added_heavy": raw["added_heavy"],
                "rebuilt_heavy_excluding_oxt": raw["rebuilt_heavy_excluding_oxt"],
                "added_oxt": raw["added_oxt"],
                "oxt_identity": raw["oxt_identity"],
                "selected_keys_all_present_in_hydrogenated": True,
                "pdbqt_heavy_identity_set_matches_hydrogenated": True,
                "moved_identity_set_matches_ledger": True,
                "rebuilt_identity_set_matches_ledger": True,
                "oxt_identity_matches_ledger": True,
                "ledger_counts_match_raw_derivation": True,
            },
            "occupancy_disclosure": {
                "occupancy_promotion": False,
                "occupancy_rewritten_by_preparation": True,
                "selected_input_unique_occupancies": occupancy["selected_input_unique_occupancies"],
                "receptor_pdbqt_unique_occupancies": occupancy["receptor_pdbqt_unique_occupancies"],
            },
            "rebuilt_attribution": rebuilt_records,
            "rebuilt_within_8A": rebuilt_names_8,
            "rebuilt_within_4.5A": rebuilt_names_45,
            "moved_attribution": moved_records,
            "closest_moved": closest_moved,
            "oxt": oxt_record,
            "attribution_prediction_matched": True,
        }
    first = states_out["AA"]
    identical = all(
        other["rebuilt_attribution"] == first["rebuilt_attribution"]
        and other["moved_attribution"] == first["moved_attribution"]
        and other["oxt"] == first["oxt"]
        for other in states_out.values()
    )
    if not identical:
        raise ValueError("preparation attribution distances differ across states")
    return {
        "target": "7D5B_66F",
        "states": states_out,
        "all_four_states_prediction_matched": True,
        "all_four_states_identical_attribution_distances": True,
        "attribution_decimals": 4,
        "attribution_only_not_gate": True,
        "attribution_distances_are_gate": False,
        "bace1_per_atom_repair_claim": False,
        "distance_contacts_are_not_hbond_validation": True,
        "required_wording": REQUIRED_WORDING,
    }


def build_gap_and_blocker_audit(repo: Path, policy: dict[str, Any]) -> tuple[dict[str, Any], dict[str, Any]]:
    gap_rel = pinned(policy, "analysis/bace2-raw-state-audit-run-2026-12-19/gap_noninterference.json")
    blocker_rel = pinned(policy, "analysis/bace-receptor-state-policy-run-2026-12-16/blockers.json")
    gap = strict_json_load(repo / gap_rel)
    blocker = strict_json_load(repo / blocker_rel)
    gaps = []
    for range_id in sorted(gap["gap_outcomes"]):
        outcome = gap["gap_outcomes"][range_id]
        gaps.append({
            "range": range_id,
            "sequence": outcome["sequence"],
            "classification": outcome["classification"],
            "heavy_atom_count": outcome["heavy_atom_count"],
            "attached_hydrogen_count": outcome["attached_hydrogen_count"],
            "unresolved_control": outcome["unresolved_control"],
        })
    gap_out = {
        "source": gap_rel,
        "gap_count": gap["gap_count"],
        "residue_count": gap["residue_count"],
        "heavy_atom_count": gap["heavy_atom_count"],
        "attached_hydrogen_count": gap["attached_hydrogen_count"],
        "atom_anchor_bound_count": gap["atom_anchor_bound_count"],
        "certified_gap_count": gap["certified_gap_count"],
        "all_three_gaps_remain_UNKNOWN": gap["all_three_gaps_remain_UNKNOWN"],
        "gaps": gaps,
    }
    expected_gaps = policy["hypotheses"]["gaps"]
    for key in ("gap_count", "residue_count", "heavy_atom_count", "attached_hydrogen_count", "atom_anchor_bound_count", "certified_gap_count", "all_three_gaps_remain_UNKNOWN", "gaps"):
        if gap_out[key] != expected_gaps[key]:
            raise ValueError(f"gap audit differs from policy hypothesis at {key}")
    if gap_out["gap_count"] != len(gap_out["gaps"]) or gap_out["certified_gap_count"] != 0:
        raise ValueError("gap audit count invariant failed")
    blocker_rows = []
    for item in blocker["blockers"]:
        row = {
            "code": item["code"],
            "pdb_id": item["pdb_id"],
            "target": item["target"],
            "chain": item["chain"],
        }
        if "range" in item:
            row["range"] = item["range"]
        if "residue_id" in item:
            row["residue_id"] = item["residue_id"]
        if "residue_ids" in item:
            row["residue_ids"] = sorted(item["residue_ids"])
        if "altlocs" in item:
            row["altlocs"] = sorted(item["altlocs"])
        if "water_ids" in item:
            row["water_ids"] = sorted(item["water_ids"])
        blocker_rows.append(row)
    blocker_rows.sort(key=lambda item: (item["pdb_id"], item["target"], item.get("range", item.get("residue_id", "")), item["code"], json.dumps(item, sort_keys=True)))
    blocker_out = {
        "source": blocker_rel,
        "status": blocker["status"],
        "acceptance_passed": blocker["acceptance_passed"],
        "blocker_count": len(blocker["blockers"]),
        "independent_structural_blocker_count": blocker["independent_structural_blocker_count"],
        "unresolved_blocker_count": len(blocker_rows),
        "diagnostic_repair_included_as_independent_blocker": blocker["diagnostic_repair_included_as_independent_blocker"],
        "all_19_blockers_unresolved": len(blocker_rows) == 19,
        "bace1_a157_168_included_in_19": any(
            row.get("pdb_id") == "7D2V" and row.get("target") == "BACE1" and row.get("range") == "A157-168"
            for row in blocker_rows
        ),
        "blockers": blocker_rows,
    }
    expected_blockers = policy["hypotheses"]["blockers"]
    for key in ("status", "acceptance_passed", "blocker_count", "unresolved_blocker_count", "bace1_a157_168_included_in_19"):
        if blocker_out[key] != expected_blockers[key]:
            raise ValueError(f"blocker audit differs from policy hypothesis at {key}")
    if blocker_rows != expected_blockers["records"]:
        raise ValueError("blocker identities differ from policy hypothesis records")
    if not blocker_out["bace1_a157_168_included_in_19"]:
        raise ValueError("BACE1 A157-168 blocker is not included among the 19")
    return gap_out, blocker_out

def parse_pose_models(path: Path) -> list[dict[str, Any]]:
    models: list[dict[str, Any]] = []
    current: dict[str, Any] | None = None
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("MODEL"):
            if current is not None:
                raise ValueError(f"nested MODEL before ENDMDL in {path.name}")
            current = {
                "model_number": int(line.split()[1]),
                "score": None,
                "index_map": {},
                "atoms": [],
            }
        elif line.startswith("REMARK INDEX MAP") and current is not None:
            values = [int(token) for token in line.split()[3:]]
            if len(values) % 2 != 0:
                raise ValueError("odd pose REMARK INDEX MAP token count")
            for sdf_index, serial in zip(values[0::2], values[1::2]):
                if serial in current["index_map"]:
                    raise ValueError("duplicate pose INDEX MAP serial")
                current["index_map"][serial] = sdf_index
        elif line.startswith("REMARK VINA RESULT:") and current is not None:
            match = re.search(r"(-?\d+(?:\.\d+)?)", line.split("RESULT:", 1)[1])
            if match:
                current["score"] = float(match.group(1))
        elif line.startswith(("ATOM", "HETATM")) and current is not None:
            tokens = line.split()
            if len(tokens) < 12:
                raise ValueError("malformed pose atom line")
            current["atoms"].append({
                "serial": int(tokens[1]),
                "name": tokens[2],
                "resseq": int(tokens[4]),
                "x": float(tokens[5]),
                "y": float(tokens[6]),
                "z": float(tokens[7]),
                "charge": float(tokens[10]),
                "ad_type": tokens[11],
            })
        elif line.startswith("ENDMDL") and current is not None:
            models.append(current)
            current = None
    if current is not None:
        raise ValueError(f"unterminated MODEL in {path.name}")
    for position, model in enumerate(models, start=1):
        if model["model_number"] != position:
            raise ValueError(f"non-sequential MODEL number in {path.name}")
    return models


def validate_pose_model(model: dict[str, Any], ligand_pdbqt: dict[str, Any], reference: dict[str, Any], label: str) -> dict[int, tuple[float, float, float]]:
    if model["index_map"] != ligand_pdbqt["serial_to_sdf"]:
        raise ValueError(f"{label}: pose INDEX MAP differs from pinned native ligand")
    if len(model["atoms"]) != 31:
        raise ValueError(f"{label}: pose atom count is not 31")
    if model["score"] is None:
        raise ValueError(f"{label}: pose score missing")
    pinned_by_serial = {atom["serial"]: atom for atom in ligand_pdbqt["atoms"]}
    heavy = {}
    for expected_serial, atom in enumerate(model["atoms"], start=1):
        if atom["serial"] != expected_serial:
            raise ValueError(f"{label}: non-contiguous pose seriales")
        expected = pinned_by_serial[expected_serial]
        if atom["name"] != expected["name"] or atom["ad_type"] != expected["ad_type"]:
            raise ValueError(f"{label}: pose atom identity/type mismatch at serial {expected_serial}")
        if abs(atom["charge"] - expected["charge"]) > 1e-6:
            raise ValueError(f"{label}: pose atom charge mismatch at serial {expected_serial}")
        sdf_index = model["index_map"][atom["serial"]]
        if sdf_index <= 28:
            heavy[sdf_index] = coords(atom)
    if sorted(heavy) != list(range(1, 29)):
        raise ValueError(f"{label}: pose does not cover 28 heavy reference atoms")
    for atom in reference["atoms"]:
        # Coordinates are allowed to move in a docking pose; only element/order is checked here.
        if heavy[atom["sdf_index"]] is None:
            raise ValueError(f"{label}: missing heavy coordinate")
    return heavy


def mode_run_specs(policy: dict[str, Any]) -> list[dict[str, Any]]:
    specs = []
    for seed in SEEDS:
        chunk = 1 if seed in SEEDS[:2] else 2
        pose_rel = f"analysis/bace-wave27-native-control-run-2026-12-24/native_control/wave27_native_chunk{chunk}/poses/7D2V_seed{seed}_poses.pdbqt"
        log_rel = f"analysis/bace-wave27-native-control-run-2026-12-24/native_control/wave27_native_chunk{chunk}/logs/7D2V_seed{seed}.log"
        specs.append({"target": "7D2V", "state": "AA", "seed": seed, "pose_rel": pinned(policy, pose_rel), "log_rel": pinned(policy, log_rel)})
    for state in STATES:
        for seed in SEEDS:
            stem = f"7D5B_seed{seed}" if state == "AA" else f"7D5B_{state}_seed{seed}"
            pose_rel = f"analysis/bace-wave28-four-state-control-run-2026-12-25/native_pose_archive/{state}/seed{seed}/{stem}_poses.pdbqt"
            log_rel = f"analysis/bace-wave28-four-state-control-run-2026-12-25/native_pose_archive/{state}/seed{seed}/{stem}.log"
            specs.append({"target": "7D5B", "state": state, "seed": seed, "pose_rel": pinned(policy, pose_rel), "log_rel": pinned(policy, log_rel)})
    return specs


def build_mode_diagnostics(repo: Path, policy: dict[str, Any], ligands: dict[str, Any], waters: dict[str, Any]) -> tuple[dict[str, Any], dict[str, Any]]:
    references = {
        target: parse_sdf(repo / pinned(policy, f"analysis/bace-pair-readiness-run-2026-12-15/reference-poses/{target}_66F.sdf"))
        for target in TARGET_ORDER
    }
    ligand_pdbqts = {
        target: parse_ligand_pdbqt(repo / pinned(policy, f"analysis/bace-verubecestat-redocking-run-2026-12-15/prepared_ligand/{target}_66F_native.pdbqt"))
        for target in TARGET_ORDER
    }
    water_coords: dict[str, list[dict[str, Any]]] = {}
    for target in TARGET_ORDER:
        cif_rel = waters[target]["raw_cif"]
        rows = {row["id"]: row for row in parse_cif_water_rows(repo / cif_rel)}
        selected = []
        for item in waters[target]["selected_waters"]:
            row = rows[item["water_id"]]
            if row["occupancy"] != 1.0:
                raise ValueError(f"{target}: selected water occupancy drift")
            selected.append(row)
        selected.sort(key=lambda row: row["resseq"])
        water_coords[target] = selected
    metrics_by_key: dict[tuple[str, str, int], dict[str, Any]] = {}
    for metrics_rel, is_wave27 in (
        ("analysis/bace-wave27-native-control-run-2026-12-24/native_control/native_metrics.json", True),
        ("analysis/bace-wave28-four-state-control-run-2026-12-25/native_controls/native_metrics.json", False),
    ):
        metrics_rel = pinned(policy, metrics_rel)
        metrics = strict_json_load(repo / metrics_rel)
        for run in metrics["runs"]:
            if is_wave27:
                if run["target"] != "7D2V":
                    continue
                key = (run["target"], "AA", int(run["seed"]))
            else:
                key = (run["target"], run["state"], int(run["seed"]))
            if key in metrics_by_key:
                raise ValueError(f"duplicate native-metrics run key {key}")
            metrics_by_key[key] = run
    if len(metrics_by_key) != 20:
        raise ValueError("native metrics do not cover exactly 20 unique run keys")
    mode_rows = []
    run_summaries = []
    target_state_counts: dict[str, dict[str, int]] = {target: {} for target in TARGET_ORDER}
    for spec in mode_run_specs(policy):
        target, state, seed = spec["target"], spec["state"], spec["seed"]
        pose_path = repo / spec["pose_rel"]
        log_path = repo / spec["log_rel"]
        models = parse_pose_models(pose_path)
        log = strict_json_load(log_path)
        if log.get("status") != "completed" or log.get("error") is not None:
            raise ValueError(f"{spec['pose_rel']}: log status is not completed")
        if int(log.get("seed")) != seed or log.get("target") != target:
            raise ValueError(f"{spec['pose_rel']}: log target/seed drift")
        if state != "AA" and log.get("state") != state:
            raise ValueError(f"{spec['pose_rel']}: log state drift")
        if int(log.get("mode_count")) != len(models):
            raise ValueError(f"{spec['pose_rel']}: log mode_count differs from pose models")
        if len(log.get("energies", [])) != len(models):
            raise ValueError(f"{spec['pose_rel']}: log energies length differs from pose models")
        metrics_run = metrics_by_key.get((target, state, seed))
        if metrics_run is None:
            raise ValueError(f"missing native-metrics run {target}/{state}/{seed}")
        if int(metrics_run["mode_count"]) != len(models) or metrics_run["pose_file"] != pose_path.name:
            raise ValueError(f"native-metrics mode/file drift for {target}/{state}/{seed}")
        if metrics_run["pose_sha256"] != sha256_file(pose_path):
            raise ValueError(f"native-metrics pose hash drift for {target}/{state}/{seed}")
        if int(metrics_run.get("vina_log_mode_count", len(models))) != len(models) or int(metrics_run.get("summary_mode_count", len(models))) != len(models):
            raise ValueError(f"native-metrics internal mode counts drift for {target}/{state}/{seed}")
        total_for_run = 0
        for mode_index, model in enumerate(models, start=1):
            label = f"{spec['pose_rel']} model {mode_index}"
            heavy = validate_pose_model(model, ligand_pdbqts[target], references[target], label)
            per_water = []
            for water in water_coords[target]:
                nearest = nearest_ligand(coords(water), {"atoms": [
                    {**atom, "x": heavy[atom["sdf_index"]][0], "y": heavy[atom["sdf_index"]][1], "z": heavy[atom["sdf_index"]][2]}
                    for atom in references[target]["atoms"]
                ]}, 6)
                per_water.append({
                    "water_id": water["id"],
                    "water_resseq": water["resseq"],
                    "distance_angstrom": nearest["distance_angstrom"],
                    "ligand_atom": nearest["ligand_atom"],
                    "ligand_heavy_reference_sdf_index": nearest["ligand_heavy_reference_sdf_index"],
                    "ligand_element": nearest["ligand_element"],
                })
            nearest_water = min(
                per_water,
                key=lambda item: (item["distance_angstrom"], item["water_resseq"], item["ligand_heavy_reference_sdf_index"]),
            )
            mode_rows.append({
                "target": target,
                "state": state,
                "seed": seed,
                "mode_index": mode_index,
                "vina_score_kcal_per_mol": model["score"],
                "per_water_minima": per_water,
                "mode_min_distance_angstrom": nearest_water["distance_angstrom"],
                "nearest_water_id": nearest_water["water_id"],
                "nearest_water_resseq": nearest_water["water_resseq"],
                "nearest_ligand_atom": nearest_water["ligand_atom"],
                "nearest_ligand_heavy_reference_sdf_index": nearest_water["ligand_heavy_reference_sdf_index"],
                "nearest_ligand_element": nearest_water["ligand_element"],
            })
            total_for_run += 1
        target_state_counts[target][state] = target_state_counts[target].get(state, 0) + total_for_run
        run_summaries.append({
            "target": target,
            "state": state,
            "seed": seed,
            "pose_path": spec["pose_rel"],
            "pose_sha256": sha256_file(pose_path),
            "log_path": spec["log_rel"],
            "log_sha256": sha256_file(log_path),
            "mode_count": total_for_run,
        })
    target_counts = {target: sum(counts.values()) for target, counts in target_state_counts.items()}
    alias_runs = []
    for seed in SEEDS:
        chunk = 3 if seed in SEEDS[:2] else 4
        wave27_pose = f"analysis/bace-wave27-native-control-run-2026-12-24/native_control/wave27_native_chunk{chunk}/poses/7D5B_seed{seed}_poses.pdbqt"
        wave27_log = f"analysis/bace-wave27-native-control-run-2026-12-24/native_control/wave27_native_chunk{chunk}/logs/7D5B_seed{seed}.log"
        wave28_pose = f"analysis/bace-wave28-four-state-control-run-2026-12-25/native_pose_archive/AA/seed{seed}/7D5B_seed{seed}_poses.pdbqt"
        wave28_log = f"analysis/bace-wave28-four-state-control-run-2026-12-25/native_pose_archive/AA/seed{seed}/7D5B_seed{seed}.log"
        pinned(policy, wave27_pose)
        pinned(policy, wave27_log)
        pinned(policy, wave28_pose)
        pinned(policy, wave28_log)
        if (repo / wave27_pose).read_bytes() != (repo / wave28_pose).read_bytes():
            raise ValueError(f"Wave27 BACE2 alias pose bytes differ for seed {seed}")
        if (repo / wave27_log).read_bytes() != (repo / wave28_log).read_bytes():
            raise ValueError(f"Wave27 BACE2 alias log bytes differ for seed {seed}")
        alias_runs.append({
            "seed": seed,
            "mode_count": int(strict_json_load(repo / wave27_log)["mode_count"]),
            "wave27_pose": wave27_pose,
            "wave27_log": wave27_log,
            "wave28_pose": wave28_pose,
            "wave28_log": wave28_log,
            "pose_sha256": sha256_file(repo / wave27_pose),
            "log_sha256": sha256_file(repo / wave27_log),
            "byte_identical": True,
        })
    expected_modes = policy["hypotheses"]["modes"]
    if target_counts != expected_modes["target_counts"] or target_state_counts != expected_modes["target_state_counts"]:
        raise ValueError("mode counts differ from policy hypotheses")
    if len(mode_rows) != expected_modes["total_unique"]:
        raise ValueError("unique mode row count differs from policy")
    if sum(run["mode_count"] for run in alias_runs) != 311:
        raise ValueError("Wave27 BACE2 alias mode subtotal drift")
    flags = policy["flags"]
    diagnostics = {
        "schema": f"{SCHEMA_ROOT}-mode-water-diagnostics/1",
        "wave": 29,
        "flags": flags,
        "total_unique_modes": len(mode_rows),
        "target_counts": target_counts,
        "target_state_counts": target_state_counts,
        "heavy_atom_count_considered_per_mode": 28,
        "water_order": "numeric resseq ascending",
        "mode_order": "target order, state order AA/AB/BA/BB, seed ascending, mode_index ascending",
        "atom_order": "heavy reference SDF index ascending",
        "distance_decimals": 6,
        "distance_definition": "minimum water-oxygen to ligand-heavy-atom distance in the deposited raw frame; no alignment",
        "tie_break": "minimum (distance, water resseq, ligand heavy-reference SDF index) ascending",
        "distance_contacts_are_not_hbond_validation": True,
        "donor_acceptor_or_hbond_validation_performed": False,
        "thresholds_emitted": False,
        "clash_labels_emitted": False,
        "pass_fail_emitted": False,
        "filtering_performed": False,
        "ranking_performed": False,
        "modes": mode_rows,
    }
    summary = {
        "total_unique_modes": len(mode_rows),
        "target_counts": target_counts,
        "target_state_counts": target_state_counts,
        "run_count": len(run_summaries),
        "runs": run_summaries,
        "distance_decimals": 6,
        "mode_order": expected_modes["mode_order"],
        "water_order": expected_modes["water_order"],
        "atom_order": expected_modes["atom_order"],
        "tie_break": expected_modes["tie_break"],
        "thresholds_emitted": False,
        "clash_labels_emitted": False,
        "pass_fail_emitted": False,
        "filtering_performed": False,
        "ranking_performed": False,
        "distance_contacts_are_not_hbond_validation": True,
        "wave27_bace2_aa_alias": {
            "runs": len(alias_runs),
            "modes": sum(run["mode_count"] for run in alias_runs),
            "byte_identical_to_wave28_AA": True,
            "included_as_distinct_modes": False,
            "duplicated": False,
            "alias_runs": alias_runs,
        },
    }
    return summary, diagnostics

MUTATION_CASES = [
    ("audit.claim.new_coordinates_generated", "audit.json", "CLAIM", "flip new_coordinates_generated to true"),
    ("audit.claim.docking_executed", "audit.json", "CLAIM", "flip docking_executed to true"),
    ("audit.claim.network_access", "audit.json", "CLAIM", "flip network_access to true"),
    ("audit.claim.candidate_runs", "audit.json", "CLAIM", "set candidate_runs to 1"),
    ("audit.claim.native_gate_cleared", "audit.json", "CLAIM", "flip native_gate_cleared to true"),
    ("audit.claim.historical_dossiers_modified", "audit.json", "CLAIM", "flip historical_dossiers_modified to true"),
    ("audit.ligand.N8_pdbqt_type", "audit.json", "LIGAND", "change N8 PDBQT type from NA to OA"),
    ("audit.ligand.N8_charge", "audit.json", "LIGAND", "change N8 charge"),
    ("audit.ligand.N9_pdbqt_hydrogen_serials", "audit.json", "LIGAND", "drop one N9 polar hydrogen serial"),
    ("audit.ligand.net_charge", "audit.json", "LIGAND", "change net ligand charge to nonzero"),
    ("audit.water.selected_count", "audit.json", "WATER", "change selected water count"),
    ("audit.water.selected_id", "audit.json", "WATER", "change one selected water identity"),
    ("audit.water.occupancy", "audit.json", "WATER", "change one selected water occupancy"),
    ("audit.mode.total_unique", "audit.json", "MODE_COUNT", "change total unique mode count"),
    ("audit.mode.alias_duplicated", "audit.json", "ALIAS", "mark Wave27 BACE2 AA alias as duplicated"),
    ("audit.mode.target_state_count", "audit.json", "MODE_COUNT", "change 7D5B AA mode subtotal"),
    ("audit.mode.run_mode_count", "audit.json", "MODE_COUNT", "change one run mode_count"),
    ("diagnostics.mode_distance", "mode_water_diagnostics.json", "MODE_DISTANCE", "change one mode-water distance"),
    ("diagnostics.nearest_ligand_atom", "mode_water_diagnostics.json", "MODE_DISTANCE", "change one nearest ligand atom"),
    ("diagnostics.mode_element", "mode_water_diagnostics.json", "MODE_DISTANCE", "change one nearest ligand element"),
    ("diagnostics.mode_score", "mode_water_diagnostics.json", "MODE_VALUE", "change one Vina score"),
    ("diagnostics.mode_threshold_field", "mode_water_diagnostics.json", "MODE_FORBIDDEN_FIELD", "add a mode distance threshold field"),
    ("diagnostics.filtering_performed", "mode_water_diagnostics.json", "MODE_FORBIDDEN_FIELD", "mark filtering performed true"),
    ("audit.contact.distance", "audit.json", "CONTACT", "change one catalytic contact distance"),
    ("audit.contact.asp_charge", "audit.json", "RECEPTOR", "change one ASP contact-atom charge"),
    ("audit.contact.attached_hydrogen_count", "audit.json", "RECEPTOR", "set an ASP contact-atom attached H count to one"),
    ("audit.contact.preparation_origin", "audit.json", "RECEPTOR", "change ASP contact-atom preparation origin"),
    ("audit.contact.gate_relaxed", "audit.json", "CONTACT", "mark contact gate relaxed true"),
    ("audit.prep.counts", "audit.json", "PREP_COUNTS", "change rebuilt heavy-atom count"),
    ("audit.prep.rebuilt_within_8A", "audit.json", "ATTRIBUTION", "drop LEU126 CD2 from rebuilt <=8A list"),
    ("audit.prep.rebuilt_within_4.5A", "audit.json", "ATTRIBUTION", "add LEU126 CD2 to rebuilt <=4.5A list"),
    ("audit.prep.closest_moved_distance", "audit.json", "ATTRIBUTION", "change closest moved-atom distance"),
    ("audit.prep.oxt_distance", "audit.json", "ATTRIBUTION", "change OXT distance"),
    ("audit.prep.bace1_per_atom_claim", "audit.json", "CLAIM", "mark BACE1 per-atom repair claim true"),
    ("audit.gap.classification", "audit.json", "GAP", "change one gap classification to CERTIFIED"),
    ("audit.gap.heavy_atom_count", "audit.json", "GAP", "change gap heavy-atom total"),
    ("audit.blocker.count", "audit.json", "BLOCKER", "change unresolved blocker count"),
    ("audit.blocker.status", "audit.json", "BLOCKER", "change blocker status to RESOLVED"),
    ("report.remove_required_wording", "report.md", "REPORT", "remove required distance/H-bond wording"),
    ("report.add_hbond_validation_claim", "report.md", "REPORT", "add an unsupported H-bond validation claim"),
    ("no_actions.network_access", "no_actions.json", "NO_ACTIONS", "flip no-actions network_access to true"),
    ("verification.external_pin_required_false", "verification.json", "VERIFICATION_DOC", "disable external receipt pin requirement"),
    ("input_manifest.input_hash", "input_manifest.json", "INPUT_MANIFEST", "change one pinned input digest"),
    ("output_manifest.file_hash", "output_manifest.json", "OUTPUT_HASH", "change one output manifest digest"),
    ("receipt.status", "receipt.json", "RECEIPT_MISMATCH", "change receipt status"),
    ("dossier.forbidden_extension_file", "dossier", "FORBIDDEN_FILE", "add a structure-format extension file"),
    ("dossier.extra_file", "dossier", "EXTRA_FILE", "add an undeclared text file"),
    ("dossier.missing_required_file", "dossier", "MISSING_FILE", "remove no_actions.json"),
    ("audit.privacy_absolute_path", "audit.json", "PRIVACY_PATH", "replace a repository-relative path with an absolute path"),
    ("audit.privacy_session_assignment_id", "audit.json", "PRIVACY_PATH", "insert fake session and assignment identifiers"),
    ("audit.privacy_credential_like", "audit.json", "PRIVACY_PATH", "insert a credential-like API key string"),
    ("audit.coordinate_array", "audit.json", "COORDINATES", "insert a coordinate array"),
    ("mutation_catalog.too_few_cases", "mutation_catalog.json", "MUTATION_CATALOG", "reduce declared mutation cases below minimum"),
    ("audit.policy_sha", "audit.json", "POLICY_HASH", "change the recorded policy SHA-256"),
]


def mutation_catalog() -> dict[str, Any]:
    cases = [
        {
            "id": case_id,
            "target": target,
            "expected_rejection_code": code,
            "mutation": description,
        }
        for case_id, target, code, description in MUTATION_CASES
    ]
    return {
        "schema": f"{SCHEMA_ROOT}-mutation-catalog/1",
        "wave": 29,
        "minimum_required": policy_mutation_minimum(),
        "case_count": len(cases),
        "catalog_only": True,
        "contains_execution_results": False,
        "execution_required": True,
        "executed_by": f"{VERIFIER_REL} --self-test",
        "all_cases_expected_rejected": True,
        "cases": cases,
    }


def policy_mutation_minimum() -> int:
    return 36


def build_no_actions(policy: dict[str, Any]) -> dict[str, Any]:
    flags = policy["flags"]
    return {
        "schema": f"{SCHEMA_ROOT}-no-actions/1",
        "wave": 29,
        "summary": "Audit only: no new coordinates, structures, protonation, waters, docking, candidate runs, promotion, or network access.",
        "network_access": False,
        "colab_allowed": False,
        "docking_executed": False,
        "candidate_runs": 0,
        "new_coordinates_generated": False,
        "new_structures_written": False,
        "protonated_structures_generated": False,
        "water_structures_generated": False,
        "pdb2pqr_executed": False,
        "meeko_executed": False,
        "rdkit_structure_generation_performed": False,
        "candidate_promotion_allowed": False,
        "native_gate_cleared": False,
        "existing_2A_rmsd_six_4A_contact_gate_unchanged": True,
        "historical_dossiers_modified": False,
        "wave28_source_modified": False,
        "notebook_pins_modified": False,
        "distance_contacts_are_not_hbond_validation": True,
        "required_wording": REQUIRED_WORDING,
        "flags": flags,
    }


def build_input_manifest(repo: Path, policy: dict[str, Any]) -> dict[str, Any]:
    records = []
    for item in policy["inputs"]:
        path = repo / item["path"]
        if not path.is_file():
            raise ValueError(f"policy input missing: {item['path']}")
        data = path.read_bytes()
        actual = sha256_bytes(data)
        if actual != item["sha256"]:
            raise ValueError(f"policy input hash mismatch: {item['path']}")
        records.append({"path": item["path"], "sha256": actual, "bytes": len(data)})
    policy_path = repo / POLICY_REL
    policy_bytes = policy_path.read_bytes()
    policy_sha = sha256_bytes(policy_bytes)
    return {
        "schema": f"{SCHEMA_ROOT}-input-manifest/1",
        "wave": 29,
        "base_commit": policy["base_commit"],
        "policy": {
            "path": POLICY_REL,
            "sha256": policy_sha,
            "bytes": len(policy_bytes),
            "trusted_by_verifier": True,
        },
        "pinned_input_count": len(records),
        "all_pinned_inputs_verified": True,
        "flags": policy["flags"],
        "inputs": records,
    }


def build_verification_doc(repo: Path, policy: dict[str, Any]) -> dict[str, Any]:
    return {
        "schema": f"{SCHEMA_ROOT}-verification/1",
        "wave": 29,
        "generator": GENERATOR_REL,
        "standalone_verifier": VERIFIER_REL,
        "independent_verifier_execution_required": True,
        "external_receipt_sha256_pin_required": True,
        "deterministic_regeneration_into_temp_destination_required": True,
        "relocated_archive_verification_required": True,
        "mutation_self_test_required": True,
        "mutation_minimum": policy["verification"]["mutation_minimum"],
        "report_required_wording": REQUIRED_WORDING,
        "policy": {"path": POLICY_REL, "sha256": sha256_file(repo / POLICY_REL)},
        "execution_provenance": {
            "this_file_is_a_generation_manifest_not_an_attestation_of_executed_checks": True,
            "generator_executed_standalone_verifier": False,
            "generator_executed_mutation_self_test": False,
            "generator_executed_relocation_check": False,
            "generator_executed_deterministic_regeneration": False,
            "mutation_catalog_contains_execution_results": False,
            "mutation_catalog_path": "mutation_catalog.json",
            "separate_harness_required_to_execute": [
                "focused unittest (includes deterministic temp regeneration and real relocated-archive verification)",
                "standalone pinned verifier",
                "verifier --self-test mutation execution",
                "unified receipt verifier",
            ],
        },
        "generation_checks": {
            "all_policy_inputs_hashed": True,
            "raw_cif_water_selection_matches_water_policy": True,
            "all_20_unique_mode_runs_parsed": True,
            "all_1540_unique_pose_models_identity_checked": True,
            "wave27_bace2_aa_alias_not_duplicated": True,
            "preparation_counts_and_identities_derived_from_raw_atom_keys": True,
            "preparation_attribution_matches_predeclared_prediction": True,
            "three_UNKNOWN_gaps_preserved": True,
            "nineteen_blockers_preserved_unresolved": True,
            "required_report_wording_present": True,
            "no_coordinate_arrays_or_structure_outputs_written": True,
        },
        "historical_accounting": {
            "runs": 14,
            "outputs": 85,
            "tracked_input_pins": 21,
            "additive_lane_outside_historical_counts": True,
        },
        "flags": policy["flags"],
        "no_runtime_values_in_dossier": True,
    }


def build_audit(policy: dict[str, Any], ligands: dict[str, Any], waters: dict[str, Any], contacts: dict[str, Any], preparation: dict[str, Any], gaps: dict[str, Any], blockers: dict[str, Any], modes: dict[str, Any]) -> dict[str, Any]:
    return {
        "schema": f"{SCHEMA_ROOT}-native-recognition-audit/1",
        "wave": 29,
        "title": policy["title"],
        "status": "audit_complete_no_action",
        "base_commit": policy["base_commit"],
        "policy": {"path": POLICY_REL, "sha256": policy_sha256},
        "claims": policy["claims"],
        "flags": policy["flags"],
        "required_wording": REQUIRED_WORDING,
        "native_recognition": {
            "ligand_identity": ligands,
            "water_recognition": waters,
            "mode_water_diagnostics": modes,
            "receptor_contact_distances": contacts,
        },
        "preparation_attribution": preparation,
        "gap_noninterference": gaps,
        "blockers": blockers,
        "no_actions": {
            "network_access": False,
            "colab_allowed": False,
            "docking_executed": False,
            "candidate_runs": 0,
            "new_coordinates_generated": False,
            "new_structures_written": False,
            "protonated_structures_generated": False,
            "water_structures_generated": False,
            "candidate_promotion_allowed": False,
            "native_gate_cleared": False,
        },
    }


def render_report(audit: dict[str, Any]) -> str:
    native = audit["native_recognition"]
    ligands = native["ligand_identity"]
    waters = native["water_recognition"]
    modes = native["mode_water_diagnostics"]
    contacts = native["receptor_contact_distances"]
    prep = audit["preparation_attribution"]
    gaps = audit["gap_noninterference"]
    blockers = audit["blockers"]
    lines = [
        "# Wave 29 native-recognition and preparation-attribution audit",
        "",
        "## Scope and status",
        "",
        "Additive local-only audit of committed Wave27/Wave28 artifacts. No docking, network access, Colab, new coordinates, structures, protonation, waters, candidate runs, or candidate promotion occurred. `native_gate_cleared=false` and `candidate_promotion_allowed=false`.",
        "",
        REQUIRED_WORDING,
        "",
        "The pre-existing `2.0 A` symmetry-aware heavy-atom RMSD plus six `4.0 A` catalytic contact gate is unchanged and is neither relaxed nor used as H-bond validation.",
        "",
        "## Native ligand recognition",
        "",
        "| Target | Reference heavy atoms | Explicit-H model | PDBQT atoms | Net charge | N8 | N9 |",
        "|---|---:|---|---:|---:|---|---|",
    ]
    for target in TARGET_ORDER:
        item = ligands[target]
        n8, n9 = item["N8"], item["N9"]
        lines.append(
            f"| {target} | {item['reference_sdf']['heavy_atom_count']} | "
            f"{item['explicit_h_sdf']['total_atom_count']} total atoms; {item['explicit_h_sdf']['hydrogen_count']} hydrogens (28 heavy + 17 H) | "
            f"{item['native_ligand_pdbqt']['atom_count']} | {item['net_charge']:.1f} | "
            f"heavy-reference SDF {n8['heavy_reference_sdf_index']} (explicit-H model atom {n8['explicit_h_sdf_index']}) -> serial {n8['pdbqt_serial']} `{n8['pdbqt_type']}` ({n8['charge']:.3f}), {n8['pdbqt_polar_hydrogen_count']} polar H | "
            f"heavy-reference SDF {n9['heavy_reference_sdf_index']} (explicit-H model atom {n9['explicit_h_sdf_index']}) -> serial {n9['pdbqt_serial']} `{n9['pdbqt_type']}` ({n9['charge']:.3f}), polar H serials {','.join(str(v) for v in n9['pdbqt_hydrogen_serials'])} |"
        )
    lines.extend([
        "",
        "The explicit-H SDF model has 45 total atoms; 17 hydrogens (28 heavy + 17 H). Its first 28 atoms are the heavy reference atoms in the same order; PDBQT serial-to-heavy-reference and serial-to-explicit-H mappings are reported separately.",
        "",
        "The third PDBQT polar hydrogen is serial "
        f"{ligands['7D5B']['third_polar_hydrogen']['pdbqt_serial']} mapped to explicit-H model atom "
        f"{ligands['7D5B']['third_polar_hydrogen']['explicit_h_sdf_index']} (explicit-H model parent atom {ligands['7D5B']['third_polar_hydrogen']['explicit_h_parent_sdf_index']}; parent heavy-reference SDF atom {ligands['7D5B']['third_polar_hydrogen']['parent_heavy_reference_sdf_index']}).",
        "",
        "## Water recognition in the deposited frame",
        "",
        "| Target | Chain-A HOH O rows | Full occupancy | Partial excluded | Zero occupancy | Selected displaced (<=5.0 A) | Raw selection matches policy |",
        "|---|---:|---:|---:|---:|---:|---|",
    ])
    for target in TARGET_ORDER:
        item = waters[target]
        lines.append(
            f"| {target} | {item['chain_a_water_oxygen_rows']} | {item['full_occupancy_count']} | "
            f"{item['partial_occupancy_excluded_count']} | {item['zero_occupancy_count']} | "
            f"{item['selected_water_count']} | {str(item['raw_cif_selection_matches_water_policy']).lower()} |"
        )
    lines.extend([
        "",
        "Selected water IDs are listed in `audit.json` and `mode_water_diagnostics.json`; no water coordinates or water structures are written.",
        "",
        "## Mode-water diagnostics",
        "",
        f"Unique retained modes audited: {modes['total_unique_modes']} "
        f"(7D2V {modes['target_counts']['7D2V']}; 7D5B {modes['target_counts']['7D5B']}). "
        f"7D5B state counts: AA {modes['target_state_counts']['7D5B']['AA']}, AB {modes['target_state_counts']['7D5B']['AB']}, "
        f"BA {modes['target_state_counts']['7D5B']['BA']}, BB {modes['target_state_counts']['7D5B']['BB']}.",
        "",
        "The four Wave27 BACE2 AA runs (311 modes) are byte-identical aliases of the Wave28 AA archive and are not counted twice. "
        "Distances use minimum water-oxygen to 28-heavy-atom ligand distance in the deposited raw frame, with no alignment, thresholds, clash labels, pass/fail labels, filtering, or ranking.",
        "",
        "## Catalytic contact distances (7D5B)",
        "",
        "| State | N9-ASP241 OD1 | N9-ASP241 OD2 | N8-ASP48 OD1 | N9-ASP48 OD1 | N8-ASP48 OD2 | N9-ASP48 OD2 |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ])
    pair_order = [
        ("N9", "ASP:241:OD1"), ("N9", "ASP:241:OD2"), ("N8", "ASP:48:OD1"),
        ("N9", "ASP:48:OD1"), ("N8", "ASP:48:OD2"), ("N9", "ASP:48:OD2"),
    ]
    for state in STATES:
        lookup = {(item["ligand_atom"], item["receptor"]): item["distance_angstrom"] for item in contacts["states"][state]["catalytic_contact_distances"]}
        lines.append("| " + state + " | " + " | ".join(f"{lookup[pair]:.4f}" for pair in pair_order) + " |")
    lines.extend([
        "",
        "All four ASP contact atoms are retained deposited atoms with PDBQT type `OA`, zero attached hydrogens, occupancy `1.00`, and zero coordinate delta through selected, hydrogenated, and PDBQT forms. No donor/acceptor or H-bond validation is performed.",
        "",
        "## Preparation attribution",
        "",
        "Preparation counts and identities are derived independently from raw atom-keyed comparisons of each state's `selected_input.pdb`, `hydrogenated.pdb`, and receptor `.pdbqt`, not from ledger headers. "
        "All four 7D5B states give the same reconciliation: "
        f"{prep['states']['AA']['raw_derivation']['retained_heavy']} retained heavy + {prep['states']['AA']['raw_derivation']['moved_heavy_gt_0.001A']} moved heavy (>0.001 A) = {prep['states']['AA']['reconciliation']['retained_plus_moved']} selected heavy; "
        f"the hydrogenated receptor adds {prep['states']['AA']['raw_derivation']['added_heavy']} heavy atoms, split into {prep['states']['AA']['raw_derivation']['rebuilt_heavy_excluding_oxt']} rebuilt heavy + {prep['states']['AA']['raw_derivation']['added_oxt']} OXT ({prep['states']['AA']['raw_derivation']['oxt_identity']}), for {prep['states']['AA']['reconciliation']['retained_plus_moved_plus_rebuilt_plus_oxt']} receptor heavy atoms. "
        f"The hydrogenated PDB contains {prep['states']['AA']['raw_derivation']['hydrogenated_hydrogen']} added hydrogens; the receptor PDBQT totals {prep['states']['AA']['raw_derivation']['pdbqt_atom']} atoms = {prep['states']['AA']['raw_derivation']['pdbqt_heavy']} heavy + {prep['states']['AA']['raw_derivation']['pdbqt_polar_hydrogen']} polar hydrogen. "
        "Raw-derived moved, rebuilt, and OXT identities and counts agree with the preparation ledgers.",
        "",
    ])
    aa = prep["states"]["AA"]
    rebuilt_lookup = {item["atom"]: item["distance_angstrom"] for item in aa["rebuilt_attribution"]}
    lines.append(
        "Attribution uses the committed hydrogenated PDB coordinates and is not a gate: "
        f"rebuilt `LEU:126:CD1` = {rebuilt_lookup['LEU:126:CD1']:.4f} A and `LEU:126:CD2` = {rebuilt_lookup['LEU:126:CD2']:.4f} A; "
        f"rebuilt atoms within 4.5 A: {', '.join(aa['rebuilt_within_4.5A'])}; within 8.0 A: {', '.join(aa['rebuilt_within_8A'])}; "
        f"closest moved atom `{aa['closest_moved']['atom']}` = {aa['closest_moved']['distance_angstrom']:.4f} A; "
        f"OXT `{aa['oxt']['atom']}` = {aa['oxt']['distance_angstrom']:.4f} A. "
        "This is distance attribution only: no donor/acceptor or H-bond validation is implied, and no BACE1 per-atom repair claim is made."
    )
    lines.extend([
        "",
        "## Preserved gaps and blockers",
        "",
        f"{gaps['gap_count']} BACE2 gaps ({gaps['residue_count']} residues; {gaps['heavy_atom_count']} heavy atoms; {gaps['attached_hydrogen_count']} attached hydrogens; {gaps['atom_anchor_bound_count']} atom-anchor bounds) remain `UNKNOWN`; certified gaps = {gaps['certified_gap_count']}.",
        "",
        "| Gap | Sequence | Classification | Heavy atoms | Attached H |",
        "|---|---|---|---:|---:|",
    ])
    for item in gaps["gaps"]:
        lines.append(f"| {item['range']} | {item['sequence']} | {item['classification']} | {item['heavy_atom_count']} | {item['attached_hydrogen_count']} |")
    lines.extend([
        "",
        f"Receptor-state source status remains `{blockers['status']}` with `acceptance_passed=false` and {blockers['unresolved_blocker_count']} unresolved independent structural blockers. Diagnostic repair is not included as an independent blocker. "
        "The 19 blockers include BACE1 7D2V chain-A range `A157-168` (`INTERNAL_CHAIN_GAP_NO_CONSERVATIVE_ENVELOPE`; 4 BACE1 blockers in total) alongside 15 BACE2 blockers; the exact blocker identities are enforced against the policy hypothesis list.",
        "",
        "## No-action boundary",
        "",
        "`network_access=false`, `colab_allowed=false`, `docking_executed=false`, `candidate_runs=0`, `new_coordinates_generated=false`, `new_structures_written=false`, `protonated_structures_generated=false`, `water_structures_generated=false`, `candidate_promotion_allowed=false`, and `native_gate_cleared=false`. Historical Wave27/Wave28 dossiers and notebook pins were not modified.",
        "",
        "## Offline verification",
        "",
        f"The standalone stdlib-only verifier is `{VERIFIER_REL}`. It requires an externally pinned `receipt.json` SHA-256, independently recomputes all values from raw pinned inputs, enforces policy hypotheses, and rejects coordinate arrays, structure-file extensions, absolute paths, runtime identifiers, and claim drift.",
        "",
        "The generator itself does not execute the standalone verifier, mutation self-test, deterministic regeneration, or relocation check, and `mutation_catalog.json` stores mutation cases only, not execution results. Separate harnesses execute those checks: the focused tests run deterministic regeneration into a temporary destination and a real relocated-archive verification using all 87 declared inputs; `--self-test` executes the mutation catalog; CI runs standalone pinned verification and the unified verifier. `verification.json` distinguishes these separately executed checks from generation-time checks.",
        "",
    ])
    return "\n".join(lines)


def build_manifest_and_receipt(repo: Path, out: Path, policy: dict[str, Any]) -> dict[str, Any]:
    output_order = [name for name in policy["dossier"]["output_paths"] if name != "output_manifest.json"]
    manifest_files = []
    for name in output_order:
        path = out / name
        data = path.read_bytes()
        manifest_files.append({"path": name, "bytes": len(data), "sha256": sha256_bytes(data)})
    output_manifest = {
        "schema": f"{SCHEMA_ROOT}-output-manifest/1",
        "wave": 29,
        "flags": policy["flags"],
        "self_excluded": True,
        "receipt_excluded": True,
        "file_count": len(manifest_files),
        "files": manifest_files,
    }
    write_json(out / "output_manifest.json", output_manifest)
    receipt_order = list(policy["dossier"]["output_paths"])
    receipt_outputs = []
    for name in receipt_order:
        path = out / name
        data = path.read_bytes()
        receipt_outputs.append({"path": name, "bytes": len(data), "sha256": sha256_bytes(data)})
    generator_path = repo / GENERATOR_REL
    receipt = {
        "schema": f"{SCHEMA_ROOT}-receipt/1",
        "wave": 29,
        "status": "audit_complete_no_action",
        "base_commit": policy["base_commit"],
        "policy": {"path": POLICY_REL, "sha256": policy_sha256},
        "generator": {"path": GENERATOR_REL, "bytes": generator_path.stat().st_size, "sha256": sha256_file(generator_path)},
        "external_receipt_sha256_pin_required": True,
        "historical_accounting": {
            "runs": 14,
            "outputs": 85,
            "tracked_input_pins": 21,
            "additive_lane_outside_historical_counts": True,
        },
        "flags": policy["flags"],
        "required_paths": list(policy["dossier"]["required_paths"]),
        "output_count": len(receipt_outputs),
        "outputs": receipt_outputs,
        "claims": {
            "native_gate_cleared": False,
            "candidate_promotion_allowed": False,
            "candidate_runs": 0,
            "network_access": False,
            "colab_allowed": False,
            "docking_executed": False,
            "new_coordinates_generated": False,
            "new_structures_written": False,
            "protonated_structures_generated": False,
            "water_structures_generated": False,
            "distance_contacts_are_not_hbond_validation": True,
            "required_wording": REQUIRED_WORDING,
        },
    }
    write_json(out / "receipt.json", receipt)
    return receipt


def generate(repo: Path, policy: dict[str, Any], out: Path) -> dict[str, Any]:
    global policy_sha256
    policy_path = repo / POLICY_REL
    policy_sha256 = sha256_file(policy_path)
    if sha256_file(repo / POLICY_REL) != policy_sha256:
        raise ValueError("policy hash changed during generation")
    if (repo / POLICY_REL).read_text(encoding="utf-8") != json.dumps(policy, indent=2, sort_keys=True, ensure_ascii=True) + "\n":
        # The policy is allowed to be differently formatted only if it is canonical; fail closed otherwise.
        canonical = json_bytes(policy)
        if (repo / POLICY_REL).read_bytes() != canonical:
            raise ValueError("Wave29 policy file is not canonical JSON")
    input_manifest = build_input_manifest(repo, policy)
    ligands = build_ligand_audit(repo, policy)
    waters = build_water_audit(repo, policy, ligands)
    contacts = build_receptor_contact_audit(repo, policy, ligands)
    preparation = build_preparation_audit(repo, policy, ligands)
    gaps, blockers = build_gap_and_blocker_audit(repo, policy)
    mode_summary, diagnostics = build_mode_diagnostics(repo, policy, ligands, waters)
    audit = build_audit(policy, ligands, waters, contacts, preparation, gaps, blockers, mode_summary)
    verification = build_verification_doc(repo, policy)
    no_actions = build_no_actions(policy)
    mutations = mutation_catalog()
    mutations["flags"] = policy["flags"]
    out.mkdir(parents=True, exist_ok=True)
    write_json(out / "audit.json", audit)
    write_json(out / "mode_water_diagnostics.json", diagnostics)
    write_json(out / "no_actions.json", no_actions)
    write_json(out / "input_manifest.json", input_manifest)
    write_json(out / "verification.json", verification)
    write_json(out / "mutation_catalog.json", mutations)
    report = render_report(audit)
    write_bytes(out / "report.md", report.encode("ascii"))
    receipt = build_manifest_and_receipt(repo, out, policy)
    return {
        "ok": True,
        "status": receipt["status"],
        "dossier": str(out),
        "mode_count": len(diagnostics["modes"]),
        "receipt_sha256": sha256_file(out / "receipt.json"),
        "output_count": receipt["output_count"],
    }


policy_sha256 = ""


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", default=str(REPO_ROOT))
    parser.add_argument("--out", default=None, help="destination dossier directory (defaults to the committed Wave29 dossier path)")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args(argv)
    repo = Path(args.repo_root).resolve()
    policy = strict_json_load(repo / POLICY_REL)
    out = Path(args.out).resolve() if args.out else repo / DEFAULT_DOSSIER_REL
    result = generate(repo, policy, out)
    if args.json:
        print(json.dumps(result, sort_keys=True, ensure_ascii=True))
    else:
        print(f"wrote {result['mode_count']} mode rows; receipt SHA-256 {result['receipt_sha256']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
