#!/usr/bin/env python3
"""Standalone offline verifier for the additive Wave28 four-state control dossier.

The verifier imports neither the Wave28 generator nor the Wave22 runner. It
independently parses raw 7D5B mmCIF and Wave20 local-state records, validates
the four deposited-altloc selectors, AA smoke byte-equivalence, AB/BA/BB
preparation ledgers and receptor coordinates, 4 reused AA + 12 new runs and
every produced mode, independently recomputes symmetry-aware RMSD and the six
catalytic contacts including ASP48 OD1, and validates per-chunk usage, caps,
zero active assignments, fail-closed claims, source hashes and historical pins.
Synthetic self-tests and mutation tests are built in.
"""
from __future__ import annotations

import argparse
import copy
import hashlib
import json
import math
import re
import shutil
import sys
import tempfile
import zipfile
from pathlib import Path

_ANALYSIS_DIR = Path(__file__).resolve().parent
if str(_ANALYSIS_DIR) not in sys.path:
    sys.path.insert(0, str(_ANALYSIS_DIR))
from wave_common import inspect_zip_bounded, offline_guard, safe_relative_path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
POLICY_REL = "analysis/bace_wave28_four_state_control_policy.json"
DEFAULT_DOSSIER_REL = "analysis/bace-wave28-four-state-control-run-2026-12-25"
PASS_STATUS = "four_state_control_passed_under_predeclared_settings"
FAIL_STATUS = "four_state_control_completed_with_state_failures"
PENDING_STATUS = "pending_preflight_colab_not_executed"
SMOKE_FAIL_STATUS = "smoke_failed_fail_closed"
INTEGRITY_FAIL_STATUS = "integrity_or_budget_fail_closed"
TRUSTED_POLICY_SHA256 = "e3f9dec9f7f22c46561e3ef8efc763b1ef5e6e0d976b9dcec0b406d89d401a28"
TRUSTED_WAVE22_RECEIPT = "76112b754406bdb7ab30c5b586919efec221f451d7b0d26b385d5a3c453bca38"
TRUSTED_WAVE20_LOCAL_STATE = "460d31fd7fa78143246a38f2c0954364912c1772cf4543217ae2ca488765d75c"
TRUSTED_WAVE26_RECEIPT = "c5497fa8e67009b1ed9719c06d3f3f15a23b7525274fce7fceb59f1345be3710"
TRUSTED_WAVE27_RECEIPT = "0f6f7528708b7bcdfd09be1a55fe4d12e0217304b27c8168295ca1af1c307210"
TRUSTED_WAVE27_POLICY = "4d9b6104889505c4f242db7fcad67be24e873ef34203fddea98833651304aa9b"
TRUSTED_START_BALANCE = 2217.78
EXECUTED_STAGE_SOURCE_SHA256 = "2d1bc031803aa3928b67909a29f7e26a902045cbc407ff5caee8bf76ecce276f"
TRUSTED_AA_RECEPTOR = "acc58a5913d9f05c21ac310f315d80145e1905dbb151b9d2cec2bffe55d8aecc"
STATES = ("AA", "AB", "BA", "BB")
NEW_STATES = ("AB", "BA", "BB")
SEEDS = (20261215, 20261216, 20261217, 20261218)
EXPECTED_CAPS = {
    "audit": 0, "contingency": 4, "native": 20, "operational_stop_at_cumulative": 45,
    "reserve_floor": 20, "retrieval_idle": 2, "smoke": 1, "total": 50,
}
EXPECTED_VINA = {
    "all_modes_retained": True, "cpu": 1, "energy_range": 1000.0, "exhaustiveness": 64,
    "min_rmsd": 1.0, "n_poses": 80, "seed_from_list": True, "sf_name": "vina", "version": "1.2.7",
}
DEFAULT_SELECTION_COUNTS = {
    "chain_rows": 2921, "selected_rows": 2804, "dropped_altloc_rows": 117,
    "altloc_residues": 15, "other_altlocs": 13, "local_heavy_atoms": 15,
}
def expected_altloc_composition(state: str) -> dict[str, str]:
    return {
        "ILE134_altloc": state[0],
        "THR245_altloc": state[1],
        "other_13_altlocs": "A-selected complete proxy",
    }


def expected_zip_members(state: str | None) -> set[str]:
    if state is None:
        return {
            "7D5B_AA.pdbqt", "7D5B_AA.pqr", "7D5B_AA_atom_origin_ledger.json",
            "7D5B_AA_hydrogenated.pdb", "7D5B_AA_meeko.log",
            "7D5B_AA_occupancy_ledger.json", "7D5B_AA_pdb2pqr.log",
            "7D5B_AA_rebuilt_atoms_ledger.json", "7D5B_AA_selected_input.pdb",
            "commands.json", "environment.json", "events.json", "smoke_summary.json", "state.json",
        }
    names = {
        f"7D5B_{state}.pdbqt", f"7D5B_{state}.pqr", f"7D5B_{state}_atom_origin_ledger.json",
        f"7D5B_{state}_hydrogenated.pdb", f"7D5B_{state}_meeko.log",
        f"7D5B_{state}_occupancy_ledger.json", f"7D5B_{state}_pdb2pqr.log",
        f"7D5B_{state}_rebuilt_atoms_ledger.json", f"7D5B_{state}_selected_input.pdb",
        "commands.json", "environment.json", "events.json", "native_summary.json", "state.json",
    }
    for seed in SEEDS:
        names.add(f"poses/7D5B_{state}_seed{seed}_poses.pdbqt")
        names.add(f"logs/7D5B_{state}_seed{seed}.log")
    return names


def json_diff_paths(left: Any, right: Any, prefix: str = "") -> list[dict[str, Any]]:
    if type(left) is not type(right):
        return [{"op": "replace", "path": prefix or "/"}]
    if isinstance(left, dict):
        out: list[dict[str, Any]] = []
        for key in sorted(set(left) | set(right)):
            path = f"{prefix}/{key}"
            if key not in left:
                out.append({"op": "add", "path": path})
            elif key not in right:
                out.append({"op": "remove", "path": path})
            else:
                out.extend(json_diff_paths(left[key], right[key], path))
        return out
    if isinstance(left, list):
        if len(left) != len(right):
            return [{"op": "replace", "path": prefix or "/"}]
        out = []
        for index, (a, b) in enumerate(zip(left, right)):
            out.extend(json_diff_paths(a, b, f"{prefix}/{index}"))
        return out
    if left != right:
        return [{"op": "replace", "path": prefix or "/"}]
    return []


def review_correction_allowed_paths(kind: str) -> list[dict[str, str]]:
    if kind == "rebuilt_atoms_ledger":
        return [
            {"op": "add", "path": "/local_altloc_selector_generated_coordinates"},
            {"op": "add", "path": "/local_altloc_selector_sidechain_invention"},
            {"op": "add", "path": "/pdb2pqr_coordinate_rebuilding_performed"},
            {"op": "replace", "path": "/note"},
            {"op": "remove", "path": "/no_generated_sidechain_coordinates"},
            {"op": "remove", "path": "/pdb2pqr_rebuilt_atoms_are_proxy_repairs_only"},
        ]
    if kind == "summary":
        return [
            {"op": "replace", "path": "/preparation/files/rebuilt_atoms_ledger/bytes"},
            {"op": "replace", "path": "/preparation/files/rebuilt_atoms_ledger/sha256"},
            {"op": "add", "path": "/preparation/repairs/local_altloc_selector_generated_coordinates"},
            {"op": "add", "path": "/preparation/repairs/local_altloc_selector_sidechain_invention"},
            {"op": "add", "path": "/preparation/repairs/pdb2pqr_coordinate_rebuilding_performed"},
            {"op": "remove", "path": "/preparation/repairs/pdb2pqr_rebuilt_atoms_are_proxy_repairs_only"},
            {"op": "add", "path": "/preparation/repairs/preparation_repairs_disclosed"},
        ]
    raise ValueError(kind)


DEFAULT_TRUSTED = {
    "policy_sha256": TRUSTED_POLICY_SHA256,
    "wave22_receipt": TRUSTED_WAVE22_RECEIPT,
    "wave20_local_state": TRUSTED_WAVE20_LOCAL_STATE,
    "wave26_receipt": TRUSTED_WAVE26_RECEIPT,
    "wave27_receipt": TRUSTED_WAVE27_RECEIPT,
    "wave27_policy": TRUSTED_WAVE27_POLICY,
    "aa_receptor": TRUSTED_AA_RECEPTOR,
    "executed_stage_source_sha256": EXECUTED_STAGE_SOURCE_SHA256,
    "synthetic": False,
    "selection_counts": DEFAULT_SELECTION_COUNTS,
}


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(Path(path).read_bytes())


def json_bytes(obj: Any) -> bytes:
    return (json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=True) + "\n").encode("utf-8")


def strict_json_load(path: Path) -> Any:
    def reject(value: str):
        raise ValueError(f"non-finite JSON constant: {value}")

    def hook(pairs):
        out = {}
        for key, value in pairs:
            if key in out:
                raise ValueError(f"duplicate JSON key: {key}")
            out[key] = value
        return out

    return json.loads(Path(path).read_text(encoding="utf-8"), object_pairs_hook=hook, parse_constant=reject)


def version_tuple(value: Any) -> tuple[int, ...]:
    return tuple(int(part) for part in re.findall(r"[0-9]+", str(value)))


def enforce_offline():
    """Return a restorable offline-guard context manager (entered immediately when called directly)."""
    cm = offline_guard("network access blocked by --offline")
    cm.__enter__()
    return cm


def parse_mmcif_atom_site(path: Path) -> list[dict[str, str]]:
    lines = path.read_text(encoding="utf-8").splitlines()
    start = None
    for index, line in enumerate(lines):
        if line.strip() == "_atom_site.group_PDB":
            start = index
            break
    if start is None:
        raise ValueError(f"no _atom_site group_PDB header in {path}")
    columns: list[str] = []
    index = start
    while index < len(lines) and lines[index].strip().startswith("_atom_site."):
        columns.append(lines[index].strip().split(".", 1)[1])
        index += 1
    rows: list[dict[str, str]] = []
    while index < len(lines):
        stripped = lines[index].strip()
        if stripped.startswith("#"):
            break
        if stripped.startswith("ATOM ") or stripped.startswith("HETATM "):
            parts = stripped.split()
            if len(parts) != len(columns):
                raise ValueError(f"unexpected atom_site row width in {path}: {len(parts)} vs {len(columns)}")
            rows.append(dict(zip(columns, parts)))
        index += 1
    return rows


def expected_selection(
    cif_path: Path,
    state: str,
    counts: dict[str, int],
    *,
    cif_rows: list[dict[str, str]] | None = None,
) -> dict[str, Any]:
    rows = cif_rows if cif_rows is not None else parse_mmcif_atom_site(cif_path)
    chain_rows = [
        row for row in rows
        if row.get("auth_asym_id") == "A" and row.get("group_PDB") == "ATOM"
        and row.get("label_entity_id") == "1" and row.get("pdbx_PDB_model_num") == "1"
    ]
    desired = {("134", "ILE"): state[0], ("245", "THR"): state[1]}
    altloc_map: dict[tuple[int, str], set[str]] = {}
    for row in chain_rows:
        alt = row.get("label_alt_id", ".")
        if alt not in (".", "?", ""):
            altloc_map.setdefault((int(row["auth_seq_id"]), row["auth_comp_id"]), set()).add(alt)
    if len(altloc_map) != counts["altloc_residues"]:
        raise ValueError(f"altloc residue count {len(altloc_map)} != {counts['altloc_residues']}")
    other = {k: v for k, v in altloc_map.items() if k not in {(134, "ILE"), (245, "THR")}}
    if len(other) != counts["other_altlocs"]:
        raise ValueError(f"other altloc count {len(other)} != {counts['other_altlocs']}")
    selected = []
    dropped = 0
    selected_alt: dict[tuple[int, str], set[str]] = {}
    for row in chain_rows:
        alt = row.get("label_alt_id", ".")
        key = (int(row["auth_seq_id"]), row["auth_comp_id"])
        if alt in (".", "?", ""):
            selected.append(row)
        else:
            wanted = desired.get((str(key[0]), key[1]), "A")
            if alt == wanted:
                selected.append(row)
                selected_alt.setdefault(key, set()).add(alt)
            else:
                dropped += 1
    for key, states in other.items():
        if "A" not in states or selected_alt.get(key) != {"A"}:
            raise ValueError(f"other altloc {key} is not A-selected complete proxy")
    for key, wanted in {((134, "ILE")): state[0], ((245, "THR")): state[1]}.items():
        if wanted not in altloc_map.get(key, set()) or selected_alt.get(key) != {wanted}:
            raise ValueError(f"variable altloc {key} selection mismatch")
    if len(chain_rows) != counts["chain_rows"] or len(selected) != counts["selected_rows"] or dropped != counts["dropped_altloc_rows"]:
        raise ValueError(f"selection counts drift: chain={len(chain_rows)} selected={len(selected)} dropped={dropped}")
    atoms = []
    for row in selected:
        icode = row.get("pdbx_PDB_ins_code", "?")
        icode = " " if icode in ("?", ".") else icode[:1]
        atoms.append({
            "name": row["label_atom_id"], "element": row["type_symbol"].upper(),
            "resname": row["auth_comp_id"], "chain": row["auth_asym_id"],
            "resseq": int(row["auth_seq_id"]), "icode": icode,
            "x": float(row["Cartn_x"]), "y": float(row["Cartn_y"]), "z": float(row["Cartn_z"]),
            "occupancy": float(row["occupancy"]),
        })
    return {
        "atoms": atoms,
        "other_altlocs": [{"resseq": k[0], "resname": k[1], "states": sorted(v), "selected": "A"} for k, v in sorted(other.items())],
        "selected_rows": len(selected), "dropped_altloc_rows": dropped, "chain_rows": len(chain_rows),
    }


def parse_pdb_atoms(path: Path) -> list[dict[str, Any]]:
    atoms = []
    for line in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.startswith("ATOM") or len(line) < 54:
            continue
        name = line[12:16].strip()
        resname = line[17:20].strip()
        chain = line[21:22]
        resseq = int(line[22:26])
        element = line[76:78].strip() if len(line) >= 78 else ""
        if not element:
            element = re.sub(r"[^A-Za-z]", "", name)[:1]
        occupancy = float(line[54:60]) if len(line) >= 60 and line[54:60].strip() else None
        atoms.append({
            "name": name, "resname": resname, "chain": chain, "resseq": resseq,
            "x": float(line[30:38]), "y": float(line[38:46]), "z": float(line[46:54]),
            "occupancy": occupancy, "element": element.upper(),
        })
    return atoms


def parse_pqr_atoms(path: Path) -> list[dict[str, Any]]:
    atoms = []
    for line in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.startswith(("ATOM", "HETATM")) or len(line) < 54:
            continue
        name = line[12:16].strip()
        resname = line[17:20].strip()
        chain = line[21:22]
        resseq = int(line[22:26])
        element = re.sub(r"[^A-Za-z]", "", name)[:1].upper()
        atoms.append({"name": name, "resname": resname, "chain": chain, "resseq": resseq, "element": element,
                      "x": float(line[30:38]), "y": float(line[38:46]), "z": float(line[46:54])})
    return atoms


def parse_pdbqt_receptor_atoms(path: Path) -> list[dict[str, Any]]:
    atoms = []
    for line in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.startswith("ATOM"):
            continue
        tokens = line.split()
        if len(tokens) < 13:
            continue
        ad_type = tokens[12]
        atoms.append({
            "serial": int(tokens[1]), "name": tokens[2], "resname": tokens[3],
            "chain": tokens[4], "resseq": int(tokens[5]),
            "element": re.sub(r"[^A-Za-z]", "", tokens[2])[:1].upper(),
            "x": float(tokens[6]), "y": float(tokens[7]), "z": float(tokens[8]),
            "occupancy": line[54:60].strip() if len(line) >= 60 else "",
            "charge": tokens[11], "ad_type": ad_type,
            "heavy": not ad_type.strip().upper().startswith("H"),
        })
    return atoms


def parse_pdbqt_models(path: Path) -> list[dict[str, Any]]:
    lines = Path(path).read_text(encoding="utf-8", errors="replace").splitlines()
    models: list[dict[str, Any]] = []
    current: dict[str, Any] | None = None
    pending_map: dict[int, int] = {}
    pending_map_seen = False

    def apply_map_line(line: str, target: dict[str, Any] | None) -> None:
        nonlocal pending_map, pending_map_seen
        values = [int(token) for token in line.split()[3:]]
        if len(values) % 2 != 0:
            raise ValueError("odd REMARK INDEX MAP token count")
        pairs = list(zip(values[0::2], values[1::2]))
        if target is None:
            if not pending_map_seen:
                pending_map = {}
                pending_map_seen = True
            for input_idx, pdbqt_idx in pairs:
                if pdbqt_idx in pending_map and pending_map[pdbqt_idx] != input_idx:
                    raise ValueError("conflicting REMARK INDEX MAP entries")
                pending_map[pdbqt_idx] = input_idx
        else:
            for input_idx, pdbqt_idx in pairs:
                if pdbqt_idx in target["index_map"] and target["index_map"][pdbqt_idx] != input_idx:
                    raise ValueError("conflicting per-model REMARK INDEX MAP entries")
                target["index_map"][pdbqt_idx] = input_idx

    for line in lines:
        if line.startswith("MODEL"):
            if current is not None:
                models.append(current)
            current = {"score": None, "atoms": [], "index_map": dict(pending_map)}
            pending_map_seen = False
        elif line.startswith("REMARK INDEX MAP"):
            apply_map_line(line, current)
        elif line.startswith("REMARK VINA RESULT:") and current is not None:
            match = re.search(r"(-?\d+(?:\.\d+)?)", line.split("RESULT:", 1)[1])
            if match:
                current["score"] = float(match.group(1))
        elif line.startswith("ATOM") and current is not None:
            tokens = line.split()
            if len(tokens) >= 12:
                current["atoms"].append({
                    "serial": int(tokens[1]), "name": tokens[2],
                    "x": float(tokens[5]), "y": float(tokens[6]), "z": float(tokens[7]),
                    "ad_type": tokens[11],
                })
        elif line.startswith("ENDMDL") and current is not None:
            models.append(current)
            current = None
    if current is not None:
        models.append(current)
    return models


def parse_ligand_pdbqt_identity(path: Path) -> dict[str, Any]:
    index_map: dict[int, int] = {}
    atoms: list[dict[str, Any]] = []
    for line in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("REMARK INDEX MAP"):
            values = [int(token) for token in line.split()[3:]]
            if len(values) % 2 != 0:
                raise ValueError("odd ligand REMARK INDEX MAP token count")
            for input_idx, pdbqt_idx in zip(values[0::2], values[1::2]):
                if pdbqt_idx in index_map:
                    raise ValueError("duplicate ligand INDEX MAP pdbqt index")
                index_map[pdbqt_idx] = input_idx
        elif line.startswith("ATOM") or line.startswith("HETATM"):
            tokens = line.split()
            if len(tokens) < 12:
                raise ValueError("malformed ligand PDBQT atom line")
            atoms.append({"serial": int(tokens[1]), "name": tokens[2], "ad_type": tokens[11]})
    if not atoms or not index_map:
        raise ValueError("pinned ligand PDBQT lacks atoms or REMARK INDEX MAP")
    serials = [atom["serial"] for atom in atoms]
    if serials != list(range(1, len(atoms) + 1)):
        raise ValueError("pinned ligand PDBQT serials are not contiguous 1..N")
    if set(index_map) != set(serials):
        raise ValueError("pinned ligand INDEX MAP does not cover all ligand serials")
    return {"index_map": index_map, "atoms": atoms, "atom_count": len(atoms)}


def validate_pose_identity(model: dict[str, Any], identity: dict[str, Any], heavy_count: int) -> None:
    if model.get("index_map") != identity["index_map"]:
        raise ValueError("pose REMARK INDEX MAP does not match pinned native ligand PDBQT index map")
    expected_atoms = identity["atoms"]
    atoms = model.get("atoms", [])
    if len(atoms) != len(expected_atoms):
        raise ValueError(f"pose atom count mismatch vs pinned ligand: {len(atoms)} != {len(expected_atoms)}")
    for expected, actual in zip(expected_atoms, atoms):
        if actual.get("serial") != expected["serial"] or actual.get("name") != expected["name"] or actual.get("ad_type") != expected["ad_type"]:
            raise ValueError(f"pose atom identity/order/type mismatch at serial {expected['serial']}")
    heavy_indices = sorted(idx for idx in identity["index_map"].values() if idx <= heavy_count)
    if heavy_indices != list(range(1, heavy_count + 1)):
        raise ValueError("pinned ligand INDEX MAP does not map all reference heavy atoms uniquely 1..heavy_count")
    if len(set(identity["index_map"].values())) != len(identity["index_map"]):
        raise ValueError("pinned ligand INDEX MAP is not injective")


def pose_coords(model: dict[str, Any], heavy_count: int, identity: dict[str, Any] | None = None) -> dict[int, tuple[float, float, float]]:
    if identity is not None:
        validate_pose_identity(model, identity, heavy_count)
        index_map = identity["index_map"]
    else:
        index_map = model["index_map"]
    coords = {}
    seen_serials = set()
    for atom in model["atoms"]:
        serial = atom["serial"]
        if serial in seen_serials:
            raise ValueError("duplicate pose atom serial")
        seen_serials.add(serial)
        input_idx = index_map.get(serial)
        if input_idx is None:
            raise ValueError(f"pose atom serial missing from INDEX MAP: {serial}")
        if input_idx <= heavy_count:
            if input_idx - 1 in coords:
                raise ValueError("duplicate pose heavy atom mapping")
            coords[input_idx - 1] = (atom["x"], atom["y"], atom["z"])
    if len(coords) != heavy_count:
        raise ValueError(f"pose heavy atom count mismatch: {len(coords)} != {heavy_count}")
    return coords


def compute_mechanism_summary(modes: list[dict[str, Any]]) -> dict[str, Any]:
    contact_capable = [m for m in modes if int(m.get("required_contacts_recovered", -1)) == int(m.get("required_contacts_total", 6))]
    rmsd_capable = [m for m in modes if float(m.get("rmsd_heavy_symmetry_aware_angstrom", 1e9)) <= 2.0 + 1e-9]
    any_joint = any(bool(m.get("passes_wave28_acceptance")) for m in modes)
    any_all_six = bool(contact_capable)
    any_rmsd = bool(rmsd_capable)
    cc_rmsds = [float(m["rmsd_heavy_symmetry_aware_angstrom"]) for m in contact_capable]
    if any_joint:
        mechanism = "joint_pass"
    elif any_all_six:
        mechanism = "rmsd_above_2A_with_contact_capable_modes"
    elif any_rmsd:
        mechanism = "contacts_incomplete_with_rmsd_capable_modes"
    else:
        mechanism = "no_rmsd_le2_or_all_six_contacts_modes"
    return {
        "any_rmsd_le2": any_rmsd,
        "any_all_six_contacts": any_all_six,
        "any_joint": any_joint,
        "rmsd_capable_mode_count": len(rmsd_capable),
        "rmsd_capable_mode_indices": [int(m["mode_index"]) for m in rmsd_capable],
        "contact_capable_mode_count": len(contact_capable),
        "contact_capable_mode_indices": [int(m["mode_index"]) for m in contact_capable],
        "contact_capable_rmsd_range_angstrom": [min(cc_rmsds), max(cc_rmsds)] if cc_rmsds else None,
        "contact_capable_rmsd_min_angstrom": min(cc_rmsds) if cc_rmsds else None,
        "contact_capable_rmsd_max_angstrom": max(cc_rmsds) if cc_rmsds else None,
        "failure_mechanism": mechanism,
    }


def reference_geometry(policy: dict[str, Any], repo_root: Path, trusted: dict[str, Any]) -> dict[str, Any]:
    meta = strict_json_load(repo_root / policy["native_control"]["reference_json"])
    if trusted.get("synthetic"):
        atoms = meta["atoms"]
        coords = [(float(a["xyz"][0]), float(a["xyz"][1]), float(a["xyz"][2])) for a in atoms]
        names = {i: a["atom"] for i, a in enumerate(atoms)}
        return {"coords": coords, "atom_name_to_index": {n: i for i, n in names.items()}, "automorphisms": [tuple(range(len(coords)))], "heavy_atom_count": len(coords)}
    try:
        from rdkit import Chem
    except Exception as exc:
        raise RuntimeError(f"RDKit unavailable for production reference geometry: {type(exc).__name__}: {exc}")
    sdf_path = repo_root / policy["native_control"]["reference_sdf"]
    mol = Chem.SDMolSupplier(str(sdf_path), removeHs=False)[0]
    if mol is None:
        raise ValueError(f"cannot read reference SDF: {sdf_path}")
    conf = mol.GetConformer()
    coords = [(conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z) for i in range(mol.GetNumAtoms())]
    names = {}
    for index, point in enumerate(coords):
        matches = [item["atom"] for item in meta["atoms"] if math.dist(point, item["xyz"]) < 1e-4]
        if len(matches) != 1:
            raise ValueError(f"reference atom mapping failed: {index}")
        names[index] = matches[0]
    return {"coords": coords, "atom_name_to_index": {n: i for i, n in names.items()}, "automorphisms": [tuple(m) for m in mol.GetSubstructMatches(mol, uniquify=False, useChirality=True)], "heavy_atom_count": mol.GetNumAtoms()}


def receptor_coords_from_file(path: Path) -> dict[tuple[int, str, str], tuple[float, float, float]]:
    coords = {}
    for atom in parse_pdbqt_receptor_atoms(path):
        if atom["chain"] == "A" and atom["heavy"]:
            coords[(atom["resseq"], atom["resname"], atom["name"])] = (atom["x"], atom["y"], atom["z"])
    return coords


def state_native_contacts(contact_report: dict[str, Any], state: str) -> list[dict[str, Any]]:
    if state not in STATES:
        raise ValueError(f"unexpected 7D5B state for native contacts: {state!r}")
    ile_alt, thr_alt = state[0], state[1]
    sets = contact_report["native_contact_sets"]
    base = [
        c for c in sets["A"]
        if (str(c["receptor"].get("resname")), str(c["receptor"].get("resseq"))) not in {("ILE", "134"), ("THR", "245")}
    ]
    ile_contacts = [
        c for c in sets[ile_alt]
        if (str(c["receptor"].get("resname")), str(c["receptor"].get("resseq"))) == ("ILE", "134")
    ]
    thr_contacts = [
        c for c in sets[thr_alt]
        if (str(c["receptor"].get("resname")), str(c["receptor"].get("resseq"))) == ("THR", "245")
    ]
    return base + ile_contacts + thr_contacts


def recompute_mode(ref, model, receptor_coords, contact_report, mode_index: int, ligand_identity: dict[str, Any] | None = None, *, state: str = "AA") -> dict[str, Any]:
    coords = pose_coords(model, ref["heavy_atom_count"], ligand_identity)
    best_r = float("inf")
    for perm in ref["automorphisms"]:
        total = 0.0
        for index, point in enumerate(ref["coords"]):
            other = coords[perm[index]]
            total += (point[0] - other[0]) ** 2 + (point[1] - other[1]) ** 2 + (point[2] - other[2]) ** 2
        best_r = min(best_r, math.sqrt(total / len(ref["coords"])))
    required = contact_report["required_catalytic_contacts"]
    native = state_native_contacts(contact_report, state)
    best_required, best_details, best_native = -1, [], -1
    for perm in ref["automorphisms"]:
        details, count = [], 0
        for contact in required:
            rec = contact["receptor"]
            key = (int(rec["resseq"]), rec["resname"], rec["atom"])
            if key not in receptor_coords:
                raise ValueError(f"required receptor atom missing: {rec}")
            pose_index = perm[ref["atom_name_to_index"][contact["ligand_atom"]]]
            distance = math.dist(receptor_coords[key], coords[pose_index])
            cutoff = float(contact["recovery_cutoff_angstrom"])
            ok = distance <= cutoff + 1e-9
            count += int(ok)
            details.append({"receptor": f"{rec['resname']}:{rec['resseq']}:{rec['atom']}", "ligand_atom": contact["ligand_atom"], "distance_angstrom": round(distance, 4), "cutoff_angstrom": cutoff, "recovered": ok})
        if count > best_required:
            best_required, best_details = count, details
        native_count = 0
        for contact in native:
            rec = contact["receptor"]
            key = (int(rec["resseq"]), rec["resname"], rec["atom"])
            if key in receptor_coords:
                pose_index = perm[ref["atom_name_to_index"][contact["ligand_atom"]]]
                if math.dist(receptor_coords[key], coords[pose_index]) <= 4.5 + 1e-9:
                    native_count += 1
        best_native = max(best_native, native_count)
    passing = best_r <= 2.0 + 1e-9 and best_required == 6 and all(float(d["cutoff_angstrom"]) == 4.0 for d in best_details)
    return {
        "mode_index": mode_index, "vina_score_kcal_per_mol": model.get("score"),
        "rmsd_heavy_symmetry_aware_angstrom": round(best_r, 4),
        "required_contacts_recovered": best_required, "required_contacts_total": len(required),
        "required_contact_details": best_details,
        "asp48_od1_details": [d for d in best_details if d["receptor"] == "ASP:48:OD1"],
        "native_contacts_recovered": best_native, "native_contacts_total": len(native),
        "passes_wave28_acceptance": passing,
    }


def parse_usage_text(text: str) -> dict[str, Any]:
    balances = re.findall(r"Current balance:\s*([0-9]+(?:\.[0-9]+)?)", text)
    rates = re.findall(r"Usage rate:\s*([0-9]+(?:\.[0-9]+)?)/hr", text)
    actives = re.findall(r"Active assignments:\s*([0-9]+)", text)
    if not (len(balances) == len(rates) == len(actives) == 1):
        raise ValueError("raw usage text is missing or ambiguous")
    allowed = (
        re.compile(r"^Current balance:\s*[0-9]+(?:\.[0-9]+)? compute units$"),
        re.compile(r"^Usage rate:\s*[0-9]+(?:\.[0-9]+)?/hr$"),
        re.compile(r"^Active assignments:\s*[0-9]+$"),
    )
    for line in text.splitlines():
        stripped = line.strip()
        if not stripped:
            continue
        if not any(pattern.match(stripped) for pattern in allowed):
            raise ValueError(f"raw usage contains unexpected content line: {stripped[:60]!r}")
    return {"balance_compute_units": float(balances[0]), "usage_rate_per_hour": float(rates[0]), "active_assignments": int(actives[0])}

def _check_policy(policy: dict[str, Any], trusted: dict[str, Any], errors: list[str]) -> None:
    if policy.get("schema") != "reversible-iris-color-change/bace-wave28-four-state-control-policy/1" or policy.get("wave") != 28:
        errors.append("policy: unexpected wave28 schema/wave")
    if policy.get("branch") != "wave28-four-state-control-2026-12-25" or policy.get("base_commit") != "349ea3a7a6a2459c4b684a8e8eea1c677beb0024":
        errors.append("policy: branch/base commit mismatch")
    if policy.get("authorization", {}).get("caps_compute_units") != EXPECTED_CAPS:
        errors.append("policy: budget caps mismatch")
    authorization = policy.get("authorization", {})
    starting_usage = authorization.get("starting_usage", {})
    if starting_usage.get("balance_compute_units") != TRUSTED_START_BALANCE:
        errors.append(f"policy: fresh rebaseline starting balance must be {TRUSTED_START_BALANCE}")
    if starting_usage.get("active_assignments") != 0:
        errors.append("policy: fresh rebaseline starting active assignments must be 0")
    if authorization.get("wave27_observed_usage_is_not_forecast") is not True:
        errors.append("policy: Wave27 observed usage forecast boundary missing")
    external = authorization.get("external_unattributed_readings", [])
    expected_external = [
        (2233.85, "EXTERNAL_UNATTRIBUTED_NOT_WAVE28"),
        (2217.96, "EXTERNAL_UNATTRIBUTED_NOT_WAVE28"),
        (2217.78, "EXTERNAL_UNATTRIBUTED_NOT_WAVE28"),
    ]
    if [(item.get("balance_compute_units"), item.get("disposition")) for item in external] != expected_external:
        errors.append("policy: external unattributed readings/dispositions mismatch")
    if authorization.get("external_unattributed_usage_compute_units") != 16.07 or authorization.get(
        "external_unattributed_usage_excluded_from_wave28_caps"
    ) is not True:
        errors.append("policy: external unattributed usage exclusion mismatch")
    rebaseline = authorization.get("rebaseline", {})
    if (
        rebaseline.get("authorized_by_owner") is not True
        or rebaseline.get("caps_unchanged") is not True
        or rebaseline.get("external_unattributed_usage_compute_units") != 16.07
        or rebaseline.get("external_unattributed_usage_excluded") is not True
        or rebaseline.get("fresh_start_balance_compute_units") != TRUSTED_START_BALANCE
        or rebaseline.get("previous_start_balance_compute_units") != 2233.85
    ):
        errors.append("policy: rebaseline block mismatch")
    if policy.get("native_control", {}).get("vina") != EXPECTED_VINA:
        errors.append("policy: Vina settings relaxation or mismatch")
    acc = policy.get("native_control", {}).get("acceptance", {})
    for key, expected in {
        "rmsd_max_angstrom": 2.0, "contact_cutoff_angstrom": 4.0,
        "required_catalytic_contacts_per_state": 6, "cutoff_relaxation_allowed": False,
        "seed_relaxation_allowed": False, "posthoc_filtering_allowed": False,
        "all_produced_modes_retained": True, "per_state_all_four_seeds_required": True,
    }.items():
        if acc.get(key) != expected:
            errors.append(f"policy: acceptance setting mismatch: {key}")
    if policy.get("native_control", {}).get("seeds") != list(SEEDS):
        errors.append("policy: seed list mismatch")
    chunks = policy.get("native_control", {}).get("chunking", {})
    if chunks.get("new_run_count") != 12 or chunks.get("reused_aa_run_count") != 4 or chunks.get("total_runs") != 16:
        errors.append("policy: chunking run counts mismatch")
    if [c.get("state") for c in chunks.get("chunks", [])] != ["AB", "BA", "BB"] or any(c.get("seeds") != list(SEEDS) for c in chunks.get("chunks", [])):
        errors.append("policy: chunk state/seed layout mismatch")
    states_doc = policy.get("native_control", {}).get("states", {})
    expected_states = {
        "AA": {"compositions": {"ILE134_altloc": "A", "THR245_altloc": "A"}, "reused_from_wave27": True},
        "AB": {"compositions": {"ILE134_altloc": "A", "THR245_altloc": "B"}, "reused_from_wave27": False},
        "BA": {"compositions": {"ILE134_altloc": "B", "THR245_altloc": "A"}, "reused_from_wave27": False},
        "BB": {"compositions": {"ILE134_altloc": "B", "THR245_altloc": "B"}, "reused_from_wave27": False},
    }
    if states_doc != expected_states:
        errors.append("policy: four-state composition/reuse map mismatch")
    for section_name in ("claims", "scope", "labels", "selectors"):
        section = policy.get(section_name, {})
        for legacy in ("generated_coordinates", "sidechain_invention", "coordinate_generation"):
            if legacy in section:
                errors.append(f"policy: contradictory global no-coordinate claim in {section_name}: {legacy}")
    for key in (
        "native_gate_cleared", "candidate_promotion_allowed", "candidate_docking_performed",
        "clinical_claim", "human_use_claim", "animal_ready", "affinity_or_selectivity_claim",
        "iris_efficacy_or_safety_claim", "vina_score_is_measured_affinity",
        "local_altloc_selector_generated_coordinates", "local_altloc_selector_sidechain_invention",
        "local_altloc_selector_coordinate_generation", "altloc_union", "altloc_averaging",
        "candidate_2_pow_15_generation",
    ):
        if policy.get("claims", {}).get(key) is not False:
            errors.append(f"policy: claim must be false: {key}")
    for key in (
        "wave22_candidate_results_are_diagnostic", "combinations_are_not_observed_global_conformers",
        "waters_excluded", "ph7_single_protonation", "occupancy_rewritten_by_preparation",
        "pdb2pqr_meeko_repairs_recorded", "state_receptor_construction_performed",
        "pdb2pqr_coordinate_rebuilding_performed", "pdb2pqr_rebuilt_missing_heavy_atoms_recorded",
        "pdb2pqr_moved_retained_heavy_atoms_recorded", "preparation_repairs_disclosed",
    ):
        if policy.get("claims", {}).get(key) is not True:
            errors.append(f"policy: claim must be true: {key}")
    scope = policy.get("scope", {})
    if scope.get("local_altloc_selector_sidechain_invention") is not False or scope.get("local_altloc_selector_coordinate_generation") is not False:
        errors.append("policy: local selector coordinate-scope claims mismatch")
    if scope.get("preparation_pdb2pqr_rebuilds_missing_heavy_atoms") is not True or scope.get("preparation_pdb2pqr_moves_retained_heavy_atoms") is not True:
        errors.append("policy: PDB2PQR preparation repair scope disclosure missing")
    prep = policy.get("preparation", {})
    disclosure = prep.get("repairs_disclosure", {})
    disclosure_counts = (1, 1, 1) if trusted.get("synthetic") else (55, 6, 1)
    for key, expected in {
        "local_altloc_selector_generated_coordinates": False,
        "local_altloc_selector_sidechain_invention": False,
        "pdb2pqr_coordinate_rebuilding_performed": True,
        "pdb2pqr_rebuilt_missing_heavy_atom_count_excluding_oxt": disclosure_counts[0],
        "pdb2pqr_moved_retained_heavy_atom_count_gt_0.001A": disclosure_counts[1],
        "pdb2pqr_added_oxt_count": disclosure_counts[2],
    }.items():
        if disclosure.get(key) != expected:
            errors.append(f"policy: PDB2PQR repair disclosure mismatch: {key}")
    if "no_generated_sidechain_coordinates" in prep or "pdb2pqr_rebuilt_atoms_are_proxy_repairs_only" in prep:
        errors.append("policy: legacy contradictory preparation repair flag present")
    labels = policy.get("labels", {})
    if labels.get("local_altloc_selector_coordinate_generation") is not False or labels.get("local_altloc_selector_sidechain_invention") is not False or labels.get("pdb2pqr_coordinate_rebuilding_performed") is not True or labels.get("preparation_repairs_disclosed") is not True:
        errors.append("policy: labels scoped coordinate/preparation claims mismatch")
    selectors_policy = policy.get("selectors", {})
    if selectors_policy.get("local_altloc_selector_generated_coordinates") is not False or selectors_policy.get("local_altloc_selector_sidechain_invention") is not False or selectors_policy.get("local_altloc_selector_coordinate_generation") is not False:
        errors.append("policy: selectors scoped coordinate claims mismatch")
    if prep.get("pdb2pqr_version") != "3.8.0" or prep.get("pdb2pqr_wheel_sha256") != "e4bb6a51bd40faaf3a9c012c2a5057cb4e0afbb927c7e6706852172d115a253e":
        errors.append("policy: PDB2PQR pin mismatch")
    if prep.get("pdb2pqr_arguments") != ["--ff=PARSE", "--with-ph=7.0", "--keep-chain", "--pdb-output"]:
        errors.append("policy: PDB2PQR arguments mismatch")
    if prep.get("meeko_version") != "0.8.0" or prep.get("meeko_command") != ["mk_prepare_receptor.py", "--read_pdb", "<hydrogenated_pdb>", "-o", "<receptor_prefix>", "-p"]:
        errors.append("policy: Meeko pin/command mismatch")
    if prep.get("local_atom_preservation", {}).get("max_displacement_angstrom") != 0.001 or prep.get("local_atom_preservation", {}).get("no_local_atom_missing") is not True:
        errors.append("policy: local atom preservation threshold mismatch")
    if policy.get("inputs", {}).get("wave27_aa_receptor", {}).get("sha256") != trusted["aa_receptor"] or policy.get("reuse_wave27_aa", {}).get("bound_receptor_sha256") != trusted["aa_receptor"]:
        errors.append("policy: AA receptor hash/binding mismatch")
    real_hashes = {
        ("ILE", "A"): "d994461bfce817adb1d14bd7156cb6d56d0f90c4c69e931a7f267ae32f011690",
        ("ILE", "B"): "e0599ed6edbf2e72a6e37a529689ba53e9f5b4923118f5642b2bb4e718da3e54",
        ("THR", "A"): "49e9ca7bfa26b6f2191cc5b93ec0563fbeaf7107aede8063f4440d780feb4a66",
        ("THR", "B"): "01cdc7aa1f43d2fb3480965de087abe148b0b7e846507514ed9ed641f847a9fd",
    }
    if not trusted.get("synthetic"):
        for variable in policy.get("selectors", {}).get("variable_residues", []):
            for alt in ("A", "B"):
                if variable.get("altloc_coordinate_sha256", {}).get(alt) != real_hashes[(variable["auth_resname"], alt)]:
                    errors.append(f"policy: state coordinate hash mismatch {variable.get('id')}:{alt}")


def _verify_prep(state, prep_dir, prep_record, policy, repo_root, trusted, errors, expected_pdbqt_sha=None, aa_baseline=None, *, cif_rows=None, contact_report=None):
    raw_cif = repo_root / policy["inputs"]["raw_cif_7D5B"]["path"]
    counts = trusted.get("selection_counts", DEFAULT_SELECTION_COUNTS)
    try:
        expected = expected_selection(raw_cif, state, counts, cif_rows=cif_rows)
    except Exception as exc:
        errors.append(f"{state}: raw CIF selection validation failed: {exc}")
        return {}
    input_pdb = prep_dir / f"7D5B_{state}_selected_input.pdb"
    h_pdb = prep_dir / f"7D5B_{state}_hydrogenated.pdb"
    pqr_path = prep_dir / f"7D5B_{state}.pqr"
    pdbqt_path = prep_dir / f"7D5B_{state}.pdbqt"
    if not input_pdb.is_file():
        errors.append(f"{state}: selected input PDB missing")
        return {}
    for path, label in ((h_pdb, "hydrogenated PDB"), (pqr_path, "PQR"), (pdbqt_path, "receptor PDBQT")):
        if not path.is_file() or path.stat().st_size == 0:
            errors.append(f"{state}: {label} missing or empty")
    if not h_pdb.is_file() or not pqr_path.is_file() or not pdbqt_path.is_file():
        return {}
    selected_atoms = parse_pdb_atoms(input_pdb)
    expected_list = expected["atoms"]
    if [(a["resseq"], a["resname"], a["name"]) for a in selected_atoms] != [(a["resseq"], a["resname"], a["name"]) for a in expected_list]:
        errors.append(f"{state}: selected input atoms do not match exact raw CIF state selection (state swap/union/averaging)")
        return {}
    for actual, exp in zip(selected_atoms, expected_list):
        if actual["chain"] != "A" or actual["element"] != exp["element"]:
            errors.append(f"{state}: selected input atom identity mismatch: {actual['resseq']}:{actual['name']}")
            break
        if math.dist((actual["x"], actual["y"], actual["z"]), (exp["x"], exp["y"], exp["z"])) > 0.0006:
            errors.append(f"{state}: selected input coordinate mismatch vs raw CIF for {actual['resname']}:{actual['resseq']}:{actual['name']}")
            break
        if actual["occupancy"] is None or abs(float(actual["occupancy"]) - exp["occupancy"]) > 1e-6:
            errors.append(f"{state}: selected input occupancy promotion/mismatch for {actual['resname']}:{actual['resseq']}:{actual['name']}")
            break
    if prep_record.get("altloc_composition") != expected_altloc_composition(state):
        errors.append(f"{state}: altloc_composition labels mismatch: {prep_record.get('altloc_composition')}")
    local_input = [a for a in selected_atoms if a["resseq"] in (134, 245) and a["resname"] in ("ILE", "THR")]
    if len(local_input) != counts["local_heavy_atoms"]:
        errors.append(f"{state}: local variable heavy atom count {len(local_input)} != {counts['local_heavy_atoms']}")
    h_atoms = parse_pdb_atoms(h_pdb)
    pqr_atoms = parse_pqr_atoms(pqr_path)
    input_heavy_list = [(a["resseq"], a["resname"], a["name"]) for a in selected_atoms if a["element"] != "H"]
    h_heavy_list = [(a["resseq"], a["resname"], a["name"]) for a in h_atoms if a["element"] != "H"]
    pdbqt_atoms = parse_pdbqt_receptor_atoms(pdbqt_path)
    pdbqt_heavy_list = [(a["resseq"], a["resname"], a["name"]) for a in pdbqt_atoms if a["heavy"]]
    if len(input_heavy_list) != len(set(input_heavy_list)):
        errors.append(f"{state}: duplicate selected input heavy atom keys")
    if len(h_heavy_list) != len(set(h_heavy_list)):
        errors.append(f"{state}: duplicate hydrogenated heavy atom keys")
    if len(pdbqt_heavy_list) != len(set(pdbqt_heavy_list)):
        errors.append(f"{state}: duplicate receptor PDBQT heavy atom keys")
    input_heavy = {(a["resseq"], a["resname"], a["name"]): a for a in selected_atoms if a["element"] != "H"}
    h_heavy = {(a["resseq"], a["resname"], a["name"]): a for a in h_atoms if a["element"] != "H"}
    pdbqt_heavy = {(a["resseq"], a["resname"], a["name"]): a for a in pdbqt_atoms if a["heavy"]}
    missing_h = sorted(set(input_heavy) - set(h_heavy))
    missing_pdbqt = sorted(set(input_heavy) - set(pdbqt_heavy))
    if missing_h:
        errors.append(f"{state}: selected heavy atoms missing after PDB2PQR: {len(missing_h)} e.g. {missing_h[:3]}")
    if missing_pdbqt:
        errors.append(f"{state}: selected heavy atoms missing from receptor PDBQT: {len(missing_pdbqt)} e.g. {missing_pdbqt[:3]}")
    if set(h_heavy) != set(pdbqt_heavy):
        errors.append(f"{state}: hydrogenated heavy atom set differs from receptor PDBQT heavy atom set")
    moved_retained = []
    rebuilt_missing = []
    added_oxt = []
    hydrogen_count = 0
    for atom in h_atoms:
        key = (atom["resseq"], atom["resname"], atom["name"])
        if atom["element"] == "H":
            hydrogen_count += 1
            continue
        if key in input_heavy:
            d = math.dist((input_heavy[key]["x"], input_heavy[key]["y"], input_heavy[key]["z"]), (atom["x"], atom["y"], atom["z"]))
            if d > 0.001 + 1e-9:
                moved_retained.append({
                    "resname": key[1], "resseq": key[0], "atom": key[2],
                    "displacement_angstrom": round(d, 4),
                    "selected_input_xyz": [input_heavy[key]["x"], input_heavy[key]["y"], input_heavy[key]["z"]],
                    "pdb2pqr_xyz": [atom["x"], atom["y"], atom["z"]],
                })
        elif key[2] == "OXT":
            added_oxt.append(f"{key[1]}:{key[0]}:{key[2]}")
        else:
            rebuilt_missing.append({"resname": key[1], "resseq": key[0], "atom": key[2], "count": 1})
    moved_retained.sort(key=lambda item: (-item["displacement_angstrom"], item["resseq"], item["atom"]))
    rebuilt_missing.sort(key=lambda item: (item["resseq"], item["atom"]))
    added_oxt.sort()
    if len(h_heavy) != len(input_heavy) + len(rebuilt_missing) + len(added_oxt):
        errors.append(f"{state}: hydrogenated heavy atom inventory does not equal selected + rebuilt + OXT")
    local_displacements = []
    for key in sorted(k for k in input_heavy if k[0] in (134, 245) and k[1] in ("ILE", "THR")):
        if key not in h_heavy:
            errors.append(f"{state}: local atom missing after PDB2PQR: {key}")
            continue
        d = math.dist((input_heavy[key]["x"], input_heavy[key]["y"], input_heavy[key]["z"]), (h_heavy[key]["x"], h_heavy[key]["y"], h_heavy[key]["z"]))
        if d > 0.001 + 1e-9:
            errors.append(f"{state}: local atom moved by PDB2PQR beyond 0.001 A: {key}: {d:.6f}")
        local_displacements.append(d)
        if key not in pdbqt_heavy:
            errors.append(f"{state}: local atom missing from receptor PDBQT: {key}")
            continue
        d2 = math.dist((h_heavy[key]["x"], h_heavy[key]["y"], h_heavy[key]["z"]), (pdbqt_heavy[key]["x"], pdbqt_heavy[key]["y"], pdbqt_heavy[key]["z"]))
        if d2 > 0.001 + 1e-9:
            errors.append(f"{state}: local atom moved in receptor PDBQT beyond 0.001 A: {key}: {d2:.6f}")
    if contact_report is None:
        contact_report = strict_json_load(repo_root / policy["inputs"]["native_contact_report_7D5B"]["path"])
    unique_contact_keys = set()
    for contact in contact_report["required_catalytic_contacts"]:
        rec = contact["receptor"]
        key = (int(rec["resseq"]), rec["resname"], rec["atom"])
        unique_contact_keys.add(key)
        for label, mapping in (("selected input", input_heavy), ("hydrogenated PDB", h_heavy), ("receptor PDBQT", pdbqt_heavy)):
            if key not in mapping:
                errors.append(f"{state}: required contact receptor atom missing from {label}: {key}")
        if key not in input_heavy or key not in h_heavy or key not in pdbqt_heavy:
            continue
        d_ih = math.dist((input_heavy[key]["x"], input_heavy[key]["y"], input_heavy[key]["z"]), (h_heavy[key]["x"], h_heavy[key]["y"], h_heavy[key]["z"]))
        if d_ih > 0.001 + 1e-9:
            errors.append(f"{state}: contact atom moved between selected input and hydrogenated PDB beyond 0.001 A: {key}: {d_ih:.6f}")
        d_hp = math.dist((h_heavy[key]["x"], h_heavy[key]["y"], h_heavy[key]["z"]), (pdbqt_heavy[key]["x"], pdbqt_heavy[key]["y"], pdbqt_heavy[key]["z"]))
        if d_hp > 0.001 + 1e-9:
            errors.append(f"{state}: contact atom moved between hydrogenated PDB and receptor PDBQT beyond 0.001 A: {key}: {d_hp:.6f}")
    for log_name, tokens in (
        (f"7D5B_{state}_pdb2pqr.log", ["--ff=PARSE", "--with-ph=7.0", "--keep-chain", "--pdb-output", "EXIT_CODE: 0"]),
        (f"7D5B_{state}_meeko.log", ["--read_pdb", "-p", "EXIT_CODE: 0"]),
    ):
        log_path = prep_dir / log_name
        if not log_path.is_file():
            errors.append(f"{state}: preparation log missing: {log_name}")
        else:
            text = log_path.read_text(encoding="utf-8", errors="replace")
            for token in tokens:
                if token not in text:
                    errors.append(f"{state}: preparation log missing token {token}: {log_name}")
    files_record = prep_record.get("files", {})
    for logical, item in files_record.items():
        filename = item.get("filename")
        try:
            fpath = safe_relative_path(prep_dir, filename, bare_filename=True, label=f"prep_file:{logical}")
        except ValueError as exc:
            errors.append(f"{state}: unsafe preparation filename for {logical}: {exc}")
            continue
        if not fpath.is_file():
            errors.append(f"{state}: preparation file missing from archive: {logical}")
            continue
        if sha256_file(fpath) != item.get("sha256") or fpath.stat().st_size != item.get("bytes"):
            errors.append(f"{state}: preparation file hash mismatch: {filename}")
    for key in ("selected_input_pdb", "hydrogenated_pdb", "pqr", "receptor_pdbqt"):
        if key not in files_record:
            errors.append(f"{state}: preparation file record missing: {key}")
    actual_pdbqt_sha = sha256_file(pdbqt_path)
    if prep_record.get("receptor_pdbqt_sha256") != actual_pdbqt_sha:
        errors.append(f"{state}: receptor PDBQT hash record mismatch")
    if expected_pdbqt_sha is not None and actual_pdbqt_sha != expected_pdbqt_sha:
        errors.append(f"{state}: AA rebuilt receptor PDBQT is not byte-identical to pinned hash")
    # Preparation repair disclosure and ledger validation.
    rep = prep_record.get("repairs", {})
    for legacy in ("pdb2pqr_rebuilt_atoms_are_proxy_repairs_only", "no_generated_sidechain_coordinates"):
        if legacy in rep:
            errors.append(f"{state}: legacy contradictory preparation flag present in summary repairs: {legacy}")
    expected_rep_flags = {
        "local_altloc_selector_generated_coordinates": False,
        "local_altloc_selector_sidechain_invention": False,
        "pdb2pqr_coordinate_rebuilding_performed": True,
        "preparation_repairs_disclosed": True,
    }
    for k, expected_v in expected_rep_flags.items():
        if rep.get(k) is not expected_v:
            errors.append(f"{state}: preparation repair disclosure flag mismatch: {k}={rep.get(k)!r}")
    if rep.get("rebuilt_missing_heavy_atom_count_excluding_oxt") != len(rebuilt_missing) or rep.get("moved_retained_heavy_atom_count_gt_0.001A") != len(moved_retained) or rep.get("added_oxt_count") != len(added_oxt) or rep.get("hydrogen_count") != hydrogen_count:
        errors.append(f"{state}: preparation repair counts mismatch")
    if rep.get("rebuilt_missing_heavy_atoms") != rebuilt_missing:
        errors.append(f"{state}: preparation rebuilt missing heavy atom list mismatch")
    if rep.get("moved_retained_heavy_atoms") != moved_retained:
        errors.append(f"{state}: preparation moved retained heavy atom list mismatch")
    if sorted(rep.get("added_oxt", [])) != added_oxt:
        errors.append(f"{state}: preparation added OXT list mismatch")
    disclosure = policy.get("preparation", {}).get("repairs_disclosure", {})
    if disclosure.get("pdb2pqr_rebuilt_missing_heavy_atom_count_excluding_oxt") != len(rebuilt_missing) or disclosure.get("pdb2pqr_moved_retained_heavy_atom_count_gt_0.001A") != len(moved_retained) or disclosure.get("pdb2pqr_added_oxt_count") != len(added_oxt):
        errors.append(f"{state}: policy PDB2PQR repair disclosure counts do not match prepared receptor")
    origin_path = prep_dir / f"7D5B_{state}_atom_origin_ledger.json"
    rebuilt_path = prep_dir / f"7D5B_{state}_rebuilt_atoms_ledger.json"
    occupancy_path = prep_dir / f"7D5B_{state}_occupancy_ledger.json"
    for path, label in ((origin_path, "atom-origin ledger"), (rebuilt_path, "rebuilt-atoms ledger"), (occupancy_path, "occupancy ledger")):
        if not path.is_file():
            errors.append(f"{state}: {label} missing")
    if origin_path.is_file():
        ledger = strict_json_load(origin_path)
        if ledger.get("schema") != "reversible-iris-color-change/bace-wave28-atom-origin-ledger/1" or ledger.get("state") != state:
            errors.append(f"{state}: atom-origin ledger schema/state mismatch")
        if ledger.get("selected_input_heavy_atom_count") != len(input_heavy) or ledger.get("hydrogenated_heavy_atom_count") != len(h_heavy) or ledger.get("pdb2pqr_hydrogen_count") != hydrogen_count:
            errors.append(f"{state}: atom-origin ledger counts mismatch")
        if ledger.get("receptor_pdbqt_atom_count") != len(pdbqt_atoms) or ledger.get("receptor_pdbqt_heavy_atom_count") != len(pdbqt_heavy):
            errors.append(f"{state}: atom-origin ledger PDBQT count mismatch")
        oc = ledger.get("origin_counts", {})
        if oc.get("deposited_selected_moved") != len(moved_retained) or oc.get("pdb2pqr_rebuilt_missing_heavy") != len(rebuilt_missing) or oc.get("pdb2pqr_added_oxt") != len(added_oxt):
            errors.append(f"{state}: atom-origin ledger repair counts mismatch")
        ld = ledger.get("local_variable_preservation", [])
        if len(ld) != counts["local_heavy_atoms"] or any(item.get("survives_within_0.001A") is not True for item in ld):
            errors.append(f"{state}: atom-origin ledger local preservation mismatch")
        if len(ledger.get("required_contact_atoms", [])) != 6:
            errors.append(f"{state}: atom-origin ledger required contact atom count mismatch")
        if len(ledger.get("atoms", [])) != len(h_atoms):
            errors.append(f"{state}: atom-origin ledger atom inventory mismatch")
    if rebuilt_path.is_file():
        ledger = strict_json_load(rebuilt_path)
        if ledger.get("schema") != "reversible-iris-color-change/bace-wave28-rebuilt-atoms-ledger/1" or ledger.get("state") != state:
            errors.append(f"{state}: rebuilt ledger schema/state mismatch")
        if ledger.get("pdb2pqr_rebuilt_missing_heavy_atom_count_excluding_oxt") != len(rebuilt_missing) or ledger.get("pdb2pqr_added_oxt_count") != len(added_oxt) or ledger.get("pdb2pqr_hydrogen_count") != hydrogen_count:
            errors.append(f"{state}: rebuilt ledger repair counts mismatch")
        if ledger.get("pdb2pqr_moved_retained_heavy_atom_count_gt_0.001A") != len(moved_retained):
            errors.append(f"{state}: rebuilt ledger moved count mismatch")
        if ledger.get("pdb2pqr_rebuilt_missing_heavy_atoms") != rebuilt_missing:
            errors.append(f"{state}: rebuilt ledger rebuilt-atom list substitution/mismatch")
        if ledger.get("pdb2pqr_moved_retained_heavy_atoms") != moved_retained:
            errors.append(f"{state}: rebuilt ledger moved-atom list substitution/mismatch")
        if ledger.get("local_altloc_selector_generated_coordinates") is not False or ledger.get("local_altloc_selector_sidechain_invention") is not False or ledger.get("pdb2pqr_coordinate_rebuilding_performed") is not True:
            errors.append(f"{state}: rebuilt ledger scoped local-selector/PDB2PQR repair flags mismatch")
        for legacy in ("no_generated_sidechain_coordinates", "pdb2pqr_rebuilt_atoms_are_proxy_repairs_only"):
            if legacy in ledger:
                errors.append(f"{state}: rebuilt ledger contains legacy contradictory flag: {legacy}")
    if occupancy_path.is_file():
        ledger = strict_json_load(occupancy_path)
        if ledger.get("schema") != "reversible-iris-color-change/bace-wave28-occupancy-ledger/1" or ledger.get("state") != state:
            errors.append(f"{state}: occupancy ledger schema/state mismatch")
        if ledger.get("occupancy_rewritten_by_preparation") is not True or ledger.get("occupancy_promotion") is not False:
            errors.append(f"{state}: occupancy ledger rewrite/promotion boundary mismatch")
        if ledger.get("selected_input_unique_occupancies") != sorted({round(a["occupancy"], 4) for a in selected_atoms if a["occupancy"] is not None}):
            errors.append(f"{state}: occupancy ledger selected-input occupancy mismatch")
        if ledger.get("hydrogenated_pdb_unique_occupancies") != sorted({round(a["occupancy"], 4) for a in h_atoms if a["occupancy"] is not None}):
            errors.append(f"{state}: occupancy ledger hydrogenated occupancy mismatch")
        if ledger.get("receptor_pdbqt_unique_occupancies") != sorted({atom["occupancy"] for atom in pdbqt_atoms}):
            errors.append(f"{state}: occupancy ledger PDBQT occupancy mismatch")
        li = ledger.get("local_selected_input_occupancies", {})
        lp = ledger.get("local_pdbqt_occupancies", {})
        if len(li) != counts["local_heavy_atoms"] or any(abs(float(v) - 0.5) > 1e-6 for v in li.values()):
            errors.append(f"{state}: occupancy ledger local selected occupancy promotion or mismatch")
        if len(lp) != counts["local_heavy_atoms"] or any(abs(float(v) - 1.0) > 1e-6 for v in lp.values()):
            errors.append(f"{state}: occupancy ledger local PDBQT rewrite mismatch")
    pres = prep_record.get("local_atom_preservation", {})
    if pres.get("all_local_atoms_present") is not True or pres.get("moved_or_missing") is not False or pres.get("local_heavy_atom_count") != counts["local_heavy_atoms"]:
        errors.append(f"{state}: preparation local atom preservation summary failure")
    occ = prep_record.get("occupancy", {})
    if occ.get("occupancy_rewritten_by_preparation") is not True or occ.get("occupancy_promotion") is not False:
        errors.append(f"{state}: preparation occupancy rewrite boundary mismatch")
    if any(abs(float(v) - 0.5) > 1e-6 for v in occ.get("local_selected_input_occupancies", {}).values()):
        errors.append(f"{state}: preparation selected occupancy promotion mismatch")
    commands = prep_record.get("commands", [])
    if len(commands) != 2 or any(cmd.get("exit_code") != 0 for cmd in commands):
        errors.append(f"{state}: preparation commands/exit codes mismatch")
    pdb2pqr_cmd = commands[0].get("cmd", []) if commands else []
    if any(tok not in pdb2pqr_cmd for tok in ("--ff=PARSE", "--with-ph=7.0", "--keep-chain", "--pdb-output")):
        errors.append(f"{state}: PDB2PQR command arguments mismatch")
    meeko_cmd = commands[1].get("cmd", []) if len(commands) > 1 else []
    if any(tok not in meeko_cmd for tok in ("--read_pdb", "-o", "-p")):
        errors.append(f"{state}: Meeko command arguments mismatch")
    env_path = prep_dir / "environment.json"
    if not env_path.is_file():
        errors.append(f"{state}: environment.json missing")
    else:
        packages = strict_json_load(env_path).get("packages", {})
        for name, expected_version in {"pdb2pqr": "3.8.0", "meeko": "0.8.0", "gemmi": "0.7.5", "rdkit": "2026.9.3", "vina": "1.2.7", "numpy": "2.5.4", "scipy": "1.18.1"}.items():
            actual = packages.get(name)
            if actual is None or version_tuple(actual) != version_tuple(expected_version):
                errors.append(f"{state}: remote package version mismatch: {name}: {actual} != {expected_version}")
    # Nonlocal baseline: everything except ILE134 / THR245 must match AA through H/PDB/PQR/PDBQT and ledgers.
    def local_residue(resseq, resname):
        return (resseq, resname) in {(134, "ILE"), (245, "THR")}
    def keyed_coords(atom_list, include_h=True):
        out = {}
        for atom in atom_list:
            if not include_h and atom["element"] == "H":
                continue
            if local_residue(atom["resseq"], atom["resname"]):
                continue
            key = (atom["resseq"], atom["resname"], atom["name"], atom["element"])
            if key in out:
                raise ValueError(f"duplicate nonlocal prepared atom key {key}")
            out[key] = (atom["x"], atom["y"], atom["z"])
        return out
    try:
        baseline = {
            "h_nonlocal": keyed_coords(h_atoms, include_h=True),
            "pqr_nonlocal": keyed_coords(pqr_atoms, include_h=True),
            "pdbqt_nonlocal": {(k[0], k[1], k[2]): v for k, v in keyed_coords(pdbqt_atoms, include_h=False).items()},
            "moved_retained": moved_retained,
            "rebuilt_missing": rebuilt_missing,
            "added_oxt": added_oxt,
        }
    except Exception as exc:
        errors.append(f"{state}: nonlocal prepared atom inventory invalid: {exc}")
        baseline = None
    if aa_baseline is not None and baseline is not None:
        for label in ("h_nonlocal", "pqr_nonlocal", "pdbqt_nonlocal"):
            aa = aa_baseline[label]
            cur = baseline[label]
            if set(aa) != set(cur):
                missing = sorted(set(aa) - set(cur))[:3]
                extra = sorted(set(cur) - set(aa))[:3]
                errors.append(f"{state}: nonlocal {label} atom set differs from AA baseline (missing={missing}, extra={extra})")
                continue
            adjacent_hydrogen_keys = {(135, "LEU", "H", "H"), (246, "LEU", "H", "H")}
            for key in aa:
                distance = math.dist(aa[key], cur[key])
                limit = 0.02 if (label in {"h_nonlocal", "pqr_nonlocal"} and key in adjacent_hydrogen_keys) else 0.001
                if distance > limit + 1e-9:
                    errors.append(f"{state}: nonlocal {label} atom moved vs AA baseline: {key}: {distance:.6f} > {limit}")
                    break
        for label in ("moved_retained", "rebuilt_missing", "added_oxt"):
            if aa_baseline[label] != baseline[label]:
                errors.append(f"{state}: nonlocal preparation-ledger {label} differs from AA baseline")
    return {
        "selected_atoms": selected_atoms, "pdbqt_atoms": pdbqt_atoms, "pdbqt_path": pdbqt_path,
        "receptor_pdbqt_sha256": actual_pdbqt_sha, "local_displacements": local_displacements,
        "baseline": baseline,
    }


def _check_settings_exact(settings: dict[str, Any], allow_legacy_subset: bool = False) -> bool:
    if settings == EXPECTED_VINA:
        return True
    if allow_legacy_subset:
        return settings == {k: v for k, v in EXPECTED_VINA.items() if k not in {"sf_name", "version"}}
    return False

def verify_dossier(repo_root: Path, dossier: Path, receipt_sha256: str | None, *, trusted: dict[str, Any] | None = None, require_complete: bool = True) -> dict[str, Any]:
    repo_root = Path(repo_root).resolve()
    dossier = Path(dossier).resolve()
    trust = dict(DEFAULT_TRUSTED)
    if trusted:
        trust.update(trusted)
    errors: list[str] = []
    warnings: list[str] = []
    policy_path = repo_root / POLICY_REL
    if not policy_path.is_file():
        return {"ok": False, "errors": ["policy missing"], "status": None}
    policy_sha = sha256_file(policy_path)
    if policy_sha != trust["policy_sha256"]:
        errors.append(f"policy SHA-256 mismatch: {policy_sha} != {trust['policy_sha256']}")
    try:
        policy = strict_json_load(policy_path)
    except Exception as exc:
        return {"ok": False, "errors": [f"policy parse failure: {type(exc).__name__}: {exc}"], "status": None}
    _check_policy(policy, trust, errors)
    if not (dossier / "policy.json").is_file() or sha256_file(dossier / "policy.json") != policy_sha:
        errors.append("dossier policy copy is not byte-identical to the repository policy")
    for name, item in sorted(policy.get("inputs", {}).items()):
        path = repo_root / item["path"]
        if not path.is_file():
            errors.append(f"input missing: {name}: {item['path']}")
        elif sha256_file(path) != item["sha256"]:
            errors.append(f"input hash mismatch: {name}: {item['path']}")
    for rel, expected in {
        "analysis/bace-compound-triage-run-2026-12-22/receipt.json": trust["wave22_receipt"],
        "analysis/bace2-experimental-state-geometry-run-2026-12-21/local_state_geometry.json": trust["wave20_local_state"],
        "analysis/program-cost-planning-run-2026-12-24/receipt.json": trust["wave26_receipt"],
        "analysis/bace-wave27-native-control-run-2026-12-24/receipt.json": trust["wave27_receipt"],
        "analysis/bace_wave27_native_control_policy.json": trust["wave27_policy"],
    }.items():
        path = repo_root / rel
        if not path.is_file() or sha256_file(path) != expected:
            errors.append(f"historical pin changed: {rel}")
    for rel in ("policy.json", "requirements.txt", "run_manifest.json", "run_usage.json", "usage_receipts.json", "colab_active_assignments.json", "native_gate_status.json", "receipt.json", "reproduction_manifest.json", "colab_stage.py", "colab_stage_source_hash.txt", "tool_source_hashes.json", "selectors/wave28_selectors.json"):
        if not (dossier / rel).is_file():
            errors.append(f"required dossier file missing: {rel}")
    for rel in ("colab_inputs", "native_controls", "native_pose_archive"):
        if not (dossier / rel).is_dir():
            errors.append(f"required dossier directory missing: {rel}")
    receipt_path = dossier / "receipt.json"
    if not receipt_path.is_file():
        return {"ok": False, "errors": errors + ["receipt missing"], "status": None}
    actual_receipt_sha = sha256_file(receipt_path)
    if receipt_sha256 and actual_receipt_sha != receipt_sha256:
        errors.append(f"receipt SHA-256 mismatch: {actual_receipt_sha} != {receipt_sha256}")
    try:
        receipt = strict_json_load(receipt_path)
    except Exception as exc:
        return {"ok": False, "errors": errors + [f"receipt parse failure: {type(exc).__name__}: {exc}"], "status": None}
    if receipt.get("schema") != "reversible-iris-color-change/bace-wave28-receipt/1" or receipt.get("wave") != 28:
        errors.append("receipt schema/wave mismatch")
    if receipt.get("branch") != policy.get("branch") or receipt.get("base_commit") != policy.get("base_commit") or receipt.get("policy_sha256") != policy_sha:
        errors.append("receipt branch/base/policy hash mismatch")
    status = receipt.get("status")
    claims = receipt.get("claims", {})
    for legacy in ("generated_coordinates", "sidechain_invention", "coordinate_generation"):
        if legacy in claims:
            errors.append(f"receipt has contradictory global no-coordinate claim: {legacy}")
    for key in ("native_gate_cleared", "candidate_promotion_allowed", "candidate_docking_performed", "clinical_claim", "human_use_claim", "animal_ready", "affinity_or_selectivity_claim", "iris_efficacy_or_safety_claim", "vina_score_is_measured_affinity", "local_altloc_selector_generated_coordinates", "local_altloc_selector_sidechain_invention", "local_altloc_selector_coordinate_generation", "altloc_union", "altloc_averaging", "candidate_2_pow_15_generation"):
        if claims.get(key) is not False:
            errors.append(f"receipt claim must be false: {key}")
    for key in ("wave22_candidate_results_are_diagnostic", "combinations_are_not_observed_global_conformers", "waters_excluded", "ph7_single_protonation", "occupancy_rewritten_by_preparation", "pdb2pqr_meeko_repairs_recorded", "pdb2pqr_coordinate_rebuilding_performed", "pdb2pqr_rebuilt_missing_heavy_atoms_recorded", "pdb2pqr_moved_retained_heavy_atoms_recorded", "preparation_repairs_disclosed"):
        if claims.get(key) is not True:
            errors.append(f"receipt claim must be true: {key}")
    all_dossier_files = {str(p.relative_to(dossier)): p for p in sorted(dossier.rglob("*")) if p.is_file()}
    actual_files = {rel: p for rel, p in all_dossier_files.items() if p.name not in {"receipt.json", "run_manifest.json"}}
    file_hashes = {rel: {"sha256": sha256_file(p), "bytes": p.stat().st_size} for rel, p in actual_files.items()}
    outputs = receipt.get("outputs", {})
    if set(outputs) != set(actual_files):
        errors.append("receipt output inventory does not cover the dossier file set")
    for rel, item in sorted(outputs.items()):
        try:
            safe_relative_path(dossier, rel, label="output")
        except ValueError as exc:
            errors.append(f"output unsafe path: {rel}: {exc}")
            continue
        meta = file_hashes.get(rel)
        if meta is None:
            errors.append(f"output missing: {rel}")
        elif meta["sha256"] != item.get("sha256") or meta["bytes"] != item.get("bytes"):
            errors.append(f"output hash/bytes mismatch: {rel}")
    if (dossier / "run_manifest.json").is_file():
        manifest = strict_json_load(dossier / "run_manifest.json")
        if manifest.get("schema") != "reversible-iris-color-change/bace-wave28-run-manifest/1" or manifest.get("files") != file_hashes or manifest.get("status") != status:
            errors.append("run manifest does not match dossier file inventory/status")
    stage_repo = repo_root / "analysis/wave28_colab_stage.py"
    if not (dossier / "colab_stage.py").is_file() or not stage_repo.is_file() or (dossier / "colab_stage.py").read_bytes() != stage_repo.read_bytes():
        errors.append("dossier colab_stage.py copy mismatch")
    if not (dossier / "colab_stage_source_hash.txt").is_file() or (dossier / "colab_stage_source_hash.txt").read_text(encoding="utf-8").strip() != sha256_file(stage_repo):
        errors.append("colab_stage_source_hash mismatch")
    if (dossier / "tool_source_hashes.json").is_file():
        tool_doc = strict_json_load(dossier / "tool_source_hashes.json")
        if tool_doc.get("schema") != "reversible-iris-color-change/bace-wave28-tool-source-hashes/1":
            errors.append("tool source hashes schema mismatch")
        sources = tool_doc.get("sources", {})
        for required_source in (POLICY_REL, "analysis/wave28-colab-requirements.txt", "analysis/run_bace_wave28_four_state_control.py", "analysis/wave28_colab_stage.py", "analysis/verify_bace_wave28_four_state_control.py", "analysis/test_bace_wave28_four_state_control.py"):
            if required_source not in sources:
                errors.append(f"tool source hash missing: {required_source}")
        for rel, item in sources.items():
            path = repo_root / rel
            if not path.is_file() or sha256_file(path) != item.get("sha256") or path.stat().st_size != item.get("bytes"):
                errors.append(f"tool source hash mismatch: {rel}")
    if (dossier / "reproduction_manifest.json").is_file():
        repro = strict_json_load(dossier / "reproduction_manifest.json")
        if repro.get("schema") != "reversible-iris-color-change/bace-wave28-reproduction-manifest/1":
            errors.append("reproduction manifest schema mismatch")
        if not {"live_colab_assignment_ids", "live_balances", "timestamps"}.issubset(set(repro.get("deterministic_regeneration_excludes", []))):
            errors.append("reproduction manifest deterministic exclusions missing")
        finalize_command = repro.get("finalize_command", "")
        for fragment in ("analysis/run_bace_wave28_four_state_control.py", "--smoke-zip", "--native-state", "/tmp/wave28-regeneration"):
            if fragment not in finalize_command:
                errors.append(f"reproduction finalize command missing: {fragment}")
        if "<new-dossier-dir>" in finalize_command or "wave27_colab_stage" in finalize_command:
            errors.append("reproduction finalize command placeholder or cross-wave stage path")
        pins = repro.get("historical_pins", {})
        if pins.get("wave22_receipt_sha256") != trust["wave22_receipt"] or pins.get("wave20_local_state_geometry_sha256") != trust["wave20_local_state"] or pins.get("wave26_receipt_sha256") != trust["wave26_receipt"] or pins.get("wave27_receipt_sha256") != trust["wave27_receipt"]:
            errors.append("reproduction manifest historical pin mismatch")
    hist = receipt.get("historical_preservation", {})
    if hist.get("wave22_receipt_sha256") != trust["wave22_receipt"] or hist.get("wave20_local_state_geometry_sha256") != trust["wave20_local_state"] or hist.get("wave26_receipt_sha256") != trust["wave26_receipt"] or hist.get("wave27_receipt_sha256") != trust["wave27_receipt"]:
        errors.append("receipt historical pin mismatch")
    if (dossier / "colab_inputs" / "manifest.json").is_file():
        cm = strict_json_load(dossier / "colab_inputs" / "manifest.json")
        if cm.get("schema") != "reversible-iris-color-change/bace-wave28-colab-inputs/1":
            errors.append("colab_inputs manifest schema mismatch")
        for name, item in cm.get("files", {}).items():
            path = dossier / "colab_inputs" / name
            if not path.is_file() or sha256_file(path) != item.get("sha256") or path.stat().st_size != item.get("bytes"):
                errors.append(f"colab input missing or hash mismatch: {name}")
            if item.get("source_path") != "generated:selectors":
                src = repo_root / item["source_path"]
                if not src.is_file() or sha256_file(src) != item.get("sha256"):
                    errors.append(f"colab input source mismatch: {name}")
        for req in ("7D5B.cif", "7D5B_66F_native.pdbqt", "7D5B_66F.sdf", "7D5B_66F.json", "7D5B-native-contact-report.json", "box_definitions.json", "local_state_geometry.json", "wave28_selectors.json"):
            if req not in cm.get("files", {}):
                errors.append(f"colab_inputs missing required file: {req}")
        if (dossier / "selectors" / "wave28_selectors.json").is_file() and (dossier / "colab_inputs" / "wave28_selectors.json").is_file() and (dossier / "colab_inputs" / "wave28_selectors.json").read_bytes() != (dossier / "selectors" / "wave28_selectors.json").read_bytes():
            errors.append("colab_inputs selector copy mismatch")
    else:
        errors.append("colab_inputs manifest missing")
    selectors_path = dossier / "selectors" / "wave28_selectors.json"
    if selectors_path.is_file():
        try:
            selectors_doc = strict_json_load(selectors_path)
            if selectors_doc.get("schema") != "reversible-iris-color-change/bace-wave28-selectors/1":
                errors.append("selectors schema mismatch")
            if selectors_doc.get("source_sha256") != trust["wave20_local_state"]:
                errors.append("selector source hash mismatch")
            local_state = strict_json_load(repo_root / policy["selectors"]["source"])
            by_id = {rec["state_id"]: rec for rec in local_state["records"]}
            variable_doc = selectors_doc.get("variable_residues", [])
            if [v.get("id") for v in variable_doc] != ["ILE134", "THR245"]:
                errors.append("selector variable residue list mismatch")
            for v in variable_doc:
                for alt in ("A", "B"):
                    state_id = f"7D5B:1:A:{v['auth_resname']}:{v['auth_seq']}:{alt}"
                    record = by_id.get(state_id)
                    if record is None or record.get("coordinate_sha256") != v.get("altloc_coordinate_sha256", {}).get(alt):
                        errors.append(f"selector local state coordinate hash mismatch: {state_id}")
                    if record is not None and (record.get("occupancies") != [0.5] or record.get("occupancy_rewritten") is not False or record.get("coordinate_averaged") is not False or record.get("altloc_union") is not False or record.get("A_promoted") is not False):
                        errors.append(f"selector local state occupancy/averaging/union metadata mismatch: {state_id}")
            other = selectors_doc.get("other_altloc_residues", [])
            if len(other) != 13 or any(item.get("selected") != "A" or item.get("states") != ["A", "B"] for item in other):
                errors.append("selector other 13 altlocs must remain A-selected complete proxy")
            expected_combos = [(c["id"], c["ile134_altloc"], c["thr245_altloc"], c["reused_from_wave27"]) for c in policy["selectors"]["combinations"]]
            actual_combos = [(c.get("id"), c.get("ILE134_altloc"), c.get("THR245_altloc"), c.get("reused_from_wave27")) for c in selectors_doc.get("combinations", [])]
            if actual_combos != expected_combos:
                errors.append("selector combinations mismatch")
            for legacy in ("generated_coordinates", "sidechain_invention", "coordinate_generation"):
                if legacy in selectors_doc:
                    errors.append(f"selector legacy contradictory flag present: {legacy}")
            for key in ("local_altloc_selector_generated_coordinates", "local_altloc_selector_sidechain_invention", "local_altloc_selector_coordinate_generation", "candidate_2_pow_15_generation", "altloc_union", "altloc_averaging"):
                if selectors_doc.get(key) is not False:
                    errors.append(f"selector flag must be false: {key}")
            if selectors_doc.get("no_2_pow_15") is not True or selectors_doc.get("combinations_are_not_observed_global_conformers") is not True:
                errors.append("selector global-conformer/no-2^15 label missing")
            if len(selectors_doc.get("records", [])) != 4:
                errors.append("selector record count != 4")
        except Exception as exc:
            errors.append(f"selector parse/validation failure: {type(exc).__name__}: {exc}")
    else:
        errors.append("selectors missing")
    if status == PENDING_STATUS:
        errors.append("pending preflight receipt: Colab smoke and 12 native runs are incomplete; production verification rejects incomplete outputs")
        native_gate = strict_json_load(dossier / "native_gate_status.json") if (dossier / "native_gate_status.json").is_file() else {}
        if native_gate.get("native_gate_cleared") is not False or native_gate.get("candidate_promotion_allowed") is not False:
            errors.append("pending native gate claims must remain false")
        return {"ok": False, "schema": "reversible-iris-color-change/bace-wave28-verification/1", "status": status, "receipt_sha256": actual_receipt_sha, "policy_sha256": policy_sha, "native_runs": 0, "errors": errors, "warnings": warnings}
    native_gate = strict_json_load(dossier / "native_gate_status.json") if (dossier / "native_gate_status.json").is_file() else {}
    for key in ("native_gate_cleared", "candidate_promotion_allowed", "candidate_docking_performed", "clinical_claim", "human_use_claim", "animal_ready", "affinity_or_selectivity_claim", "iris_efficacy_or_safety_claim", "vina_score_is_measured_affinity"):
        if native_gate.get(key) is not False:
            errors.append(f"native gate status claim must be false: {key}")
    for key in ("combinations_are_not_observed_global_conformers", "waters_excluded", "ph7_single_protonation", "occupancy_rewritten_by_preparation", "pdb2pqr_meeko_repairs_recorded", "pdb2pqr_coordinate_rebuilding_performed", "preparation_repairs_disclosed"):
        if native_gate.get(key) is not True:
            errors.append(f"native gate status label must be true: {key}")
    for key in ("local_altloc_selector_generated_coordinates", "local_altloc_selector_sidechain_invention", "local_altloc_selector_coordinate_generation"):
        if native_gate.get(key) is not False:
            errors.append(f"native gate status scoped local-selector claim must be false: {key}")
    for legacy in ("generated_coordinates", "sidechain_invention", "coordinate_generation"):
        if legacy in native_gate:
            errors.append(f"native gate status legacy contradictory claim present: {legacy}")
    ref = None
    ligand_identity = None
    contact_report = strict_json_load(repo_root / policy["inputs"]["native_contact_report_7D5B"]["path"])
    raw_cif_path = repo_root / policy["inputs"]["raw_cif_7D5B"]["path"]
    cached_cif_rows = parse_mmcif_atom_site(raw_cif_path) if raw_cif_path.is_file() else None
    try:
        ref = reference_geometry(policy, repo_root, trust)
    except Exception as exc:
        errors.append(f"reference geometry load failed: {type(exc).__name__}: {exc}")
    try:
        ligand_identity = parse_ligand_pdbqt_identity(repo_root / policy["inputs"]["native_ligand_7D5B"]["path"])
        if ligand_identity["atom_count"] == 0:
            raise ValueError("empty ligand identity")
        if ref is not None:
            validate_pose_identity({"index_map": ligand_identity["index_map"], "atoms": ligand_identity["atoms"]}, ligand_identity, ref["heavy_atom_count"])
    except Exception as exc:
        errors.append(f"pinned ligand PDBQT identity/INDEX MAP validation failed: {type(exc).__name__}: {exc}")
        ligand_identity = None
    smoke_dir = dossier / "native_controls" / "smoke"
    smoke_ok = False
    aa_baseline = None
    if (smoke_dir / "smoke_summary.json").is_file():
        smoke_summary = strict_json_load(smoke_dir / "smoke_summary.json")
        if smoke_summary.get("schema") != "reversible-iris-color-change/bace-wave28-smoke/1" or smoke_summary.get("stage") != "smoke" or smoke_summary.get("state") != "AA":
            errors.append("smoke summary schema/stage/state mismatch")
        if smoke_summary.get("status") != "completed" or smoke_summary.get("aa_rebuild_byte_identical") is not True:
            errors.append("smoke AA rebuild failed or hash mismatch; fail closed and no native acceptance")
        if smoke_summary.get("expected_aa_pdbqt_sha256") != trust["aa_receptor"] or smoke_summary.get("rebuilt_aa_pdbqt_sha256") != trust["aa_receptor"]:
            errors.append("smoke AA PDBQT hash mismatch")
        prep_info = _verify_prep("AA", smoke_dir, smoke_summary.get("preparation", {}), policy, repo_root, trust, errors, expected_pdbqt_sha=trust["aa_receptor"], cif_rows=cached_cif_rows, contact_report=contact_report)
        aa_baseline = prep_info.get("baseline") if prep_info else None
        before_errors = len(errors)
        smoke_ok = bool(prep_info and smoke_summary.get("aa_rebuild_byte_identical") is True and prep_info.get("receptor_pdbqt_sha256") == trust["aa_receptor"] and not any("AA:" in e for e in errors))
        if (smoke_dir / "state.json").is_file() and strict_json_load(smoke_dir / "state.json").get("status") != "completed":
            errors.append("smoke state.json status not completed")
    else:
        errors.append("smoke artifacts missing; fail closed")
    for state in NEW_STATES:
        prep_dir = dossier / "native_controls" / state
        summary_path = prep_dir / "native_summary.json"
        if not summary_path.is_file():
            errors.append(f"{state}: native summary/prep artifacts missing")
            continue
        summary = strict_json_load(summary_path)
        if summary.get("state") != state:
            errors.append(f"{state}: native summary state mismatch")
        if summary.get("status") != "completed" or summary.get("fail_closed") is not False or summary.get("failure_class") is not None:
            errors.append(f"{state}: native summary not cleanly completed (integrity/infrastructure fail-closed)")
        if summary.get("altloc_composition") != expected_altloc_composition(state):
            errors.append(f"{state}: summary altloc_composition labels mismatch")
        if summary.get("runs_expected") != 4 or summary.get("runs_failed") != 0:
            errors.append(f"{state}: summary expected/failed run counts mismatch")
        _verify_prep(state, prep_dir, summary.get("preparation", {}), policy, repo_root, trust, errors, aa_baseline=aa_baseline, cif_rows=cached_cif_rows, contact_report=contact_report)
        if not (prep_dir / "environment.json").is_file():
            errors.append(f"{state}: native environment.json missing")
    aa_binding_path = dossier / "native_controls" / "AA" / "reuse_binding.json"
    if not aa_binding_path.is_file():
        errors.append("AA reuse binding missing")
    else:
        aa_binding = strict_json_load(aa_binding_path)
        if aa_binding.get("schema") != "reversible-iris-color-change/bace-wave28-aa-reuse-binding/1" or aa_binding.get("state") != "AA" or aa_binding.get("reused_from_wave27") is not True:
            errors.append("AA reuse binding schema/state mismatch")
        if aa_binding.get("recomputed") is not False or aa_binding.get("relabeled") is not False:
            errors.append("AA evidence must be copied from Wave27, not relabeled or recomputed")
        if aa_binding.get("source_receipt_sha256") != trust["wave27_receipt"] or aa_binding.get("source_policy_sha256") != trust["wave27_policy"]:
            errors.append("AA reuse source receipt/policy hash mismatch")
        if aa_binding.get("receptor_sha256") != trust["aa_receptor"] or aa_binding.get("receptor_path") != policy["inputs"]["wave27_aa_receptor"]["path"]:
            errors.append("AA reuse receptor binding mismatch")
        if aa_binding.get("settings") != EXPECTED_VINA:
            errors.append("AA reuse settings mismatch")
        if len(aa_binding.get("runs", [])) != 4 or {int(r.get("seed")) for r in aa_binding.get("runs", [])} != set(SEEDS):
            errors.append("AA reuse runs/seed set mismatch")
    archive_entries: dict[tuple[str, int], dict[str, Any]] = {}
    if (dossier / "native_pose_archive" / "manifest.json").is_file():
        am = strict_json_load(dossier / "native_pose_archive" / "manifest.json")
        if am.get("schema") != "reversible-iris-color-change/bace-wave28-native-pose-archive/1":
            errors.append("native pose archive manifest schema mismatch")
        for item in am.get("runs", []):
            try:
                key = (str(item["state"]), int(item["seed"]))
            except Exception:
                errors.append("native pose archive manifest entry malformed")
                continue
            if key in archive_entries:
                errors.append(f"duplicate native pose archive entry: {key}")
            archive_entries[key] = item
            for path_key, sha_key in (("pose_path", "pose_sha256"), ("log_path", "log_sha256")):
                try:
                    path = safe_relative_path(dossier, item.get(path_key, ""), label=f"archive:{path_key}")
                except ValueError as exc:
                    errors.append(f"native pose archive unsafe path: {key}:{path_key}: {exc}")
                    continue
                if not path.is_file() or sha256_file(path) != item.get(sha_key):
                    errors.append(f"native pose archive file missing or hash mismatch: {key}:{path_key}")
        if set(archive_entries) != {(state, seed) for state in STATES for seed in SEEDS}:
            errors.append("native pose archive manifest does not contain exactly 16 state/seed entries")
    else:
        errors.append("native pose archive manifest missing")
    recorded_metrics: dict[tuple[str, int], dict[str, Any]] = {}
    metrics_doc = None
    if (dossier / "native_controls" / "native_metrics.json").is_file():
        metrics_doc = strict_json_load(dossier / "native_controls" / "native_metrics.json")
        if metrics_doc.get("schema") != "reversible-iris-color-change/bace-wave28-native-metrics/1":
            errors.append("native metrics schema mismatch")
        for run in metrics_doc.get("runs", []):
            try:
                key = (str(run["state"]), int(run["seed"]))
            except Exception:
                errors.append("native metrics run malformed")
                continue
            if key in recorded_metrics:
                errors.append(f"duplicate native metrics run: {key}")
            recorded_metrics[key] = run
        if len(metrics_doc.get("runs", [])) != 16 or set(recorded_metrics) != {(state, seed) for state in STATES for seed in SEEDS}:
            errors.append("native metrics run set is not exactly the 16 state/seed runs")
    else:
        errors.append("native_metrics.json missing")
    all_runs: list[dict[str, Any]] = []
    recomputed_state_runs: dict[str, list[dict[str, Any]]] = {s: [] for s in STATES}
    for entry in policy["reuse_wave27_aa"]["runs"]:
        seed = int(entry["seed"])
        try:
            source_pose = repo_root / entry["pose_path"]
            source_log = repo_root / entry["log_path"]
            source_summary = repo_root / entry["source_summary_path"]
            if sha256_file(source_pose) != entry["pose_sha256"] or sha256_file(source_log) != entry["log_sha256"] or sha256_file(source_summary) != entry["source_summary_sha256"]:
                errors.append(f"AA Wave27 source hash mismatch for seed {seed}")
            archived = archive_entries.get(("AA", seed))
            if archived is None:
                errors.append(f"AA archive manifest entry missing for seed {seed}")
                continue
            pose_path = dossier / archived["pose_path"]
            log_path = dossier / archived["log_path"]
            if not pose_path.is_file() or sha256_file(pose_path) != entry["pose_sha256"] or pose_path.read_bytes() != source_pose.read_bytes():
                errors.append(f"AA archived pose is not byte-identical to Wave27 for seed {seed}")
                continue
            if not log_path.is_file() or sha256_file(log_path) != entry["log_sha256"] or log_path.read_bytes() != source_log.read_bytes():
                errors.append(f"AA archived log is not byte-identical to Wave27 for seed {seed}")
                continue
            source_summary_doc = strict_json_load(source_summary)
            source_run = next((r for r in source_summary_doc.get("runs", []) if r.get("target") == "7D5B" and int(r.get("seed", -1)) == seed), None)
            if source_run is None:
                errors.append(f"AA Wave27 source summary run missing for seed {seed}")
                continue
            if source_run.get("pose_sha256") != entry["pose_sha256"]:
                errors.append(f"AA Wave27 source summary pose hash mismatch for seed {seed}")
            if not _check_settings_exact(source_run.get("settings", {}), allow_legacy_subset=True) or not _check_settings_exact(source_summary_doc.get("settings", {}), allow_legacy_subset=True):
                errors.append(f"AA Wave27 source settings mismatch for seed {seed}")
            vina_log = strict_json_load(log_path)
            if vina_log.get("target") != "7D5B" or int(vina_log.get("seed", -1)) != seed or vina_log.get("status") != "completed" or not _check_settings_exact(vina_log.get("settings", {}), allow_legacy_subset=True):
                errors.append(f"AA Wave27 log target/seed/status/settings mismatch for seed {seed}")
            models = parse_pdbqt_models(pose_path)
            mode_count = len(models)
            if not (1 <= mode_count <= 80):
                errors.append(f"AA retained mode count outside 1..80 for seed {seed}")
            all_modes_retained = bool(mode_count > 0 and mode_count == int(source_run.get("mode_count", -1)) == len(source_run.get("energies", [])) == int(vina_log.get("mode_count", -1)) == len(vina_log.get("energies", [])))
            if not all_modes_retained:
                errors.append(f"AA all-modes-retained recomputation failed for seed {seed}")
            receptor_path = repo_root / policy["inputs"]["wave27_aa_receptor"]["path"]
            if sha256_file(receptor_path) != trust["aa_receptor"]:
                errors.append("AA receptor hash mismatch during run validation")
            rec_coords = receptor_coords_from_file(receptor_path)
            modes = []
            for index, model in enumerate(models, start=1):
                if ref is not None:
                    try:
                        modes.append(recompute_mode(ref, model, rec_coords, contact_report, index, ligand_identity, state="AA"))
                    except Exception as exc:
                        errors.append(f"AA mode identity/metric recomputation failed seed {seed} mode {index}: {type(exc).__name__}: {exc}")
            passing_modes = [m["mode_index"] for m in modes if m["passes_wave28_acceptance"]]
            seed_passed = bool(passing_modes)
            all_modes_retained = all_modes_retained and len(modes) == mode_count
            mechanisms = compute_mechanism_summary(modes)
            best_mode = min(modes, key=lambda item: item["rmsd_heavy_symmetry_aware_angstrom"]) if modes else None
            run_doc = {"state": "AA", "target": "7D5B", "seed": seed, "status": "completed", "mode_count": mode_count, "requested_n_poses": 80, "all_modes_retained": all_modes_retained, "passing_mode_indices": passing_modes, "seed_passed": seed_passed, "modes": modes, "best_rmsd_mode": best_mode, "mechanism_summary": mechanisms, "reused_from_wave27": True, "pose_path": archived["pose_path"], "log_path": archived["log_path"]}
            all_runs.append(run_doc)
            recomputed_state_runs["AA"].append(run_doc)
            rec = recorded_metrics.get(("AA", seed))
            if rec is None:
                errors.append(f"AA recorded per-mode metrics missing for seed {seed}")
            else:
                if rec.get("mode_count") != mode_count or rec.get("seed_passed") is not seed_passed or rec.get("passing_mode_indices") != passing_modes or rec.get("mechanism_summary") != mechanisms:
                    errors.append(f"AA recorded summary metric/mechanism mismatch for seed {seed}")
                recorded_modes = rec.get("modes", [])
                if len(recorded_modes) != len(modes):
                    errors.append(f"AA recorded per-mode count mismatch for seed {seed}")
                for actual_mode, rec_mode in zip(modes, recorded_modes):
                    for key in ("mode_index", "required_contacts_recovered", "required_contacts_total", "native_contacts_recovered", "native_contacts_total", "passes_wave28_acceptance"):
                        if rec_mode.get(key) != actual_mode.get(key):
                            errors.append(f"AA: recorded {key} mismatch seed {seed} mode {actual_mode['mode_index']}")
                    if abs(float(rec_mode.get("rmsd_heavy_symmetry_aware_angstrom", -999)) - actual_mode["rmsd_heavy_symmetry_aware_angstrom"]) > 1e-6:
                        errors.append(f"AA: recorded RMSD mismatch seed {seed} mode {actual_mode['mode_index']}")
                    if rec_mode.get("required_contact_details") != actual_mode["required_contact_details"]:
                        errors.append(f"AA: recorded contact details mismatch seed {seed} mode {actual_mode['mode_index']}")
                if best_mode is not None and rec.get("best_rmsd_mode") != best_mode:
                    errors.append(f"AA: recorded best RMSD mode mismatch for seed {seed}")
        except Exception as exc:
            errors.append(f"AA run validation failure seed {seed}: {type(exc).__name__}: {exc}")
    for state in NEW_STATES:
        prep_dir = dossier / "native_controls" / state
        summary_path = prep_dir / "native_summary.json"
        if not summary_path.is_file():
            continue
        summary = strict_json_load(summary_path)
        if not _check_settings_exact(summary.get("settings", {})):
            errors.append(f"{state}: summary settings relaxation/mismatch")
        if summary.get("runs_expected") != 4 or summary.get("runs_completed") != 4 or summary.get("runs_failed") != 0:
            errors.append(f"{state}: summary run completion counts mismatch")
        runs = summary.get("runs", [])
        if len(runs) != 4 or {int(r.get("seed", -1)) for r in runs} != set(SEEDS):
            errors.append(f"{state}: summary run seed set mismatch")
        receptor_path = prep_dir / f"7D5B_{state}.pdbqt"
        if not receptor_path.is_file():
            errors.append(f"{state}: receptor PDBQT missing for run validation")
            continue
        actual_receptor_sha = sha256_file(receptor_path)
        if summary.get("receptor_pdbqt_sha256") != actual_receptor_sha:
            errors.append(f"{state}: summary receptor hash mismatch")
        rec_coords = receptor_coords_from_file(receptor_path)
        for run in runs:
            seed = int(run.get("seed", -1))
            if seed not in SEEDS:
                errors.append(f"{state}: seed relaxation or unexpected seed: {seed}")
                continue
            if run.get("status") != "completed" or int(run.get("mode_count", -1)) <= 0:
                errors.append(f"{state}: run status/mode_count failed for seed {seed}")
            if not _check_settings_exact(run.get("settings", {})):
                errors.append(f"{state}: run settings relaxation/mismatch for seed {seed}")
            if run.get("receptor_sha256") != actual_receptor_sha:
                errors.append(f"{state}: run receptor hash mismatch for seed {seed}")
            if run.get("ligand") != "7D5B_66F_native.pdbqt" or run.get("ligand_sha256") != policy["inputs"]["native_ligand_7D5B"]["sha256"]:
                errors.append(f"{state}: run ligand hash/identity mismatch for seed {seed}")
            archived = archive_entries.get((state, seed))
            if archived is None:
                errors.append(f"{state}: archive manifest entry missing for seed {seed}")
                continue
            if run.get("pose_file") != f"7D5B_{state}_seed{seed}_poses.pdbqt":
                errors.append(f"{state}: pose filename mismatch for seed {seed}")
            pose_path = dossier / archived["pose_path"]
            log_path = dossier / archived["log_path"]
            if not pose_path.is_file() or sha256_file(pose_path) != run.get("pose_sha256") or sha256_file(pose_path) != archived.get("pose_sha256"):
                errors.append(f"{state}: pose hash mismatch for seed {seed}")
                continue
            if not log_path.is_file() or sha256_file(log_path) != archived.get("log_sha256"):
                errors.append(f"{state}: log hash mismatch for seed {seed}")
                continue
            vina_log = strict_json_load(log_path)
            if vina_log.get("state") != state or vina_log.get("target") != "7D5B" or int(vina_log.get("seed", -1)) != seed or vina_log.get("status") != "completed" or not _check_settings_exact(vina_log.get("settings", {})):
                errors.append(f"{state}: log target/state/seed/status/settings mismatch for seed {seed}")
            if vina_log.get("receptor_sha256") != actual_receptor_sha or vina_log.get("ligand_sha256") != policy["inputs"]["native_ligand_7D5B"]["sha256"]:
                errors.append(f"{state}: log receptor/ligand hash mismatch for seed {seed}")
            models = parse_pdbqt_models(pose_path)
            mode_count = len(models)
            if not (1 <= mode_count <= 80):
                errors.append(f"{state}: retained mode count outside 1..80 for seed {seed}")
            all_modes_retained = bool(mode_count > 0 and mode_count == int(run.get("mode_count", -1)) == len(run.get("energies", [])) == int(vina_log.get("mode_count", -1)) == len(vina_log.get("energies", [])))
            if not all_modes_retained:
                errors.append(f"{state}: all-modes-retained recomputation failed for seed {seed} (dropped mode)")
            modes = []
            for index, model in enumerate(models, start=1):
                if ref is not None:
                    try:
                        modes.append(recompute_mode(ref, model, rec_coords, contact_report, index, ligand_identity, state=state))
                    except Exception as exc:
                        errors.append(f"{state}: mode identity/metric recomputation failed seed {seed} mode {index}: {type(exc).__name__}: {exc}")
            passing_modes = [m["mode_index"] for m in modes if m["passes_wave28_acceptance"]]
            seed_passed = bool(passing_modes)
            mechanisms = compute_mechanism_summary(modes)
            best_mode = min(modes, key=lambda item: item["rmsd_heavy_symmetry_aware_angstrom"]) if modes else None
            recorded = recorded_metrics.get((state, seed))
            if recorded is None:
                errors.append(f"{state}: recorded per-mode metrics missing for seed {seed}")
            else:
                if recorded.get("mode_count") != mode_count or recorded.get("seed_passed") is not seed_passed or recorded.get("passing_mode_indices") != passing_modes or recorded.get("mechanism_summary") != mechanisms:
                    errors.append(f"{state}: recorded summary metric/mechanism mismatch for seed {seed} (fabricated pass or dropped mode)")
                recorded_modes = recorded.get("modes", [])
                if len(recorded_modes) != len(modes):
                    errors.append(f"{state}: recorded per-mode count mismatch for seed {seed}")
                for actual_mode, rec_mode in zip(modes, recorded_modes):
                    for key in ("mode_index", "required_contacts_recovered", "required_contacts_total", "native_contacts_recovered", "native_contacts_total", "passes_wave28_acceptance"):
                        if rec_mode.get(key) != actual_mode.get(key):
                            errors.append(f"{state}: recorded {key} mismatch seed {seed} mode {actual_mode['mode_index']}")
                    if abs(float(rec_mode.get("rmsd_heavy_symmetry_aware_angstrom", -999)) - actual_mode["rmsd_heavy_symmetry_aware_angstrom"]) > 1e-6:
                        errors.append(f"{state}: recorded RMSD mismatch seed {seed} mode {actual_mode['mode_index']}")
                    if rec_mode.get("required_contact_details") != actual_mode["required_contact_details"]:
                        errors.append(f"{state}: recorded contact details mismatch seed {seed} mode {actual_mode['mode_index']}")
                    for asp in actual_mode["asp48_od1_details"]:
                        if asp not in rec_mode.get("required_contact_details", []):
                            errors.append(f"{state}: ASP48 OD1 detail missing/tampered seed {seed} mode {actual_mode['mode_index']}")
                if best_mode is not None and recorded.get("best_rmsd_mode") != best_mode:
                    errors.append(f"{state}: recorded best RMSD mode mismatch for seed {seed}")
            if not all_modes_retained or len(modes) != mode_count:
                errors.append(f"{state}: all produced modes not retained for seed {seed}")
            run_doc = {"state": state, "target": "7D5B", "seed": seed, "status": "completed", "mode_count": mode_count, "requested_n_poses": 80, "all_modes_retained": all_modes_retained, "passing_mode_indices": passing_modes, "seed_passed": seed_passed, "modes": modes, "best_rmsd_mode": best_mode, "mechanism_summary": mechanisms, "reused_from_wave27": False, "pose_path": archived["pose_path"], "log_path": archived["log_path"]}
            all_runs.append(run_doc)
            recomputed_state_runs[state].append(run_doc)
    if len(all_runs) != 16 or {r["state"] for r in all_runs} != set(STATES) or len({(r["state"], r["seed"]) for r in all_runs}) != 16:
        errors.append(f"expected 16 state/seed runs (4 reused AA + 12 new), got {len(all_runs)}")
    state_summary_recomputed = {}
    all_seeds_ok = True
    for state in STATES:
        runs = sorted(recomputed_state_runs.get(state, []), key=lambda item: int(item["seed"]))
        runs_passed = sum(1 for run in runs if run["seed_passed"])
        all_seeds_passed = len(runs) == 4 and all(run["seed_passed"] and run["all_modes_retained"] and run["status"] == "completed" for run in runs)
        all_seeds_ok = all_seeds_ok and all_seeds_passed
        modes_all = [mode for run in runs for mode in run["modes"]]
        state_summary_recomputed[state] = {
            "runs": len(runs),
            "runs_passed": runs_passed,
            "all_seeds_passed": all_seeds_passed,
            "all_modes_retained": bool(runs) and all(run["all_modes_retained"] for run in runs),
            "reused_from_wave27": state == "AA",
            "altloc_composition": expected_altloc_composition(state),
            "modes_produced": sum(run["mode_count"] for run in runs),
            "modes_retained": sum(len(run["modes"]) for run in runs),
            "seed_mechanisms": {str(run["seed"]): run["mechanism_summary"] for run in runs},
            "mechanism_summary": compute_mechanism_summary(modes_all),
        }
    if metrics_doc is not None:
        if set(metrics_doc.get("by_state", {})) != set(STATES):
            errors.append("native metrics by_state keys must be exactly AA/AB/BA/BB")
        elif metrics_doc.get("by_state") != state_summary_recomputed:
            errors.append("native metrics by_state does not match recomputed state/mechanism/mode summaries")
        if metrics_doc.get("acceptance_rule") != policy["native_control"]["acceptance"]["per_state_seed"]:
            errors.append("native metrics acceptance rule mismatch")
    recorded_states = native_gate.get("states", {})
    if set(recorded_states) != set(STATES):
        errors.append("native gate status states must be exactly AA/AB/BA/BB")
    elif recorded_states != state_summary_recomputed:
        errors.append("native gate status per-state summaries do not match recomputed summaries")
    receipt_native = receipt.get("native_control", {})
    if receipt.get("executed") is not True:
        errors.append("complete receipt must record executed=true")
    if receipt_native.get("executed") is not True:
        errors.append("receipt native_control executed must be true for complete dossier")
    if receipt_native.get("runs_expected") != 16 or receipt_native.get("new_runs_expected") != 12 or receipt_native.get("reused_aa_runs") != 4 or receipt_native.get("runs_reused") != 4:
        errors.append("receipt native run counts mismatch")
    if set(receipt_native.get("by_state", {})) != set(STATES):
        errors.append("receipt native_control by_state keys must be exactly AA/AB/BA/BB")
    elif receipt_native.get("by_state") != state_summary_recomputed:
        errors.append("receipt native_control by_state does not match recomputed summaries")
    if receipt_native.get("runs_completed") != sum(1 for run in all_runs if run["status"] == "completed"):
        errors.append("receipt native runs_completed mismatch")
    recomputed_all_16 = all(state_summary_recomputed[state]["all_seeds_passed"] for state in STATES)
    recomputed_all_new = all(state_summary_recomputed[state]["all_seeds_passed"] for state in NEW_STATES)
    if receipt_native.get("all_16_runs_passed") is not recomputed_all_16:
        errors.append(f"receipt native_control all_16_runs_passed mismatch: {receipt_native.get('all_16_runs_passed')} != {recomputed_all_16}")
    if receipt_native.get("all_new_states_passed") is not recomputed_all_new:
        errors.append(f"receipt native_control all_new_states_passed mismatch: {receipt_native.get('all_new_states_passed')} != {recomputed_all_new}")
    if native_gate.get("all_16_runs_passed") is not recomputed_all_16:
        errors.append(f"native gate status all_16_runs_passed mismatch: {native_gate.get('all_16_runs_passed')} != {recomputed_all_16}")
    if native_gate.get("all_new_states_passed") is not recomputed_all_new:
        errors.append(f"native gate status all_new_states_passed mismatch: {native_gate.get('all_new_states_passed')} != {recomputed_all_new}")
    if native_gate.get("runs_reused") != 4:
        errors.append("native gate status runs_reused mismatch")
    if sorted(receipt.get("reuse_wave27_aa", {}).get("runs_reused", [])) != list(SEEDS):
        errors.append("receipt AA reuse runs_reused count/list mismatch")
    if receipt.get("smoke", {}).get("executed") is not True or receipt.get("smoke", {}).get("aa_rebuild_byte_identical") is not smoke_ok:
        errors.append("receipt smoke fields mismatch")
    usage_summary = None
    if not (dossier / "usage_receipts.json").is_file() or not (dossier / "run_usage.json").is_file():
        errors.append("usage files missing")
    else:
        try:
            usage_raw = strict_json_load(dossier / "usage_receipts.json")
            run_usage = strict_json_load(dossier / "run_usage.json")
            if usage_raw.get("schema") != "reversible-iris-color-change/bace-wave28-usage-receipts/1":
                errors.append("usage receipts schema mismatch")
            if usage_raw.get("pending_preflight") is True:
                errors.append("complete dossier cannot use pending usage receipts")
            if run_usage.get("schema") != "reversible-iris-color-change/bace-wave28-run-usage/1":
                errors.append("run usage schema mismatch")
            if run_usage.get("caps") != EXPECTED_CAPS:
                errors.append("run usage caps mismatch")
            if usage_raw.get("stage_delta_field") != "observed_balance_delta_at_measurement" or run_usage.get("stage_delta_field") != "observed_balance_delta_at_measurement":
                errors.append("usage stage delta field relabel missing")
            caveat = str(usage_raw.get("measurement_caveat", "")) + " " + str(run_usage.get("measurement_caveat", ""))
            if "not stage-synchronous" not in caveat or "not a forecast" not in caveat:
                errors.append("usage measurement caveat missing")
            records = usage_raw.get("records", [])
            present_stages = {r.get("stage") for r in records}
            for missing in sorted(set(policy["authorization"]["required_stages"]) - present_stages):
                errors.append(f"required usage stage missing: {missing}")
            if len(records) != len(present_stages):
                errors.append("duplicate or empty usage records")
            stage_positions = {r.get("stage"): idx for idx, r in enumerate(records)}
            canonical_required = [s for s in policy["authorization"]["required_stages"] if s in stage_positions]
            ordered = [stage_positions[s] for s in canonical_required]
            if ordered != sorted(ordered):
                errors.append("required usage stage order mismatch (smoke and per-chunk usage out of order)")
            observed_sum = 0.0
            category_usage: dict[str, float] = {}
            parsed_records = []
            negative = False
            cap_exceeded = False
            stage_map = policy["authorization"]["category_for_stage"]
            for record in records:
                stage = record.get("stage")
                try:
                    raw_before = parse_usage_text(record.get("raw_before", ""))
                    raw_after = parse_usage_text(record.get("raw_after", ""))
                except ValueError as exc:
                    errors.append(f"raw usage unreadable: {stage}: {exc}")
                    continue
                for label, stored, parsed in (("before", record.get("before", {}), raw_before), ("after", record.get("after", {}), raw_after)):
                    for key in ("balance_compute_units", "usage_rate_per_hour", "active_assignments"):
                        if stored.get(key) != parsed[key]:
                            errors.append(f"raw usage mismatch: {stage}:{label}:{key}")
                observed = round(raw_before["balance_compute_units"] - raw_after["balance_compute_units"], 6)
                if record.get("observed_balance_delta_at_measurement") != observed:
                    errors.append(f"observed balance delta mismatch: {stage}")
                if observed < 0:
                    negative = True
                    errors.append(f"negative observed balance delta: {stage}")
                if raw_before["active_assignments"] != 0 or raw_after["active_assignments"] != 0:
                    errors.append(f"active assignments nonzero: {stage}")
                if record.get("measurement_kind") not in {"stage_boundary_observation", "delayed_read_only_reconciliation", "post_run_balance_observation"}:
                    errors.append(f"usage measurement kind invalid: {stage}")
                category = stage_map.get(stage)
                if category:
                    category_usage[category] = round(category_usage.get(category, 0.0) + observed, 6)
                    cap = EXPECTED_CAPS.get(category)
                    if cap is not None and observed > float(cap) + 1e-9:
                        cap_exceeded = True
                        errors.append(f"usage cap exceeded: {stage}: {observed} > {cap}")
                elif stage in {"post_run_balance", "final_reconciliation"} and observed > EXPECTED_CAPS["contingency"] + 1e-9:
                    cap_exceeded = True
                    errors.append(f"post-run balance delta exceeded contingency: {observed}")
                if stage.startswith("native_chunk"):
                    expected_state = next((c["state"] for c in policy["native_control"]["chunking"]["chunks"] if c["chunk"] == stage), None)
                    if record.get("state") not in (None, expected_state):
                        errors.append(f"per-chunk usage state mismatch for {stage}")
                observed_sum += observed
                parsed_records.append((stage, raw_before, raw_after, observed))
            observed_sum = round(observed_sum, 6)
            for category, total_delta in sorted(category_usage.items()):
                cap = EXPECTED_CAPS.get(category)
                if cap is not None and total_delta > float(cap) + 1e-9:
                    cap_exceeded = True
                    errors.append(f"usage category cap exceeded: {category}: {total_delta} > {cap}")
            if not parsed_records:
                total = final_balance = final_active = None
                errors.append("usage records empty")
            else:
                if abs(parsed_records[0][1]["balance_compute_units"] - TRUSTED_START_BALANCE) > 1e-9:
                    errors.append(f"usage starting balance does not equal fresh rebaseline {TRUSTED_START_BALANCE}")
                total = round(parsed_records[0][1]["balance_compute_units"] - parsed_records[-1][2]["balance_compute_units"], 6)
                final_balance = float(parsed_records[-1][2]["balance_compute_units"])
                final_active = int(parsed_records[-1][2]["active_assignments"])
                if abs(total - observed_sum) > 1e-9:
                    errors.append("usage total observed does not equal summed observed deltas")
                if total > EXPECTED_CAPS["total"] + 1e-9:
                    cap_exceeded = True
                    errors.append("usage total cap exceeded")
                if total > EXPECTED_CAPS["operational_stop_at_cumulative"] + 1e-9:
                    cap_exceeded = True
                    errors.append("usage operational stop exceeded")
                if final_balance < EXPECTED_CAPS["reserve_floor"] - 1e-9:
                    errors.append(f"final balance reserve floor breach: {final_balance} < {EXPECTED_CAPS['reserve_floor']}")
                if final_active != 0:
                    errors.append("final active assignment not zero")
                if records[-1].get("stage") not in {"post_run_balance", "final_reconciliation"}:
                    errors.append("post-run balance record missing or not last")
            expected_summary = {
                "all_readable": not any("unreadable" in e or "raw usage mismatch" in e for e in errors),
                "negative_delta": negative, "cap_exceeded": cap_exceeded,
                "active_assignment_remaining": final_active != 0 if final_active is not None else True,
                "total_observed_usage_compute_units": total,
                "final_balance_compute_units": final_balance,
                "final_active_assignments": final_active,
                "category_usage": category_usage,
            }
            for key, value in expected_summary.items():
                if run_usage.get(key) != value:
                    errors.append(f"run usage {key} mismatch: {run_usage.get(key)} != {value}")
            if run_usage.get("errors"):
                errors.append(f"run usage reports errors: {run_usage.get('errors')[:3]}")
            if len(run_usage.get("records", [])) != len(records):
                errors.append("run usage record count mismatch")
            if run_usage.get("starting_balance_compute_units") != TRUSTED_START_BALANCE:
                errors.append("run usage starting balance mismatch")
            usage_summary = run_usage
        except Exception as exc:
            errors.append(f"usage validation failure: {type(exc).__name__}: {exc}")
    if (dossier / "colab_active_assignments.json").is_file():
        active_doc = strict_json_load(dossier / "colab_active_assignments.json")
        if active_doc.get("schema") != "reversible-iris-color-change/bace-wave28-colab-active-assignments/1":
            errors.append("colab active assignments schema mismatch")
        if active_doc.get("all_assignments_stopped") is not True or active_doc.get("final_active_assignments") != 0:
            errors.append("stopped assignments zero / active assignments check failed")
        for obs in active_doc.get("observations", []):
            if int(obs.get("active_assignments", -1)) != 0:
                errors.append("active assignment observation nonzero")
    else:
        errors.append("colab_active_assignments.json missing")
    # Raw receipt cross-checks, privacy redaction, BA transient-failure rule, and zip retention.
    try:
        if not (dossier / "usage_receipts.json").is_file():
            raise ValueError("usage_receipts.json missing for raw evidence checks")
        usage_doc = strict_json_load(dossier / "usage_receipts.json")
        raw_outputs = usage_doc.get("raw_command_outputs", [])
        raw_by_name: dict[str, dict[str, Any]] = {}
        for item in raw_outputs:
            name = item.get("name")
            if not name:
                continue
            if name in raw_by_name:
                errors.append(f"duplicate raw command output name: {name}")
            raw_by_name[name] = item
        # Normalized usage records must match actual raw usage command outputs.
        for rec in usage_doc.get("records", []):
            stage = rec.get("stage")
            for side, key_name, key_raw, key_time in (("before", "before_receipt", "raw_before", "before_observed_at_utc"), ("after", "after_receipt", "raw_after", "after_observed_at_utc")):
                rname = rec.get(key_name)
                if not rname or rname not in raw_by_name:
                    errors.append(f"usage raw receipt missing for {stage}:{side}: {rname}")
                    continue
                entry = raw_by_name[rname]
                if entry.get("exit_code") != 0 or entry.get("stdout") != rec.get(key_raw):
                    errors.append(f"usage raw receipt content/exit mismatch for {stage}:{side}: {rname}")
                if key_time in rec and rec.get(key_time) != entry.get("started_at_utc"):
                    errors.append(f"usage raw receipt timestamp mismatch for {stage}:{side}: {rname}")
        # Raw sessions outputs must support zero active Wave28 assignments.
        raw_sessions = usage_doc.get("raw_sessions_outputs", [])
        sessions_by_name: dict[str, dict[str, Any]] = {}
        for item in raw_sessions:
            name = item.get("name")
            if not name:
                continue
            if name in sessions_by_name:
                errors.append(f"duplicate raw sessions output name: {name}")
            sessions_by_name[name] = item
            if item.get("exit_code") != 0 or "No active sessions found on server." not in item.get("stdout", ""):
                errors.append(f"raw sessions output does not show zero active sessions: {name}")
        for required_session_receipt in ("sessions_before_smoke", "sessions_after_smoke", "sessions_after_native_chunk1", "sessions_after_native_chunk2_retry", "sessions_after_native_chunk3", "sessions_final_wave28"):
            if required_session_receipt not in sessions_by_name:
                errors.append(f"required raw sessions receipt missing: {required_session_receipt}")
        active_doc = strict_json_load(dossier / "colab_active_assignments.json") if (dossier / "colab_active_assignments.json").is_file() else {}
        final_sessions_raw = sessions_by_name.get("sessions_final_wave28", {}).get("stdout")
        if active_doc.get("final_sessions_stdout") != final_sessions_raw:
            errors.append("active assignments final sessions output does not match raw sessions receipt")
        raw_obs_names = {item.get("name"): item for item in active_doc.get("raw_sessions_outputs", []) if item.get("name")}
        for name, item in sessions_by_name.items():
            if name in raw_obs_names and raw_obs_names[name].get("stdout") != item.get("stdout"):
                errors.append(f"active assignments raw sessions mismatch: {name}")
        # Redaction ledger and privacy scan.
        redaction_path = dossier / "provenance" / "redaction_ledger.json"
        if not redaction_path.is_file():
            errors.append("provenance/redaction_ledger.json missing")
        else:
            redaction_doc = strict_json_load(redaction_path)
            if redaction_doc.get("schema") != "reversible-iris-color-change/bace-wave28-redaction-ledger/1" or not redaction_doc.get("entries"):
                errors.append("redaction ledger schema/entries missing")
        forbidden_patterns = [
            ("host_home_path", re.compile(r"(?:/home/|/Users/|[A-Za-z]:\\Users\\)[A-Za-z0-9._-]+")),
            ("host_config_dotdir", re.compile(r"(?:^|[\s/])\.(?:config|local/share|ssh|aws|kube)/[A-Za-z0-9._-]+")),
            ("colab_unassign_url", re.compile(r"unassign/[A-Za-z0-9-]+")),
            ("host_pid_literal", re.compile(r"\bPID\s+\d{4,}\b")),
            ("colab_endpoint_id", re.compile(r"\bm-s-[a-z0-9-]{6,}\b")),
            ("credential_token", re.compile(r"\b(?:ghp_[A-Za-z0-9]{20,}|github_pat_[A-Za-z0-9_]{20,}|AIza[0-9A-Za-z_-]{30,}|ya29\.[0-9A-Za-z_-]{20,}|sk-[A-Za-z0-9]{20,})\b")),
        ]
        allowed_commit_literals = {policy.get("base_commit")}
        for rel, path in sorted(all_dossier_files.items()):
            if path.suffix == ".zip":
                continue
            try:
                text = path.read_text(encoding="utf-8", errors="ignore")
            except Exception:
                continue
            for rule_name, pattern in forbidden_patterns:
                if pattern.search(text):
                    errors.append(f"privacy redaction violation in {rel}: {rule_name}")
                    break
            for token in set(re.findall(r"\b[0-9a-f]{40}\b", text)):
                if token not in allowed_commit_literals:
                    errors.append(f"unreachable intermediate commit reference in {rel}: {token}")
        # BA transient infrastructure failure must be exactly one failure followed by one identical-payload retry.
        exec_names = sorted(name for name in raw_by_name if name.startswith("exec_"))
        expected_exec_names = sorted(["exec_smoke", "exec_native_ab", "exec_native_ba", "exec_native_ba_retry", "exec_native_bb"])
        if exec_names != expected_exec_names:
            errors.append(f"exec attempt set mismatch; expected exactly one BA failed attempt and one retry: {exec_names}")
        exec_results: dict[str, dict[str, Any]] = {}
        for name in expected_exec_names:
            entry = raw_by_name.get(name)
            if entry is None:
                continue
            stdout = entry.get("stdout", "")
            result_docs = []
            for line in stdout.splitlines():
                if line.startswith("WAVE28_RESULT "):
                    try:
                        result_docs.append(json.loads(line[len("WAVE28_RESULT "):]))
                    except Exception as exc:
                        errors.append(f"malformed WAVE28_RESULT in {name}: {exc}")
            if name == "exec_native_ba":
                if entry.get("exit_code") == 0 or "Connection was lost" not in entry.get("stderr", "") or result_docs:
                    errors.append("BA attempt1 must be a single transient connection-loss failure with no scientific result")
            else:
                if entry.get("exit_code") != 0 or len(result_docs) != 1:
                    errors.append(f"successful exec receipt invalid (exit/result count): {name}")
                else:
                    exec_results[name] = result_docs[0]
        if raw_by_name.get("download_native_ba", {}).get("exit_code") == 0:
            errors.append("failed BA attempt1 download must not have succeeded")
        if raw_by_name.get("download_native_ba_retry", {}).get("exit_code") != 0:
            errors.append("BA retry download receipt missing or failed")
        for stop_name in ("stop_smoke", "stop_native_ab", "stop_native_ba_retry", "stop_native_bb"):
            if raw_by_name.get(stop_name, {}).get("exit_code") != 0:
                errors.append(f"Wave28 session stop receipt missing/failed: {stop_name}")
        build_ba = raw_by_name.get("build_BA")
        build_ba_retry = raw_by_name.get("build_BA_retry")
        if not build_ba or not build_ba_retry:
            errors.append("BA build payload receipts missing")
        else:
            try:
                b1 = json.loads(build_ba.get("stdout", ""))
                b2 = json.loads(build_ba_retry.get("stdout", ""))
                if b1.get("state") != "BA" or b2.get("state") != "BA" or not b1.get("payload_sha256") or b1.get("payload_sha256") != b2.get("payload_sha256"):
                    errors.append("BA retry payload is not identical to the single failed attempt payload")
            except Exception as exc:
                errors.append(f"BA build receipt parse failure: {exc}")
        if not raw_by_name.get("build_smoke") or not raw_by_name.get("build_AB") or not raw_by_name.get("build_BB"):
            errors.append("smoke/AB/BB build payload receipts missing")
        transient = usage_doc.get("transient_infrastructure_failure", {})
        if transient.get("state") != "BA" or transient.get("attempt") != 1 or transient.get("retry_performed") is not True or transient.get("scientific_output_retained") is not False or transient.get("no_pose_selection_or_retry_to_seek_pass") is not True:
            errors.append("BA transient failure/retry declaration mismatch")
        # Retained raw zip bytes and extracted-content binding.
        zip_manifest_path = dossier / "provenance" / "remote_zips" / "manifest.json"
        zip_manifest = strict_json_load(zip_manifest_path) if zip_manifest_path.is_file() else {}
        if not zip_manifest_path.is_file() or zip_manifest.get("schema") != "reversible-iris-color-change/bace-wave28-remote-zips/1":
            errors.append("provenance/remote_zips/manifest.json missing or schema mismatch")
        corrections_path = dossier / "provenance" / "review_corrections.json"
        corrections_doc = strict_json_load(corrections_path) if corrections_path.is_file() else {"corrections": []}
        if corrections_doc.get("schema") != "reversible-iris-color-change/bace-wave28-review-corrections/2":
            errors.append("review corrections schema must be field-scoped v2")
        expected_allowed_patterns = {
            "rebuilt_atoms_ledger": review_correction_allowed_paths("rebuilt_atoms_ledger"),
            "summary": review_correction_allowed_paths("summary"),
        }
        if corrections_doc.get("allowed_json_path_patterns") != expected_allowed_patterns:
            errors.append("review corrections allowed_json_path_patterns do not match exact whitelist")
        corrections = {}
        for item in corrections_doc.get("corrections", []):
            key_pair = (item.get("zip"), item.get("member"))
            if key_pair in corrections:
                errors.append(f"duplicate review correction entry: {key_pair}")
            corrections[key_pair] = item
        state_map = {"smoke": "smoke", "AB": "AB", "BA": "BA", "BB": "BB"}
        exec_for_zip = {"smoke": "exec_smoke", "AB": "exec_native_ab", "BA": "exec_native_ba_retry", "BB": "exec_native_bb"}
        archive_manifest = strict_json_load(dossier / "native_pose_archive" / "manifest.json") if (dossier / "native_pose_archive" / "manifest.json").is_file() else {}
        archive_by_key = {}
        for item in archive_manifest.get("runs", []):
            archive_by_key[(item.get("state"), int(item.get("seed", -1)))] = item
        zip_text_exts = {".json", ".txt", ".log", ".md", ".csv", ".py"}
        for zip_key, state_key in state_map.items():
            item = zip_manifest.get("zips", {}).get(zip_key)
            if not isinstance(item, dict):
                errors.append(f"retained remote zip manifest entry missing: {zip_key}")
                continue
            try:
                zpath = safe_relative_path(dossier, item.get("path", ""), label=f"remote_zip:{zip_key}")
            except ValueError as exc:
                errors.append(f"retained remote zip unsafe path: {zip_key}: {exc}")
                continue
            if not zpath.is_file():
                errors.append(f"retained remote zip missing: {zip_key}")
                continue
            actual_sha = sha256_file(zpath)
            if actual_sha != item.get("sha256") or zpath.stat().st_size != item.get("bytes"):
                errors.append(f"retained remote zip hash/bytes mismatch: {zip_key}")
                continue
            exec_doc = exec_results.get(exec_for_zip[zip_key], {})
            if exec_doc.get("zip_sha256") != actual_sha:
                errors.append(f"retained remote zip hash does not match raw exec output: {zip_key}")
            raw_zip_bytes: dict[str, bytes] = {}
            try:
                def _on_zip_member(zinfo, data, _zk=zip_key, _store=raw_zip_bytes):
                    _store[zinfo.filename] = data
                    if Path(zinfo.filename).suffix.lower() in zip_text_exts:
                        text = data.decode("utf-8", errors="ignore")
                        for rule_name, pattern in forbidden_patterns:
                            if pattern.search(text):
                                errors.append(f"privacy redaction violation in zip {_zk}:{zinfo.filename}: {rule_name}")
                                break

                inspect_zip_bounded(
                    zpath,
                    max_members=500,
                    max_member_bytes=20 * 1024 * 1024,
                    max_total_bytes=200 * 1024 * 1024,
                    max_ratio=100.0,
                    min_ratio_check_bytes=1,
                    member_callback=_on_zip_member,
                )
            except Exception as exc:
                errors.append(f"retained remote zip invalid: {zip_key}: {exc}")
                continue
            members = {name: sha256_bytes(data) for name, data in raw_zip_bytes.items()}
            expected_members = expected_zip_members(None if state_key == "smoke" else state_key)
            actual_members = set(members)
            if not actual_members:
                errors.append(f"retained remote zip member set mismatch ({zip_key}): empty zip, expected {len(expected_members)} members")
            elif actual_members != expected_members:
                errors.append(
                    f"retained remote zip member set mismatch ({zip_key}): "
                    f"missing={sorted(expected_members - actual_members)}, unexpected={sorted(actual_members - expected_members)}"
                )
            if item.get("members") != members:
                errors.append(f"retained remote zip member manifest mismatch: {zip_key}")
            # Map zip members to dossier files and compare raw extracted content.
            base_dir = "native_controls/smoke" if state_key == "smoke" else f"native_controls/{state_key}"
            for member, member_sha in members.items():
                if member.startswith("poses/"):
                    fname = member.split("/", 1)[1]
                    m = re.search(r"seed(\d+)", fname)
                    seed = int(m.group(1)) if m else -1
                    entry = archive_by_key.get((state_key, seed))
                    dossier_rel = entry.get("pose_path") if entry else None
                elif member.startswith("logs/"):
                    fname = member.split("/", 1)[1]
                    m = re.search(r"seed(\d+)", fname)
                    seed = int(m.group(1)) if m else -1
                    entry = archive_by_key.get((state_key, seed))
                    dossier_rel = entry.get("log_path") if entry else None
                else:
                    dossier_rel = f"{base_dir}/{member}"
                dpath = dossier / dossier_rel if dossier_rel else None
                if dpath is None or not dpath.is_file():
                    errors.append(f"retained zip member has no dossier file: {zip_key}:{member}")
                    continue
                dossier_sha = sha256_file(dpath)
                correction = corrections.get((zip_key, member))
                if dossier_sha != member_sha:
                    if correction is None:
                        errors.append(f"retained zip extracted content mismatch: {zip_key}:{member}")
                    else:
                        if correction.get("raw_member_sha256") != member_sha or correction.get("corrected_sha256") != dossier_sha:
                            errors.append(f"retained zip review correction hash mismatch: {zip_key}:{member}")
                        state_name = "AA" if state_key == "smoke" else state_key
                        ledger_member = f"7D5B_{state_name}_rebuilt_atoms_ledger.json"
                        summary_member = "smoke_summary.json" if state_key == "smoke" else "native_summary.json"
                        if member not in {ledger_member, summary_member}:
                            errors.append(f"retained zip correction not allowed for scientific/non-metadata file: {zip_key}:{member}")
                            continue
                        kind = "rebuilt_atoms_ledger" if member == ledger_member else "summary"
                        if correction.get("member_kind") != kind:
                            errors.append(f"review correction member_kind mismatch: {zip_key}:{member}")
                        expected_paths = expected_allowed_patterns[kind]
                        if correction.get("allowed_json_path_patterns") != expected_paths:
                            errors.append(f"review correction allowed_json_path_patterns mismatch: {zip_key}:{member}")
                        try:
                            raw_json = json.loads(raw_zip_bytes[member].decode("utf-8"))
                            corrected_json = json.loads(dpath.read_text(encoding="utf-8"))
                        except Exception as exc:
                            errors.append(f"review correction JSON decode failure: {zip_key}:{member}: {exc}")
                            continue
                        observed = json_diff_paths(raw_json, corrected_json)
                        if not observed:
                            errors.append(f"review correction byte-only serialization change without allowed JSON diff: {zip_key}:{member}")
                        allowed_set = {(entry["op"], entry["path"]) for entry in expected_paths}
                        disallowed = [entry for entry in observed if (entry["op"], entry["path"]) not in allowed_set]
                        if disallowed:
                            errors.append(f"review correction disallowed JSON path(s) for {zip_key}:{member}: {disallowed[:5]}")
                        if correction.get("observed_json_diff_paths") != observed:
                            errors.append(f"review correction observed JSON diff mismatch: {zip_key}:{member}")
                elif correction is not None:
                    errors.append(f"retained zip correction declared but content matches raw member: {zip_key}:{member}")
            for (corr_zip, corr_member) in list(corrections):
                if corr_zip == zip_key and corr_member not in members:
                    errors.append(f"review correction references absent raw zip member: {corr_zip}:{corr_member}")
            # Compare raw exec result compact summary to committed artifacts.
            if state_key == "smoke":
                smoke_doc = strict_json_load(dossier / "native_controls/smoke/smoke_summary.json")
                if exec_doc.get("summary", {}).get("aa_rebuild_byte_identical") is not True or exec_doc.get("summary", {}).get("rebuilt_aa_pdbqt_sha256") != trust["aa_receptor"] or smoke_doc.get("rebuilt_aa_pdbqt_sha256") != trust["aa_receptor"]:
                    errors.append("smoke raw exec result does not match committed AA byte-identical summary")
            else:
                summary_doc = strict_json_load(dossier / f"native_controls/{state_key}/native_summary.json")
                res_sum = exec_doc.get("summary", {})
                if res_sum.get("state") != state_key or res_sum.get("status") != "completed" or res_sum.get("chunk") != summary_doc.get("chunk") or res_sum.get("runs_completed") != 4 or res_sum.get("runs_expected") != 4 or res_sum.get("runs_failed") != 0:
                    errors.append(f"raw exec result summary mismatch for {state_key}")
                if res_sum.get("total_modes") != summary_doc.get("total_modes") or res_sum.get("total_modes") != state_summary_recomputed[state_key]["modes_retained"]:
                    errors.append(f"raw exec total_modes mismatch for {state_key}")
                if res_sum.get("receptor_pdbqt_sha256") != summary_doc.get("receptor_pdbqt_sha256") or res_sum.get("receptor_pdbqt_sha256") != sha256_file(dossier / f"native_controls/{state_key}/7D5B_{state_key}.pdbqt"):
                    errors.append(f"raw exec receptor hash mismatch for {state_key}")
        # Executed source/payload pins retained in provenance.
        exec_source_manifest_path = dossier / "provenance" / "executed_source_manifest.json"
        if not exec_source_manifest_path.is_file():
            errors.append("provenance/executed_source_manifest.json missing")
        else:
            src_doc = strict_json_load(exec_source_manifest_path)
            if src_doc.get("schema") != "reversible-iris-color-change/bace-wave28-executed-source-manifest/1":
                errors.append("provenance executed source manifest schema mismatch")
            if src_doc.get("executed_commit") != "SQUASHED_INTO_RELEASE":
                errors.append("executed source manifest must use SQUASHED_INTO_RELEASE instead of intermediate commit dependency")
            stage_copy = dossier / "provenance" / "executed_stage_source.py"
            if not stage_copy.is_file() or sha256_file(stage_copy) != src_doc.get("executed_stage_source_sha256"):
                errors.append("provenance executed stage source copy/hash mismatch")
            if src_doc.get("executed_stage_source_sha256") != trust.get("executed_stage_source_sha256", EXECUTED_STAGE_SOURCE_SHA256):
                errors.append("provenance executed stage source SHA does not match pinned executed source")
            pins = src_doc.get("build_payload_pins", {})
            for bname in ("build_smoke", "build_AB", "build_BA", "build_BA_retry", "build_BB"):
                entry = raw_by_name.get(bname)
                if entry is None:
                    errors.append(f"build payload receipt missing: {bname}")
                    continue
                try:
                    payload_doc = json.loads(entry.get("stdout", ""))
                except Exception:
                    errors.append(f"build payload receipt malformed: {bname}")
                    continue
                pin = pins.get(bname, {})
                if payload_doc.get("payload_sha256") != pin.get("payload_sha256") or payload_doc.get("sha256") != pin.get("wrapper_sha256") or payload_doc.get("state") != pin.get("state") or payload_doc.get("stage") != pin.get("stage"):
                    errors.append(f"executed payload pin mismatch: {bname}")
            if pins.get("build_BA", {}).get("payload_sha256") != pins.get("build_BA_retry", {}).get("payload_sha256"):
                errors.append("executed source manifest BA retry payload SHA differs from failed attempt")

    except Exception as exc:
        errors.append(f"raw evidence validation failure: {type(exc).__name__}: {exc}")
    if usage_summary is not None:
        receipt_usage = receipt.get("usage", {})
        if receipt_usage.get("total_observed_usage_compute_units") != usage_summary.get("total_observed_usage_compute_units") or receipt_usage.get("final_balance_compute_units") != usage_summary.get("final_balance_compute_units"):
            errors.append("receipt usage summary mismatch")
    if native_gate.get("status") != status:
        errors.append("native gate status field does not match receipt status")
    if receipt.get("errors"):
        errors.append(f"complete receipt reports errors: {receipt.get('errors')[:3]}")
    if receipt.get("claims", {}).get("state_receptor_construction_performed") is not True:
        errors.append("complete dossier must record AB/BA/BB state receptor construction performed")
    if receipt.get("reuse_wave27_aa", {}).get("bound_receptor_sha256") != trust["aa_receptor"]:
        errors.append("receipt AA reuse receptor binding mismatch")
    report_path = dossier / "report.md"
    if not report_path.is_file():
        errors.append("report.md missing")
    else:
        report_text = report_path.read_text(encoding="utf-8")
        for state in STATES:
            summary = state_summary_recomputed[state]
            mechanism = summary["mechanism_summary"]
            expected_line = (
                f"| {state} | {str(summary['reused_from_wave27']).lower()} | {summary['runs_passed']}/{summary['runs']} | "
                f"{summary['modes_produced']} | {summary['modes_retained']} | {str(mechanism['any_rmsd_le2']).lower()} | "
                f"{str(mechanism['any_all_six_contacts']).lower()} | {str(mechanism['any_joint']).lower()} | "
                f"{mechanism['rmsd_capable_mode_count']} | {mechanism['contact_capable_mode_count']} | "
                f"{json.dumps(mechanism['contact_capable_rmsd_range_angstrom'])} | {mechanism['failure_mechanism']} |"
            )
            if expected_line not in report_text:
                errors.append(f"report.md derived mechanism line missing/mismatch for {state}")
            for seed in SEEDS:
                sm = summary.get("seed_mechanisms", {}).get(str(seed))
                if sm is None:
                    errors.append(f"report.md derived seed mechanism missing because run is absent for {state}:{seed}")
                    continue
                expected_seed_line = (
                    f"- {state} seed {seed}: failure_mechanism={sm['failure_mechanism']}; "
                    f"any_rmsd_le2={str(sm['any_rmsd_le2']).lower()}; any_all_six_contacts={str(sm['any_all_six_contacts']).lower()}; "
                    f"any_joint={str(sm['any_joint']).lower()}; rmsd_capable_modes={sm['rmsd_capable_mode_count']}; "
                    f"contact_capable_modes={sm['contact_capable_mode_count']}; "
                    f"contact_capable_rmsd_range_angstrom={json.dumps(sm['contact_capable_rmsd_range_angstrom'])}"
                )
                if expected_seed_line not in report_text:
                    errors.append(f"report.md derived seed mechanism line missing/mismatch for {state}:{seed}")
        if usage_summary is not None:
            if f"total=`{usage_summary.get('total_observed_usage_compute_units')}`" not in report_text or f"final_balance=`{usage_summary.get('final_balance_compute_units')}`" not in report_text:
                errors.append("report.md derived usage summary mismatch")
        disclosure = policy["preparation"]["repairs_disclosure"]
        if f"rebuilt_missing_heavy_atoms_excluding_oxt=`{disclosure['pdb2pqr_rebuilt_missing_heavy_atom_count_excluding_oxt']}`" not in report_text:
            errors.append("report.md PDB2PQR repair disclosure mismatch")
    native_ok = bool(len(all_runs) == 16 and all_seeds_ok and all(r["all_modes_retained"] for r in all_runs) and all(r["status"] == "completed" for r in all_runs))
    if status not in {PASS_STATUS, FAIL_STATUS, SMOKE_FAIL_STATUS, INTEGRITY_FAIL_STATUS}:
        errors.append(f"unexpected completed receipt status: {status}")
    if status == PASS_STATUS and not (smoke_ok and native_ok):
        errors.append("status mismatch: pass claimed but recomputed smoke/native acceptance failed")
    if status == FAIL_STATUS and (not smoke_ok or native_ok):
        errors.append("status mismatch: scientific-fail claimed but recomputed status differs")
    if status == SMOKE_FAIL_STATUS and smoke_ok:
        errors.append("status mismatch: smoke fail claimed but smoke hash matched")
    if status == INTEGRITY_FAIL_STATUS and smoke_ok and not errors:
        errors.append("status mismatch: integrity_or_budget_fail_closed claimed on clean dossier with no recorded failure")
    if status == PASS_STATUS and errors:
        errors.append("status mismatch: pass claimed with verification errors")
    if require_complete and len(all_runs) != 16:
        errors.append("incomplete outputs: fewer than 16 state/seed runs")
    return {"ok": len(errors) == 0, "schema": "reversible-iris-color-change/bace-wave28-verification/1", "status": status, "receipt_sha256": actual_receipt_sha, "policy_sha256": policy_sha, "native_runs": len(all_runs), "modes": sum(r["mode_count"] for r in all_runs), "smoke_ok": smoke_ok, "states": state_summary_recomputed, "errors": errors, "warnings": warnings}



def build_synthetic_fixture(base_dir: Path) -> dict[str, Any]:
    """Delegate synthetic fixture construction to wave28_self_test."""
    import wave28_self_test

    return wave28_self_test.build_synthetic_fixture(base_dir)


def run_self_test() -> dict[str, Any]:
    """Delegate synthetic self-test execution to wave28_self_test."""
    import wave28_self_test

    return wave28_self_test.run_self_test()


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=REPO_ROOT)
    parser.add_argument("--dossier", type=Path)
    parser.add_argument("--receipt-sha256")
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--mutation-tests", action="store_true")
    parser.add_argument("--json", action="store_true", dest="as_json", help="Emit JSON output (always JSON for --self-test)")
    args = parser.parse_args(argv)
    guard = offline_guard("network access blocked by --offline") if args.offline else None
    if guard is not None:
        guard.__enter__()
    try:
        if args.self_test:
            result = run_self_test()
            print(json.dumps(result, indent=2, sort_keys=True))
            return 0 if result["ok"] else 1
        if not args.receipt_sha256:
            print("production verification requires --receipt-sha256 (only --self-test may run without it)", file=sys.stderr)
            return 2
        self_result = None
        if args.mutation_tests:
            self_result = run_self_test()
            if not self_result["ok"]:
                print(json.dumps(self_result, indent=2, sort_keys=True))
                return 1
        repo_root = args.repo_root.resolve()
        dossier = args.dossier.resolve() if args.dossier else repo_root / DEFAULT_DOSSIER_REL
        result = verify_dossier(repo_root, dossier, args.receipt_sha256)
        if self_result is not None:
            result["self_test"] = self_result
            if not self_result["ok"]:
                result["ok"] = False
        if args.as_json:
            print(json.dumps(result, indent=2, sort_keys=True))
        else:
            print(("VERIFIED" if result["ok"] else "FAILED") + f": status={result.get('status')} receipt={result.get('receipt_sha256')}")
            for error in result.get("errors", []):
                print(f"ERROR: {error}", file=sys.stderr)
        return 0 if result["ok"] else 1
    finally:
        if guard is not None:
            guard.__exit__(None, None, None)


if __name__ == "__main__":
    raise SystemExit(main())
