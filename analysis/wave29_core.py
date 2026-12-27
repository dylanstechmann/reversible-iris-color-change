#!/usr/bin/env python3
"""Shared stdlib-only core utilities, parsers, and report renderer for Wave 29."""
from __future__ import annotations

import hashlib
import json
import math
import re
from pathlib import Path
from typing import Any

POLICY_REL = "analysis/bace_wave29_native_recognition_audit_policy.json"
DEFAULT_DOSSIER_REL = "analysis/bace-wave29-native-recognition-audit-run-2026-12-25"
GENERATOR_REL = "analysis/run_bace_wave29_native_recognition_audit.py"
VERIFIER_REL = "analysis/verify_bace_wave29_native_recognition_audit.py"
NOTEBOOK_PIN_REL = "notebooks/bace-compound-triage-colab.ipynb"
STATES = ("AA", "AB", "BA", "BB")
SEEDS = (20261215, 20261216, 20261217, 20261218)
TARGET_ORDER = ("7D2V", "7D5B")
REQUIRED_WORDING = "Distance contacts are not H-bond validation."
SCHEMA_ROOT = "reversible-iris-color-change/bace-wave29"
FORBIDDEN_EXTENSIONS = (".pdb", ".sdf", ".pdbqt", ".pqr", ".cif", ".zip")
MOVED_THRESHOLD_ANGSTROM = 0.001
MOVED_THRESHOLD_EPS = 1e-9
REQUIRED_DOSSIER_FILES = (
    "audit.json",
    "mode_water_diagnostics.json",
    "report.md",
    "no_actions.json",
    "input_manifest.json",
    "verification.json",
    "mutation_catalog.json",
    "output_manifest.json",
    "receipt.json",
)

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

_VINA_RESULT_RE = re.compile(r"(-?\d+(?:\.\d+)?)")
_NON_ALPHA_RE = re.compile(r"[^A-Za-z]")


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def json_bytes(obj: Any) -> bytes:
    return (json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=True) + "\n").encode("utf-8")


def write_bytes(path: Path, data: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_bytes(data)
    tmp.replace(path)


def write_json(path: Path, obj: Any) -> None:
    write_bytes(path, json_bytes(obj))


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
    if rel not in input_paths(policy):
        raise ValueError(f"input is not pinned by Wave29 policy: {rel}")
    return rel


def distance(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    return math.dist(a, b)


def coords(atom: dict[str, Any]) -> tuple[float, float, float]:
    return atom["x"], atom["y"], atom["z"]


def atom_identity(key: tuple[str, int, str, str]) -> str:
    chain, resseq, resname, atom = key
    return f"{chain}:{resname}:{resseq}:{atom}" if chain != "A" else f"{resname}:{resseq}:{atom}"


def state_prefix(state: str) -> str:
    directory = "smoke" if state == "AA" else state
    return f"analysis/bace-wave28-four-state-control-run-2026-12-25/native_controls/{directory}/7D5B_{state}"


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


def sdf_bonded_parent(sdf: dict[str, Any], atom_index: int) -> int:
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
    return {
        "serial_to_sdf": serial_to_sdf,
        "sdf_to_serial": {v: k for k, v in serial_to_sdf.items()},
        "atoms": atoms,
    }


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
            element = _NON_ALPHA_RE.sub("", name)[:1].upper()
        occupancy = float(line[54:60]) if len(line) >= 60 and line[54:60].strip() else None
        atoms.append({
            "name": name,
            "resname": resname,
            "chain": chain,
            "resseq": resseq,
            "element": element,
            "x": float(line[30:38]),
            "y": float(line[38:46]),
            "z": float(line[46:54]),
            "occupancy": occupancy,
            "key": (chain, resseq, resname, name),
        })
    return atoms


def parse_pdbqt_receptor(path: Path) -> list[dict[str, Any]]:
    atoms = []
    for lineno, line in enumerate(path.read_text(encoding="utf-8", errors="replace").splitlines(), start=1):
        if not line.startswith("ATOM"):
            continue
        tokens = line.split()
        if len(tokens) < 13:
            raise ValueError(
                f"malformed receptor PDBQT ATOM line {lineno} in {path.name}: expected >=13 tokens, got {len(tokens)}"
            )
        atoms.append({
            "serial": int(tokens[1]),
            "name": tokens[2],
            "resname": tokens[3],
            "chain": tokens[4],
            "resseq": int(tokens[5]),
            "x": float(tokens[6]),
            "y": float(tokens[7]),
            "z": float(tokens[8]),
            "occupancy": tokens[9],
            "charge": float(tokens[11]),
            "charge_token": tokens[11],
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
            match = _VINA_RESULT_RE.search(line.split("RESULT:", 1)[1])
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


def validate_pose_model(model: dict[str, Any], ligand_pdbqt: dict[str, Any], label: str) -> dict[int, tuple[float, float, float]]:
    if model["index_map"] != ligand_pdbqt["serial_to_sdf"]:
        raise ValueError(f"{label}: pose INDEX MAP differs from pinned native ligand")
    if len(model["atoms"]) != 31 or model["score"] is None:
        raise ValueError(f"{label}: pose atom/score count drift")
    pinned_by_serial = {atom["serial"]: atom for atom in ligand_pdbqt["atoms"]}
    heavy = {}
    for expected_serial, atom in enumerate(model["atoms"], start=1):
        if atom["serial"] != expected_serial:
            raise ValueError(f"{label}: non-contiguous pose serials")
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
    return heavy


def mode_run_specs(policy: dict[str, Any]) -> list[dict[str, Any]]:
    specs = []
    for seed in SEEDS:
        chunk = 1 if seed in SEEDS[:2] else 2
        pose_rel = f"analysis/bace-wave27-native-control-run-2026-12-24/native_control/wave27_native_chunk{chunk}/poses/7D2V_seed{seed}_poses.pdbqt"
        log_rel = f"analysis/bace-wave27-native-control-run-2026-12-24/native_control/wave27_native_chunk{chunk}/logs/7D2V_seed{seed}.log"
        specs.append({
            "target": "7D2V",
            "state": "AA",
            "seed": seed,
            "pose_rel": pinned(policy, pose_rel),
            "log_rel": pinned(policy, log_rel),
        })
    for state in STATES:
        for seed in SEEDS:
            stem = f"7D5B_seed{seed}" if state == "AA" else f"7D5B_{state}_seed{seed}"
            pose_rel = f"analysis/bace-wave28-four-state-control-run-2026-12-25/native_pose_archive/{state}/seed{seed}/{stem}_poses.pdbqt"
            log_rel = f"analysis/bace-wave28-four-state-control-run-2026-12-25/native_pose_archive/{state}/seed{seed}/{stem}.log"
            specs.append({
                "target": "7D5B",
                "state": state,
                "seed": seed,
                "pose_rel": pinned(policy, pose_rel),
                "log_rel": pinned(policy, log_rel),
            })
    return specs


def derive_preparation_from_raw(
    selected_atoms: list[dict[str, Any]],
    pdb_atoms: list[dict[str, Any]],
    pdbqt_atoms: list[dict[str, Any]],
    state: str,
) -> dict[str, Any]:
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
    retained_keys: list[tuple[str, int, str, str]] = []
    moved_keys: list[tuple[str, int, str, str]] = []
    threshold = MOVED_THRESHOLD_ANGSTROM + MOVED_THRESHOLD_EPS
    for key in sorted(selected_heavy):
        displacement = distance(coords(selected_heavy[key]), coords(hyd_heavy[key]))
        if displacement > threshold:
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


def mutation_catalog(minimum_required: int = 36) -> dict[str, Any]:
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
        "minimum_required": minimum_required,
        "case_count": len(cases),
        "catalog_only": True,
        "contains_execution_results": False,
        "execution_required": True,
        "executed_by": f"{VERIFIER_REL} --self-test",
        "all_cases_expected_rejected": True,
        "cases": cases,
    }


def render_report(audit: dict[str, Any], input_count: int = 88) -> str:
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
        lookup = {
            (item["ligand_atom"], item["receptor"]): item["distance_angstrom"]
            for item in contacts["states"][state]["catalytic_contact_distances"]
        }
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
        lines.append(
            f"| {item['range']} | {item['sequence']} | {item['classification']} | {item['heavy_atom_count']} | {item['attached_hydrogen_count']} |"
        )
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
        f"The generator itself does not execute the standalone verifier, mutation self-test, deterministic regeneration, or relocation check, and `mutation_catalog.json` stores mutation cases only, not execution results. Separate harnesses execute those checks: the focused tests run deterministic regeneration into a temporary destination and a real relocated-archive verification using all {input_count} declared inputs; `--self-test` executes the mutation catalog; CI runs standalone pinned verification and the unified verifier. `verification.json` distinguishes these separately executed checks from generation-time checks.",
        "",
    ])
    return "\n".join(lines)
