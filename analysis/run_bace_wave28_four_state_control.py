#!/usr/bin/env python3
"""Wave28 local preflight, Colab payload builder and dossier finalizer.

Wave28 reuses the four Wave27 AA BACE2 native-control runs and constructs/docks
only the three remaining deposited-altloc combinations AB, BA and BB from the
7D5B raw mmCIF. This script never docks candidates, never enumerates 2^15
altloc combinations, never invents sidechain coordinates and never clears the
native gate. Remote execution is limited to the authorized Colab CPU smoke and
three one-state chunks.
"""
from __future__ import annotations

import argparse
import base64
import gzip
import hashlib
import json
import os
import math
import re
import shlex
import shutil
import sys
import tempfile
import zipfile
from pathlib import Path

_ANALYSIS_DIR = Path(__file__).resolve().parent
if str(_ANALYSIS_DIR) not in sys.path:
    sys.path.insert(0, str(_ANALYSIS_DIR))
from wave_common import inspect_zip_bounded, safe_extract_zip, safe_relative_path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
ANALYSIS = REPO_ROOT / "analysis"
POLICY_REL = "analysis/bace_wave28_four_state_control_policy.json"
DOSSIER_REL = "analysis/bace-wave28-four-state-control-run-2026-12-25"
STAGE_TEMPLATE = "analysis/wave28_colab_stage.py"
VERIFIER_REL = "analysis/verify_bace_wave28_four_state_control.py"
TESTS_REL = "analysis/test_bace_wave28_four_state_control.py"
REQUIREMENTS_REL = "analysis/wave28-colab-requirements.txt"
HEX64 = re.compile(r"^[0-9a-f]{64}$")
STATES = ("AA", "AB", "BA", "BB")
NEW_STATES = ("AB", "BA", "BB")
SEEDS = (20261215, 20261216, 20261217, 20261218)
TARGET = "7D5B"
AA_EXPECTED_PDBQT_SHA256 = "acc58a5913d9f05c21ac310f315d80145e1905dbb151b9d2cec2bffe55d8aecc"
PASS_STATUS = "four_state_control_passed_under_predeclared_settings"
FAIL_STATUS = "four_state_control_completed_with_state_failures"
PENDING_STATUS = "pending_preflight_colab_not_executed"
SMOKE_FAIL_STATUS = "smoke_failed_fail_closed"
INTEGRITY_FAIL_STATUS = "integrity_or_budget_fail_closed"
WAVE27_SOURCE_RUNS = {
    20261215: ("wave27_native_chunk3", "3"),
    20261216: ("wave27_native_chunk3", "3"),
    20261217: ("wave27_native_chunk4", "4"),
    20261218: ("wave27_native_chunk4", "4"),
}


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(Path(path).read_bytes())


def json_bytes(obj: Any) -> bytes:
    return (json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=True) + "\n").encode("utf-8")


def write_json(path: Path, obj: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_bytes(json_bytes(obj))
    tmp.replace(path)


def write_bytes_atomic(path: Path, data: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_bytes(data)
    tmp.replace(path)


def write_text_atomic(path: Path, text: str) -> None:
    write_bytes_atomic(path, text.encode("utf-8"))


def strict_json_load(path: Path) -> Any:
    def reject_constant(value: str):
        raise ValueError(f"non-finite JSON constant: {value}")

    def pairs_hook(pairs):
        out = {}
        for key, value in pairs:
            if key in out:
                raise ValueError(f"duplicate JSON key: {key}")
            out[key] = value
        return out

    return json.loads(Path(path).read_text(encoding="utf-8"), object_pairs_hook=pairs_hook, parse_constant=reject_constant)


def load_policy() -> dict[str, Any]:
    return strict_json_load(REPO_ROOT / POLICY_REL)


def requirements_text() -> str:
    return (REPO_ROOT / REQUIREMENTS_REL).read_text(encoding="utf-8")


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


def raw_chain_rows(cif_path: Path) -> list[dict[str, str]]:
    return [
        row
        for row in parse_mmcif_atom_site(cif_path)
        if row.get("auth_asym_id") == "A"
        and row.get("group_PDB") == "ATOM"
        and row.get("label_entity_id") == "1"
        and row.get("pdbx_PDB_model_num") == "1"
    ]


def altloc_map(cif_path: Path) -> dict[tuple[int, str], set[str]]:
    out: dict[tuple[int, str], set[str]] = {}
    for row in raw_chain_rows(cif_path):
        alt = row.get("label_alt_id", ".")
        if alt in (".", "?", ""):
            continue
        out.setdefault((int(row["auth_seq_id"]), row["auth_comp_id"]), set()).add(alt)
    return out


def selectors(policy: dict[str, Any]) -> dict[str, Any]:
    source = REPO_ROOT / policy["selectors"]["source"]
    data = strict_json_load(source)
    wanted = {("134", "ILE"): "ILE134", ("245", "THR"): "THR245"}
    variable_records = []
    for index, record in enumerate(data["records"]):
        key = record["atom_keys"][0]
        pair = (key["auth_seq"], key["auth_resname"])
        if key["entry"] != "7D5B" or key["auth_chain"] != "A" or pair not in wanted:
            continue
        variable_records.append(
            {
                "source_record_index": index,
                "source_record_sha256": sha256_bytes(json_bytes(record)),
                "state_id": record["state_id"],
                "entry": key["entry"],
                "auth_chain": key["auth_chain"],
                "auth_resname": key["auth_resname"],
                "auth_seq": key["auth_seq"],
                "label_seq": key["label_seq"],
                "label_resname": key["label_resname"],
                "altloc": record["altloc"],
                "atom_count": record["atom_count"],
                "positive_heavy_atom_count": record["positive_heavy_atom_count"],
                "required_heavy_atom_names": record["required_heavy_atom_names"],
                "coordinate_sha256": record["coordinate_sha256"],
                "occupancies": record["occupancies"],
                "occupancy_rewritten": record["occupancy_rewritten"],
                "coordinate_averaged": record["coordinate_averaged"],
                "altloc_union": record["altloc_union"],
                "A_promoted": record["A_promoted"],
                "all_atom_geometry_status": record["all_atom_geometry_status"],
                "local_status": "MEASURED_NOT_INDEPENDENTLY_VALIDATED",
            }
        )
    if len(variable_records) != 4:
        raise SystemExit(f"expected four variable ILE134/THR245 altloc records, got {len(variable_records)}")
    by_pair: dict[str, dict[str, Any]] = {}
    for record in variable_records:
        by_pair.setdefault(record["auth_resname"] + record["auth_seq"], {})[record["altloc"]] = record
    variable_residues = []
    for resname, resseq, label_seq, identifier in (("ILE", "134", "122", "ILE134"), ("THR", "245", "233", "THR245")):
        items = by_pair.get(resname + resseq, {})
        if set(items) != {"A", "B"}:
            raise SystemExit(f"missing A/B altloc records for {identifier}")
        variable_residues.append(
            {
                "id": identifier,
                "auth_chain": "A",
                "auth_resname": resname,
                "auth_seq": int(resseq),
                "label_seq": int(label_seq),
                "atom_count_per_altloc": items["A"]["atom_count"],
                "required_heavy_atom_names": items["A"]["required_heavy_atom_names"],
                "altloc_coordinate_sha256": {"A": items["A"]["coordinate_sha256"], "B": items["B"]["coordinate_sha256"]},
                "altloc_occupancies": {"A": items["A"]["occupancies"], "B": items["B"]["occupancies"]},
                "records": {"A": items["A"], "B": items["B"]},
            }
        )
    raw = REPO_ROOT / policy["inputs"]["raw_cif_7D5B"]["path"]
    amap = altloc_map(raw)
    if len(amap) != 15:
        raise SystemExit(f"expected 15 altloc residues, got {len(amap)}")
    other = []
    for (resseq, resname), states in sorted(amap.items()):
        if (resseq, resname) in {(134, "ILE"), (245, "THR")}:
            continue
        other.append(
            {
                "resseq": resseq,
                "resname": resname,
                "states": sorted(states),
                "selected": "A" if "A" in states else sorted(states)[0],
                "policy": "A-selected complete proxy",
            }
        )
    if len(other) != 13:
        raise SystemExit(f"expected 13 other altloc residues, got {len(other)}")
    combinations = []
    for combo in policy["selectors"]["combinations"]:
        combinations.append(
            {
                "id": combo["id"],
                "ILE134_altloc": combo["ile134_altloc"],
                "THR245_altloc": combo["thr245_altloc"],
                "reused_from_wave27": bool(combo["reused_from_wave27"]),
                "observed_global_conformer": False,
            }
        )
    return {
        "schema": "reversible-iris-color-change/bace-wave28-selectors/1",
        "source": policy["selectors"]["source"],
        "source_sha256": policy["selectors"]["source_sha256"],
        "raw_cif": policy["inputs"]["raw_cif_7D5B"]["path"],
        "raw_cif_sha256": policy["inputs"]["raw_cif_7D5B"]["sha256"],
        "variable_residues": variable_residues,
        "records": variable_records,
        "other_altloc_residues": other,
        "other_altloc_count": len(other),
        "other_altloc_policy": policy["selectors"]["other_altloc_policy"],
        "combinations": combinations,
        "declarative_only": True,
        "local_altloc_selector_generated_coordinates": False,
        "local_altloc_selector_sidechain_invention": False,
        "local_altloc_selector_coordinate_generation": False,
        "candidate_2_pow_15_generation": False,
        "no_2_pow_15": True,
        "altloc_union": False,
        "altloc_averaging": False,
        "combinations_are_not_observed_global_conformers": True,
        "receptor_construction": False,
        "docking": False,
        "full_candidate_claim": False,
        "interpretation": "Four deposited 7D5B chain-A ILE134/THR245 altloc selector combinations with the other 13 altlocs fixed to A; combinations are not observed global conformers and not a native-state resolution.",
    }


def preflight() -> dict[str, Any]:
    policy = load_policy()
    errors: list[str] = []
    if policy.get("schema") != "reversible-iris-color-change/bace-wave28-four-state-control-policy/1":
        errors.append("unexpected policy schema")
    if policy.get("branch") != "wave28-four-state-control-2026-12-25":
        errors.append("unexpected branch")
    if policy.get("base_commit") != "349ea3a7a6a2459c4b684a8e8eea1c677beb0024":
        errors.append("unexpected base commit")
    checked_inputs = 0
    for name, item in sorted(policy["inputs"].items()):
        path = REPO_ROOT / item["path"]
        checked_inputs += 1
        if not path.is_file():
            errors.append(f"missing input {name}: {item['path']}")
        elif sha256_file(path) != item["sha256"]:
            errors.append(f"input hash mismatch {name}: {item['path']}")
    if policy["inputs"]["wave27_aa_receptor"]["sha256"] != AA_EXPECTED_PDBQT_SHA256:
        errors.append("AA receptor hash pin mismatch")
    starting_usage = policy["authorization"]["starting_usage"]
    if starting_usage.get("balance_compute_units") != 2217.78:
        errors.append("fresh rebaseline starting balance pin mismatch")
    if starting_usage.get("active_assignments") != 0:
        errors.append("fresh rebaseline active assignments must be 0")
    readings = policy["authorization"].get("external_unattributed_readings", [])
    if [item.get("balance_compute_units") for item in readings] != [2233.85, 2217.96, 2217.78] or any(
        item.get("disposition") != "EXTERNAL_UNATTRIBUTED_NOT_WAVE28" for item in readings
    ):
        errors.append("external unattributed readings or dispositions mismatch")
    if policy["authorization"].get("external_unattributed_usage_compute_units") != 16.07 or policy["authorization"].get(
        "external_unattributed_usage_excluded_from_wave28_caps"
    ) is not True:
        errors.append("external unattributed usage exclusion mismatch")
    rebaseline = policy["authorization"].get("rebaseline", {})
    if rebaseline != {
        "authorized_by_owner": True,
        "caps_unchanged": True,
        "external_unattributed_usage_compute_units": 16.07,
        "external_unattributed_usage_excluded": True,
        "fresh_start_balance_compute_units": 2217.78,
        "previous_start_balance_compute_units": 2233.85,
        "reason": "Foreign active Colab session and external account consumption reduced observed balance from 2233.85 to 2217.78 before any Wave28 remote job; fresh reading showed 0 active assignments and balance safely above caps/reserve floor. Caps remain total 50, operational stop 45, reserve floor 20 relative to the fresh baseline.",
    }:
        errors.append("rebaseline policy block mismatch")
    caps = policy["authorization"]["caps_compute_units"]
    expected_caps = {"total": 50, "native": 20, "smoke": 1, "contingency": 4, "retrieval_idle": 2, "audit": 0, "operational_stop_at_cumulative": 45, "reserve_floor": 20}
    if caps != expected_caps:
        errors.append(f"budget caps mismatch: {caps}")
    if policy["native_control"]["vina"] != {
        "all_modes_retained": True,
        "cpu": 1,
        "energy_range": 1000.0,
        "exhaustiveness": 64,
        "min_rmsd": 1.0,
        "n_poses": 80,
        "seed_from_list": True,
        "sf_name": "vina",
        "version": "1.2.7",
    }:
        errors.append("Vina settings mismatch")
    for rel in (STAGE_TEMPLATE, REQUIREMENTS_REL):
        if not (REPO_ROOT / rel).is_file():
            errors.append(f"missing orchestration file: {rel}")
    req_text = requirements_text()
    if "pdb2pqr==3.8.0 --hash=sha256:e4bb6a51bd40faaf3a9c012c2a5057cb4e0afbb927c7e6706852172d115a253e" not in req_text:
        errors.append("requirements do not pin PDB2PQR 3.8.0 with required hash")
    if "vina==1.2.7" not in req_text or "meeko==0.8.0" not in req_text:
        errors.append("requirements missing vina/meeko pin")
    raw = REPO_ROOT / policy["inputs"]["raw_cif_7D5B"]["path"]
    rows = raw_chain_rows(raw)
    amap = altloc_map(raw)
    if len(rows) != 2921 or len(amap) != 15:
        errors.append(f"raw CIF selection counts unexpected: chain={len(rows)} altlocs={len(amap)}")
    try:
        doc = selectors(policy)
        if len(doc["other_altloc_residues"]) != 13 or len(doc["variable_residues"]) != 2:
            errors.append("selector document counts mismatch")
        for variable in doc["variable_residues"]:
            for alt in ("A", "B"):
                if len(variable["altloc_coordinate_sha256"][alt]) != 64:
                    errors.append(f"invalid state hash: {variable['id']}:{alt}")
    except Exception as exc:
        errors.append(f"selector validation failed: {type(exc).__name__}: {exc}")
    aa_source_runs = []
    for seed in SEEDS:
        entry = next((run for run in policy["reuse_wave27_aa"]["runs"] if int(run["seed"]) == seed), None)
        if entry is None:
            errors.append(f"Wave27 AA source run missing from policy: {seed}")
            continue
        for label, key in (("pose", "pose_path"), ("log", "log_path"), ("summary", "source_summary_path")):
            path = REPO_ROOT / entry[f"{ 'source_summary_path' if label == 'summary' else key}"]
            expected_key = {"pose": "pose_sha256", "log": "log_sha256", "summary": "source_summary_sha256"}[label]
            if not path.is_file() or sha256_file(path) != entry[expected_key]:
                errors.append(f"Wave27 AA {label} missing or hash mismatch for seed {seed}")
        aa_source_runs.append(seed)
    return {
        "ok": not errors,
        "schema": "reversible-iris-color-change/bace-wave28-preflight/1",
        "policy_sha256": sha256_file(REPO_ROOT / POLICY_REL),
        "checked_inputs": checked_inputs,
        "raw_cif_chain_rows": len(rows),
        "raw_cif_altloc_residues": len(amap),
        "other_altloc_count": 13,
        "variable_residues": ["ILE134", "THR245"],
        "new_states": list(NEW_STATES),
        "reused_aa_seeds": aa_source_runs,
        "aa_expected_pdbqt_sha256": AA_EXPECTED_PDBQT_SHA256,
        "starting_balance_compute_units": float(starting_usage["balance_compute_units"]),
        "errors": errors,
    }


def payload_files(policy: dict[str, Any], selectors_doc: dict[str, Any]) -> tuple[dict[str, str], dict[str, str]]:
    sources = {
        "7D5B.cif": policy["inputs"]["raw_cif_7D5B"]["path"],
        "7D5B_66F_native.pdbqt": policy["inputs"]["native_ligand_7D5B"]["path"],
        "7D5B_66F.sdf": policy["inputs"]["reference_sdf_7D5B"]["path"],
        "7D5B_66F.json": policy["inputs"]["reference_json_7D5B"]["path"],
        "7D5B-native-contact-report.json": policy["inputs"]["native_contact_report_7D5B"]["path"],
        "box_definitions.json": policy["inputs"]["boxes"]["path"],
        "local_state_geometry.json": policy["inputs"]["wave20_local_state_geometry"]["path"],
    }
    files: dict[str, str] = {}
    hashes: dict[str, str] = {}
    for name, rel in sources.items():
        data = (REPO_ROOT / rel).read_bytes()
        files[name] = base64.b64encode(data).decode("ascii")
        hashes[name] = sha256_bytes(data)
    selector_bytes = json_bytes(selectors_doc)
    files["wave28_selectors.json"] = base64.b64encode(selector_bytes).decode("ascii")
    hashes["wave28_selectors.json"] = sha256_bytes(selector_bytes)
    return files, hashes


def state_runs(policy: dict[str, Any], state: str) -> list[dict[str, Any]]:
    target = policy["native_control"]
    return [
        {
            "state": state,
            "target": TARGET,
            "seed": seed,
            "ligand": "7D5B_66F_native.pdbqt",
            "receptor": f"7D5B_{state}.pdbqt",
            "center": target["box_center_angstrom"],
            "box_size": target["box_size_angstrom"],
            "settings": target["vina"],
        }
        for seed in SEEDS
    ]


def inject_payload(script_text: str, payload: dict[str, Any]) -> str:
    encoded = base64.b64encode(gzip.compress(json_bytes(payload), compresslevel=9)).decode("ascii")
    sentinel = 'PAYLOAD_B64 = "__WAVE28_PAYLOAD__"'
    if sentinel not in script_text:
        raise SystemExit("stage template payload sentinel missing")
    return script_text.replace(sentinel, 'PAYLOAD_B64 = "' + encoded + '"')


WRAPPER_TEMPLATE = """#!/usr/bin/env python3
import base64
import os
import subprocess
import sys
import tempfile
from pathlib import Path

BODY = base64.b64decode({body!r})

def main() -> int:
    work_root = Path(tempfile.mkdtemp(prefix="wave28-exec-"))
    os.chmod(work_root, 0o700)
    venv = work_root / "venv"
    py = venv / "bin" / "python"
    apt_env = {{**os.environ, "DEBIAN_FRONTEND": "noninteractive"}}
    apt = subprocess.run(["apt-get", "install", "-y", "python3.12-venv"], env=apt_env, capture_output=True, text=True, check=False, timeout=300)
    print("wave28 apt exit", apt.returncode, flush=True)
    if apt.returncode != 0:
        subprocess.run(["apt-get", "update", "-qq"], env=apt_env, capture_output=True, text=True, check=False, timeout=180)
        apt = subprocess.run(["apt-get", "install", "-y", "python3.12-venv"], env=apt_env, capture_output=True, text=True, check=False, timeout=300)
        if apt.returncode != 0:
            print(apt.stdout[-2000:], apt.stderr[-2000:], flush=True)
    proc = subprocess.run(["/usr/bin/python3.12", "-m", "venv", str(venv)], capture_output=True, text=True, check=False, timeout=300)
    if proc.returncode != 0 or not py.is_file():
        print("wave28 python3.12 venv creation failed", proc.returncode, proc.stdout[-2000:], proc.stderr[-2000:], flush=True)
        return 1
    body = work_root / "exec_body.py"
    body.write_bytes(BODY)
    env = {{**os.environ, "WAVE28_STAGE_VENV": "1"}}
    try:
        proc = subprocess.run([str(py), str(body)], env=env, stdout=sys.stdout, stderr=sys.stderr, check=False, timeout=1650)
    except subprocess.TimeoutExpired:
        print("wave28 child timed out after 1650s", flush=True)
        return 124
    print("wave28 child exit", proc.returncode, flush=True)
    return int(proc.returncode)

if __name__ == "__main__":
    raise SystemExit(main())
"""


def write_wrapper(body_text: str, out_path: Path) -> Path:
    encoded = base64.b64encode(body_text.encode("utf-8")).decode("ascii")
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(WRAPPER_TEMPLATE.format(body=encoded), encoding="utf-8")
    return out_path


def build_remote(stage: str, state: str | None, out_path: Path) -> dict[str, Any]:
    policy = load_policy()
    selectors_doc = selectors(policy)
    files, hashes = payload_files(policy, selectors_doc)
    if stage == "smoke":
        payload = {
            "stage": "smoke",
            "state": "AA",
            "requirements": requirements_text(),
            "files": files,
            "input_hashes": hashes,
            "selectors": selectors_doc,
            "settings": policy["native_control"]["vina"],
            "expected_aa_pdbqt_sha256": AA_EXPECTED_PDBQT_SHA256,
            "runs": [],
        }
    elif stage == "native":
        if state not in NEW_STATES:
            raise SystemExit("native state must be AB, BA or BB")
        chunk = next(item["chunk"] for item in policy["native_control"]["chunking"]["chunks"] if item["state"] == state)
        payload = {
            "stage": "native",
            "state": state,
            "chunk": chunk,
            "requirements": requirements_text(),
            "files": files,
            "input_hashes": hashes,
            "selectors": selectors_doc,
            "settings": policy["native_control"]["vina"],
            "runs": state_runs(policy, state),
        }
    else:
        raise SystemExit("stage must be smoke or native")
    template = (REPO_ROOT / STAGE_TEMPLATE).read_text(encoding="utf-8")
    rendered = inject_payload(template, payload)
    out_path = write_wrapper(rendered, Path(out_path))
    return {
        "ok": True,
        "stage": stage,
        "state": state,
        "chunk": payload.get("chunk"),
        "path": str(out_path),
        "bytes": out_path.stat().st_size,
        "sha256": sha256_file(out_path),
        "payload_sha256": sha256_bytes(json_bytes(payload)),
    }


def parse_pdbqt_models(path: Path) -> list[dict[str, Any]]:
    text = Path(path).read_text(encoding="utf-8", errors="replace")
    lines = text.splitlines()
    index_map: dict[int, int] = {}
    for line in lines:
        if line.startswith("REMARK INDEX MAP"):
            values = [int(token) for token in line.split()[3:]]
            for input_idx, pdbqt_idx in zip(values[0::2], values[1::2]):
                index_map[pdbqt_idx] = input_idx
    models: list[dict[str, Any]] = []
    current: dict[str, Any] | None = None
    for line in lines:
        if line.startswith("MODEL"):
            if current is not None:
                models.append(current)
            current = {"score": None, "atoms": []}
        elif line.startswith("REMARK VINA RESULT:") and current is not None:
            match = re.search(r"REMARK VINA RESULT:\s+(-?\d+(?:\.\d+)?)", line)
            if match:
                current["score"] = float(match.group(1))
        elif line.startswith("ATOM") and current is not None:
            tokens = line.split()
            if len(tokens) >= 12:
                current["atoms"].append({"serial": int(tokens[1]), "name": tokens[2], "x": float(tokens[5]), "y": float(tokens[6]), "z": float(tokens[7]), "ad_type": tokens[11]})
        elif line.startswith("ENDMDL") and current is not None:
            models.append(current)
            current = None
    if current is not None:
        models.append(current)
    if not models:
        raise ValueError(f"no pose models in {path}")
    for model in models:
        model["index_map"] = dict(index_map)
    return models


def pose_heavy_coordinates(model: dict[str, Any], heavy_count: int) -> dict[int, tuple[float, float, float]]:
    coords: dict[int, tuple[float, float, float]] = {}
    index_map = model["index_map"]
    for atom in model["atoms"]:
        input_idx = index_map.get(atom["serial"], atom["serial"])
        if input_idx <= heavy_count:
            if (input_idx - 1) in coords:
                raise ValueError("duplicate pose heavy atom mapping")
            coords[input_idx - 1] = (atom["x"], atom["y"], atom["z"])
    if len(coords) != heavy_count:
        raise ValueError(f"pose heavy atom count mismatch: {len(coords)} vs {heavy_count}")
    return coords


def load_reference_geometry(policy: dict[str, Any]) -> dict[str, Any]:
    from rdkit import Chem

    target = policy["native_control"]
    sdf_path = REPO_ROOT / target["reference_sdf"]
    meta_path = REPO_ROOT / target["reference_json"]
    mol = Chem.SDMolSupplier(str(sdf_path), removeHs=False)[0]
    if mol is None:
        raise ValueError(f"cannot read reference pose SDF: {sdf_path}")
    conf = mol.GetConformer()
    coords = [(conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z) for i in range(mol.GetNumAtoms())]
    meta = strict_json_load(meta_path)
    atom_names: dict[int, str] = {}
    for index, point in enumerate(coords):
        matches = [item["atom"] for item in meta["atoms"] if math.dist(point, item["xyz"]) < 1e-4]
        if len(matches) != 1:
            raise ValueError(f"reference atom name mapping failed for {TARGET} atom {index}")
        atom_names[index] = matches[0]
    automorphisms = [tuple(match) for match in mol.GetSubstructMatches(mol, uniquify=False, useChirality=True)]
    return {
        "coords": coords,
        "atom_name_to_index": {name: index for index, name in atom_names.items()},
        "automorphisms": automorphisms,
        "heavy_atom_count": mol.GetNumAtoms(),
    }


def load_receptor_coordinates(path: Path) -> dict[tuple[int, str, str], tuple[float, float, float]]:
    coords: dict[tuple[int, str, str], tuple[float, float, float]] = {}
    for line in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.startswith("ATOM"):
            continue
        tokens = line.split()
        if len(tokens) < 13 or tokens[4] != "A":
            continue
        if tokens[12].strip().upper().startswith("H"):
            continue
        coords[(int(tokens[5]), tokens[3], tokens[2])] = (float(tokens[6]), float(tokens[7]), float(tokens[8]))
    return coords


def symmetry_aware_rmsd(ref_coords, pose_coords, automorphisms) -> float:
    best = float("inf")
    for perm in automorphisms:
        total = 0.0
        for index, ref_point in enumerate(ref_coords):
            pose_point = pose_coords[perm[index]]
            total += (ref_point[0] - pose_point[0]) ** 2 + (ref_point[1] - pose_point[1]) ** 2 + (ref_point[2] - pose_point[2]) ** 2
        value = math.sqrt(total / len(ref_coords))
        if value < best:
            best = value
    return best


def contact_recovery(ref, receptor_coords, pose_coords, required_contacts, native_contacts):
    best_required = -1
    best_details: list[dict[str, Any]] = []
    best_native = -1
    for perm in ref["automorphisms"]:
        details = []
        count = 0
        for contact in required_contacts:
            rec = contact["receptor"]
            key = (int(rec["resseq"]), rec["resname"], rec["atom"])
            if key not in receptor_coords:
                raise ValueError(f"required receptor atom missing: {rec}")
            pose_index = perm[ref["atom_name_to_index"][contact["ligand_atom"]]]
            distance = math.dist(receptor_coords[key], pose_coords[pose_index])
            cutoff = float(contact["recovery_cutoff_angstrom"])
            ok = distance <= cutoff + 1e-9
            count += int(ok)
            details.append(
                {
                    "receptor": f"{rec['resname']}:{rec['resseq']}:{rec['atom']}",
                    "ligand_atom": contact["ligand_atom"],
                    "distance_angstrom": round(distance, 4),
                    "cutoff_angstrom": cutoff,
                    "recovered": ok,
                }
            )
        if count > best_required:
            best_required = count
            best_details = details
        native_count = 0
        for contact in native_contacts:
            rec = contact["receptor"]
            key = (int(rec["resseq"]), rec["resname"], rec["atom"])
            if key not in receptor_coords:
                continue
            pose_index = perm[ref["atom_name_to_index"][contact["ligand_atom"]]]
            if math.dist(receptor_coords[key], pose_coords[pose_index]) <= 4.5 + 1e-9:
                native_count += 1
        best_native = max(best_native, native_count)
    return best_required, best_details, best_native


def expected_altloc_composition(state: str) -> dict[str, str]:
    return {
        "ILE134_altloc": state[0],
        "THR245_altloc": state[1],
        "other_13_altlocs": "A-selected complete proxy",
    }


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


def load_ligand_identity(policy: dict[str, Any]) -> dict[str, Any]:
    path = REPO_ROOT / policy["inputs"]["native_ligand_7D5B"]["path"]
    index_map: dict[int, int] = {}
    atoms: list[dict[str, Any]] = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("REMARK INDEX MAP"):
            values = [int(token) for token in line.split()[3:]]
            for input_idx, pdbqt_idx in zip(values[0::2], values[1::2]):
                index_map[pdbqt_idx] = input_idx
        elif line.startswith(("ATOM", "HETATM")):
            tokens = line.split()
            if len(tokens) >= 12:
                atoms.append({"serial": int(tokens[1]), "name": tokens[2], "ad_type": tokens[11]})
    return {"index_map": index_map, "atoms": atoms, "atom_count": len(atoms)}


def validate_pose_identity(model: dict[str, Any], identity: dict[str, Any], heavy_count: int) -> None:
    if model.get("index_map") != identity["index_map"]:
        raise ValueError("pose REMARK INDEX MAP does not match pinned native ligand PDBQT")
    if len(model.get("atoms", [])) != len(identity["atoms"]):
        raise ValueError("pose atom count differs from pinned native ligand PDBQT")
    for expected, actual in zip(identity["atoms"], model["atoms"]):
        if actual.get("serial") != expected["serial"] or actual.get("name") != expected["name"] or actual.get("ad_type") != expected["ad_type"]:
            raise ValueError(f"pose atom identity/order/type mismatch at serial {expected['serial']}")
    heavy_indices = sorted(idx for idx in identity["index_map"].values() if idx <= heavy_count)
    if heavy_indices != list(range(1, heavy_count + 1)) or len(set(identity["index_map"].values())) != len(identity["index_map"]):
        raise ValueError("pinned ligand INDEX MAP does not injectively map heavy atoms 1..heavy_count")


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


def compute_mode_metrics(model: dict[str, Any], ref, receptor_coords, contact_report, policy, mode_index: int, state: str = "AA") -> dict[str, Any]:
    heavy_coords = pose_heavy_coordinates(model, ref["heavy_atom_count"])
    rmsd = symmetry_aware_rmsd(ref["coords"], heavy_coords, ref["automorphisms"])
    native_contacts = state_native_contacts(contact_report, state)
    required = contact_report["required_catalytic_contacts"]
    recovered, details, native_recovered = contact_recovery(ref, receptor_coords, heavy_coords, required, native_contacts)
    passing = rmsd <= 2.0 + 1e-9 and recovered == len(required)
    asp48_od1 = [item for item in details if item["receptor"] == "ASP:48:OD1"]
    return {
        "mode_index": mode_index,
        "vina_score_kcal_per_mol": model.get("score"),
        "rmsd_heavy_symmetry_aware_angstrom": round(rmsd, 4),
        "required_contacts_recovered": recovered,
        "required_contacts_total": len(required),
        "required_contact_details": details,
        "asp48_od1_details": asp48_od1,
        "native_contacts_recovered": native_recovered,
        "native_contacts_total": len(native_contacts),
        "passes_wave28_acceptance": passing,
    }


def parse_usage_text(text: str) -> dict[str, Any]:
    balances = re.findall(r"Current balance:\s*([0-9]+(?:\.[0-9]+)?)", text)
    rates = re.findall(r"Usage rate:\s*([0-9]+(?:\.[0-9]+)?)/hr", text)
    actives = re.findall(r"Active assignments:\s*([0-9]+)", text)
    if not (len(balances) == len(rates) == len(actives) == 1):
        raise ValueError("raw usage text is missing or ambiguous")
    return {
        "balance_compute_units": float(balances[0]),
        "usage_rate_per_hour": float(rates[0]),
        "active_assignments": int(actives[0]),
    }


def summarize_usage(receipts_doc: dict[str, Any] | None, policy: dict[str, Any]) -> dict[str, Any]:
    caps = policy["authorization"]["caps_compute_units"]
    stage_map = policy["authorization"]["category_for_stage"]
    starting = float(policy["authorization"]["starting_usage"]["balance_compute_units"])
    schema = "reversible-iris-color-change/bace-wave28-run-usage/1"
    if receipts_doc is None:
        return {
            "schema": schema,
            "caps": caps,
            "stage_to_category": stage_map,
            "stage_delta_field": "observed_balance_delta_at_measurement",
            "measurement_caveat": "Stage rows are observed raw Colab usage snapshots at measurement time, not stage-synchronous billing events; Wave27 observed usage is not a forecast.",
            "starting_balance_compute_units": starting,
            "records": [],
            "per_chunk_usage": [],
            "category_usage": {},
            "all_readable": False,
            "negative_delta": False,
            "cap_exceeded": False,
            "active_assignment_remaining": True,
            "total_observed_usage_compute_units": None,
            "final_balance_compute_units": None,
            "final_active_assignments": None,
            "errors": ["usage records missing; fail closed"],
        }
    raw_records = receipts_doc.get("records", [])
    errors: list[str] = []
    records = []
    negative = False
    cap_exceeded = False
    category_usage: dict[str, float] = {}
    required = set(policy["authorization"]["required_stages"])
    present = {record.get("stage") for record in raw_records}
    for missing_stage in sorted(required - present):
        errors.append(f"required usage stage missing: {missing_stage}")
    for record in raw_records:
        stage = record.get("stage")
        try:
            raw_before = parse_usage_text(record.get("raw_before", ""))
            raw_after = parse_usage_text(record.get("raw_after", ""))
        except ValueError as exc:
            errors.append(f"raw usage unreadable for stage {stage}: {exc}")
            continue
        for label, stored, parsed in (("before", record.get("before", {}), raw_before), ("after", record.get("after", {}), raw_after)):
            for key in ("balance_compute_units", "usage_rate_per_hour", "active_assignments"):
                if stored.get(key) != parsed[key]:
                    errors.append(f"parsed usage does not match raw text for stage {stage} {label} {key}")
        processed = dict(record)
        processed["before"] = raw_before
        processed["after"] = raw_after
        delta = round(raw_before["balance_compute_units"] - raw_after["balance_compute_units"], 6)
        processed["observed_balance_delta_at_measurement"] = delta
        if delta < 0:
            negative = True
            errors.append(f"negative observed balance delta for stage {stage}")
        if raw_before["active_assignments"] != 0 or raw_after["active_assignments"] != 0:
            errors.append(f"active assignments nonzero for stage {stage}")
        if record.get("measurement_kind") not in {"stage_boundary_observation", "delayed_read_only_reconciliation", "post_run_balance_observation"}:
            errors.append(f"usage measurement kind missing or invalid for stage {stage}")
        if stage != "post_run_balance" and stage != "final_reconciliation" and stage != "retrieval_idle":
            cap = caps.get(stage_map.get(stage) or stage)
            if cap is not None and delta > float(cap) + 1e-9:
                cap_exceeded = True
                errors.append(f"stage cap exceeded for {stage}: {delta} > {cap}")
        category = stage_map.get(stage)
        if category:
            category_usage[category] = round(category_usage.get(category, 0.0) + delta, 6)
        records.append(processed)
    for category, total_delta in sorted(category_usage.items()):
        cap = caps.get(category)
        if cap is not None and total_delta > float(cap) + 1e-9:
            cap_exceeded = True
            errors.append(f"category cap exceeded for {category}: {total_delta} > {cap}")
    if not records:
        total = None
        final_active = None
        final_balance = None
        errors.append("no usage records")
    else:
        if abs(records[0]["before"]["balance_compute_units"] - starting) > 1e-9:
            errors.append(f"starting balance mismatch: {records[0]['before']['balance_compute_units']} != {starting}")
        total = round(records[0]["before"]["balance_compute_units"] - records[-1]["after"]["balance_compute_units"], 6)
        stage_sum = round(sum(record["observed_balance_delta_at_measurement"] for record in records), 6)
        if abs(total - stage_sum) > 1e-9:
            errors.append(f"usage reconciliation mismatch: start-to-final {total} != summed observed deltas {stage_sum}")
        final_active = int(records[-1]["after"]["active_assignments"])
        final_balance = float(records[-1]["after"]["balance_compute_units"])
        if final_active != 0:
            errors.append("final active assignments nonzero")
        if final_balance < float(caps["reserve_floor"]) - 1e-9:
            errors.append(f"final balance reserve floor breach: {final_balance} < {caps['reserve_floor']}")
        if total > float(caps["total"]) + 1e-9:
            cap_exceeded = True
            errors.append(f"total cap exceeded: {total} > {caps['total']}")
        if total > float(caps["operational_stop_at_cumulative"]) + 1e-9:
            cap_exceeded = True
            errors.append(f"operational stop exceeded: {total} > {caps['operational_stop_at_cumulative']}")
    per_chunk = [
        {
            "stage": record["stage"],
            "state": record.get("state"),
            "delta": record["observed_balance_delta_at_measurement"],
            "before_balance": record["before"]["balance_compute_units"],
            "after_balance": record["after"]["balance_compute_units"],
        }
        for record in records
        if str(record.get("stage", "")).startswith("native_chunk")
    ]
    return {
        "schema": schema,
        "caps": caps,
        "stage_to_category": stage_map,
        "stage_delta_field": "observed_balance_delta_at_measurement",
        "measurement_caveat": "Stage rows are observed raw Colab usage snapshots at measurement time, not stage-synchronous billing events; Wave27 observed usage is not a forecast.",
        "starting_balance_compute_units": starting,
        "records": records,
        "per_chunk_usage": per_chunk,
        "category_usage": category_usage,
        "all_readable": not any("unreadable" in error or "does not match raw text" in error for error in errors),
        "negative_delta": negative,
        "cap_exceeded": cap_exceeded,
        "active_assignment_remaining": (final_active != 0) if final_active is not None else True,
        "total_observed_usage_compute_units": total,
        "final_balance_compute_units": final_balance,
        "final_active_assignments": final_active,
        "errors": errors,
    }


ZIP_LIMITS = {
    "max_members": 500,
    "max_member_uncompressed_bytes": 20 * 1024 * 1024,
    "max_total_uncompressed_bytes": 200 * 1024 * 1024,
    "max_compression_ratio": 100.0,
}


def validate_zip(path: Path) -> dict[str, Any]:
    path = Path(path)
    summary = inspect_zip_bounded(
        path,
        max_members=int(ZIP_LIMITS["max_members"]),
        max_member_bytes=int(ZIP_LIMITS["max_member_uncompressed_bytes"]),
        max_total_bytes=int(ZIP_LIMITS["max_total_uncompressed_bytes"]),
        max_ratio=float(ZIP_LIMITS["max_compression_ratio"]),
        min_ratio_check_bytes=1,
    )
    return {
        "path": str(path),
        "sha256": sha256_file(path),
        "bytes": path.stat().st_size,
        "members": summary["member_count"],
        "uncompressed_bytes": summary["total_bytes"],
        "limits": ZIP_LIMITS,
    }


def extract_zip(path: Path, dest: Path) -> None:
    path = Path(path)
    if dest.exists():
        shutil.rmtree(dest)
    safe_extract_zip(
        path,
        dest,
        max_members=int(ZIP_LIMITS["max_members"]),
        max_member_bytes=int(ZIP_LIMITS["max_member_uncompressed_bytes"]),
        max_total_bytes=int(ZIP_LIMITS["max_total_uncompressed_bytes"]),
        max_ratio=float(ZIP_LIMITS["max_compression_ratio"]),
        min_ratio_check_bytes=1,
    )


def colab_input_manifest(policy: dict[str, Any], selectors_doc: dict[str, Any]) -> dict[str, Any]:
    sources = {
        "7D5B.cif": policy["inputs"]["raw_cif_7D5B"]["path"],
        "7D5B_66F_native.pdbqt": policy["inputs"]["native_ligand_7D5B"]["path"],
        "7D5B_66F.sdf": policy["inputs"]["reference_sdf_7D5B"]["path"],
        "7D5B_66F.json": policy["inputs"]["reference_json_7D5B"]["path"],
        "7D5B-native-contact-report.json": policy["inputs"]["native_contact_report_7D5B"]["path"],
        "box_definitions.json": policy["inputs"]["boxes"]["path"],
        "local_state_geometry.json": policy["inputs"]["wave20_local_state_geometry"]["path"],
    }
    files = {}
    for name, rel in sources.items():
        data = (REPO_ROOT / rel).read_bytes()
        files[name] = {"source_path": rel, "sha256": sha256_bytes(data), "bytes": len(data)}
    selector_bytes = json_bytes(selectors_doc)
    files["wave28_selectors.json"] = {"source_path": "generated:selectors", "sha256": sha256_bytes(selector_bytes), "bytes": len(selector_bytes)}
    return {"schema": "reversible-iris-color-change/bace-wave28-colab-inputs/1", "files": files}


def copy_colab_inputs(out: Path, policy: dict[str, Any], selectors_doc: dict[str, Any]) -> None:
    manifest = colab_input_manifest(policy, selectors_doc)
    target = out / "colab_inputs"
    target.mkdir(parents=True, exist_ok=True)
    for name, item in manifest["files"].items():
        if item["source_path"] == "generated:selectors":
            write_bytes_atomic(target / name, json_bytes(selectors_doc))
        else:
            shutil.copy2(REPO_ROOT / item["source_path"], target / name)
        if sha256_file(target / name) != item["sha256"]:
            raise SystemExit(f"colab input copy hash mismatch: {name}")
    write_json(target / "manifest.json", manifest)


def tool_source_hashes(policy: dict[str, Any]) -> dict[str, Any]:
    rels = [
        POLICY_REL,
        REQUIREMENTS_REL,
        "analysis/run_bace_wave28_four_state_control.py",
        STAGE_TEMPLATE,
        VERIFIER_REL,
        TESTS_REL,
        policy["inputs"]["wave22_compound_triage_script"]["path"],
    ]
    sources = {}
    for rel in rels:
        path = REPO_ROOT / rel
        if path.is_file():
            sources[rel] = {"sha256": sha256_file(path), "bytes": path.stat().st_size}
    return {"schema": "reversible-iris-color-change/bace-wave28-tool-source-hashes/1", "sources": sources}


def copy_aa_archive(out: Path, policy: dict[str, Any]) -> dict[str, Any]:
    reuse = policy["reuse_wave27_aa"]
    binding = {
        "schema": "reversible-iris-color-change/bace-wave28-aa-reuse-binding/1",
        "state": "AA",
        "reused_from_wave27": True,
        "recomputed": False,
        "relabeled": False,
        "source_dossier": reuse["source_dossier"],
        "source_policy_sha256": reuse["source_policy_sha256"],
        "source_receipt_sha256": reuse["source_receipt_sha256"],
        "receptor_path": policy["inputs"]["wave27_aa_receptor"]["path"],
        "receptor_sha256": reuse["bound_receptor_sha256"],
        "settings": policy["native_control"]["vina"],
        "runs": [],
    }
    entries = []
    for run in reuse["runs"]:
        seed = int(run["seed"])
        pose_src = REPO_ROOT / run["pose_path"]
        log_src = REPO_ROOT / run["log_path"]
        summary_src = REPO_ROOT / run["source_summary_path"]
        if sha256_file(pose_src) != run["pose_sha256"] or sha256_file(log_src) != run["log_sha256"] or sha256_file(summary_src) != run["source_summary_sha256"]:
            raise SystemExit(f"Wave27 AA source hash mismatch for seed {seed}")
        seed_dir = out / "native_pose_archive" / "AA" / f"seed{seed}"
        seed_dir.mkdir(parents=True, exist_ok=True)
        pose_name = pose_src.name
        log_name = log_src.name
        shutil.copy2(pose_src, seed_dir / pose_name)
        shutil.copy2(log_src, seed_dir / log_name)
        binding["runs"].append(
            {
                "seed": seed,
                "source_chunk": run["chunk"],
                "source_pose_path": run["pose_path"],
                "source_pose_sha256": run["pose_sha256"],
                "source_log_path": run["log_path"],
                "source_log_sha256": run["log_sha256"],
                "source_summary_path": run["source_summary_path"],
                "source_summary_sha256": run["source_summary_sha256"],
                "archived_pose_path": f"native_pose_archive/AA/seed{seed}/{pose_name}",
                "archived_pose_sha256": sha256_file(seed_dir / pose_name),
                "archived_log_path": f"native_pose_archive/AA/seed{seed}/{log_name}",
                "archived_log_sha256": sha256_file(seed_dir / log_name),
            }
        )
        entries.append(
            {
                "state": "AA",
                "seed": seed,
                "reused_from_wave27": True,
                "pose_path": f"native_pose_archive/AA/seed{seed}/{pose_name}",
                "pose_sha256": run["pose_sha256"],
                "log_path": f"native_pose_archive/AA/seed{seed}/{log_name}",
                "log_sha256": run["log_sha256"],
                "source_pose_path": run["pose_path"],
                "source_log_path": run["log_path"],
            }
        )
    write_json(out / "native_controls" / "AA" / "reuse_binding.json", binding)
    source_dir = out / "native_controls" / "AA" / "source"
    source_dir.mkdir(parents=True, exist_ok=True)
    for chunk in ("wave27_native_chunk3", "wave27_native_chunk4"):
        src = REPO_ROOT / reuse["source_dossier"] / "native_control" / chunk / "native_summary.json"
        shutil.copy2(src, source_dir / f"{chunk}_native_summary.json")
    return {"entries": entries}


def write_pose_archive_manifest(out: Path, entries: list[dict[str, Any]]) -> None:
    write_json(
        out / "native_pose_archive" / "manifest.json",
        {
            "schema": "reversible-iris-color-change/bace-wave28-native-pose-archive/1",
            "states": list(STATES),
            "seeds": list(SEEDS),
            "runs": sorted(entries, key=lambda item: (STATES.index(item["state"]), int(item["seed"]))),
        },
    )


def write_pending_usage_files(out: Path, policy: dict[str, Any]) -> None:
    receipts = {
        "schema": "reversible-iris-color-change/bace-wave28-usage-receipts/1",
        "stage_delta_field": "observed_balance_delta_at_measurement",
        "measurement_caveat": "Stage rows are observed raw Colab usage snapshots at measurement time, not stage-synchronous billing events; Wave27 observed usage is not a forecast.",
        "records": [],
        "pending_preflight": True,
        "errors": ["usage receipts not executed; fail closed"],
    }
    write_json(out / "usage_receipts.json", receipts)
    usage = summarize_usage(receipts, policy)
    write_json(out / "run_usage.json", usage)


def write_native_gate_status(out: Path, policy: dict[str, Any], states_summary: dict[str, Any] | None, status: str) -> dict[str, Any]:
    states = states_summary or {}
    all_16 = bool(states) and set(states) == set(STATES) and all(bool(states[s].get("all_seeds_passed")) for s in STATES)
    all_new = bool(states) and set(states) == set(STATES) and all(bool(states[s].get("all_seeds_passed")) for s in NEW_STATES)
    doc = {
        "schema": "reversible-iris-color-change/bace-wave28-native-gate-status/1",
        "status": status,
        "native_gate_cleared": False,
        "candidate_promotion_allowed": False,
        "candidate_docking_performed": False,
        "clinical_claim": False,
        "human_use_claim": False,
        "animal_ready": False,
        "affinity_or_selectivity_claim": False,
        "iris_efficacy_or_safety_claim": False,
        "vina_score_is_measured_affinity": False,
        "wave22_candidate_results_are_diagnostic": True,
        "combinations_are_not_observed_global_conformers": True,
        "waters_excluded": True,
        "ph7_single_protonation": True,
        "occupancy_rewritten_by_preparation": True,
        "local_altloc_selector_generated_coordinates": False,
        "local_altloc_selector_sidechain_invention": False,
        "local_altloc_selector_coordinate_generation": False,
        "pdb2pqr_coordinate_rebuilding_performed": True,
        "preparation_repairs_disclosed": True,
        "pdb2pqr_meeko_repairs_recorded": True,
        "state_receptor_construction_performed": bool(states_summary),
        "runs_reused": 4 if states_summary else 0,
        "all_16_runs_passed": all_16,
        "all_new_states_passed": all_new,
        "states": states,
        "asp48_od1_tracking": "per-mode required_contact_details and asp48_od1_details; all-mode failure mechanism summaries derived per state/seed",
    }
    write_json(out / "native_gate_status.json", doc)
    return doc


def write_common_static(out: Path, policy: dict[str, Any], selectors_doc: dict[str, Any]) -> dict[str, Any]:
    (out / "policy.json").write_bytes((REPO_ROOT / POLICY_REL).read_bytes())
    (out / "requirements.txt").write_bytes((REPO_ROOT / REQUIREMENTS_REL).read_bytes())
    stage_bytes = (REPO_ROOT / STAGE_TEMPLATE).read_bytes()
    write_bytes_atomic(out / "colab_stage.py", stage_bytes)
    write_text_atomic(out / "colab_stage_source_hash.txt", sha256_bytes(stage_bytes) + "\n")
    write_json(out / "selectors" / "wave28_selectors.json", selectors_doc)
    copy_colab_inputs(out, policy, selectors_doc)
    write_json(out / "tool_source_hashes.json", tool_source_hashes(policy))
    return {}


def write_reproduction_manifest(out: Path, policy: dict[str, Any]) -> None:
    dossier = policy["dossier"]["path"]
    commands = {
        "schema": "reversible-iris-color-change/bace-wave28-reproduction-manifest/1",
        "deterministic_regeneration_excludes": policy["dossier"]["deterministic_regeneration_excludes"],
        "timestamps_asserted": False,
        "live_assignment_ids_embedded": False,
        "preflight_command": "python3 analysis/run_bace_wave28_four_state_control.py preflight",
        "build_smoke_command": "python3 analysis/run_bace_wave28_four_state_control.py build-smoke --out /tmp/wave28_smoke_runner.py",
        "smoke": {
            "session": "wave28-smoke-1",
            "build_command": "python3 analysis/run_bace_wave28_four_state_control.py build-smoke --out /tmp/wave28_smoke_runner.py",
            "exec_command": "colab --auth adc exec -s wave28-smoke-1 -f /tmp/wave28_smoke_runner.py --timeout 1200",
            "download_command": "colab --auth adc download -s wave28-smoke-1 /content/wave28/wave28_smoke.zip /tmp/wave28_downloads/wave28_smoke.zip",
            "stop_command": "colab --auth adc stop -s wave28-smoke-1",
        },
        "build_native_commands": [
            f"python3 analysis/run_bace_wave28_four_state_control.py build-remote --stage native --state {state} --out /tmp/wave28_native_{state.lower()}_runner.py"
            for state in NEW_STATES
        ],
        "native_chunks": [
            {
                "chunk": f"native_chunk{index + 1}",
                "state": state,
                "session": f"wave28-native-{state.lower()}",
                "build_command": f"python3 analysis/run_bace_wave28_four_state_control.py build-remote --stage native --state {state} --out /tmp/wave28_native_{state.lower()}_runner.py",
                "exec_command": f"colab --auth adc exec -s wave28-native-{state.lower()} -f /tmp/wave28_native_{state.lower()}_runner.py --timeout 1800",
                "download_command": f"colab --auth adc download -s wave28-native-{state.lower()} /content/wave28/wave28_native_{state}.zip /tmp/wave28_downloads/wave28_native_{state}.zip",
                "stop_command": f"colab --auth adc stop -s wave28-native-{state.lower()}",
            }
            for index, state in enumerate(NEW_STATES)
        ],
        "usage_commands": [
            "colab --auth adc usage",
            "colab --auth adc sessions",
        ],
        "usage_command": "colab --auth adc usage",
        "finalize_command": shlex.join(
            [
                "python3",
                "analysis/run_bace_wave28_four_state_control.py",
                "finalize",
                "--smoke-zip",
                f"{dossier}/provenance/remote_zips/wave28_smoke.zip",
                "--native-state",
                f"AB={dossier}/provenance/remote_zips/wave28_native_AB.zip",
                "--native-state",
                f"BA={dossier}/provenance/remote_zips/wave28_native_BA.zip",
                "--native-state",
                f"BB={dossier}/provenance/remote_zips/wave28_native_BB.zip",
                "--usage-receipts",
                f"{dossier}/usage_receipts.json",
                "--active-assignments",
                f"{dossier}/colab_active_assignments.json",
                "--out",
                "/tmp/wave28-regeneration",
            ]
        ),
        "historical_pins": {
            "wave22_receipt_sha256": policy["inputs"]["wave22_receipt"]["sha256"],
            "wave20_local_state_geometry_sha256": policy["inputs"]["wave20_local_state_geometry"]["sha256"],
            "wave26_receipt_sha256": policy["inputs"]["wave26_receipt"]["sha256"],
            "wave27_receipt_sha256": policy["inputs"]["wave27_receipt"]["sha256"],
            "wave27_aa_receptor_sha256": policy["inputs"]["wave27_aa_receptor"]["sha256"],
        },
        "source_hashes": tool_source_hashes(policy)["sources"],
    }
    write_json(out / "reproduction_manifest.json", commands)


def finalize_common_receipt(out: Path, policy: dict[str, Any], status: str, executed: bool, claims: dict[str, Any], errors: list[str], extra: dict[str, Any]) -> dict[str, Any]:
    claims = dict(claims)
    claims.update(
        {
            "native_gate_cleared": False,
            "candidate_promotion_allowed": False,
            "candidate_docking_performed": False,
            "clinical_claim": False,
            "human_use_claim": False,
            "animal_ready": False,
            "affinity_or_selectivity_claim": False,
            "iris_efficacy_or_safety_claim": False,
            "vina_score_is_measured_affinity": False,
            "wave22_candidate_results_are_diagnostic": True,
            "combinations_are_not_observed_global_conformers": True,
            "waters_excluded": True,
            "ph7_single_protonation": True,
            "occupancy_rewritten_by_preparation": True,
            "pdb2pqr_meeko_repairs_recorded": True,
            "local_altloc_selector_generated_coordinates": False,
            "local_altloc_selector_sidechain_invention": False,
            "local_altloc_selector_coordinate_generation": False,
            "pdb2pqr_coordinate_rebuilding_performed": True,
            "pdb2pqr_rebuilt_missing_heavy_atoms_recorded": True,
            "pdb2pqr_moved_retained_heavy_atoms_recorded": True,
            "preparation_repairs_disclosed": True,
            "altloc_union": False,
            "altloc_averaging": False,
            "candidate_2_pow_15_generation": False,
        }
    )
    receipt = {
        "schema": "reversible-iris-color-change/bace-wave28-receipt/1",
        "wave": 28,
        "date": "2026-12-25",
        "branch": policy["branch"],
        "base_commit": policy["base_commit"],
        "policy_sha256": sha256_file(REPO_ROOT / POLICY_REL),
        "status": status,
        "executed": executed,
        "statuses": {
            "pass": PASS_STATUS,
            "scientific_fail": FAIL_STATUS,
            "pending": PENDING_STATUS,
            "smoke_fail": SMOKE_FAIL_STATUS,
            "integrity_fail": INTEGRITY_FAIL_STATUS,
        },
        "claims": claims,
        "historical_preservation": {
            "historical_runs": 14,
            "historical_outputs": 85,
            "historical_tracked_input_pins": 21,
            "historical_dossiers_modified": False,
            "wave22_receipt_sha256": policy["inputs"]["wave22_receipt"]["sha256"],
            "wave20_local_state_geometry_sha256": policy["inputs"]["wave20_local_state_geometry"]["sha256"],
            "wave26_receipt_sha256": policy["inputs"]["wave26_receipt"]["sha256"],
            "wave27_receipt_sha256": policy["inputs"]["wave27_receipt"]["sha256"],
        },
        "reuse_wave27_aa": {
            "source_dossier": policy["reuse_wave27_aa"]["source_dossier"],
            "source_receipt_sha256": policy["reuse_wave27_aa"]["source_receipt_sha256"],
            "bound_receptor_sha256": policy["reuse_wave27_aa"]["bound_receptor_sha256"],
            "runs_reused": [int(run["seed"]) for run in policy["reuse_wave27_aa"]["runs"]],
            "copied_not_relabeled_or_recomputed": True,
        },
        "analysis_sources": tool_source_hashes(policy)["sources"],
        "errors": errors,
    }
    receipt.update(extra)
    blocker_path = out / "provenance" / "blocker_preflight" / "blocker_preflight.json"
    if blocker_path.is_file():
        blocker = strict_json_load(blocker_path)
        receipt["preflight_blocker_evidence"] = {
            "disposition": "EXTERNAL_UNATTRIBUTED_NOT_WAVE28",
            "evidence_path": "provenance/blocker_preflight/blocker_preflight.json",
            "excluded_from_wave28_usage": True,
            "observed_usage": blocker.get("observed_usage"),
            "final_observation": {"observed_usage": (blocker.get("final_observation") or {}).get("observed_usage")},
        }
    write_json(out / "receipt.json", receipt)
    outputs = {}
    for path in sorted(out.rglob("*")):
        if not path.is_file() or path.name in {"receipt.json", "run_manifest.json"}:
            continue
        outputs[str(path.relative_to(out))] = {"sha256": sha256_file(path), "bytes": path.stat().st_size}
    receipt["outputs"] = outputs
    write_json(out / "receipt.json", receipt)
    write_json(
        out / "run_manifest.json",
        {
            "schema": "reversible-iris-color-change/bace-wave28-run-manifest/1",
            "status": status,
            "policy_sha256": sha256_file(REPO_ROOT / POLICY_REL),
            "files": {str(path.relative_to(out)): {"sha256": sha256_file(path), "bytes": path.stat().st_size} for path in sorted(out.rglob("*")) if path.is_file() and path.name not in {"receipt.json", "run_manifest.json"}},
        },
    )
    return receipt


def write_executed_report(
    out: Path,
    policy: dict[str, Any],
    status: str,
    aa_match: bool,
    state_summaries: dict[str, Any],
    combined_runs: list[dict[str, Any]],
    usage: dict[str, Any],
    errors: list[str],
) -> None:
    total_modes = sum(int(run.get("mode_count", 0)) for run in combined_runs)
    all_retained = all(bool(run.get("all_modes_retained")) for run in combined_runs)
    lines = [
        "# Wave28 four-state BACE2 native-ligand control",
        "",
        f"- Status: `{status}`",
        f"- AA reconstruction smoke byte-identical to pinned `{AA_EXPECTED_PDBQT_SHA256}`: `{str(str(aa_match).lower())}`.",
        f"- State/seed artifact runs folded into report: `{len(combined_runs)}` (reused Wave27 AA `{sum(1 for r in combined_runs if r.get('reused_from_wave27'))}`, new AB/BA/BB `{sum(1 for r in combined_runs if not r.get('reused_from_wave27'))}`).",
        f"- Produced/retained modes derived from artifacts: produced=`{total_modes}`, retained=`{sum(len(run.get('modes', [])) for run in combined_runs)}`, all_modes_retained=`{str(all_retained).lower()}`.",
        "",
        "## Derived per-state failure mechanisms from all retained modes",
        "",
        "| State | Reused | Seeds passed | Modes produced | Modes retained | any_rmsd_le2 | any_all_six_contacts | any_joint | rmsd_capable_modes | contact_capable_modes | contact_capable_rmsd_range_angstrom | failure_mechanism |",
        "|---|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for state in STATES:
        summary = state_summaries[state]
        mechanism = summary["mechanism_summary"]
        lines.append(
            f"| {state} | {str(summary['reused_from_wave27']).lower()} | {summary['runs_passed']}/{summary['runs']} | "
            f"{summary['modes_produced']} | {summary['modes_retained']} | {str(mechanism['any_rmsd_le2']).lower()} | "
            f"{str(mechanism['any_all_six_contacts']).lower()} | {str(mechanism['any_joint']).lower()} | "
            f"{mechanism['rmsd_capable_mode_count']} | {mechanism['contact_capable_mode_count']} | "
            f"{json.dumps(mechanism['contact_capable_rmsd_range_angstrom'])} | {mechanism['failure_mechanism']} |"
        )
    lines.append("")
    for state in STATES:
        summary = state_summaries[state]
        for seed in SEEDS:
            mechanism = summary["seed_mechanisms"][str(seed)]
            lines.append(
                f"- {state} seed {seed}: failure_mechanism={mechanism['failure_mechanism']}; "
                f"any_rmsd_le2={str(mechanism['any_rmsd_le2']).lower()}; any_all_six_contacts={str(mechanism['any_all_six_contacts']).lower()}; "
                f"any_joint={str(mechanism['any_joint']).lower()}; rmsd_capable_modes={mechanism['rmsd_capable_mode_count']}; "
                f"contact_capable_modes={mechanism['contact_capable_mode_count']}; "
                f"contact_capable_rmsd_range_angstrom={json.dumps(mechanism['contact_capable_rmsd_range_angstrom'])}"
            )
    lines.extend(
        [
            "",
            "Acceptance rule unchanged: at least one retained mode per state/seed with same-frame symmetry-aware heavy-atom RMSD <= 2.0 A and all six required catalytic contacts <= 4.0 A. Failure mechanisms above are derived from every retained mode; contact-capable mode counts and RMSD ranges are reported separately from best-RMSD modes.",
            "",
            "## Preparation repair disclosure",
            "",
            f"- Local altloc selector: generated_coordinates=`{str(policy['scope']['local_altloc_selector_coordinate_generation']).lower()}`, sidechain_invention=`{str(policy['scope']['local_altloc_selector_sidechain_invention']).lower()}`; selector construction uses deposited state-selected altloc coordinates only.",
            f"- PDB2PQR proxy preparation repairs (policy disclosure): rebuilt_missing_heavy_atoms_excluding_oxt=`{policy['preparation']['repairs_disclosure']['pdb2pqr_rebuilt_missing_heavy_atom_count_excluding_oxt']}`, moved_retained_heavy_atoms_gt_0.001A=`{policy['preparation']['repairs_disclosure']['pdb2pqr_moved_retained_heavy_atom_count_gt_0.001A']}`, added_oxt=`{policy['preparation']['repairs_disclosure']['pdb2pqr_added_oxt_count']}`; per-state ledgers record exact rebuilt/moved atom lists.",
            "",
            "## Resource and external-usage accounting",
            "",
            f"- Fresh owner-authorized pre-smoke baseline: `{policy['authorization']['starting_usage']['balance_compute_units']}` compute units at `{policy['authorization']['starting_usage']['active_assignments']}` active assignments (observed `{policy['authorization']['starting_usage']['observed_at_utc']}`).",
            "- Prior external readings are preserved as `EXTERNAL_UNATTRIBUTED_NOT_WAVE28` in policy, blocker provenance (`provenance/blocker_preflight/`) and usage receipts: "
            + ", ".join(f"{item['balance_compute_units']} ({item['disposition']})" for item in policy['authorization']['external_unattributed_readings']) + ".",
            f"- Wave28 usage derived from normalized records and raw usage outputs: total=`{usage.get('total_observed_usage_compute_units')}` compute units; stage deltas: "
            + ", ".join(f"{rec['stage']}={rec['observed_balance_delta_at_measurement']}" for rec in usage.get("records", []))
            + f"; final_balance=`{usage.get('final_balance_compute_units')}`; final_active_assignments=`{usage.get('final_active_assignments')}`.",
            f"- Caps unchanged: total=`{policy['authorization']['caps_compute_units']['total']}`, operational_stop=`{policy['authorization']['caps_compute_units']['operational_stop_at_cumulative']}`, reserve_floor=`{policy['authorization']['caps_compute_units']['reserve_floor']}` relative to the fresh baseline.",
        ]
    )
    receipts_path = out / "usage_receipts.json"
    if receipts_path.is_file():
        transient = strict_json_load(receipts_path).get("transient_infrastructure_failure")
        if isinstance(transient, dict):
            lines.append(
                f"- Transient infrastructure failure declaration: state=`{transient.get('state')}`, stage=`{transient.get('stage')}`, attempt=`{transient.get('attempt')}`, "
                f"scientific_output_retained=`{transient.get('scientific_output_retained')}`, retry_performed=`{transient.get('retry_performed')}`, "
                f"identical_payload_required=`{transient.get('no_pose_selection_or_retry_to_seek_pass')}`; raw failed/retry receipts are retained in `usage_receipts.json`."
            )
    lines.extend(
        [
            "- Privacy redaction ledger: `provenance/redaction_ledger.json`; raw remote zip retention manifest: `provenance/remote_zips/manifest.json`; review corrections ledger: `provenance/review_corrections.json`.",
            "",
            "## Claim boundaries (derived from policy/claims)",
            "",
            "- native_gate_cleared=`" + str(policy.get('claims', {}).get('native_gate_cleared')).lower() + "`, candidate_promotion_allowed=`" + str(policy.get('claims', {}).get('candidate_promotion_allowed')).lower() + "`, candidate_docking_performed=`" + str(policy.get('claims', {}).get('candidate_docking_performed')).lower() + "`, clinical/human/animal/affinity/selectivity/iris-efficacy/safety claims=`false`; Vina score is not measured affinity.",
            f"- Claims summary: {json.dumps(policy.get('claims', {}), sort_keys=True)}",
            "- Combinations are not observed global conformers; waters excluded; pH 7.0 single protonation; occupancy rewritten by preparation; PDB2PQR/Meeko repairs recorded.",
            f"- Dossier verification errors: `{errors}`.",
            "",
        ]
    )
    (out / "report.md").write_text("\n".join(lines), encoding="utf-8")


def snapshot_blocker_provenance(out: Path) -> Path | None:
    for candidate in (
        Path(out) / "provenance",
        REPO_ROOT / DOSSIER_REL / "provenance",
    ):
        if candidate.is_dir():
            snapshot = Path(tempfile.mkdtemp(prefix="wave28-provenance-"))
            shutil.copytree(candidate, snapshot / "provenance")
            return snapshot
    return None


def restore_blocker_provenance(out: Path, snapshot: Path | None) -> None:
    if snapshot is None:
        return
    target = Path(out) / "provenance"
    target.mkdir(parents=True, exist_ok=True)
    for item in (snapshot / "provenance").iterdir():
        dest = target / item.name
        if item.is_dir():
            if dest.exists():
                shutil.rmtree(dest)
            shutil.copytree(item, dest)
        else:
            shutil.copy2(item, dest)


def cleanup_blocker_snapshot(snapshot: Path | None) -> None:
    if snapshot is not None:
        shutil.rmtree(snapshot, ignore_errors=True)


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


def retain_remote_zips(out: Path, zip_paths: dict[str, Path]) -> dict[str, Any]:
    target = out / "provenance" / "remote_zips"
    target.mkdir(parents=True, exist_ok=True)
    names = {"smoke": "wave28_smoke.zip", "AB": "wave28_native_AB.zip", "BA": "wave28_native_BA.zip", "BB": "wave28_native_BB.zip"}
    zips_doc: dict[str, Any] = {}
    for key in ("smoke", "AB", "BA", "BB"):
        src = Path(zip_paths[key])
        dst = target / names[key]
        shutil.copy2(src, dst)
        members: dict[str, str] = {}
        inspect_zip_bounded(
            dst,
            max_members=int(ZIP_LIMITS["max_members"]),
            max_member_bytes=int(ZIP_LIMITS["max_member_uncompressed_bytes"]),
            max_total_bytes=int(ZIP_LIMITS["max_total_uncompressed_bytes"]),
            max_ratio=float(ZIP_LIMITS["max_compression_ratio"]),
            min_ratio_check_bytes=1,
            member_callback=lambda info, data: members.__setitem__(info.filename, sha256_bytes(data)),
        )
        expected = expected_zip_members(None if key == "smoke" else key)
        if set(members) != expected:
            raise ValueError(f"retained remote zip {key} member set mismatch: missing={sorted(expected - set(members))}, unexpected={sorted(set(members) - expected)}")
        zips_doc[key] = {
            "path": str(dst.relative_to(out)),
            "sha256": sha256_file(dst),
            "bytes": dst.stat().st_size,
            "members": members,
        }
    manifest = {"schema": "reversible-iris-color-change/bace-wave28-remote-zips/1", "zips": zips_doc}
    write_json(target / "manifest.json", manifest)
    return manifest


def apply_review_corrections(out: Path, zip_paths: dict[str, Path]) -> dict[str, Any]:
    corrections = []
    raw_members: dict[str, dict[str, str]] = {}
    for key in ("smoke", "AB", "BA", "BB"):
        per_zip: dict[str, str] = {}
        inspect_zip_bounded(
            Path(zip_paths[key]),
            max_members=int(ZIP_LIMITS["max_members"]),
            max_member_bytes=int(ZIP_LIMITS["max_member_uncompressed_bytes"]),
            max_total_bytes=int(ZIP_LIMITS["max_total_uncompressed_bytes"]),
            max_ratio=float(ZIP_LIMITS["max_compression_ratio"]),
            min_ratio_check_bytes=1,
            member_callback=lambda info, data, target=per_zip: target.__setitem__(info.filename, sha256_bytes(data)),
        )
        raw_members[key] = per_zip
    state_map = {"smoke": "AA", "AB": "AB", "BA": "BA", "BB": "BB"}
    for zip_key, state in state_map.items():
        base = out / "native_controls" / ("smoke" if state == "AA" else state)
        summary_name = "smoke_summary.json" if state == "AA" else "native_summary.json"
        ledger_name = f"7D5B_{state}_rebuilt_atoms_ledger.json"
        ledger_path = base / ledger_name
        raw_ledger_obj = strict_json_load(ledger_path)
        ledger = strict_json_load(ledger_path)
        raw_ledger_sha = raw_members[zip_key].get(ledger_name)
        corrected_ledger = dict(ledger)
        corrected_ledger.pop("no_generated_sidechain_coordinates", None)
        corrected_ledger.pop("pdb2pqr_rebuilt_atoms_are_proxy_repairs_only", None)
        corrected_ledger.update(
            {
                "local_altloc_selector_generated_coordinates": False,
                "local_altloc_selector_sidechain_invention": False,
                "pdb2pqr_coordinate_rebuilding_performed": True,
                "note": "The local altloc selector uses deposited state-selected altloc coordinates only; PDB2PQR independently rebuilds missing heavy atoms and moves retained heavy atoms in the proxy receptor; all preparation repairs are recorded explicitly.",
            }
        )
        write_json(ledger_path, corrected_ledger)
        corrected_ledger_sha = sha256_file(ledger_path)
        if raw_ledger_sha != corrected_ledger_sha:
            corrections.append(
                {
                    "zip": zip_key,
                    "member": ledger_name,
                    "member_kind": "rebuilt_atoms_ledger",
                    "raw_member_sha256": raw_ledger_sha,
                    "corrected_sha256": corrected_ledger_sha,
                    "allowed_json_path_patterns": review_correction_allowed_paths("rebuilt_atoms_ledger"),
                    "observed_json_diff_paths": json_diff_paths(raw_ledger_obj, corrected_ledger),
                    "reason": "review correction: replace contradictory no_generated_sidechain_coordinates / proxy-only booleans with scoped local-selector and PDB2PQR preparation-repair disclosure fields; coordinates, counts, energies and scientific fields unchanged",
                }
            )
        summary_path = base / summary_name
        raw_summary_sha = raw_members[zip_key].get(summary_name)
        raw_summary_obj = strict_json_load(summary_path)
        summary = strict_json_load(summary_path)
        prep = summary["preparation"]
        prep["files"]["rebuilt_atoms_ledger"]["sha256"] = corrected_ledger_sha
        prep["files"]["rebuilt_atoms_ledger"]["bytes"] = ledger_path.stat().st_size
        rep = prep["repairs"]
        rep.pop("pdb2pqr_rebuilt_atoms_are_proxy_repairs_only", None)
        rep.update(
            {
                "local_altloc_selector_generated_coordinates": False,
                "local_altloc_selector_sidechain_invention": False,
                "pdb2pqr_coordinate_rebuilding_performed": True,
                "preparation_repairs_disclosed": True,
            }
        )
        write_json(summary_path, summary)
        corrected_summary_sha = sha256_file(summary_path)
        if raw_summary_sha != corrected_summary_sha:
            corrections.append(
                {
                    "zip": zip_key,
                    "member": summary_name,
                    "member_kind": "summary",
                    "raw_member_sha256": raw_summary_sha,
                    "corrected_sha256": corrected_summary_sha,
                    "allowed_json_path_patterns": review_correction_allowed_paths("summary"),
                    "observed_json_diff_paths": json_diff_paths(raw_summary_obj, summary),
                    "reason": "review correction: bind updated rebuilt-ledger hash and scoped preparation-repair disclosure summary; energies, status, elapsed, commands, mode counts and all scientific fields unchanged",
                }
            )
    corrections.sort(key=lambda item: (item["zip"], item["member"]))
    doc = {
        "schema": "reversible-iris-color-change/bace-wave28-review-corrections/2",
        "allowed_json_path_patterns": {
            "rebuilt_atoms_ledger": review_correction_allowed_paths("rebuilt_atoms_ledger"),
            "summary": review_correction_allowed_paths("summary"),
        },
        "field_scope_policy": "Only explicit disclosure/claim and corrected-ledger hash-pointer JSON paths may differ between raw ZIP member and corrected dossier JSON. Energies, poses, run status, seed, RMSD/contact metrics, command arguments, elapsed time, mode counts and all scientific fields must remain byte/value identical.",
        "corrections": corrections,
        "note": "Only metadata ledger/summary disclosure fields and the corrected-ledger hash pointer were corrected deterministically after independent review; poses, logs, receptor coordinates, energies, commands and metrics are unchanged.",
    }
    (out / "provenance").mkdir(parents=True, exist_ok=True)
    write_json(out / "provenance" / "review_corrections.json", doc)
    return doc


def finalize_pending(out: Path, policy: dict[str, Any], blocker_snapshot: Path | None = None) -> dict[str, Any]:
    out.mkdir(parents=True, exist_ok=True)
    selectors_doc = selectors(policy)
    write_common_static(out, policy, selectors_doc)
    aa = copy_aa_archive(out, policy)
    write_pose_archive_manifest(out, aa["entries"])
    write_pending_usage_files(out, policy)
    write_json(
        out / "colab_active_assignments.json",
        {
            "schema": "reversible-iris-color-change/bace-wave28-colab-active-assignments/1",
            "status": "pending_preflight",
            "final_active_assignments": None,
            "all_assignments_stopped": False,
            "observations": [],
            "note": "No Colab job was executed for the pending preflight dossier.",
        },
    )
    write_native_gate_status(out, policy, None, PENDING_STATUS)
    write_reproduction_manifest(out, policy)
    restore_blocker_provenance(out, blocker_snapshot)
    blocker_note = ""
    if blocker_snapshot is not None:
        blocker_note = (
            "- External unattributed preflight blocker evidence (2233.85 -> 2217.96 -> 2217.78 readings, foreign session) is preserved under "
            "`provenance/blocker_preflight/` and excluded from Wave28 usage; the fresh owner-authorized pre-smoke baseline is `2217.78` compute units at `0` active assignments.\n"
        )
    (out / "report.md").write_text(
        "# Wave28 four-state BACE2 native-ligand control (implementation pending preflight)\n\n"
        f"- Status: `{PENDING_STATUS}`\n"
        "- Wave27 AA four native runs are copied and bound by hash; AB/BA/BB Colab construction and docking have not been executed.\n"
        + blocker_note +
        "- No candidate docking, candidate promotion, native-gate clearing, clinical, human or animal claim is made.\n"
        "- Combinations are not observed global conformers; waters excluded; pH 7.0 single protonation; occupancy rewritten by preparation; PDB2PQR/Meeko repairs recorded.\n",
        encoding="utf-8",
    )
    errors = ["pending preflight: Colab smoke and 12 native runs AB/BA/BB not executed; production verification must reject this dossier"]
    claims = {
        "state_receptor_construction_performed": False,
        "state_receptor_construction_scope": "pending; AB/BA/BB only on Colab",
    }
    receipt = finalize_common_receipt(
        out,
        policy,
        PENDING_STATUS,
        False,
        claims,
        errors,
        {
            "smoke": {"executed": False, "aa_rebuild_byte_identical": False},
            "native_control": {
                "executed": False,
                "states": ["AA", "AB", "BA", "BB"],
                "new_states": list(NEW_STATES),
                "runs_expected": 16,
                "new_runs_expected": 12,
                "reused_aa_runs": 4,
                "runs_completed": 0,
                "all_16_runs_passed": False,
            },
            "usage": strict_json_load(out / "run_usage.json"),
            "selectors": {
                "source": policy["selectors"]["source"],
                "source_sha256": policy["selectors"]["source_sha256"],
                "combinations": ["AA", "AB", "BA", "BB"],
                "combinations_are_not_observed_global_conformers": True,
                "generated_coordinates": False,
                "sidechain_invention": False,
                "altloc_union": False,
                "altloc_averaging": False,
            },
        },
    )
    return {"ok": False, "status": PENDING_STATUS, "out": str(out), "receipt_sha256": sha256_file(out / "receipt.json"), "errors": errors}


def _replace_dir_safely(staged: Path, dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    backup = None
    if dest.exists():
        backup = dest.parent / f".{dest.name}.bak-{os.getpid()}"
        if backup.exists():
            shutil.rmtree(backup)
        shutil.move(str(dest), str(backup))
    try:
        shutil.move(str(staged), str(dest))
    except Exception:
        if backup is not None and backup.exists() and not dest.exists():
            shutil.move(str(backup), str(dest))
        raise
    else:
        if backup is not None and backup.exists():
            shutil.rmtree(backup)


def finalize(args) -> dict[str, Any]:
    policy = load_policy()
    final_out = Path(args.out).resolve()
    if getattr(args, "pending_preflight", False):
        blocker_snapshot = snapshot_blocker_provenance(final_out)
        with tempfile.TemporaryDirectory(prefix="wave28-pending-") as tmp_root:
            staged = Path(tmp_root) / "staged"
            try:
                res = finalize_pending(staged, policy, blocker_snapshot)
                _replace_dir_safely(staged, final_out)
                res["out"] = str(final_out)
                return res
            finally:
                cleanup_blocker_snapshot(blocker_snapshot)
    # Validate all required CLI arguments and input files BEFORE touching final_out.
    required_ok = bool(
        getattr(args, "smoke_zip", None)
        and getattr(args, "native_state", None)
        and len(args.native_state) == 3
        and getattr(args, "usage_receipts", None)
    )
    if not required_ok:
        raise SystemExit("complete finalize requires --smoke-zip, three --native-state STATE=ZIP and --usage-receipts; use --pending-preflight for the implementation placeholder")
    state_zips: dict[str, Path] = {}
    for item in args.native_state:
        if "=" not in item:
            raise SystemExit(f"--native-state must be STATE=ZIP, got {item}")
        state, path = item.split("=", 1)
        if state not in NEW_STATES:
            raise SystemExit(f"unexpected native state: {state}")
        state_zips[state] = Path(path)
    if set(state_zips) != set(NEW_STATES):
        raise SystemExit("native states must be exactly AB, BA and BB")
    for label, p in (
        ("--smoke-zip", Path(args.smoke_zip)),
        ("--usage-receipts", Path(args.usage_receipts)),
        *((f"--native-state {st}", zp) for st, zp in state_zips.items()),
    ):
        if not p.is_file():
            raise SystemExit(f"missing {label}: {p}")
    if getattr(args, "active_assignments", None) and not Path(args.active_assignments).is_file():
        raise SystemExit(f"missing --active-assignments: {args.active_assignments}")

    blocker_snapshot = snapshot_blocker_provenance(final_out)
    errors: list[str] = []
    stage_tmp = Path(tempfile.mkdtemp(prefix="wave28-finalize-"))
    out = stage_tmp / "staged_dossier"
    out.mkdir(parents=True)
    selectors_doc = selectors(policy)
    write_common_static(out, policy, selectors_doc)
    aa = copy_aa_archive(out, policy)
    archive_entries = list(aa["entries"])
    try:
        smoke_dir = stage_tmp / "smoke"
        extract_zip(Path(args.smoke_zip), smoke_dir)
        smoke_summary = strict_json_load(smoke_dir / "smoke_summary.json")
        aa_match = bool(smoke_summary.get("aa_rebuild_byte_identical") and smoke_summary.get("rebuilt_aa_pdbqt_sha256") == AA_EXPECTED_PDBQT_SHA256)
        if not aa_match:
            errors.append("smoke AA rebuild is not byte-identical to the pinned receptor PDBQT")
        smoke_out = out / "native_controls" / "smoke"
        smoke_out.mkdir(parents=True, exist_ok=True)
        for item in sorted(smoke_dir.rglob("*")):
            if item.is_file():
                rel = item.relative_to(smoke_dir)
                if rel.parts[0] in {"poses", "logs"}:
                    continue
                target = smoke_out / rel
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(item, target)
        state_summaries: dict[str, Any] = {}
        combined_runs = []
        ref = load_reference_geometry(policy)
        ligand_identity = load_ligand_identity(policy)
        contact_report = strict_json_load(REPO_ROOT / policy["inputs"]["native_contact_report_7D5B"]["path"])
        for state in NEW_STATES:
            state_dir = stage_tmp / state
            extract_zip(state_zips[state], state_dir)
            summary = strict_json_load(state_dir / "native_summary.json")
            if summary.get("state") != state:
                errors.append(f"native zip state mismatch for {state}")
            if summary.get("status") != "completed" or summary.get("fail_closed") is not False or summary.get("failure_class") is not None:
                errors.append(f"{state}: native summary is integrity/infrastructure fail-closed")
            if summary.get("altloc_composition") != expected_altloc_composition(state):
                errors.append(f"{state}: native summary altloc composition mismatch")
            receptor_path = state_dir / f"7D5B_{state}.pdbqt"
            if not receptor_path.is_file():
                errors.append(f"state receptor PDBQT missing for {state}")
                continue
            receptor_coords = load_receptor_coordinates(receptor_path)
            target_dir = out / "native_controls" / state
            target_dir.mkdir(parents=True, exist_ok=True)
            for item in sorted(state_dir.rglob("*")):
                if not item.is_file():
                    continue
                rel = item.relative_to(state_dir)
                if rel.parts[0] in {"poses", "logs"}:
                    continue
                target = target_dir / rel
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(item, target)
            runs_out = []
            for run in summary["runs"]:
                seed = int(run["seed"])
                pose_src = safe_relative_path(state_dir / "poses", run["pose_file"], bare_filename=True, label="pose_file")
                log_src = safe_relative_path(state_dir / "logs", f"7D5B_{state}_seed{seed}.log", bare_filename=True, label="log_file")
                seed_dir = out / "native_pose_archive" / state / f"seed{seed}"
                seed_dir.mkdir(parents=True, exist_ok=True)
                pose_dst = safe_relative_path(seed_dir, run["pose_file"], bare_filename=True, label="pose_dst")
                log_dst = safe_relative_path(seed_dir, log_src.name, bare_filename=True, label="log_dst")
                shutil.copy2(pose_src, pose_dst)
                shutil.copy2(log_src, log_dst)
                archive_entries.append(
                    {
                        "state": state,
                        "seed": seed,
                        "reused_from_wave27": False,
                        "pose_path": str(pose_dst.relative_to(out)),
                        "pose_sha256": sha256_file(pose_dst),
                        "log_path": str(log_dst.relative_to(out)),
                        "log_sha256": sha256_file(log_dst),
                    }
                )
                models = parse_pdbqt_models(pose_dst)
                vina_log = strict_json_load(log_dst)
                per_mode = []
                for index, model in enumerate(models, start=1):
                    try:
                        validate_pose_identity(model, ligand_identity, ref["heavy_atom_count"])
                    except Exception as exc:
                        errors.append(f"{state}: pose identity validation failed seed {seed} model {index}: {exc}")
                    per_mode.append(compute_mode_metrics(model, ref, receptor_coords, contact_report, policy, index, state=state))
                passing_modes = [item["mode_index"] for item in per_mode if item["passes_wave28_acceptance"]]
                best = min(per_mode, key=lambda item: item["rmsd_heavy_symmetry_aware_angstrom"]) if per_mode else None
                mechanisms = compute_mechanism_summary(per_mode)
                all_modes_retained = bool(len(models) > 0 and len(models) == int(run.get("mode_count", -1)) == len(run.get("energies", [])) == int(vina_log.get("mode_count", -1)) == len(vina_log.get("energies", [])))
                runs_out.append(
                    {
                        "state": state,
                        "target": TARGET,
                        "seed": seed,
                        "status": run["status"],
                        "pose_file": run["pose_file"],
                        "pose_sha256": run["pose_sha256"],
                        "mode_count": len(models),
                        "requested_n_poses": 80,
                        "summary_mode_count": int(run.get("mode_count", -1)),
                        "summary_energy_count": len(run.get("energies", [])),
                        "vina_log_mode_count": int(vina_log.get("mode_count", -1)),
                        "vina_log_energy_count": len(vina_log.get("energies", [])),
                        "all_modes_retained": all_modes_retained,
                        "passing_mode_indices": passing_modes,
                        "seed_passed": bool(passing_modes),
                        "best_rmsd_mode": best,
                        "modes": per_mode,
                        "mechanism_summary": mechanisms,
                        "settings": run.get("settings"),
                        "receptor_sha256": run.get("receptor_sha256"),
                    }
                )
            modes_all = [mode for run in runs_out for mode in run["modes"]]
            state_summaries[state] = {
                "runs": len(runs_out),
                "runs_passed": sum(1 for run in runs_out if run["seed_passed"]),
                "all_seeds_passed": len(runs_out) == 4 and all(run["seed_passed"] and run["all_modes_retained"] and run["status"] == "completed" for run in runs_out),
                "all_modes_retained": bool(runs_out) and all(run["all_modes_retained"] for run in runs_out),
                "reused_from_wave27": False,
                "altloc_composition": expected_altloc_composition(state),
                "modes_produced": sum(run["mode_count"] for run in runs_out),
                "modes_retained": sum(len(run["modes"]) for run in runs_out),
                "seed_mechanisms": {str(run["seed"]): run["mechanism_summary"] for run in sorted(runs_out, key=lambda item: int(item["seed"]))},
                "mechanism_summary": compute_mechanism_summary(modes_all),
            }
            combined_runs.extend(runs_out)
        aa_receptor_path = REPO_ROOT / policy["inputs"]["wave27_aa_receptor"]["path"]
        aa_receptor_coords = load_receptor_coordinates(aa_receptor_path)
        aa_reused_runs = []
        for entry in policy["reuse_wave27_aa"]["runs"]:
            seed = int(entry["seed"])
            source_pose = REPO_ROOT / entry["pose_path"]
            source_log = REPO_ROOT / entry["log_path"]
            source_summary = strict_json_load(REPO_ROOT / entry["source_summary_path"])
            source_run = next((r for r in source_summary.get("runs", []) if r.get("target") == TARGET and int(r.get("seed", -1)) == seed), None)
            if source_run is None:
                errors.append(f"AA Wave27 source summary run missing for seed {seed}")
                continue
            vina_log = strict_json_load(source_log)
            models = parse_pdbqt_models(source_pose)
            mode_count = len(models)
            per_mode = []
            for index, model in enumerate(models, start=1):
                try:
                    validate_pose_identity(model, ligand_identity, ref["heavy_atom_count"])
                except Exception as exc:
                    errors.append(f"AA: pose identity validation failed seed {seed} model {index}: {exc}")
                per_mode.append(compute_mode_metrics(model, ref, aa_receptor_coords, contact_report, policy, index, state="AA"))
            passing_modes = [item["mode_index"] for item in per_mode if item["passes_wave28_acceptance"]]
            best = min(per_mode, key=lambda item: item["rmsd_heavy_symmetry_aware_angstrom"]) if per_mode else None
            mechanisms = compute_mechanism_summary(per_mode)
            all_modes_retained = bool(
                1 <= mode_count <= 80
                and mode_count == int(source_run.get("mode_count", -1)) == len(source_run.get("energies", []))
                == int(vina_log.get("mode_count", -1)) == len(vina_log.get("energies", []))
            )
            aa_reused_runs.append(
                {
                    "state": "AA",
                    "target": TARGET,
                    "seed": seed,
                    "status": "completed",
                    "pose_file": Path(entry["pose_path"]).name,
                    "pose_sha256": entry["pose_sha256"],
                    "mode_count": mode_count,
                    "requested_n_poses": 80,
                    "summary_mode_count": int(source_run.get("mode_count", -1)),
                    "summary_energy_count": len(source_run.get("energies", [])),
                    "vina_log_mode_count": int(vina_log.get("mode_count", -1)),
                    "vina_log_energy_count": len(vina_log.get("energies", [])),
                    "all_modes_retained": all_modes_retained,
                    "passing_mode_indices": passing_modes,
                    "seed_passed": bool(passing_modes),
                    "best_rmsd_mode": best,
                    "modes": per_mode,
                    "mechanism_summary": mechanisms,
                    "settings": source_run.get("settings"),
                    "receptor_sha256": policy["inputs"]["wave27_aa_receptor"]["sha256"],
                    "reused_from_wave27": True,
                }
            )
        aa_modes_all = [mode for run in aa_reused_runs for mode in run["modes"]]
        state_summaries["AA"] = {
            "runs": len(aa_reused_runs),
            "runs_passed": sum(1 for run in aa_reused_runs if run["seed_passed"]),
            "all_seeds_passed": len(aa_reused_runs) == 4 and all(run["seed_passed"] and run["all_modes_retained"] and run["status"] == "completed" for run in aa_reused_runs),
            "all_modes_retained": bool(aa_reused_runs) and all(run["all_modes_retained"] for run in aa_reused_runs),
            "reused_from_wave27": True,
            "altloc_composition": expected_altloc_composition("AA"),
            "modes_produced": sum(run["mode_count"] for run in aa_reused_runs),
            "modes_retained": sum(len(run["modes"]) for run in aa_reused_runs),
            "seed_mechanisms": {str(run["seed"]): run["mechanism_summary"] for run in sorted(aa_reused_runs, key=lambda item: int(item["seed"]))},
            "mechanism_summary": compute_mechanism_summary(aa_modes_all),
        }
        combined_runs.extend(aa_reused_runs)
        write_pose_archive_manifest(out, archive_entries)
        write_json(
            out / "native_controls" / "native_metrics.json",
            {
                "schema": "reversible-iris-color-change/bace-wave28-native-metrics/1",
                "runs": combined_runs,
                "by_state": state_summaries,
                "acceptance_rule": policy["native_control"]["acceptance"]["per_state_seed"],
            },
        )
        receipts_doc = strict_json_load(Path(args.usage_receipts))
        usage = summarize_usage(receipts_doc, policy)
        write_json(out / "usage_receipts.json", receipts_doc)
        write_json(out / "run_usage.json", usage)
        errors.extend(usage["errors"])
        active_doc = strict_json_load(Path(args.active_assignments)) if getattr(args, "active_assignments", None) else {
            "schema": "reversible-iris-color-change/bace-wave28-colab-active-assignments/1",
            "final_active_assignments": usage.get("final_active_assignments"),
            "all_assignments_stopped": usage.get("final_active_assignments") == 0,
            "observations": [],
        }
        write_json(out / "colab_active_assignments.json", active_doc)
        write_reproduction_manifest(out, policy)
        executed = True
        all_new_pass = all(state_summaries.get(state, {}).get("all_seeds_passed") for state in NEW_STATES)
        all_states_pass = all(state_summaries.get(state, {}).get("all_seeds_passed") for state in STATES)
        status = PASS_STATUS if aa_match and all_states_pass and not errors else (FAIL_STATUS if aa_match and len(combined_runs) == 16 and not errors else INTEGRITY_FAIL_STATUS)
        write_native_gate_status(out, policy, state_summaries, status)
        claims = {"state_receptor_construction_performed": True, "state_receptor_construction_scope": "AB, BA, BB only; AA reused from Wave27"}
        restore_blocker_provenance(out, blocker_snapshot)
        zip_paths = {"smoke": Path(args.smoke_zip), **{state: state_zips[state] for state in NEW_STATES}}
        retain_remote_zips(out, zip_paths)
        apply_review_corrections(out, zip_paths)
        write_executed_report(out, policy, status, aa_match, state_summaries, combined_runs, usage, errors)
        receipt = finalize_common_receipt(
            out,
            policy,
            status,
            executed,
            claims,
            errors,
            {
                "smoke": {"executed": True, "aa_rebuild_byte_identical": aa_match, "expected_aa_pdbqt_sha256": AA_EXPECTED_PDBQT_SHA256},
                "native_control": {
                    "executed": True,
                    "states": list(STATES),
                    "new_states": list(NEW_STATES),
                    "runs_expected": 16,
                    "new_runs_expected": 12,
                    "reused_aa_runs": 4,
                    "runs_reused": 4,
                    "runs_completed": sum(1 for run in combined_runs if run["status"] == "completed"),
                    "all_new_states_passed": all_new_pass,
                    "all_16_runs_passed": all_states_pass,
                    "by_state": state_summaries,
                },
                "usage": usage,
                "selectors": {
                    "source": policy["selectors"]["source"],
                    "source_sha256": policy["selectors"]["source_sha256"],
                    "combinations": ["AA", "AB", "BA", "BB"],
                    "combinations_are_not_observed_global_conformers": True,
                    "local_altloc_selector_generated_coordinates": False,
                    "local_altloc_selector_sidechain_invention": False,
                    "local_altloc_selector_coordinate_generation": False,
                    "altloc_union": False,
                    "altloc_averaging": False,
                },
            },
        )
        receipt_sha = sha256_file(out / "receipt.json")
        _replace_dir_safely(out, final_out)
        return {"ok": not errors, "status": status, "out": str(final_out), "receipt_sha256": receipt_sha, "errors": errors}
    finally:
        shutil.rmtree(stage_tmp, ignore_errors=True)
        cleanup_blocker_snapshot(blocker_snapshot)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("preflight")
    p_build = sub.add_parser("build-remote")
    p_build.add_argument("--stage", choices=["smoke", "native"], required=True)
    p_build.add_argument("--state", choices=list(NEW_STATES))
    p_build.add_argument("--out", type=Path, required=True)
    p_smoke = sub.add_parser("build-smoke")
    p_smoke.add_argument("--out", type=Path, required=True)
    p_sel = sub.add_parser("selectors")
    p_sel.add_argument("--out", type=Path)
    p_fin = sub.add_parser("finalize")
    p_fin.add_argument("--smoke-zip", type=Path)
    p_fin.add_argument("--native-state", action="append")
    p_fin.add_argument("--usage-receipts", type=Path)
    p_fin.add_argument("--active-assignments", type=Path)
    p_fin.add_argument("--pending-preflight", action="store_true")
    p_fin.add_argument("--out", type=Path, default=REPO_ROOT / DOSSIER_REL)
    args = parser.parse_args(argv)
    if args.command == "preflight":
        result = preflight()
        print(json.dumps(result, indent=2, sort_keys=True))
        return 0 if result["ok"] else 1
    if args.command == "build-remote":
        if args.stage == "smoke":
            if args.state is not None:
                raise SystemExit("smoke does not take --state")
            result = build_remote("smoke", None, args.out)
        else:
            if args.state is None:
                raise SystemExit("native build requires --state AB|BA|BB")
            result = build_remote("native", args.state, args.out)
        print(json.dumps(result, indent=2, sort_keys=True))
        return 0
    if args.command == "build-smoke":
        result = build_remote("smoke", None, args.out)
        print(json.dumps(result, indent=2, sort_keys=True))
        return 0
    if args.command == "selectors":
        doc = selectors(load_policy())
        if args.out:
            write_json(args.out, doc)
        print(json.dumps(doc, indent=2, sort_keys=True))
        return 0
    if args.command == "finalize":
        result = finalize(args)
        print(json.dumps(result, indent=2, sort_keys=True))
        return 0 if result["ok"] else 1
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
