#!/usr/bin/env python3
"""Wave27 local preflight, remote-script builder and dossier finalizer.

Wave27 is an additive PoseBusters audit plus a predeclared sampling-only proxy
native-control repair. This script never docks candidate compounds, never builds
a receptor, and never clears the native gate. Remote execution is limited to the
authorized Colab CPU campaign; use `build-remote` to create the self-contained
script sent with `colab exec -f`.
"""
from __future__ import annotations

import argparse
import base64
import csv
import gzip
import hashlib
import importlib.util
import io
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
POLICY_REL = "analysis/bace_wave27_native_control_policy.json"
DOSSIER_REL = "analysis/bace-wave27-native-control-run-2026-12-24"
STAGE_TEMPLATE = "analysis/wave27_colab_stage.py"
REQUIREMENTS_REL = "analysis/wave27-colab-requirements.txt"
HEX64 = re.compile(r"^[0-9a-f]{64}$")
SEEDS = (20261215, 20261216, 20261217, 20261218)
TARGETS = ("7D2V", "7D5B")
PASS_STATUS = "proxy_control_repaired_under_predeclared_sampling_increase"
FAIL_STATUS = "proxy_control_not_repaired_sampling_only"
AUDIT_FAIL_STATUS = "audit_gate_failed_fail_closed"
ORIGINAL_PRODUCER_COMMIT = "31142e4869b085b435fd4eda60ff9180ce41c648"
ORIGINAL_PRODUCER_STAGE_SHA256 = "074272adcbb18f85447d2ad5087c2e210e120c8a0a99f7dfe8806bec3482fbb6"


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


def preflight() -> dict[str, Any]:
    policy = load_policy()
    errors: list[str] = []
    if policy.get("schema") != "reversible-iris-color-change/bace-wave27-native-control-policy/1":
        errors.append("unexpected policy schema")
    if policy.get("branch") != "wave27-native-control-colab-2026-12-24":
        errors.append("unexpected branch")
    if policy.get("base_commit") != "d75b614b1b5454d50087e91410de863cc4d1df7d":
        errors.append("unexpected base commit")
    for name, item in sorted(policy["inputs"].items()):
        path = REPO_ROOT / item["path"]
        if not path.is_file():
            errors.append(f"missing input {name}: {item['path']}")
        elif sha256_file(path) != item["sha256"]:
            errors.append(f"input hash mismatch {name}: {item['path']}")
    pose_modes = {}
    for item in policy["audit"]["docked_pose_files"]:
        path = REPO_ROOT / item["path"]
        if not path.is_file():
            errors.append(f"missing pose file: {item['path']}")
            continue
        actual = sum(1 for line in path.read_text(encoding="utf-8", errors="replace").splitlines() if line.startswith("MODEL"))
        pose_modes[item["path"]] = actual
        if actual != item["mode_count"]:
            errors.append(f"mode count mismatch {item['path']}: {actual} != {item['mode_count']}")
        if sha256_file(path) != item["sha256"]:
            errors.append(f"pose hash mismatch: {item['path']}")
    if sum(pose_modes.values()) != 319:
        errors.append(f"docked mode total {sum(pose_modes.values())} != 319")
    for rel in (STAGE_TEMPLATE, REQUIREMENTS_REL):
        if not (REPO_ROOT / rel).is_file():
            errors.append(f"missing orchestration file: {rel}")
    if "PoseBusters" not in requirements_text() or "posebusters==0.6.5" not in requirements_text():
        errors.append("requirements do not pin PoseBusters 0.6.5")
    return {
        "ok": not errors,
        "schema": "reversible-iris-color-change/bace-wave27-preflight/1",
        "policy_sha256": sha256_file(REPO_ROOT / POLICY_REL),
        "checked_inputs": len(policy["inputs"]),
        "docked_pose_files": len(pose_modes),
        "docked_modes": sum(pose_modes.values()),
        "expected_audit_records": 321,
        "errors": errors,
    }


def audit_specs(policy: dict[str, Any]) -> list[dict[str, Any]]:
    specs = []
    for item in policy["audit"]["docked_pose_files"]:
        target = item["target"]
        seed = int(item["seed"])
        for mode_index in range(1, int(item["mode_count"]) + 1):
            specs.append(
                {
                    "record_id": f"docked:{target}:{seed}:{mode_index:03d}",
                    "record_kind": "docked_mode",
                    "target": target,
                    "seed": seed,
                    "mode_index": mode_index,
                    "path": f"poses/{Path(item['path']).name}",
                }
            )
    for item in policy["audit"]["reference_ligand_records"]:
        target = item["target"]
        specs.append(
            {
                "record_id": f"reference:{target}:001",
                "record_kind": "reference_ligand",
                "target": target,
                "seed": None,
                "mode_index": int(item["source_mode_index"]),
                "path": f"reference/{Path(item['path']).name}",
            }
        )
    return specs


def build_payload_files(policy: dict[str, Any], kind: str) -> tuple[dict[str, str], dict[str, str]]:
    files: dict[str, str] = {}
    hashes: dict[str, str] = {}
    if kind == "audit":
        for item in policy["audit"]["docked_pose_files"]:
            rel = f"poses/{Path(item['path']).name}"
            files[rel] = base64.b64encode((REPO_ROOT / item["path"]).read_bytes()).decode("ascii")
            hashes[rel] = item["sha256"]
        for item in policy["audit"]["reference_ligand_records"]:
            rel = f"reference/{Path(item['path']).name}"
            files[rel] = base64.b64encode((REPO_ROOT / item["path"]).read_bytes()).decode("ascii")
            hashes[rel] = item["sha256"]
        return files, hashes
    names = {
        "7D2V_proxy.pdbqt": policy["native_control"]["targets"]["7D2V"]["receptor"],
        "7D5B_proxy.pdbqt": policy["native_control"]["targets"]["7D5B"]["receptor"],
        "7D2V_66F_native.pdbqt": policy["native_control"]["targets"]["7D2V"]["ligand"],
        "7D5B_66F_native.pdbqt": policy["native_control"]["targets"]["7D5B"]["ligand"],
        "7D2V_66F.sdf": policy["native_control"]["targets"]["7D2V"]["reference_sdf"],
        "7D2V_66F.json": policy["native_control"]["targets"]["7D2V"]["reference_json"],
        "7D5B_66F.sdf": policy["native_control"]["targets"]["7D5B"]["reference_sdf"],
        "7D5B_66F.json": policy["native_control"]["targets"]["7D5B"]["reference_json"],
        "7D2V-native-contact-report.json": policy["native_control"]["targets"]["7D2V"]["contact_report"],
        "7D5B-native-contact-report.json": policy["native_control"]["targets"]["7D5B"]["contact_report"],
        "box_definitions.json": policy["inputs"]["boxes"]["path"],
    }
    for name, path in names.items():
        files[name] = base64.b64encode((REPO_ROOT / path).read_bytes()).decode("ascii")
        hashes[name] = sha256_file(REPO_ROOT / path)
    return files, hashes


def native_runs(policy: dict[str, Any], chunk_index: int) -> list[dict[str, Any]]:
    order = [
        ("7D2V", 20261215, "7D2V_66F_native.pdbqt", "7D2V_proxy.pdbqt"),
        ("7D2V", 20261216, "7D2V_66F_native.pdbqt", "7D2V_proxy.pdbqt"),
        ("7D2V", 20261217, "7D2V_66F_native.pdbqt", "7D2V_proxy.pdbqt"),
        ("7D2V", 20261218, "7D2V_66F_native.pdbqt", "7D2V_proxy.pdbqt"),
        ("7D5B", 20261215, "7D5B_66F_native.pdbqt", "7D5B_proxy.pdbqt"),
        ("7D5B", 20261216, "7D5B_66F_native.pdbqt", "7D5B_proxy.pdbqt"),
        ("7D5B", 20261217, "7D5B_66F_native.pdbqt", "7D5B_proxy.pdbqt"),
        ("7D5B", 20261218, "7D5B_66F_native.pdbqt", "7D5B_proxy.pdbqt"),
    ]
    selected = order[chunk_index * 2 : chunk_index * 2 + 2]
    runs = []
    for target, seed, ligand_name, receptor_name in selected:
        target_policy = policy["native_control"]["targets"][target]
        runs.append(
            {
                "target": target,
                "seed": seed,
                "ligand": ligand_name,
                "receptor": receptor_name,
                "center": target_policy["box_center_angstrom"],
                "box_size": target_policy["box_size_angstrom"],
                "settings": policy["native_control"]["vina"],
            }
        )
    return runs


def inject_payload(script_text: str, payload: dict[str, Any]) -> str:
    encoded = base64.b64encode(gzip.compress(json_bytes(payload), compresslevel=9)).decode("ascii")
    sentinel = 'PAYLOAD_B64 = "__WAVE27_PAYLOAD__"'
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
    work_root = Path(tempfile.mkdtemp(prefix="wave27-exec-"))
    os.chmod(work_root, 0o700)
    venv = work_root / "venv"
    py = venv / "bin" / "python"
    apt_env = {{**os.environ, "DEBIAN_FRONTEND": "noninteractive"}}
    apt = subprocess.run(["apt-get", "install", "-y", "python3.12-venv"], env=apt_env, capture_output=True, text=True, check=False, timeout=300)
    print("wave27 apt exit", apt.returncode, flush=True)
    if apt.returncode != 0:
        subprocess.run(["apt-get", "update", "-qq"], env=apt_env, capture_output=True, text=True, check=False, timeout=180)
        apt = subprocess.run(["apt-get", "install", "-y", "python3.12-venv"], env=apt_env, capture_output=True, text=True, check=False, timeout=300)
        if apt.returncode != 0:
            print(apt.stdout[-2000:], apt.stderr[-2000:], flush=True)
    proc = subprocess.run(["/usr/bin/python3.12", "-m", "venv", str(venv)], capture_output=True, text=True, check=False, timeout=300)
    if proc.returncode != 0 or not py.is_file():
        print("wave27 python3.12 venv creation failed", proc.returncode, proc.stdout[-2000:], proc.stderr[-2000:], flush=True)
        return 1
    body = work_root / "exec_body.py"
    body.write_bytes(BODY)
    env = {{**os.environ, "WAVE27_STAGE_VENV": "1", "WAVE27_SMOKE_VENV": "1"}}
    try:
        proc = subprocess.run([str(py), str(body)], env=env, stdout=sys.stdout, stderr=sys.stderr, check=False, timeout=1650)
    except subprocess.TimeoutExpired:
        print("wave27 child timed out after 1650s", flush=True)
        return 124
    print("wave27 child exit", proc.returncode, flush=True)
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

def build_remote(stage: str, chunk: int | None, out_path: Path) -> dict[str, Any]:
    policy = load_policy()
    if stage == "audit":
        files, hashes = build_payload_files(policy, "audit")
        payload = {
            "stage": "audit",
            "requirements": requirements_text(),
            "files": files,
            "input_hashes": hashes,
            "settings": {"posebusters": "0.6.5", "config": "mol", "full_report": True},
            "audit_specs": audit_specs(policy),
        }
    elif stage == "native":
        if chunk not in (0, 1, 2, 3):
            raise SystemExit("native chunk must be 0..3")
        files, hashes = build_payload_files(policy, "native")
        payload = {
            "stage": "native",
            "chunk": f"chunk{chunk + 1}",
            "requirements": requirements_text(),
            "files": files,
            "input_hashes": hashes,
            "settings": policy["native_control"]["vina"],
            "runs": native_runs(policy, chunk),
        }
    else:
        raise SystemExit("stage must be audit or native")
    template = (REPO_ROOT / STAGE_TEMPLATE).read_text(encoding="utf-8")
    rendered = inject_payload(template, payload)
    out_path = write_wrapper(rendered, Path(out_path))
    return {
        "ok": True,
        "stage": stage,
        "chunk": payload.get("chunk"),
        "path": str(out_path),
        "bytes": out_path.stat().st_size,
        "sha256": sha256_file(out_path),
        "payload_sha256": sha256_bytes(json_bytes(payload)),
    }


def build_smoke(out_path: Path) -> dict[str, Any]:
    body = (REPO_ROOT / "analysis/wave27_colab_smoke.py").read_text(encoding="utf-8")
    out_path = write_wrapper(body, Path(out_path))
    return {
        "ok": True,
        "stage": "smoke",
        "path": str(out_path),
        "bytes": out_path.stat().st_size,
        "sha256": sha256_file(out_path),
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
                current["atoms"].append(
                    {
                        "serial": int(tokens[1]),
                        "name": tokens[2],
                        "x": float(tokens[5]),
                        "y": float(tokens[6]),
                        "z": float(tokens[7]),
                        "ad_type": tokens[11],
                    }
                )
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


def load_reference_geometry(pid: str, policy: dict[str, Any]) -> dict[str, Any]:
    from rdkit import Chem

    target = policy["native_control"]["targets"][pid]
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
            raise ValueError(f"reference atom name mapping failed for {pid} atom {index}")
        atom_names[index] = matches[0]
    automorphisms = [tuple(match) for match in mol.GetSubstructMatches(mol, uniquify=False, useChirality=True)]
    return {
        "coords": coords,
        "atom_name_to_index": {name: index for index, name in atom_names.items()},
        "automorphisms": automorphisms,
        "heavy_atom_count": mol.GetNumAtoms(),
        "sdf_sha256": sha256_file(sdf_path),
        "json_sha256": sha256_file(meta_path),
    }


def load_receptor_coordinates(path: Path) -> dict[tuple[int, str, str], tuple[float, float, float]]:
    coords: dict[tuple[int, str, str], tuple[float, float, float]] = {}
    for line in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.startswith("ATOM"):
            continue
        tokens = line.split()
        if len(tokens) < 13:
            continue
        chain = tokens[4]
        if chain != "A":
            continue
        ad_type = tokens[12].strip().upper()
        if ad_type.startswith("H"):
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


def compute_mode_metrics(pid: str, model: dict[str, Any], ref, receptor_coords, contact_report, policy, mode_index: int) -> dict[str, Any]:
    heavy_coords = pose_heavy_coordinates(model, ref["heavy_atom_count"])
    rmsd = symmetry_aware_rmsd(ref["coords"], heavy_coords, ref["automorphisms"])
    altloc = policy["native_control"]["targets"][pid]["altloc_key"]
    native_contacts = contact_report["native_contact_sets"].get(altloc)
    if native_contacts is None:
        raise ValueError(f"native contact set {altloc!r} missing for {pid}")
    required = contact_report["required_catalytic_contacts"]
    recovered, details, native_recovered = contact_recovery(ref, receptor_coords, heavy_coords, required, native_contacts)
    passing = rmsd <= 2.0 + 1e-9 and recovered == len(required)
    return {
        "mode_index": mode_index,
        "vina_score_kcal_per_mol": model.get("score"),
        "rmsd_heavy_symmetry_aware_angstrom": round(rmsd, 4),
        "required_contacts_recovered": recovered,
        "required_contacts_total": len(required),
        "required_contact_details": details,
        "native_contacts_recovered": native_recovered,
        "native_contacts_total": len(native_contacts),
        "passes_wave27_acceptance": passing,
    }


_WAVE22_MODULE = None
_WAVE22_REF_CACHE: dict[str, Any] = {}


def _wave22_module():
    global _WAVE22_MODULE
    if _WAVE22_MODULE is not None:
        return _WAVE22_MODULE
    spec = importlib.util.spec_from_file_location("wave22_runner", ANALYSIS / "run_bace_compound_triage.py")
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    _WAVE22_MODULE = module
    return module


def wave22_crosscheck(pid, model, ref, receptor_coords, contact_report, policy):
    try:
        module = _wave22_module()
    except Exception as exc:
        return {"available": False, "error": f"{type(exc).__name__}: {exc}"}
    try:
        module_ref = _WAVE22_REF_CACHE.get(pid)
        if module_ref is None:
            module_ref = module.load_reference_geometry(pid)
            _WAVE22_REF_CACHE[pid] = module_ref
        altloc = policy["native_control"]["targets"][pid]["altloc_key"]
        metrics = module.compute_native_pose_metrics(pid, model, module_ref, receptor_coords, contact_report, altloc)
        return {
            "available": True,
            "rmsd_heavy_symmetry_aware_angstrom": metrics["rmsd_heavy_symmetry_aware_angstrom"],
            "required_contacts_recovered": metrics["required_contacts_recovered"],
            "required_contacts_total": metrics["required_contacts_total"],
        }
    except Exception as exc:
        return {"available": False, "error": f"{type(exc).__name__}: {exc}"}


def selectors(policy: dict[str, Any]) -> dict[str, Any]:
    source = REPO_ROOT / policy["selectors"]["source"]
    data = strict_json_load(source)
    wanted = {("7D5B", "134", "ILE"), ("7D5B", "245", "THR")}
    records = []
    for index, record in enumerate(data["records"]):
        key = record["atom_keys"][0]
        if (key["entry"], key["auth_seq"], key["auth_resname"]) not in wanted:
            continue
        records.append(
            {
                "source_record_index": index,
                "source_record_sha256": sha256_bytes(json_bytes(record)),
                "entry": key["entry"],
                "auth_seq": key["auth_seq"],
                "auth_resname": key["auth_resname"],
                "label_seq": key["label_seq"],
                "label_resname": key["label_resname"],
                "altloc": record["altloc"],
                "atom_count": record["atom_count"],
                "all_atom_geometry_status": record["all_atom_geometry_status"],
                "local_status": "MEASURED_NOT_INDEPENDENTLY_VALIDATED",
            }
        )
    if len(records) != 4:
        raise SystemExit(f"expected four ILE134/THR245 altloc records, got {len(records)}")
    return {
        "schema": "reversible-iris-color-change/bace-wave27-selectors/1",
        "source": policy["selectors"]["source"],
        "source_sha256": policy["selectors"]["source_sha256"],
        "records": records,
        "combinations": [
            {"id": "AA", "ILE134_altloc": "A", "THR245_altloc": "A"},
            {"id": "AB", "ILE134_altloc": "A", "THR245_altloc": "B"},
            {"id": "BA", "ILE134_altloc": "B", "THR245_altloc": "A"},
            {"id": "BB", "ILE134_altloc": "B", "THR245_altloc": "B"},
        ],
        "declarative_only": True,
        "generated_coordinates": False,
        "sidechain_invention": False,
        "candidate_2_pow_15_generation": False,
        "other_altlocs_used": False,
        "receptor_construction": False,
        "docking": False,
        "full_candidate_claim": False,
        "interpretation": "Declaration of four existing Wave20 altloc selectors only; not a receptor candidate, not native-state resolution, and not a docking model.",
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


def parse_usage_records(path: Path | None, policy: dict[str, Any]) -> dict[str, Any]:
    caps = policy["authorization"]["caps_compute_units"]
    if path is None or not Path(path).is_file():
        return {
            "schema": "reversible-iris-color-change/bace-wave27-usage/2",
            "records": [],
            "all_readable": False,
            "negative_delta": False,
            "cap_exceeded": False,
            "active_assignment_remaining": True,
            "total_observed_usage_compute_units": None,
            "caps": caps,
            "errors": ["usage records missing; fail closed"],
        }
    data = strict_json_load(path)
    records = data.get("records", [])
    errors: list[str] = []
    negative = False
    for record in records:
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
        record["before"] = raw_before
        record["after"] = raw_after
        delta = round(raw_before["balance_compute_units"] - raw_after["balance_compute_units"], 6)
        record["observed_balance_delta_at_measurement"] = delta
        if delta < 0:
            negative = True
            errors.append(f"negative observed balance delta for stage {stage}")
        cap = caps.get(stage)
        if cap is not None and delta > float(cap) + 1e-9:
            errors.append(f"stage cap exceeded for {stage}: {delta} > {cap}")
        if raw_before["active_assignments"] != 0 or raw_after["active_assignments"] != 0:
            errors.append(f"active assignments nonzero for stage {stage}")
        if record.get("measurement_kind") not in {"stage_boundary_observation", "delayed_read_only_reconciliation"}:
            errors.append(f"usage measurement kind missing or invalid for stage {stage}")
    if not records:
        errors.append("no usage records")
        total = None
        final_active = 1
        final_balance = None
    else:
        total = round(records[0]["before"]["balance_compute_units"] - records[-1]["after"]["balance_compute_units"], 6)
        stage_sum = round(sum(record.get("observed_balance_delta_at_measurement", 0.0) for record in records), 6)
        if abs(total - stage_sum) > 1e-9:
            errors.append(f"usage reconciliation mismatch: start-to-final {total} != summed observed deltas {stage_sum}")
        final_active = int(records[-1]["after"]["active_assignments"])
        final_balance = float(records[-1]["after"]["balance_compute_units"])
        if final_active != 0:
            errors.append("final active assignments nonzero")
        if final_balance < float(caps["reserve_floor"]) - 1e-9:
            errors.append(f"final balance reserve floor breach: {final_balance} < {caps['reserve_floor']}")
        if total > float(caps["total"]) + 1e-9:
            errors.append(f"total cap exceeded: {total} > {caps['total']}")
        if total > float(caps["operational_stop_at_cumulative"]) + 1e-9:
            errors.append(f"operational stop exceeded: {total} > {caps['operational_stop_at_cumulative']}")
    return {
        "schema": "reversible-iris-color-change/bace-wave27-usage/2",
        "records": records,
        "measurement_caveat": data.get("measurement_caveat"),
        "stage_delta_field": "observed_balance_delta_at_measurement",
        "original_record_count": data.get("original_record_count"),
        "final_reconciliation": data.get("final_reconciliation"),
        "native_chunk_balance_observations": data.get("native_chunk_balance_observations", []),
        "native_chunk_balance_observation_policy": data.get("native_chunk_balance_observation_policy"),
        "all_readable": not any("unreadable" in error or "does not match raw text" in error for error in errors),
        "negative_delta": negative,
        "cap_exceeded": any("cap exceeded" in error or "operational stop" in error for error in errors),
        "active_assignment_remaining": final_active != 0,
        "total_observed_usage_compute_units": total,
        "final_balance_compute_units": final_balance,
        "final_active_assignments": final_active,
        "caps": caps,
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


def audit_from_dir(directory: Path) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    records = strict_json_load(directory / "audit_records.json")
    summary = strict_json_load(directory / "audit_summary.json")
    return records, summary


def native_metrics_from_dir(directory: Path, policy: dict[str, Any]) -> dict[str, Any]:
    summary = strict_json_load(directory / "native_summary.json")
    all_runs = []
    pid_cache: dict[str, tuple[Any, Any, Any]] = {}
    for run in summary["runs"]:
        pid = run["target"]
        seed = int(run["seed"])
        if pid not in pid_cache:
            pid_cache[pid] = (
                load_reference_geometry(pid, policy),
                load_receptor_coordinates(REPO_ROOT / policy["native_control"]["targets"][pid]["receptor"]),
                strict_json_load(REPO_ROOT / policy["native_control"]["targets"][pid]["contact_report"]),
            )
        ref, receptor_coords, contact_report = pid_cache[pid]
        pose_path = safe_relative_path(directory / "poses", run["pose_file"], bare_filename=True, label="pose_file")
        models = parse_pdbqt_models(pose_path)
        log_path = directory / "logs" / f"{pid}_seed{seed}.log"
        vina_log = strict_json_load(log_path)
        vina_log_mode_count = int(vina_log.get("mode_count", -1))
        vina_log_energy_count = len(vina_log.get("energies", []))
        summary_mode_count = int(run.get("mode_count", -1))
        summary_energy_count = len(run.get("energies", []))
        per_mode = []
        crosschecks = []
        for index, model in enumerate(models, start=1):
            metrics = compute_mode_metrics(pid, model, ref, receptor_coords, contact_report, policy, index)
            cross = wave22_crosscheck(pid, model, ref, receptor_coords, contact_report, policy)
            crosschecks.append(cross)
            per_mode.append(metrics)
        passing_modes = [item["mode_index"] for item in per_mode if item["passes_wave27_acceptance"]]
        best = min(per_mode, key=lambda item: item["rmsd_heavy_symmetry_aware_angstrom"]) if per_mode else None
        crosscheck_agreement = all(
            cross.get("available") is True
            and cross.get("rmsd_heavy_symmetry_aware_angstrom") == item["rmsd_heavy_symmetry_aware_angstrom"]
            and cross.get("required_contacts_recovered") == item["required_contacts_recovered"]
            and cross.get("required_contacts_total") == item["required_contacts_total"]
            for cross, item in zip(crosschecks, per_mode)
        )
        all_runs.append(
            {
                "target": pid,
                "seed": seed,
                "status": run["status"],
                "pose_file": run["pose_file"],
                "pose_sha256": run["pose_sha256"],
                "mode_count": len(models),
                "requested_n_poses": int(policy["native_control"]["vina"]["n_poses"]),
                "summary_mode_count": summary_mode_count,
                "summary_energy_count": summary_energy_count,
                "vina_log_mode_count": vina_log_mode_count,
                "vina_log_energy_count": vina_log_energy_count,
                "all_modes_retained": bool(
                    len(models) > 0
                    and len(models) == summary_mode_count == summary_energy_count == vina_log_mode_count == vina_log_energy_count
                ),
                "passing_mode_indices": passing_modes,
                "seed_passed": bool(passing_modes),
                "best_rmsd_mode": best,
                "modes": per_mode,
                "wave22_crosscheck_agreement": crosscheck_agreement,
                "wave22_crosscheck_available": all(cross.get("available") is True for cross in crosschecks),
                "wave22_crosscheck_mismatches": [cross for cross in crosschecks if cross.get("available") is not True],
            }
        )
    by_target = {}
    for pid in TARGETS:
        runs = [run for run in all_runs if run["target"] == pid]
        best_values = [run["best_rmsd_mode"]["rmsd_heavy_symmetry_aware_angstrom"] for run in runs if run["best_rmsd_mode"]]
        by_target[pid] = {
            "runs": len(runs),
            "runs_passed": sum(1 for run in runs if run["seed_passed"]),
            "all_seeds_passed": len(runs) == 4 and all(run["seed_passed"] for run in runs),
            "best_rmsd_angstrom": min(best_values) if best_values else None,
        }
    all_passed = all(run["seed_passed"] and run["all_modes_retained"] and run["status"] == "completed" for run in all_runs)
    environment = strict_json_load(directory / "environment.json") if (directory / "environment.json").is_file() else {}
    return {
        "schema": "reversible-iris-color-change/bace-wave27-native-metrics/1",
        "runs": all_runs,
        "remote_environment": environment,
        "by_target": by_target,
        "all_eight_runs_passed": bool(len(all_runs) == 8 and all_passed),
        "acceptance_rule": policy["native_control"]["acceptance"]["per_target_seed"],
        "all_modes_retained": all(run["all_modes_retained"] for run in all_runs),
        "wave22_crosscheck_all_agree": all(run["wave22_crosscheck_agreement"] for run in all_runs),
    }


def build_report(policy, status, audit_summary, native_summary, usage, selectors_doc, claims, execution=None, zip_info=None) -> str:
    lines = [
        "# Wave27 additive PoseBusters audit and predeclared proxy native-control repair",
        "",
        f"- Status: `{status}`",
        f"- Policy: `{POLICY_REL}` SHA-256 `{sha256_file(REPO_ROOT / POLICY_REL)}`",
        f"- Base commit: `{policy['base_commit']}`",
        "- Candidate docking: not performed. Receptor construction: not performed. Coordinate generation: not performed.",
        "",
        "## Audit",
    ]
    if audit_summary is None:
        lines.append("- Audit not executed.")
    else:
        lines.extend(
            [
                f"- Records: {audit_summary['records_completed']} / {audit_summary['records_expected']} (docked {audit_summary['docked_mode_records']}, reference {audit_summary['reference_ligand_records']}).",
                f"- Conversion failures: {audit_summary['conversion_failures']}.",
                f"- G2 reference sanity: `{audit_summary['gate_g2_reference_sanity_passed']}`.",
                f"- G3 audit integrity: `{audit_summary['gate_g3_audit_integrity_passed']}`.",
                "- Docked-mode failures remain reported and are not filtered.",
            ]
        )
        for pid, item in sorted(audit_summary.get("reference_sanity", {}).get("targets", {}).items()):
            lines.append(f"- Reference {pid}: checks `{item['checks_passed']}`, finite `{item['finite_results']}`, passed `{item['passed']}`.")
    lines.extend(["", "## Native control"])
    if native_summary is None:
        lines.append("- Native control not executed.")
    else:
        for pid, item in sorted(native_summary["by_target"].items()):
            lines.append(f"- {pid}: {item['runs_passed']}/4 seeds passed; all seeds `{item['all_seeds_passed']}`; best RMSD `{item['best_rmsd_angstrom']}` A.")
        lines.append(f"- All eight runs passed: `{native_summary['all_eight_runs_passed']}`; all produced modes retained: `{native_summary['all_modes_retained']}`.")
        mode_counts = ", ".join(f"{run['target']} seed {run['seed']}: {run['mode_count']}" for run in native_summary["runs"])
        lines.append(f"- Requested n_poses per run: `80`; retained mode counts: {mode_counts}. Vina may return fewer than 80 with `min_rmsd=1.0`; every produced mode is retained and no cutoff or seed was relaxed.")
        lines.append("- Same-frame symmetry-aware heavy-atom RMSD <= 2.0 A and all six required catalytic contacts <= 4.0 A per target/seed.")
        failing = [run for run in native_summary["runs"] if not run["seed_passed"]]
        for run in failing:
            best = run["best_rmsd_mode"]
            missing = [item for item in best["required_contact_details"] if not item["recovered"]]
            lines.append(
                f"- Failure detail {run['target']} seed {run['seed']}: best RMSD `{best['rmsd_heavy_symmetry_aware_angstrom']}` A, contacts `{best['required_contacts_recovered']}/{best['required_contacts_total']}`; "
                + "; ".join(f"{item['receptor']} {item['distance_angstrom']} A > {item['cutoff_angstrom']} A" for item in missing)
            )
    lines.extend(
        [
            "",
            "## Compute",
            f"- Total observed usage: `{usage.get('total_observed_usage_compute_units')}` units (start balance minus final reconciliation balance); caps `{usage['caps']}`.",
            "- Stage deltas are `observed_balance_delta_at_measurement`, not stage-synchronous billing events. The byte-identical 2233.91 smoke/audit snapshots do not prove true zero stage cost; delayed reconciliation may move units between stages.",
            f"- Final balance: `{usage.get('final_balance_compute_units')}` units; reserve floor `{usage['caps']['reserve_floor']}` units enforced.",
            f"- Final active assignments: `{usage.get('final_active_assignments')}`.",
            f"- Read-only final reconciliation showed unchanged balance `{usage.get('final_balance_compute_units')}` and active assignments `{usage.get('final_active_assignments')}`; no new scientific jobs were executed. The raw CLI output has no timestamp, so no reconciliation timestamp is asserted. Original raw stage rows are preserved and the final reconciliation is a separate record.",
            "- Per-chunk balances without retained raw CLI text are labeled unverified observations and excluded from authoritative accounting.",
            "",
            "## Execution evidence",
        ]
    )
    if execution:
        smoke = execution.get("smoke", {})
        lines.append(f"- Smoke actual command: `{smoke.get('actual_command')}`; session `{smoke.get('session')}`; wrapper `{smoke.get('wrapper')}`.")
        lines.append("- The simplified documented command was not the actual smoke; the fresh auto-released `build-smoke` wrapper was used.")
        for chunk in execution.get("native_chunks", []):
            lines.append(f"- Native {chunk.get('chunk')}: session `{chunk.get('session')}`, exec/down/stop commands recorded; exec transcript retained.")
        cleanup = execution.get("cleanup_evidence", {})
        lines.append(f"- Cleanup: final active assignments `{cleanup.get('final_active_assignments')}`; final sessions output `{cleanup.get('final_sessions_output')}`.")
        lines.append("- Per-session create/download/stop transcripts were not all retained; cleanup is evidenced by final active_assignments=0 and no active sessions, not by invented logs.")
    else:
        lines.append("- Execution transcript metadata not supplied.")
    lines.extend(
        [
            "",
            "## Provenance",
        ]
    )
    if zip_info:
        lines.append("- Original remote ZIPs are retained byte-for-byte under `provenance/remote_zips/` with hashes and bounded member/expansion limits.")
        lines.append("- Remote ZIP bytes are original downloads; they are not claimed to be reconstructible from dossier text.")
    else:
        lines.append("- Original remote ZIPs were not supplied and are explicitly unretained.")
    lines.append("- Canonical environment output is normalized and portable; raw remote package/platform evidence remains in each audit/chunk environment.json.")
    lines.append(f"- Original data producer: `analysis/wave27_colab_stage.py` at commit `31142e4` SHA-256 `{ORIGINAL_PRODUCER_STAGE_SHA256}`. The current stage SHA-256 is `{sha256_file(REPO_ROOT / 'analysis/wave27_colab_stage.py')}`; remediation changed nonfinite bookkeeping only after data production, and the current code is not claimed to have produced the original records.")
    lines.extend(
        [
            "",
            "## Selectors",
            "- Four existing 7D5B ILE134/THR245 AA/AB/BA/BB selectors are declared only; `generated_coordinates=false`, `sidechain_invention=false`.",
            "",
            "## Claim boundaries",
            f"- native_gate_cleared: `{claims['native_gate_cleared']}`",
            f"- candidate_promotion_allowed: `{claims['candidate_promotion_allowed']}`",
            f"- clinical_claim: `{claims['clinical_claim']}`; human_use_claim: `{claims['human_use_claim']}`; animal_ready: `{claims['animal_ready']}`",
            f"- Wave22 candidate results remain diagnostic: `{claims['wave22_candidate_results_are_diagnostic']}`",
            "- Vina scores are scoring-function values, not measured affinity.",
            "",
            "This dossier is additive and outside the historical unified 14 runs / 85 outputs / 21 tracked input pins.",
            "",
        ]
    )
    return "\n".join(lines)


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
    # Validate all supplied inputs before touching final_out.
    for opt_label, opt_path in (
        ("--audit-zip", args.audit_zip),
        ("--usage", args.usage),
        ("--execution-evidence", getattr(args, "execution_evidence", None)),
    ):
        if opt_path is not None and not Path(opt_path).is_file():
            raise SystemExit(f"missing {opt_label}: {opt_path}")
    for chunk_zip in args.native_chunk or []:
        if not Path(chunk_zip).is_file():
            raise SystemExit(f"missing --native-chunk: {chunk_zip}")
    for log_path in getattr(args, "remote_log", None) or []:
        if not Path(log_path).is_file():
            raise SystemExit(f"missing --remote-log: {log_path}")
    with tempfile.TemporaryDirectory(prefix="wave27-finalize-") as tmp_root:
        stage_tmp = Path(tmp_root)
        out = stage_tmp / "staged_dossier"
        out.mkdir(parents=True)
        return _finalize_staged(args, policy, stage_tmp, out, final_out)


def _finalize_staged(args, policy: dict[str, Any], stage_tmp: Path, out: Path, final_out: Path) -> dict[str, Any]:
    audit_dir = native_dirs = None
    audit_summary = None
    native_summary = None
    errors: list[str] = []
    if args.audit_zip:
        extract_zip(Path(args.audit_zip), stage_tmp / "audit")
        audit_dir = stage_tmp / "audit"
        records, audit_summary = audit_from_dir(audit_dir)
        expected_ids = [spec["record_id"] for spec in audit_specs(policy)]
        if [record["record_id"] for record in records] != expected_ids:
            errors.append("audit record IDs do not match expected sequence")
        if len(records) != 321 or audit_summary.get("records_expected") != 321:
            errors.append("audit does not contain 321 records")
    # Native zips are extracted below in a dedicated pass so audit remains readable.
    native_run_dirs = []
    for chunk_zip in args.native_chunk or []:
        chunk_name = Path(chunk_zip).stem
        target_dir = stage_tmp / chunk_name
        extract_zip(Path(chunk_zip), target_dir)
        native_run_dirs.append(target_dir)
    if native_run_dirs:
        combined_runs = []
        by_target = {pid: {"runs": [], "runs_passed": 0, "all_seeds_passed": False, "best_rmsd_angstrom": None} for pid in TARGETS}
        cross_agree = True
        all_modes = True
        for directory in native_run_dirs:
            metrics = native_metrics_from_dir(directory, policy)
            combined_runs.extend(metrics["runs"])
            cross_agree = cross_agree and metrics["wave22_crosscheck_all_agree"]
            all_modes = all_modes and metrics["all_modes_retained"]
        for pid in TARGETS:
            runs = [run for run in combined_runs if run["target"] == pid]
            by_target[pid] = {
                "runs": len(runs),
                "runs_passed": sum(1 for run in runs if run["seed_passed"]),
                "all_seeds_passed": len(runs) == 4 and all(run["seed_passed"] for run in runs),
                "best_rmsd_angstrom": min((run["best_rmsd_mode"]["rmsd_heavy_symmetry_aware_angstrom"] for run in runs if run["best_rmsd_mode"]), default=None),
            }
        all_passed = len(combined_runs) == 8 and all(run["seed_passed"] and run["all_modes_retained"] and run["status"] == "completed" for run in combined_runs)
        native_summary = {
            "schema": "reversible-iris-color-change/bace-wave27-native-metrics/1",
            "runs": combined_runs,
            "by_target": by_target,
            "all_eight_runs_passed": all_passed,
            "all_modes_retained": all_modes,
            "wave22_crosscheck_all_agree": cross_agree,
            "acceptance_rule": policy["native_control"]["acceptance"]["per_target_seed"],
        }
    usage = parse_usage_records(Path(args.usage) if args.usage else None, policy)
    if usage["errors"]:
        errors.extend(usage["errors"])
    if audit_summary is not None and not audit_summary.get("audit_gates_passed"):
        status = AUDIT_FAIL_STATUS
    elif native_summary is not None:
        status = PASS_STATUS if native_summary["all_eight_runs_passed"] else FAIL_STATUS
    elif audit_summary is not None and audit_summary.get("audit_gates_passed"):
        status = "audit_gates_passed_native_not_executed"
    else:
        status = "not_executed_preflight_only"
    claims = {
        "native_gate_cleared": False,
        "candidate_promotion_allowed": False,
        "clinical_claim": False,
        "human_use_claim": False,
        "animal_ready": False,
        "affinity_or_selectivity_claim": False,
        "iris_efficacy_or_safety_claim": False,
        "vina_score_is_measured_affinity": False,
        "wave22_candidate_results_are_diagnostic": True,
        "candidate_docking_performed": False,
        "receptor_construction_performed": False,
        "generated_coordinates": False,
        "sidechain_invention": False,
    }
    selectors_doc = selectors(policy)
    # Copy the exact policy bytes as the dossier policy copy.
    (out / "policy.json").write_bytes((REPO_ROOT / POLICY_REL).read_bytes())
    write_json(out / "selectors" / "wave27_selectors.json", selectors_doc)
    write_json(out / "usage" / "usage_records.json", usage)
    if audit_dir is not None:
        shutil.copytree(audit_dir, out / "audit")
    for directory, chunk_zip in zip(native_run_dirs, args.native_chunk or []):
        name = Path(chunk_zip).stem
        shutil.copytree(directory, out / "native_control" / name)
    if native_summary is not None:
        write_json(out / "native_control" / "native_metrics.json", native_summary)
    if audit_summary is not None:
        write_json(out / "audit" / "audit_summary.json", audit_summary)
    execution = strict_json_load(Path(args.execution_evidence)) if getattr(args, "execution_evidence", None) else None
    if execution is not None:
        write_json(out / "provenance" / "execution_sessions.json", execution)
    zip_info: dict[str, Any] = {}
    downloaded: dict[str, Any] = {}
    if getattr(args, "retain_remote_zips", False):
        (out / "provenance" / "remote_zips").mkdir(parents=True, exist_ok=True)
        supplied = [("audit", args.audit_zip)] if args.audit_zip else []
        supplied.extend((Path(path).stem, path) for path in (args.native_chunk or []))
        for label, path in supplied:
            path = Path(path)
            info = validate_zip(path)
            target = out / "provenance" / "remote_zips" / path.name
            shutil.copy2(path, target)
            info["retained_path"] = str(target.relative_to(out))
            info["retained_sha256"] = sha256_file(target)
            info["original_download_bytes"] = True
            info["reconstructible_from_dossier_text"] = False
            zip_info[label] = info
            downloaded[label] = {
                "filename": path.name,
                "sha256": info["sha256"],
                "bytes": info["bytes"],
                "retained_path": info["retained_path"],
                "members": info["members"],
                "uncompressed_bytes": info["uncompressed_bytes"],
                "original_download_bytes": True,
                "reconstructible_from_dossier_text": False,
            }
    write_json(
        out / "provenance" / "downloaded_artifacts.json",
        {
            "schema": "reversible-iris-color-change/bace-wave27-downloaded-artifacts/2",
            "retention": {
                "original_remote_zips_retained": bool(zip_info),
                "reconstructible_from_dossier_text": False,
                "note": "When retained, these are the original Colab download bytes. They are not claimed to be reconstructible from dossier text.",
                "limits": ZIP_LIMITS,
            },
            "artifacts": downloaded,
        },
    )
    write_json(out / "provenance" / "source_hashes.json", {"policy_sha256": sha256_file(REPO_ROOT / POLICY_REL), "inputs": {name: item for name, item in sorted(policy["inputs"].items())}})
    original_producer = {
        "schema": "reversible-iris-color-change/bace-wave27-original-producer/1",
        "path": "analysis/wave27_colab_stage.py",
        "commit": ORIGINAL_PRODUCER_COMMIT,
        "sha256": ORIGINAL_PRODUCER_STAGE_SHA256,
        "current_sha256": sha256_file(REPO_ROOT / "analysis/wave27_colab_stage.py"),
        "remediation_note": "The original 321 audit records and eight native-control runs were produced by wave27_colab_stage.py at commit 31142e4. The current stage code differs from that producer in nonfinite bookkeeping added after data production; the current stage code is not claimed to have produced the original records.",
    }
    write_json(out / "provenance" / "original_producer.json", original_producer)
    normalized_toolchain = {
        "posebusters": policy["tools"]["posebusters"],
        "meeko": policy["tools"]["meeko"],
        "rdkit": policy["tools"]["rdkit"],
        "numpy": policy["tools"]["numpy"],
        "pandas": policy["tools"]["pandas"],
        "scipy": policy["tools"]["scipy"],
        "pyyaml": policy["tools"]["pyyaml"],
        "gemmi": policy["tools"]["gemmi"],
        "vina": policy["tools"]["vina"],
    }
    write_json(
        out / "provenance" / "environment.json",
        {
            "schema": "reversible-iris-color-change/bace-wave27-environment/2",
            "canonical_portable_toolchain": True,
            "python_requires": policy["tools"]["python"],
            "toolchain": normalized_toolchain,
            "raw_remote_environment_paths": [
                "audit/environment.json",
                "native_control/wave27_native_chunk1/environment.json",
                "native_control/wave27_native_chunk2/environment.json",
                "native_control/wave27_native_chunk3/environment.json",
                "native_control/wave27_native_chunk4/environment.json",
            ],
            "host_specific_fields_excluded": ["sys.version", "sys.platform"],
            "note": "Canonical environment output is normalized; raw remote Python/platform/package evidence is preserved separately in the cited files.",
        },
    )
    commands = {
        "schema": "reversible-iris-color-change/bace-wave27-commands/2",
        "smoke": {
            "actual_command": "colab --auth adc run --timeout 900 /tmp/wave27_smoke_runner.py",
            "wrapper_build_command": "python3 analysis/run_bace_wave27_native_control.py build-smoke --out /tmp/wave27_smoke_runner.py",
            "note": "The fresh auto-released smoke used the build-smoke wrapper, not the simplified documented command.",
        },
        "audit": {
            "build_command": "python3 analysis/run_bace_wave27_native_control.py build-remote --stage audit --out /tmp/wave27_audit_runner.py",
            "session": "wave27-audit-1",
            "exec_command": "colab --auth adc exec -s wave27-audit-1 -f /tmp/wave27_audit_runner.py --timeout 1200",
            "download_command": "colab --auth adc download -s wave27-audit-1 /content/wave27/wave27_audit.zip /tmp/wave27_downloads/wave27_audit.zip",
            "stop_command": "colab --auth adc stop -s wave27-audit-1",
        },
        "native_chunks": [
            {
                "chunk": f"chunk{index + 1}",
                "build_command": f"python3 analysis/run_bace_wave27_native_control.py build-remote --stage native --chunk {index} --out /tmp/wave27_native_chunk{index + 1}_runner.py",
                "session": f"wave27-native-{index + 1}",
                "exec_command": f"colab --auth adc exec -s wave27-native-{index + 1} -f /tmp/wave27_native_chunk{index + 1}_runner.py --timeout 1800",
                "download_command": f"colab --auth adc download -s wave27-native-{index + 1} /content/wave27/wave27_native.zip /tmp/wave27_downloads/wave27_native_chunk{index + 1}.zip",
                "stop_command": f"colab --auth adc stop -s wave27-native-{index + 1}",
            }
            for index in range(4)
        ],
        "reconciliation": "colab --auth adc usage",
    }
    dossier = "analysis/bace-wave27-native-control-run-2026-12-24"
    commands["finalize"] = shlex.join(
        [
            "python3",
            "analysis/run_bace_wave27_native_control.py",
            "finalize",
            "--audit-zip",
            f"{dossier}/provenance/remote_zips/wave27_audit.zip",
            "--native-chunk",
            f"{dossier}/provenance/remote_zips/wave27_native_chunk1.zip",
            "--native-chunk",
            f"{dossier}/provenance/remote_zips/wave27_native_chunk2.zip",
            "--native-chunk",
            f"{dossier}/provenance/remote_zips/wave27_native_chunk3.zip",
            "--native-chunk",
            f"{dossier}/provenance/remote_zips/wave27_native_chunk4.zip",
            "--usage",
            f"{dossier}/usage/usage_records.json",
            "--execution-evidence",
            f"{dossier}/provenance/execution_sessions.json",
            "--retain-remote-zips",
            "--remote-log",
            f"{dossier}/provenance/colab_logs/wave27_smoke_output12.txt",
            "--remote-log",
            f"{dossier}/provenance/colab_logs/wave27_audit_exec_output.txt",
            "--remote-log",
            f"{dossier}/provenance/colab_logs/wave27_native_chunk1_exec.txt",
            "--remote-log",
            f"{dossier}/provenance/colab_logs/wave27_native_chunk2_exec.txt",
            "--remote-log",
            f"{dossier}/provenance/colab_logs/wave27_native_chunk3_exec.txt",
            "--remote-log",
            f"{dossier}/provenance/colab_logs/wave27_native_chunk4_exec.txt",
            "--remote-log",
            f"{dossier}/provenance/colab_logs/wave27_sessions_final.txt",
            "--remote-log",
            f"{dossier}/provenance/colab_logs/wave27_usage_reconciliation.txt",
            "--out",
            "/tmp/wave27-regeneration",
        ]
    )
    write_json(out / "provenance" / "commands.json", commands)
    if getattr(args, "remote_log", None):
        log_index = {}
        for log_path in args.remote_log:
            source = Path(log_path)
            target = out / "provenance" / "colab_logs" / source.name
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(source, target)
            log_index[source.name] = {"sha256": sha256_file(target), "bytes": target.stat().st_size}
        write_json(out / "provenance" / "colab_logs" / "index.json", log_index)
    report = build_report(policy, status, audit_summary, native_summary, usage, selectors_doc, claims, execution=execution, zip_info=zip_info)
    write_bytes_atomic(out / "report.md", report.encode("utf-8"))
    write_json(
        out / "verification" / "metadata.json",
        {
            "schema": "reversible-iris-color-change/bace-wave27-verification-metadata/1",
            "standalone_verifier": "analysis/verify_bace_wave27_native_control.py",
            "focused_tests": "analysis/test_bace_wave27_native_control.py",
            "independent_checks": ["input hashes", "output hashes", "321 audit records and all 44 PoseBusters fields", "8 runs with requested n_poses=80 and all produced modes retained", "symmetry-aware RMSD", "six required contacts", "raw-usage observed deltas, caps and reserve floor", "fail-closed claims", "retained remote ZIP bounds and symlink rejection", "original producer SHA-256", "historical 14/85/21 preservation"],
            "original_producer_note": "The original records were produced by analysis/wave27_colab_stage.py at commit 31142e4; current stage code is separately hashed and not claimed as the original producer.",
            "errors": errors,
        },
    )
    write_json(
        out / "run_manifest.json",
        {
            "schema": "reversible-iris-color-change/bace-wave27-run-manifest/1",
            "status": status,
            "policy_sha256": sha256_file(REPO_ROOT / POLICY_REL),
            "files": {str(path.relative_to(out)): {"sha256": sha256_file(path), "bytes": path.stat().st_size} for path in sorted(out.rglob("*")) if path.is_file() and path.name != "run_manifest.json"},
        },
    )
    receipt = {
        "schema": "reversible-iris-color-change/bace-wave27-receipt/1",
        "wave": 27,
        "date": "2026-12-24",
        "branch": policy["branch"],
        "base_commit": policy["base_commit"],
        "policy_sha256": sha256_file(REPO_ROOT / POLICY_REL),
        "status": status,
        "statuses": {
            "pass": PASS_STATUS,
            "fail": FAIL_STATUS,
            "audit_fail": AUDIT_FAIL_STATUS,
        },
        "claims": claims,
        "audit": {
            "records_completed": audit_summary["records_completed"] if audit_summary else 0,
            "records_expected": 321,
            "docked_mode_records": audit_summary["docked_mode_records"] if audit_summary else 0,
            "reference_ligand_records": audit_summary["reference_ligand_records"] if audit_summary else 0,
            "conversion_failures": audit_summary["conversion_failures"] if audit_summary else None,
            "gate_g2_reference_sanity_passed": audit_summary["gate_g2_reference_sanity_passed"] if audit_summary else False,
            "gate_g3_audit_integrity_passed": audit_summary["gate_g3_audit_integrity_passed"] if audit_summary else False,
            "audit_gates_passed": audit_summary["audit_gates_passed"] if audit_summary else False,
            "reference_sanity": audit_summary["reference_sanity"] if audit_summary else None,
        },
        "native_control": {
            "executed": native_summary is not None,
            "runs_expected": 8,
            "runs_completed": len(native_summary["runs"]) if native_summary else 0,
            "runs_passed": sum(1 for run in native_summary["runs"] if run["seed_passed"]) if native_summary else 0,
            "all_eight_runs_passed": native_summary["all_eight_runs_passed"] if native_summary else False,
            "all_modes_retained": native_summary["all_modes_retained"] if native_summary else None,
            "settings": policy["native_control"]["vina"],
            "by_target": native_summary["by_target"] if native_summary else None,
        },
        "selectors": {
            "source": policy["selectors"]["source"],
            "source_sha256": policy["selectors"]["source_sha256"],
            "combinations": ["AA", "AB", "BA", "BB"],
            "declarative_only": True,
            "generated_coordinates": False,
            "sidechain_invention": False,
        },
        "usage": usage,
        "remote_zip_retention": {
            "original_remote_zips_retained": bool(zip_info),
            "retained_paths": sorted(info.get("retained_path") for info in zip_info.values()),
            "reconstructible_from_dossier_text": False,
        },
        "execution_sessions": execution,
        "historical_preservation": {
            "historical_runs": 14,
            "historical_outputs": 85,
            "historical_tracked_input_pins": 21,
            "wave20_wave22_wave26_modified": False,
            "wave22_receipt_sha256": policy["inputs"]["wave22_receipt"]["sha256"],
            "wave20_local_state_geometry_sha256": policy["inputs"]["wave20_local_state_geometry"]["sha256"],
        },
        "original_producer": original_producer,
        "analysis_sources": {
            POLICY_REL: sha256_file(REPO_ROOT / POLICY_REL),
            "analysis/run_bace_wave27_native_control.py": sha256_file(REPO_ROOT / "analysis/run_bace_wave27_native_control.py"),
            "analysis/wave27_colab_stage.py": sha256_file(REPO_ROOT / "analysis/wave27_colab_stage.py"),
            "analysis/wave27_colab_smoke.py": sha256_file(REPO_ROOT / "analysis/wave27_colab_smoke.py"),
            "analysis/wave27-colab-requirements.txt": sha256_file(REPO_ROOT / "analysis/wave27-colab-requirements.txt"),
            "analysis/verify_bace_wave27_native_control.py": sha256_file(REPO_ROOT / "analysis/verify_bace_wave27_native_control.py") if (REPO_ROOT / "analysis/verify_bace_wave27_native_control.py").is_file() else None,
            "analysis/test_bace_wave27_native_control.py": sha256_file(REPO_ROOT / "analysis/test_bace_wave27_native_control.py") if (REPO_ROOT / "analysis/test_bace_wave27_native_control.py").is_file() else None,
        },
        "errors": errors,
    }
    write_json(out / "receipt.json", receipt)
    # Output inventory is computed after all content exists; receipt is not self-hashed.
    outputs = {}
    for path in sorted(out.rglob("*")):
        if not path.is_file() or path.name == "receipt.json":
            continue
        outputs[str(path.relative_to(out))] = {"sha256": sha256_file(path), "bytes": path.stat().st_size}
    receipt["outputs"] = outputs
    write_json(out / "receipt.json", receipt)
    receipt_sha = sha256_file(out / "receipt.json")
    _replace_dir_safely(out, final_out)
    return {"ok": not errors, "status": status, "out": str(final_out), "receipt_sha256": receipt_sha, "errors": errors}


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("preflight")
    p_build = sub.add_parser("build-remote")
    p_build.add_argument("--stage", choices=["audit", "native"], required=True)
    p_build.add_argument("--chunk", type=int)
    p_build.add_argument("--out", type=Path, required=True)
    p_smoke = sub.add_parser("build-smoke")
    p_smoke.add_argument("--out", type=Path, required=True)
    p_sel = sub.add_parser("selectors")
    p_sel.add_argument("--out", type=Path)
    p_fin = sub.add_parser("finalize")
    p_fin.add_argument("--audit-zip", type=Path)
    p_fin.add_argument("--native-chunk", type=Path, action="append")
    p_fin.add_argument("--usage", type=Path)
    p_fin.add_argument("--remote-log", type=Path, action="append")
    p_fin.add_argument("--execution-evidence", type=Path)
    p_fin.add_argument("--retain-remote-zips", action="store_true")
    p_fin.add_argument("--out", type=Path, default=REPO_ROOT / DOSSIER_REL)
    args = parser.parse_args(argv)
    if args.command == "preflight":
        result = preflight()
        print(json.dumps(result, indent=2, sort_keys=True))
        return 0 if result["ok"] else 1
    if args.command == "build-remote":
        result = build_remote(args.stage, args.chunk, args.out)
        print(json.dumps(result, indent=2, sort_keys=True))
        return 0
    if args.command == "build-smoke":
        result = build_smoke(args.out)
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
