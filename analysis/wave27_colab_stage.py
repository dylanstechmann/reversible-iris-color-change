#!/usr/bin/env python3
"""Self-contained Colab CPU stage for Wave27 audit or native-control docking.

This file is committed as a template. The local orchestrator injects a
gzip+base64 payload into PAYLOAD_B64 and sends the result to a Colab CPU kernel
with `colab exec -f`. The script writes a self-contained zip under /content.

It installs only the pinned Wave27 CPU wheels, verifies every input hash, and
records every audit record or docking run without filtering.
"""
from __future__ import annotations

import argparse
import base64
import shutil
import tempfile
import csv
import gzip
import hashlib
import io
import json
import math
import os
import platform
import re
import subprocess
import sys
import time
import traceback
import zipfile
from pathlib import Path

PAYLOAD_B64 = "__WAVE27_PAYLOAD__"
WORK = Path("/content/wave27")


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def json_bytes(obj):
    return (json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=True) + "\n").encode("utf-8")


def write_json(path: Path, obj) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(json_bytes(obj))


def load_payload() -> dict:
    if PAYLOAD_B64 == "__WAVE27_PAYLOAD__":
        raise SystemExit("no injected payload")
    raw = gzip.decompress(base64.b64decode(PAYLOAD_B64.encode("ascii")))
    return json.loads(raw.decode("utf-8"))


def _safe_rel(root: Path, rel: str) -> Path:
    if not isinstance(rel, str) or not rel or "\x00" in rel or "\\" in rel or rel.startswith("/") or Path(rel).is_absolute():
        raise SystemExit(f"unsafe payload path: {rel!r}")
    if any(part == ".." for part in Path(rel).parts):
        raise SystemExit(f"unsafe payload traversal: {rel!r}")
    root_res = root.resolve()
    cand = (root_res / rel).resolve()
    if not cand.is_relative_to(root_res) or cand == root_res:
        raise SystemExit(f"unsafe payload path escapes root: {rel!r}")
    return cand


def materialize(payload: dict) -> tuple[Path, dict]:
    root = WORK / "inputs"
    if root.exists():
        shutil.rmtree(root)
    out_dir = WORK / "outputs"
    if out_dir.exists():
        shutil.rmtree(out_dir)
    root.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)
    for rel, encoded in payload["files"].items():
        target = _safe_rel(root, rel)
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(base64.b64decode(encoded.encode("ascii")))
    for rel, expected in payload["input_hashes"].items():
        actual = sha256_file(_safe_rel(root, rel))
        if actual != expected:
            raise SystemExit(f"input hash mismatch: {rel}: {actual} != {expected}")
    return root, payload


def install_requirements(payload: dict) -> dict:
    req = WORK / "requirements.txt"
    req.parent.mkdir(parents=True, exist_ok=True)
    req.write_text(payload["requirements"], encoding="utf-8")
    cmd = [sys.executable, "-m", "pip", "install", "--no-deps", "--require-hashes", "-r", str(req)]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False, timeout=600)
    log = {
        "command": " ".join(cmd),
        "exit_code": proc.returncode,
        "stdout_tail": proc.stdout[-6000:],
        "stderr_tail": proc.stderr[-6000:],
    }
    if proc.returncode != 0:
        raise SystemExit(f"pinned install failed: {proc.returncode}\n{proc.stderr[-3000:]}")
    return log


def finite(value) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(float(value))


def py_value(value):
    if hasattr(value, "item"):
        try:
            value = value.item()
        except Exception:
            pass
    if isinstance(value, bool):
        return value
    if isinstance(value, int):
        return value
    if isinstance(value, float):
        return value if math.isfinite(value) else None
    if isinstance(value, str):
        return value
    if value is None:
        return None
    return str(value)


def run_audit(payload: dict, inputs: Path) -> dict:
    from meeko import PDBQTMolecule, RDKitMolCreate
    from posebusters import PoseBusters
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")
    buster = PoseBusters(config="mol", max_workers=0)
    records = []
    events = []
    cache = {}
    expected_specs = payload["audit_specs"]
    for spec in expected_specs:
        rel = spec["path"]
        record_id = spec["record_id"]
        base = {
            "record_id": record_id,
            "record_kind": spec["record_kind"],
            "target": spec["target"],
            "seed": spec.get("seed"),
            "mode_index": spec["mode_index"],
            "source_path": rel,
            "source_sha256": payload["input_hashes"][rel],
        }
        try:
            if rel not in cache:
                pdbqt_path = inputs / rel
                pm = PDBQTMolecule.from_file(str(pdbqt_path))
                mols = RDKitMolCreate.from_pdbqt_mol(pm)
                if len(mols) != 1:
                    raise ValueError(f"expected one Meeko molecule, got {len(mols)}")
                cache[rel] = mols[0]
            combined = cache[rel]
            if spec["mode_index"] > combined.GetNumConformers():
                raise ValueError(f"mode {spec['mode_index']} missing from {rel} with {combined.GetNumConformers()} conformers")
            mol = Chem.Mol(combined)
            conf = Chem.Conformer(combined.GetConformer(spec["mode_index"] - 1))
            mol.RemoveAllConformers()
            mol.AddConformer(conf, assignId=True)
            df = buster.bust(mol, full_report=True)
            if len(df) != 1:
                raise ValueError(f"PoseBusters returned {len(df)} rows")
            row = df.iloc[0]
            checks = {}
            nonfinite = []
            for column in df.columns:
                value = row[column]
                converted = py_value(value)
                checks[column] = converted
                if converted is None:
                    nonfinite.append(column)
            checked_zero = {
                "double_bond_maximum_distance_from_plane": int(checks.get("number_double_bonds_checked") or 0) == 0,
                "aromatic_ring_maximum_distance_from_plane": int(checks.get("number_aromatic_rings_checked") or 0) == 0,
                "non-aromatic_ring_maximum_distance_from_plane": int(checks.get("number_non-aromatic_rings_checked") or 0) == 0,
            }
            applicable_nonfinite = [
                name for name in nonfinite if not checked_zero.get(name, False)
            ]
            record = {
                **base,
                "conversion_status": "completed",
                "error": None,
                "meeko_conformers": int(combined.GetNumConformers()),
                "atom_count": int(mol.GetNumAtoms()),
                "heavy_atom_count": int(mol.GetNumHeavyAtoms()),
                "checks": checks,
                "normalized_checks": {
                    "bond_lengths": checks.get("bond_lengths"),
                    "bond_angles": checks.get("bond_angles"),
                    "no_internal_clash": checks.get("internal_steric_clash"),
                    "energy_ratio": checks.get("internal_energy"),
                    "energy_ratio_numeric": checks.get("energy_ratio"),
                },
                "nonfinite_fields": nonfinite,
                "applicable_nonfinite_fields": applicable_nonfinite,
                "finite_results": len(applicable_nonfinite) == 0,
            }
            records.append(record)
            events.append({"event": "audit_record_completed", "record_id": record_id})
        except Exception as exc:
            records.append(
                {
                    **base,
                    "conversion_status": "failed",
                    "error": f"{type(exc).__name__}: {exc}",
                    "checks": {},
                    "normalized_checks": {},
                    "nonfinite_fields": [],
                    "applicable_nonfinite_fields": [],
                    "finite_results": False,
                }
            )
            events.append({"event": "audit_record_failed", "record_id": record_id, "error": f"{type(exc).__name__}: {exc}"})

    record_ids = [record["record_id"] for record in records]
    expected_ids = [spec["record_id"] for spec in expected_specs]
    reference_records = [record for record in records if record["record_kind"] == "reference_ligand"]
    ref_targets = {}
    for record in reference_records:
        checks = record.get("checks", {})
        pass_map = {
            "bond_lengths": checks.get("bond_lengths") is True,
            "bond_angles": checks.get("bond_angles") is True,
            "no_internal_clash": checks.get("internal_steric_clash") is True,
            "energy_ratio": checks.get("internal_energy") is True,
        }
        ref_targets[record["target"]] = {
            "record_id": record["record_id"],
            "conversion_status": record["conversion_status"],
            "checks_passed": pass_map,
            "all_required_checks_passed": all(pass_map.values()),
            "finite_results": bool(record["finite_results"]),
            "nonfinite_fields": record.get("nonfinite_fields", []),
            "applicable_nonfinite_fields": record.get("applicable_nonfinite_fields", []),
            "passed": bool(all(pass_map.values()) and record["finite_results"]),
        }
    summary = {
        "schema": "reversible-iris-color-change/bace-wave27-audit-summary/1",
        "stage": "audit",
        "records_expected": len(expected_ids),
        "records_completed": len(records),
        "docked_mode_records": sum(1 for record in records if record["record_kind"] == "docked_mode"),
        "reference_ligand_records": len(reference_records),
        "conversion_failures": sum(1 for record in records if record["conversion_status"] != "completed"),
        "record_ids_match_expected": record_ids == expected_ids,
        "duplicate_record_ids": sorted({rid for rid in record_ids if record_ids.count(rid) > 1}),
        "missing_record_ids": sorted(set(expected_ids) - set(record_ids)),
        "extra_record_ids": sorted(set(record_ids) - set(expected_ids)),
        "reference_sanity": {"targets": ref_targets, "passed": len(ref_targets) == 2 and all(item["passed"] for item in ref_targets.values())},
        "audit_integrity": {
            "passed": bool(
                record_ids == expected_ids
                and len(records) == len(expected_ids)
                and all(record["conversion_status"] == "completed" for record in records)
            ),
            "all_records_retained": len(records) == len(expected_ids),
            "no_modes_filtered": record_ids == expected_ids,
        },
        "check_pass_counts": {},
        "check_fail_counts": {},
        "docked_mode_failures": [],
    }
    for record in records:
        for name in ("bond_lengths", "bond_angles", "no_internal_clash", "energy_ratio"):
            value = record.get("normalized_checks", {}).get(name)
            if value is True:
                summary["check_pass_counts"][name] = summary["check_pass_counts"].get(name, 0) + 1
            else:
                summary["check_fail_counts"][name] = summary["check_fail_counts"].get(name, 0) + 1
                if record["record_kind"] == "docked_mode":
                    summary["docked_mode_failures"].append({"record_id": record["record_id"], "check": name, "value": value})
    summary["gate_g2_reference_sanity_passed"] = bool(summary["reference_sanity"]["passed"])
    summary["gate_g3_audit_integrity_passed"] = bool(summary["audit_integrity"]["passed"])
    summary["audit_gates_passed"] = bool(summary["gate_g2_reference_sanity_passed"] and summary["gate_g3_audit_integrity_passed"])
    return {"records": records, "summary": summary, "events": events}


def parse_pdbqt_models(path: Path):
    text = path.read_text(encoding="utf-8", errors="replace")
    models = []
    current = None
    for line in text.splitlines():
        if line.startswith("MODEL"):
            if current is not None:
                models.append(current)
            current = {"score": None, "atoms": []}
        elif line.startswith("REMARK VINA RESULT:") and current is not None:
            match = re.search(r"(-?\d+(?:\.\d+)?)\s+(-?\d+(?:\.\d+)?)\s+(-?\d+(?:\.\d+)?)", line)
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
    return models


def run_native(payload: dict, inputs: Path) -> dict:
    from vina import Vina

    events = []
    runs = []
    commands = []
    for run in payload["runs"]:
        target = run["target"]
        seed = int(run["seed"])
        settings = run["settings"]
        receptor = inputs / run["receptor"]
        ligand = inputs / run["ligand"]
        pose_name = f"{target}_seed{seed}_poses.pdbqt"
        pose_path = WORK / "outputs" / pose_name
        pose_path.parent.mkdir(parents=True, exist_ok=True)
        log_path = WORK / "outputs" / f"{target}_seed{seed}.log"
        started = time.time()
        status = "completed"
        error = None
        failure_class = None
        energies = []
        try:
            v = Vina(sf_name="vina", cpu=1, seed=seed, verbosity=0)
            v.set_receptor(str(receptor))
            v.set_ligand_from_file(str(ligand))
            v.compute_vina_maps(center=list(run["center"]), box_size=list(run["box_size"]))
            v.dock(exhaustiveness=int(settings["exhaustiveness"]), n_poses=int(settings["n_poses"]), min_rmsd=float(settings["min_rmsd"]))
            v.write_poses(str(pose_path), n_poses=int(settings["n_poses"]), energy_range=float(settings["energy_range"]))
            try:
                energies = [[round(float(value), 6) for value in row] for row in v.energies(n_poses=int(settings["n_poses"]))]
            except Exception as exc:
                energies = []
                events.append({"event": "energies_unavailable", "target": target, "seed": seed, "error": f"{type(exc).__name__}: {exc}"})
        except Exception as exc:
            status = "failed"
            failure_class = type(exc).__name__
            error = f"{failure_class}: {exc}"
        elapsed = round(time.time() - started, 3)
        models = parse_pdbqt_models(pose_path) if pose_path.is_file() else []
        mode_count = len(models)
        log_path.write_text(
            json.dumps(
                {
                    "target": target,
                    "seed": seed,
                    "status": status,
                    "error": error,
                    "elapsed_seconds": elapsed,
                    "settings": settings,
                    "energies": energies,
                    "mode_count": mode_count,
                    "receptor": run["receptor"],
                    "ligand": run["ligand"],
                    "pose": pose_name,
                },
                indent=2,
                sort_keys=True,
            )
            + "\n",
            encoding="utf-8",
        )
        commands.append(
            {
                "target": target,
                "seed": seed,
                "command": "Vina(sf_name='vina', cpu=1, seed=%d).set_receptor(%s).set_ligand_from_file(%s).compute_vina_maps(center=%s, box_size=%s).dock(exhaustiveness=%d, n_poses=%d, min_rmsd=%s)"
                % (seed, run["receptor"], run["ligand"], run["center"], run["box_size"], int(settings["exhaustiveness"]), int(settings["n_poses"]), settings["min_rmsd"]),
            }
        )
        runs.append(
            {
                "target": target,
                "seed": seed,
                "status": status,
                "error": error,
                "elapsed_seconds": elapsed,
                "settings": settings,
                "pose_file": pose_name,
                "pose_sha256": sha256_file(pose_path) if pose_path.is_file() else None,
                "mode_count": mode_count,
                "energies": energies,
            }
        )
        event_row = {"event": "native_run_completed" if status == "completed" else "native_run_failed", "target": target, "seed": seed, "mode_count": mode_count, "elapsed_seconds": elapsed}
        if status != "completed":
            event_row["error"] = error
            event_row["failure_class"] = failure_class
        events.append(event_row)
    summary = {
        "schema": "reversible-iris-color-change/bace-wave27-native-chunk/1",
        "stage": "native",
        "chunk": payload["chunk"],
        "runs_expected": len(payload["runs"]),
        "runs_completed": sum(1 for run in runs if run["status"] == "completed"),
        "runs_failed": sum(1 for run in runs if run["status"] != "completed"),
        "total_modes": sum(run["mode_count"] for run in runs),
        "runs": runs,
        "settings": payload["settings"],
        "input_hashes": payload["input_hashes"],
    }
    return {"summary": summary, "events": events, "commands": commands}


def write_zip(stage: str, payload: dict, result: dict, extra: dict, stage_status: str = "completed") -> Path:
    WORK.mkdir(parents=True, exist_ok=True)
    out = WORK / f"wave27_{stage}.zip"
    with zipfile.ZipFile(out, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("state.json", json_bytes({"stage": stage, "status": stage_status, "chunk": payload.get("chunk"), "input_hashes": payload["input_hashes"], "settings": payload.get("settings"), "install": result.get("install")}))
        zf.writestr("events.json", json_bytes(result.get("events", [])))
        zf.writestr("environment.json", json_bytes({"python": sys.version, "platform": platform.platform(), "packages": extra.get("packages", {})}))
        if stage == "audit":
            zf.writestr("audit_records.json", json_bytes(result["records"]))
            zf.writestr("audit_summary.json", json_bytes(result["summary"]))
            buf = io.StringIO()
            fieldnames = ["record_id", "record_kind", "target", "seed", "mode_index", "source_path", "source_sha256", "conversion_status", "error"]
            names = ["bond_lengths", "bond_angles", "no_internal_clash", "energy_ratio", "energy_ratio_numeric"]
            fieldnames.extend(names)
            writer = csv.DictWriter(buf, fieldnames=fieldnames)
            writer.writeheader()
            for record in result["records"]:
                row = {name: record.get(name) for name in fieldnames[:9]}
                normalized = record.get("normalized_checks", {})
                for name in names:
                    row[name] = normalized.get(name)
                writer.writerow(row)
            zf.writestr("audit_records.csv", buf.getvalue())
        else:
            zf.writestr("native_summary.json", json_bytes(result["summary"]))
            zf.writestr("commands.json", json_bytes(result["commands"]))
            for run in result["summary"]["runs"]:
                if run["pose_file"] and (WORK / "outputs" / run["pose_file"]).is_file():
                    zf.write(WORK / "outputs" / run["pose_file"], f"poses/{run['pose_file']}")
                log_name = f"{run['target']}_seed{run['seed']}.log"
                if (WORK / "outputs" / log_name).is_file():
                    zf.write(WORK / "outputs" / log_name, f"logs/{log_name}")
    return out


def ensure_python312_venv() -> Path:
    base = Path(os.environ.get("WAVE27_VENV_DIR") or tempfile.mkdtemp(prefix="wave27-stage-venv-"))
    base.mkdir(parents=True, exist_ok=True)
    os.chmod(base, 0o700)
    venv = base / "venv"
    py = venv / "bin" / "python"
    if py.is_file():
        return py
    apt_env = {**os.environ, "DEBIAN_FRONTEND": "noninteractive"}
    apt = subprocess.run(["apt-get", "install", "-y", "python3.12-venv"], env=apt_env, capture_output=True, text=True, check=False, timeout=300)
    if apt.returncode != 0:
        subprocess.run(["apt-get", "update", "-qq"], env=apt_env, capture_output=True, text=True, check=False, timeout=180)
        subprocess.run(["apt-get", "install", "-y", "python3.12-venv"], env=apt_env, capture_output=True, text=True, check=False, timeout=300)
    proc = subprocess.run(["/usr/bin/python3.12", "-m", "venv", str(venv)], capture_output=True, text=True, check=False, timeout=300)
    if proc.returncode != 0 or not py.is_file():
        raise SystemExit(f"python3.12 venv creation failed: {proc.stderr[-2000:]}")
    return py


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.parse_args(argv)
    if os.environ.get("WAVE27_STAGE_VENV") != "1":
        py = ensure_python312_venv()
        script = Path(__file__).resolve()
        proc = subprocess.run([str(py), str(script)], env={**os.environ, "WAVE27_STAGE_VENV": "1"}, check=False, timeout=1650)
        return int(proc.returncode)
    payload = load_payload()
    WORK.mkdir(parents=True, exist_ok=True)
    inputs, payload = materialize(payload)
    install_log = install_requirements(payload)
    result = run_audit(payload, inputs) if payload["stage"] == "audit" else run_native(payload, inputs)
    packages = {}
    for module_name in ("posebusters", "meeko", "rdkit", "numpy", "pandas", "scipy", "yaml", "gemmi", "vina"):
        try:
            module = __import__(module_name)
            packages[module_name] = getattr(module, "__version__", "unknown")
        except Exception as exc:
            packages[module_name] = f"import_error:{type(exc).__name__}"
    result["install"] = install_log
    summary = result["summary"]
    stage_failed = bool(summary.get("runs_failed", 0) > 0) or (
        payload["stage"] == "audit" and summary.get("records_completed") != summary.get("records_expected")
    )
    stage_status = "failed" if stage_failed else "completed"
    out = write_zip(payload["stage"], payload, result, {"packages": packages}, stage_status=stage_status)
    compact = {
        "stage": payload["stage"],
        "status": stage_status,
        "chunk": payload.get("chunk"),
        "zip": str(out),
        "zip_sha256": sha256_file(out),
        "summary": {key: summary[key] for key in summary if key in {"records_completed", "records_expected", "audit_gates_passed", "runs_completed", "runs_failed", "total_modes", "chunk"}},
    }
    print("WAVE27_RESULT " + json.dumps(compact, sort_keys=True))
    return 1 if stage_failed else 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except SystemExit:
        raise
    except Exception:
        traceback.print_exc()
        raise SystemExit(1)
