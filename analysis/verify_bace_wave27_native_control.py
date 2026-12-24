#!/usr/bin/env python3
"""Standalone offline verifier for the additive Wave27 native-control dossier.

The verifier imports neither the Wave27 generator nor the Wave22 runner. It
recomputes input/output hashes, audit record coverage, PoseBusters molecular
checks, native symmetry-aware RMSD and six required contacts, usage deltas,
caps, fail-closed claims and historical pins. Mutation mode tampers with a
temporary copy and must fail closed on every required mutation.
"""
from __future__ import annotations

import argparse
import copy
import csv
import hashlib
import importlib.util
import json
import math
import re
import shutil
import sys
import tempfile
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
POLICY_REL = "analysis/bace_wave27_native_control_policy.json"
DEFAULT_DOSSIER_REL = "analysis/bace-wave27-native-control-run-2026-12-24"
PASS_STATUS = "proxy_control_repaired_under_predeclared_sampling_increase"
FAIL_STATUS = "proxy_control_not_repaired_sampling_only"
AUDIT_FAIL_STATUS = "audit_gate_failed_fail_closed"
NOT_EXECUTED_STATUS = "audit_gates_passed_native_not_executed"
TRUSTED_POLICY_SHA256 = "a2395f6188f09b99f383395196dcaec4bcd33b326e7dc4d81b8cb983471d26c1"
TRUSTED_WAVE22_RECEIPT = "725611cdfb84abab3464f309e59eaa69efb206ac4e75f3bc3dc064c864ef92fc"
TRUSTED_WAVE20_LOCAL_STATE = "460d31fd7fa78143246a38f2c0954364912c1772cf4543217ae2ca488765d75c"
TRUSTED_WAVE26_RECEIPT = "bb72bb525db382b6097bbacbe08a3812bf452b4fe2b89639e06d04b8404976c5"
EXPECTED_POSEBBUSTERS_COLUMNS = [
    "mol_pred_loaded", "sanitization", "inchi_convertible", "all_atoms_connected", "no_radicals",
    "bond_lengths", "bond_angles", "internal_steric_clash", "aromatic_ring_flatness",
    "non-aromatic_ring_non-flatness", "double_bond_flatness", "internal_energy", "mol_true_loaded",
    "mol_cond_loaded", "passes_valence_checks", "passes_kekulization", "no_radicals_before_sanitization",
    "number_bonds", "shortest_bond_relative_length", "longest_bond_relative_length",
    "number_short_outlier_bonds", "number_long_outlier_bonds", "number_angles",
    "most_extreme_relative_angle", "number_outlier_angles", "number_noncov_pairs",
    "shortest_noncovalent_relative_distance", "number_clashes", "number_valid_bonds",
    "number_valid_angles", "number_valid_noncov_pairs", "number_aromatic_rings_checked",
    "number_aromatic_rings_pass", "aromatic_ring_maximum_distance_from_plane",
    "number_non-aromatic_rings_checked", "number_non-aromatic_rings_pass",
    "non-aromatic_ring_maximum_distance_from_plane", "number_double_bonds_checked",
    "number_double_bonds_pass", "double_bond_maximum_distance_from_plane", "num_h_added",
    "mol_pred_energy", "ensemble_avg_energy", "energy_ratio",
]
HEX64 = re.compile(r"^[0-9a-f]{64}$")
SEEDS = (20261215, 20261216, 20261217, 20261218)
TARGETS = ("7D2V", "7D5B")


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


def parse_models(path: Path) -> list[dict[str, Any]]:
    text = Path(path).read_text(encoding="utf-8", errors="replace")
    lines = text.splitlines()
    index_map: dict[int, int] = {}
    for line in lines:
        if line.startswith("REMARK INDEX MAP"):
            values = [int(token) for token in line.split()[3:]]
            for input_idx, pdbqt_idx in zip(values[0::2], values[1::2]):
                index_map[pdbqt_idx] = input_idx
    models = []
    current = None
    for line in lines:
        if line.startswith("MODEL"):
            if current is not None:
                models.append(current)
            current = {"score": None, "atoms": []}
        elif line.startswith("REMARK VINA RESULT:") and current is not None:
            match = re.search(r"(-?\d+(?:\.\d+)?)", line.split("RESULT:", 1)[1])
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
    for model in models:
        model["index_map"] = dict(index_map)
    return models


def pose_coords(model, heavy_count):
    coords = {}
    for atom in model["atoms"]:
        input_idx = model["index_map"].get(atom["serial"], atom["serial"])
        if input_idx <= heavy_count:
            if input_idx - 1 in coords:
                raise ValueError("duplicate heavy atom mapping")
            coords[input_idx - 1] = (atom["x"], atom["y"], atom["z"])
    if len(coords) != heavy_count:
        raise ValueError(f"heavy count mismatch {len(coords)} != {heavy_count}")
    return coords


def reference_geometry(policy, repo_root: Path, pid: str):
    from rdkit import Chem

    target = policy["native_control"]["targets"][pid]
    sdf = repo_root / target["reference_sdf"]
    meta = strict_json_load(repo_root / target["reference_json"])
    mol = Chem.SDMolSupplier(str(sdf), removeHs=False)[0]
    if mol is None:
        raise ValueError(f"cannot read {sdf}")
    conf = mol.GetConformer()
    coords = [(conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z) for i in range(mol.GetNumAtoms())]
    names = {}
    for index, point in enumerate(coords):
        matches = [item["atom"] for item in meta["atoms"] if math.dist(point, item["xyz"]) < 1e-4]
        if len(matches) != 1:
            raise ValueError(f"reference atom mapping failed: {pid}:{index}")
        names[index] = matches[0]
    return {
        "coords": coords,
        "atom_name_to_index": {name: index for index, name in names.items()},
        "automorphisms": [tuple(match) for match in mol.GetSubstructMatches(mol, uniquify=False, useChirality=True)],
        "heavy_atom_count": mol.GetNumAtoms(),
    }


def receptor_coords(path: Path):
    coords = {}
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


def rmsd(pid, model, ref):
    coords = pose_coords(model, ref["heavy_atom_count"])
    best = float("inf")
    for perm in ref["automorphisms"]:
        total = 0.0
        for index, point in enumerate(ref["coords"]):
            other = coords[perm[index]]
            total += (point[0] - other[0]) ** 2 + (point[1] - other[1]) ** 2 + (point[2] - other[2]) ** 2
        best = min(best, math.sqrt(total / len(ref["coords"])))
    return best


def contacts(pid, model, ref, rec, contact_report, policy):
    coords = pose_coords(model, ref["heavy_atom_count"])
    altloc = policy["native_control"]["targets"][pid]["altloc_key"]
    native = contact_report["native_contact_sets"][altloc]
    required = contact_report["required_catalytic_contacts"]
    best_required = -1
    best_native = -1
    for perm in ref["automorphisms"]:
        count = 0
        for contact in required:
            atom = contact["receptor"]
            key = (int(atom["resseq"]), atom["resname"], atom["atom"])
            if key not in rec:
                raise ValueError(f"required atom missing: {atom}")
            index = perm[ref["atom_name_to_index"][contact["ligand_atom"]]]
            count += int(math.dist(rec[key], coords[index]) <= float(contact["recovery_cutoff_angstrom"]) + 1e-9)
        best_required = max(best_required, count)
        native_count = 0
        for contact in native:
            atom = contact["receptor"]
            key = (int(atom["resseq"]), atom["resname"], atom["atom"])
            if key not in rec:
                continue
            index = perm[ref["atom_name_to_index"][contact["ligand_atom"]]]
            native_count += int(math.dist(rec[key], coords[index]) <= 4.5 + 1e-9)
        best_native = max(best_native, native_count)
    return best_required, best_native


def audit_specs(policy):
    specs = []
    for item in policy["audit"]["docked_pose_files"]:
        for mode in range(1, int(item["mode_count"]) + 1):
            specs.append(("docked_mode", item["target"], int(item["seed"]), mode, f"poses/{Path(item['path']).name}", item["sha256"]))
    for item in policy["audit"]["reference_ligand_records"]:
        specs.append(("reference_ligand", item["target"], None, int(item["source_mode_index"]), f"reference/{Path(item['path']).name}", item["sha256"]))
    return specs


def expected_record_id(kind, target, seed, mode):
    if kind == "reference_ligand":
        return f"reference:{target}:{mode:03d}"
    return f"docked:{target}:{seed}:{mode:03d}"


def recompute_audit_record(repo_root: Path, spec, policy, buster, cache):
    from meeko import PDBQTMolecule, RDKitMolCreate
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")
    kind, target, seed, mode, rel, expected_sha = spec
    source = None
    if rel.startswith("poses/"):
        for item in policy["audit"]["docked_pose_files"]:
            if Path(item["path"]).name == Path(rel).name:
                source = repo_root / item["path"]
                break
    else:
        for item in policy["audit"]["reference_ligand_records"]:
            if Path(item["path"]).name == Path(rel).name:
                source = repo_root / item["path"]
                break
    if source is None or not source.is_file():
        raise ValueError(f"audit source missing: {rel}")
    if sha256_file(source) != expected_sha:
        raise ValueError(f"audit source hash mismatch: {rel}")
    if rel not in cache:
        pm = PDBQTMolecule.from_file(str(source))
        mols = RDKitMolCreate.from_pdbqt_mol(pm)
        if len(mols) != 1:
            raise ValueError(f"Meeko molecule count {len(mols)} for {rel}")
        cache[rel] = mols[0]
    combined = cache[rel]
    mol = Chem.Mol(combined)
    conf = Chem.Conformer(combined.GetConformer(mode - 1))
    mol.RemoveAllConformers()
    mol.AddConformer(conf, assignId=True)
    df = buster.bust(mol, full_report=True)
    if len(df) != 1:
        raise ValueError("PoseBusters row count")
    row = df.iloc[0]
    checks = {}
    for column in df.columns:
        value = row[column]
        if hasattr(value, "item"):
            value = value.item()
        if isinstance(value, float) and not math.isfinite(value):
            value = None
        elif not isinstance(value, (bool, int, float, str, type(None))):
            value = str(value)
        checks[column] = value
    return checks


def verify_dossier(repo_root: Path, dossier: Path, receipt_sha256: str, recompute_audit: bool = True) -> dict[str, Any]:
    repo_root, dossier = Path(repo_root).resolve(), Path(dossier).resolve()
    errors: list[str] = []
    warnings: list[str] = []
    policy_path = repo_root / POLICY_REL
    if not policy_path.is_file():
        return {"ok": False, "errors": ["policy missing"], "status": None}
    policy_sha = sha256_file(policy_path)
    if policy_sha != TRUSTED_POLICY_SHA256:
        errors.append(f"policy SHA-256 mismatch: {policy_sha} != {TRUSTED_POLICY_SHA256}")
    policy = strict_json_load(policy_path)
    if sha256_file(dossier / "policy.json") != policy_sha:
        errors.append("dossier policy copy is not byte-identical to the repository policy")
    for name, item in sorted(policy["inputs"].items()):
        path = repo_root / item["path"]
        if not path.is_file() or sha256_file(path) != item["sha256"]:
            errors.append(f"input hash mismatch: {name}: {item['path']}")
    receipt_path = dossier / "receipt.json"
    if not receipt_path.is_file():
        return {"ok": False, "errors": ["receipt missing"], "status": None}
    actual_receipt_sha = sha256_file(receipt_path)
    if receipt_sha256 and actual_receipt_sha != receipt_sha256:
        errors.append(f"receipt SHA-256 mismatch: {actual_receipt_sha} != {receipt_sha256}")
    receipt = strict_json_load(receipt_path)
    if receipt.get("policy_sha256") != policy_sha:
        errors.append("receipt policy hash mismatch")
    status = receipt.get("status")
    # Output inventory.
    outputs = receipt.get("outputs", {})
    for rel, item in sorted(outputs.items()):
        path = dossier / rel
        if not path.is_file():
            errors.append(f"output missing: {rel}")
        elif sha256_file(path) != item.get("sha256") or path.stat().st_size != item.get("bytes"):
            errors.append(f"output hash/bytes mismatch: {rel}")
    manifest = strict_json_load(dossier / "run_manifest.json")
    actual_manifest = {
        str(path.relative_to(dossier)): {"sha256": sha256_file(path), "bytes": path.stat().st_size}
        for path in sorted(dossier.rglob("*"))
        if path.is_file() and path.name not in {"receipt.json", "run_manifest.json"}
    }
    if manifest.get("files") != actual_manifest:
        errors.append("run manifest does not match dossier file inventory")
    if manifest.get("status") != status:
        errors.append("run manifest status mismatch")
    # Claims.
    claims = receipt.get("claims", {})
    for key in ("native_gate_cleared", "candidate_promotion_allowed", "clinical_claim", "human_use_claim", "animal_ready", "affinity_or_selectivity_claim", "iris_efficacy_or_safety_claim", "vina_score_is_measured_affinity", "candidate_docking_performed", "receptor_construction_performed", "generated_coordinates", "sidechain_invention"):
        if claims.get(key) is not False:
            errors.append(f"claim must be false: {key}")
    if claims.get("wave22_candidate_results_are_diagnostic") is not True:
        errors.append("Wave22 candidate results must remain diagnostic")
    # Audit.
    audit_dir = dossier / "audit"
    audit_records = []
    audit_summary = None
    if audit_dir.is_dir():
        audit_records = strict_json_load(audit_dir / "audit_records.json")
        audit_summary = strict_json_load(audit_dir / "audit_summary.json")
        specs = audit_specs(policy)
        expected_ids = [expected_record_id(*spec[:4]) for spec in specs]
        records = audit_records
        if len(records) != 321:
            errors.append(f"audit record count {len(records)} != 321")
        if [record.get("record_id") for record in records] != expected_ids:
            errors.append("audit record IDs do not match the expected ordered 321 records")
        if len({record.get("record_id") for record in records}) != len(records):
            errors.append("duplicate audit record IDs")
        csv_path = audit_dir / "audit_records.csv"
        if not csv_path.is_file():
            errors.append("audit CSV missing")
        else:
            with csv_path.open(newline="", encoding="utf-8") as handle:
                rows = list(csv.DictReader(handle))
            if len(rows) != 321:
                errors.append(f"audit CSV row count {len(rows)} != 321")
            if [row.get("record_id") for row in rows] != expected_ids:
                errors.append("audit CSV IDs do not match expected order")
            for row, record in zip(rows, records):
                normalized = record.get("normalized_checks", {})
                for name in ("bond_lengths", "bond_angles", "no_internal_clash", "energy_ratio"):
                    if row.get(name) != str(normalized.get(name)):
                        errors.append(f"audit CSV check mismatch: {record.get('record_id')}:{name}")
        if audit_summary is not None:
            counts = {"bond_lengths": 0, "bond_angles": 0, "no_internal_clash": 0, "energy_ratio": 0}
            fails = {"bond_lengths": 0, "bond_angles": 0, "no_internal_clash": 0, "energy_ratio": 0}
            for record in records:
                if record.get("conversion_status") != "completed":
                    errors.append(f"audit conversion not completed: {record.get('record_id')}")
                normalized = record.get("normalized_checks", {})
                for name in counts:
                    if normalized.get(name) is True:
                        counts[name] += 1
                    else:
                        fails[name] += 1
                if set(record.get("checks", {})) != set(EXPECTED_POSEBBUSTERS_COLUMNS):
                    errors.append(f"audit check column set mismatch: {record.get('record_id')}")
            if audit_summary.get("check_pass_counts") != {key: value for key, value in counts.items() if value}:
                errors.append("audit check pass counts do not match records")
            if audit_summary.get("check_fail_counts") != {key: value for key, value in fails.items() if value}:
                errors.append("audit check fail counts do not match records")
            refs = [record for record in records if record.get("record_kind") == "reference_ligand"]
            ref_targets = {}
            for record in refs:
                checks = record.get("normalized_checks", {})
                passed = {
                    "bond_lengths": checks.get("bond_lengths") is True,
                    "bond_angles": checks.get("bond_angles") is True,
                    "no_internal_clash": checks.get("no_internal_clash") is True,
                    "energy_ratio": checks.get("energy_ratio") is True,
                }
                ref_targets[record["target"]] = {
                    "record_id": record["record_id"],
                    "conversion_status": record["conversion_status"],
                    "checks_passed": passed,
                    "all_required_checks_passed": all(passed.values()),
                    "finite_results": bool(record.get("finite_results")),
                    "nonfinite_fields": record.get("nonfinite_fields", []),
                    "applicable_nonfinite_fields": record.get("applicable_nonfinite_fields", []),
                    "passed": bool(all(passed.values()) and record.get("finite_results")),
                }
            expected_ref = {
                "targets": ref_targets,
                "passed": len(ref_targets) == 2 and all(item["passed"] for item in ref_targets.values()),
            }
            if audit_summary.get("reference_sanity") != expected_ref:
                errors.append("audit reference sanity does not match records")
            g2 = bool(expected_ref["passed"])
            g3 = bool(
                len(records) == 321
                and [record.get("record_id") for record in records] == expected_ids
                and all(record.get("conversion_status") == "completed" for record in records)
            )
            if audit_summary.get("gate_g2_reference_sanity_passed") is not g2:
                errors.append("audit G2 flag mismatch")
            if audit_summary.get("gate_g3_audit_integrity_passed") is not g3:
                errors.append("audit G3 flag mismatch")
            if audit_summary.get("audit_gates_passed") is not (g2 and g3):
                errors.append("audit gates flag mismatch")
            receipt_audit = receipt.get("audit", {})
            for key, value in {
                "records_completed": audit_summary.get("records_completed"),
                "records_expected": audit_summary.get("records_expected"),
                "docked_mode_records": audit_summary.get("docked_mode_records"),
                "reference_ligand_records": audit_summary.get("reference_ligand_records"),
                "conversion_failures": audit_summary.get("conversion_failures"),
                "gate_g2_reference_sanity_passed": audit_summary.get("gate_g2_reference_sanity_passed"),
                "gate_g3_audit_integrity_passed": audit_summary.get("gate_g3_audit_integrity_passed"),
                "audit_gates_passed": audit_summary.get("audit_gates_passed"),
            }.items():
                if receipt_audit.get(key) != value:
                    errors.append(f"receipt audit field mismatch: {key}")
        if recompute_audit:
            try:
                from posebusters import PoseBusters
            except Exception as exc:
                errors.append(f"PoseBusters unavailable for independent audit recomputation: {type(exc).__name__}: {exc}")
            else:
                buster = PoseBusters(config="mol", max_workers=0)
                cache = {}
                for spec, record in zip(specs, records):
                    try:
                        checks = recompute_audit_record(repo_root, spec, policy, buster, cache)
                    except Exception as exc:
                        errors.append(f"audit recomputation failed: {record.get('record_id')}: {type(exc).__name__}: {exc}")
                        continue
                    if set(checks) != set(EXPECTED_POSEBBUSTERS_COLUMNS):
                        errors.append(f"recomputed check columns mismatch: {record.get('record_id')}")
                    for name in ("bond_lengths", "bond_angles", "internal_steric_clash", "internal_energy"):
                        if checks.get(name) != record.get("checks", {}).get(name):
                            errors.append(f"recomputed boolean mismatch: {record.get('record_id')}:{name}")
                    recorded = record.get("checks", {}).get("energy_ratio")
                    recomputed = checks.get("energy_ratio")
                    if recorded is None or recomputed is None:
                        if recorded != recomputed:
                            errors.append(f"recomputed energy ratio null mismatch: {record.get('record_id')}")
                    elif abs(float(recorded) - float(recomputed)) > 1e-5 * max(1.0, abs(float(recomputed))):
                        errors.append(f"recomputed energy ratio mismatch: {record.get('record_id')}")
    elif status not in {"not_executed_preflight_only"}:
        errors.append("audit directory missing")
    # Native control.
    native = receipt.get("native_control", {})
    native_metrics = None
    if native.get("executed"):
        metrics_path = dossier / "native_control" / "native_metrics.json"
        if not metrics_path.is_file():
            errors.append("native metrics missing")
        else:
            native_metrics = strict_json_load(metrics_path)
            runs = native_metrics.get("runs", [])
            if len(runs) != 8:
                errors.append(f"native run count {len(runs)} != 8")
            expected = {(pid, seed) for pid in TARGETS for seed in SEEDS}
            actual = {(run.get("target"), run.get("seed")) for run in runs}
            if actual != expected:
                errors.append("native target/seed set mismatch")
            all_pass = True
            for run in runs:
                pid, seed = run["target"], int(run["seed"])
                names = list((dossier / "native_control").glob(f"*/poses/{run['pose_file']}"))
                if len(names) != 1:
                    errors.append(f"native pose file count {len(names)} for {pid}:{seed}")
                    all_pass = False
                    continue
                chunk_dir = names[0].parent.parent
                if not (chunk_dir / "state.json").is_file() or not (chunk_dir / "events.json").is_file():
                    errors.append(f"native chunk state/events missing for {pid}:{seed}")
                log_name = f"{pid}_seed{seed}.log"
                if not (chunk_dir / "logs" / log_name).is_file():
                    errors.append(f"native log missing for {pid}:{seed}")
                models = parse_models(names[0])
                if not (1 <= len(models) <= 80):
                    errors.append(f"native retained mode count {len(models)} outside 1..80 for {pid}:{seed}")
                    all_pass = False
                if run.get("mode_count") != len(models):
                    errors.append(f"recorded native mode count mismatch for {pid}:{seed}")
                if run.get("requested_n_poses") != 80:
                    errors.append(f"native requested n_poses mismatch for {pid}:{seed}")
                if run.get("all_modes_retained") is not True:
                    errors.append(f"native all-modes-retained flag false for {pid}:{seed}")
                chunk_summary = strict_json_load(chunk_dir / "native_summary.json")
                remote_run = next((item for item in chunk_summary.get("runs", []) if item.get("target") == pid and int(item.get("seed")) == seed), None)
                if remote_run is None or remote_run.get("mode_count") != len(models):
                    errors.append(f"remote native summary mode count mismatch for {pid}:{seed}")
                ref = reference_geometry(policy, repo_root, pid)
                rec = receptor_coords(repo_root / policy["native_control"]["targets"][pid]["receptor"])
                contact_report = strict_json_load(repo_root / policy["native_control"]["targets"][pid]["contact_report"])
                passing = []
                for index, model in enumerate(models, start=1):
                    r = rmsd(pid, model, ref)
                    required, native_recovered = contacts(pid, model, ref, rec, contact_report, policy)
                    ok = r <= 2.0 + 1e-9 and required == 6
                    if ok:
                        passing.append(index)
                    recorded_mode = run["modes"][index - 1] if index - 1 < len(run.get("modes", [])) else None
                    if recorded_mode is None:
                        errors.append(f"recorded mode missing {pid}:{seed}:{index}")
                    else:
                        if abs(float(recorded_mode["rmsd_heavy_symmetry_aware_angstrom"]) - round(r, 4)) > 1e-6:
                            errors.append(f"recorded RMSD mismatch {pid}:{seed}:{index}")
                        if recorded_mode.get("required_contacts_recovered") != required:
                            errors.append(f"recorded contact count mismatch {pid}:{seed}:{index}")
                        if recorded_mode.get("passes_wave27_acceptance") is not ok:
                            errors.append(f"recorded acceptance mismatch {pid}:{seed}:{index}")
                if run.get("passing_mode_indices") != passing:
                    errors.append(f"recorded passing modes mismatch {pid}:{seed}")
                if run.get("seed_passed") is not bool(passing):
                    errors.append(f"recorded seed pass mismatch {pid}:{seed}")
                all_pass = all_pass and bool(passing) and 1 <= len(models) <= 80 and run.get("all_modes_retained") is True and run.get("status") == "completed"
            if native_metrics.get("all_eight_runs_passed") is not all_pass:
                errors.append("native aggregate pass flag mismatch")
            if receipt.get("native_control", {}).get("all_eight_runs_passed") is not all_pass:
                errors.append("receipt native pass flag mismatch")
            receipt_native = receipt.get("native_control", {})
            if receipt_native.get("runs_completed") != len(runs):
                errors.append("receipt native runs_completed mismatch")
            if receipt_native.get("runs_passed") != sum(1 for run in runs if run.get("seed_passed")):
                errors.append("receipt native runs_passed mismatch")
            if status == PASS_STATUS and not all_pass:
                errors.append("pass status claimed but native acceptance failed")
            if status == FAIL_STATUS and all_pass:
                errors.append("fail status claimed but recomputed native acceptance passed")
    else:
        if status == PASS_STATUS:
            errors.append("pass status without executed native control")
        if any((dossier / "native_control").glob("chunk*")):
            errors.append("native chunk present while receipt says not executed")
    # Usage.
    usage_path = dossier / "usage" / "usage_records.json"
    if not usage_path.is_file():
        errors.append("usage records missing")
    else:
        usage = strict_json_load(usage_path)
        caps = policy["authorization"]["caps_compute_units"]
        total = 0.0
        for record in usage.get("records", []):
            before = record.get("before", {}).get("balance_compute_units")
            after = record.get("after", {}).get("balance_compute_units")
            if not isinstance(before, (int, float)) or not isinstance(after, (int, float)):
                errors.append(f"usage unreadable: {record.get('stage')}")
                continue
            delta = round(float(before) - float(after), 6)
            if record.get("delta_compute_units") != delta:
                errors.append(f"usage delta mismatch: {record.get('stage')}")
            if delta < 0:
                errors.append(f"negative usage delta: {record.get('stage')}")
            total += delta
            cap = caps.get(record.get("stage"))
            if cap is not None and delta > cap + 1e-9:
                errors.append(f"usage cap exceeded: {record.get('stage')}")
            if int(record.get("before", {}).get("active_assignments", 0)) != 0 or int(record.get("after", {}).get("active_assignments", 0)) != 0:
                errors.append(f"active assignments nonzero: {record.get('stage')}")
        total = round(total, 6)
        if usage.get("total_delta_compute_units") != total:
            errors.append("usage total mismatch")
        if total > caps["total"] + 1e-9:
            errors.append("usage total cap exceeded")
        if total > caps["operational_stop_at_cumulative"] + 1e-9:
            errors.append("usage operational stop exceeded")
        if receipt.get("usage", {}).get("total_delta_compute_units") != total:
            errors.append("receipt usage total mismatch")
        records = usage.get("records", [])
        final_active = int(records[-1]["after"].get("active_assignments", 0)) if records else 1
        if final_active != 0:
            errors.append("final active assignment not zero")
    # Selectors.
    selectors_path = dossier / "selectors" / "wave27_selectors.json"
    if not selectors_path.is_file():
        errors.append("selectors missing")
    else:
        doc = strict_json_load(selectors_path)
        if doc.get("source_sha256") != TRUSTED_WAVE20_LOCAL_STATE or sha256_file(repo_root / policy["selectors"]["source"]) != TRUSTED_WAVE20_LOCAL_STATE:
            errors.append("selector source hash mismatch")
        if [item.get("id") for item in doc.get("combinations", [])] != ["AA", "AB", "BA", "BB"]:
            errors.append("selector combinations mismatch")
        if len(doc.get("records", [])) != 4:
            errors.append("selector record count != 4")
        for key in ("declarative_only",):
            if doc.get(key) is not True:
                errors.append(f"selector flag must be true: {key}")
        for key in ("generated_coordinates", "sidechain_invention", "candidate_2_pow_15_generation", "other_altlocs_used", "receptor_construction", "docking", "full_candidate_claim"):
            if doc.get(key) is not False:
                errors.append(f"selector flag must be false: {key}")
    # Historical preservation.
    if sha256_file(repo_root / "analysis/bace-compound-triage-run-2026-12-22/receipt.json") != TRUSTED_WAVE22_RECEIPT:
        errors.append("Wave22 receipt changed")
    if sha256_file(repo_root / "analysis/bace2-experimental-state-geometry-run-2026-12-21/local_state_geometry.json") != TRUSTED_WAVE20_LOCAL_STATE:
        errors.append("Wave20 local state geometry changed")
    if sha256_file(repo_root / "analysis/program-cost-planning-run-2026-12-24/receipt.json") != TRUSTED_WAVE26_RECEIPT:
        errors.append("Wave26 receipt changed")
    historical = receipt.get("historical_preservation", {})
    if historical.get("wave22_receipt_sha256") != TRUSTED_WAVE22_RECEIPT:
        errors.append("receipt historical Wave22 pin mismatch")
    if historical.get("wave20_local_state_geometry_sha256") != TRUSTED_WAVE20_LOCAL_STATE:
        errors.append("receipt historical Wave20 pin mismatch")
    # Status derivation.
    audit_gates = bool(audit_summary and audit_summary.get("audit_gates_passed"))
    native_executed = bool(native_metrics is not None)
    native_pass = bool(native_metrics and native_metrics.get("all_eight_runs_passed"))
    if not audit_dir.is_dir():
        expected_status = None
    elif not audit_gates:
        expected_status = AUDIT_FAIL_STATUS
    elif not native_executed:
        expected_status = NOT_EXECUTED_STATUS
    elif native_pass:
        expected_status = PASS_STATUS
    else:
        expected_status = FAIL_STATUS
    if expected_status is not None and status != expected_status:
        errors.append(f"status mismatch: {status} != {expected_status}")
    if status == AUDIT_FAIL_STATUS and native_executed:
        errors.append("native control executed after failed audit gate")
    return {
        "ok": len(errors) == 0,
        "schema": "reversible-iris-color-change/bace-wave27-verification/1",
        "status": status,
        "receipt_sha256": actual_receipt_sha,
        "policy_sha256": policy_sha,
        "audit_records": len(audit_records),
        "native_runs": len(native_metrics.get("runs", [])) if native_metrics else 0,
        "errors": errors,
        "warnings": warnings,
    }


def run_mutation_tests(repo_root: Path, dossier: Path, receipt_sha256: str) -> dict[str, Any]:
    baseline = verify_dossier(repo_root, dossier, receipt_sha256, recompute_audit=False)
    results = []
    with tempfile.TemporaryDirectory(prefix="wave27-mutations-") as temporary:
        temp = Path(temporary)
        base_copy = temp / "dossier"
        shutil.copytree(dossier, base_copy)

        def check(name, mutate, expected):
            work = temp / name
            if work.exists():
                shutil.rmtree(work)
            shutil.copytree(base_copy, work)
            mutate(work)
            result = verify_dossier(repo_root, work, receipt_sha256, recompute_audit=False)
            passed = (not result["ok"]) and any(expected in error for error in result["errors"])
            results.append({"mutation": name, "caught": passed, "errors": result["errors"][:5]})

        def edit_json(path, fn):
            data = strict_json_load(path)
            fn(data)
            path.write_bytes(json_bytes(data))

        check("policy_copy", lambda d: (d / "policy.json").write_bytes((d / "policy.json").read_bytes() + b" "), "policy")
        check("drop_audit_record", lambda d: edit_json(d / "audit/audit_records.json", lambda x: x.pop()), "audit record count")
        check("flip_audit_check", lambda d: edit_json(d / "audit/audit_records.json", lambda x: x[0]["normalized_checks"].__setitem__("bond_lengths", False)), "audit check pass counts")
        check("claim_native_gate", lambda d: edit_json(d / "receipt.json", lambda x: x["claims"].__setitem__("native_gate_cleared", True)), "claim must be false")
        check("status_flip", lambda d: edit_json(d / "receipt.json", lambda x: x.__setitem__("status", PASS_STATUS)), "status mismatch")
        check("usage_cap", lambda d: edit_json(d / "usage/usage_records.json", lambda x: x["records"][0]["after"].__setitem__("balance_compute_units", -100.0)), "usage")
        check("selector_flag", lambda d: edit_json(d / "selectors/wave27_selectors.json", lambda x: x.__setitem__("generated_coordinates", True)), "selector flag")
        check("output_tamper", lambda d: (d / "report.md").write_bytes((d / "report.md").read_bytes() + b"\n"), "output hash")
        check("historical_pin", lambda d: edit_json(d / "receipt.json", lambda x: x["historical_preservation"].__setitem__("wave22_receipt_sha256", "0" * 64)), "historical")
        check("selector_source", lambda d: edit_json(d / "selectors/wave27_selectors.json", lambda x: x.__setitem__("source_sha256", "0" * 64)), "selector source hash")
    return {"ok": baseline["ok"] and all(item["caught"] for item in results), "baseline": baseline, "mutations": results}


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=REPO_ROOT)
    parser.add_argument("--dossier", type=Path, default=REPO_ROOT / DEFAULT_DOSSIER_REL)
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--receipt-sha256", required=False)
    parser.add_argument("--mutation-tests", action="store_true")
    parser.add_argument("--skip-audit-recompute", action="store_true")
    parser.add_argument("--json", action="store_true", dest="as_json")
    args = parser.parse_args(argv)
    receipt = args.dossier / "receipt.json"
    receipt_sha = args.receipt_sha256
    if args.receipt_sha256 is None:
        if args.mutation_tests or args.skip_audit_recompute:
            receipt_sha = sha256_file(receipt) if receipt.is_file() else None
        else:
            print("production verification requires --receipt-sha256", file=sys.stderr)
            return 2
    if args.mutation_tests:
        result = run_mutation_tests(args.repo_root, args.dossier, receipt_sha)
    else:
        result = verify_dossier(args.repo_root, args.dossier, receipt_sha, recompute_audit=not args.skip_audit_recompute)
    if args.as_json:
        print(json.dumps(result, indent=2, sort_keys=True))
    else:
        print(("VERIFIED" if result["ok"] else "FAILED") + f": status={result.get('status')} receipt={result.get('receipt_sha256')}")
        for error in result.get("errors", []):
            print(f"ERROR: {error}", file=sys.stderr)
    return 0 if result["ok"] else 1


if __name__ == "__main__":
    import sys

    raise SystemExit(main())
