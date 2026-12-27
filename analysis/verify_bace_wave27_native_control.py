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
import zipfile
from pathlib import Path

_ANALYSIS_DIR = Path(__file__).resolve().parent
if str(_ANALYSIS_DIR) not in sys.path:
    sys.path.insert(0, str(_ANALYSIS_DIR))
from wave_common import inspect_zip_bounded, offline_guard, safe_relative_path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
POLICY_REL = "analysis/bace_wave27_native_control_policy.json"
DEFAULT_DOSSIER_REL = "analysis/bace-wave27-native-control-run-2026-12-24"
PASS_STATUS = "proxy_control_repaired_under_predeclared_sampling_increase"
FAIL_STATUS = "proxy_control_not_repaired_sampling_only"
AUDIT_FAIL_STATUS = "audit_gate_failed_fail_closed"
NOT_EXECUTED_STATUS = "audit_gates_passed_native_not_executed"
TRUSTED_POLICY_SHA256 = "4d9b6104889505c4f242db7fcad67be24e873ef34203fddea98833651304aa9b"
TRUSTED_WAVE22_RECEIPT = "76112b754406bdb7ab30c5b586919efec221f451d7b0d26b385d5a3c453bca38"
TRUSTED_WAVE20_LOCAL_STATE = "460d31fd7fa78143246a38f2c0954364912c1772cf4543217ae2ca488765d75c"
TRUSTED_WAVE26_RECEIPT = "c5497fa8e67009b1ed9719c06d3f3f15a23b7525274fce7fceb59f1345be3710"
TRUSTED_ORIGINAL_STAGE_SHA256 = "074272adcbb18f85447d2ad5087c2e210e120c8a0a99f7dfe8806bec3482fbb6"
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



def values_equal(recorded, recomputed) -> bool:
    if recorded is None or recomputed is None:
        return recorded is None and recomputed is None
    if isinstance(recorded, bool) or isinstance(recomputed, bool):
        return isinstance(recorded, bool) and isinstance(recomputed, bool) and recorded == recomputed
    if isinstance(recorded, (int, float)) and isinstance(recomputed, (int, float)):
        return abs(float(recorded) - float(recomputed)) <= 1e-5 * max(1.0, abs(float(recomputed)))
    return recorded == recomputed


def nonfinite_derivation(checks: dict[str, Any]) -> tuple[list[str], list[str], bool]:
    nonfinite = [name for name, value in checks.items() if value is None]
    checked_zero = {
        "double_bond_maximum_distance_from_plane": int(checks.get("number_double_bonds_checked") or 0) == 0,
        "aromatic_ring_maximum_distance_from_plane": int(checks.get("number_aromatic_rings_checked") or 0) == 0,
        "non-aromatic_ring_maximum_distance_from_plane": int(checks.get("number_non-aromatic_rings_checked") or 0) == 0,
    }
    applicable = [name for name in nonfinite if not checked_zero.get(name, False)]
    return nonfinite, applicable, len(applicable) == 0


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


def enforce_offline():
    """Return a restorable offline-guard context manager (entered immediately when called directly)."""
    cm = offline_guard("network access blocked by --offline")
    cm.__enter__()
    return cm


def verify_zip_retention(dossier: Path, receipt: dict[str, Any], policy: dict[str, Any], errors: list[str]) -> None:
    path = dossier / "provenance" / "downloaded_artifacts.json"
    if not path.is_file():
        errors.append("downloaded artifacts metadata missing")
        return
    data = strict_json_load(path)
    retention = data.get("retention", {})
    artifacts = data.get("artifacts", {})
    limits = retention.get("limits", {})
    for key, expected in {
        "max_members": 500,
        "max_member_uncompressed_bytes": 20 * 1024 * 1024,
        "max_total_uncompressed_bytes": 200 * 1024 * 1024,
        "max_compression_ratio": 100.0,
    }.items():
        if limits.get(key) != expected:
            errors.append(f"zip retention limit mismatch: {key}")
    if not retention.get("original_remote_zips_retained"):
        errors.append("original remote zips are not retained")
    if retention.get("reconstructible_from_dossier_text") is not False:
        errors.append("remote zip reconstruction claim must be false")
    expected_labels = {"audit"} | {f"wave27_native_chunk{index}" for index in range(1, 5)}
    if set(artifacts) != expected_labels:
        errors.append("downloaded artifact set mismatch")
    for label, item in sorted(artifacts.items()):
        try:
            retained = safe_relative_path(dossier, item.get("retained_path", ""), label=f"retained_path:{label}")
        except ValueError as exc:
            errors.append(f"retained remote zip unsafe path: {label}: {exc}")
            continue
        if not retained.is_file():
            errors.append(f"retained remote zip missing: {label}")
            continue
        if sha256_file(retained) != item.get("sha256"):
            errors.append(f"retained remote zip hash mismatch: {label}")
            continue
        if item.get("original_download_bytes") is not True or item.get("reconstructible_from_dossier_text") is not False:
            errors.append(f"retained remote zip provenance flags wrong: {label}")
        try:
            summary = inspect_zip_bounded(
                retained,
                max_members=int(limits["max_members"]),
                max_member_bytes=int(limits["max_member_uncompressed_bytes"]),
                max_total_bytes=int(limits["max_total_uncompressed_bytes"]),
                max_ratio=float(limits["max_compression_ratio"]),
                min_ratio_check_bytes=1,
            )
            if summary["member_count"] != item.get("members"):
                errors.append(f"retained remote zip member count mismatch: {label}")
            if summary["total_bytes"] != item.get("uncompressed_bytes"):
                errors.append(f"retained remote zip expanded size mismatch: {label}")
        except (zipfile.BadZipFile, ValueError) as exc:
            errors.append(f"retained remote zip invalid: {label}: {exc}")


def verify_remote_packages(dossier: Path, policy: dict[str, Any], errors: list[str]) -> None:
    expected = {
        "posebusters": policy["tools"]["posebusters"],
        "meeko": policy["tools"]["meeko"],
        "rdkit": policy["tools"]["rdkit"],
        "numpy": policy["tools"]["numpy"],
        "pandas": policy["tools"]["pandas"],
        "scipy": policy["tools"]["scipy"],
        "yaml": policy["tools"]["pyyaml"],
        "gemmi": policy["tools"]["gemmi"],
        "vina": policy["tools"]["vina"],
    }
    def version_key(value):
        parts = re.findall(r"[0-9]+", str(value))
        return tuple(int(part) for part in parts)
    environments = [dossier / "audit" / "environment.json"] + sorted((dossier / "native_control").glob("*/environment.json"))
    for path in environments:
        if not path.is_file():
            errors.append(f"remote environment missing: {path.relative_to(dossier)}")
            continue
        packages = strict_json_load(path).get("packages", {})
        for name, expected_version in expected.items():
            actual = packages.get(name)
            if actual is None or version_key(actual) != version_key(expected_version):
                errors.append(f"remote package version mismatch: {path.relative_to(dossier)}:{name}: {actual} != {expected_version}")


def posebusters_fallback_eligible(exc: BaseException, allow_missing_posebusters: bool) -> bool:
    if not allow_missing_posebusters or not isinstance(exc, (ImportError, ModuleNotFoundError)):
        return False
    import importlib.util

    return importlib.util.find_spec("posebusters") is None


def verify_dossier(
    repo_root: Path,
    dossier: Path,
    receipt_sha256: str,
    recompute_audit: bool = True,
    allow_missing_posebusters: bool = False,
    precomputed_audit_checks: dict[str, dict[str, Any]] | None = None,
    audit_checks_out: dict[str, dict[str, Any]] | None = None,
    precomputed_native_cache: dict[str, tuple[Any, Any, Any]] | None = None,
) -> dict[str, Any]:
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
    if receipt.get("original_producer", {}).get("sha256") != TRUSTED_ORIGINAL_STAGE_SHA256:
        errors.append("receipt original producer SHA-256 mismatch")
    expected_source_paths = {
        POLICY_REL,
        "analysis/run_bace_wave27_native_control.py",
        "analysis/wave27_colab_stage.py",
        "analysis/wave27_colab_smoke.py",
        "analysis/wave27-colab-requirements.txt",
        "analysis/verify_bace_wave27_native_control.py",
        "analysis/test_bace_wave27_native_control.py",
    }
    analysis_sources = receipt.get("analysis_sources")
    if not isinstance(analysis_sources, dict) or set(analysis_sources) != expected_source_paths:
        errors.append("receipt analysis_sources key set mismatch")
    else:
        for src_rel in sorted(expected_source_paths):
            try:
                src_path = safe_relative_path(repo_root, src_rel, label="analysis_source")
            except ValueError as exc:
                errors.append(f"analysis source unsafe path: {src_rel}: {exc}")
                continue
            expected_src_sha = analysis_sources.get(src_rel)
            if not src_path.is_file():
                errors.append(f"analysis source missing: {src_rel}")
            elif not isinstance(expected_src_sha, str) or sha256_file(src_path) != expected_src_sha:
                errors.append(f"analysis source hash mismatch: {src_rel}")
    status = receipt.get("status")
    # Output inventory.
    outputs = receipt.get("outputs", {})
    for rel, item in sorted(outputs.items()):
        try:
            path = safe_relative_path(dossier, rel, label="output")
        except ValueError as exc:
            errors.append(f"output unsafe path: {rel}: {exc}")
            continue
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
    # Provenance, execution evidence and remote toolchain.
    verify_zip_retention(dossier, receipt, policy, errors)
    verify_remote_packages(dossier, policy, errors)
    env_path = dossier / "provenance" / "environment.json"
    if not env_path.is_file():
        errors.append("normalized environment missing")
    else:
        env = strict_json_load(env_path)
        if env.get("schema") != "reversible-iris-color-change/bace-wave27-environment/2":
            errors.append("normalized environment schema mismatch")
        if env.get("canonical_portable_toolchain") is not True:
            errors.append("canonical portable toolchain flag missing")
        if "python" in env or "platform" in env:
            errors.append("normalized environment still contains host-specific fields")
        if env.get("host_specific_fields_excluded") != ["sys.version", "sys.platform"]:
            errors.append("host-specific field exclusion list mismatch")
    exec_path = dossier / "provenance" / "execution_sessions.json"
    if not exec_path.is_file():
        errors.append("execution sessions evidence missing")
    else:
        execution = strict_json_load(exec_path)
        smoke = execution.get("smoke", {})
        if "build-smoke" not in smoke.get("wrapper_build_command", "") or "/tmp/wave27_smoke_runner.py" not in smoke.get("actual_command", ""):
            errors.append("actual smoke wrapper command not recorded")
        cleanup = execution.get("cleanup_evidence", {})
        if cleanup.get("final_active_assignments") != 0:
            errors.append("execution cleanup active assignments not zero")
        if "No active sessions" not in cleanup.get("final_sessions_output", ""):
            errors.append("execution cleanup sessions evidence missing")
    commands_path = dossier / "provenance" / "commands.json"
    if not commands_path.is_file():
        errors.append("commands provenance missing")
    else:
        commands = strict_json_load(commands_path)
        if commands.get("schema") != "reversible-iris-color-change/bace-wave27-commands/2":
            errors.append("commands provenance schema mismatch")
        if "build-smoke" not in commands.get("smoke", {}).get("wrapper_build_command", ""):
            errors.append("commands provenance does not record actual smoke wrapper")
        if "/tmp/wave27_smoke_runner.py" not in commands.get("smoke", {}).get("actual_command", ""):
            errors.append("commands provenance smoke actual command mismatch")
    producer_path = dossier / "provenance" / "original_producer.json"
    if not producer_path.is_file():
        errors.append("original producer provenance missing")
    else:
        producer = strict_json_load(producer_path)
        if producer.get("sha256") != TRUSTED_ORIGINAL_STAGE_SHA256:
            errors.append("original producer SHA-256 mismatch")
        if producer.get("current_sha256") != sha256_file(repo_root / "analysis/wave27_colab_stage.py"):
            errors.append("current stage SHA-256 mismatch")
        if "not claimed to have produced the original records" not in producer.get("remediation_note", ""):
            errors.append("original producer remediation note missing")
    commands_path = dossier / "provenance" / "commands.json"
    if commands_path.is_file():
        finalize_command = strict_json_load(commands_path).get("finalize", "")
        required_fragments = [
            "analysis/bace-wave27-native-control-run-2026-12-24/provenance/remote_zips/wave27_audit.zip",
            "analysis/bace-wave27-native-control-run-2026-12-24/provenance/remote_zips/wave27_native_chunk4.zip",
            "analysis/bace-wave27-native-control-run-2026-12-24/provenance/colab_logs/wave27_usage_reconciliation.txt",
            "--out /tmp/wave27-regeneration",
        ]
        for fragment in required_fragments:
            if fragment not in finalize_command:
                errors.append(f"finalize command provenance missing: {fragment}")
        if "<new-dossier-dir>" in finalize_command:
            errors.append("finalize command provenance still contains placeholder output")
    # Audit.
    deep_audit_recomputed = False
    deep_audit_skip_reason = None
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
                nonfinite, applicable, finite = nonfinite_derivation(record.get("checks", {}))
                recorded_nonfinite = record.get("nonfinite_fields", [])
                if not set(recorded_nonfinite).issubset(set(nonfinite)):
                    errors.append(f"audit nonfinite field derivation mismatch: {record.get('record_id')}")
                if not set(applicable).issubset(set(recorded_nonfinite)):
                    errors.append(f"audit applicable nonfinite field omission: {record.get('record_id')}")
                if record.get("applicable_nonfinite_fields") != applicable:
                    errors.append(f"audit applicable nonfinite field derivation mismatch: {record.get('record_id')}")
                if record.get("finite_results") is not finite:
                    errors.append(f"audit finite results derivation mismatch: {record.get('record_id')}")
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
                nonfinite, applicable, finite = nonfinite_derivation(record.get("checks", {}))
                ref_targets[record["target"]] = {
                    "record_id": record["record_id"],
                    "conversion_status": record["conversion_status"],
                    "checks_passed": passed,
                    "all_required_checks_passed": all(passed.values()),
                    "finite_results": finite,
                    "nonfinite_fields": record.get("nonfinite_fields", []),
                    "applicable_nonfinite_fields": applicable,
                    "passed": bool(all(passed.values()) and finite),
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
            computed_checks = precomputed_audit_checks
            buster = None
            cache = {}
            if computed_checks is None:
                try:
                    from posebusters import PoseBusters
                except (ImportError, ModuleNotFoundError) as exc:
                    if posebusters_fallback_eligible(exc, allow_missing_posebusters):
                        warnings.append(f"PoseBusters genuinely absent; deep audit recomputation skipped: {type(exc).__name__}: {exc}")
                        deep_audit_recomputed = False
                        deep_audit_skip_reason = "pinned PoseBusters stack not installed in this verification environment; dedicated Wave27 CI performs deep recomputation"
                    else:
                        errors.append(f"PoseBusters import failed without an eligible missing-package fallback: {type(exc).__name__}: {exc}")
                        deep_audit_recomputed = False
                        deep_audit_skip_reason = "PoseBusters import failure is not eligible for fallback"
                except Exception as exc:
                    errors.append(f"PoseBusters verification error (fallback not allowed): {type(exc).__name__}: {exc}")
                    deep_audit_recomputed = False
                    deep_audit_skip_reason = "PoseBusters verification error"
                else:
                    deep_audit_recomputed = True
                    deep_audit_skip_reason = None
                    buster = PoseBusters(config="mol", max_workers=0)
            else:
                deep_audit_recomputed = True
                deep_audit_skip_reason = None
            if deep_audit_recomputed:
                for spec, record in zip(specs, records):
                    rec_id = spec[0]
                    if computed_checks is not None and rec_id in computed_checks:
                        checks = computed_checks[rec_id]
                    else:
                        try:
                            checks = recompute_audit_record(repo_root, spec, policy, buster, cache)
                        except Exception as exc:
                            errors.append(f"audit recomputation failed: {record.get('record_id')}: {type(exc).__name__}: {exc}")
                            continue
                        if audit_checks_out is not None:
                            audit_checks_out[rec_id] = checks
                    if set(checks) != set(EXPECTED_POSEBBUSTERS_COLUMNS):
                        errors.append(f"recomputed check columns mismatch: {record.get('record_id')}")
                    for name in EXPECTED_POSEBBUSTERS_COLUMNS:
                        if not values_equal(record.get("checks", {}).get(name), checks.get(name)):
                            errors.append(f"recomputed value mismatch: {record.get('record_id')}:{name}")
                    nonfinite, applicable, finite = nonfinite_derivation(checks)
                    if not set(record.get("nonfinite_fields", [])).issubset(set(nonfinite)):
                        errors.append(f"recomputed nonfinite fields mismatch: {record.get('record_id')}")
                    if not set(applicable).issubset(set(record.get("nonfinite_fields", []))):
                        errors.append(f"recomputed applicable nonfinite omission: {record.get('record_id')}")
                    if record.get("applicable_nonfinite_fields") != applicable:
                        errors.append(f"recomputed applicable nonfinite fields mismatch: {record.get('record_id')}")
                    if record.get("finite_results") is not finite:
                        errors.append(f"recomputed finite result mismatch: {record.get('record_id')}")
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
            native_cache = precomputed_native_cache if precomputed_native_cache is not None else {}
            native_root = dossier / "native_control"
            for run in runs:
                pid, seed = run["target"], int(run["seed"])
                pose_file = run.get("pose_file")
                try:
                    safe_relative_path(native_root, pose_file, bare_filename=True, label="pose_file")
                except ValueError as exc:
                    errors.append(f"unsafe native pose_file for {pid}:{seed}: {exc}")
                    all_pass = False
                    continue
                names = [
                    p for p in native_root.glob(f"*/poses/{pose_file}")
                    if p.is_file() and p.resolve().is_relative_to(native_root.resolve())
                ]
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
                vina_log = strict_json_load(chunk_dir / "logs" / log_name)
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
                if remote_run is None:
                    errors.append(f"remote native summary run missing for {pid}:{seed}")
                    remote_mode_count = remote_energy_count = -1
                else:
                    remote_mode_count = int(remote_run.get("mode_count", -1))
                    remote_energy_count = len(remote_run.get("energies", []))
                    if remote_mode_count != len(models):
                        errors.append(f"remote native summary mode count mismatch for {pid}:{seed}")
                log_mode_count = int(vina_log.get("mode_count", -1))
                log_energy_count = len(vina_log.get("energies", []))
                if log_mode_count != len(models):
                    errors.append(f"Vina log mode count mismatch for {pid}:{seed}")
                if log_energy_count != len(models):
                    errors.append(f"Vina log energy count mismatch for {pid}:{seed}")
                if remote_energy_count != len(models):
                    errors.append(f"remote native summary energy count mismatch for {pid}:{seed}")
                if run.get("summary_mode_count") != remote_mode_count or run.get("summary_energy_count") != remote_energy_count:
                    errors.append(f"recorded native summary counts mismatch for {pid}:{seed}")
                if run.get("vina_log_mode_count") != log_mode_count or run.get("vina_log_energy_count") != log_energy_count:
                    errors.append(f"recorded Vina log counts mismatch for {pid}:{seed}")
                all_modes_retained = bool(
                    len(models) > 0
                    and len(models) == remote_mode_count == remote_energy_count == log_mode_count == log_energy_count
                )
                if all_modes_retained is not True:
                    errors.append(f"native all-modes-retained recomputation failed for {pid}:{seed}")
                if pid not in native_cache:
                    native_cache[pid] = (
                        reference_geometry(policy, repo_root, pid),
                        receptor_coords(repo_root / policy["native_control"]["targets"][pid]["receptor"]),
                        strict_json_load(repo_root / policy["native_control"]["targets"][pid]["contact_report"]),
                    )
                ref, rec, contact_report = native_cache[pid]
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
                all_pass = all_pass and bool(passing) and 1 <= len(models) <= 80 and all_modes_retained and run.get("status") == "completed"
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
        if any((dossier / "native_control").glob("*chunk*")):
            errors.append("native chunk present while receipt says not executed")
    # Usage.
    usage_path = dossier / "usage" / "usage_records.json"
    if not usage_path.is_file():
        errors.append("usage records missing")
    else:
        usage = strict_json_load(usage_path)
        caps = policy["authorization"]["caps_compute_units"]
        records = usage.get("records", [])
        if usage.get("stage_delta_field") != "observed_balance_delta_at_measurement":
            errors.append("usage stage delta relabel missing")
        caveat = str(usage.get("measurement_caveat", ""))
        if "not stage-synchronous" not in caveat or "do not prove true zero stage cost" not in caveat:
            errors.append("usage measurement caveat missing or incomplete")
        observed_sum = 0.0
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
                errors.append(f"negative observed balance delta: {stage}")
            observed_sum += observed
            cap = caps.get(stage)
            if cap is not None and observed > cap + 1e-9:
                errors.append(f"usage cap exceeded: {stage}")
            if raw_before["active_assignments"] != 0 or raw_after["active_assignments"] != 0:
                errors.append(f"active assignments nonzero: {stage}")
            if record.get("measurement_kind") not in {"stage_boundary_observation", "delayed_read_only_reconciliation"}:
                errors.append(f"usage measurement kind invalid: {stage}")
        observed_sum = round(observed_sum, 6)
        if not records:
            errors.append("usage records empty")
            total = final_balance = None
            final_active = 1
        else:
            total = round(records[0]["before"]["balance_compute_units"] - records[-1]["after"]["balance_compute_units"], 6)
            final_balance = float(records[-1]["after"]["balance_compute_units"])
            final_active = int(records[-1]["after"]["active_assignments"])
            if usage.get("total_observed_usage_compute_units") != total:
                errors.append("usage total observed mismatch")
            if abs(total - observed_sum) > 1e-9:
                errors.append("usage total observed does not equal summed observed deltas")
            if total > caps["total"] + 1e-9:
                errors.append("usage total cap exceeded")
            if total > caps["operational_stop_at_cumulative"] + 1e-9:
                errors.append("usage operational stop exceeded")
            if final_balance < caps["reserve_floor"] - 1e-9:
                errors.append(f"final balance reserve floor breach: {final_balance} < {caps['reserve_floor']}")
            if final_active != 0:
                errors.append("final active assignment not zero")
            if records[-1].get("stage") != "final_reconciliation":
                errors.append("final reconciliation record missing or not last")
            if usage.get("original_record_count") != 3:
                errors.append("original raw usage record count changed")
            reconciliation = usage.get("final_reconciliation", {})
            if "timestamp_utc" in reconciliation:
                errors.append("final reconciliation asserts a timestamp not present in raw output")
            if "no timestamp" not in str(reconciliation.get("timestamp_provenance", "")).lower():
                errors.append("final reconciliation timestamp provenance label missing")
            try:
                parsed_reconciliation = parse_usage_text(reconciliation.get("raw", ""))
            except ValueError as exc:
                errors.append(f"final reconciliation raw usage unreadable: {exc}")
            else:
                if parsed_reconciliation != reconciliation.get("parsed"):
                    errors.append("final reconciliation parsed value does not match raw text")
            for observation in usage.get("native_chunk_balance_observations", []):
                if observation.get("authoritative_for_accounting") is not False:
                    errors.append(f"per-chunk balance incorrectly authoritative: {observation.get('chunk')}")
                if observation.get("raw_cli_text_retained") is not False:
                    errors.append(f"per-chunk balance claims raw CLI text: {observation.get('chunk')}")
                if observation.get("verification_status") != "unverified_observation_without_raw_cli_text":
                    errors.append(f"per-chunk balance verification label missing: {observation.get('chunk')}")
        receipt_usage = receipt.get("usage", {})
        if receipt_usage.get("total_observed_usage_compute_units") != total:
            errors.append("receipt usage total observed mismatch")
        if receipt_usage.get("final_balance_compute_units") != final_balance:
            errors.append("receipt final balance mismatch")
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
        "deep_audit_recomputed": deep_audit_recomputed,
        "deep_audit_skip_reason": deep_audit_skip_reason,
        "errors": errors,
        "warnings": warnings,
    }


def run_mutation_tests(repo_root: Path, dossier: Path, receipt_sha256: str) -> dict[str, Any]:
    precomputed_audit: dict[str, dict[str, Any]] = {}
    precomputed_native: dict[str, tuple[Any, Any, Any]] = {}
    baseline = verify_dossier(
        repo_root,
        dossier,
        receipt_sha256,
        recompute_audit=True,
        audit_checks_out=precomputed_audit,
        precomputed_native_cache=precomputed_native,
    )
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
            result = verify_dossier(
                repo_root,
                work,
                receipt_sha256,
                recompute_audit=True,
                precomputed_audit_checks=precomputed_audit if precomputed_audit else None,
                precomputed_native_cache=precomputed_native,
            )
            passed = (not result["ok"]) and any(expected in error for error in result["errors"])
            results.append({"mutation": name, "caught": passed, "expected": expected, "errors": result["errors"][:6]})

        def edit_json(path, fn):
            data = strict_json_load(path)
            fn(data)
            path.write_bytes(json_bytes(data))

        def mutate_usage_cap_real(d):
            def fn(x):
                rec0 = x["records"][0]
                before_bal = float(rec0["before"]["balance_compute_units"])
                new_after = round(before_bal - 5.0, 2)
                raw_after = f"Current balance: {new_after:.2f} compute units\nUsage rate: 0.00/hr\nActive assignments: 0\n"
                rec0["after"]["balance_compute_units"] = new_after
                rec0["raw_after"] = raw_after
                rec0["observed_balance_delta_at_measurement"] = 5.0
                for rec in x["records"][1:]:
                    rec["before"]["balance_compute_units"] = new_after
                    rec["after"]["balance_compute_units"] = new_after
                    rec["raw_before"] = raw_after
                    rec["raw_after"] = raw_after
                    rec["observed_balance_delta_at_measurement"] = 0.0
                x["total_observed_usage_compute_units"] = 5.0
                x["final_balance_compute_units"] = new_after
                x["final_reconciliation"]["raw"] = raw_after
                x["final_reconciliation"]["parsed"] = {"balance_compute_units": new_after, "usage_rate_per_hour": 0.0, "active_assignments": 0}
            edit_json(d / "usage/usage_records.json", fn)

        def mutate_native_pose_drop_mode(d):
            pose = next((d / "native_control").glob("*/poses/7D2V_seed20261215_poses.pdbqt"))
            text = pose.read_text(encoding="utf-8")
            marker = text.rfind("MODEL ")
            assert marker > 0
            pose.write_text(text[:marker], encoding="utf-8")

        def mutate_native_rmsd(d):
            def fn(x):
                x["runs"][0]["modes"][0]["rmsd_heavy_symmetry_aware_angstrom"] = 0.0001
            edit_json(d / "native_control/native_metrics.json", fn)

        def mutate_native_contact(d):
            def fn(x):
                x["runs"][0]["modes"][0]["required_contacts_recovered"] = 0
            edit_json(d / "native_control/native_metrics.json", fn)

        def mutate_native_log_mode_count(d):
            log_path = next((d / "native_control").glob("*/logs/7D2V_seed20261215.log"))
            edit_json(log_path, lambda x: x.__setitem__("mode_count", int(x["mode_count"]) - 1))

        def mutate_analysis_source(d):
            edit_json(d / "receipt.json", lambda x: x["analysis_sources"].__setitem__("analysis/test_bace_wave27_native_control.py", "0" * 64))

        check("policy_copy", lambda d: (d / "policy.json").write_bytes((d / "policy.json").read_bytes() + b" "), "dossier policy copy is not byte-identical")
        check("drop_audit_record", lambda d: edit_json(d / "audit/audit_records.json", lambda x: x.pop()), "audit record count")
        check("flip_audit_check", lambda d: edit_json(d / "audit/audit_records.json", lambda x: x[0]["normalized_checks"].__setitem__("bond_lengths", False)), "audit check pass counts")
        check("claim_native_gate", lambda d: edit_json(d / "receipt.json", lambda x: x["claims"].__setitem__("native_gate_cleared", True)), "claim must be false")
        check("status_flip", lambda d: edit_json(d / "receipt.json", lambda x: x.__setitem__("status", PASS_STATUS)), "status mismatch")
        check("usage_cap", mutate_usage_cap_real, "usage cap exceeded")
        check("selector_flag", lambda d: edit_json(d / "selectors/wave27_selectors.json", lambda x: x.__setitem__("generated_coordinates", True)), "selector flag")
        check("output_tamper", lambda d: (d / "report.md").write_bytes((d / "report.md").read_bytes() + b"\n"), "output hash")
        check("historical_pin", lambda d: edit_json(d / "receipt.json", lambda x: x["historical_preservation"].__setitem__("wave22_receipt_sha256", "0" * 64)), "historical")
        check("selector_source", lambda d: edit_json(d / "selectors/wave27_selectors.json", lambda x: x.__setitem__("source_sha256", "0" * 64)), "selector source hash")

        def mutate_noncompared_field(d):
            def fn(x):
                x[0]["checks"]["shortest_bond_relative_length"] = float(x[0]["checks"]["shortest_bond_relative_length"]) + 0.01
            edit_json(d / "audit/audit_records.json", fn)

        def mutate_raw_usage(d):
            def fn(x):
                x["records"][2]["raw_after"] = x["records"][2]["raw_after"].replace("2233.85", "2233.84")
            edit_json(d / "usage/usage_records.json", fn)

        def mutate_reserve_floor(d):
            def fn(x):
                last = x["records"][-1]
                raw = "Current balance: 15.00 compute units\nUsage rate: 0.00/hr\nActive assignments: 0\n"
                last["before"] = {"balance_compute_units": 15.0, "usage_rate_per_hour": 0.0, "active_assignments": 0}
                last["after"] = {"balance_compute_units": 15.0, "usage_rate_per_hour": 0.0, "active_assignments": 0}
                last["raw_before"] = raw
                last["raw_after"] = raw
                last["observed_balance_delta_at_measurement"] = 0.0
                x["final_reconciliation"]["raw"] = raw
                x["final_reconciliation"]["parsed"] = {"balance_compute_units": 15.0, "usage_rate_per_hour": 0.0, "active_assignments": 0}
                x["total_observed_usage_compute_units"] = round(x["records"][0]["before"]["balance_compute_units"] - 15.0, 6)
                x["final_balance_compute_units"] = 15.0
            edit_json(d / "usage/usage_records.json", fn)

        def mutate_package_version(d):
            def fn(x):
                x["packages"]["posebusters"] = "0.6.4"
            edit_json(d / "audit/environment.json", fn)

        def mutate_checked_nonfinite(d):
            def fn(x):
                x[0]["checks"]["aromatic_ring_maximum_distance_from_plane"] = None
            edit_json(d / "audit/audit_records.json", fn)

        check("audit_noncompared_field", mutate_noncompared_field, "recomputed value mismatch")
        check("checked_nonfinite_metric", mutate_checked_nonfinite, "nonfinite")
        check("fabricated_raw_usage", mutate_raw_usage, "raw usage mismatch")
        check("reserve_floor_breach", mutate_reserve_floor, "reserve floor")
        check("remote_package_version", mutate_package_version, "remote package version mismatch")
        check("native_pose_mode_drop", mutate_native_pose_drop_mode, "recorded native mode count mismatch")
        check("native_rmsd_tamper", mutate_native_rmsd, "recorded RMSD mismatch")
        check("native_contact_tamper", mutate_native_contact, "recorded contact count mismatch")
        check("native_log_mode_count", mutate_native_log_mode_count, "Vina log mode count mismatch")
        check("analysis_source_tamper", mutate_analysis_source, "analysis source hash mismatch")
    return {
        "ok": baseline["ok"] and all(item["caught"] for item in results),
        "status": baseline.get("status"),
        "receipt_sha256": baseline.get("receipt_sha256"),
        "baseline": baseline,
        "mutations": results,
    }


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=REPO_ROOT)
    parser.add_argument("--dossier", type=Path, default=REPO_ROOT / DEFAULT_DOSSIER_REL)
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--allow-missing-posebusters", action="store_true")
    parser.add_argument("--receipt-sha256", required=False)
    parser.add_argument("--mutation-tests", action="store_true")
    parser.add_argument("--json", action="store_true", dest="as_json")
    args = parser.parse_args(argv)
    guard = offline_guard("network access blocked by --offline") if args.offline else None
    if guard is not None:
        guard.__enter__()
    try:
        receipt = args.dossier / "receipt.json"
        receipt_sha = args.receipt_sha256
        if args.receipt_sha256 is None:
            if args.mutation_tests:
                receipt_sha = sha256_file(receipt) if receipt.is_file() else None
            else:
                print("production verification requires --receipt-sha256", file=sys.stderr)
                return 2
        if args.mutation_tests:
            result = run_mutation_tests(args.repo_root, args.dossier, receipt_sha)
        else:
            result = verify_dossier(args.repo_root, args.dossier, receipt_sha, recompute_audit=True, allow_missing_posebusters=args.allow_missing_posebusters)
    finally:
        if guard is not None:
            guard.__exit__(None, None, None)
    if args.as_json:
        print(json.dumps(result, indent=2, sort_keys=True))
    else:
        print(("VERIFIED" if result["ok"] else "FAILED") + f": status={result.get('status')} receipt={result.get('receipt_sha256')}")
        for error in result.get("errors", []):
            print(f"ERROR: {error}", file=sys.stderr)
        if args.mutation_tests:
            muts = result.get("mutations", [])
            caught = sum(1 for item in muts if item.get("caught"))
            print(f"MUTATIONS: {caught}/{len(muts)} caught")
            for error in result.get("baseline", {}).get("errors", []):
                print(f"BASELINE ERROR: {error}", file=sys.stderr)
            for item in muts:
                if not item.get("caught"):
                    print(f"UNCAUGHT MUTATION: {item.get('mutation')} expected={item.get('expected')} errors={item.get('errors')}", file=sys.stderr)
    return 0 if result["ok"] else 1


if __name__ == "__main__":
    import sys

    raise SystemExit(main())
