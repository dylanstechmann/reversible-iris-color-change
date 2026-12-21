#!/usr/bin/env python3
"""Deterministic additive Wave20 offline experimental-state geometry packager.

Only committed raw mmCIF/reference SDF and historical records are read. The
standard-library independent verifier rederives all scientific content before
packaging. No network, modeling, alignment, coordinate generation/transfer,
refinement, conversion, docking, credentials or Research Desk is used.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import tempfile
from pathlib import Path
from typing import Any

import verify_bace2_experimental_state_geometry as independent

REPO_ROOT = Path(__file__).resolve().parent.parent
OUT = REPO_ROOT / independent.OUT_REL
BASE_COMMIT = independent.BASE_COMMIT
BRANCH = independent.BRANCH
STATUS = independent.STATUS
GENERATED_FILES = independent.GENERATED_FILES
SOURCE_SCRIPTS = independent.SOURCE_SCRIPTS


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def meta(path: Path) -> dict[str, Any]:
    return {"bytes": path.stat().st_size, "sha256": sha(path)}


def load(path: Path) -> Any:
    return independent.load(path)


def write_bytes(path: Path, data: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)


def manifest_document(derived: dict[str, Any]) -> dict[str, Any]:
    return independent.expected_manifest_document(derived)


def build_documents(derived: dict[str, Any], verification: dict[str, Any], mutations: dict[str, Any]) -> dict[str, bytes]:
    documents = {name: value for name, value in derived.items() if name != "historical_preservation"}
    documents.update({
        "run_manifest.json": manifest_document(derived),
        "raw_outputs/no_actions.json": {
            "schema": independent.SCHEMAS["raw_outputs/no_actions.json"], **independent.no_action_fields(),
            "model_accounting": {"consumed_total": 10, "global_model_cap": 30, "remaining_global_cap": 20, "new_wave20_models": 0},
            "acceptance": independent.redocking_gates(),
        },
        "verification/independent_verification.json": verification,
        "verification/mutation_results.json": mutations,
    })
    outputs = {name: independent.json_bytes(value) for name, value in documents.items()}
    outputs["BACE2_EXPERIMENTAL_STATE_GEOMETRY.md"] = independent.report_text(derived).encode("utf-8")
    require(set(outputs) == GENERATED_FILES, "generator output inventory drift")
    return outputs


def validate_output_path(out: Path) -> Path:
    out = out.resolve()
    require(out != REPO_ROOT and not REPO_ROOT.is_relative_to(out), "output must not equal or contain repository")
    protected = [REPO_ROOT / independent.RAW_REL, REPO_ROOT / independent.POSE_REL]
    protected += [REPO_ROOT / relative for relative, _ in independent.HISTORICAL.values()]
    for root in protected:
        root = root.resolve()
        require(out != root and not out.is_relative_to(root) and not root.is_relative_to(out), f"unsafe output/input overlap: {root}")
    return out


def validate_existing_output(out: Path) -> None:
    if not out.exists():
        return
    require(out.is_dir(), "existing output is not a directory")
    actual = {path.relative_to(out).as_posix() for path in out.rglob("*") if path.is_file()}
    if actual in (set(), {"geometry_policy.json"}):
        if actual:
            independent.policy_document(REPO_ROOT)
        return
    receipt_path = out / "receipt.json"
    require(actual == GENERATED_FILES | ({"receipt.json"} if receipt_path.exists() else set()), "existing Wave20 exact file inventory drift")
    if receipt_path.exists():
        receipt = load(receipt_path)
        independent.validate_receipt_identity(receipt)
        for relative, expected in receipt["outputs"].items():
            require(meta(out / relative) == expected, f"existing receipt-bound output drift: {relative}")


def scientific_run(out: Path = OUT) -> None:
    out = validate_output_path(out)
    validate_existing_output(out)
    existed = out.exists()
    out.parent.mkdir(parents=True, exist_ok=True)
    stage = Path(tempfile.mkdtemp(prefix=f".{out.name}.stage-", dir=out.parent))
    backup = None
    try:
        derived = independent.derive_geometry(REPO_ROOT)
        verification = independent.verification_summary(derived)
        mutations = bootstrap_mutations(derived, stage)
        for relative, data in build_documents(derived, verification, mutations).items():
            write_bytes(stage / relative, data)
        if (stage / "receipt.json").exists():
            (stage / "receipt.json").unlink()
        actual = {path.relative_to(stage).as_posix() for path in stage.rglob("*") if path.is_file()}
        require(actual == GENERATED_FILES, "generated stage inventory drift")
        require(load(stage / "run_manifest.json") == manifest_document(derived), "generated stage manifest drift")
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


def bootstrap_mutations(derived: dict[str, Any], stage: Path) -> dict[str, Any]:
    verification = independent.verification_summary(derived)
    placeholder = {"schema": independent.SCHEMAS["verification/mutation_results.json"], "baseline_verification_ok": True,
                   "case_count": len(independent.MUTATION_CASES), "passed_count": len(independent.MUTATION_CASES), "all_passed": True,
                   "cases": [{"case": name, "detected": True, "evidence": "bootstrap placeholder", "passed": True} for name in independent.MUTATION_CASES],
                   "required_mutation_coverage": list(independent.MUTATION_CASES), "temporary_mutated_dossiers_retained": False,
                   "raw_sources_modified": False, "historical_artifacts_modified": False}
    for relative, data in build_documents(derived, verification, placeholder).items():
        write_bytes(stage / relative, data)
    write_bytes(stage / "receipt.json", independent.json_bytes(receipt_document(stage, derived)))
    return independent.run_mutation_tests(REPO_ROOT, stage, check_public_integration=False)


def receipt_document(out: Path, derived: dict[str, Any]) -> dict[str, Any]:
    files = sorted(path for path in out.rglob("*") if path.is_file() and path.name != "receipt.json")
    return {
        "schema": independent.SCHEMAS["receipt.json"], "wave": 20, "date": "2026-12-21",
        "base_commit": BASE_COMMIT, "branch": BRANCH, **independent.valid_accounting(),
        "historical_preservation": derived["historical_preservation"],
        "analysis_sources": {relative: sha(REPO_ROOT / relative) for relative in sorted(SOURCE_SCRIPTS)},
        "unified_wave_accounting": {"additive_wave20_experimental_state_geometry_receipt": True,
            "included_in_unified_numerical_wave_count": False,
            "existing_unified_counts_expected": {"runs": 14, "outputs": 85, "tracked_input_pins": 21},
            "unified_wave_receipt_counts_modified": False},
        "expected_file_inventory": [path.relative_to(out).as_posix() for path in files],
        "outputs": {path.relative_to(out).as_posix(): meta(path) for path in files},
    }


def finalize(out: Path = OUT) -> None:
    out = validate_output_path(out)
    validate_existing_output(out)
    files = sorted(path for path in out.rglob("*") if path.is_file() and path.name != "receipt.json")
    require({path.relative_to(out).as_posix() for path in files} == GENERATED_FILES, "finalization inventory drift")
    derived = independent.derive_geometry(REPO_ROOT)
    require(load(out / "run_manifest.json") == manifest_document(derived), "finalization manifest/source drift")
    receipt = receipt_document(out, derived)
    temporary = out / ".receipt.tmp"
    write_bytes(temporary, independent.json_bytes(receipt))
    os.replace(temporary, out / "receipt.json")
    receipt_sha256 = sha(out / "receipt.json")
    if out == OUT.resolve():
        independent.synchronize_public_release(REPO_ROOT, receipt_sha256)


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
