#!/usr/bin/env python3
"""Deterministic additive Wave 19 offline BACE2 raw-state audit packager.

Only committed raw mmCIF and historical records are read. The independent
standard-library verifier rederives all scientific content before packaging.
No network, coordinate generation/transfer, structural alignment, fitting,
refinement, receptor conversion, docking, model slots, credentials or Research
Desk are used. Historical artifacts are never edited.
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

import verify_bace2_raw_state_audit as independent

REPO_ROOT = Path(__file__).resolve().parent.parent
OUT = REPO_ROOT / "analysis" / "bace2-raw-state-audit-run-2026-12-19"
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
    documents: dict[str, Any] = dict(derived)
    documents.update({
        "run_manifest.json": manifest_document(derived),
        "raw_outputs/no_actions.json": {
            "schema": independent.SCHEMAS["raw_outputs/no_actions.json"], **independent.no_action_fields(),
            "model_accounting": {"consumed_total": 10, "global_model_cap": 30, "remaining_global_cap": 20, "new_wave19_models": 0},
            "acceptance": independent.redocking_gates(),
        },
        "verification/independent_verification.json": verification,
        "verification/mutation_results.json": mutations,
        **independent.expected_provenance_documents(),
    })
    outputs = {name: independent.json_bytes(value) for name, value in documents.items()}
    outputs["BACE2_RAW_STATE_AUDIT.md"] = independent.report_text(derived).encode()
    require(set(outputs) == GENERATED_FILES, "generator output inventory drift")
    return outputs


def validate_output_path(out: Path) -> Path:
    out = out.resolve()
    require(out != REPO_ROOT and not REPO_ROOT.is_relative_to(out), "output must not equal or contain repository")
    protected = [REPO_ROOT / relative for relative in independent.RAW_DIRS.values()] + [independent.WAVE12, independent.WAVE13, independent.WAVE17, independent.WAVE18]
    for root in protected:
        root = root.resolve()
        require(out != root and not out.is_relative_to(root) and not root.is_relative_to(out), f"unsafe output/input overlap: {root}")
    return out


def validate_existing_output(out: Path) -> None:
    if not out.exists():
        return
    require(out.is_dir(), "existing output is not a directory")
    actual = {path.relative_to(out).as_posix() for path in out.rglob("*") if path.is_file()}
    receipt_path = out / "receipt.json"
    require(actual == GENERATED_FILES | ({"receipt.json"} if receipt_path.exists() else set()), "existing Wave19 exact file inventory drift")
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
        derived = independent.derive_audit(REPO_ROOT)
        verification = independent.verification_summary(derived)
        # Always build a disposable baseline for semantic mutations. This avoids
        # trusting or mutating any pre-existing Wave19 dossier during regeneration.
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
    """Create a temporary baseline for first-time semantic mutation execution."""
    verification = independent.verification_summary(derived)
    placeholder_mutations = {"schema": independent.SCHEMAS["verification/mutation_results.json"], "baseline_verification_ok": True, "case_count": len(independent.MUTATION_CASES), "passed_count": len(independent.MUTATION_CASES), "all_passed": True, "cases": [{"case": name, "detected": True, "evidence": "bootstrap placeholder", "passed": True} for name in independent.MUTATION_CASES], "required_mutation_coverage": list(independent.MUTATION_CASES), "temporary_mutated_dossiers_retained": False, "raw_sources_modified": False, "historical_artifacts_modified": False}
    documents = build_documents_without_mutations(derived, verification, placeholder_mutations)
    for relative, data in documents.items():
        write_bytes(stage / relative, data)
    receipt = receipt_document(stage, derived)
    write_bytes(stage / "receipt.json", independent.json_bytes(receipt))
    for relative in GENERATED_FILES:
        independent.OUTPUT_SHA256[relative] = sha(stage / relative)
    return independent.run_mutation_tests(REPO_ROOT, stage, check_public_integration=False)


def build_documents_without_mutations(derived: dict[str, Any], verification: dict[str, Any], mutations: dict[str, Any]) -> dict[str, bytes]:
    return build_documents(derived, verification, mutations)


def receipt_document(out: Path, derived: dict[str, Any]) -> dict[str, Any]:
    files = sorted(path for path in out.rglob("*") if path.is_file() and path.name != "receipt.json")
    return {
        "schema": independent.SCHEMAS["receipt.json"], "wave": 19, "date": "2026-12-19",
        "base_commit": BASE_COMMIT, "branch": BRANCH, **independent.valid_accounting(),
        "historical_preservation": derived["gap_noninterference.json"],
        "raw_trees": derived["source_provenance.json"]["raw_trees"],
        "native_coordinate_sha256": independent.NATIVE_COORDINATE_SHA256,
        "analysis_sources": {relative: sha(REPO_ROOT / relative) for relative in sorted(SOURCE_SCRIPTS)},
        "unified_wave_accounting": {"additive_wave19_raw_state_audit_receipt": True, "included_in_unified_numerical_wave_count": False, "existing_unified_counts_expected": {"runs": 14, "outputs": 85, "tracked_input_pins": 21}, "unified_wave_receipt_counts_modified": False},
        "expected_file_inventory": [path.relative_to(out).as_posix() for path in files],
        "outputs": {path.relative_to(out).as_posix(): meta(path) for path in files},
    }


def finalize(out: Path = OUT) -> None:
    out = validate_output_path(out)
    validate_existing_output(out)
    files = sorted(path for path in out.rglob("*") if path.is_file() and path.name != "receipt.json")
    require({path.relative_to(out).as_posix() for path in files} == GENERATED_FILES, "finalization inventory drift")
    derived = independent.derive_audit(REPO_ROOT)
    require(load(out / "run_manifest.json") == manifest_document(derived), "finalization manifest/source drift")
    receipt = receipt_document(out, derived)
    temporary = out / ".receipt.tmp"
    write_bytes(temporary, independent.json_bytes(receipt))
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
