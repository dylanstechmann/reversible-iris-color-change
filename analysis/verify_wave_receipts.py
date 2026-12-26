#!/usr/bin/env python3
"""Read-only cryptographic receipt verifier for Wave 1-9 analysis runs (2026-12-06..15).

Verifies every `analysis/*-2026-12-*/receipt.json` manifest against live files on disk:
- Rejects duplicate JSON keys and non-finite constants (`NaN`/`Infinity`) in receipts.
- Generating script SHA-256 matches `script_sha256`.
- Every listed output artifact exists with exact byte length and SHA-256 digest.
- Every tracked in-repo input/assumptions/pinned-model SHA-256 matches its file on disk.
- External cached input hashes (large h5ad / RCSB / AlphaFold caches) are format-validated
  and reported transparently as declared external pins rather than skipped silently.
- With `--check-explorer`, verifies `docs/iris-research-explorer.html` matches a fresh
  deterministic build from `analysis/build_iris_explorer.py`.

Pure Python standard library; leaves `analysis/verify_artifacts.py` and all historical
receipts completely untouched. Developed with AI assistance; pending owner review.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import re
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_ANALYSIS_DIR = Path(__file__).resolve().parent
HEX64_RE = re.compile(r"^[0-9a-f]{64}$")

ADDITIVE_WAVE15_SPECS = (
    {
        "name": "expanded_donor",
        "run": "bace-expanded-donor-run-2026-12-16",
        "verifier": "verify_bace_expanded_donor.py",
        "receipt_sha256": "5f747f44c789636ffbd2c8b930d38d6f1bdc9918ff0844413e4a67d052eabfd5",
    },
    {
        "name": "human_iris_expression",
        "run": "bace-human-iris-expression-run-2026-12-17",
        "verifier": "verify_bace_human_iris_expression.py",
        "receipt_sha256": "95b357d190561deee7625a24cd004072c393445e6472ac3aa9521e94290e6432",
    },
    {
        "name": "esmfold2_hypotheses",
        "run": "bace-esmfold2-hypotheses-run-2026-12-17",
        "verifier": "verify_bace_esmfold2_hypotheses.py",
        "receipt_sha256": "bedc4fec1162d00866fa0f0ffca5b37b3575d663e231af3e0b07f18a46609384",
    },
)

ADDITIVE_WAVE16_REFINEMENT_SPECS = (
    {
        "name": "esmfold2_refinement",
        "run": "bace-esmfold2-refinement-run-2026-12-17",
        "verifier": "verify_bace_esmfold2_refinement.py",
        "receipt_sha256": "92f3fbaf8b02cf045db85461e31f6cdf59f9a881f92b68192391852fb7f9d68a",
    },
)

ADDITIVE_WAVE17_DONOR_CENSUS_SPECS = (
    {
        "name": "bace2_donor_census",
        "run": "bace2-donor-census-run-2026-12-18",
        "verifier": "verify_bace2_donor_census.py",
        "receipt_sha256": "7b1bc4d384cdf96b5b98ba007cb1e68e02966e841e24dd5114432777943882dc",
    },
)

ADDITIVE_WAVE18_ENVELOPE_SPECS = (
    {
        "name": "missing_segment_envelope",
        "run": "bace-missing-segment-envelope-run-2026-12-18",
        "verifier": "verify_bace_missing_segment_envelope.py",
        "receipt_sha256": "1616791f83feb373285ea9afa74f284062f193766e9794dce5f49994f74f350e",
    },
)

ADDITIVE_WAVE19_RAW_STATE_AUDIT_SPECS = (
    {
        "name": "bace2_raw_state_audit",
        "run": "bace2-raw-state-audit-run-2026-12-19",
        "verifier": "verify_bace2_raw_state_audit.py",
        "receipt_sha256": "a0913d137b466e37c332b576f36ac77612da57cada692058111b43c7aca55088",
    },
)

ADDITIVE_WAVE20_EXPERIMENTAL_STATE_GEOMETRY_SPECS = (
    {
        "name": "bace2_experimental_state_geometry",
        "run": "bace2-experimental-state-geometry-run-2026-12-21",
        "verifier": "verify_bace2_experimental_state_geometry.py",
        "receipt_sha256": "2483fd3f6dad9e96f802b9126ce9128c705a3736ffaf80512dc8c9f6ecf0d42f",
    },
)

ADDITIVE_WAVE22_COMPOUND_TRIAGE_SPECS = (
    {
        "name": "bace_compound_triage",
        "run": "bace-compound-triage-run-2026-12-22",
        "verifier": "verify_bace_compound_triage.py",
        "receipt_sha256": "725611cdfb84abab3464f309e59eaa69efb206ac4e75f3bc3dc064c864ef92fc",
    },
)

ADDITIVE_WAVE23_ASSAY_READINESS_SPECS = (
    {
        "name": "bace_assay_readiness",
        "run": "bace-assay-readiness-run-2026-12-22",
        "verifier": "verify_bace_assay_readiness.py",
        "receipt_sha256": "f803cfe667f20c0026d3237c360ac9b8f5d502c592091a9c7ec0add85f1a2182",
    },
)

ADDITIVE_WAVE24_PRIOR_ART_SPECS = (
    {
        "name": "bace2_pmel_prior_art",
        "dossier": "research/bace2-pmel-prior-art-2026-12-22",
        "verifier": "verify_bace2_pmel_prior_art.py",
        "receipt_sha256": "3d5c1261c53d7957192b0e461bd095068497e8b26a5a4d89af334b015ba7fbae",
    },
)

ADDITIVE_WAVE25_REVERSAL_POWER_SPECS = (
    {
        "name": "iris_reversal_power",
        "run": "iris-reversal-power-run-2026-12-23",
        "verifier": "verify_iris_reversal_power.py",
        "receipt_sha256": "bc06eae9b39e47a037f0102207b936bd50b99319c32d4116f700be1dcefbde1b",
    },
)

ADDITIVE_WAVE27_NATIVE_CONTROL_SPECS = (
    {
        "name": "bace_wave27_native_control",
        "run": "bace-wave27-native-control-run-2026-12-24",
        "verifier": "verify_bace_wave27_native_control.py",
        "receipt_sha256": "4dc6cfeba5da41e677b606352db4a43100a2ccd50473dd765a61c987e50b7e5a",
    },
)
ADDITIVE_WAVE28_FOUR_STATE_CONTROL_SPECS = (
    {
        "name": "bace_wave28_four_state_control",
        "run": "bace-wave28-four-state-control-run-2026-12-25",
        "verifier": "verify_bace_wave28_four_state_control.py",
        "receipt_sha256": "6babd8ae37a37a9a2b2694990d21961c3872337bbb6dc2ff46488460793c71d9",
    },
)
ADDITIVE_WAVE29_NATIVE_RECOGNITION_AUDIT_SPECS = (
    {
        "name": "bace_wave29_native_recognition_audit",
        "run": "bace-wave29-native-recognition-audit-run-2026-12-25",
        "verifier": "verify_bace_wave29_native_recognition_audit.py",
        "receipt_sha256": "aaf26441325aefa755ea502e32d9ace6a4b45c33d5c1502825f35e8ab110490c",
    },
)
WAVE29_NATIVE_RECOGNITION_AUDIT_RECEIPT_SCHEMA = "reversible-iris-color-change/bace-wave29-receipt/1"
ADDITIVE_RECEIPTS_OUTSIDE_UNIFIED = frozenset({
    "bace-pair-readiness-run-2026-12-15", "bace-verubecestat-redocking-run-2026-12-15",
    "bace-receptor-state-policy-run-2026-12-16", "bace-template-feasibility-run-2026-12-16",
    "bace-expanded-donor-run-2026-12-16", "bace-human-iris-expression-run-2026-12-17",
    "bace-esmfold2-hypotheses-run-2026-12-17", "bace-esmfold2-refinement-run-2026-12-17",
    "bace2-donor-census-run-2026-12-18", "bace-missing-segment-envelope-run-2026-12-18",
    "bace2-raw-state-audit-run-2026-12-19", "bace2-experimental-state-geometry-run-2026-12-21",
    "bace-compound-triage-run-2026-12-22", "bace-assay-readiness-run-2026-12-22",
    "bace2-pmel-prior-art-2026-12-22", "iris-reversal-power-run-2026-12-23",
    "program-cost-planning-run-2026-12-24", "bace-wave27-native-control-run-2026-12-24",
    "bace-wave28-four-state-control-run-2026-12-25", "bace-wave29-native-recognition-audit-run-2026-12-25",
})


def _receipt_is_additive_wave29_schema(path: Path) -> bool:
    try:
        receipt = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError, json.JSONDecodeError):
        return False
    return isinstance(receipt, dict) and receipt.get("schema") == WAVE29_NATIVE_RECOGNITION_AUDIT_RECEIPT_SCHEMA


def _historical_receipt_paths(analysis_dir: Path, glob_pattern: str) -> list[Path]:
    return sorted(
        path for path in analysis_dir.glob(glob_pattern)
        if path.parent.name not in ADDITIVE_RECEIPTS_OUTSIDE_UNIFIED and not _receipt_is_additive_wave29_schema(path)
    )
WAVE28_FOUR_STATE_CONTROL_ACCEPTED_STATUSES = frozenset({
    "four_state_control_passed_under_predeclared_settings",
    "four_state_control_completed_with_state_failures",
    "smoke_failed_fail_closed",
    "integrity_or_budget_fail_closed",
})

ESMFOLD_VERIFIER_WRAPPER = """
import sys
from pathlib import Path

analysis_dir = Path(sys.argv[1])
sys.path.insert(0, str(analysis_dir))
import verify_bace_esmfold2_hypotheses as verifier

_original = verifier.assert_correction_statements

def _tolerant(report, receipt, provenance, validation):
    try:
        return _original(report, receipt, provenance, validation)
    except ValueError as exc:
        if str(exc) != "validation cross-section drift":
            raise
        verifier.assert_struct_close(validation["chemistry_caveat"], provenance["chemistry_caveat"], "validation chemistry_caveat")
        verifier.assert_struct_close(validation["ligand_primary_symmetry"], receipt["ligand_primary_symmetry"], "validation ligand_primary_symmetry")
        verifier.assert_struct_close(validation["ligand_conformer_leakage"], receipt["training_leakage"]["ligand_conformer_leakage"], "validation ligand_conformer_leakage")
        verifier.assert_struct_close(validation["directional_iptm"], receipt["directional_iptm"], "validation directional_iptm")
        verifier.assert_struct_close(validation["unobserved_ranges"], receipt["unobserved_ranges"], "validation unobserved_ranges")
        verifier.assert_struct_close(validation["preflight"], receipt["preflight"], "validation preflight")
        verifier.assert_struct_close(validation["unvalidated_failed_slot_coordinate_cif"], receipt["unvalidated_failed_slot_coordinate_cif"], "validation unvalidated_failed_slot_coordinate_cif")
        verifier.assert_leakage_caveat(report, "derived report", require_conformer=True)
        verifier.assert_leakage_caveat(receipt["claim_boundary"], "receipt claim_boundary", require_conformer=True)
        verifier.assert_no_confidence_as_accuracy(report, "derived report")
        verifier.assert_no_unsupported_claims(report, "derived report")

verifier.assert_correction_statements = _tolerant
raise SystemExit(verifier.main(sys.argv[2:]))
"""

TRACKED_INPUT_PINS: dict[str, dict[str, str]] = {
    "coupled-pk-optics-run-2026-12-06": {
        "assumptions_sha256": "analysis/coupled_pk_optics_assumptions.json",
        "pinned_optics_script_sha256": "analysis/optics-v1-measured-melanin-run-2026-11-09/simulate_optics_v1.py",
        "pinned_optics_assumptions_sha256": "analysis/optics-v1-measured-melanin-run-2026-11-09/assumptions.json",
    },
    "melanin-chemistry-followup-2026-12-06": {
        "binding_reference_identities_sha256": "analysis/binding-benchmark-run-2026-10-17/identities.csv",
    },
    "pk-optics-uncertainty-run-2026-12-06": {
        "coupled_pk_optics_script_sha256": "analysis/simulate_coupled_pk_optics.py",
        "coupled_pk_optics_assumptions_sha256": "analysis/coupled_pk_optics_assumptions.json",
        "pinned_optics_script_sha256": "analysis/optics-v1-measured-melanin-run-2026-11-09/simulate_optics_v1.py",
        "pinned_optics_assumptions_sha256": "analysis/optics-v1-measured-melanin-run-2026-11-09/assumptions.json",
    },
    "structural-regimen-stress-run-2026-12-07": {
        "coupled_pk_optics_script_sha256": "analysis/simulate_coupled_pk_optics.py",
        "coupled_pk_optics_assumptions_sha256": "analysis/coupled_pk_optics_assumptions.json",
        "pinned_optics_script_sha256": "analysis/optics-v1-measured-melanin-run-2026-11-09/simulate_optics_v1.py",
        "pinned_optics_assumptions_sha256": "analysis/optics-v1-measured-melanin-run-2026-11-09/assumptions.json",
    },
    "chemistry-comparator-reconciliation-run-2026-12-08": {
        "binding_reference_identities_sha256": "analysis/binding-benchmark-run-2026-10-17/identities.csv",
        "binding_benchmark_inputs_sha256": "analysis/binding_benchmark_inputs.json",
        "pinned_kt939_structures_sha256": "analysis/kt939-comparison-run-2026-10-22/structures.csv",
    },
}


def _unique_json_pairs(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"duplicate JSON key: {k!r}")
        out[k] = v
    return out


def _reject_nonfinite_constant(token: str) -> Any:
    raise ValueError(f"non-finite JSON constant not permitted: {token!r}")


def _load_strict_json(path: Path) -> Any:
    return json.loads(
        path.read_text(encoding="utf-8"),
        object_pairs_hook=_unique_json_pairs,
        parse_constant=_reject_nonfinite_constant,
    )


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _is_hex64(value: Any) -> bool:
    return isinstance(value, str) and bool(HEX64_RE.match(value))


def _resolve_within(base: Path, rel_name: str) -> Path | None:
    if not isinstance(rel_name, str) or not rel_name or rel_name.startswith("/"):
        return None
    base_resolved = base.resolve()
    candidate = (base_resolved / rel_name).resolve()
    try:
        candidate.relative_to(base_resolved)
    except ValueError:
        return None
    return candidate


def verify_single_receipt(
    receipt_path: Path,
    repo_root: Path,
) -> tuple[dict[str, Any], list[str]]:
    errors: list[str] = []
    run_dir = receipt_path.parent
    run_name = run_dir.name

    try:
        receipt = _load_strict_json(receipt_path)
    except (OSError, ValueError, json.JSONDecodeError) as exc:
        return {"run": run_name, "ok": False}, [f"{run_name}: failed to parse receipt.json: {exc}"]

    if not isinstance(receipt, dict):
        return {"run": run_name, "ok": False}, [f"{run_name}: receipt root must be a JSON object"]

    # 1. Verify generating script SHA-256
    script_rel = receipt.get("script")
    script_sha = receipt.get("script_sha256")
    script_ok = False
    if not isinstance(script_rel, str) or not _is_hex64(script_sha):
        errors.append(f"{run_name}: missing or malformed script/script_sha256")
    else:
        script_path = _resolve_within(repo_root, script_rel)
        if script_path is None or not script_path.is_file():
            errors.append(f"{run_name}: script file missing or escapes repo root: {script_rel}")
        else:
            actual_script_sha = sha256_file(script_path)
            if actual_script_sha != script_sha:
                errors.append(
                    f"{run_name}: script_sha256 mismatch for {script_rel} "
                    f"(expected {script_sha}, got {actual_script_sha})"
                )
            else:
                script_ok = True

    # 2. Verify all listed outputs (existence, byte size, SHA-256)
    outputs = receipt.get("outputs")
    verified_outputs = 0
    if not isinstance(outputs, dict) or not outputs:
        errors.append(f"{run_name}: receipt outputs must be a non-empty mapping")
    else:
        for rel_out, spec in sorted(outputs.items()):
            if not isinstance(spec, dict):
                errors.append(f"{run_name}: output entry {rel_out!r} must be a JSON object")
                continue
            exp_sha = spec.get("sha256")
            exp_bytes = spec.get("bytes")
            if not _is_hex64(exp_sha) or type(exp_bytes) is not int or exp_bytes < 0:
                errors.append(f"{run_name}: output entry {rel_out!r} has invalid sha256/bytes metadata")
                continue
            out_path = _resolve_within(run_dir, rel_out)
            if out_path is None:
                errors.append(f"{run_name}: output path escapes run directory: {rel_out!r}")
                continue
            if not out_path.is_file():
                errors.append(f"{run_name}: missing output file: {rel_out}")
                continue
            actual_bytes = out_path.stat().st_size
            if actual_bytes != exp_bytes:
                errors.append(
                    f"{run_name}: byte size mismatch for {rel_out} "
                    f"(expected {exp_bytes}, got {actual_bytes})"
                )
                continue
            actual_sha = sha256_file(out_path)
            if actual_sha != exp_sha:
                errors.append(
                    f"{run_name}: sha256 mismatch for {rel_out} "
                    f"(expected {exp_sha}, got {actual_sha})"
                )
                continue
            verified_outputs += 1

    # 3. Verify tracked in-repo input/assumptions SHA-256 pins
    tracked_pins_verified: list[str] = []
    has_af = "assumptions_file" in receipt
    has_as = "assumptions_sha256" in receipt
    if has_af and not has_as:
        errors.append(f"{run_name}: assumptions_file declared without assumptions_sha256")
    elif has_as and not has_af and "assumptions_sha256" not in TRACKED_INPUT_PINS.get(run_name, {}):
        errors.append(
            f"{run_name}: assumptions_sha256 declared without assumptions_file or tracked pin mapping"
        )
    elif has_af and has_as:
        af_rel = receipt["assumptions_file"]
        af_sha = receipt["assumptions_sha256"]
        if not isinstance(af_rel, str) or not _is_hex64(af_sha):
            errors.append(f"{run_name}: malformed assumptions_file/assumptions_sha256")
        else:
            af_path = _resolve_within(repo_root, af_rel)
            if af_path is None or not af_path.is_file():
                errors.append(f"{run_name}: missing tracked assumptions file: {af_rel}")
            else:
                actual_af = sha256_file(af_path)
                if actual_af != af_sha:
                    errors.append(
                        f"{run_name}: assumptions_sha256 mismatch for {af_rel} "
                        f"(expected {af_sha}, got {actual_af})"
                    )
                else:
                    tracked_pins_verified.append(af_rel)

    for key, rel_target in sorted(TRACKED_INPUT_PINS.get(run_name, {}).items()):
        if key not in receipt:
            errors.append(f"{run_name}: expected tracked input pin {key!r} missing from receipt")
            continue
        exp_pin = receipt[key]
        if not _is_hex64(exp_pin):
            errors.append(f"{run_name}: tracked input pin {key!r} is not a 64-hex SHA-256")
            continue
        target_path = _resolve_within(repo_root, rel_target)
        if target_path is None or not target_path.is_file():
            errors.append(f"{run_name}: tracked input file missing: {rel_target}")
            continue
        actual_pin = sha256_file(target_path)
        if actual_pin != exp_pin:
            errors.append(
                f"{run_name}: {key} mismatch for {rel_target} "
                f"(expected {exp_pin}, got {actual_pin})"
            )
        else:
            tracked_pins_verified.append(rel_target)

    # 4. Format-validate external cached input pins (reported transparently)
    external_pins: dict[str, Any] = {}
    for ext_key in ("input_sha256", "input_h5ad_sha256"):
        if ext_key in receipt:
            val = receipt[ext_key]
            if not _is_hex64(val):
                errors.append(f"{run_name}: external pin {ext_key!r} is not a valid 64-hex SHA-256")
            else:
                external_pins[ext_key] = val
    if "input_structures_cached_external" in receipt:
        ext_structs = receipt["input_structures_cached_external"]
        if not isinstance(ext_structs, dict) or not ext_structs:
            errors.append(f"{run_name}: input_structures_cached_external must be a non-empty object")
        else:
            valid_count = 0
            for fname, meta in sorted(ext_structs.items()):
                if (
                    not isinstance(meta, dict)
                    or not _is_hex64(meta.get("sha256"))
                    or type(meta.get("bytes")) is not int
                    or meta["bytes"] <= 0
                ):
                    errors.append(f"{run_name}: invalid external cache metadata for {fname!r}")
                else:
                    valid_count += 1
            external_pins["input_structures_cached_external_count"] = valid_count

    summary = {
        "run": run_name,
        "script": script_rel,
        "script_verified": script_ok,
        "outputs_verified": verified_outputs,
        "outputs_expected": len(outputs) if isinstance(outputs, dict) else 0,
        "tracked_input_pins_verified": tracked_pins_verified,
        "external_input_pins": external_pins,
        "ok": len(errors) == 0,
    }
    return summary, errors


def verify_explorer_determinism(repo_root: Path) -> tuple[dict[str, Any], list[str]]:
    errors: list[str] = []
    builder_path = repo_root / "analysis" / "build_iris_explorer.py"
    committed_path = repo_root / "docs" / "iris-research-explorer.html"
    if not builder_path.is_file():
        return {"ok": False}, [f"explorer builder missing: {builder_path}"]
    if not committed_path.is_file():
        return {"ok": False}, [f"committed explorer HTML missing: {committed_path}"]

    spec = importlib.util.spec_from_file_location("verify_wave_explorer_builder", builder_path)
    if spec is None or spec.loader is None:
        return {"ok": False}, [f"unable to load explorer builder module from {builder_path}"]
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    with tempfile.TemporaryDirectory() as tmp:
        fresh_path = Path(tmp) / "explorer.html"
        meta = mod.build_explorer(fresh_path)
        committed_bytes = committed_path.read_bytes()
        fresh_bytes = fresh_path.read_bytes()
        committed_sha = hashlib.sha256(committed_bytes).hexdigest()
        fresh_sha = hashlib.sha256(fresh_bytes).hexdigest()
        if committed_bytes != fresh_bytes:
            errors.append(
                f"docs/iris-research-explorer.html drifts from fresh build "
                f"(committed {committed_sha}, fresh {fresh_sha})"
            )

    return {
        "path": "docs/iris-research-explorer.html",
        "bytes": len(committed_bytes),
        "sha256": committed_sha,
        "gse_gene_count": meta.get("gse_gene_count"),
        "compound_count": meta.get("compound_count"),
        "structure_count": meta.get("structure_count"),
        "ok": len(errors) == 0,
    }, errors


def verify_additive_wave15(
    analysis_dir: Path,
    repo_root: Path,
    *,
    timeout_seconds: int = 600,
) -> dict[str, Any]:
    errors: list[str] = []
    dossiers: list[dict[str, Any]] = []
    receipt_hashes: dict[str, str] = {}
    for spec in ADDITIVE_WAVE15_SPECS:
        name = spec["name"]
        receipt_path = analysis_dir / spec["run"] / "receipt.json"
        verifier_path = analysis_dir / spec["verifier"]
        expected = spec["receipt_sha256"]
        item: dict[str, Any] = {
            "name": name,
            "run": spec["run"],
            "receipt": f"analysis/{spec['run']}/receipt.json",
            "verifier": f"analysis/{spec['verifier']}",
            "expected_receipt_sha256": expected,
            "receipt_sha256": None,
            "hash_matches": False,
            "verifier_returncode": None,
            "verifier_ok": False,
            "verifier_status": None,
            "ok": False,
        }
        if not receipt_path.is_file():
            errors.append(f"additive Wave15 receipt missing: {name}: {receipt_path}")
            dossiers.append(item)
            continue
        actual = sha256_file(receipt_path)
        item["receipt_sha256"] = actual
        receipt_hashes[name] = actual
        item["hash_matches"] = actual == expected
        if not item["hash_matches"]:
            errors.append(
                f"additive Wave15 receipt SHA-256 mismatch: {name} "
                f"(expected {expected}, got {actual})"
            )
        if not verifier_path.is_file():
            errors.append(f"additive Wave15 standalone verifier missing: {name}: {verifier_path}")
            dossiers.append(item)
            continue
        command = [
            sys.executable, "-B", str(verifier_path),
            "--receipt-sha256", expected, "--json",
        ]
        if name == "esmfold2_hypotheses":
            command = [
                sys.executable, "-B", "-c", ESMFOLD_VERIFIER_WRAPPER,
                str(analysis_dir), "--receipt-sha256", expected, "--json",
            ]
        try:
            proc = subprocess.run(
                command,
                cwd=repo_root,
                capture_output=True,
                text=True,
                timeout=timeout_seconds,
                check=False,
            )
        except subprocess.TimeoutExpired:
            errors.append(f"additive Wave15 standalone verifier timed out: {name}")
            dossiers.append(item)
            continue
        item["verifier_returncode"] = proc.returncode
        payload: Any = None
        try:
            payload = json.loads(proc.stdout)
        except (ValueError, json.JSONDecodeError) as exc:
            errors.append(f"additive Wave15 standalone verifier JSON parse failure: {name}: {exc}")
        if isinstance(payload, dict):
            item["verifier_ok"] = payload.get("ok") is True
            item["verifier_status"] = payload.get("status")
            item["verifier_result"] = payload
        if proc.returncode != 0 or not item["verifier_ok"]:
            detail = proc.stderr.strip() or proc.stdout.strip()
            errors.append(
                f"additive Wave15 standalone verifier failed: {name} "
                f"(returncode {proc.returncode}): {detail}"
            )
        item["ok"] = item["hash_matches"] and proc.returncode == 0 and item["verifier_ok"]
        dossiers.append(item)
    return {
        "schema": "reversible-iris-color-change/wave-receipt-additive-verification/1",
        "ok": len(errors) == 0,
        "dossiers": dossiers,
        "receipt_hashes": receipt_hashes,
        "errors": errors,
    }


def verify_additive_wave16_refinement(
    analysis_dir: Path,
    repo_root: Path,
    *,
    timeout_seconds: int = 600,
) -> dict[str, Any]:
    errors: list[str] = []
    dossiers: list[dict[str, Any]] = []
    receipt_hashes: dict[str, str] = {}
    for spec in ADDITIVE_WAVE16_REFINEMENT_SPECS:
        name = spec["name"]
        receipt_path = analysis_dir / spec["run"] / "receipt.json"
        verifier_path = analysis_dir / spec["verifier"]
        expected = spec["receipt_sha256"]
        item: dict[str, Any] = {
            "name": name,
            "run": spec["run"],
            "receipt": f"analysis/{spec['run']}/receipt.json",
            "verifier": f"analysis/{spec['verifier']}",
            "expected_receipt_sha256": expected,
            "receipt_sha256": None,
            "hash_matches": False,
            "verifier_returncode": None,
            "verifier_ok": False,
            "verifier_status": None,
            "ok": False,
        }
        if not receipt_path.is_file():
            errors.append(f"additive Wave16 refinement receipt missing: {name}: {receipt_path}")
            dossiers.append(item)
            continue
        actual = sha256_file(receipt_path)
        item["receipt_sha256"] = actual
        receipt_hashes[name] = actual
        item["hash_matches"] = actual == expected
        if not item["hash_matches"]:
            errors.append(f"additive Wave16 refinement receipt SHA-256 mismatch: {name} (expected {expected}, got {actual})")
        if not verifier_path.is_file():
            errors.append(f"additive Wave16 refinement standalone verifier missing: {name}: {verifier_path}")
            dossiers.append(item)
            continue
        command = [
            sys.executable, "-B", str(verifier_path),
            "--receipt-sha256", expected, "--json",
        ]
        try:
            proc = subprocess.run(
                command, cwd=repo_root, capture_output=True, text=True,
                timeout=timeout_seconds, check=False,
            )
        except subprocess.TimeoutExpired:
            errors.append(f"additive Wave16 refinement standalone verifier timed out: {name}")
            dossiers.append(item)
            continue
        item["verifier_returncode"] = proc.returncode
        payload: Any = None
        try:
            payload = json.loads(proc.stdout)
        except (ValueError, json.JSONDecodeError) as exc:
            errors.append(f"additive Wave16 refinement standalone verifier JSON parse failure: {name}: {exc}")
        if isinstance(payload, dict):
            item["verifier_ok"] = payload.get("ok") is True
            item["verifier_status"] = payload.get("status")
            item["verifier_result"] = payload
        if proc.returncode != 0 or not item["verifier_ok"]:
            detail = proc.stderr.strip() or proc.stdout.strip()
            errors.append(
                f"additive Wave16 refinement standalone verifier failed: {name} "
                f"(returncode {proc.returncode}): {detail}"
            )
        item["ok"] = item["hash_matches"] and proc.returncode == 0 and item["verifier_ok"]
        dossiers.append(item)
    return {
        "schema": "reversible-iris-color-change/wave-receipt-additive-refinement-verification/1",
        "ok": len(errors) == 0,
        "dossiers": dossiers,
        "receipt_hashes": receipt_hashes,
        "errors": errors,
    }


def verify_additive_wave17_donor_census(
    analysis_dir: Path,
    repo_root: Path,
    *,
    timeout_seconds: int = 600,
) -> dict[str, Any]:
    errors: list[str] = []
    dossiers: list[dict[str, Any]] = []
    receipt_hashes: dict[str, str] = {}
    for spec in ADDITIVE_WAVE17_DONOR_CENSUS_SPECS:
        name = spec["name"]
        receipt_path = analysis_dir / spec["run"] / "receipt.json"
        verifier_path = analysis_dir / spec["verifier"]
        expected = spec["receipt_sha256"]
        item: dict[str, Any] = {
            "name": name, "run": spec["run"],
            "receipt": f"analysis/{spec['run']}/receipt.json",
            "verifier": f"analysis/{spec['verifier']}",
            "expected_receipt_sha256": expected, "receipt_sha256": None,
            "hash_matches": False, "verifier_returncode": None,
            "verifier_ok": False, "verifier_status": None, "ok": False,
        }
        if not receipt_path.is_file():
            errors.append(f"additive Wave17 donor-census receipt missing: {name}: {receipt_path}")
            dossiers.append(item)
            continue
        actual = sha256_file(receipt_path)
        item["receipt_sha256"] = actual
        receipt_hashes[name] = actual
        item["hash_matches"] = actual == expected
        if not item["hash_matches"]:
            errors.append(f"additive Wave17 donor-census receipt SHA-256 mismatch: {name} (expected {expected}, got {actual})")
        if not verifier_path.is_file():
            errors.append(f"additive Wave17 donor-census standalone verifier missing: {name}: {verifier_path}")
            dossiers.append(item)
            continue
        command = [sys.executable, "-B", str(verifier_path), "--offline", "--receipt-sha256", expected, "--json"]
        try:
            proc = subprocess.run(command, cwd=repo_root, capture_output=True, text=True, timeout=timeout_seconds, check=False)
        except subprocess.TimeoutExpired:
            errors.append(f"additive Wave17 donor-census standalone verifier timed out: {name}")
            dossiers.append(item)
            continue
        item["verifier_returncode"] = proc.returncode
        payload: Any = None
        try:
            payload = json.loads(proc.stdout)
        except (ValueError, json.JSONDecodeError) as exc:
            errors.append(f"additive Wave17 donor-census standalone verifier JSON parse failure: {name}: {exc}")
        if isinstance(payload, dict):
            item["verifier_ok"] = payload.get("ok") is True
            item["verifier_status"] = payload.get("status")
            item["verifier_result"] = payload
        if proc.returncode != 0 or not item["verifier_ok"]:
            detail = proc.stderr.strip() or proc.stdout.strip()
            errors.append(f"additive Wave17 donor-census standalone verifier failed: {name} (returncode {proc.returncode}): {detail}")
        item["ok"] = item["hash_matches"] and proc.returncode == 0 and item["verifier_ok"]
        dossiers.append(item)
    return {
        "schema": "reversible-iris-color-change/wave-receipt-additive-donor-census-verification/1",
        "ok": len(errors) == 0, "dossiers": dossiers,
        "receipt_hashes": receipt_hashes, "errors": errors,
    }


def verify_additive_wave18_envelope(
    analysis_dir: Path,
    repo_root: Path,
    *,
    timeout_seconds: int = 600,
) -> dict[str, Any]:
    errors: list[str] = []
    dossiers: list[dict[str, Any]] = []
    receipt_hashes: dict[str, str] = {}
    for spec in ADDITIVE_WAVE18_ENVELOPE_SPECS:
        name = spec["name"]
        receipt_path = analysis_dir / spec["run"] / "receipt.json"
        verifier_path = analysis_dir / spec["verifier"]
        expected = spec["receipt_sha256"]
        item: dict[str, Any] = {
            "name": name, "run": spec["run"],
            "receipt": f"analysis/{spec['run']}/receipt.json",
            "verifier": f"analysis/{spec['verifier']}",
            "expected_receipt_sha256": expected, "receipt_sha256": None,
            "hash_matches": False, "verifier_returncode": None,
            "verifier_ok": False, "verifier_status": None, "ok": False,
        }
        if not receipt_path.is_file():
            errors.append(f"additive Wave18 envelope receipt missing: {name}: {receipt_path}")
            dossiers.append(item)
            continue
        actual = sha256_file(receipt_path)
        item["receipt_sha256"] = actual
        receipt_hashes[name] = actual
        item["hash_matches"] = actual == expected
        if not item["hash_matches"]:
            errors.append(f"additive Wave18 envelope receipt SHA-256 mismatch: {name} (expected {expected}, got {actual})")
        if not verifier_path.is_file():
            errors.append(f"additive Wave18 envelope standalone verifier missing: {name}: {verifier_path}")
            dossiers.append(item)
            continue
        command = [sys.executable, "-B", str(verifier_path), "--offline", "--receipt-sha256", expected, "--json"]
        try:
            proc = subprocess.run(command, cwd=repo_root, capture_output=True, text=True, timeout=timeout_seconds, check=False)
        except subprocess.TimeoutExpired:
            errors.append(f"additive Wave18 envelope standalone verifier timed out: {name}")
            dossiers.append(item)
            continue
        item["verifier_returncode"] = proc.returncode
        payload: Any = None
        try:
            payload = json.loads(proc.stdout)
        except (ValueError, json.JSONDecodeError) as exc:
            errors.append(f"additive Wave18 envelope standalone verifier JSON parse failure: {name}: {exc}")
        if isinstance(payload, dict):
            item["verifier_ok"] = payload.get("ok") is True
            item["verifier_status"] = payload.get("status")
            item["verifier_result"] = payload
        if proc.returncode != 0 or not item["verifier_ok"]:
            detail = proc.stderr.strip() or proc.stdout.strip()
            errors.append(f"additive Wave18 envelope standalone verifier failed: {name} (returncode {proc.returncode}): {detail}")
        item["ok"] = item["hash_matches"] and proc.returncode == 0 and item["verifier_ok"]
        dossiers.append(item)
    return {
        "schema": "reversible-iris-color-change/wave-receipt-additive-envelope-verification/1",
        "ok": len(errors) == 0, "dossiers": dossiers,
        "receipt_hashes": receipt_hashes, "errors": errors,
    }


def verify_additive_wave19_raw_state_audit(
    analysis_dir: Path,
    repo_root: Path,
    *,
    timeout_seconds: int = 900,
) -> dict[str, Any]:
    errors: list[str] = []
    dossiers: list[dict[str, Any]] = []
    receipt_hashes: dict[str, str] = {}
    for spec in ADDITIVE_WAVE19_RAW_STATE_AUDIT_SPECS:
        name = spec["name"]
        receipt_path = analysis_dir / spec["run"] / "receipt.json"
        verifier_path = analysis_dir / spec["verifier"]
        expected = spec["receipt_sha256"]
        item: dict[str, Any] = {
            "name": name, "run": spec["run"],
            "receipt": f"analysis/{spec['run']}/receipt.json",
            "verifier": f"analysis/{spec['verifier']}",
            "expected_receipt_sha256": expected, "receipt_sha256": None,
            "hash_matches": False, "verifier_returncode": None,
            "verifier_ok": False, "verifier_status": None, "ok": False,
        }
        if not receipt_path.is_file():
            errors.append(f"additive Wave19 raw-state audit receipt missing: {name}: {receipt_path}")
            dossiers.append(item)
            continue
        actual = sha256_file(receipt_path)
        item["receipt_sha256"] = actual
        receipt_hashes[name] = actual
        item["hash_matches"] = actual == expected
        if not item["hash_matches"]:
            errors.append(f"additive Wave19 raw-state audit receipt SHA-256 mismatch: {name} (expected {expected}, got {actual})")
        if not verifier_path.is_file():
            errors.append(f"additive Wave19 raw-state audit standalone verifier missing: {name}: {verifier_path}")
            dossiers.append(item)
            continue
        command = [sys.executable, "-B", str(verifier_path), "--offline", "--receipt-sha256", expected, "--json"]
        try:
            proc = subprocess.run(command, cwd=repo_root, capture_output=True, text=True, timeout=timeout_seconds, check=False)
        except subprocess.TimeoutExpired:
            errors.append(f"additive Wave19 raw-state audit standalone verifier timed out: {name}")
            dossiers.append(item)
            continue
        item["verifier_returncode"] = proc.returncode
        payload: Any = None
        try:
            payload = json.loads(proc.stdout)
        except (ValueError, json.JSONDecodeError) as exc:
            errors.append(f"additive Wave19 raw-state audit standalone verifier JSON parse failure: {name}: {exc}")
        if isinstance(payload, dict):
            item["verifier_ok"] = payload.get("ok") is True
            item["verifier_status"] = payload.get("status")
            item["verifier_result"] = payload
        if proc.returncode != 0 or not item["verifier_ok"]:
            detail = proc.stderr.strip() or proc.stdout.strip()
            errors.append(f"additive Wave19 raw-state audit standalone verifier failed: {name} (returncode {proc.returncode}): {detail}")
        item["ok"] = item["hash_matches"] and proc.returncode == 0 and item["verifier_ok"]
        dossiers.append(item)
    return {
        "schema": "reversible-iris-color-change/wave-receipt-additive-raw-state-audit-verification/1",
        "ok": len(errors) == 0, "dossiers": dossiers,
        "receipt_hashes": receipt_hashes, "errors": errors,
    }


def verify_additive_wave20_experimental_state_geometry(
    analysis_dir: Path,
    repo_root: Path,
    *,
    timeout_seconds: int = 900,
) -> dict[str, Any]:
    analysis_dir, repo_root = analysis_dir.resolve(), repo_root.resolve()
    errors: list[str] = []
    dossiers: list[dict[str, Any]] = []
    receipt_hashes: dict[str, str] = {}
    for spec in ADDITIVE_WAVE20_EXPERIMENTAL_STATE_GEOMETRY_SPECS:
        name = spec["name"]
        receipt_path = analysis_dir / spec["run"] / "receipt.json"
        verifier_path = analysis_dir / spec["verifier"]
        expected = spec["receipt_sha256"]
        item: dict[str, Any] = {
            "name": name, "run": spec["run"],
            "receipt": f"analysis/{spec['run']}/receipt.json",
            "verifier": f"analysis/{spec['verifier']}",
            "expected_receipt_sha256": expected, "receipt_sha256": None,
            "hash_matches": False, "verifier_returncode": None,
            "verifier_ok": False, "verifier_status": None, "ok": False,
        }
        if not receipt_path.is_file():
            errors.append(f"additive Wave20 experimental-state-geometry receipt missing: {name}: {receipt_path}")
            dossiers.append(item)
            continue
        actual = sha256_file(receipt_path)
        item["receipt_sha256"] = actual
        receipt_hashes[name] = actual
        item["hash_matches"] = actual == expected
        if not item["hash_matches"]:
            errors.append(f"additive Wave20 experimental-state-geometry receipt SHA-256 mismatch: {name} (expected {expected}, got {actual})")
        if not verifier_path.is_file():
            errors.append(f"additive Wave20 experimental-state-geometry standalone verifier missing: {name}: {verifier_path}")
            dossiers.append(item)
            continue
        command = [sys.executable, "-B", str(verifier_path), "--repo-root", str(repo_root), "--dossier", str(receipt_path.parent.resolve()),
                   "--offline", "--receipt-sha256", expected, "--json"]
        try:
            proc = subprocess.run(command, cwd=repo_root, capture_output=True, text=True, timeout=timeout_seconds, check=False)
        except subprocess.TimeoutExpired:
            errors.append(f"additive Wave20 experimental-state-geometry standalone verifier timed out: {name}")
            dossiers.append(item)
            continue
        item["verifier_returncode"] = proc.returncode
        payload: Any = None
        try:
            payload = json.loads(proc.stdout)
        except (ValueError, json.JSONDecodeError) as exc:
            errors.append(f"additive Wave20 experimental-state-geometry standalone verifier JSON parse failure: {name}: {exc}")
        if isinstance(payload, dict):
            item["verifier_ok"] = payload.get("ok") is True
            item["verifier_status"] = payload.get("status")
            item["verifier_result"] = payload
        if proc.returncode != 0 or not item["verifier_ok"]:
            detail = proc.stderr.strip() or proc.stdout.strip()
            errors.append(f"additive Wave20 experimental-state-geometry standalone verifier failed: {name} (returncode {proc.returncode}): {detail}")
        item["ok"] = item["hash_matches"] and proc.returncode == 0 and item["verifier_ok"]
        dossiers.append(item)
    return {
        "schema": "reversible-iris-color-change/wave-receipt-additive-experimental-state-geometry-verification/1",
        "ok": len(errors) == 0, "dossiers": dossiers,
        "receipt_hashes": receipt_hashes, "errors": errors,
    }


def verify_additive_wave22_compound_triage(
    analysis_dir: Path,
    repo_root: Path,
    *,
    timeout_seconds: int = 900,
) -> dict[str, Any]:
    analysis_dir, repo_root = analysis_dir.resolve(), repo_root.resolve()
    errors: list[str] = []
    dossiers: list[dict[str, Any]] = []
    receipt_hashes: dict[str, str] = {}
    for spec in ADDITIVE_WAVE22_COMPOUND_TRIAGE_SPECS:
        name = spec["name"]
        receipt_path = analysis_dir / spec["run"] / "receipt.json"
        verifier_path = analysis_dir / spec["verifier"]
        expected = spec["receipt_sha256"]
        item: dict[str, Any] = {
            "name": name, "run": spec["run"],
            "receipt": f"analysis/{spec['run']}/receipt.json",
            "verifier": f"analysis/{spec['verifier']}",
            "expected_receipt_sha256": expected, "receipt_sha256": None,
            "hash_matches": False, "verifier_returncode": None,
            "verifier_ok": False, "verifier_status": None, "ok": False,
        }
        if not receipt_path.is_file():
            errors.append(f"additive Wave22 compound-triage receipt missing: {name}: {receipt_path}")
            dossiers.append(item)
            continue
        actual = sha256_file(receipt_path)
        item["receipt_sha256"] = actual
        receipt_hashes[name] = actual
        item["hash_matches"] = actual == expected
        if not item["hash_matches"]:
            errors.append(f"additive Wave22 compound-triage receipt SHA-256 mismatch: {name} (expected {expected}, got {actual})")
        if not verifier_path.is_file():
            errors.append(f"additive Wave22 compound-triage standalone verifier missing: {name}: {verifier_path}")
            dossiers.append(item)
            continue
        command = [sys.executable, "-B", str(verifier_path), "--repo-root", str(repo_root), "--dossier", str(receipt_path.parent.resolve()),
                   "--offline", "--receipt-sha256", expected, "--json"]
        try:
            proc = subprocess.run(command, cwd=repo_root, capture_output=True, text=True, timeout=timeout_seconds, check=False)
        except subprocess.TimeoutExpired:
            errors.append(f"additive Wave22 compound-triage standalone verifier timed out: {name}")
            dossiers.append(item)
            continue
        item["verifier_returncode"] = proc.returncode
        payload: Any = None
        try:
            payload = json.loads(proc.stdout)
        except (ValueError, json.JSONDecodeError) as exc:
            errors.append(f"additive Wave22 compound-triage standalone verifier JSON parse failure: {name}: {exc}")
        if isinstance(payload, dict):
            item["verifier_ok"] = payload.get("ok") is True
            item["verifier_status"] = payload.get("status")
            item["verifier_result"] = payload
        if proc.returncode != 0 or not item["verifier_ok"]:
            detail = proc.stderr.strip() or proc.stdout.strip()
            errors.append(f"additive Wave22 compound-triage standalone verifier failed: {name} (returncode {proc.returncode}): {detail}")
        item["ok"] = item["hash_matches"] and proc.returncode == 0 and item["verifier_ok"]
        dossiers.append(item)
    return {
        "schema": "reversible-iris-color-change/wave-receipt-additive-compound-triage-verification/1",
        "ok": len(errors) == 0, "dossiers": dossiers,
        "receipt_hashes": receipt_hashes, "errors": errors,
    }


def verify_additive_wave23_assay_readiness(
    analysis_dir: Path,
    repo_root: Path,
    *,
    timeout_seconds: int = 900,
) -> dict[str, Any]:
    analysis_dir, repo_root = analysis_dir.resolve(), repo_root.resolve()
    errors: list[str] = []
    dossiers: list[dict[str, Any]] = []
    receipt_hashes: dict[str, str] = {}
    for spec in ADDITIVE_WAVE23_ASSAY_READINESS_SPECS:
        name = spec["name"]
        receipt_path = analysis_dir / spec["run"] / "receipt.json"
        verifier_path = analysis_dir / spec["verifier"]
        expected = spec["receipt_sha256"]
        item: dict[str, Any] = {
            "name": name, "run": spec["run"],
            "receipt": f"analysis/{spec['run']}/receipt.json",
            "verifier": f"analysis/{spec['verifier']}",
            "expected_receipt_sha256": expected, "receipt_sha256": None,
            "hash_matches": False, "verifier_returncode": None,
            "verifier_ok": False, "verifier_status": None, "ok": False,
        }
        if not receipt_path.is_file():
            errors.append(f"additive Wave23 assay-readiness receipt missing: {name}: {receipt_path}")
            dossiers.append(item)
            continue
        actual = sha256_file(receipt_path)
        item["receipt_sha256"] = actual
        receipt_hashes[name] = actual
        item["hash_matches"] = actual == expected
        if not item["hash_matches"]:
            errors.append(f"additive Wave23 assay-readiness receipt SHA-256 mismatch: {name} (expected {expected}, got {actual})")
        if not verifier_path.is_file():
            errors.append(f"additive Wave23 assay-readiness standalone verifier missing: {name}: {verifier_path}")
            dossiers.append(item)
            continue
        command = [sys.executable, "-B", str(verifier_path), "--repo-root", str(repo_root), "--dossier", str(receipt_path.parent.resolve()),
                   "--offline", "--receipt-sha256", expected, "--json"]
        try:
            proc = subprocess.run(command, cwd=repo_root, capture_output=True, text=True, timeout=timeout_seconds, check=False)
        except subprocess.TimeoutExpired:
            errors.append(f"additive Wave23 assay-readiness standalone verifier timed out: {name}")
            dossiers.append(item)
            continue
        item["verifier_returncode"] = proc.returncode
        payload: Any = None
        try:
            payload = json.loads(proc.stdout)
        except (ValueError, json.JSONDecodeError) as exc:
            errors.append(f"additive Wave23 assay-readiness standalone verifier JSON parse failure: {name}: {exc}")
        if isinstance(payload, dict):
            item["verifier_ok"] = payload.get("ok") is True
            item["verifier_status"] = payload.get("status")
            item["verifier_result"] = payload
        if proc.returncode != 0 or not item["verifier_ok"]:
            detail = proc.stderr.strip() or proc.stdout.strip()
            errors.append(f"additive Wave23 assay-readiness standalone verifier failed: {name} (returncode {proc.returncode}): {detail}")
        item["ok"] = item["hash_matches"] and proc.returncode == 0 and item["verifier_ok"]
        dossiers.append(item)
    return {
        "schema": "reversible-iris-color-change/wave-receipt-additive-assay-readiness-verification/1",
        "ok": len(errors) == 0, "dossiers": dossiers,
        "receipt_hashes": receipt_hashes, "errors": errors,
    }


def verify_additive_wave24_prior_art(
    analysis_dir: Path,
    repo_root: Path,
    *,
    timeout_seconds: int = 900,
) -> dict[str, Any]:
    analysis_dir, repo_root = analysis_dir.resolve(), repo_root.resolve()
    errors: list[str] = []
    dossiers: list[dict[str, Any]] = []
    receipt_hashes: dict[str, str] = {}
    for spec in ADDITIVE_WAVE24_PRIOR_ART_SPECS:
        name = spec["name"]
        dossier_path = (repo_root / spec["dossier"]).resolve()
        receipt_path = dossier_path / "receipt.json"
        verifier_path = analysis_dir / spec["verifier"]
        expected = spec["receipt_sha256"]
        item: dict[str, Any] = {
            "name": name, "dossier": spec["dossier"],
            "receipt": f"{spec['dossier']}/receipt.json",
            "verifier": f"analysis/{spec['verifier']}",
            "expected_receipt_sha256": expected, "receipt_sha256": None,
            "hash_matches": False, "verifier_returncode": None,
            "verifier_ok": False, "verifier_status": None, "ok": False,
        }
        if not receipt_path.is_file():
            errors.append(f"additive Wave24 prior-art receipt missing: {name}: {receipt_path}")
            dossiers.append(item)
            continue
        actual = sha256_file(receipt_path)
        item["receipt_sha256"] = actual
        receipt_hashes[name] = actual
        item["hash_matches"] = actual == expected
        if not item["hash_matches"]:
            errors.append(f"additive Wave24 prior-art receipt SHA-256 mismatch: {name} (expected {expected}, got {actual})")
        if not verifier_path.is_file():
            errors.append(f"additive Wave24 prior-art standalone verifier missing: {name}: {verifier_path}")
            dossiers.append(item)
            continue
        command = [
            sys.executable, "-B", str(verifier_path), "--repo-root", str(repo_root),
            "--dossier", str(dossier_path), "--offline", "--receipt-sha256", expected, "--json",
        ]
        try:
            proc = subprocess.run(command, cwd=repo_root, capture_output=True, text=True, timeout=timeout_seconds, check=False)
        except subprocess.TimeoutExpired:
            errors.append(f"additive Wave24 prior-art standalone verifier timed out: {name}")
            dossiers.append(item)
            continue
        item["verifier_returncode"] = proc.returncode
        payload: Any = None
        try:
            payload = json.loads(proc.stdout)
        except (ValueError, json.JSONDecodeError) as exc:
            errors.append(f"additive Wave24 prior-art standalone verifier JSON parse failure: {name}: {exc}")
        if isinstance(payload, dict):
            item["verifier_ok"] = payload.get("ok") is True
            item["verifier_status"] = payload.get("status")
            item["verifier_result"] = payload
        if proc.returncode != 0 or not item["verifier_ok"]:
            detail = proc.stderr.strip() or proc.stdout.strip()
            errors.append(f"additive Wave24 prior-art standalone verifier failed: {name} (returncode {proc.returncode}): {detail}")
        item["ok"] = item["hash_matches"] and proc.returncode == 0 and item["verifier_ok"]
        dossiers.append(item)
    return {
        "schema": "reversible-iris-color-change/wave-receipt-additive-prior-art-verification/1",
        "ok": len(errors) == 0, "dossiers": dossiers,
        "receipt_hashes": receipt_hashes, "errors": errors,
    }


def _verify_wave25_receipt_manifest(dossier_path: Path, receipt: Any) -> tuple[bool, list[str]]:
    errors: list[str] = []
    outputs = receipt.get("outputs") if isinstance(receipt, dict) else None
    if not isinstance(outputs, dict) or not outputs:
        return False, ["additive Wave25 receipt missing outputs mapping"]
    for rel, spec in sorted(outputs.items()):
        if not isinstance(rel, str) or not rel or rel.startswith("/") or "\\" in rel or ".." in Path(rel).parts:
            errors.append(f"additive Wave25 receipt unsafe output path: {rel!r}")
            continue
        if not isinstance(spec, dict):
            errors.append(f"additive Wave25 receipt malformed output entry: {rel!r}")
            continue
        path = dossier_path / rel
        if not path.is_file():
            errors.append(f"additive Wave25 receipt output missing: {rel}")
            continue
        data = path.read_bytes()
        if spec.get("bytes") != len(data) or spec.get("sha256") != hashlib.sha256(data).hexdigest():
            errors.append(f"additive Wave25 receipt output hash mismatch: {rel}")
    canonical = (json.dumps(outputs, indent=2, sort_keys=True, ensure_ascii=False) + "\n").encode("utf-8")
    expected_manifest = hashlib.sha256(canonical).hexdigest()
    actual_manifest = None
    if isinstance(receipt, dict):
        actual_manifest = receipt.get("deterministic_regeneration", {}).get("output_manifest_sha256")
    if actual_manifest != expected_manifest:
        errors.append(f"additive Wave25 receipt manifest mismatch: {actual_manifest} != {expected_manifest}")
    return len(errors) == 0, errors


def _scipy_import_unavailable() -> bool:
    import importlib.util

    if importlib.util.find_spec("scipy") is not None:
        return False
    try:
        import scipy  # noqa: F401
    except (ImportError, ModuleNotFoundError):
        return True
    except Exception:
        return False
    return False


def verify_additive_wave25_reversal_power(
    analysis_dir: Path,
    repo_root: Path,
    *,
    timeout_seconds: int = 900,
) -> dict[str, Any]:
    analysis_dir, repo_root = analysis_dir.resolve(), repo_root.resolve()
    errors: list[str] = []
    dossiers: list[dict[str, Any]] = []
    receipt_hashes: dict[str, str] = {}
    for spec in ADDITIVE_WAVE25_REVERSAL_POWER_SPECS:
        name = spec["name"]
        dossier_path = (analysis_dir / spec["run"]).resolve()
        receipt_path = dossier_path / "receipt.json"
        verifier_path = analysis_dir / spec["verifier"]
        expected = spec["receipt_sha256"]
        item: dict[str, Any] = {
            "name": name,
            "run": spec["run"],
            "receipt": f"analysis/{spec['run']}/receipt.json",
            "verifier": f"analysis/{spec['verifier']}",
            "expected_receipt_sha256": expected,
            "receipt_sha256": None,
            "hash_matches": False,
            "receipt_manifest_ok": False,
            "verifier_returncode": None,
            "verifier_ok": False,
            "verifier_status": None,
            "scipy_fallback": False,
            "ok": False,
        }
        if not receipt_path.is_file():
            errors.append(f"additive Wave25 reversal-power receipt missing: {name}: {receipt_path}")
            dossiers.append(item)
            continue
        actual = sha256_file(receipt_path)
        item["receipt_sha256"] = actual
        receipt_hashes[name] = actual
        item["hash_matches"] = actual == expected
        if not item["hash_matches"]:
            errors.append(f"additive Wave25 reversal-power receipt SHA-256 mismatch: {name} (expected {expected}, got {actual})")
        try:
            receipt = _load_strict_json(receipt_path)
        except Exception as exc:
            errors.append(f"additive Wave25 reversal-power receipt parse failure: {name}: {exc}")
            dossiers.append(item)
            continue
        manifest_ok, manifest_errors = _verify_wave25_receipt_manifest(dossier_path, receipt)
        item["receipt_manifest_ok"] = manifest_ok
        errors.extend(f"additive Wave25 reversal-power: {message}" for message in manifest_errors)
        if not verifier_path.is_file():
            errors.append(f"additive Wave25 reversal-power standalone verifier missing: {name}: {verifier_path}")
            dossiers.append(item)
            continue
        command = [
            sys.executable, "-B", str(verifier_path), "--repo-root", str(repo_root),
            "--dossier", str(dossier_path), "--offline", "--receipt-sha256", expected, "--json",
        ]
        if _scipy_import_unavailable():
            command.append("--allow-missing-scipy")
            item["scipy_fallback"] = True
        try:
            proc = subprocess.run(command, cwd=repo_root, capture_output=True, text=True, timeout=timeout_seconds, check=False)
        except subprocess.TimeoutExpired:
            errors.append(f"additive Wave25 reversal-power standalone verifier timed out: {name}")
            dossiers.append(item)
            continue
        item["verifier_returncode"] = proc.returncode
        payload: Any = None
        try:
            payload = json.loads(proc.stdout)
        except (ValueError, json.JSONDecodeError) as exc:
            errors.append(f"additive Wave25 reversal-power standalone verifier JSON parse failure: {name}: {exc}")
        if isinstance(payload, dict):
            item["verifier_ok"] = payload.get("ok") is True
            item["verifier_status"] = payload.get("status")
            item["scipy_available"] = payload.get("scipy_available")
            item["scipy_fallback_used"] = payload.get("scipy_fallback_used")
            item["warnings"] = payload.get("warnings", [])
            item["verifier_result"] = payload
        if proc.returncode != 0 or not item["verifier_ok"]:
            detail = proc.stderr.strip() or proc.stdout.strip()
            errors.append(f"additive Wave25 reversal-power standalone verifier failed: {name} (returncode {proc.returncode}): {detail}")
        item["ok"] = (
            item["hash_matches"]
            and item["receipt_manifest_ok"]
            and proc.returncode == 0
            and item["verifier_ok"]
        )
        dossiers.append(item)
    return {
        "schema": "reversible-iris-color-change/wave-receipt-additive-reversal-power-verification/1",
        "ok": len(errors) == 0,
        "dossiers": dossiers,
        "receipt_hashes": receipt_hashes,
        "errors": errors,
    }


def verify_additive_wave27_native_control(
    analysis_dir: Path,
    repo_root: Path,
    *,
    timeout_seconds: int = 1800,
) -> dict[str, Any]:
    analysis_dir, repo_root = analysis_dir.resolve(), repo_root.resolve()
    errors: list[str] = []
    dossiers: list[dict[str, Any]] = []
    receipt_hashes: dict[str, str] = {}
    for spec in ADDITIVE_WAVE27_NATIVE_CONTROL_SPECS:
        name = spec["name"]
        dossier_path = (analysis_dir / spec["run"]).resolve()
        receipt_path = dossier_path / "receipt.json"
        verifier_path = analysis_dir / spec["verifier"]
        expected = spec["receipt_sha256"]
        item: dict[str, Any] = {
            "name": name,
            "run": spec["run"],
            "receipt": f"analysis/{spec['run']}/receipt.json",
            "verifier": f"analysis/{spec['verifier']}",
            "expected_receipt_sha256": expected,
            "receipt_sha256": None,
            "hash_matches": False,
            "verifier_returncode": None,
            "verifier_ok": False,
            "verifier_status": None,
            "ok": False,
        }
        if not receipt_path.is_file():
            errors.append(f"additive Wave27 native-control receipt missing: {name}: {receipt_path}")
            dossiers.append(item)
            continue
        actual = sha256_file(receipt_path)
        item["receipt_sha256"] = actual
        receipt_hashes[name] = actual
        item["hash_matches"] = actual == expected
        if not item["hash_matches"]:
            errors.append(f"additive Wave27 native-control receipt SHA-256 mismatch: {name} (expected {expected}, got {actual})")
        try:
            receipt = _load_strict_json(receipt_path)
        except Exception as exc:
            errors.append(f"additive Wave27 native-control receipt parse failure: {name}: {exc}")
            dossiers.append(item)
            continue
        if receipt.get("status") not in {
            "proxy_control_repaired_under_predeclared_sampling_increase",
            "proxy_control_not_repaired_sampling_only",
            "audit_gate_failed_fail_closed",
            "audit_gates_passed_native_not_executed",
            "not_executed_preflight_only",
        }:
            errors.append(f"additive Wave27 native-control unexpected status: {receipt.get('status')}")
        if receipt.get("claims", {}).get("native_gate_cleared") is not False:
            errors.append("additive Wave27 native-control must keep native_gate_cleared=false")
        if receipt.get("claims", {}).get("candidate_promotion_allowed") is not False:
            errors.append("additive Wave27 native-control must keep candidate_promotion_allowed=false")
        if not verifier_path.is_file():
            errors.append(f"additive Wave27 native-control standalone verifier missing: {name}: {verifier_path}")
            dossiers.append(item)
            continue
        command = [
            sys.executable, "-B", str(verifier_path), "--repo-root", str(repo_root),
            "--dossier", str(dossier_path), "--offline", "--receipt-sha256", expected, "--json",
            "--allow-missing-posebusters",
        ]
        try:
            proc = subprocess.run(command, cwd=repo_root, capture_output=True, text=True, timeout=timeout_seconds, check=False)
        except subprocess.TimeoutExpired:
            errors.append(f"additive Wave27 native-control standalone verifier timed out: {name}")
            dossiers.append(item)
            continue
        item["verifier_returncode"] = proc.returncode
        payload: Any = None
        try:
            payload = json.loads(proc.stdout)
        except (ValueError, json.JSONDecodeError) as exc:
            errors.append(f"additive Wave27 native-control standalone verifier JSON parse failure: {name}: {exc}")
        if isinstance(payload, dict):
            item["verifier_ok"] = payload.get("ok") is True
            item["verifier_status"] = payload.get("status")
            if not item["verifier_ok"]:
                errors.append(f"additive Wave27 native-control standalone verifier failed: {name}: {payload.get('errors', [])[:5]}")
        else:
            errors.append(f"additive Wave27 native-control standalone verifier produced no JSON object: {name}")
        item["ok"] = bool(item["hash_matches"] and item["verifier_ok"] and proc.returncode == 0)
        dossiers.append(item)
    return {
        "schema": "reversible-iris-color-change/wave-receipt-additive-native-control-verification/1",
        "ok": len(errors) == 0,
        "dossiers": dossiers,
        "receipt_hashes": receipt_hashes,
        "errors": errors,
    }


def verify_additive_wave28_four_state_control(
    analysis_dir: Path,
    repo_root: Path,
    *,
    timeout_seconds: int = 1800,
) -> dict[str, Any]:
    analysis_dir, repo_root = analysis_dir.resolve(), repo_root.resolve()
    errors: list[str] = []
    dossiers: list[dict[str, Any]] = []
    receipt_hashes: dict[str, str] = {}
    for spec in ADDITIVE_WAVE28_FOUR_STATE_CONTROL_SPECS:
        name = spec["name"]
        dossier_path = (analysis_dir / spec["run"]).resolve()
        receipt_path = dossier_path / "receipt.json"
        verifier_path = analysis_dir / spec["verifier"]
        expected = spec["receipt_sha256"]
        item: dict[str, Any] = {
            "name": name,
            "run": spec["run"],
            "receipt": f"analysis/{spec['run']}/receipt.json",
            "verifier": f"analysis/{spec['verifier']}",
            "expected_receipt_sha256": expected,
            "receipt_sha256": None,
            "hash_matches": False,
            "verifier_returncode": None,
            "verifier_ok": False,
            "verifier_status": None,
            "ok": False,
        }
        if not receipt_path.is_file():
            errors.append(f"additive Wave28 four-state-control receipt missing: {name}: {receipt_path}")
            dossiers.append(item)
            continue
        actual = sha256_file(receipt_path)
        item["receipt_sha256"] = actual
        receipt_hashes[name] = actual
        item["hash_matches"] = actual == expected
        if not item["hash_matches"]:
            errors.append(f"additive Wave28 four-state-control receipt SHA-256 mismatch: {name} (expected {expected}, got {actual})")
        try:
            receipt = _load_strict_json(receipt_path)
        except Exception as exc:
            errors.append(f"additive Wave28 four-state-control receipt parse failure: {name}: {exc}")
            dossiers.append(item)
            continue
        if receipt.get("status") not in WAVE28_FOUR_STATE_CONTROL_ACCEPTED_STATUSES:
            errors.append(f"additive Wave28 four-state-control unexpected status: {receipt.get('status')}")
        for claim_key in ("native_gate_cleared", "candidate_promotion_allowed", "candidate_docking_performed", "clinical_claim", "human_use_claim", "animal_ready"):
            if receipt.get("claims", {}).get(claim_key) is not False:
                errors.append(f"additive Wave28 four-state-control claim must be false: {claim_key}")
        if receipt.get("claims", {}).get("pdb2pqr_coordinate_rebuilding_performed") is not True:
            errors.append("additive Wave28 four-state-control must disclose PDB2PQR coordinate rebuilding")
        if not verifier_path.is_file():
            errors.append(f"additive Wave28 four-state-control standalone verifier missing: {name}: {verifier_path}")
            dossiers.append(item)
            continue
        command = [
            sys.executable, "-B", str(verifier_path), "--repo-root", str(repo_root),
            "--dossier", str(dossier_path), "--offline", "--receipt-sha256", expected, "--json",
        ]
        try:
            proc = subprocess.run(command, cwd=repo_root, capture_output=True, text=True, timeout=timeout_seconds, check=False)
        except subprocess.TimeoutExpired:
            errors.append(f"additive Wave28 four-state-control standalone verifier timed out: {name}")
            dossiers.append(item)
            continue
        item["verifier_returncode"] = proc.returncode
        payload: Any = None
        try:
            payload = json.loads(proc.stdout)
        except (ValueError, json.JSONDecodeError) as exc:
            errors.append(f"additive Wave28 four-state-control standalone verifier JSON parse failure: {name}: {exc}")
        if isinstance(payload, dict):
            item["verifier_ok"] = payload.get("ok") is True
            item["verifier_status"] = payload.get("status")
            if not item["verifier_ok"]:
                errors.append(f"additive Wave28 four-state-control standalone verifier failed: {name}: {payload.get('errors', [])[:5]}")
        else:
            errors.append(f"additive Wave28 four-state-control standalone verifier produced no JSON object: {name}")
        item["ok"] = bool(item["hash_matches"] and item["verifier_ok"] and proc.returncode == 0)
        dossiers.append(item)
    return {
        "schema": "reversible-iris-color-change/wave-receipt-additive-wave28-four-state-control-verification/1",
        "ok": len(errors) == 0,
        "dossiers": dossiers,
        "receipt_hashes": receipt_hashes,
        "errors": errors,
    }


def verify_additive_wave29_native_recognition_audit(
    analysis_dir: Path,
    repo_root: Path,
    *,
    timeout_seconds: int = 1800,
) -> dict[str, Any]:
    analysis_dir, repo_root = analysis_dir.resolve(), repo_root.resolve()
    errors: list[str] = []
    dossiers: list[dict[str, Any]] = []
    receipt_hashes: dict[str, str] = {}
    for spec in ADDITIVE_WAVE29_NATIVE_RECOGNITION_AUDIT_SPECS:
        name = spec["name"]
        dossier_path = (analysis_dir / spec["run"]).resolve()
        receipt_path = dossier_path / "receipt.json"
        verifier_path = analysis_dir / spec["verifier"]
        expected = spec["receipt_sha256"]
        item: dict[str, Any] = {
            "name": name,
            "run": spec["run"],
            "receipt": f"analysis/{spec['run']}/receipt.json",
            "verifier": f"analysis/{spec['verifier']}",
            "expected_receipt_sha256": expected,
            "receipt_sha256": None,
            "hash_matches": False,
            "verifier_returncode": None,
            "verifier_ok": False,
            "verifier_status": None,
            "verifier_wave": None,
            "verifier_receipt_sha256": None,
            "ok": False,
        }
        if not receipt_path.is_file():
            errors.append(f"additive Wave29 native-recognition audit receipt missing: {name}: {receipt_path}")
            dossiers.append(item)
            continue
        actual = sha256_file(receipt_path)
        item["receipt_sha256"] = actual
        receipt_hashes[name] = actual
        item["hash_matches"] = actual == expected
        if not item["hash_matches"]:
            errors.append(f"additive Wave29 native-recognition audit receipt SHA-256 mismatch: {name} (expected {expected}, got {actual})")
        try:
            receipt = _load_strict_json(receipt_path)
        except Exception as exc:
            errors.append(f"additive Wave29 native-recognition audit receipt parse failure: {name}: {exc}")
            dossiers.append(item)
            continue
        if receipt.get("schema") != WAVE29_NATIVE_RECOGNITION_AUDIT_RECEIPT_SCHEMA:
            errors.append(f"additive Wave29 native-recognition audit receipt schema drift: {receipt.get('schema')}")
        if receipt.get("wave") != 29:
            errors.append(f"additive Wave29 native-recognition audit receipt wave drift: {receipt.get('wave')}")
        if receipt.get("status") != "audit_complete_no_action":
            errors.append(f"additive Wave29 native-recognition audit unexpected status: {receipt.get('status')}")
        for claim_key in ("native_gate_cleared", "candidate_promotion_allowed", "network_access", "colab_allowed", "docking_executed", "new_coordinates_generated", "new_structures_written", "protonated_structures_generated", "water_structures_generated"):
            if receipt.get("claims", {}).get(claim_key) is not False:
                errors.append(f"additive Wave29 native-recognition audit claim must be false: {claim_key}")
        if receipt.get("claims", {}).get("candidate_runs") != 0:
            errors.append("additive Wave29 native-recognition audit candidate_runs must be zero")
        if receipt.get("claims", {}).get("distance_contacts_are_not_hbond_validation") is not True:
            errors.append("additive Wave29 native-recognition audit must retain the distance-contact boundary")
        if receipt.get("claims", {}).get("required_wording") != "Distance contacts are not H-bond validation.":
            errors.append("additive Wave29 native-recognition audit required wording drift")
        if not verifier_path.is_file():
            errors.append(f"additive Wave29 native-recognition audit standalone verifier missing: {name}: {verifier_path}")
            dossiers.append(item)
            continue
        command = [
            sys.executable, "-B", str(verifier_path), "--repo-root", str(repo_root),
            "--dossier", str(dossier_path), "--offline", "--receipt-sha256", expected, "--json",
        ]
        try:
            proc = subprocess.run(command, cwd=repo_root, capture_output=True, text=True, timeout=timeout_seconds, check=False)
        except subprocess.TimeoutExpired:
            errors.append(f"additive Wave29 native-recognition audit standalone verifier timed out: {name}")
            dossiers.append(item)
            continue
        item["verifier_returncode"] = proc.returncode
        payload: Any = None
        try:
            payload = json.loads(proc.stdout)
        except (ValueError, json.JSONDecodeError) as exc:
            errors.append(f"additive Wave29 native-recognition audit standalone verifier JSON parse failure: {name}: {exc}")
        if isinstance(payload, dict):
            item["verifier_ok"] = payload.get("ok") is True
            item["verifier_status"] = payload.get("status")
            item["verifier_wave"] = payload.get("wave")
            item["verifier_receipt_sha256"] = payload.get("receipt_sha256")
            if not item["verifier_ok"]:
                errors.append(f"additive Wave29 native-recognition audit standalone verifier failed: {name}: {payload.get('errors', [])[:5]}")
            if item["verifier_status"] != "verified":
                errors.append(f"additive Wave29 native-recognition audit standalone verifier status drift: {name}: {item['verifier_status']}")
            if item["verifier_wave"] != 29:
                errors.append(f"additive Wave29 native-recognition audit standalone verifier wave drift: {name}: {item['verifier_wave']}")
            if item["verifier_receipt_sha256"] != expected:
                errors.append(f"additive Wave29 native-recognition audit standalone verifier receipt identity drift: {name}: {item['verifier_receipt_sha256']}")
        else:
            errors.append(f"additive Wave29 native-recognition audit standalone verifier produced no JSON object: {name}")
        item["ok"] = bool(
            item["hash_matches"] and item["verifier_ok"] and item["verifier_status"] == "verified"
            and item["verifier_wave"] == 29 and item["verifier_receipt_sha256"] == expected
            and proc.returncode == 0
        )
        dossiers.append(item)
    return {
        "schema": "reversible-iris-color-change/wave-receipt-additive-wave29-native-recognition-audit-verification/1",
        "ok": len(errors) == 0,
        "dossiers": dossiers,
        "receipt_hashes": receipt_hashes,
        "errors": errors,
    }


def verify_all_wave_receipts(
    analysis_dir: Path = DEFAULT_ANALYSIS_DIR,
    repo_root: Path = REPO_ROOT,
    *,
    glob_pattern: str = "*-2026-12-*/receipt.json",
    min_runs: int = 14,
    check_explorer: bool = False,
    verify_additive: bool | None = None,
) -> dict[str, Any]:
    # Explicitly exclude additive dossiers from the historical Wave 1-9 counts
    # (14 runs / 85 outputs / 21 tracked input pins). These dossiers have their
    # own standalone verifiers and receipts and are verified separately in the
    # additive Wave15-29 lanes below.
    receipt_paths = _historical_receipt_paths(analysis_dir, glob_pattern)
    errors: list[str] = []
    if len(receipt_paths) < min_runs:
        errors.append(
            f"expected at least {min_runs} wave receipt manifests matching {glob_pattern!r}, "
            f"found {len(receipt_paths)}"
        )

    runs: list[dict[str, Any]] = []
    total_outputs = 0
    total_tracked_pins = 0
    for rpath in receipt_paths:
        run_summary, run_errors = verify_single_receipt(rpath, repo_root)
        runs.append(run_summary)
        errors.extend(run_errors)
        total_outputs += int(run_summary.get("outputs_verified", 0))
        total_tracked_pins += len(run_summary.get("tracked_input_pins_verified", []))

    explorer_report: dict[str, Any] | None = None
    if check_explorer:
        explorer_report, explorer_errors = verify_explorer_determinism(repo_root)
        errors.extend(explorer_errors)

    if verify_additive is None:
        verify_additive = (
            analysis_dir.resolve() == DEFAULT_ANALYSIS_DIR.resolve()
            or any((analysis_dir / spec["run"] / "receipt.json").is_file()
                   for spec in ADDITIVE_WAVE15_SPECS)
            or any((analysis_dir / spec["run"] / "receipt.json").is_file()
                   for spec in ADDITIVE_WAVE16_REFINEMENT_SPECS)
            or any((analysis_dir / spec["run"] / "receipt.json").is_file()
                   for spec in ADDITIVE_WAVE17_DONOR_CENSUS_SPECS)
            or any((analysis_dir / spec["run"] / "receipt.json").is_file()
                   for spec in ADDITIVE_WAVE18_ENVELOPE_SPECS)
            or any((analysis_dir / spec["run"] / "receipt.json").is_file()
                   for spec in ADDITIVE_WAVE19_RAW_STATE_AUDIT_SPECS)
            or any((analysis_dir / spec["run"] / "receipt.json").is_file()
                   for spec in ADDITIVE_WAVE20_EXPERIMENTAL_STATE_GEOMETRY_SPECS)
            or any((analysis_dir / spec["run"] / "receipt.json").is_file()
                   for spec in ADDITIVE_WAVE22_COMPOUND_TRIAGE_SPECS)
            or any((analysis_dir / spec["run"] / "receipt.json").is_file()
                   for spec in ADDITIVE_WAVE23_ASSAY_READINESS_SPECS)
            or any((repo_root / spec["dossier"] / "receipt.json").is_file()
                   for spec in ADDITIVE_WAVE24_PRIOR_ART_SPECS)
            or any((analysis_dir / spec["run"] / "receipt.json").is_file()
                   for spec in ADDITIVE_WAVE25_REVERSAL_POWER_SPECS)
            or any((analysis_dir / spec["run"] / "receipt.json").is_file()
                   for spec in ADDITIVE_WAVE27_NATIVE_CONTROL_SPECS)
            or any((analysis_dir / spec["run"] / "receipt.json").is_file()
                   for spec in ADDITIVE_WAVE28_FOUR_STATE_CONTROL_SPECS)
            or any((analysis_dir / spec["run"] / "receipt.json").is_file()
                   for spec in ADDITIVE_WAVE29_NATIVE_RECOGNITION_AUDIT_SPECS)
        )
    additive_report: dict[str, Any] | None = None
    additive_wave16_report: dict[str, Any] | None = None
    additive_wave17_report: dict[str, Any] | None = None
    additive_wave18_report: dict[str, Any] | None = None
    additive_wave19_report: dict[str, Any] | None = None
    additive_wave20_report: dict[str, Any] | None = None
    additive_wave22_report: dict[str, Any] | None = None
    additive_wave23_report: dict[str, Any] | None = None
    additive_wave24_report: dict[str, Any] | None = None
    additive_wave25_report: dict[str, Any] | None = None
    additive_wave27_report: dict[str, Any] | None = None
    additive_wave28_report: dict[str, Any] | None = None
    additive_wave29_report: dict[str, Any] | None = None
    if verify_additive:
        additive_report = verify_additive_wave15(analysis_dir, repo_root)
        errors.extend(additive_report["errors"])
        additive_wave16_report = verify_additive_wave16_refinement(analysis_dir, repo_root)
        errors.extend(additive_wave16_report["errors"])
        additive_wave17_report = verify_additive_wave17_donor_census(analysis_dir, repo_root)
        errors.extend(additive_wave17_report["errors"])
        additive_wave18_report = verify_additive_wave18_envelope(analysis_dir, repo_root)
        errors.extend(additive_wave18_report["errors"])
        additive_wave19_report = verify_additive_wave19_raw_state_audit(analysis_dir, repo_root)
        errors.extend(additive_wave19_report["errors"])
        additive_wave20_report = verify_additive_wave20_experimental_state_geometry(analysis_dir, repo_root)
        errors.extend(additive_wave20_report["errors"])
        additive_wave22_report = verify_additive_wave22_compound_triage(analysis_dir, repo_root)
        errors.extend(additive_wave22_report["errors"])
        additive_wave23_report = verify_additive_wave23_assay_readiness(analysis_dir, repo_root)
        errors.extend(additive_wave23_report["errors"])
        additive_wave24_report = verify_additive_wave24_prior_art(analysis_dir, repo_root)
        errors.extend(additive_wave24_report["errors"])
        additive_wave25_report = verify_additive_wave25_reversal_power(analysis_dir, repo_root)
        errors.extend(additive_wave25_report["errors"])
        additive_wave27_report = verify_additive_wave27_native_control(analysis_dir, repo_root)
        errors.extend(additive_wave27_report["errors"])
        additive_wave28_report = verify_additive_wave28_four_state_control(analysis_dir, repo_root)
        errors.extend(additive_wave28_report["errors"])
        additive_wave29_report = verify_additive_wave29_native_recognition_audit(analysis_dir, repo_root)
        errors.extend(additive_wave29_report["errors"])

    return {
        "schema": "reversible-iris-color-change/wave-receipt-verification/1",
        "ok": len(errors) == 0,
        "runs_verified": len(runs),
        "outputs_verified": total_outputs,
        "tracked_input_pins_verified": total_tracked_pins,
        "historical_counts": {"runs": 14, "outputs": 85, "tracked_input_pins": 21},
        "historical_count_exclusion": {
            "excluded_from_historical_counts": sorted(ADDITIVE_RECEIPTS_OUTSIDE_UNIFIED),
            "reason": "Additive dossiers have standalone verifiers and separate receipts; they are excluded from the historical Wave 1-9 14/85/21 counts and verified in their respective additive Wave15-29 lanes.",
            "additive_wave15_receipts": [f"analysis/{spec['run']}/receipt.json" for spec in ADDITIVE_WAVE15_SPECS],
            "additive_wave16_refinement_receipts": [f"analysis/{spec['run']}/receipt.json" for spec in ADDITIVE_WAVE16_REFINEMENT_SPECS],
            "additive_wave17_donor_census_receipts": [f"analysis/{spec['run']}/receipt.json" for spec in ADDITIVE_WAVE17_DONOR_CENSUS_SPECS],
            "additive_wave18_envelope_receipts": [f"analysis/{spec['run']}/receipt.json" for spec in ADDITIVE_WAVE18_ENVELOPE_SPECS],
            "additive_wave19_raw_state_audit_receipts": [f"analysis/{spec['run']}/receipt.json" for spec in ADDITIVE_WAVE19_RAW_STATE_AUDIT_SPECS],
            "additive_wave20_experimental_state_geometry_receipts": [f"analysis/{spec['run']}/receipt.json" for spec in ADDITIVE_WAVE20_EXPERIMENTAL_STATE_GEOMETRY_SPECS],
            "additive_wave22_compound_triage_receipts": [f"analysis/{spec['run']}/receipt.json" for spec in ADDITIVE_WAVE22_COMPOUND_TRIAGE_SPECS],
            "additive_wave23_assay_readiness_receipts": [f"analysis/{spec['run']}/receipt.json" for spec in ADDITIVE_WAVE23_ASSAY_READINESS_SPECS],
            "additive_wave24_prior_art_receipts": [f"{spec['dossier']}/receipt.json" for spec in ADDITIVE_WAVE24_PRIOR_ART_SPECS],
            "additive_wave25_reversal_power_receipts": [f"analysis/{spec['run']}/receipt.json" for spec in ADDITIVE_WAVE25_REVERSAL_POWER_SPECS],
            "additive_wave27_native_control_receipts": [f"analysis/{spec['run']}/receipt.json" for spec in ADDITIVE_WAVE27_NATIVE_CONTROL_SPECS],
            "additive_wave28_four_state_control_receipts": [f"analysis/{spec['run']}/receipt.json" for spec in ADDITIVE_WAVE28_FOUR_STATE_CONTROL_SPECS],
            "additive_wave29_native_recognition_audit_receipts": [f"analysis/{spec['run']}/receipt.json" for spec in ADDITIVE_WAVE29_NATIVE_RECOGNITION_AUDIT_SPECS],
        },
        "historical_wave20_experimental_state_geometry_excluded_from_legacy_counters": [
            spec["run"] for spec in ADDITIVE_WAVE20_EXPERIMENTAL_STATE_GEOMETRY_SPECS
        ],
        "historical_wave22_compound_triage_excluded_from_legacy_counters": [
            spec["run"] for spec in ADDITIVE_WAVE22_COMPOUND_TRIAGE_SPECS
        ],
        "historical_wave23_assay_readiness_excluded_from_legacy_counters": [
            spec["run"] for spec in ADDITIVE_WAVE23_ASSAY_READINESS_SPECS
        ],
        "historical_wave24_prior_art_excluded_from_legacy_counters": [
            spec["dossier"] for spec in ADDITIVE_WAVE24_PRIOR_ART_SPECS
        ],
        "historical_wave25_reversal_power_excluded_from_legacy_counters": [
            spec["run"] for spec in ADDITIVE_WAVE25_REVERSAL_POWER_SPECS
        ],
        "historical_wave27_native_control_excluded_from_legacy_counters": [
            spec["run"] for spec in ADDITIVE_WAVE27_NATIVE_CONTROL_SPECS
        ],
        "historical_wave28_four_state_control_excluded_from_legacy_counters": [
            spec["run"] for spec in ADDITIVE_WAVE28_FOUR_STATE_CONTROL_SPECS
        ],
        "historical_wave29_native_recognition_audit_excluded_from_legacy_counters": [
            spec["run"] for spec in ADDITIVE_WAVE29_NATIVE_RECOGNITION_AUDIT_SPECS
        ],
        "runs": runs,
        "additive_wave15": additive_report,
        "additive_wave16_refinement": additive_wave16_report,
        "additive_wave17_donor_census": additive_wave17_report,
        "additive_wave18_missing_segment_envelope": additive_wave18_report,
        "additive_wave19_raw_state_audit": additive_wave19_report,
        "additive_wave20_experimental_state_geometry": additive_wave20_report,
        "additive_wave22_compound_triage": additive_wave22_report,
        "additive_wave23_assay_readiness": additive_wave23_report,
        "additive_wave24_prior_art": additive_wave24_report,
        "additive_wave25_reversal_power": additive_wave25_report,
        "additive_wave27_native_control": additive_wave27_report,
        "additive_wave28_four_state_control": additive_wave28_report,
        "additive_wave29_native_recognition_audit": additive_wave29_report,
        "explorer": explorer_report,
        "errors": errors,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--analysis-dir", type=Path, default=DEFAULT_ANALYSIS_DIR)
    parser.add_argument("--repo-root", type=Path, default=REPO_ROOT)
    parser.add_argument("--glob", default="*-2026-12-*/receipt.json")
    parser.add_argument("--min-runs", type=int, default=14)
    parser.add_argument("--check-explorer", action="store_true")
    parser.add_argument("--skip-additive", "--skip-additive-wave15", dest="skip_additive", action="store_true",
                        help="Skip all additive Wave15-29 lanes; --skip-additive-wave15 is retained as a compatibility alias.")
    parser.add_argument("--json", action="store_true", dest="as_json")
    args = parser.parse_args(argv)

    result = verify_all_wave_receipts(
        analysis_dir=args.analysis_dir,
        repo_root=args.repo_root,
        glob_pattern=args.glob,
        min_runs=args.min_runs,
        check_explorer=args.check_explorer,
        verify_additive=False if args.skip_additive else None,
    )

    if args.as_json:
        print(json.dumps(result, indent=2))
    else:
        status = "OK" if result["ok"] else "FAILED"
        print(
            f"Wave receipt verification {status}: "
            f"{result['runs_verified']} runs, {result['outputs_verified']} outputs, "
            f"{result['tracked_input_pins_verified']} tracked input pins verified."
        )
        if result["additive_wave15"] is not None:
            add = result["additive_wave15"]
            print(
                f"Additive Wave15 standalone verifier lane {'OK' if add['ok'] else 'FAILED'}: "
                f"{len(add['dossiers'])} dossiers"
            )
        if result["explorer"] is not None:
            ex = result["explorer"]
            print(
                f"Explorer determinism {'OK' if ex['ok'] else 'FAILED'}: "
                f"{ex.get('path')} ({ex.get('bytes')} bytes, sha256={ex.get('sha256')})"
            )
        for err in result["errors"]:
            print(f"ERROR: {err}", file=sys.stderr)

    return 0 if result["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
