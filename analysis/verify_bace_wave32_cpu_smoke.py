#!/usr/bin/env python3
"""Independent stdlib-only offline verifier for Wave 32 local CPU 10 ps MD smoke test."""
from __future__ import annotations

import argparse
import copy
import csv
import hashlib
import io
import json
import math
import os
import re
import shutil
import stat
import sys
import tempfile
from pathlib import Path
from typing import Any

if __package__:
    from .wave_common import offline_guard, safe_relative_path
else:
    from wave_common import offline_guard, safe_relative_path


REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_DOSSIER_REL = "/".join(("analysis", "bace-wave32-cpu-smoke-run-2026-12-29"))
WAVE31_MANIFEST_REL = "/".join(("analysis", "bace-wave31-md-system-spec-run-2026-12-28", "spec_manifest.json"))
WPA_DECISION_REL = "/".join(("analysis", "bace-md-owner-decisions-2026-12-29", "decision_record.json"))
EXPECTED_WAVE31_MANIFEST_SHA256 = "14963a4174703686d0731654268fdaa1368e9ad5d7518709d3d739df7179468a"
EXPECTED_WPA_DECISION_SHA256 = "d6c6b7f5b4326bafc623c3b5b8815eb4c4d0d57edc288fe0c1fef0c7e3989aeb"
EXPECTED_CONDA_LOCK_SHA256 = "0edc1226ec3611ccff6a3314a1891e78f27fd86b45d3b3d4996660128bbddd38"

EXPECTED_OUTPUT_FILES = frozenset({
    "atom_provenance_summary.json",
    "case_metrics.csv",
    "conda_explicit_lock.txt",
    "environment_lock.json",
    "report.md",
    "smoke_summary.json",
    "timeseries.csv",
})
REQUIRED_DOSSIER_FILES = EXPECTED_OUTPUT_FILES | frozenset({"smoke_manifest.json"})
CANONICAL_JSON_FILES = (
    "atom_provenance_summary.json",
    "environment_lock.json",
    "smoke_manifest.json",
    "smoke_summary.json",
)
FALSE_GATE_FLAGS = (
    "animal_ready",
    "candidate_promotion_allowed",
    "clinical_claim",
    "gpu_launch_allowed",
    "native_gate_cleared",
    "wet_lab_ready",
)
REQUIRED_WORDING = (
    "Distance contacts are not H-bond validation.",
    "is not native-recognition evidence",
)
EXPECTED_REBUILT_BY_TARGET = {"7D2V": 52, "7D5B": 55}
EXPECTED_PARTIAL_WATERS_BY_TARGET = {"7D2V": 0, "7D5B": 13}
EXPECTED_LIGAND_INCHIKEYS = {
    "66F_0": ("YHYKUSGACIYRML-KRWDZBQOSA-N", 0),
    "66F_plus1": ("YHYKUSGACIYRML-KRWDZBQOSA-O", 1),
}
EXPECTED_PARAM_SHA256 = {
    "amber14/protein.ff14SB.xml": "d9f9779c09d67cd5f8bc657692f174ffab14c469dfd06d560ac1899fa7e976b8",
    "amber14/tip3p.xml": "3f4b188dbcb6c02863230eaca231e927fb6bf3307ce947d8a50d0f46f6dd83d9",
    "openff-2.2.0.offxml": "3876e26f280103cc4f37291df1fcddf7e0dd556dec2bba059282a881074abbfd",
}
UPSTREAM_FILE_MAP = {
    "wave31_manifest_sha256": WAVE31_MANIFEST_REL,
    "owner_decision_sha256": WPA_DECISION_REL,
    "7D2V_cif_sha256": "analysis/bace-pair-readiness-run-2026-12-15/raw/structures/7D2V.cif",
    "7D5B_cif_sha256": "analysis/bace-pair-readiness-run-2026-12-15/raw/structures/7D5B.cif",
    "7D2V_66F_sdf_sha256": "analysis/bace-pair-readiness-run-2026-12-15/reference-poses/7D2V_66F.sdf",
    "7D5B_66F_sdf_sha256": "analysis/bace-pair-readiness-run-2026-12-15/reference-poses/7D5B_66F.sdf",
}
SHA256_RE = re.compile(r"^[0-9a-f]{64}$")
PRIVACY_PATTERNS = (
    ("host_home_path", re.compile(r"(?:/home/|/Users/|[A-Za-z]:\\Users\\)[A-Za-z0-9._-]+")),
    ("credential_token", re.compile(r"\b(?:ghp_[A-Za-z0-9]{20,}|github_pat_[A-Za-z0-9_]{20,}|AIza[0-9A-Za-z_-]{30,}|ya29\.[0-9A-Za-z_-]{20,}|sk-[A-Za-z0-9]{20,})\b")),
    ("colab_endpoint", re.compile(r"\bm-s-[a-z0-9-]{6,}\b")),
)


def _read_regular_file_bytes(path: Path, max_bytes: int = 16 * 1024 * 1024) -> bytes:
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0)
    fd = os.open(str(path), flags)
    try:
        st = os.fstat(fd)
        if not stat.S_ISREG(st.st_mode):
            raise ValueError(f"nonregular file rejected: {path.name}")
        if st.st_size <= 0 or st.st_size > max_bytes:
            raise ValueError(f"file size out of bounds ({st.st_size}): {path.name}")
        with os.fdopen(fd, "rb") as fh:
            fd = -1
            return fh.read()
    finally:
        if fd >= 0:
            os.close(fd)


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _strict_json_loads(raw: bytes) -> Any:
    def reject_dups(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"duplicate JSON key: {k}")
            out[k] = v
        return out

    def reject_nonfinite(tok: str) -> Any:
        raise ValueError(f"non-finite JSON constant rejected: {tok}")

    return json.loads(
        raw.decode("utf-8"),
        object_pairs_hook=reject_dups,
        parse_constant=reject_nonfinite,
    )


def _canonical_json_bytes(obj: Any) -> bytes:
    return (json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=True) + "\n").encode("utf-8")


def _add_error(errors: list[str], code: str, message: str) -> None:
    errors.append(f"{code}: {message}")


def _scan_privacy(text: str, label: str, errors: list[str]) -> None:
    for rule, pattern in PRIVACY_PATTERNS:
        if pattern.search(text):
            _add_error(errors, "PRIVACY_VIOLATION", f"{label} matched {rule}")


def _is_finite_number(val: Any) -> bool:
    return isinstance(val, (int, float)) and not isinstance(val, bool) and math.isfinite(float(val))


def _check_flags(flags: Any, label: str, errors: list[str]) -> None:
    if not isinstance(flags, dict):
        _add_error(errors, "FLAGS_INVALID", f"{label}: flags missing")
        return
    for key in FALSE_GATE_FLAGS:
        if flags.get(key) is not False:
            _add_error(errors, "GATE_FLAG_VIOLATION", f"{label}: {key} must be false")
    for key in ("in_silico_only", "local_cpu_smoke_test_executed"):
        if flags.get(key) is not True:
            _add_error(errors, "FLAG_MISMATCH", f"{label}: {key} must be true")


def _check_execution(execution: Any, label: str, errors: list[str]) -> None:
    if not isinstance(execution, dict):
        _add_error(errors, "EXECUTION_POLICY_VIOLATION", f"{label}: execution block missing")
        return
    if execution.get("platform") != "CPU":
        _add_error(errors, "EXECUTION_POLICY_VIOLATION", f"{label}: platform must be CPU")
    for key in ("colab_jobs_launched", "compute_units_consumed", "gpu_jobs_launched", "wet_lab_spend_usd"):
        if execution.get(key) != 0:
            _add_error(errors, "EXECUTION_POLICY_VIOLATION", f"{label}: {key} must be 0")
    threads = execution.get("cpu_threads")
    if not isinstance(threads, int) or isinstance(threads, bool) or threads < 1:
        _add_error(errors, "EXECUTION_POLICY_VIOLATION", f"{label}: cpu_threads must be positive int")


def _parse_csv_bytes(raw: bytes) -> tuple[list[str], list[dict[str, str]]]:
    text = raw.decode("utf-8")
    reader = csv.DictReader(io.StringIO(text))
    fieldnames = list(reader.fieldnames or [])
    rows = list(reader)
    return fieldnames, rows


def _float_close(a: Any, b: Any, tol: float = 1e-6) -> bool:
    try:
        fa = float(a)
        fb = float(b)
    except (TypeError, ValueError):
        return False
    return math.isfinite(fa) and math.isfinite(fb) and abs(fa - fb) <= tol


def verify_dossier(
    repo_root: Path,
    dossier: Path,
    expected_receipt_sha256: str,
    *,
    check_upstream: bool = True,
) -> dict[str, Any]:
    errors: list[str] = []
    if not isinstance(expected_receipt_sha256, str) or not SHA256_RE.fullmatch(expected_receipt_sha256):
        _add_error(errors, "INVALID_PIN", "expected receipt SHA-256 must be 64 lowercase hex characters")
        return _result(errors, None)

    if dossier.is_symlink() or not dossier.is_dir():
        _add_error(errors, "ARCHIVE_INVALID", "dossier path must be a real non-symlink directory")
        return _result(errors, None)

    entries = sorted(dossier.iterdir(), key=lambda p: p.name)
    names = {e.name for e in entries}
    for entry in entries:
        if entry.is_symlink() or not entry.is_file():
            _add_error(errors, "NONREGULAR_MEMBER", f"nonregular or symlink dossier entry: {entry.name}")
    if names != REQUIRED_DOSSIER_FILES:
        _add_error(errors, "INVENTORY_MISMATCH", f"expected {sorted(REQUIRED_DOSSIER_FILES)}, got {sorted(names)}")

    receipt_path = dossier / "smoke_manifest.json"
    if not receipt_path.is_file() or receipt_path.is_symlink():
        _add_error(errors, "MISSING_MANIFEST", "smoke_manifest.json missing or symlink")
        return _result(errors, None)

    try:
        raw_receipt = _read_regular_file_bytes(receipt_path)
    except (OSError, ValueError) as exc:
        _add_error(errors, "READ_ERROR", str(exc))
        return _result(errors, None)

    actual_receipt_sha = _sha256_bytes(raw_receipt)
    if actual_receipt_sha != expected_receipt_sha256:
        _add_error(errors, "MANIFEST_HASH_MISMATCH", f"expected {expected_receipt_sha256}, got {actual_receipt_sha}")

    try:
        receipt = _strict_json_loads(raw_receipt)
    except Exception as exc:
        _add_error(errors, "JSON_INVALID", f"smoke_manifest.json: {exc}")
        return _result(errors, actual_receipt_sha)

    if not isinstance(receipt, dict):
        _add_error(errors, "SCHEMA_ERROR", "smoke_manifest.json root must be an object")
        return _result(errors, actual_receipt_sha)
    if raw_receipt != _canonical_json_bytes(receipt):
        _add_error(errors, "NON_CANONICAL_JSON", "smoke_manifest.json is not canonical sorted ASCII JSON")
    _scan_privacy(raw_receipt.decode("utf-8", errors="replace"), "smoke_manifest.json", errors)

    if receipt.get("schema") != "reversible-iris-color-change/bace-wave32-cpu-smoke-manifest/1":
        _add_error(errors, "SCHEMA_ERROR", f"unexpected manifest schema: {receipt.get('schema')}")
    if receipt.get("wave") != 32 or receipt.get("work_package") != "B":
        _add_error(errors, "SCHEMA_ERROR", "manifest wave/work_package must be 32 / B")

    _check_flags(receipt.get("flags"), "smoke_manifest.json", errors)
    _check_execution(receipt.get("execution"), "smoke_manifest.json", errors)

    # Check upstream pins in receipt
    up = receipt.get("upstream_pins")
    if not isinstance(up, dict):
        _add_error(errors, "UPSTREAM_PIN_MISMATCH", "receipt.upstream_pins missing")
        up = {}
    else:
        if up.get("wave31_manifest_sha256") != EXPECTED_WAVE31_MANIFEST_SHA256:
            _add_error(errors, "UPSTREAM_PIN_MISMATCH", "wave31_manifest_sha256 mismatch")
        if up.get("owner_decision_sha256") != EXPECTED_WPA_DECISION_SHA256:
            _add_error(errors, "UPSTREAM_PIN_MISMATCH", "owner_decision_sha256 mismatch")
        for key in UPSTREAM_FILE_MAP:
            if not SHA256_RE.fullmatch(str(up.get(key, ""))):
                _add_error(errors, "UPSTREAM_PIN_MISMATCH", f"invalid sha256 for upstream pin {key}")

    if check_upstream:
        for pin_key, rel in UPSTREAM_FILE_MAP.items():
            try:
                resolved = safe_relative_path(repo_root, rel, label=pin_key)
                disk_sha = _sha256_bytes(_read_regular_file_bytes(resolved))
                if disk_sha != up.get(pin_key):
                    _add_error(errors, "UPSTREAM_HASH_MISMATCH", f"{rel} digest mismatch")
            except Exception as exc:
                _add_error(errors, "UPSTREAM_ERROR", f"{pin_key}: {exc}")
        gen = receipt.get("generator")
        if not isinstance(gen, dict):
            _add_error(errors, "GENERATOR_MISSING", "receipt.generator missing")
        else:
            try:
                gen_path = safe_relative_path(repo_root, gen.get("path"), label="generator.path")
                gen_raw = _read_regular_file_bytes(gen_path)
                if len(gen_raw) != gen.get("bytes") or _sha256_bytes(gen_raw) != gen.get("sha256"):
                    _add_error(errors, "GENERATOR_HASH_MISMATCH", "generator script digest/bytes mismatch")
            except Exception as exc:
                _add_error(errors, "GENERATOR_ERROR", str(exc))

    # Load and hash-check all output files listed in receipt.outputs
    outputs = receipt.get("outputs")
    if not isinstance(outputs, dict) or set(outputs.keys()) != EXPECTED_OUTPUT_FILES:
        _add_error(errors, "OUTPUTS_INVENTORY_MISMATCH", "receipt.outputs keys do not match expected dossier files")
        return _result(errors, actual_receipt_sha)

    raw_files: dict[str, bytes] = {}
    parsed_json: dict[str, Any] = {}
    for name in sorted(EXPECTED_OUTPUT_FILES):
        fpath = dossier / name
        if not fpath.is_file() or fpath.is_symlink():
            _add_error(errors, "MISSING_OUTPUT", f"missing or symlink output file: {name}")
            continue
        try:
            raw = _read_regular_file_bytes(fpath)
        except (OSError, ValueError) as exc:
            _add_error(errors, "READ_ERROR", f"{name}: {exc}")
            continue
        raw_files[name] = raw
        meta = outputs.get(name, {})
        if len(raw) != meta.get("bytes"):
            _add_error(errors, "OUTPUT_BYTES_MISMATCH", f"{name}: bytes mismatch")
        if _sha256_bytes(raw) != meta.get("sha256"):
            _add_error(errors, "OUTPUT_HASH_MISMATCH", f"{name}: sha256 mismatch")
        _scan_privacy(raw.decode("utf-8", errors="replace"), name, errors)
        if name in CANONICAL_JSON_FILES:
            try:
                obj = _strict_json_loads(raw)
                parsed_json[name] = obj
                if raw != _canonical_json_bytes(obj):
                    _add_error(errors, "NON_CANONICAL_JSON", f"{name} is not canonical sorted ASCII JSON")
            except Exception as exc:
                _add_error(errors, "JSON_INVALID", f"{name}: {exc}")

    if not all(k in parsed_json for k in ("smoke_summary.json", "atom_provenance_summary.json", "environment_lock.json")):
        return _result(errors, actual_receipt_sha)
    if not all(k in raw_files for k in ("case_metrics.csv", "timeseries.csv", "report.md", "conda_explicit_lock.txt")):
        return _result(errors, actual_receipt_sha)

    summary = parsed_json["smoke_summary.json"]
    prov_doc = parsed_json["atom_provenance_summary.json"]
    env_lock = parsed_json["environment_lock.json"]

    # Cross-check summary top-level against receipt
    if summary.get("schema") != "reversible-iris-color-change/bace-wave32-cpu-smoke-summary/1":
        _add_error(errors, "SCHEMA_ERROR", "smoke_summary.json schema mismatch")
    if summary.get("scope") != "native_controls_only_66F_7D2V_7D5B":
        _add_error(errors, "SCOPE_ERROR", "smoke_summary.json scope mismatch")
    _check_flags(summary.get("flags"), "smoke_summary.json", errors)
    _check_execution(summary.get("execution"), "smoke_summary.json", errors)
    for k in ("status", "all_cases_passed", "cases_passed", "cases_total", "upstream_pins", "execution", "flags"):
        if summary.get(k) != receipt.get(k):
            _add_error(errors, "RECEIPT_SUMMARY_MISMATCH", f"receipt vs smoke_summary mismatch on {k}")

    # Load WP-A decision record expected case roster
    expected_cases_by_id: dict[str, dict[str, Any]] = {}
    decision_path = repo_root / WPA_DECISION_REL
    if decision_path.is_file() and not decision_path.is_symlink():
        try:
            wpa = _strict_json_loads(_read_regular_file_bytes(decision_path))
            for c in wpa["decisions"]["initial_smoke_cases"]["cases"]:
                expected_cases_by_id[str(c["case_id"])] = c
        except Exception as exc:
            _add_error(errors, "DECISION_READ_ERROR", str(exc))
    else:
        _add_error(errors, "DECISION_READ_ERROR", "WP-A decision_record.json missing")

    # Parse CSVs
    case_csv_cols, case_csv_rows = _parse_csv_bytes(raw_files["case_metrics.csv"])
    ts_csv_cols, ts_csv_rows = _parse_csv_bytes(raw_files["timeseries.csv"])
    ts_by_case: dict[str, list[dict[str, str]]] = {}
    for row in ts_csv_rows:
        ts_by_case.setdefault(row.get("case_id", ""), []).append(row)

    cases = summary.get("cases", [])
    if not isinstance(cases, list) or len(cases) != 11:
        _add_error(errors, "CASE_COUNT_MISMATCH", f"expected 11 cases in smoke_summary.json, got {len(cases) if isinstance(cases, list) else 'invalid'}")
        return _result(errors, actual_receipt_sha)

    seen_case_ids: set[str] = set()
    recomputed_pass_count = 0
    for c in cases:
        cid = str(c.get("case_id", ""))
        if cid in seen_case_ids:
            _add_error(errors, "DUPLICATE_CASE", f"duplicate case_id: {cid}")
        seen_case_ids.add(cid)

        exp_case = expected_cases_by_id.get(cid)
        if exp_case is None:
            _add_error(errors, "UNEXPECTED_CASE", f"case_id not in WP-A decision record: {cid}")
            continue
        for field in ("target", "altloc_state", "retain_chain_d", "retain_crystal_waters", "microstate_id", "ligand_state_id", "seed"):
            if c.get(field) != exp_case.get(field):
                _add_error(errors, "CASE_SPEC_MISMATCH", f"{cid}: {field} mismatch against WP-A decision record")

        target = str(c["target"])
        lig_state = str(c["ligand_state_id"])
        topo = c.get("topology", {})
        mini = c.get("minimization", {})
        npt = c.get("smoke_nvt_npt", {})

        # Ligand identity checks
        exp_ik, exp_q = EXPECTED_LIGAND_INCHIKEYS.get(lig_state, ("", -999))
        if (
            topo.get("ligand_heavy_atoms") != 28
            or topo.get("ligand_inchikey") != exp_ik
            or topo.get("ligand_formal_charge") != exp_q
            or not SHA256_RE.fullmatch(str(topo.get("ligand_am1bcc_charges_sha256", "")))
        ):
            _add_error(errors, "LIGAND_IDENTITY_MISMATCH", f"{cid}: 66F identity/charge mismatch")

        # Option A zero loop modeling & exact rebuilt count
        if topo.get("modeled_internal_loop_atoms") != 0:
            _add_error(errors, "LOOP_MODELING_FORBIDDEN", f"{cid}: modeled_internal_loop_atoms must be 0")
        exp_rebuilt = EXPECTED_REBUILT_BY_TARGET[target]
        if topo.get("chain_a_rebuilt_sidechain_heavy_atoms") != exp_rebuilt:
            _add_error(errors, "REBUILT_COUNT_MISMATCH", f"{cid}: expected {exp_rebuilt} Chain-A rebuilt sidechain atoms")
        if topo.get("partial_crystal_waters_excluded") != EXPECTED_PARTIAL_WATERS_BY_TARGET[target]:
            _add_error(errors, "WATER_POLICY_MISMATCH", f"{cid}: partial water exclusion count mismatch")
        if not c["retain_crystal_waters"] and topo.get("retained_crystal_waters") != 0:
            _add_error(errors, "WATER_POLICY_MISMATCH", f"{cid}: dry control must retain 0 crystal waters")

        # Independently recompute topology gate
        net_q = topo.get("net_charge_e")
        net_q_ok = _is_finite_number(net_q) and abs(float(net_q)) < 1e-5
        if topo.get("net_charge_neutral_ok") is not net_q_ok:
            _add_error(errors, "GATE_RECOMPUTE_MISMATCH", f"{cid}: net_charge_neutral_ok disagrees with net_charge_e")
        recomp_topo = (
            topo.get("chain_a_disulfides_bonded") == 3
            and topo.get("chain_a_disulfides_expected") == 3
            and net_q_ok
            and topo.get("pre_min_heavy_clashes_lt_1_5A") == 0
            and topo.get("modeled_internal_loop_atoms") == 0
            and topo.get("chain_a_rebuilt_sidechain_heavy_atoms") == exp_rebuilt
        )
        if topo.get("topology_gate_passed") is not recomp_topo:
            _add_error(errors, "GATE_RECOMPUTE_MISMATCH", f"{cid}: topology_gate_passed disagrees with raw metrics")

        # Independently recompute minimization gate (never relax 100.0 cutoff!)
        if mini.get("max_force_cutoff_kj_per_mol_nm") != 100.0:
            _add_error(errors, "MIN_CUTOFF_RELAXED", f"{cid}: max_force_cutoff must be 100.0")
        if mini.get("force_definition") != "exact_lagrange_constraint_projected_unconstrained_dof_gradient":
            _add_error(errors, "MIN_FORCE_DEFINITION", f"{cid}: unexpected force_definition")
        min_pe = mini.get("potential_energy_kj_per_mol")
        min_mf = mini.get("max_force_kj_per_mol_nm")
        min_rf = mini.get("rms_force_kj_per_mol_nm")
        min_raw = mini.get("raw_unconstrained_max_force_kj_per_mol_nm")
        min_fin = _is_finite_number(min_pe) and _is_finite_number(min_mf) and _is_finite_number(min_rf) and _is_finite_number(min_raw)
        recomp_min = min_fin and (float(min_mf) < 100.0)
        if mini.get("minimization_gate_passed") is not recomp_min:
            _add_error(errors, "GATE_RECOMPUTE_MISMATCH", f"{cid}: minimization_gate_passed disagrees with raw max_force")

        # Verify timeseries.csv rows & recompute NPT completion and final metrics
        c_ts = ts_by_case.get(cid, [])
        npt_ts = [r for r in c_ts if r.get("stage") == "npt"]
        nvt_ts = [r for r in c_ts if r.get("stage") == "nvt"]
        min_ts = [r for r in c_ts if r.get("stage") == "minimized"]
        if npt.get("nvt_ps") != 2 or npt.get("npt_ps_target") != 10:
            _add_error(errors, "PROTOCOL_MISMATCH", f"{cid}: nvt_ps/npt_ps_target must be 2/10")
        if len(min_ts) != 1 or len(nvt_ts) != 2 or len(npt_ts) != int(npt.get("npt_ps_completed", -1)):
            _add_error(errors, "TIMESERIES_MISMATCH", f"{cid}: timeseries stage row counts mismatch")
        if [float(r["stage_time_ps"]) for r in npt_ts] != [float(i) for i in range(1, len(npt_ts) + 1)]:
            _add_error(errors, "TIMESERIES_MISMATCH", f"{cid}: NPT timestamps are not 1.0..N")

        ts_all_finite = True
        for r in c_ts:
            if r.get("energies_and_coords_finite") != "True":
                ts_all_finite = False
            for num_col in (
                "potential_energy_kj_per_mol", "kinetic_energy_kj_per_mol", "total_energy_kj_per_mol",
                "temperature_k", "box_volume_nm3", "density_g_cm3",
                "ligand_rmsd_ca_aligned_angstrom", "ligand_rmsd_raw_frame_angstrom",
            ):
                if not _float_close(r.get(num_col), r.get(num_col), tol=0.0):
                    ts_all_finite = False

        if npt_ts:
            last_r = npt_ts[-1]
            for jkey, ckey in (
                ("final_potential_energy_kj_per_mol", "potential_energy_kj_per_mol"),
                ("final_total_energy_kj_per_mol", "total_energy_kj_per_mol"),
                ("final_temperature_k", "temperature_k"),
                ("final_density_g_cm3", "density_g_cm3"),
                ("final_ligand_rmsd_ca_aligned_angstrom", "ligand_rmsd_ca_aligned_angstrom"),
                ("final_ligand_rmsd_raw_frame_angstrom", "ligand_rmsd_raw_frame_angstrom"),
            ):
                if not _float_close(npt.get(jkey), last_r.get(ckey), tol=1e-4):
                    _add_error(errors, "TIMESERIES_MISMATCH", f"{cid}: {jkey} disagrees with final timeseries row")
            if str(npt.get("final_catalytic_contacts_within_4A")) != last_r.get("catalytic_contacts_within_4A"):
                _add_error(errors, "TIMESERIES_MISMATCH", f"{cid}: final catalytic contact count disagrees with timeseries")
            if target == "7D5B":
                if npt.get("edo403_post_solvation") is None or str(npt.get("edo403_final_waters_within_4A")) != last_r.get("edo403_waters_within_4A"):
                    _add_error(errors, "EDO403_HYDRATION_MISMATCH", f"{cid}: EDO403 hydration record missing or mismatched")
            else:
                if npt.get("edo403_final_waters_within_4A") is not None or last_r.get("edo403_waters_within_4A") != "":
                    _add_error(errors, "EDO403_HYDRATION_MISMATCH", f"{cid}: non-7D5B case should have null EDO403 hydration")

        # Recompute unchanged Wave 27/28 diagnostic boolean
        recomp_diag = (
            _is_finite_number(npt.get("final_ligand_rmsd_ca_aligned_angstrom"))
            and float(npt["final_ligand_rmsd_ca_aligned_angstrom"]) <= 2.0 + 1e-9
            and npt.get("final_catalytic_contacts_within_4A") == 6
        )
        if npt.get("final_meets_wave27_28_diagnostic_criteria") is not recomp_diag:
            _add_error(errors, "DIAGNOSTIC_RECOMPUTE_MISMATCH", f"{cid}: Wave 27/28 diagnostic boolean mismatch")

        recomp_all_finite = (npt.get("md_exception") is None) and ts_all_finite
        if npt.get("all_energies_and_coords_finite") is not recomp_all_finite:
            _add_error(errors, "GATE_RECOMPUTE_MISMATCH", f"{cid}: all_energies_and_coords_finite disagrees with timeseries")

        recomp_smoke = recomp_topo and recomp_min and recomp_all_finite and (len(npt_ts) == 10)
        if c.get("smoke_gate_passed") is not recomp_smoke:
            _add_error(errors, "GATE_RECOMPUTE_MISMATCH", f"{cid}: smoke_gate_passed disagrees with recomputed gates")
        if recomp_smoke:
            recomputed_pass_count += 1

        # Scratch PDB metadata pin check
        spdb = c.get("scratch_final_pdb", {})
        if spdb.get("stored_outside_git") is not True:
            _add_error(errors, "SCRATCH_PIN_INVALID", f"{cid}: scratch_final_pdb must be stored_outside_git=true")
        elif recomp_smoke:
            if not SHA256_RE.fullmatch(str(spdb.get("sha256", ""))):
                _add_error(errors, "SCRATCH_PIN_INVALID", f"{cid}: passing case requires valid scratch_final_pdb sha256")
        else:
            if spdb.get("sha256") is not None and not SHA256_RE.fullmatch(str(spdb.get("sha256", ""))):
                _add_error(errors, "SCRATCH_PIN_INVALID", f"{cid}: invalid scratch_final_pdb sha256")

    if seen_case_ids != set(expected_cases_by_id.keys()):
        _add_error(errors, "CASE_ROSTER_MISMATCH", "smoke_summary case_ids do not match WP-A decision record")

    recomp_all_passed = recomputed_pass_count == len(cases) and len(cases) == 11
    expected_status = (
        "local_cpu_smoke_passed_stage_c_review_required"
        if recomp_all_passed
        else "local_cpu_smoke_failed_fail_closed"
    )
    if summary.get("cases_passed") != recomputed_pass_count or summary.get("all_cases_passed") is not recomp_all_passed:
        _add_error(errors, "GATE_RECOMPUTE_MISMATCH", "overall cases_passed / all_cases_passed disagrees with per-case gates")
    if summary.get("status") != expected_status:
        _add_error(errors, "STATUS_MISMATCH", f"expected status {expected_status}, got {summary.get('status')}")

    # Cross-check case_metrics.csv row-for-row against smoke_summary.json
    if len(case_csv_rows) != len(cases):
        _add_error(errors, "CASE_CSV_MISMATCH", f"expected {len(cases)} rows in case_metrics.csv, got {len(case_csv_rows)}")
    else:
        for c, row in zip(cases, case_csv_rows):
            cid = c["case_id"]
            checks = {
                "case_id": cid,
                "target": c["target"],
                "altloc_state": c["altloc_state"],
                "retain_chain_d": str(c["retain_chain_d"]),
                "retain_crystal_waters": str(c["retain_crystal_waters"]),
                "microstate_id": c["microstate_id"],
                "ligand_state_id": c["ligand_state_id"],
                "seed": str(c["seed"]),
                "total_atoms": str(c["topology"]["total_atoms"]),
                "chain_a_disulfides_bonded": str(c["topology"]["chain_a_disulfides_bonded"]),
                "pre_min_heavy_clashes_lt_1_5A": str(c["topology"]["pre_min_heavy_clashes_lt_1_5A"]),
                "npt_ps_completed": str(c["smoke_nvt_npt"]["npt_ps_completed"]),
                "final_catalytic_contacts_within_4A": str(c["smoke_nvt_npt"]["final_catalytic_contacts_within_4A"]),
                "edo403_final_waters_within_4A": "" if c["smoke_nvt_npt"]["edo403_final_waters_within_4A"] is None else str(c["smoke_nvt_npt"]["edo403_final_waters_within_4A"]),
                "smoke_gate_passed": str(c["smoke_gate_passed"]),
            }
            for col, exp_val in checks.items():
                if row.get(col) != exp_val:
                    _add_error(errors, "CASE_CSV_MISMATCH", f"{cid}: case_metrics.csv column {col} mismatch ({row.get(col)!r} != {exp_val!r})")
            float_checks = {
                "net_charge_e": c["topology"]["net_charge_e"],
                "min_potential_energy_kj_per_mol": c["minimization"]["potential_energy_kj_per_mol"],
                "min_max_force_kj_per_mol_nm": c["minimization"]["max_force_kj_per_mol_nm"],
                "final_potential_energy_kj_per_mol": c["smoke_nvt_npt"]["final_potential_energy_kj_per_mol"],
                "final_temperature_k": c["smoke_nvt_npt"]["final_temperature_k"],
                "final_density_g_cm3": c["smoke_nvt_npt"]["final_density_g_cm3"],
                "final_ligand_rmsd_ca_aligned_angstrom": c["smoke_nvt_npt"]["final_ligand_rmsd_ca_aligned_angstrom"],
                "final_ligand_rmsd_raw_frame_angstrom": c["smoke_nvt_npt"]["final_ligand_rmsd_raw_frame_angstrom"],
            }
            for col, exp_num in float_checks.items():
                if not _float_close(row.get(col), exp_num, tol=1e-4):
                    _add_error(errors, "CASE_CSV_MISMATCH", f"{cid}: case_metrics.csv float column {col} mismatch")

    # Cross-check atom_provenance_summary.json
    if prov_doc.get("option_id") != "option_a_neutral_capped_deposited_segments" or prov_doc.get("deposited_coordinates_immutable") is not True:
        _add_error(errors, "PROVENANCE_POLICY_MISMATCH", "atom_provenance_summary Option A policy mismatch")
    prov_cases = prov_doc.get("cases", [])
    if not isinstance(prov_cases, list) or len(prov_cases) != len(cases):
        _add_error(errors, "PROVENANCE_MISMATCH", "atom_provenance_summary case count mismatch")
    else:
        for c, pc in zip(cases, prov_cases):
            cid = c["case_id"]
            if pc.get("case_id") != cid:
                _add_error(errors, "PROVENANCE_MISMATCH", f"case order/id mismatch: {pc.get('case_id')} != {cid}")
            counts = pc.get("atom_origin_counts", {})
            if counts.get("modeled_internal_loop") != 0:
                _add_error(errors, "LOOP_MODELING_FORBIDDEN", f"{cid}: provenance modeled_internal_loop must be 0")
            if pc.get("chain_a_rebuilt_sidechain_heavy_atoms_count") != EXPECTED_REBUILT_BY_TARGET[c["target"]]:
                _add_error(errors, "PROVENANCE_MISMATCH", f"{cid}: provenance rebuilt count mismatch")
            if pc.get("retained_crystal_waters") != c["topology"]["retained_crystal_waters"]:
                _add_error(errors, "PROVENANCE_MISMATCH", f"{cid}: provenance retained_crystal_waters mismatch")

    # Cross-check environment_lock.json & conda_explicit_lock.txt
    lock_sha_actual = _sha256_bytes(raw_files["conda_explicit_lock.txt"])
    if lock_sha_actual != EXPECTED_CONDA_LOCK_SHA256 or env_lock.get("conda_explicit_lock_sha256") != lock_sha_actual:
        _add_error(errors, "LOCKFILE_HASH_MISMATCH", "conda_explicit_lock.txt SHA-256 mismatch")
    if env_lock.get("conda_explicit_lock_bytes") != len(raw_files["conda_explicit_lock.txt"]):
        _add_error(errors, "LOCKFILE_HASH_MISMATCH", "conda_explicit_lock.txt byte count mismatch")
    if env_lock.get("ambertools_available") is not True or "CPU" not in (env_lock.get("openmm_platforms") or []):
        _add_error(errors, "RUNTIME_METADATA_INVALID", "environment_lock must confirm CPU platform and AmberTools")
    pfiles = env_lock.get("parameter_files", {})
    for pname, psha in EXPECTED_PARAM_SHA256.items():
        if pfiles.get(pname, {}).get("sha256") != psha:
            _add_error(errors, "PARAM_HASH_MISMATCH", f"parameter XML hash mismatch for {pname}")

    # Cross-check report.md wording & pins
    report_text = raw_files["report.md"].decode("utf-8")
    for phrase in REQUIRED_WORDING:
        if phrase not in report_text:
            _add_error(errors, "MISSING_WORDING", f"report.md missing required phrase: {phrase}")
    if EXPECTED_WAVE31_MANIFEST_SHA256 not in report_text or EXPECTED_WPA_DECISION_SHA256 not in report_text:
        _add_error(errors, "REPORT_PIN_MISSING", "report.md must include Wave 31 and WP-A SHA-256 pins")
    for cid in seen_case_ids:
        if cid not in report_text:
            _add_error(errors, "REPORT_CASE_MISSING", f"report.md missing case_id {cid}")

    return _result(
        errors,
        actual_receipt_sha,
        status=summary.get("status"),
        cases_passed=recomputed_pass_count,
        cases_total=len(cases),
    )


def _result(
    errors: list[str],
    receipt_sha: str | None,
    *,
    status: str | None = None,
    cases_passed: int = 0,
    cases_total: int = 0,
) -> dict[str, Any]:
    codes = sorted({e.split(":", 1)[0] for e in errors})
    return {
        "schema": "reversible-iris-color-change/bace-wave32-cpu-smoke-verification/1",
        "ok": len(errors) == 0,
        "manifest_sha256": receipt_sha,
        "status": status,
        "cases_passed": cases_passed,
        "cases_total": cases_total,
        "error_codes": codes,
        "errors": errors,
    }


def _reseal_dossier(copy_dir: Path) -> str:
    """Recompute smoke_manifest.json output digests & canonical JSON after a test mutation."""
    receipt_path = copy_dir / "smoke_manifest.json"
    receipt = _strict_json_loads(receipt_path.read_bytes())
    outputs: dict[str, dict[str, Any]] = {}
    for name in sorted(EXPECTED_OUTPUT_FILES):
        raw = (copy_dir / name).read_bytes()
        outputs[name] = {"bytes": len(raw), "sha256": _sha256_bytes(raw)}
    receipt["outputs"] = outputs
    raw_rec = _canonical_json_bytes(receipt)
    receipt_path.write_bytes(raw_rec)
    return _sha256_bytes(raw_rec)


def _write_json(path: Path, obj: Any) -> None:
    path.write_bytes(_canonical_json_bytes(obj))


def _mut_summary_and_receipt(copy_dir: Path, fn: Any) -> str:
    sum_path = copy_dir / "smoke_summary.json"
    rec_path = copy_dir / "smoke_manifest.json"
    s = _strict_json_loads(sum_path.read_bytes())
    r = _strict_json_loads(rec_path.read_bytes())
    fn(s, r)
    _write_json(sum_path, s)
    _write_json(rec_path, r)
    return _reseal_dossier(copy_dir)


def _mut_case_csv_first_row(copy_dir: Path, col: str, new_val: str) -> str:
    p = copy_dir / "case_metrics.csv"
    cols, rows = _parse_csv_bytes(p.read_bytes())
    rows[0][col] = new_val
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=cols, lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    p.write_bytes(buf.getvalue().encode("utf-8"))
    return _reseal_dossier(copy_dir)


def _mut_ts_csv_first_npt(copy_dir: Path, col: str, new_val: str) -> str:
    p = copy_dir / "timeseries.csv"
    cols, rows = _parse_csv_bytes(p.read_bytes())
    for row in rows:
        if row["stage"] == "npt" and row["stage_time_ps"] == "10.0":
            row[col] = new_val
            break
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=cols, lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    p.write_bytes(buf.getvalue().encode("utf-8"))
    return _reseal_dossier(copy_dir)


def _mut_drop_last_npt(copy_dir: Path) -> str:
    p = copy_dir / "timeseries.csv"
    cols, rows = _parse_csv_bytes(p.read_bytes())
    first_cid = rows[0]["case_id"]
    kept = [r for r in rows if not (r["case_id"] == first_cid and r["stage"] == "npt" and r["stage_time_ps"] == "10.0")]
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=cols, lineterminator="\n")
    w.writeheader()
    w.writerows(kept)
    p.write_bytes(buf.getvalue().encode("utf-8"))
    return _reseal_dossier(copy_dir)


def _mut_report(copy_dir: Path, fn: Any) -> str:
    p = copy_dir / "report.md"
    p.write_text(fn(p.read_text(encoding="utf-8")), encoding="utf-8")
    return _reseal_dossier(copy_dir)


def run_self_test(repo_root: Path, dossier: Path) -> dict[str, Any]:
    base_sha = _sha256_bytes(_read_regular_file_bytes(dossier / "smoke_manifest.json"))
    baseline = verify_dossier(repo_root, dossier, base_sha, check_upstream=True)

    def _set_flag(key: str, val: bool) -> Any:
        def _f(s: dict[str, Any], r: dict[str, Any]) -> None:
            s["flags"][key] = val
            r["flags"][key] = val
        return _f

    def _set_exec(key: str, val: Any) -> Any:
        def _f(s: dict[str, Any], r: dict[str, Any]) -> None:
            s["execution"][key] = val
            r["execution"][key] = val
        return _f

    def _set_pin(key: str, val: str) -> Any:
        def _f(s: dict[str, Any], r: dict[str, Any]) -> None:
            s["upstream_pins"][key] = val
            r["upstream_pins"][key] = val
        return _f

    def _set_case0_topo(key: str, val: Any) -> Any:
        def _f(s: dict[str, Any], _r: dict[str, Any]) -> None:
            s["cases"][0]["topology"][key] = val
        return _f

    def _set_case0_min(key: str, val: Any) -> Any:
        def _f(s: dict[str, Any], _r: dict[str, Any]) -> None:
            s["cases"][0]["minimization"][key] = val
        return _f

    mutations: list[tuple[str, str, Any]] = [
        ("wrong_pin", "MANIFEST_HASH_MISMATCH", lambda c: "0" * 64),
        ("gpu_launch_true", "GATE_FLAG_VIOLATION", lambda c: _mut_summary_and_receipt(c, _set_flag("gpu_launch_allowed", True))),
        ("native_gate_true", "GATE_FLAG_VIOLATION", lambda c: _mut_summary_and_receipt(c, _set_flag("native_gate_cleared", True))),
        ("candidate_promotion_true", "GATE_FLAG_VIOLATION", lambda c: _mut_summary_and_receipt(c, _set_flag("candidate_promotion_allowed", True))),
        ("colab_cu_nonzero", "EXECUTION_POLICY_VIOLATION", lambda c: _mut_summary_and_receipt(c, _set_exec("compute_units_consumed", 1))),
        ("wave31_pin_drift", "UPSTREAM_PIN_MISMATCH", lambda c: _mut_summary_and_receipt(c, _set_pin("wave31_manifest_sha256", "0" * 64))),
        ("wpa_pin_drift", "UPSTREAM_PIN_MISMATCH", lambda c: _mut_summary_and_receipt(c, _set_pin("owner_decision_sha256", "0" * 64))),
        ("clashes_nonzero_marked_pass", "GATE_RECOMPUTE_MISMATCH", lambda c: _mut_summary_and_receipt(c, _set_case0_topo("pre_min_heavy_clashes_lt_1_5A", 1))),
        ("disulfide_lt_3_marked_pass", "GATE_RECOMPUTE_MISMATCH", lambda c: _mut_summary_and_receipt(c, _set_case0_topo("chain_a_disulfides_bonded", 2))),
        ("net_charge_nonzero_marked_pass", "GATE_RECOMPUTE_MISMATCH", lambda c: _mut_summary_and_receipt(c, _set_case0_topo("net_charge_e", 0.5))),
        ("max_force_ge_100_marked_pass", "GATE_RECOMPUTE_MISMATCH", lambda c: _mut_summary_and_receipt(c, _set_case0_min("max_force_kj_per_mol_nm", 150.0))),
        ("relax_max_force_cutoff", "MIN_CUTOFF_RELAXED", lambda c: _mut_summary_and_receipt(c, _set_case0_min("max_force_cutoff_kj_per_mol_nm", 250.0))),
        ("loop_atoms_nonzero", "LOOP_MODELING_FORBIDDEN", lambda c: _mut_summary_and_receipt(c, _set_case0_topo("modeled_internal_loop_atoms", 5))),
        ("ligand_inchikey_mismatch", "LIGAND_IDENTITY_MISMATCH", lambda c: _mut_summary_and_receipt(c, _set_case0_topo("ligand_inchikey", "WRONG-INCHIKEY-X"))),
        ("case_csv_drift", "CASE_CSV_MISMATCH", lambda c: _mut_case_csv_first_row(c, "final_catalytic_contacts_within_4A", "0")),
        ("timeseries_csv_drift", "TIMESERIES_MISMATCH", lambda c: _mut_ts_csv_first_npt(c, "ligand_rmsd_ca_aligned_angstrom", "9.9999")),
        ("timeseries_npt_truncated", "TIMESERIES_MISMATCH", _mut_drop_last_npt),
        ("missing_required_wording", "MISSING_WORDING", lambda c: _mut_report(c, lambda t: t.replace("Distance contacts are not H-bond validation.", "Contacts measured."))),
        ("privacy_home_path", "PRIVACY_VIOLATION", lambda c: _mut_report(c, lambda t: t + "\n/home/exampleuser/leak\n")),
        ("extra_file", "INVENTORY_MISMATCH", lambda c: ((c / "extra.txt").write_text("x", encoding="utf-8"), _sha256_bytes(_read_regular_file_bytes(c / "smoke_manifest.json")))[1]),
    ]

    results = []
    for name, expected_code, fn in mutations:
        with tempfile.TemporaryDirectory(prefix=f"w32-mut-{name}-") as tmp:
            copy_dir = Path(tmp) / "dossier"
            shutil.copytree(dossier, copy_dir)
            pin = fn(copy_dir)
            outcome = verify_dossier(repo_root, copy_dir, pin, check_upstream=False)
            caught = (not outcome["ok"]) and (expected_code in outcome["error_codes"])
            results.append({"case": name, "expected": expected_code, "caught": caught, "error_codes": outcome["error_codes"]})

    return {
        "schema": "reversible-iris-color-change/bace-wave32-cpu-smoke-self-test/1",
        "ok": baseline["ok"] and all(r["caught"] for r in results),
        "baseline_ok": baseline["ok"],
        "cases_passed": sum(1 for r in results if r["caught"]),
        "total_cases": len(results),
        "cases": results,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=REPO_ROOT)
    parser.add_argument("--dossier", type=Path, default=None)
    parser.add_argument("--manifest-sha256", "--receipt-sha256", dest="manifest_sha256", default=None)
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args(argv)

    repo = args.repo_root.resolve()
    dossier = args.dossier.resolve() if args.dossier else (repo / DEFAULT_DOSSIER_REL)
    guard = offline_guard("Wave 32 verifier forbids network access") if args.offline else None
    if guard is not None:
        guard.__enter__()
    try:
        if args.self_test:
            res = run_self_test(repo, dossier)
            print(json.dumps(res, indent=2, sort_keys=True))
            return 0 if res["ok"] else 1
        if not args.manifest_sha256:
            print("production verification requires --manifest-sha256 (only --self-test may run without it)", file=sys.stderr)
            return 2
        res = verify_dossier(repo, dossier, args.manifest_sha256, check_upstream=True)
        print(json.dumps(res, indent=2, sort_keys=True))
        return 0 if res["ok"] else 1
    finally:
        if guard is not None:
            guard.__exit__(None, None, None)


if __name__ == "__main__":
    raise SystemExit(main())
