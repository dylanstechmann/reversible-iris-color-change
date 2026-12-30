#!/usr/bin/env python3
"""Independent stdlib-only offline verifier for Work Package A (Wave 31 MD owner decisions)."""
from __future__ import annotations

import argparse
import copy
import hashlib
import json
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
DEFAULT_DOSSIER_REL = "/".join(("analysis", "bace-md-owner-decisions-2026-12-29"))
EXPECTED_DECISION_SHA256 = "d6c6b7f5b4326bafc623c3b5b8815eb4c4d0d57edc288fe0c1fef0c7e3989aeb"
EXPECTED_WAVE31_MANIFEST_SHA256 = "14963a4174703686d0731654268fdaa1368e9ad5d7518709d3d739df7179468a"
EXPECTED_WAVE31_SPEC_SHA256 = "835f01919e94bc0ab3b5b2a0ddc3bee3a38df40783d3b969ad5afc0bfad2872d"
REQUIRED_DOSSIER_FILES = frozenset({"OWNER_DECISIONS.md", "decision_record.json"})
FALSE_GATE_FLAGS = (
    "animal_ready",
    "candidate_promotion_allowed",
    "clinical_claim",
    "gpu_launch_allowed",
    "native_gate_cleared",
    "wet_lab_ready",
)
ALL_EIGHT_WAVE31_MICROSTATES = frozenset({
    "D1_ASH__D2_ASP__66F_0",
    "D1_ASP__D2_ASH__66F_0",
    "D1_ASP__D2_ASP__66F_plus1",
    "D1_ASP__D2_ASP__66F_0",
    "D1_ASH__D2_ASP__66F_plus1",
    "D1_ASP__D2_ASH__66F_plus1",
    "D1_ASH__D2_ASH__66F_0",
    "D1_ASH__D2_ASH__66F_plus1",
})
SHA256_RE = re.compile(r"^[0-9a-f]{64}$")
PRIVACY_PATTERNS = (
    ("host_home_path", re.compile(r"(?:/home/|/Users/|[A-Za-z]:\\Users\\)[A-Za-z0-9._-]+")),
    ("credential_token", re.compile(r"\b(?:ghp_[A-Za-z0-9]{20,}|github_pat_[A-Za-z0-9_]{20,}|AIza[0-9A-Za-z_-]{30,}|ya29\.[0-9A-Za-z_-]{20,}|sk-[A-Za-z0-9]{20,})\b")),
    ("colab_endpoint", re.compile(r"\bm-s-[a-z0-9-]{6,}\b")),
)


def _read_regular_file_bytes(path: Path, max_bytes: int = 2 * 1024 * 1024) -> bytes:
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


def verify_dossier(
    repo_root: Path,
    dossier: Path,
    expected_decision_sha256: str,
    *,
    check_upstream: bool = True,
) -> dict[str, Any]:
    errors: list[str] = []
    if not isinstance(expected_decision_sha256, str) or not SHA256_RE.fullmatch(expected_decision_sha256):
        _add_error(errors, "INVALID_PIN", "expected decision SHA-256 must be 64 lowercase hex characters")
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

    decision_path = dossier / "decision_record.json"
    if not decision_path.is_file() or decision_path.is_symlink():
        _add_error(errors, "MISSING_DECISION", "decision_record.json missing or symlink")
        return _result(errors, None)

    try:
        raw_decision = _read_regular_file_bytes(decision_path)
    except (OSError, ValueError) as exc:
        _add_error(errors, "READ_ERROR", str(exc))
        return _result(errors, None)

    actual_sha = _sha256_bytes(raw_decision)
    if actual_sha != expected_decision_sha256:
        _add_error(errors, "DECISION_HASH_MISMATCH", f"expected {expected_decision_sha256}, got {actual_sha}")

    try:
        doc = _strict_json_loads(raw_decision)
    except Exception as exc:
        _add_error(errors, "JSON_INVALID", str(exc))
        return _result(errors, actual_sha)

    if not isinstance(doc, dict):
        _add_error(errors, "SCHEMA_ERROR", "decision_record root must be an object")
        return _result(errors, actual_sha)

    if raw_decision != _canonical_json_bytes(doc):
        _add_error(errors, "NON_CANONICAL_JSON", "decision_record.json is not canonical ASCII sorted JSON")

    _scan_privacy(raw_decision.decode("utf-8", errors="replace"), "decision_record.json", errors)

    if doc.get("schema") != "reversible-iris-color-change/bace-md-owner-decisions/1":
        _add_error(errors, "SCHEMA_ERROR", f"unexpected schema: {doc.get('schema')}")
    if doc.get("work_package") != "A":
        _add_error(errors, "SCHEMA_ERROR", "work_package must be 'A'")
    if doc.get("scope") != "native_controls_only_66F_7D2V_7D5B":
        _add_error(errors, "SCOPE_ERROR", f"unexpected scope: {doc.get('scope')}")

    # Report verification
    report_path = dossier / "OWNER_DECISIONS.md"
    if report_path.is_file() and not report_path.is_symlink():
        try:
            raw_report = _read_regular_file_bytes(report_path)
            report_text = raw_report.decode("utf-8")
            if _sha256_bytes(raw_report) != doc.get("report_sha256"):
                _add_error(errors, "REPORT_HASH_MISMATCH", "OWNER_DECISIONS.md digest mismatch")
            if len(raw_report) != doc.get("report_bytes"):
                _add_error(errors, "REPORT_BYTES_MISMATCH", "OWNER_DECISIONS.md byte count mismatch")
            for phrase in doc.get("required_wording", []):
                if phrase not in report_text:
                    _add_error(errors, "MISSING_WORDING", f"required phrase absent from OWNER_DECISIONS.md: {phrase}")
            if EXPECTED_WAVE31_MANIFEST_SHA256 not in report_text:
                _add_error(errors, "WAVE31_PIN_MISSING", "Wave 31 manifest SHA-256 missing from OWNER_DECISIONS.md")
            _scan_privacy(report_text, "OWNER_DECISIONS.md", errors)
        except Exception as exc:
            _add_error(errors, "REPORT_READ_ERROR", str(exc))
    else:
        _add_error(errors, "MISSING_REPORT", "OWNER_DECISIONS.md missing or symlink")

    # Gate flags
    flags = doc.get("flags")
    if not isinstance(flags, dict):
        _add_error(errors, "FLAGS_INVALID", "flags object missing")
    else:
        for key in FALSE_GATE_FLAGS:
            if flags.get(key) is not False:
                _add_error(errors, "GATE_FLAG_VIOLATION", f"flag {key} must be false")
        for key in ("in_silico_only", "owner_decisions_recorded", "local_cpu_smoke_authorized"):
            if flags.get(key) is not True:
                _add_error(errors, "FLAG_MISMATCH", f"flag {key} must be true")

    # Wave 31 reference pins
    w31 = doc.get("reviewed_wave31")
    if not isinstance(w31, dict):
        _add_error(errors, "WAVE31_PIN_MISSING", "reviewed_wave31 block missing")
    else:
        if w31.get("manifest_sha256") != EXPECTED_WAVE31_MANIFEST_SHA256:
            _add_error(errors, "WAVE31_PIN_MISMATCH", "reviewed_wave31.manifest_sha256 mismatch")
        if w31.get("system_spec_sha256") != EXPECTED_WAVE31_SPEC_SHA256:
            _add_error(errors, "WAVE31_PIN_MISMATCH", "reviewed_wave31.system_spec_sha256 mismatch")
        if check_upstream:
            for key_path, key_sha in (("manifest_path", "manifest_sha256"), ("system_spec_path", "system_spec_sha256")):
                rel = w31.get(key_path)
                try:
                    resolved = safe_relative_path(repo_root, rel, label=key_path)
                    actual = _sha256_bytes(_read_regular_file_bytes(resolved))
                    if actual != w31.get(key_sha):
                        _add_error(errors, "UPSTREAM_HASH_MISMATCH", f"{rel} hash mismatch")
                except Exception as exc:
                    _add_error(errors, "UPSTREAM_ERROR", f"{key_path}: {exc}")

    # Decisions semantic checks
    decisions = doc.get("decisions")
    if not isinstance(decisions, dict):
        _add_error(errors, "DECISIONS_MISSING", "decisions object missing")
        return _result(errors, actual_sha)

    gap = decisions.get("gap_and_termini", {})
    if gap.get("selected_option_id") != "option_a_neutral_capped_deposited_segments":
        _add_error(errors, "GAP_POLICY_MISMATCH", "expected Option A neutral-capped deposited segments")
    if gap.get("deposited_coordinates_immutable") is not True:
        _add_error(errors, "COORDINATE_POLICY", "deposited_coordinates_immutable must be true")
    targets = gap.get("targets", {})
    for pid, expected_segs, expected_rebuilt in (
        ("7D2V", [[-5, 156], [169, 385]], 52),
        ("7D5B", [[13, 175], [183, 285], [288, 322], [330, 397]], 55),
    ):
        t = targets.get(pid, {})
        if t.get("segments_author") != expected_segs:
            _add_error(errors, "SEGMENTS_MISMATCH", f"{pid} Option A segments mismatch")
        if t.get("expected_rebuilt_sidechain_heavy_atoms") != expected_rebuilt:
            _add_error(errors, "REBUILT_COUNT_MISMATCH", f"{pid} rebuilt sidechain count mismatch")
        if t.get("modeled_internal_loop_atoms_allowed") != 0:
            _add_error(errors, "LOOP_MODELING_FORBIDDEN", f"{pid} must forbid modeled loop atoms under Option A")
        if len(t.get("disulfide_pairs_author", [])) != 3:
            _add_error(errors, "DISULFIDE_COUNT", f"{pid} must declare 3 intramolecular disulfides")

    partner = decisions.get("partner_and_conformers", {})
    if partner.get("chain_d_control_included") is not True:
        _add_error(errors, "PARTNER_POLICY", "Chain D interface control must be included")
    if not partner.get("deferred_states_and_controls"):
        _add_error(errors, "DEFERRED_MISSING", "deferred_states_and_controls must be non-empty")

    waters = decisions.get("waters_and_heteroatoms", {})
    if waters.get("dry_negative_control_included") is not True:
        _add_error(errors, "WATER_POLICY", "dry negative control must be included")
    if waters.get("edo403_policy") != "strip_and_verify_pocket_hydration":
        _add_error(errors, "EDO403_POLICY", "EDO403 must require pocket-hydration verification")
    if len(waters.get("na404_metal_coordinations_preserved", [])) < 4:
        _add_error(errors, "NA404_ANNOTATIONS", "NA404 metal-coordination annotations must be preserved")

    params = decisions.get("parameters_and_runtime", {})
    lig_assert = params.get("ligand_identity_assertions", {})
    if (
        lig_assert.get("heavy_atom_count") != 28
        or lig_assert.get("stereocenter_required") != "5R"
        or lig_assert.get("66F_0_inchikey") != "YHYKUSGACIYRML-KRWDZBQOSA-N"
        or lig_assert.get("66F_plus1_inchikey") != "YHYKUSGACIYRML-KRWDZBQOSA-O"
    ):
        _add_error(errors, "LIGAND_IDENTITY_MISMATCH", "66F ligand identity assertions mismatch Wave 31")
    for sha_key in ("protein_ff_xml_sha256", "water_ff_xml_sha256", "ligand_offxml_sha256", "conda_explicit_lock_sha256"):
        if not SHA256_RE.fullmatch(str(params.get(sha_key, ""))):
            _add_error(errors, "PARAM_HASH_INVALID", f"{sha_key} must be a 64-hex SHA-256")
    if check_upstream:
        lock_rel = params.get("conda_explicit_lock_path")
        try:
            lock_resolved = safe_relative_path(repo_root, lock_rel, label="conda_explicit_lock_path")
            if _sha256_bytes(_read_regular_file_bytes(lock_resolved, max_bytes=10 * 1024 * 1024)) != params.get("conda_explicit_lock_sha256"):
                _add_error(errors, "LOCKFILE_HASH_MISMATCH", "conda_explicit_lock.txt hash mismatch")
        except Exception as exc:
            _add_error(errors, "LOCKFILE_ERROR", str(exc))

    smoke = decisions.get("initial_smoke_cases", {})
    sel = smoke.get("selected_microstates", [])
    defer = smoke.get("deferred_microstates", [])
    if set(sel) & set(defer):
        _add_error(errors, "MICROSTATE_OVERLAP", "selected and deferred microstates overlap")
    if set(sel) | set(defer) != ALL_EIGHT_WAVE31_MICROSTATES:
        _add_error(errors, "MICROSTATE_COVERAGE", "selected + deferred must partition all 8 Wave 31 microstates")

    cases = smoke.get("cases", [])
    if not isinstance(cases, list) or len(cases) != 11:
        _add_error(errors, "CASE_COUNT_MISMATCH", f"expected 11 predeclared cases, got {len(cases) if isinstance(cases, list) else 'invalid'}")
    else:
        seen_ids: set[str] = set()
        for c in cases:
            cid = c.get("case_id")
            if cid in seen_ids:
                _add_error(errors, "DUPLICATE_CASE", f"duplicate case_id: {cid}")
            seen_ids.add(str(cid))
            if c.get("microstate_id") not in sel:
                _add_error(errors, "CASE_MICROSTATE", f"case {cid} uses unselected microstate {c.get('microstate_id')}")
            if c.get("seed") != smoke.get("fixed_seed"):
                _add_error(errors, "CASE_SEED", f"case {cid} seed mismatch")
        if partner.get("chain_d_control_case_id") not in seen_ids:
            _add_error(errors, "MISSING_CONTROL_CASE", "Chain D interface control case missing from cases")
        if waters.get("dry_negative_control_case_id") not in seen_ids:
            _add_error(errors, "MISSING_CONTROL_CASE", "dry negative control case missing from cases")

    clash = smoke.get("clash_check_rule", {})
    if clash.get("cutoff_angstrom") != 1.5 or clash.get("max_clashes_allowed") != 0 or clash.get("excluded_topological_bond_distance_max") != 3:
        _add_error(errors, "CLASH_RULE_MISMATCH", "predeclared 1.5 A clash rule mismatch")
    mgate = smoke.get("minimization_gate", {})
    if mgate.get("max_force_cutoff_kj_per_mol_nm") != 100.0 or mgate.get("finite_energy_required") is not True:
        _add_error(errors, "MIN_GATE_MISMATCH", "predeclared 100 kJ/(mol*nm) minimization gate mismatch")
    proto = smoke.get("smoke_protocol", {})
    if proto.get("platform") != "CPU" or proto.get("timestep_fs") != 2.0 or proto.get("temperature_k") != 300.0 or proto.get("pressure_bar") != 1.0 or proto.get("npt_smoke_ps") != 10.0:
        _add_error(errors, "SMOKE_PROTOCOL_MISMATCH", "predeclared 10 ps / 2 fs / 300 K / 1 bar CPU protocol mismatch")
    diag = smoke.get("diagnostic_criteria_unchanged", {})
    if diag.get("wave27_28_rmsd_cutoff_angstrom") != 2.0 or diag.get("wave27_28_contact_cutoff_angstrom") != 4.0 or diag.get("cutoff_relaxation_allowed") is not False:
        _add_error(errors, "DIAGNOSTIC_CRITERIA_RELAXED", "Wave 27/28 2.0 A / 4.0 A criteria must not be relaxed")

    return _result(errors, actual_sha, case_count=len(cases) if isinstance(cases, list) else 0)


def _result(errors: list[str], actual_sha: str | None, *, case_count: int = 0) -> dict[str, Any]:
    codes = sorted({e.split(":", 1)[0] for e in errors})
    return {
        "schema": "reversible-iris-color-change/bace-md-owner-decisions-verification/1",
        "ok": len(errors) == 0,
        "decision_sha256": actual_sha,
        "case_count": case_count,
        "error_codes": codes,
        "errors": errors,
    }


def _reseal_copy(copy_dir: Path, doc: dict[str, Any], report_text: str | None = None) -> str:
    md_path = copy_dir / "OWNER_DECISIONS.md"
    if report_text is not None:
        raw_md = report_text.encode("utf-8")
        md_path.write_bytes(raw_md)
        doc["report_sha256"] = _sha256_bytes(raw_md)
        doc["report_bytes"] = len(raw_md)
    raw = _canonical_json_bytes(doc)
    (copy_dir / "decision_record.json").write_bytes(raw)
    return _sha256_bytes(raw)


def run_self_test(repo_root: Path, dossier: Path) -> dict[str, Any]:
    base_raw = _read_regular_file_bytes(dossier / "decision_record.json")
    base_doc = _strict_json_loads(base_raw)
    base_sha = _sha256_bytes(base_raw)
    baseline = verify_dossier(repo_root, dossier, base_sha, check_upstream=True)

    mutations: list[tuple[str, str, Any]] = [
        ("wrong_pin", "DECISION_HASH_MISMATCH", lambda d, c: "0" * 64),
        ("gpu_launch_true", "GATE_FLAG_VIOLATION", lambda d, c: _reseal_copy(c, _set(d, ["flags", "gpu_launch_allowed"], True))),
        ("native_gate_true", "GATE_FLAG_VIOLATION", lambda d, c: _reseal_copy(c, _set(d, ["flags", "native_gate_cleared"], True))),
        ("wave31_pin_drift", "WAVE31_PIN_MISMATCH", lambda d, c: _reseal_copy(c, _set(d, ["reviewed_wave31", "manifest_sha256"], "0" * 64))),
        ("drop_deferred_microstate", "MICROSTATE_COVERAGE", lambda d, c: _reseal_copy(c, _set(d, ["decisions", "initial_smoke_cases", "deferred_microstates"], d["decisions"]["initial_smoke_cases"]["deferred_microstates"][:-1]))),
        ("relax_rmsd_cutoff", "DIAGNOSTIC_CRITERIA_RELAXED", lambda d, c: _reseal_copy(c, _set(d, ["decisions", "initial_smoke_cases", "diagnostic_criteria_unchanged", "wave27_28_rmsd_cutoff_angstrom"], 2.5))),
        ("relax_clash_cutoff", "CLASH_RULE_MISMATCH", lambda d, c: _reseal_copy(c, _set(d, ["decisions", "initial_smoke_cases", "clash_check_rule", "cutoff_angstrom"], 1.2))),
        ("relax_max_force", "MIN_GATE_MISMATCH", lambda d, c: _reseal_copy(c, _set(d, ["decisions", "initial_smoke_cases", "minimization_gate", "max_force_cutoff_kj_per_mol_nm"], 250.0))),
        ("allow_loop_modeling", "LOOP_MODELING_FORBIDDEN", lambda d, c: _reseal_copy(c, _set(d, ["decisions", "gap_and_termini", "targets", "7D5B", "modeled_internal_loop_atoms_allowed"], 10))),
        ("missing_required_wording", "MISSING_WORDING", lambda d, c: _reseal_copy(c, d, (c / "OWNER_DECISIONS.md").read_text(encoding="utf-8").replace("Distance contacts are not H-bond validation.", "Contacts checked."))),
        ("privacy_home_path", "PRIVACY_VIOLATION", lambda d, c: _reseal_copy(c, d, (c / "OWNER_DECISIONS.md").read_text(encoding="utf-8") + "\n/home/exampleuser/secret\n")),
        ("extra_file", "INVENTORY_MISMATCH", lambda d, c: ((c / "extra.txt").write_text("x", encoding="utf-8"), _sha256_bytes(_read_regular_file_bytes(c / "decision_record.json")))[1]),
    ]

    results = []
    for name, expected_code, fn in mutations:
        with tempfile.TemporaryDirectory(prefix=f"wpa-mut-{name}-") as tmp:
            copy_dir = Path(tmp) / "dossier"
            shutil.copytree(dossier, copy_dir)
            doc_copy = copy.deepcopy(base_doc)
            pin = fn(doc_copy, copy_dir)
            outcome = verify_dossier(repo_root, copy_dir, pin, check_upstream=False)
            caught = (not outcome["ok"]) and (expected_code in outcome["error_codes"])
            results.append({"case": name, "expected": expected_code, "caught": caught, "error_codes": outcome["error_codes"]})

    return {
        "schema": "reversible-iris-color-change/bace-md-owner-decisions-self-test/1",
        "ok": baseline["ok"] and all(r["caught"] for r in results),
        "baseline_ok": baseline["ok"],
        "cases_passed": sum(1 for r in results if r["caught"]),
        "total_cases": len(results),
        "cases": results,
    }


def _set(obj: dict[str, Any], path: list[str], value: Any) -> dict[str, Any]:
    cur: Any = obj
    for key in path[:-1]:
        cur = cur[key]
    cur[path[-1]] = value
    return obj


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=REPO_ROOT)
    parser.add_argument("--dossier", type=Path, default=None)
    parser.add_argument("--decision-sha256", default=None)
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args(argv)

    repo = args.repo_root.resolve()
    dossier = args.dossier.resolve() if args.dossier else (repo / DEFAULT_DOSSIER_REL)
    guard = offline_guard("Work Package A verifier forbids network access") if args.offline else None
    if guard is not None:
        guard.__enter__()
    try:
        if args.self_test:
            res = run_self_test(repo, dossier)
            print(json.dumps(res, indent=2, sort_keys=True))
            return 0 if res["ok"] else 1
        if not args.decision_sha256:
            print("production verification requires --decision-sha256 (only --self-test may run without it)", file=sys.stderr)
            return 2
        res = verify_dossier(repo, dossier, args.decision_sha256, check_upstream=True)
        print(json.dumps(res, indent=2, sort_keys=True))
        return 0 if res["ok"] else 1
    finally:
        if guard is not None:
            guard.__exit__(None, None, None)


if __name__ == "__main__":
    raise SystemExit(main())
