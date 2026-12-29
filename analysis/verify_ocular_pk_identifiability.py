#!/usr/bin/env python3
"""Stdlib-only offline verifier for the Work Package E ocular-PK sensitivity & identifiability dossier.

Verifies the externally pinned dossier manifest, frozen upstream file hashes,
output digests, gate flags, solver equivalence tolerances, censoring semantics,
and independently recomputes Sobol S1/ST indices, half-vs-full convergence
deltas, censoring fractions, and quantiles directly from `sobol_samples.csv`.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import os
from pathlib import Path
import re
import stat
from typing import Any

SCRIPT_PATH = Path(__file__).resolve()
REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_ARCHIVE = Path(__file__).resolve().with_name("ocular-pk-identifiability-run-2026-12-29")
EXPECTED_FILES = {
    "dossier_manifest.json",
    "identifiability_designs.csv",
    "report.md",
    "sobol_indices.csv",
    "sobol_samples.csv",
    "summary.json",
}
OUTPUT_FILES = EXPECTED_FILES - {"dossier_manifest.json"}
REQUIRED_FALSE_GATES = {
    "native_gate_cleared",
    "candidate_promotion_allowed",
    "gpu_launch_allowed",
    "g1_cleared",
    "g2_cleared",
    "g3_cleared",
    "clinical_claim",
}
REQUIRED_FROZEN_INPUTS = {
    "coupled_pk_optics_script",
    "coupled_pk_optics_assumptions",
    "pk_optics_uncertainty_assumptions",
    "pinned_optics_script",
    "pinned_optics_assumptions",
}
EXPECTED_BASELINES = ("dark_brown", "hazel_light_brown")
EXPECTED_REGIMENS = ("diacetate_plus_disposal", "cationic_depot_plus_disposal")
EXPECTED_PARAMS = (
    "corneal_uptake_fraction",
    "hydrolysis_to_aqueous_ratio",
    "melanin_capacity",
    "base_binding_Kd",
    "hypothetical_native_pigment_half_time",
    "hypothetical_added_disposal_half_time",
    "persistent_fraction",
)
EXPECTED_METRICS = (
    "peak_delta_E00",
    "end_delta_E00",
    "time_of_peak_delta_E00",
    "min_pigment_fraction",
    "recovery_50pct_censored",
)
EXPECTED_GROUPS = (
    "corneal_esterase_assay",
    "melanin_binding_assay",
    "pigment_turnover_disposal_assay",
)
GROUP_TO_ROLE = {
    "diacetate_plus_disposal": {
        "corneal_esterase_assay": "AB_group:corneal_esterase_assay",
        "melanin_binding_assay": "AB_group:melanin_binding_assay",
        "pigment_turnover_disposal_assay": "AB_group:pigment_turnover_disposal_assay",
    },
    "cationic_depot_plus_disposal": {
        "corneal_esterase_assay": "AB_param:corneal_uptake_fraction",
        "melanin_binding_assay": "AB_group:melanin_binding_assay",
        "pigment_turnover_disposal_assay": "AB_group:pigment_turnover_disposal_assay",
    },
}
MAX_BYTES = 4 * 1024 * 1024
SHA256_RE = re.compile(r"[0-9a-f]{64}")
QUANTILE_LEVELS = (("p5", 5.0), ("p25", 25.0), ("p50", 50.0), ("p75", 75.0), ("p95", 95.0))


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def unique_fields(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    result: dict[str, Any] = {}
    for key, value in pairs:
        require(key not in result, f"duplicate JSON key: {key!r}")
        result[key] = value
    return result


def reject_constant(token: str) -> Any:
    raise ValueError(f"nonfinite JSON constant: {token!r}")


def parse_strict_json(raw: bytes) -> Any:
    return json.loads(
        raw.decode("utf-8"),
        object_pairs_hook=unique_fields,
        parse_constant=reject_constant,
    )


def read_member(directory_fd: int, name: str) -> bytes:
    fd = os.open(name, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK, dir_fd=directory_fd)
    try:
        require(stat.S_ISREG(os.fstat(fd).st_mode), f"nonregular archive member: {name}")
    except BaseException:
        os.close(fd)
        raise
    with os.fdopen(fd, "rb") as stream:
        data = stream.read(MAX_BYTES + 1)
        require(0 < len(data) <= MAX_BYTES, f"invalid archive member size: {name}")
        return data


def read_repo_file_strict(repo_root: Path, relpath: str) -> bytes:
    require(isinstance(relpath, str) and bool(relpath.strip()), "invalid repo relative path")
    parts = Path(relpath).parts
    require(
        bool(parts)
        and not Path(relpath).is_absolute()
        and all(p not in ("", ".", "..") for p in parts),
        f"unsafe relative path: {relpath}",
    )
    dir_fd = os.open(repo_root, os.O_RDONLY | os.O_DIRECTORY)
    try:
        for segment in parts[:-1]:
            next_fd = os.open(segment, os.O_RDONLY | os.O_NOFOLLOW | os.O_DIRECTORY, dir_fd=dir_fd)
            os.close(dir_fd)
            dir_fd = next_fd
        return read_member(dir_fd, parts[-1])
    finally:
        os.close(dir_fd)


def _linear_percentile(values: list[float], pct: float) -> float:
    ordered = sorted(values)
    n = len(ordered)
    require(n > 0, "empty percentile input")
    if n == 1:
        return ordered[0]
    pos = (pct / 100.0) * (n - 1)
    lo = int(math.floor(pos))
    hi = int(math.ceil(pos))
    if lo == hi:
        return ordered[lo]
    frac = pos - lo
    return ordered[lo] * (1.0 - frac) + ordered[hi] * frac


def _sobol_stats(y_a: list[float], y_b: list[float], y_ab: list[float]) -> tuple[float, float | None, float | None]:
    n = len(y_a)
    require(len(y_b) == n and len(y_ab) == n and n >= 4, "invalid Sobol vector length")
    pooled = y_a + y_b
    m = len(pooled)
    mu = sum(pooled) / m
    var = sum((x - mu) ** 2 for x in pooled) / (m - 1)
    if not math.isfinite(var) or var <= 1e-18:
        return 0.0, None, None
    s1 = (sum((y_b[i] - mu) * (y_ab[i] - y_a[i]) for i in range(n)) / n) / var
    st = (sum((y_a[i] - y_ab[i]) ** 2 for i in range(n)) / (2.0 * n)) / var
    return var, s1, st


def _parse_float(raw: str, label: str) -> float:
    val = float(raw)
    require(math.isfinite(val), f"nonfinite numeric field: {label}")
    return val


def _parse_opt_float(raw: str, label: str) -> float | None:
    if raw == "":
        return None
    return _parse_float(raw, label)


def _check_gate_status(gate_obj: Any, label: str) -> None:
    require(type(gate_obj) is dict and set(gate_obj.keys()) == REQUIRED_FALSE_GATES, f"unexpected gate_status in {label}")
    for key, val in gate_obj.items():
        require(type(val) is bool and val is False, f"gate flag must remain false: {label}.{key}")


def verify(archive: Path, expected_manifest_sha256: str, repo_root: Path | None = None) -> dict[str, Any]:
    require(
        type(expected_manifest_sha256) is str and bool(SHA256_RE.fullmatch(expected_manifest_sha256)),
        "invalid manifest pin",
    )
    directory = os.open(archive, os.O_RDONLY | os.O_NOFOLLOW | os.O_DIRECTORY)
    try:
        inventory = set(os.listdir(directory))
        require(inventory == EXPECTED_FILES, "unexpected archive inventory")

        manifest_raw = read_member(directory, "dossier_manifest.json")
        require(sha256_bytes(manifest_raw) == expected_manifest_sha256, "manifest digest mismatch")
        manifest = parse_strict_json(manifest_raw)
        require(type(manifest) is dict, "manifest must be an object")
        require(
            manifest.get("schema") == "reversible-iris-color-change/ocular-pk-identifiability-manifest/1",
            "unexpected manifest schema",
        )
        require(manifest.get("work_package") == "E", "unexpected work_package")
        _check_gate_status(manifest.get("gate_status"), "manifest")

        # Verify all output digests & byte sizes
        outputs_meta = manifest.get("outputs")
        require(type(outputs_meta) is dict and set(outputs_meta.keys()) == OUTPUT_FILES, "unexpected manifest outputs")
        member_bytes: dict[str, bytes] = {}
        for name in sorted(OUTPUT_FILES):
            entry = outputs_meta[name]
            require(type(entry) is dict and set(entry.keys()) == {"bytes", "sha256"}, f"invalid output entry: {name}")
            require(type(entry["bytes"]) is int and entry["bytes"] > 0, f"invalid byte count: {name}")
            require(type(entry["sha256"]) is str and bool(SHA256_RE.fullmatch(entry["sha256"])), f"invalid output digest: {name}")
            raw = read_member(directory, name)
            require(len(raw) == entry["bytes"], f"output size mismatch: {name}")
            require(sha256_bytes(raw) == entry["sha256"], f"output digest mismatch: {name}")
            member_bytes[name] = raw

        # Optionally verify frozen upstream files & script/assumptions against live repo_root
        frozen_meta = manifest.get("frozen_inputs")
        require(
            type(frozen_meta) is dict and set(frozen_meta.keys()) == REQUIRED_FROZEN_INPUTS,
            "unexpected frozen_inputs inventory",
        )
        checked_upstream = 0
        if repo_root is not None:
            for key, entry in frozen_meta.items():
                require(type(entry) is dict and set(entry.keys()) == {"relpath", "sha256", "bytes"}, f"invalid frozen_inputs entry: {key}")
                raw = read_repo_file_strict(repo_root, entry["relpath"])
                require(len(raw) == entry["bytes"] and sha256_bytes(raw) == entry["sha256"], f"frozen upstream mismatch: {key}")
                checked_upstream += 1
            for path_key, hash_key in (("script", "script_sha256"), ("assumptions_file", "assumptions_sha256")):
                rel = manifest.get(path_key)
                expected_h = manifest.get(hash_key)
                require(type(expected_h) is str and bool(SHA256_RE.fullmatch(expected_h)), f"invalid {hash_key}")
                raw = read_repo_file_strict(repo_root, rel)
                require(sha256_bytes(raw) == expected_h, f"{path_key} digest mismatch")
                checked_upstream += 1

        # Validate summary.json invariants
        summary = parse_strict_json(member_bytes["summary.json"])
        require(type(summary) is dict, "summary must be an object")
        require(
            summary.get("schema") == "reversible-iris-color-change/ocular-pk-identifiability-summary/1",
            "unexpected summary schema",
        )
        _check_gate_status(summary.get("gate_status"), "summary")
        require("NOT clinical probability" in str(summary.get("caveat", "")), "missing clinical-probability caveat")
        require("NOT dosing guidance" in str(summary.get("caveat", "")), "missing dosing-guidance caveat")

        # Validate fast-vs-Radau solver equivalence gate
        solv = summary.get("solver_equivalence")
        require(type(solv) is dict and solv.get("all_passed") is True, "solver equivalence gate not passed")
        require(type(solv.get("cases_checked")) is int and solv["cases_checked"] == 8, "unexpected solver check count")
        tol = solv["tolerances"]
        require(solv["worst_state_abs_err"] <= tol["max_state_abs_err"], "solver state error exceeds limit")
        require(solv["worst_pigment_abs_err"] <= tol["max_pigment_abs_err"], "solver pigment error exceeds limit")
        require(solv["worst_de00_abs_err"] <= tol["max_de00_abs_err"], "solver de00 error exceeds limit")
        require(solv["worst_rel_mass_err"] <= tol["max_rel_mass_err"], "solver mass residual exceeds limit")
        require(solv["worst_min_state"] >= tol["min_state_value"], "solver min state below limit")

        # Parse sobol_samples.csv and check censoring + ODE invariants
        sobol_sum = summary["sobol_summary"]
        n_base = sobol_sum["base_sample_count"]
        n_half = sobol_sum["half_sample_count"]
        require(type(n_base) is int and n_base == 64 and n_half == 32, "unexpected Sobol base/half sample count")

        sample_reader = csv.DictReader(io.StringIO(member_bytes["sobol_samples.csv"].decode("utf-8")))
        sample_rows = list(sample_reader)
        require(len(sample_rows) == 2816, f"unexpected sobol_samples row count: {len(sample_rows)}")

        blocks: dict[tuple[str, str, str], dict[int, dict[str, str]]] = {}
        for row in sample_rows:
            base_id = row["baseline_id"]
            reg_id = row["regimen_id"]
            role = row["matrix_role"]
            s_idx = int(row["sample_index"])
            require(0 <= s_idx < n_base, "sample_index out of range")
            mass_err = _parse_float(row["max_rel_err"], "max_rel_err")
            min_st = _parse_float(row["min_state"], "min_state")
            require(mass_err < 1e-8 and min_st >= -1e-8, "sample ODE invariant violated")

            cens = row["recovery_50pct_censored"]
            rec_raw = row["recovery_50pct_time"]
            peak_de = _parse_float(row["peak_delta_E00"], "peak_delta_E00")
            require(cens in ("0", "1"), "invalid censoring flag")
            if cens == "1":
                require(rec_raw == "", "censored recovery time must be empty/null")
            else:
                rec_val = _parse_float(rec_raw, "recovery_50pct_time")
                require(0.0 <= rec_val <= 400.0 and peak_de > 0.2, "invalid evaluable recovery time")

            key = (base_id, reg_id, role)
            bucket = blocks.setdefault(key, {})
            require(s_idx not in bucket, f"duplicate sample_index in {key}")
            bucket[s_idx] = row

        # Verify every block has all N indices
        for key, bucket in blocks.items():
            require(len(bucket) == n_base, f"incomplete Sobol block {key}")

        # Independently recompute censoring summaries & quantiles over A+B pool
        censoring_lookup = {
            (cs["baseline_id"], cs["regimen_id"]): cs
            for cs in sobol_sum["censoring_summaries"]
        }
        require(len(censoring_lookup) == 4, "expected 4 baseline x scenario censoring summaries")
        for base_id in EXPECTED_BASELINES:
            for reg_id in EXPECTED_REGIMENS:
                cs = censoring_lookup[(base_id, reg_id)]
                pool_rows = [blocks[(base_id, reg_id, "A")][i] for i in range(n_base)] + [
                    blocks[(base_id, reg_id, "B")][i] for i in range(n_base)
                ]
                n_pool = len(pool_rows)
                eval_recs = [float(r["recovery_50pct_time"]) for r in pool_rows if r["recovery_50pct_censored"] == "0"]
                n_cens = sum(1 for r in pool_rows if r["recovery_50pct_censored"] == "1")
                n_clear = sum(1 for r in pool_rows if float(r["peak_delta_E00"]) >= 5.0)
                require(cs["pool_sample_count"] == n_pool, "pool sample count mismatch")
                require(cs["recovery_50pct_evaluable_count"] == len(eval_recs), "evaluable count mismatch")
                require(cs["recovery_50pct_censored_count"] == n_cens, "censored count mismatch")
                require(abs(cs["recovery_50pct_censored_fraction"] - (n_cens / n_pool)) <= 1e-5, "censored fraction mismatch")
                require(abs(cs["fraction_reaching_clear_shift"] - (n_clear / n_pool)) <= 1e-5, "clear shift fraction mismatch")

                for metric_name, vals in (
                    ("peak_delta_E00", [float(r["peak_delta_E00"]) for r in pool_rows]),
                    ("end_delta_E00", [float(r["end_delta_E00"]) for r in pool_rows]),
                    ("time_of_peak_delta_E00", [float(r["time_of_peak_delta_E00"]) for r in pool_rows]),
                    ("min_pigment_fraction", [float(r["min_pigment_fraction"]) for r in pool_rows]),
                    ("recovery_50pct_time_evaluable_only", eval_recs),
                ):
                    reported_q = cs["quantiles"][metric_name]
                    for q_name, pct in QUANTILE_LEVELS:
                        if not vals:
                            require(reported_q[q_name] is None, f"expected null quantile for {metric_name}.{q_name}")
                        else:
                            recomp = _linear_percentile(vals, pct)
                            require(
                                reported_q[q_name] is not None and abs(float(reported_q[q_name]) - recomp) <= 1e-3,
                                f"quantile mismatch for {base_id}/{reg_id}/{metric_name}.{q_name}",
                            )

        # Independently recompute ALL Sobol S1/ST indices & half-vs-full convergence from sobol_samples.csv
        sobol_reader = csv.DictReader(io.StringIO(member_bytes["sobol_indices.csv"].decode("utf-8")))
        sobol_csv_rows = list(sobol_reader)
        expected_sobol_rows = len(EXPECTED_BASELINES) * len(EXPECTED_REGIMENS) * len(EXPECTED_METRICS) * (
            len(EXPECTED_PARAMS) + len(EXPECTED_GROUPS)
        )
        require(len(sobol_csv_rows) == expected_sobol_rows, f"unexpected sobol_indices row count: {len(sobol_csv_rows)}")

        recomp_active = 0
        recomp_converged = 0
        for row in sobol_csv_rows:
            base_id = row["baseline_id"]
            reg_id = row["regimen_id"]
            kind = row["factor_kind"]
            fid = row["factor_id"]
            metric = row["output_metric"]
            status = row["status"]

            if reg_id == "cationic_depot_plus_disposal" and kind == "parameter" and fid == "hydrolysis_to_aqueous_ratio":
                require(status == "undefined_zero_variance", "fixed parameter must report undefined_zero_variance")
                require(row["s1"] == "" and row["st"] == "" and row["interaction"] == "", "fixed parameter indices must be empty")
                continue

            if kind == "parameter":
                ab_role = f"AB_param:{fid}"
            else:
                require(kind == "assay_group" and fid in GROUP_TO_ROLE[reg_id], f"unexpected assay group: {fid}")
                ab_role = GROUP_TO_ROLE[reg_id][fid]

            y_a = [float(blocks[(base_id, reg_id, "A")][i][metric]) for i in range(n_base)]
            y_b = [float(blocks[(base_id, reg_id, "B")][i][metric]) for i in range(n_base)]
            y_ab = [float(blocks[(base_id, reg_id, ab_role)][i][metric]) for i in range(n_base)]
            var_full, s1_full, st_full = _sobol_stats(y_a, y_b, y_ab)
            if s1_full is None or st_full is None:
                require(status == "undefined_zero_variance", "zero-variance metric must report undefined_zero_variance")
                continue

            require(status == "ok", f"expected ok status for {base_id}/{reg_id}/{fid}/{metric}")
            recomp_active += 1
            rep_var = _parse_float(row["total_variance"], "total_variance")
            rep_s1 = _parse_float(row["s1"], "s1")
            rep_st = _parse_float(row["st"], "st")
            rep_int = _parse_float(row["interaction"], "interaction")
            require(abs(rep_var - var_full) <= max(1e-4, 1e-4 * abs(var_full)), "total_variance mismatch")
            require(abs(rep_s1 - s1_full) <= 1e-4, f"S1 mismatch on {base_id}/{reg_id}/{fid}/{metric}")
            require(abs(rep_st - st_full) <= 1e-4, f"ST mismatch on {base_id}/{reg_id}/{fid}/{metric}")
            require(abs(rep_int - (st_full - s1_full)) <= 1e-4, "interaction mismatch")

            _, s1_half, st_half = _sobol_stats(y_a[:n_half], y_b[:n_half], y_ab[:n_half])
            if s1_half is None or st_half is None:
                require(row["converged_half_vs_full"] == "False", "zero-variance half sample must not mark converged")
            else:
                d_s1 = abs(s1_full - s1_half)
                d_st = abs(st_full - st_half)
                expected_conv = (d_s1 <= 0.08) and (d_st <= 0.08)
                require(
                    abs(_parse_float(row["abs_delta_s1_half_vs_full"], "delta_s1") - d_s1) <= 1e-4
                    and abs(_parse_float(row["abs_delta_st_half_vs_full"], "delta_st") - d_st) <= 1e-4,
                    "half-vs-full delta mismatch",
                )
                require(row["converged_half_vs_full"] == str(expected_conv), "convergence flag mismatch")
                if expected_conv:
                    recomp_converged += 1

        require(recomp_active == sobol_sum["active_index_count"], "active Sobol index count mismatch")
        require(recomp_converged == sobol_sum["converged_index_count"], "converged Sobol index count mismatch")

        # Cross-check identifiability_designs.csv against summary.json
        ident_reader = csv.DictReader(io.StringIO(member_bytes["identifiability_designs.csv"].decode("utf-8")))
        ident_csv_rows = list(ident_reader)
        ident_json_rows = summary["identifiability_summary"]["design_results"]
        require(len(ident_csv_rows) == len(ident_json_rows) == 18, "unexpected identifiability design count")

        optics_only_identifiable = 0
        for csv_r, json_r in zip(ident_csv_rows, ident_json_rows):
            require(csv_r["reference_id"] == json_r["reference_id"], "identifiability reference_id mismatch")
            require(csv_r["design_id"] == json_r["design_id"], "identifiability design_id mismatch")
            require(int(csv_r["numerical_rank"]) == json_r["numerical_rank"], "identifiability rank mismatch")
            require(int(csv_r["n_active_params"]) == json_r["n_active_params"], "identifiability active param mismatch")
            require(0 <= json_r["numerical_rank"] <= json_r["n_active_params"], "invalid rank bounds")
            require(csv_r["design_status"] == json_r["design_status"], "identifiability status mismatch")
            cond_csv = _parse_opt_float(csv_r["condition_number"], "condition_number")
            if json_r["numerical_rank"] < json_r["n_active_params"]:
                require(json_r["condition_number"] is None and cond_csv is None, "singular design must have null condition number")
            else:
                require(cond_csv is not None and abs(cond_csv - float(json_r["condition_number"])) <= 1e-4, "condition number mismatch")
            if json_r["design_status"] == "locally_identifiable":
                require(
                    json_r["condition_number"] is not None
                    and float(json_r["condition_number"]) <= 100.0
                    and json_r["n_locally_identifiable_params"] == json_r["n_active_params"],
                    "locally_identifiable status inconsistent with cutoffs",
                )
            if json_r["design_id"] == "optics_only" and json_r["design_status"] == "locally_identifiable":
                optics_only_identifiable += 1

        report_text = member_bytes["report.md"].decode("utf-8")
        require("NOT clinical probability" in report_text and "NOT dosing guidance" in report_text, "report missing required disclaimers")

        return {
            "ok": True,
            "work_package": "E",
            "solver_cases_checked": solv["cases_checked"],
            "sobol_rows_recomputed": len(sobol_csv_rows),
            "active_sobol_indices": recomp_active,
            "converged_sobol_indices": recomp_converged,
            "identifiability_designs_checked": len(ident_csv_rows),
            "optics_only_locally_identifiable": optics_only_identifiable,
            "upstream_files_checked": checked_upstream,
            "all_gates_false": True,
        }
    finally:
        os.close(directory)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest-sha256", required=True, help="external SHA-256 pin from README.md")
    parser.add_argument("--archive", type=Path, default=DEFAULT_ARCHIVE)
    parser.add_argument("--repo-root", type=Path, default=REPO_ROOT)
    parser.add_argument("--skip-upstream-check", action="store_true", help="verify relocated archive without repo root")
    args = parser.parse_args()
    try:
        result = verify(
            args.archive,
            args.manifest_sha256,
            None if args.skip_upstream_check else args.repo_root,
        )
    except (OSError, ValueError, KeyError, RecursionError) as exc:
        print(json.dumps({"ok": False, "error": str(exc)}, sort_keys=True))
        return 1
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
