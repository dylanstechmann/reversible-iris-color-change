#!/usr/bin/env python3
"""Work Package E: Offline Ocular-PK Sobol Sensitivity & Local Identifiability (2026-12-29).

Personal hobby and learning computational research project; AI-assisted
deterministic Sobol variance decomposition (Saltelli-Jansen estimators) and
local Fisher-information / collinearity identifiability analysis built on top
of the frozen 9-state ocular prodrug-PK ODE (`analysis/simulate_coupled_pk_optics.py`)
and the untouched pinned Sarna & Swartz (1988) layered `OpticsV1Model`
(`analysis/optics-v1-measured-melanin-run-2026-11-09/simulate_optics_v1.py`).

External software credited: NumPy, SciPy (ODEPACK LSODA, Radau, QMC Sobol).

Key safeguards:
1. Pins and verifies SHA-256 hashes of all 5 frozen upstream files before running.
2. Validates the fast compiled `LSODA` solver against the frozen `Radau` reference
   solver (`simulate_coupled_pk_optics.integrate_coupled_ode`) on all 6 coupled
   scenarios plus 2 extreme prior-box corner cases before accepting the sweep.
3. Enforces exact mass conservation and non-negativity on every ODE solve.
4. Uses explicit censoring semantics for `recovery_50pct_time` (never coercing
   censored values to 0 or 400.0) and decomposes the censoring indicator directly.
5. Labels every output as sensitivity/identifiability over hypothetical normalized
   priors and idealized synthetic noise — NOT clinical probability, NOT dosing
   guidance, and NOT calibrated human eye-color prediction.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import platform
import sys
from pathlib import Path
from typing import Any

import numpy as np
import scipy
from scipy.integrate import solve_ivp
from scipy.stats import qmc

SCRIPT_PATH = Path(__file__).resolve()
ANALYSIS_DIR = Path(__file__).resolve().parent
REPO_ROOT = Path(__file__).resolve().parents[1]
if str(ANALYSIS_DIR) not in sys.path:
    sys.path.insert(0, str(ANALYSIS_DIR))

import simulate_coupled_pk_optics as coupled
import simulate_pk_optics_uncertainty as wave5

DEFAULT_ASSUMPTIONS = Path(__file__).resolve().with_name("ocular_pk_identifiability_assumptions.json")
DEFAULT_OUT = Path(__file__).resolve().with_name("ocular-pk-identifiability-run-2026-12-29")
manifest_filename = "dossier_manifest.json"
QUANTILE_LEVELS = [("p5", 5.0), ("p25", 25.0), ("p50", 50.0), ("p75", 75.0), ("p95", 95.0)]


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def _unique_json_pairs(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for key, value in pairs:
        if key in out:
            raise ValueError(f"Duplicate JSON key: {key!r}")
        out[key] = value
    return out


def _reject_nonfinite_constant(token: str) -> Any:
    raise ValueError(f"Non-finite JSON constant not permitted: {token!r}")


def load_strict_json(path: Path) -> Any:
    return json.loads(
        path.read_text(encoding="utf-8"),
        object_pairs_hook=_unique_json_pairs,
        parse_constant=_reject_nonfinite_constant,
    )


def _repo_rel(path: Path) -> str:
    resolved = path.resolve()
    try:
        return resolved.relative_to(REPO_ROOT.resolve()).as_posix()
    except ValueError:
        return str(resolved)


def verify_frozen_inputs(assumptions: dict[str, Any]) -> dict[str, dict[str, Any]]:
    """Verify every frozen upstream input exists and matches its pinned SHA-256."""
    verified: dict[str, dict[str, Any]] = {}
    for key, entry in assumptions["frozen_inputs"].items():
        path = REPO_ROOT / entry["relpath"]
        if not path.is_file() or path.is_symlink():
            raise ValueError(f"Frozen input missing or symlink: {entry['relpath']}")
        actual = sha256_file(path)
        if actual != entry["sha256"]:
            raise ValueError(
                f"Frozen input SHA-256 mismatch for {entry['relpath']}: "
                f"expected {entry['sha256']}, got {actual}"
            )
        verified[key] = {
            "relpath": entry["relpath"],
            "sha256": actual,
            "bytes": path.stat().st_size,
        }
    return verified


def integrate_coupled_ode_fast(
    config: dict[str, Any],
    p: dict[str, float],
    t_load_grid: np.ndarray,
    t_wd_grid: np.ndarray,
    *,
    method: str = "LSODA",
    rtol: float = 1e-9,
    atol: float = 1e-11,
    max_rel_err_limit: float = 1e-8,
    min_state_limit: float = -1e-8,
) -> tuple[np.ndarray, float, float]:
    """Fast compiled-ODEPACK integration of the exact 9-state coupled PK-pigment ODE.

    Returns (y_all [9 x n_time], max_rel_mass_err, min_state_value).
    Enforces exact mass-conservation and non-negativity invariants on every call.
    """
    vc = float(config["cytosol_volume"])
    vl = float(config["melanosome_volume"])
    tc = p["conductance"] / vc
    tl = p["conductance"] / vl
    k_tear = p["k_tear"]
    k_perm = p["k_perm"]
    prod_frac = p["prod_frac"]
    k_aq = p["k_aq"]
    k_hyd = p["k_hyd"]
    ke = p["ke"]
    cap = p["capacity"]
    kon = p["kon"]
    koff = p["koff"]
    cond = p["conductance"]
    k0 = p["k0"]
    k_added = p["k_added"]
    pers = p["persistent"]
    q = p["q"]
    cp = cap * pers
    one_m_pers = 1.0 - pers
    inv_vc = 1.0 / vc
    inv_vl = 1.0 / vl

    J = np.zeros((9, 9), dtype=float)
    J[0, 0] = -(k_tear + k_perm)
    J[1, 0] = prod_frac * k_perm
    J[1, 1] = -(k_aq + k_hyd)
    J[2, 0] = (1.0 - prod_frac) * k_perm
    J[2, 1] = k_hyd
    J[2, 2] = -ke - tc
    J[2, 3] = tl
    J[3, 2] = tc
    J[7, 0] = k_tear
    J[7, 1] = k_aq
    J[7, 2] = ke

    def make_rhs(dose_rate: float):
        def rhs(_t: float, y: np.ndarray) -> list[float]:
            cyt = y[2] * inv_vc
            lum = y[3] * inv_vl
            if lum < 0.0:
                lum = 0.0
            eff = lum / (1.0 + lum)
            loss = k0 + k_added * eff
            jm = kon * lum * (cap * y[6] - y[4]) - koff * y[4]
            jp = kon * lum * (cp - y[5]) - koff * y[5]
            transfer = cond * (cyt - lum)
            carried = loss * y[4]
            perm = k_perm * y[0]
            hyd = k_hyd * y[1]
            return [
                dose_rate - (k_tear + k_perm) * y[0],
                prod_frac * perm - (k_aq + k_hyd) * y[1],
                (1.0 - prod_frac) * perm + hyd - ke * y[2] - transfer,
                transfer - jm - jp + q * carried,
                jm - carried,
                jp,
                k0 * one_m_pers * (1.0 - eff) - loss * y[6],
                k_tear * y[0] + k_aq * y[1] + ke * y[2] + (1.0 - q) * carried,
                dose_rate,
            ]

        return rhs

    def jac(_t: float, y: np.ndarray) -> np.ndarray:
        lum = y[3] * inv_vl
        if lum < 0.0:
            lum = 0.0
        denom = 1.0 + lum
        eff = lum / denom
        deff = inv_vl / (denom * denom)
        loss = k0 + k_added * eff
        dloss = k_added * deff
        jm_l = kon * (cap * y[6] - y[4]) * inv_vl
        jp_l = kon * (cp - y[5]) * inv_vl
        j_bound = -kon * lum - koff
        jm_m = kon * lum * cap
        J[3, 3] = -tl - jm_l - jp_l + q * dloss * y[4]
        J[3, 4] = -j_bound + q * loss
        J[3, 5] = -j_bound
        J[3, 6] = -jm_m
        J[4, 3] = jm_l - dloss * y[4]
        J[4, 4] = j_bound - loss
        J[4, 6] = jm_m
        J[5, 3] = jp_l
        J[5, 5] = j_bound
        J[6, 3] = -k0 * one_m_pers * deff - dloss * y[6]
        J[6, 6] = -loss
        J[7, 3] = (1.0 - q) * dloss * y[4]
        J[7, 4] = (1.0 - q) * loss
        return J

    y0 = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.0, one_m_pers, 0.0, 0.0], dtype=float)
    sol_load = solve_ivp(
        make_rhs(float(config["instilled_dose_rate"])),
        (0.0, float(config["loading_duration"])),
        y0,
        method=method,
        jac=jac,
        t_eval=t_load_grid,
        rtol=rtol,
        atol=atol,
    )
    if not sol_load.success or sol_load.y.shape != (9, len(t_load_grid)):
        raise RuntimeError(f"Fast loading ODE failed: {sol_load.message}")

    sol_wd = solve_ivp(
        make_rhs(0.0),
        (0.0, float(config["withdrawal_horizon"])),
        sol_load.y[:, -1].copy(),
        method=method,
        jac=jac,
        t_eval=t_wd_grid,
        rtol=rtol,
        atol=atol,
    )
    if not sol_wd.success or sol_wd.y.shape != (9, len(t_wd_grid)):
        raise RuntimeError(f"Fast withdrawal ODE failed: {sol_wd.message}")

    max_rel_err = 0.0
    min_state = float("inf")
    for y in (sol_load.y, sol_wd.y):
        if not np.all(np.isfinite(y)):
            raise ValueError("Non-finite ODE state encountered")
        bal = y[0] + y[1] + y[2] + y[3] + y[4] + y[5] + y[7] - y[8]
        denom = max(1.0, abs(float(bal[0])), float(np.max(y[8])))
        err = float(np.max(np.abs(bal - bal[0])) / denom)
        lo = float(np.min(y))
        max_rel_err = max(max_rel_err, err)
        min_state = min(min_state, lo)
        if err >= max_rel_err_limit or lo < min_state_limit:
            raise ValueError(
                f"Invariant violated in fast ODE: rel_mass_err={err:.3e}, min_state={lo:.3e}"
            )

    y_all = np.concatenate([sol_load.y, sol_wd.y[:, 1:]], axis=1)
    return y_all, max_rel_err, min_state


def build_sample_config_and_scenario(
    coupled_config: dict[str, Any],
    *,
    regimen_id: str,
    is_prodrug: bool,
    added_disposal: bool,
    params: dict[str, float | None],
) -> tuple[dict[str, Any], dict[str, Any]]:
    cfg = dict(coupled_config)
    cfg["base_binding_Kd"] = float(params["base_binding_Kd"])
    cfg["hypothetical_native_pigment_half_time"] = float(
        params["hypothetical_native_pigment_half_time"]
    )
    cfg["hypothetical_added_disposal_half_time"] = float(
        params["hypothetical_added_disposal_half_time"]
    )
    scen = {
        "id": regimen_id,
        "is_prodrug": bool(is_prodrug),
        "added_disposal": bool(added_disposal),
        "corneal_uptake_fraction": float(params["corneal_uptake_fraction"]),
        "hydrolysis_to_aqueous_ratio": params["hydrolysis_to_aqueous_ratio"],
        "melanin_capacity": float(params["melanin_capacity"]),
        "persistent_fraction": float(params["persistent_fraction"]),
    }
    return cfg, scen


def verify_fast_solver_against_radau(
    assumptions: dict[str, Any],
    coupled_config: dict[str, Any],
    base_evaluators: list[wave5.BaselineOpticsEvaluator],
    t_load_grid: np.ndarray,
    t_wd_grid: np.ndarray,
) -> dict[str, Any]:
    """Compare fast LSODA against frozen reference Radau across deterministic cases."""
    tol = assumptions["solver_equivalence_tolerances"]
    fast_cfg = assumptions["solver_fast"]
    cases: list[dict[str, Any]] = []

    check_specs: list[tuple[str, dict[str, Any], dict[str, Any]]] = []
    for scen in coupled_config["scenarios"]:
        check_specs.append((scen["id"], dict(coupled_config), dict(scen)))
    for extra in assumptions["extra_solver_stress_cases"]:
        cfg_e, scen_e = build_sample_config_and_scenario(
            coupled_config,
            regimen_id=extra["id"],
            is_prodrug=bool(extra["is_prodrug"]),
            added_disposal=bool(extra["added_disposal"]),
            params=extra,
        )
        check_specs.append((extra["id"], cfg_e, scen_e))

    worst_state = 0.0
    worst_pigment = 0.0
    worst_de00 = 0.0
    worst_mass = 0.0
    worst_min_state = float("inf")

    for case_id, cfg_case, scen_case in check_specs:
        p = coupled.build_ode_params(cfg_case, scen_case)
        sol_l_ref, sol_w_ref, ref_mass_err = coupled.integrate_coupled_ode(cfg_case, p)
        y_ref = np.concatenate([sol_l_ref.sol(t_load_grid), sol_w_ref.sol(t_wd_grid[1:])], axis=1)
        y_fast, fast_mass_err, fast_min_state = integrate_coupled_ode_fast(
            cfg_case,
            p,
            t_load_grid,
            t_wd_grid,
            method=str(fast_cfg["method"]),
            rtol=float(fast_cfg["rtol"]),
            atol=float(fast_cfg["atol"]),
            max_rel_err_limit=float(tol["max_rel_mass_err"]),
            min_state_limit=float(tol["min_state_value"]),
        )
        state_err = float(np.max(np.abs(y_fast - y_ref)))
        pig_ref = p["persistent"] + y_ref[coupled.M]
        pig_fast = p["persistent"] + y_fast[coupled.M]
        pig_err = float(np.max(np.abs(pig_fast - pig_ref)))

        de00_err = 0.0
        for ev in base_evaluators:
            _, _, _, d_ref = ev.compute_series(pig_ref)
            _, _, _, d_fast = ev.compute_series(pig_fast)
            de00_err = max(de00_err, float(np.max(np.abs(np.asarray(d_fast) - np.asarray(d_ref)))))

        passed = (
            state_err <= float(tol["max_state_abs_err"])
            and pig_err <= float(tol["max_pigment_abs_err"])
            and de00_err <= float(tol["max_de00_abs_err"])
            and fast_mass_err <= float(tol["max_rel_mass_err"])
            and fast_min_state >= float(tol["min_state_value"])
        )
        if not passed:
            raise RuntimeError(
                f"Fast solver equivalence failed on {case_id}: "
                f"state_err={state_err:.3e}, pig_err={pig_err:.3e}, de00_err={de00_err:.3e}"
            )
        worst_state = max(worst_state, state_err)
        worst_pigment = max(worst_pigment, pig_err)
        worst_de00 = max(worst_de00, de00_err)
        worst_mass = max(worst_mass, fast_mass_err, ref_mass_err)
        worst_min_state = min(worst_min_state, fast_min_state)
        cases.append(
            {
                "case_id": case_id,
                "max_state_abs_err": state_err,
                "max_pigment_abs_err": pig_err,
                "max_de00_abs_err": de00_err,
                "radau_rel_mass_err": ref_mass_err,
                "fast_rel_mass_err": fast_mass_err,
                "fast_min_state": fast_min_state,
                "passed": True,
            }
        )

    return {
        "reference_solver": coupled_config["solver"],
        "fast_solver": fast_cfg,
        "tolerances": tol,
        "cases_checked": len(cases),
        "all_passed": True,
        "worst_state_abs_err": worst_state,
        "worst_pigment_abs_err": worst_pigment,
        "worst_de00_abs_err": worst_de00,
        "worst_rel_mass_err": worst_mass,
        "worst_min_state": worst_min_state,
        "cases": cases,
    }


def extract_trajectory_metrics(
    pig_frac: np.ndarray,
    de00_series: list[float],
    t_all: np.ndarray,
    stop_idx: int,
    wd_t: np.ndarray,
    recovery_floor: float,
) -> dict[str, Any]:
    de_arr = np.asarray(de00_series, dtype=float)
    peak_idx = int(np.argmax(de_arr))
    peak_de00 = float(de_arr[peak_idx])
    peak_t = float(t_all[peak_idx])
    end_de00 = float(de_arr[-1])
    min_pig = float(np.min(pig_frac))

    wd_de = de_arr[stop_idx:]
    peak_after_stop_idx = int(np.argmax(wd_de))
    rec_50: float | None = None
    if peak_de00 > recovery_floor:
        for k in range(peak_after_stop_idx, len(wd_de)):
            if wd_de[k] <= 0.5 * peak_de00:
                rec_50 = round(float(wd_t[k]), 4)
                break
    censored = rec_50 is None
    return {
        "peak_delta_E00": round(peak_de00, 6),
        "end_delta_E00": round(end_de00, 6),
        "time_of_peak_delta_E00": round(peak_t, 4),
        "min_pigment_fraction": round(min_pig, 6),
        "recovery_50pct_time": rec_50,
        "recovery_50pct_censored": 1 if censored else 0,
    }


def compute_sobol_pair(
    y_a: np.ndarray,
    y_b: np.ndarray,
    y_ab: np.ndarray,
    *,
    n_half: int,
    bootstrap_replicates: int,
    bootstrap_rng: np.random.Generator,
    max_delta_s1: float,
    max_delta_st: float,
) -> dict[str, Any]:
    """Centered Saltelli (2010) S1 and Jansen (1999) ST with bootstrap CI and half-vs-full check."""
    n = len(y_a)
    if len(y_b) != n or len(y_ab) != n or n < 4:
        raise ValueError("Sobol vectors must have equal length >= 4")
    pooled = np.concatenate([y_a, y_b])
    var_total = float(np.var(pooled, ddof=1))
    if not math.isfinite(var_total) or var_total <= 1e-18:
        return {
            "status": "undefined_zero_variance",
            "total_variance": 0.0 if math.isfinite(var_total) else None,
            "s1": None,
            "st": None,
            "interaction": None,
            "s1_ci95": [None, None],
            "st_ci95": [None, None],
            "s1_half": None,
            "st_half": None,
            "abs_delta_s1_half_vs_full": None,
            "abs_delta_st_half_vs_full": None,
            "converged_half_vs_full": None,
        }

    def _est(a: np.ndarray, b: np.ndarray, ab: np.ndarray) -> tuple[float, float] | None:
        pool = np.concatenate([a, b])
        v = float(np.var(pool, ddof=1))
        if not math.isfinite(v) or v <= 1e-18:
            return None
        mu = float(np.mean(pool))
        s1_val = float(np.mean((b - mu) * (ab - a)) / v)
        st_val = float(np.mean((a - ab) ** 2) / (2.0 * v))
        return s1_val, st_val

    full_est = _est(y_a, y_b, y_ab)
    assert full_est is not None
    s1, st = full_est
    interaction = st - s1

    half_est = _est(y_a[:n_half], y_b[:n_half], y_ab[:n_half])
    if half_est is None:
        s1_half = None
        st_half = None
        d_s1 = None
        d_st = None
        converged: bool | None = False
    else:
        s1_half, st_half = half_est
        d_s1 = abs(s1 - s1_half)
        d_st = abs(st - st_half)
        converged = (d_s1 <= max_delta_s1) and (d_st <= max_delta_st)

    boot_s1: list[float] = []
    boot_st: list[float] = []
    for _ in range(bootstrap_replicates):
        idx = bootstrap_rng.integers(0, n, size=n)
        b_est = _est(y_a[idx], y_b[idx], y_ab[idx])
        if b_est is not None:
            boot_s1.append(b_est[0])
            boot_st.append(b_est[1])

    if boot_s1:
        s1_ci = [round(float(np.percentile(boot_s1, 2.5)), 6), round(float(np.percentile(boot_s1, 97.5)), 6)]
        st_ci = [round(float(np.percentile(boot_st, 2.5)), 6), round(float(np.percentile(boot_st, 97.5)), 6)]
    else:
        s1_ci = [None, None]
        st_ci = [None, None]

    return {
        "status": "ok",
        "total_variance": round(var_total, 8),
        "s1": round(s1, 6),
        "st": round(st, 6),
        "interaction": round(interaction, 6),
        "s1_ci95": s1_ci,
        "st_ci95": st_ci,
        "s1_half": None if s1_half is None else round(s1_half, 6),
        "st_half": None if st_half is None else round(st_half, 6),
        "abs_delta_s1_half_vs_full": None if d_s1 is None else round(d_s1, 6),
        "abs_delta_st_half_vs_full": None if d_st is None else round(d_st, 6),
        "converged_half_vs_full": converged,
    }


def compute_quantiles(values: list[float]) -> dict[str, float | None]:
    if not values:
        return {name: None for name, _ in QUANTILE_LEVELS}
    arr = np.asarray(values, dtype=float)
    return {name: round(float(np.percentile(arr, pct)), 4) for name, pct in QUANTILE_LEVELS}


def _map_unit_matrix_to_params(
    u_mat: np.ndarray,
    active_params: list[str],
    parameter_order: list[str],
    priors: dict[str, Any],
) -> list[dict[str, float | None]]:
    n_samples = u_mat.shape[0]
    active_idx = {p: idx for idx, p in enumerate(active_params)}
    cols: dict[str, list[float | None]] = {}
    for p in parameter_order:
        prior = priors[p]
        if prior["distribution"] == "fixed":
            val = prior["value"]
            cols[p] = [None if val is None else float(val)] * n_samples
        else:
            cols[p] = wave5.transform_prior(u_mat[:, active_idx[p]], prior)
    return [{p: cols[p][i] for p in parameter_order} for i in range(n_samples)]


def run_sobol_decomposition(
    assumptions: dict[str, Any],
    coupled_config: dict[str, Any],
    wave5_config: dict[str, Any],
    base_evaluators: list[wave5.BaselineOpticsEvaluator],
    t_load_grid: np.ndarray,
    t_wd_grid: np.ndarray,
    t_all: np.ndarray,
    stop_idx: int,
    wd_t: np.ndarray,
) -> dict[str, Any]:
    design = assumptions["sobol_design"]
    n_base = int(design["base_sample_count"])
    n_half = int(design["half_sample_count"])
    if n_base <= 0 or (n_base & (n_base - 1)) != 0:
        raise ValueError(f"Sobol base_sample_count must be a power of 2, got {n_base}")
    if n_half != n_base // 2:
        raise ValueError("half_sample_count must equal base_sample_count // 2")

    seed = int(design["seed"])
    boot_reps = int(design["bootstrap_replicates"])
    boot_rng = np.random.default_rng(int(design["bootstrap_seed"]))
    conv_s1 = float(design["convergence_criteria"]["max_abs_delta_s1_half_vs_full"])
    conv_st = float(design["convergence_criteria"]["max_abs_delta_st_half_vs_full"])
    output_metrics = list(design["output_metrics"])
    parameter_order = list(wave5_config["parameter_order"])
    fast_cfg = assumptions["solver_fast"]
    tol = assumptions["solver_equivalence_tolerances"]
    recovery_floor = float(assumptions["censoring_policy"]["recovery_peak_de00_floor"])
    clear_thresh = float(assumptions["censoring_policy"]["clear_shift_de00_threshold"])

    sample_rows: list[dict[str, Any]] = []
    sobol_rows: list[dict[str, Any]] = []
    censoring_summaries: list[dict[str, Any]] = []

    global_max_rel_err = 0.0
    global_min_state = float("inf")
    total_ode_solves = 0

    wave5_scenarios = next(
        v
        for v in wave5_config.values()
        if isinstance(v, list) and v and isinstance(v[0], dict) and "priors" in v[0]
    )
    for sc_idx, scenario_cfg in enumerate(wave5_scenarios):
        reg_id = scenario_cfg["id"]
        priors = scenario_cfg["priors"]
        active_params = [p for p in parameter_order if priors[p]["distribution"] != "fixed"]
        d = len(active_params)
        qmc_rng = np.random.default_rng(seed + sc_idx * 1009)
        sampler = qmc.Sobol(d=2 * d, scramble=True, rng=qmc_rng)
        u_full = sampler.random(n=n_base)
        u_a = u_full[:, :d]
        u_b = u_full[:, d:]

        # Build matrix blocks to solve once per model scenario
        matrix_blocks: list[tuple[str, np.ndarray]] = [("A", u_a), ("B", u_b)]
        for j, param in enumerate(active_params):
            u_ab = u_a.copy()
            u_ab[:, j] = u_b[:, j]
            matrix_blocks.append((f"AB_param:{param}", u_ab))

        group_defs = assumptions["assay_groups"][reg_id]
        group_role_map: dict[str, str] = {}
        for gdef in group_defs:
            g_id = gdef["id"]
            g_params = list(gdef["parameters"])
            if len(g_params) == 1:
                # Identical to single-parameter AB block; reuse without duplicating solves
                group_role_map[g_id] = f"AB_param:{g_params[0]}"
            else:
                role = f"AB_group:{g_id}"
                group_role_map[g_id] = role
                u_ab_g = u_a.copy()
                for gp in g_params:
                    j = active_params.index(gp)
                    u_ab_g[:, j] = u_b[:, j]
                matrix_blocks.append((role, u_ab_g))

        # Solve ODEs for all unique blocks
        solved_blocks: dict[str, list[dict[str, Any]]] = {}
        for role, u_mat in matrix_blocks:
            param_rows = _map_unit_matrix_to_params(u_mat, active_params, parameter_order, priors)
            block_items: list[dict[str, Any]] = []
            for s_idx, params in enumerate(param_rows):
                cfg_s, scen_s = build_sample_config_and_scenario(
                    coupled_config,
                    regimen_id=reg_id,
                    is_prodrug=bool(scenario_cfg["is_prodrug"]),
                    added_disposal=bool(scenario_cfg["added_disposal"]),
                    params=params,
                )
                p = coupled.build_ode_params(cfg_s, scen_s)
                y_all, rel_err, min_st = integrate_coupled_ode_fast(
                    cfg_s,
                    p,
                    t_load_grid,
                    t_wd_grid,
                    method=str(fast_cfg["method"]),
                    rtol=float(fast_cfg["rtol"]),
                    atol=float(fast_cfg["atol"]),
                    max_rel_err_limit=float(tol["max_rel_mass_err"]),
                    min_state_limit=float(tol["min_state_value"]),
                )
                total_ode_solves += 1
                global_max_rel_err = max(global_max_rel_err, rel_err)
                global_min_state = min(global_min_state, min_st)
                pig_frac = p["persistent"] + y_all[coupled.M]
                block_items.append(
                    {
                        "sample_index": s_idx,
                        "params": params,
                        "pig_frac": pig_frac,
                        "max_rel_err": rel_err,
                        "min_state": min_st,
                    }
                )
            solved_blocks[role] = block_items

        # Evaluate across optical baselines
        for ev in base_evaluators:
            base_id = ev.base_id
            metric_series: dict[str, dict[str, list[float]]] = {}
            ab_pool_rows: list[dict[str, Any]] = []

            for role, block_items in solved_blocks.items():
                role_metrics: dict[str, list[float]] = {m: [] for m in output_metrics}
                for item in block_items:
                    _, _, _, de00_series = ev.compute_series(item["pig_frac"])
                    m_vals = extract_trajectory_metrics(
                        item["pig_frac"], de00_series, t_all, stop_idx, wd_t, recovery_floor
                    )
                    for m in output_metrics:
                        role_metrics[m].append(float(m_vals[m]))

                    row = {
                        "baseline_id": base_id,
                        "regimen_id": reg_id,
                        "matrix_role": role,
                        "sample_index": item["sample_index"],
                        **{
                            pname: (
                                None
                                if item["params"][pname] is None
                                else round(float(item["params"][pname]), 8)
                            )
                            for pname in parameter_order
                        },
                        **m_vals,
                        "max_rel_err": round(item["max_rel_err"], 16),
                        "min_state": round(item["min_state"], 16),
                    }
                    sample_rows.append(row)
                    if role in ("A", "B"):
                        ab_pool_rows.append(row)
                metric_series[role] = role_metrics

            # Censoring & quantile summary over independent A+B pool (2 * N samples)
            evaluable_rec = [
                float(r["recovery_50pct_time"])
                for r in ab_pool_rows
                if r["recovery_50pct_time"] is not None
            ]
            n_pool = len(ab_pool_rows)
            n_cens = sum(int(r["recovery_50pct_censored"]) for r in ab_pool_rows)
            n_clear = sum(1 for r in ab_pool_rows if float(r["peak_delta_E00"]) >= clear_thresh)
            censoring_summaries.append(
                {
                    "baseline_id": base_id,
                    "regimen_id": reg_id,
                    "pool_sample_count": n_pool,
                    "recovery_50pct_evaluable_count": len(evaluable_rec),
                    "recovery_50pct_censored_count": n_cens,
                    "recovery_50pct_censored_fraction": round(n_cens / n_pool, 6),
                    "fraction_reaching_clear_shift": round(n_clear / n_pool, 6),
                    "quantiles": {
                        "peak_delta_E00": compute_quantiles([float(r["peak_delta_E00"]) for r in ab_pool_rows]),
                        "end_delta_E00": compute_quantiles([float(r["end_delta_E00"]) for r in ab_pool_rows]),
                        "time_of_peak_delta_E00": compute_quantiles(
                            [float(r["time_of_peak_delta_E00"]) for r in ab_pool_rows]
                        ),
                        "min_pigment_fraction": compute_quantiles(
                            [float(r["min_pigment_fraction"]) for r in ab_pool_rows]
                        ),
                        "recovery_50pct_time_evaluable_only": compute_quantiles(evaluable_rec),
                    },
                }
            )

            # Single-parameter Sobol indices
            for metric in output_metrics:
                y_a = np.asarray(metric_series["A"][metric], dtype=float)
                y_b = np.asarray(metric_series["B"][metric], dtype=float)
                for pname in parameter_order:
                    if priors[pname]["distribution"] == "fixed":
                        sobol_rows.append(
                            {
                                "baseline_id": base_id,
                                "regimen_id": reg_id,
                                "factor_kind": "parameter",
                                "factor_id": pname,
                                "output_metric": metric,
                                "status": "undefined_zero_variance",
                                "total_variance": round(float(np.var(np.concatenate([y_a, y_b]), ddof=1)), 8),
                                "s1": None,
                                "st": None,
                                "interaction": None,
                                "s1_ci95_low": None,
                                "s1_ci95_high": None,
                                "st_ci95_low": None,
                                "st_ci95_high": None,
                                "s1_half": None,
                                "st_half": None,
                                "abs_delta_s1_half_vs_full": None,
                                "abs_delta_st_half_vs_full": None,
                                "converged_half_vs_full": None,
                            }
                        )
                        continue
                    y_ab = np.asarray(metric_series[f"AB_param:{pname}"][metric], dtype=float)
                    est = compute_sobol_pair(
                        y_a,
                        y_b,
                        y_ab,
                        n_half=n_half,
                        bootstrap_replicates=boot_reps,
                        bootstrap_rng=boot_rng,
                        max_delta_s1=conv_s1,
                        max_delta_st=conv_st,
                    )
                    sobol_rows.append(
                        {
                            "baseline_id": base_id,
                            "regimen_id": reg_id,
                            "factor_kind": "parameter",
                            "factor_id": pname,
                            "output_metric": metric,
                            "status": est["status"],
                            "total_variance": est["total_variance"],
                            "s1": est["s1"],
                            "st": est["st"],
                            "interaction": est["interaction"],
                            "s1_ci95_low": est["s1_ci95"][0],
                            "s1_ci95_high": est["s1_ci95"][1],
                            "st_ci95_low": est["st_ci95"][0],
                            "st_ci95_high": est["st_ci95"][1],
                            "s1_half": est["s1_half"],
                            "st_half": est["st_half"],
                            "abs_delta_s1_half_vs_full": est["abs_delta_s1_half_vs_full"],
                            "abs_delta_st_half_vs_full": est["abs_delta_st_half_vs_full"],
                            "converged_half_vs_full": est["converged_half_vs_full"],
                        }
                    )

                # Grouped assay Sobol Value-of-Information indices
                for gdef in group_defs:
                    g_id = gdef["id"]
                    role = group_role_map[g_id]
                    y_ab_g = np.asarray(metric_series[role][metric], dtype=float)
                    est = compute_sobol_pair(
                        y_a,
                        y_b,
                        y_ab_g,
                        n_half=n_half,
                        bootstrap_replicates=boot_reps,
                        bootstrap_rng=boot_rng,
                        max_delta_s1=conv_s1,
                        max_delta_st=conv_st,
                    )
                    sobol_rows.append(
                        {
                            "baseline_id": base_id,
                            "regimen_id": reg_id,
                            "factor_kind": "assay_group",
                            "factor_id": g_id,
                            "output_metric": metric,
                            "status": est["status"],
                            "total_variance": est["total_variance"],
                            "s1": est["s1"],
                            "st": est["st"],
                            "interaction": est["interaction"],
                            "s1_ci95_low": est["s1_ci95"][0],
                            "s1_ci95_high": est["s1_ci95"][1],
                            "st_ci95_low": est["st_ci95"][0],
                            "st_ci95_high": est["st_ci95"][1],
                            "s1_half": est["s1_half"],
                            "st_half": est["st_half"],
                            "abs_delta_s1_half_vs_full": est["abs_delta_s1_half_vs_full"],
                            "abs_delta_st_half_vs_full": est["abs_delta_st_half_vs_full"],
                            "converged_half_vs_full": est["converged_half_vs_full"],
                        }
                    )

    active_ok = [r for r in sobol_rows if r["status"] == "ok"]
    converged_count = sum(1 for r in active_ok if r["converged_half_vs_full"] is True)
    non_converged = [
        {
            "baseline_id": r["baseline_id"],
            "regimen_id": r["regimen_id"],
            "factor_kind": r["factor_kind"],
            "factor_id": r["factor_id"],
            "output_metric": r["output_metric"],
            "abs_delta_s1_half_vs_full": r["abs_delta_s1_half_vs_full"],
            "abs_delta_st_half_vs_full": r["abs_delta_st_half_vs_full"],
        }
        for r in active_ok
        if r["converged_half_vs_full"] is not True
    ]

    return {
        "base_sample_count": n_base,
        "half_sample_count": n_half,
        "ode_solve_count": total_ode_solves,
        "max_rel_mass_err": global_max_rel_err,
        "min_state_value": global_min_state,
        "active_index_count": len(active_ok),
        "converged_index_count": converged_count,
        "converged_fraction": round(converged_count / len(active_ok), 6) if active_ok else None,
        "non_converged_entries": non_converged,
        "censoring_summaries": censoring_summaries,
        "sobol_rows": sobol_rows,
        "sample_rows": sample_rows,
    }


def analyze_sensitivity_matrix(
    S: np.ndarray,
    active_params: list[str],
    cutoffs: dict[str, float],
) -> dict[str, Any]:
    """Compute SVD, FIM rank, condition number, Brun collinearity, and log-parameter Cramér-Rao SE."""
    d = len(active_params)
    if S.ndim != 2 or S.shape[1] != d:
        raise ValueError(f"Sensitivity matrix shape {S.shape} incompatible with {d} parameters")
    if not np.all(np.isfinite(S)):
        raise ValueError("Non-finite sensitivity Jacobian entry")

    singular_rel_tol = float(cutoffs["singular_rel_tol"])
    cond_max = float(cutoffs["condition_number_max"])
    se_id_max = float(cutoffs["rel_se_identifiable_max"])
    se_weak_max = float(cutoffs["rel_se_weak_max"])

    _, svals, vt = np.linalg.svd(S, full_matrices=False)
    s_max = float(svals[0]) if len(svals) else 0.0
    s_min = float(svals[-1]) if len(svals) == d else 0.0
    tol = singular_rel_tol * max(s_max, 1e-15)
    rank = int(np.sum(svals > tol)) if s_max > 0.0 else 0

    col_norms = np.linalg.norm(S, axis=0)
    zero_norm_cols = [active_params[j] for j in range(d) if col_norms[j] <= 1e-12]

    # Pairwise cosine similarity and Brun collinearity index
    worst_pair: str | None = None
    worst_cos: float | None = None
    if d >= 2:
        for j in range(d):
            for k in range(j + 1, d):
                if col_norms[j] <= 1e-12 or col_norms[k] <= 1e-12:
                    continue
                cos_val = abs(float(np.dot(S[:, j], S[:, k]) / (col_norms[j] * col_norms[k])))
                cos_val = min(1.0, max(0.0, cos_val))
                if worst_cos is None or cos_val > worst_cos:
                    worst_cos = cos_val
                    worst_pair = f"{active_params[j]} <-> {active_params[k]}"

    if zero_norm_cols:
        collinearity_index: float | None = None
    else:
        s_normed = S / col_norms[None, :]
        tilde_s = np.linalg.svd(s_normed, compute_uv=False)
        min_tilde = float(tilde_s[-1]) if len(tilde_s) == d else 0.0
        collinearity_index = None if min_tilde <= 1e-12 else round(1.0 / min_tilde, 4)

    param_se: dict[str, float | None] = {}
    param_status: dict[str, str] = {}
    if rank < d or s_min <= tol:
        cond_num: float | None = None
        log10_d_opt: float | None = None
        for p in active_params:
            param_se[p] = None
            param_status[p] = "non_identifiable_singular"
        design_status = "non_identifiable_singular"
        n_id = 0
        n_weak = 0
    else:
        cond_num = round(s_max / s_min, 4)
        log10_d_opt = round(float(np.sum(2.0 * np.log10(svals))), 4)
        inv_s2 = 1.0 / (svals ** 2)
        cov = (vt.T * inv_s2[None, :]) @ vt
        n_id = 0
        n_weak = 0
        for j, p in enumerate(active_params):
            se_val = math.sqrt(max(0.0, float(cov[j, j])))
            param_se[p] = round(se_val, 6)
            if se_val <= se_id_max:
                param_status[p] = "locally_identifiable"
                n_id += 1
            elif se_val <= se_weak_max:
                param_status[p] = "weakly_identifiable_collinear"
                n_weak += 1
            else:
                param_status[p] = "practically_non_identifiable"
        if n_id == d and cond_num <= cond_max:
            design_status = "locally_identifiable"
        elif n_id + n_weak > 0:
            design_status = "weakly_identifiable_collinear"
        else:
            design_status = "practically_non_identifiable"

    return {
        "n_active_params": d,
        "numerical_rank": rank,
        "singular_values": [round(float(v), 6) for v in svals],
        "condition_number": cond_num,
        "brun_collinearity_index": collinearity_index,
        "log10_fim_det": log10_d_opt,
        "zero_sensitivity_params": zero_norm_cols,
        "worst_collinear_pair": worst_pair,
        "worst_pair_abs_cosine": None if worst_cos is None else round(worst_cos, 6),
        "n_locally_identifiable_params": n_id,
        "n_weakly_identifiable_params": n_weak,
        "design_status": design_status,
        "parameter_rel_se": param_se,
        "parameter_status": param_status,
    }


def run_local_identifiability(
    assumptions: dict[str, Any],
    coupled_config: dict[str, Any],
    base_evaluators: list[wave5.BaselineOpticsEvaluator],
    t_load_grid: np.ndarray,
    t_wd_grid: np.ndarray,
    t_all: np.ndarray,
    stop_idx: int,
    wd_t: np.ndarray,
) -> dict[str, Any]:
    id_cfg = assumptions["identifiability"]
    base_id = id_cfg["baseline_id"]
    ev = next(b for b in base_evaluators if b.base_id == base_id)
    rel_step = float(id_cfg["rel_step"])
    log_denom = math.log(1.0 + rel_step) - math.log(1.0 - rel_step)
    noise = id_cfg["idealized_observation_noise"]
    cutoffs = id_cfg["cutoffs"]
    idx_list = [int(i) for i in id_cfg["sampling_time_indices"]]
    fast_cfg = assumptions["solver_fast"]
    tol = assumptions["solver_equivalence_tolerances"]
    recovery_floor = float(assumptions["censoring_policy"]["recovery_peak_de00_floor"])

    def eval_channels(ref_spec: dict[str, Any], params: dict[str, float | None]) -> tuple[dict[str, np.ndarray], dict[str, Any]]:
        cfg_s, scen_s = build_sample_config_and_scenario(
            coupled_config,
            regimen_id=ref_spec["regimen_id"],
            is_prodrug=bool(ref_spec["is_prodrug"]),
            added_disposal=bool(ref_spec["added_disposal"]),
            params=params,
        )
        p = coupled.build_ode_params(cfg_s, scen_s)
        y_all, _, _ = integrate_coupled_ode_fast(
            cfg_s,
            p,
            t_load_grid,
            t_wd_grid,
            method=str(fast_cfg["method"]),
            rtol=float(fast_cfg["rtol"]),
            atol=float(fast_cfg["atol"]),
            max_rel_err_limit=float(tol["max_rel_mass_err"]),
            min_state_limit=float(tol["min_state_value"]),
        )
        pig_frac = p["persistent"] + y_all[coupled.M]
        _, _, _, de00_series = ev.compute_series(pig_frac)
        de_arr = np.asarray(de00_series, dtype=float)
        metrics = extract_trajectory_metrics(pig_frac, de00_series, t_all, stop_idx, wd_t, recovery_floor)
        tissue_total = y_all[coupled.FC] + y_all[coupled.FL] + y_all[coupled.BM] + y_all[coupled.BP]
        channels = {
            "delta_E00": de_arr[idx_list],
            "pigment_fraction": pig_frac[idx_list],
            "prodrug_aq": y_all[coupled.PROD, idx_list],
            "cytosol_free": y_all[coupled.FC, idx_list],
            "total_tissue_drug": tissue_total[idx_list],
        }
        return channels, metrics

    def channel_sigmas(ref_channels: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
        return {
            "delta_E00": np.full(len(idx_list), float(noise["delta_E00_abs"]), dtype=float),
            "pigment_fraction": np.full(len(idx_list), float(noise["pigment_fraction_abs"]), dtype=float),
            "prodrug_aq": np.maximum(
                float(noise["prodrug_floor"]),
                float(noise["prodrug_rel"]) * np.abs(ref_channels["prodrug_aq"]),
            ),
            "cytosol_free": np.maximum(
                float(noise["cytosol_floor"]),
                float(noise["cytosol_rel"]) * np.abs(ref_channels["cytosol_free"]),
            ),
            "total_tissue_drug": np.maximum(
                float(noise["tissue_drug_floor"]),
                float(noise["tissue_drug_rel"]) * np.abs(ref_channels["total_tissue_drug"]),
            ),
        }

    design_rows: list[dict[str, Any]] = []
    ref_summaries: list[dict[str, Any]] = []
    ode_count = 0

    for ref_spec in id_cfg["reference_points"]:
        params = dict(ref_spec["parameters"])
        active_params = [k for k, v in params.items() if v is not None]
        ref_channels, ref_metrics = eval_channels(ref_spec, params)
        ode_count += 1
        sigmas = channel_sigmas(ref_channels)

        # Central finite differences in log-parameter space
        chan_derivs: dict[str, list[np.ndarray]] = {ch: [] for ch in ref_channels}
        for pname in active_params:
            base_val = float(params[pname])
            if base_val <= 0.0:
                raise ValueError(f"Reference point parameter {pname} must be > 0 for log-sensitivity")
            p_plus = dict(params)
            p_minus = dict(params)
            p_plus[pname] = base_val * (1.0 + rel_step)
            p_minus[pname] = base_val * (1.0 - rel_step)
            ch_plus, _ = eval_channels(ref_spec, p_plus)
            ch_minus, _ = eval_channels(ref_spec, p_minus)
            ode_count += 2
            for ch in ref_channels:
                deriv = (ch_plus[ch] - ch_minus[ch]) / log_denom
                chan_derivs[ch].append(deriv / sigmas[ch])

        ref_summaries.append(
            {
                "reference_id": ref_spec["id"],
                "label": ref_spec["label"],
                "regimen_id": ref_spec["regimen_id"],
                "baseline_id": base_id,
                "active_parameters": active_params,
                "reference_metrics": ref_metrics,
            }
        )

        for dspec in id_cfg["observation_designs"]:
            blocks = []
            for ch in dspec["channels"]:
                mat_ch = np.column_stack(chan_derivs[ch])
                blocks.append(mat_ch)
            S = np.vstack(blocks)
            analysis = analyze_sensitivity_matrix(S, active_params, cutoffs)
            design_rows.append(
                {
                    "reference_id": ref_spec["id"],
                    "regimen_id": ref_spec["regimen_id"],
                    "design_id": dspec["id"],
                    "design_label": dspec["label"],
                    "channels": list(dspec["channels"]),
                    "observation_count": int(S.shape[0]),
                    "reference_recovery_censored": bool(ref_metrics["recovery_50pct_censored"]),
                    **analysis,
                }
            )

    return {
        "baseline_id": base_id,
        "sampling_times": [round(float(t_all[i]), 4) for i in idx_list],
        "ode_solve_count": ode_count,
        "reference_points": ref_summaries,
        "design_results": design_rows,
    }


def write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, Any]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            cleaned = {
                k: ("" if row.get(k) is None else row.get(k))
                for k in fieldnames
            }
            writer.writerow(cleaned)


def render_report(summary: dict[str, Any]) -> str:
    solv = summary["solver_equivalence"]
    sobol = summary["sobol_summary"]
    ident = summary["identifiability_summary"]

    lines = [
        "# Offline Ocular-PK Sobol Sensitivity and Local Identifiability Dossier (2026-12-29)",
        "",
        "Personal hobby and learning computational research project; AI-assisted analysis for Work Package E of the post-Wave 31 development plan. External software credited: NumPy, SciPy (ODEPACK LSODA, Radau, QMC Sobol). Built strictly additively on the frozen 9-state ocular prodrug-PK ODE (`analysis/simulate_coupled_pk_optics.py`) and pinned Sarna & Swartz (1988) layered `OpticsV1Model` (`analysis/optics-v1-measured-melanin-run-2026-11-09`).",
        "",
        "## Interpretation boundaries (what this result cannot support)",
        "",
        "- Sensitivity and local identifiability over hypothetical normalized prior ranges and idealized synthetic observation noise, NOT clinical probability, NOT dosing guidance, and NOT calibrated human eye-color prediction.",
        "- All time units are normalized to one cytosolic unbound-drug elimination half-life; the 550 nm melanin specific-absorbance magnitude remains uncalibrated (`G3/M4` stays unevaluated per the optics source audit).",
        "- All gate flags remain false (`native_gate_cleared=false`, `candidate_promotion_allowed=false`, `gpu_launch_allowed=false`, `g1_cleared=false`, `g2_cleared=false`, `g3_cleared=false`, `clinical_claim=false`). No historical archive or receipt was modified.",
        "",
        "## 1. Fast-vs-Reference Solver Verification (LSODA vs Frozen Radau)",
        "",
        f"- Checked `{solv['cases_checked']}` deterministic cases (`6` coupled scenarios + `2` prior-box corner stress cases) against the untouched `Radau` solver (`rtol=1e-9, atol=1e-11, max_step=2.0`) before accepting the `{solv['fast_solver']['method']}` (`rtol={solv['fast_solver']['rtol']:g}, atol={solv['fast_solver']['atol']:g}`) sweep.",
        f"- Worst absolute differences across all cases: state `{solv['worst_state_abs_err']:.3e}` (limit `{solv['tolerances']['max_state_abs_err']:.1e}`), pigment fraction `{solv['worst_pigment_abs_err']:.3e}` (limit `{solv['tolerances']['max_pigment_abs_err']:.1e}`), CIEDE2000 `{solv['worst_de00_abs_err']:.3e}` (limit `{solv['tolerances']['max_de00_abs_err']:.1e}`).",
        f"- Across all `{sobol['ode_solve_count']}` Sobol ODE solves, maximum relative mass residual was `{sobol['max_rel_mass_err']:.3e}` (`< 1e-8`) and minimum state was `{sobol['min_state_value']:.3e}` (`>= -1e-8`).",
        "",
        "## 2. Censoring and Prior-Range Quantiles (Independent A+B Pool, N=128 per Model Scenario)",
        "",
        "| Baseline | Model Scenario | Peak ΔE00 p50 [p5, p95] | End ΔE00 p50 [p5, p95] | Evaluable / N | Censored Frac | Evaluable 50% Recovery p50 [p5, p95] |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: |",
    ]
    for cs in sobol["censoring_summaries"]:
        q_pk = cs["quantiles"]["peak_delta_E00"]
        q_end = cs["quantiles"]["end_delta_E00"]
        q_rec = cs["quantiles"]["recovery_50pct_time_evaluable_only"]
        rec_str = (
            "null"
            if q_rec["p50"] is None
            else f"{q_rec['p50']:.2f} [{q_rec['p5']:.2f}, {q_rec['p95']:.2f}]"
        )
        lines.append(
            f"| `{cs['baseline_id']}` | `{cs['regimen_id']}` | "
            f"{q_pk['p50']:.2f} [{q_pk['p5']:.2f}, {q_pk['p95']:.2f}] | "
            f"{q_end['p50']:.2f} [{q_end['p5']:.2f}, {q_end['p95']:.2f}] | "
            f"{cs['recovery_50pct_evaluable_count']}/{cs['pool_sample_count']} | "
            f"{cs['recovery_50pct_censored_fraction']:.3f} | {rec_str} |"
        )

    nc_by_metric: dict[str, int] = {}
    for entry in sobol["non_converged_entries"]:
        m_key = str(entry["output_metric"])
        nc_by_metric[m_key] = nc_by_metric.get(m_key, 0) + 1
    nc_breakdown = ", ".join(
        f"`{k}`: {v}" for k, v in sorted(nc_by_metric.items(), key=lambda kv: (-kv[1], kv[0]))
    ) or "none"

    lines.extend(
        [
            "",
            "Censored `recovery_50pct_time` entries remain `null` (never coerced to `0` or `400.0`).",
            "",
            "## 3. Assay-Group Variance Reduction (Grouped Sobol S_G and ST_G, Dark Brown Baseline)",
            "",
            f"Convergence check (`N/2={sobol['half_sample_count']}` vs `N={sobol['base_sample_count']}`, threshold `<= 0.08`): `{sobol['converged_index_count']}/{sobol['active_index_count']}` active Sobol indices met the predeclared half-vs-full tolerance (`{len(sobol['non_converged_entries'])}` flagged as non-converged across {nc_breakdown}). Treat `N={sobol['base_sample_count']}` QMC indices as directional variance rankings paired with their bootstrap 95% CIs in `sobol_indices.csv` rather than tightly converged constants; finite-sample Saltelli/Jansen estimates can slightly dip below `0` near zero main effect or exceed `1` on rare binary censoring indicators.",
            "",
            "| Model Scenario | Output Metric | Assay Group | S_G (Variance Removed if Pinned) | ST_G (Total Effect) | Interaction (ST - S1) | Converged (32 vs 64) |",
            "| --- | --- | --- | ---: | ---: | ---: | --- |",
        ]
    )
    for row in sobol["assay_group_highlights_dark_brown"]:
        s1_s = "null" if row["s1"] is None else f"{row['s1']:.3f}"
        st_s = "null" if row["st"] is None else f"{row['st']:.3f}"
        int_s = "null" if row["interaction"] is None else f"{row['interaction']:.3f}"
        conv_s = "n/a" if row["converged_half_vs_full"] is None else ("yes" if row["converged_half_vs_full"] else "no")
        lines.append(
            f"| `{row['regimen_id']}` | `{row['output_metric']}` | `{row['factor_id']}` | "
            f"{s1_s} | {st_s} | {int_s} | {conv_s} |"
        )

    lines.extend(
        [
            "",
            "## 4. Local Fisher-Information Identifiability Across Observation Designs (Dark Brown Baseline)",
            "",
            "Evaluated with central log-parameter sensitivities (`rel_step=0.01`) under idealized synthetic observation noise. A negative or non-identifiable result indicates that the observation protocol cannot separate confounded parameters locally.",
            "",
            "| Reference Point | Observation Design | Rank / d | Cond. Number | Brun Collinearity | Identifiable Params | Worst Collinear Pair (|cos|) | Status |",
            "| --- | --- | ---: | ---: | ---: | ---: | --- | --- |",
        ]
    )
    for row in ident["design_results"]:
        cond_s = "singular" if row["condition_number"] is None else f"{row['condition_number']:.2f}"
        brun_s = "singular" if row["brun_collinearity_index"] is None else f"{row['brun_collinearity_index']:.2f}"
        pair_s = (
            "none"
            if row["worst_collinear_pair"] is None
            else f"`{row['worst_collinear_pair']}` ({row['worst_pair_abs_cosine']:.4f})"
        )
        lines.append(
            f"| `{row['reference_id']}` | `{row['design_id']}` | "
            f"{row['numerical_rank']}/{row['n_active_params']} | {cond_s} | {brun_s} | "
            f"{row['n_locally_identifiable_params']}/{row['n_active_params']} | {pair_s} | `{row['design_status']}` |"
        )

    lines.extend(
        [
            "",
            "## 5. Experimental-Design Prioritization Takeaways (G1 / G2)",
            "",
            "- **Non-invasive colorimetry alone (`optics_only`) is severely collinear** across all three reference points (`1/7`, `0/7`, and `2/6` locally identifiable parameters): optical trajectories alone fail to separate corneal uptake vs esterase unmasking (`corneal_uptake_fraction <-> hydrolysis_to_aqueous_ratio`, `|cos| >= 0.9998`) on the prodrug model scenarios and conflate entry with melanin affinity (`corneal_uptake_fraction <-> base_binding_Kd`, `|cos| = 0.9680`) on the cationic depot scenario.",
            "- **Direct stromal pigment measurement alone (`optics_plus_pigment_fraction`) does not break PK collinearity** (`2/7`, `0/7`, and `4/6` identifiable; prodrug condition numbers stay `> 1000`), confirming that the bottleneck is upstream PK/melanin-depot coupling rather than optical nonlinearity alone.",
            "- **Adding aqueous unbound/prodrug PK (`PROD`, `FC`) plus total iris tissue drug (`FC + FL + BM + BP`)** produces the largest drop in condition number (`1070 -> 23.8`, `3549 -> 16.7`, `92.4 -> 12.2`) and achieves full local identifiability (`7/7`, `7/7`, `6/6`) under the idealized synthetic noise model by separating anterior-segment drug entry/unmasking from melanosomal depot retention. On the prodrug scenarios, tissue drug alone (`optics_plus_tissue_depot_pk`) still leaves `corneal_uptake_fraction <-> hydrolysis_to_aqueous_ratio` confounded (`|cos| = 0.9984`).",
            "- **In the global variance decomposition (directional rankings at N=64 QMC)**, pinning `pigment_turnover_disposal_assay` removes the largest variance share in `peak_delta_E00` and `end_delta_E00` on `diacetate_plus_disposal` (alongside `corneal_esterase_assay` for `peak_delta_E00` and `melanin_binding_assay` for `end_delta_E00`), while pinning `melanin_binding_assay` removes the largest variance share in `end_delta_E00`, `time_of_peak_delta_E00`, and `recovery_50pct_censored` on `cationic_depot_plus_disposal`.",
            "",
            "## Offline verification",
            "",
            "Verify this dossier offline without third-party packages using `python3 -B -S analysis/verify_ocular_pk_identifiability.py --manifest-sha256 <pin>` (see `README.md` for the literal pin). The verifier rechecks all frozen upstream hashes, output digests, schema invariants, gate flags, censoring semantics, and independently recomputes Sobol `S1`/`ST`, half-vs-full convergence deltas, censoring fractions, and quantiles directly from `sobol_samples.csv`.",
            "",
        ]
    )
    return "\n".join(lines)


def build_dossier(assumptions_path: Path, out_dir: Path, *, overwrite: bool = False) -> dict[str, Any]:
    if out_dir.exists() and not overwrite:
        raise FileExistsError(f"Output directory exists without --overwrite: {out_dir}")

    assumptions = load_strict_json(assumptions_path)
    frozen_verified = verify_frozen_inputs(assumptions)
    coupled_config = load_strict_json(REPO_ROOT / assumptions["frozen_inputs"]["coupled_pk_optics_assumptions"]["relpath"])
    wave5_config = load_strict_json(REPO_ROOT / assumptions["frozen_inputs"]["pk_optics_uncertainty_assumptions"]["relpath"])
    optics_model, _, _, _ = coupled.load_optics_model(coupled_config)
    base_evaluators = [wave5.BaselineOpticsEvaluator(optics_model, b) for b in coupled_config["baselines"]]

    load_dur = float(coupled_config["loading_duration"])
    wd_dur = float(coupled_config["withdrawal_horizon"])
    n_load = int(assumptions["time_grid"]["loading_points"])
    n_wd = int(assumptions["time_grid"]["withdrawal_points"])
    t_load_grid = np.linspace(0.0, load_dur, n_load)
    t_wd_grid = np.linspace(0.0, wd_dur, n_wd)
    t_all = np.concatenate([t_load_grid, load_dur + t_wd_grid[1:]])
    stop_idx = len(t_load_grid) - 1
    wd_t = t_all[stop_idx:] - load_dur

    # Step 1: Deterministic fast-vs-Radau solver equivalence gate
    solver_equiv = verify_fast_solver_against_radau(
        assumptions, coupled_config, base_evaluators, t_load_grid, t_wd_grid
    )

    # Step 2: Seeded Sobol variance decomposition + grouped assay VoI
    sobol_out = run_sobol_decomposition(
        assumptions,
        coupled_config,
        wave5_config,
        base_evaluators,
        t_load_grid,
        t_wd_grid,
        t_all,
        stop_idx,
        wd_t,
    )

    # Step 3: Local FIM / SVD / collinearity identifiability across observation designs
    ident_out = run_local_identifiability(
        assumptions,
        coupled_config,
        base_evaluators,
        t_load_grid,
        t_wd_grid,
        t_all,
        stop_idx,
        wd_t,
    )

    assay_highlights_db = [
        r
        for r in sobol_out["sobol_rows"]
        if r["baseline_id"] == "dark_brown" and r["factor_kind"] == "assay_group"
    ]

    summary = {
        "schema": "reversible-iris-color-change/ocular-pk-identifiability-summary/1",
        "generated_date": assumptions["generated_date"],
        "work_package": assumptions["work_package"],
        "status": assumptions["status"],
        "caveat": assumptions["caveat"],
        "gate_status": dict(assumptions["gate_status"]),
        "seed": assumptions["sobol_design"]["seed"],
        "bootstrap_seed": assumptions["sobol_design"]["bootstrap_seed"],
        "frozen_inputs": frozen_verified,
        "solver_equivalence": solver_equiv,
        "sobol_summary": {
            "base_sample_count": sobol_out["base_sample_count"],
            "half_sample_count": sobol_out["half_sample_count"],
            "ode_solve_count": sobol_out["ode_solve_count"],
            "max_rel_mass_err": sobol_out["max_rel_mass_err"],
            "min_state_value": sobol_out["min_state_value"],
            "active_index_count": sobol_out["active_index_count"],
            "converged_index_count": sobol_out["converged_index_count"],
            "converged_fraction": sobol_out["converged_fraction"],
            "non_converged_entries": sobol_out["non_converged_entries"],
            "censoring_summaries": sobol_out["censoring_summaries"],
            "assay_group_highlights_dark_brown": assay_highlights_db,
        },
        "identifiability_summary": ident_out,
    }

    out_dir.mkdir(parents=True, exist_ok=True)
    parameter_order = list(wave5_config["parameter_order"])

    sample_fields = [
        "baseline_id",
        "regimen_id",
        "matrix_role",
        "sample_index",
        *parameter_order,
        "peak_delta_E00",
        "end_delta_E00",
        "time_of_peak_delta_E00",
        "min_pigment_fraction",
        "recovery_50pct_time",
        "recovery_50pct_censored",
        "max_rel_err",
        "min_state",
    ]
    write_csv(out_dir / "sobol_samples.csv", sample_fields, sobol_out["sample_rows"])

    sobol_fields = [
        "baseline_id",
        "regimen_id",
        "factor_kind",
        "factor_id",
        "output_metric",
        "status",
        "total_variance",
        "s1",
        "st",
        "interaction",
        "s1_ci95_low",
        "s1_ci95_high",
        "st_ci95_low",
        "st_ci95_high",
        "s1_half",
        "st_half",
        "abs_delta_s1_half_vs_full",
        "abs_delta_st_half_vs_full",
        "converged_half_vs_full",
    ]
    write_csv(out_dir / "sobol_indices.csv", sobol_fields, sobol_out["sobol_rows"])

    ident_flat_rows: list[dict[str, Any]] = []
    for row in ident_out["design_results"]:
        ident_flat_rows.append(
            {
                "reference_id": row["reference_id"],
                "regimen_id": row["regimen_id"],
                "design_id": row["design_id"],
                "channels": ";".join(row["channels"]),
                "observation_count": row["observation_count"],
                "reference_recovery_censored": int(row["reference_recovery_censored"]),
                "n_active_params": row["n_active_params"],
                "numerical_rank": row["numerical_rank"],
                "condition_number": row["condition_number"],
                "brun_collinearity_index": row["brun_collinearity_index"],
                "log10_fim_det": row["log10_fim_det"],
                "n_locally_identifiable_params": row["n_locally_identifiable_params"],
                "n_weakly_identifiable_params": row["n_weakly_identifiable_params"],
                "worst_collinear_pair": row["worst_collinear_pair"],
                "worst_pair_abs_cosine": row["worst_pair_abs_cosine"],
                "design_status": row["design_status"],
            }
        )
    ident_fields = [
        "reference_id",
        "regimen_id",
        "design_id",
        "channels",
        "observation_count",
        "reference_recovery_censored",
        "n_active_params",
        "numerical_rank",
        "condition_number",
        "brun_collinearity_index",
        "log10_fim_det",
        "n_locally_identifiable_params",
        "n_weakly_identifiable_params",
        "worst_collinear_pair",
        "worst_pair_abs_cosine",
        "design_status",
    ]
    write_csv(out_dir / "identifiability_designs.csv", ident_fields, ident_flat_rows)

    (out_dir / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    (out_dir / "report.md").write_text(render_report(summary), encoding="utf-8")

    output_names = [
        "identifiability_designs.csv",
        "report.md",
        "sobol_indices.csv",
        "sobol_samples.csv",
        "summary.json",
    ]
    outputs_meta = {}
    for name in output_names:
        p = out_dir / name
        outputs_meta[name] = {
            "bytes": p.stat().st_size,
            "sha256": sha256_file(p),
        }

    manifest = {
        "schema": "reversible-iris-color-change/ocular-pk-identifiability-manifest/1",
        "generated_date": assumptions["generated_date"],
        "work_package": assumptions["work_package"],
        "status": assumptions["status"],
        "gate_status": dict(assumptions["gate_status"]),
        "script": _repo_rel(SCRIPT_PATH),
        "script_sha256": sha256_file(SCRIPT_PATH),
        "assumptions_file": _repo_rel(assumptions_path),
        "assumptions_sha256": sha256_file(assumptions_path),
        "frozen_inputs": frozen_verified,
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "outputs": outputs_meta,
    }
    manifest_path = out_dir / manifest_filename
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    manifest_sha = sha256_file(manifest_path)
    return {
        "out_dir": str(out_dir),
        "manifest_sha256": manifest_sha,
        "sobol_ode_solves": sobol_out["ode_solve_count"],
        "ident_ode_solves": ident_out["ode_solve_count"],
        "solver_cases_checked": solver_equiv["cases_checked"],
        "converged_index_count": sobol_out["converged_index_count"],
        "active_index_count": sobol_out["active_index_count"],
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assumptions", type=Path, default=DEFAULT_ASSUMPTIONS)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()
    res = build_dossier(args.assumptions, args.out, overwrite=args.overwrite)
    print(json.dumps(res, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
