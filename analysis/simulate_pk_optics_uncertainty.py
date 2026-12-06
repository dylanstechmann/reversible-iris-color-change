#!/usr/bin/env python3
"""Wave 5 LHS Parameter Uncertainty & PRCC Sensitivity Sweep (2026-12-06).

Personal hobby and learning computational research project; AI-assisted
implementation coupling Latin Hypercube Sampling (LHS) across 7 uncalibrated
biophysical/PK priors into the 9-state prodrug ocular-PK ODE and the untouched
pinned Sarna & Swartz (1988) layered `OpticsV1Model`.

Outputs sensitivity quantiles, Spearman rho, Partial Rank Correlation
Coefficients (PRCC), censoring accounting for 50% post-withdrawal color
recovery, a deterministic SVG overview, Markdown report, and SHA-256 receipt.

Caveat: Sensitivity over hypothetical prior ranges, NOT clinical probability.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import platform
import sys
from pathlib import Path
from typing import Any

import numpy as np
import scipy
from scipy.stats import rankdata

SCRIPT_PATH = Path(__file__).resolve()
ANALYSIS_DIR = Path(__file__).resolve().parent
REPO_ROOT = Path(__file__).resolve().parent.parent
if str(ANALYSIS_DIR) not in sys.path:
    sys.path.insert(0, str(ANALYSIS_DIR))

import simulate_coupled_pk_optics as coupled

DEFAULT_ASSUMPTIONS = ANALYSIS_DIR / "pk_optics_uncertainty_assumptions.json"
DEFAULT_OUT = ANALYSIS_DIR / "pk-optics-uncertainty-run-2026-12-06"
SVG_HASHSALT = "iris-pk-optics-uncertainty-2026-12-06"
QUANTILE_LEVELS = [("p5", 5.0), ("p25", 25.0), ("p50", 50.0), ("p75", 75.0), ("p95", 95.0)]
QUANTILE_METRICS = [
    "peak_delta_E00",
    "end_delta_E00",
    "time_of_peak_delta_E00",
    "recovery_50pct_time",
]


def _repo_rel_or_str(path: Path) -> str:
    resolved = path.resolve()
    try:
        return resolved.relative_to(REPO_ROOT.resolve()).as_posix()
    except ValueError:
        return str(resolved)


def generate_lhs_unit(n_samples: int, n_dims: int, rng: np.random.Generator) -> np.ndarray:
    """Generate a stratified Latin Hypercube sample matrix in [0, 1)^(n_samples, n_dims)."""
    if n_samples <= 0:
        raise ValueError(f"sample_count must be positive, got {n_samples}")
    if n_dims <= 0:
        raise ValueError(f"n_dims must be positive, got {n_dims}")
    u = np.empty((n_samples, n_dims), dtype=float)
    for j in range(n_dims):
        perm = rng.permutation(n_samples)
        jitter = rng.random(n_samples)
        u[:, j] = (perm + jitter) / float(n_samples)
    return u


def transform_prior(u_col: np.ndarray, prior: dict[str, Any]) -> list[float | None]:
    """Map unit [0, 1) LHS draws onto the declared prior distribution."""
    dist = prior["distribution"]
    if dist == "fixed":
        val = prior["value"]
        return [None if val is None else float(val)] * len(u_col)
    lo = float(prior["min"])
    hi = float(prior["max"])
    if hi < lo:
        raise ValueError(f"Prior max {hi} < min {lo}")
    if dist == "uniform":
        vals = lo + u_col * (hi - lo)
        return [float(v) for v in vals]
    if dist == "log_uniform":
        if lo <= 0.0 or hi <= 0.0:
            raise ValueError(f"log_uniform prior bounds must be positive: [{lo}, {hi}]")
        log_lo = math.log(lo)
        log_hi = math.log(hi)
        vals = np.exp(log_lo + u_col * (log_hi - log_lo))
        return [float(v) for v in vals]
    raise ValueError(f"Unsupported prior distribution: {dist!r}")


def sample_regimen_priors(
    regimen: dict[str, Any],
    parameter_order: list[str],
    n_samples: int,
    rng: np.random.Generator,
) -> list[dict[str, float | None]]:
    """Sample LHS parameter dictionaries for one regimen."""
    priors = regimen["priors"]
    active_params = [p for p in parameter_order if priors[p]["distribution"] != "fixed"]
    u_mat = generate_lhs_unit(n_samples, len(active_params), rng) if active_params else np.empty((n_samples, 0))
    active_idx = {p: idx for idx, p in enumerate(active_params)}

    cols: dict[str, list[float | None]] = {}
    for p in parameter_order:
        prior = priors[p]
        if prior["distribution"] == "fixed":
            val = prior["value"]
            cols[p] = [None if val is None else float(val)] * n_samples
        else:
            cols[p] = transform_prior(u_mat[:, active_idx[p]], prior)

    return [{p: cols[p][i] for p in parameter_order} for i in range(n_samples)]


class BaselineOpticsEvaluator:
    """Exact precomputed-wavelength evaluator for a fixed optical baseline on OpticsV1Model.

    Precomputes wavelength-dependent backscatter B(wl), IPE reflectance rho(wl), and
    baseline absorbance A0(wl) once per baseline using the exact pinned `OpticsV1Model`
    coefficients, guaranteeing numerical equivalence to `optics_model.compute(...)`
    while evaluating trajectories in vectorized NumPy.
    """

    def __init__(self, optics_model: Any, base: dict[str, Any]) -> None:
        self.base_id = base["id"]
        self.base_opt = optics_model.compute(base["M_eu0"], base["M_ph0"], M_ipe=base["M_ipe"])
        self.phi = float(optics_model.assumptions["path_fraction"])
        L_s = float(optics_model.geom["stromal_thickness_cm"])
        ipe_base = float(optics_model.ipe["ipe_base_reflectance"])
        M_ipe = float(base["M_ipe"])
        M_eu0 = float(base["M_eu0"])
        M_ph0 = float(base["M_ph0"])

        B_list = []
        rho_list = []
        A0_list = []
        for wl in optics_model.wls:
            eu_eps, ph_eps = optics_model.absorption_mass_coefficient(wl)
            _, mus_back = optics_model.scattering_coefficient(wl)
            B_wl = min(1.0 - math.exp(-mus_back * L_s), 1.0)
            rho_wl = ipe_base * math.exp(-2.0 * eu_eps * M_ipe)
            A0_wl = eu_eps * M_eu0 + ph_eps * M_ph0
            B_list.append(B_wl)
            rho_list.append(rho_wl)
            A0_list.append(A0_wl)

        self.B = np.asarray(B_list, dtype=float)
        self.one_minus_B_rho = (1.0 - self.B) * np.asarray(rho_list, dtype=float)
        self.A0 = np.asarray(A0_list, dtype=float)
        self.weights = np.asarray(optics_model.colorimetry["weights"], dtype=float)
        self.white = np.asarray(optics_model.colorimetry["white"], dtype=float)
        self._delta3 = (6.0 / 29.0) ** 3
        self._lin_slope = 1.0 / (3.0 * (6.0 / 29.0) ** 2)
        self._lin_offset = 4.0 / 29.0

    def compute_series(self, pig_frac: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, list[float]]:
        """Evaluate (L*, a*, b*, ΔE00) across an array of pigment fractions."""
        pf = np.asarray(pig_frac, dtype=float)[:, None]
        A = pf * self.A0[None, :]
        R = self.B[None, :] * np.exp(-2.0 * self.phi * A) + self.one_minus_B_rho[None, :] * np.exp(-2.0 * A)
        R = np.clip(R, 0.0, 1.0)

        xyz = (R @ self.weights) / self.white[None, :]
        f = np.where(
            xyz > self._delta3,
            np.cbrt(np.maximum(xyz, 0.0)),
            xyz * self._lin_slope + self._lin_offset,
        )
        L_star = 116.0 * f[:, 1] - 16.0
        a_star = 500.0 * (f[:, 0] - f[:, 1])
        b_star = 200.0 * (f[:, 1] - f[:, 2])

        de00: list[float] = []
        for idx in range(len(L_star)):
            lab_pt = {
                "L_star": float(L_star[idx]),
                "a_star": float(a_star[idx]),
                "b_star": float(b_star[idx]),
            }
            if not (
                math.isfinite(lab_pt["L_star"])
                and math.isfinite(lab_pt["a_star"])
                and math.isfinite(lab_pt["b_star"])
            ):
                raise ValueError(f"Non-finite CIELAB coordinate encountered for baseline {self.base_id}")
            val = coupled.ciede2000(self.base_opt, lab_pt)
            if not math.isfinite(val):
                raise ValueError(f"Non-finite CIEDE2000 encountered for baseline {self.base_id}")
            de00.append(val)

        return L_star, a_star, b_star, de00


def compute_spearman_and_prcc(
    param_columns: dict[str, list[float | None]],
    y_values: list[float],
    parameter_order: list[str],
) -> list[dict[str, Any]]:
    """Compute Spearman rho and PRCC with fail-closed zero-variance and singularity guards."""
    n = len(y_values)
    if n < 2 or not all(math.isfinite(v) for v in y_values):
        return [
            {
                "parameter": p,
                "spearman_rho": None,
                "prcc": None,
                "abs_prcc": None,
                "status": "undefined_invalid_output",
                "note": "Insufficient or non-finite output values",
            }
            for p in parameter_order
        ]

    y_arr = np.asarray(y_values, dtype=float)
    y_rank = rankdata(y_arr, method="average")
    y_std = float(np.std(y_rank))
    if y_std == 0.0:
        return [
            {
                "parameter": p,
                "spearman_rho": None,
                "prcc": None,
                "abs_prcc": None,
                "status": "undefined_zero_variance",
                "note": "Zero variance in output metric ranks",
            }
            for p in parameter_order
        ]

    ranks: dict[str, np.ndarray] = {}
    inactive_reasons: dict[str, str] = {}
    for p in parameter_order:
        col = param_columns[p]
        if len(col) != n:
            raise ValueError(f"Parameter column {p!r} length {len(col)} != {n}")
        if any(v is None for v in col):
            inactive_reasons[p] = "Fixed/not applicable for this regimen (contains null)"
            continue
        arr = np.asarray([float(v) for v in col], dtype=float)
        if not np.all(np.isfinite(arr)):
            inactive_reasons[p] = "Non-finite parameter entries"
            continue
        r = rankdata(arr, method="average")
        if float(np.std(r)) == 0.0:
            inactive_reasons[p] = "Zero variance in parameter ranks"
            continue
        ranks[p] = r

    active_params = [p for p in parameter_order if p in ranks]
    y_centered = y_rank - np.mean(y_rank)
    y_norm = float(np.linalg.norm(y_centered))

    results: list[dict[str, Any]] = []
    for p in parameter_order:
        if p in inactive_reasons:
            results.append(
                {
                    "parameter": p,
                    "spearman_rho": None,
                    "prcc": None,
                    "abs_prcc": None,
                    "status": "undefined_zero_variance",
                    "note": inactive_reasons[p],
                }
            )
            continue

        x_rank = ranks[p]
        x_centered = x_rank - np.mean(x_rank)
        x_norm = float(np.linalg.norm(x_centered))
        rho = float(np.dot(x_centered, y_centered) / (x_norm * y_norm))
        rho = max(-1.0, min(1.0, rho))

        others = [q for q in active_params if q != p]
        if not others:
            prcc_val: float | None = rho
            status = "ok"
            note = "Single active predictor; PRCC equals Spearman rho"
        else:
            Z = np.column_stack([np.ones(n, dtype=float), *[ranks[q] for q in others]])
            if n <= Z.shape[1] or int(np.linalg.matrix_rank(Z)) < Z.shape[1]:
                prcc_val = None
                status = "undefined_singular_rank_matrix"
                note = "Covariate rank matrix is rank-deficient or underdetermined"
            else:
                beta_x, _, _, _ = np.linalg.lstsq(Z, x_rank, rcond=None)
                beta_y, _, _, _ = np.linalg.lstsq(Z, y_rank, rcond=None)
                res_x = x_rank - Z @ beta_x
                res_y = y_rank - Z @ beta_y
                norm_rx = float(np.linalg.norm(res_x))
                norm_ry = float(np.linalg.norm(res_y))
                if norm_rx <= 1e-12 or norm_ry <= 1e-12:
                    prcc_val = None
                    status = "undefined_singular_rank_matrix"
                    note = "Rank residuals collapsed to zero (collinear covariate/output)"
                else:
                    raw_prcc = float(np.dot(res_x, res_y) / (norm_rx * norm_ry))
                    prcc_val = max(-1.0, min(1.0, raw_prcc))
                    status = "ok"
                    note = ""

        results.append(
            {
                "parameter": p,
                "spearman_rho": round(rho, 6),
                "prcc": None if prcc_val is None else round(prcc_val, 6),
                "abs_prcc": None if prcc_val is None else round(abs(prcc_val), 6),
                "status": status,
                "note": note,
            }
        )
    return results


def _compute_quantiles(values: list[float]) -> dict[str, float | None]:
    if not values:
        return {q_name: None for q_name, _ in QUANTILE_LEVELS}
    arr = np.asarray(values, dtype=float)
    if not np.all(np.isfinite(arr)):
        raise ValueError("Non-finite values passed to quantile calculation")
    return {
        q_name: round(float(np.percentile(arr, pct)), 4)
        for q_name, pct in QUANTILE_LEVELS
    }


def evaluate_uncertainty_sweep(
    uncertainty_config: dict[str, Any],
    coupled_config: dict[str, Any],
    optics_model: Any,
) -> dict[str, Any]:
    """Run the full LHS uncertainty sweep across all regimens and optical baselines."""
    seed = int(uncertainty_config["seed"])
    n_samples = int(uncertainty_config["sample_count"])
    rng = np.random.default_rng(seed)

    load_dur = float(coupled_config["loading_duration"])
    wd_dur = float(coupled_config["withdrawal_horizon"])
    n_load = int(uncertainty_config["time_grid"]["loading_points"])
    n_wd = int(uncertainty_config["time_grid"]["withdrawal_points"])
    t_load_grid = np.linspace(0.0, load_dur, n_load)
    t_wd_grid = np.linspace(0.0, wd_dur, n_wd)[1:]
    t_all = np.concatenate([t_load_grid, load_dur + t_wd_grid])
    stop_idx = len(t_load_grid) - 1
    wd_t = t_all[stop_idx:] - load_dur

    max_rel_err_limit = float(uncertainty_config["invariants"]["max_rel_err_limit"])
    min_state_limit = float(uncertainty_config["invariants"]["min_state_limit"])
    clear_shift_thresh = float(uncertainty_config["invariants"]["clear_shift_de00_threshold"])
    recovery_floor = float(uncertainty_config["invariants"]["recovery_peak_de00_floor"])
    parameter_order = list(uncertainty_config["parameter_order"])
    output_metrics_prcc = list(uncertainty_config["output_metrics_for_prcc"])

    baseline_evaluators = [BaselineOpticsEvaluator(optics_model, b) for b in coupled_config["baselines"]]

    # 1. Solve ODEs per (regimen, sample) — 2 regimens * N samples
    regimen_solutions: list[tuple[dict[str, Any], list[dict[str, Any]]]] = []
    global_max_rel_err = 0.0
    global_min_state = float("inf")
    ode_integration_count = 0

    for regimen in uncertainty_config["regimens"]:
        sampled_rows = sample_regimen_priors(regimen, parameter_order, n_samples, rng)
        solved_samples: list[dict[str, Any]] = []
        for s_idx, params in enumerate(sampled_rows):
            cfg_sample = dict(coupled_config)
            cfg_sample["base_binding_Kd"] = float(params["base_binding_Kd"])
            cfg_sample["hypothetical_native_pigment_half_time"] = float(
                params["hypothetical_native_pigment_half_time"]
            )
            cfg_sample["hypothetical_added_disposal_half_time"] = float(
                params["hypothetical_added_disposal_half_time"]
            )

            scen_sample = {
                "id": regimen["id"],
                "is_prodrug": bool(regimen["is_prodrug"]),
                "added_disposal": bool(regimen["added_disposal"]),
                "corneal_uptake_fraction": float(params["corneal_uptake_fraction"]),
                "hydrolysis_to_aqueous_ratio": params["hydrolysis_to_aqueous_ratio"],
                "melanin_capacity": float(params["melanin_capacity"]),
                "persistent_fraction": float(params["persistent_fraction"]),
            }

            p = coupled.build_ode_params(cfg_sample, scen_sample)
            sol_load, sol_wd, err = coupled.integrate_coupled_ode(cfg_sample, p)
            ode_integration_count += 1
            min_state = min(float(np.min(sol_load.y)), float(np.min(sol_wd.y)))
            if not math.isfinite(err) or err >= max_rel_err_limit:
                raise ValueError(
                    f"Mass conservation residual {err} >= {max_rel_err_limit} on "
                    f"regimen={regimen['id']}, sample={s_idx}"
                )
            if not math.isfinite(min_state) or min_state < min_state_limit:
                raise ValueError(
                    f"Negative state {min_state} < {min_state_limit} on "
                    f"regimen={regimen['id']}, sample={s_idx}"
                )
            global_max_rel_err = max(global_max_rel_err, err)
            global_min_state = min(global_min_state, min_state)

            y_load = sol_load.sol(t_load_grid)
            y_wd = sol_wd.sol(t_wd_grid)
            y_all = np.concatenate([y_load, y_wd], axis=1)
            pig_frac = p["persistent"] + y_all[coupled.M]
            solved_samples.append(
                {
                    "sample_index": s_idx,
                    "params": params,
                    "pig_frac": pig_frac,
                    "max_rel_err": err,
                    "min_state": min_state,
                }
            )
        regimen_solutions.append((regimen, solved_samples))

    # 2. Evaluate across optical baselines and aggregate quantiles + PRCC
    lhs_rows: list[dict[str, Any]] = []
    quantile_rows: list[dict[str, Any]] = []
    quantile_summary_entries: list[dict[str, Any]] = []
    prcc_rows: list[dict[str, Any]] = []

    for base_eval in baseline_evaluators:
        base_id = base_eval.base_id
        for regimen, solved_samples in regimen_solutions:
            reg_id = regimen["id"]
            group_records: list[dict[str, Any]] = []

            for item in solved_samples:
                _, _, _, de00_series = base_eval.compute_series(item["pig_frac"])
                de_arr = np.asarray(de00_series, dtype=float)
                peak_idx = int(np.argmax(de_arr))
                peak_de00 = float(de_arr[peak_idx])
                peak_t = float(t_all[peak_idx])
                end_de00 = float(de_arr[-1])

                wd_de = de_arr[stop_idx:]
                peak_after_stop_idx = int(np.argmax(wd_de))
                rec_50: float | None = None
                if peak_de00 > recovery_floor:
                    for k in range(peak_after_stop_idx, len(wd_de)):
                        if wd_de[k] <= 0.5 * peak_de00:
                            rec_50 = round(float(wd_t[k]), 2)
                            break
                censored = rec_50 is None

                row = {
                    "baseline_id": base_id,
                    "regimen_id": reg_id,
                    "sample_index": item["sample_index"],
                    **{
                        p: (None if item["params"][p] is None else round(float(item["params"][p]), 8))
                        for p in parameter_order
                    },
                    "peak_delta_E00": round(peak_de00, 4),
                    "end_delta_E00": round(end_de00, 4),
                    "time_of_peak_delta_E00": round(peak_t, 2),
                    "recovery_50pct_time": rec_50,
                    "recovery_50pct_censored": censored,
                    "max_rel_err": item["max_rel_err"],
                }
                lhs_rows.append(row)
                group_records.append(row)

            # Quantiles with explicit censoring accounting
            evaluable_rec = [
                float(r["recovery_50pct_time"])
                for r in group_records
                if (not r["recovery_50pct_censored"]) and r["recovery_50pct_time"] is not None
            ]
            evaluable_count = len(evaluable_rec)
            censored_count = len(group_records) - evaluable_count
            censored_fraction = round(censored_count / float(len(group_records)), 6)
            clear_shift_fraction = round(
                sum(1 for r in group_records if float(r["peak_delta_E00"]) >= clear_shift_thresh)
                / float(len(group_records)),
                6,
            )

            metric_quantiles: dict[str, dict[str, float | None]] = {
                "peak_delta_E00": _compute_quantiles([float(r["peak_delta_E00"]) for r in group_records]),
                "end_delta_E00": _compute_quantiles([float(r["end_delta_E00"]) for r in group_records]),
                "time_of_peak_delta_E00": _compute_quantiles(
                    [float(r["time_of_peak_delta_E00"]) for r in group_records]
                ),
                "recovery_50pct_time": _compute_quantiles(evaluable_rec),
            }

            q_flat: dict[str, Any] = {
                "baseline_id": base_id,
                "regimen_id": reg_id,
                "sample_count": len(group_records),
                "interpretation_scope": "sensitivity over hypothetical prior ranges, NOT clinical probability",
            }
            for m_name in QUANTILE_METRICS:
                for q_name, _ in QUANTILE_LEVELS:
                    q_flat[f"{m_name}_{q_name}"] = metric_quantiles[m_name][q_name]
            q_flat["recovery_50pct_evaluable_count"] = evaluable_count
            q_flat["recovery_50pct_censored_count"] = censored_count
            q_flat["recovery_50pct_censored_fraction"] = censored_fraction
            q_flat["fraction_reaching_clear_shift"] = clear_shift_fraction
            quantile_rows.append(q_flat)

            quantile_summary_entries.append(
                {
                    "baseline_id": base_id,
                    "regimen_id": reg_id,
                    "regimen_label": regimen["label"],
                    "sample_count": len(group_records),
                    "interpretation_scope": "sensitivity over hypothetical prior ranges, NOT clinical probability",
                    "metrics": metric_quantiles,
                    "recovery_50pct_evaluable_count": evaluable_count,
                    "recovery_50pct_censored_count": censored_count,
                    "recovery_50pct_censored_fraction": censored_fraction,
                    "fraction_reaching_clear_shift": clear_shift_fraction,
                }
            )

            # Spearman rho & PRCC per output metric
            param_cols = {p: [r[p] for r in group_records] for p in parameter_order}
            for out_metric in output_metrics_prcc:
                y_vals = [float(r[out_metric]) for r in group_records]
                prcc_list = compute_spearman_and_prcc(param_cols, y_vals, parameter_order)
                for entry in prcc_list:
                    prcc_rows.append(
                        {
                            "baseline_id": base_id,
                            "regimen_id": reg_id,
                            "output_metric": out_metric,
                            **entry,
                        }
                    )

    return {
        "ode_integration_count": ode_integration_count,
        "evaluation_row_count": len(lhs_rows),
        "max_relative_mass_residual": global_max_rel_err,
        "min_state_value": global_min_state,
        "lhs_rows": lhs_rows,
        "quantile_rows": quantile_rows,
        "quantile_summary_entries": quantile_summary_entries,
        "prcc_rows": prcc_rows,
    }


def _csv_val(v: Any) -> Any:
    if v is None:
        return ""
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, float) and not math.isfinite(v):
        raise ValueError(f"Non-finite float {v} cannot be written to CSV")
    return v


def write_csv(path: Path, rows: list[dict[str, Any]], fieldnames: list[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: _csv_val(row[k]) for k in fieldnames})


def make_plot(
    quantile_entries: list[dict[str, Any]],
    prcc_rows: list[dict[str, Any]],
    out_svg: Path,
) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size": 8.5, "svg.hashsalt": SVG_HASHSALT})
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 8.8), layout="constrained")

    short_reg = {
        "diacetate_plus_disposal": "Diacetate + disposal",
        "cationic_depot_plus_disposal": "Cationic depot + disposal",
    }
    short_base = {
        "dark_brown": "Dark brown",
        "hazel_light_brown": "Hazel",
    }
    short_param = {
        "corneal_uptake_fraction": "Corneal uptake f_perm",
        "hydrolysis_to_aqueous_ratio": "Hydrolysis ratio k_hyd/k_aq",
        "melanin_capacity": "Melanin capacity C",
        "base_binding_Kd": "Melanin binding Kd",
        "hypothetical_native_pigment_half_time": "Native t1/2",
        "hypothetical_added_disposal_half_time": "Added disposal t1/2",
        "persistent_fraction": "Persistent pool p_pers",
    }
    colors = {
        "diacetate_plus_disposal": "#2ca02c",
        "cationic_depot_plus_disposal": "#d62728",
    }

    # Panel A & B: Quantile intervals (p5-p95 whiskers, p25-p75 box, p50 marker) for peak & end ΔE00
    for ax, metric, title in [
        (axes[0, 0], "peak_delta_E00", "A. Peak perceptual shift ΔE00 quantiles (p5–p95 / IQR / median)"),
        (axes[0, 1], "end_delta_E00", "B. End-of-withdrawal residual ΔE00 quantiles (p5–p95 / IQR / median)"),
    ]:
        y_positions = list(range(len(quantile_entries)))[::-1]
        labels = []
        for idx, entry in enumerate(quantile_entries):
            y = y_positions[idx]
            q = entry["metrics"][metric]
            col = colors.get(entry["regimen_id"], "#4c72b0")
            ax.plot([q["p5"], q["p95"]], [y, y], color=col, lw=2.0, alpha=0.65)
            ax.plot([q["p25"], q["p75"]], [y, y], color=col, lw=7.0, alpha=0.85, solid_capstyle="butt")
            ax.scatter([q["p50"]], [y], color="white", edgecolor=col, s=55, lw=1.6, zorder=4)
            labels.append(f"{short_base.get(entry['baseline_id'], entry['baseline_id'])}\n{short_reg.get(entry['regimen_id'], entry['regimen_id'])}")
        ax.axvline(5.0, color="#555555", ls="-.", lw=0.9, label="Clear shift (ΔE00 = 5)")
        ax.axvline(2.0, color="#888888", ls=":", lw=0.9, label="Just noticeable (ΔE00 = 2)")
        ax.set_yticks(y_positions)
        ax.set_yticklabels(labels, fontsize=7.6)
        ax.set_xlabel("CIEDE2000 ΔE00 vs untreated baseline")
        ax.set_title(title)
        ax.grid(axis="x", alpha=0.25)
        if metric == "peak_delta_E00":
            ax.legend(fontsize=7.0, loc="lower right")

    # Panel C & D: PRCC bars on dark_brown baseline for both regimens (peak vs end ΔE00)
    for ax, reg_id, title in [
        (axes[1, 0], "diacetate_plus_disposal", "C. PRCC drivers — Dark brown, Diacetate + disposal"),
        (axes[1, 1], "cationic_depot_plus_disposal", "D. PRCC drivers — Dark brown, Cationic depot + disposal"),
    ]:
        sub_peak = {
            r["parameter"]: r["prcc"]
            for r in prcc_rows
            if r["baseline_id"] == "dark_brown" and r["regimen_id"] == reg_id and r["output_metric"] == "peak_delta_E00"
        }
        sub_end = {
            r["parameter"]: r["prcc"]
            for r in prcc_rows
            if r["baseline_id"] == "dark_brown" and r["regimen_id"] == reg_id and r["output_metric"] == "end_delta_E00"
        }
        ordered_params = sorted(
            sub_peak.keys(),
            key=lambda p: abs(sub_peak[p]) if sub_peak[p] is not None else -1.0,
        )
        y_pos = np.arange(len(ordered_params))
        h = 0.36
        peak_vals = [0.0 if sub_peak[p] is None else float(sub_peak[p]) for p in ordered_params]
        end_vals = [0.0 if sub_end[p] is None else float(sub_end[p]) for p in ordered_params]

        ax.barh(y_pos + h / 2, peak_vals, height=h, color="#4c72b0", label="PRCC vs peak ΔE00")
        ax.barh(y_pos - h / 2, end_vals, height=h, color="#dd8452", label="PRCC vs end ΔE00")
        for i, p in enumerate(ordered_params):
            if sub_peak[p] is None and sub_end[p] is None:
                ax.text(0.03, y_pos[i], "n/a (fixed / zero variance)", va="center", fontsize=6.8, color="#555555")
        ax.axvline(0.0, color="#222222", lw=0.9)
        ax.set_xlim(-1.05, 1.05)
        ax.set_yticks(y_pos)
        ax.set_yticklabels([short_param.get(p, p) for p in ordered_params], fontsize=7.6)
        ax.set_xlabel("Partial Rank Correlation Coefficient (PRCC)")
        ax.set_title(title)
        ax.grid(axis="x", alpha=0.25)
        ax.legend(fontsize=7.2, loc="lower right")

    fig.suptitle(
        "Wave 5 Coupled Prodrug-PK -> Measured-Melanin Optics LHS Uncertainty & PRCC Sensitivity (N = 128)\n"
        "Sensitivity over hypothetical prior ranges, NOT clinical probability (Sarna & Swartz 1988 optics)",
        fontsize=10.6,
    )
    fig.savefig(out_svg, metadata={"Date": None})
    plt.close(fig)


def render_report(
    uncertainty_config: dict[str, Any],
    eval_result: dict[str, Any],
) -> str:
    n_samples = int(uncertainty_config["sample_count"])
    seed = int(uncertainty_config["seed"])
    lines = [
        "# Wave 5 Coupled Prodrug-PK -> Measured-Melanin Optics Uncertainty & PRCC Sensitivity Report (2026-12-06)",
        "",
        "*Personal hobby and learning computational research project; AI-assisted Latin Hypercube Sampling (LHS) and Partial Rank Correlation Coefficient (PRCC) sweep built on top of `analysis/simulate_coupled_pk_optics.py` and the untouched pinned Sarna & Swartz (1988) `OpticsV1Model` (`optics-v1-measured-melanin-run-2026-11-09`). External software credited: NumPy, SciPy, Matplotlib. **Sensitivity over hypothetical prior ranges, NOT clinical probability.***",
        "",
        "## Numerical Accounting & Fail-Closed Invariants",
        "",
        f"- **LHS design:** Seed `{seed}` (`np.random.default_rng({seed})`), `{n_samples}` samples per regimen × `{len(uncertainty_config['regimens'])}` regimens = `{eval_result['ode_integration_count']}` PK ODE integrations evaluated across `2` optical baselines = **`{eval_result['evaluation_row_count']}`** rows in `lhs_samples.csv`.",
        f"- **Mass conservation & non-negativity:** Maximum relative drug-mass residual across all `{eval_result['ode_integration_count']}` loading + withdrawal ODE solves = `{eval_result['max_relative_mass_residual']:.2e}` (`< 1e-8` bound); minimum ODE state = `{eval_result['min_state_value']:.2e}` (`>= -1e-8` bound).",
        "- **Explicit censoring semantics (`recovery_50pct_time`):** When `peak_delta_E00 <= 0.2` or 50% post-withdrawal color recovery is not reached within `withdrawal_horizon` (`400.0` normalized units), `recovery_50pct_censored` is `true` and `recovery_50pct_time` is `null` (JSON) / `\"\"` (CSV) rather than coerced to `0` or `400.0`. Quantiles are computed strictly over finite evaluable recovery times (reporting `null` / `\"\"` when `recovery_50pct_evaluable_count == 0`).",
        "- **Zero-variance guard in Spearman / PRCC:** Fixed or zero-variance priors (specifically `hydrolysis_to_aqueous_ratio` on `cationic_depot_plus_disposal`) yield `null` (JSON) / `\"\"` (CSV) with an explicit `undefined_zero_variance` status instead of `NaN`.",
        "",
        "## 1. Per-Regimen Sensitivity Quantiles (Hypothetical Prior Ranges, NOT Clinical Probability)",
        "",
        "| Baseline | Regimen | Peak ΔE00 p50 [p5, p95] | End ΔE00 p50 [p5, p95] | Time of Peak p50 [p5, p95] | 50% Recovery p50 [p5, p95] | Evaluable / N | Censored Frac | Clear Shift (≥5) Frac |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]

    def _fmt_band(q: dict[str, float | None]) -> str:
        if q["p50"] is None:
            return "n/a (0 evaluable)"
        return f"**{q['p50']:.2f}** [{q['p5']:.2f}, {q['p95']:.2f}]"

    for entry in eval_result["quantile_summary_entries"]:
        m = entry["metrics"]
        lines.append(
            f"| `{entry['baseline_id']}` | `{entry['regimen_id']}` | "
            f"{_fmt_band(m['peak_delta_E00'])} | {_fmt_band(m['end_delta_E00'])} | "
            f"{_fmt_band(m['time_of_peak_delta_E00'])} | {_fmt_band(m['recovery_50pct_time'])} | "
            f"{entry['recovery_50pct_evaluable_count']}/{entry['sample_count']} | "
            f"{entry['recovery_50pct_censored_fraction']:.3f} | "
            f"{entry['fraction_reaching_clear_shift']:.3f} |"
        )

    lines.extend(
        [
            "",
            "## 2. Top PRCC Sensitivity Drivers (`peak_delta_E00` & `end_delta_E00`)",
            "",
            "| Baseline | Regimen | Output | Top 3 Parameters by |PRCC| (PRCC, Spearman rho) |",
            "| --- | --- | --- | --- |",
        ]
    )

    for entry in eval_result["quantile_summary_entries"]:
        b_id = entry["baseline_id"]
        r_id = entry["regimen_id"]
        for out_m in ("peak_delta_E00", "end_delta_E00"):
            sub = [
                r
                for r in eval_result["prcc_rows"]
                if r["baseline_id"] == b_id
                and r["regimen_id"] == r_id
                and r["output_metric"] == out_m
                and r["prcc"] is not None
            ]
            sub.sort(key=lambda r: abs(float(r["prcc"])), reverse=True)
            top3 = ", ".join(
                f"`{r['parameter']}` ({r['prcc']:+.3f}, rho={r['spearman_rho']:+.3f})"
                for r in sub[:3]
            )
            lines.append(f"| `{b_id}` | `{r_id}` | `{out_m}` | {top3} |")

    lines.extend(
        [
            "",
            "![Wave 5 PK-Optics LHS Uncertainty and PRCC Sensitivity Overview](pk_optics_uncertainty_overview.svg)",
            "",
            "## Interpretation Boundaries",
            "",
            f"- {uncertainty_config['caveat']}",
            "- Results quantify global rank sensitivity across the 7 declared uniform/log-uniform priors; they do not calibrate any parameter to human iris spectra or establish clinical effect probabilities.",
        ]
    )
    return "\n".join(lines) + "\n"


def run_uncertainty_pipeline(assumptions_path: Path, out_dir: Path, *, overwrite: bool = False) -> dict[str, Any]:
    if out_dir.exists():
        if not overwrite:
            raise FileExistsError(f"Refusing to overwrite existing output directory without --overwrite: {out_dir}")
    out_dir.mkdir(parents=True, exist_ok=True)

    uncertainty_config = json.loads(assumptions_path.read_text(encoding="utf-8"))
    coupled_script_path = (ANALYSIS_DIR / uncertainty_config["coupled_pk_optics_script_relpath"]).resolve()
    coupled_assump_path = (ANALYSIS_DIR / uncertainty_config["coupled_pk_optics_assumptions_relpath"]).resolve()
    coupled_config = json.loads(coupled_assump_path.read_text(encoding="utf-8"))

    optics_model, _, optics_script_path, optics_assump_path = coupled.load_optics_model(coupled_config)
    eval_result = evaluate_uncertainty_sweep(uncertainty_config, coupled_config, optics_model)

    parameter_order = list(uncertainty_config["parameter_order"])
    lhs_fields = (
        ["baseline_id", "regimen_id", "sample_index"]
        + parameter_order
        + [
            "peak_delta_E00",
            "end_delta_E00",
            "time_of_peak_delta_E00",
            "recovery_50pct_time",
            "recovery_50pct_censored",
            "max_rel_err",
        ]
    )
    write_csv(out_dir / "lhs_samples.csv", eval_result["lhs_rows"], lhs_fields)

    quantile_fields = ["baseline_id", "regimen_id", "sample_count", "interpretation_scope"]
    for m_name in QUANTILE_METRICS:
        for q_name, _ in QUANTILE_LEVELS:
            quantile_fields.append(f"{m_name}_{q_name}")
    quantile_fields.extend(
        [
            "recovery_50pct_evaluable_count",
            "recovery_50pct_censored_count",
            "recovery_50pct_censored_fraction",
            "fraction_reaching_clear_shift",
        ]
    )
    write_csv(out_dir / "regime_quantiles.csv", eval_result["quantile_rows"], quantile_fields)

    prcc_fields = [
        "baseline_id",
        "regimen_id",
        "output_metric",
        "parameter",
        "spearman_rho",
        "prcc",
        "abs_prcc",
        "status",
        "note",
    ]
    write_csv(out_dir / "sensitivity_prcc.csv", eval_result["prcc_rows"], prcc_fields)

    make_plot(
        eval_result["quantile_summary_entries"],
        eval_result["prcc_rows"],
        out_dir / "pk_optics_uncertainty_overview.svg",
    )

    report_text = render_report(uncertainty_config, eval_result)
    (out_dir / "UNCERTAINTY_REPORT.md").write_text(report_text, encoding="utf-8")

    summary_payload = {
        "schema": "reversible-iris-color-change/pk-optics-uncertainty/1",
        "generated_date": uncertainty_config["generated_date"],
        "status": uncertainty_config["status"],
        "caveat": uncertainty_config["caveat"],
        "seed": int(uncertainty_config["seed"]),
        "sample_count_per_regimen": int(uncertainty_config["sample_count"]),
        "ode_integration_count": eval_result["ode_integration_count"],
        "evaluation_row_count": eval_result["evaluation_row_count"],
        "max_relative_mass_residual": eval_result["max_relative_mass_residual"],
        "min_state_value": eval_result["min_state_value"],
        "parameter_order": parameter_order,
        "regime_quantiles": eval_result["quantile_summary_entries"],
        "sensitivity_prcc": eval_result["prcc_rows"],
    }
    (out_dir / "summary.json").write_text(
        json.dumps(summary_payload, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )

    output_names = [
        "UNCERTAINTY_REPORT.md",
        "lhs_samples.csv",
        "pk_optics_uncertainty_overview.svg",
        "regime_quantiles.csv",
        "sensitivity_prcc.csv",
        "summary.json",
    ]
    outputs_meta = {
        fname: {
            "bytes": (out_dir / fname).stat().st_size,
            "sha256": coupled.digest(out_dir / fname),
        }
        for fname in output_names
    }

    receipt = {
        "schema": "reversible-iris-color-change/pk-optics-uncertainty-receipt/1",
        "script": "analysis/simulate_pk_optics_uncertainty.py",
        "script_sha256": coupled.digest(SCRIPT_PATH),
        "assumptions_file": _repo_rel_or_str(assumptions_path),
        "assumptions_sha256": coupled.digest(assumptions_path),
        "coupled_pk_optics_script_sha256": coupled.digest(coupled_script_path),
        "coupled_pk_optics_assumptions_sha256": coupled.digest(coupled_assump_path),
        "pinned_optics_script_sha256": coupled.digest(optics_script_path),
        "pinned_optics_assumptions_sha256": coupled.digest(optics_assump_path),
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "outputs": outputs_meta,
    }
    (out_dir / "receipt.json").write_text(
        json.dumps(receipt, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return {
        "summary": summary_payload,
        "receipt": receipt,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assumptions", type=Path, default=DEFAULT_ASSUMPTIONS)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Allow writing into an existing --out directory (default fails closed).",
    )
    args = parser.parse_args(argv)

    try:
        res = run_uncertainty_pipeline(args.assumptions, args.out, overwrite=args.overwrite)
    except FileExistsError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2

    s = res["summary"]
    print(
        f"Wrote PK-optics uncertainty run to {args.out} "
        f"(rows={s['evaluation_row_count']}, ode_solves={s['ode_integration_count']}, "
        f"max_rel_err={s['max_relative_mass_residual']:.2e})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
