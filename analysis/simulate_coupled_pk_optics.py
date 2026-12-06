"""Coupled Prodrug-PK -> Pigment Balance -> Pinned Measured-Melanin CIELAB/ΔE00 Optics.

Strictly additive: imports `OpticsV1Model` directly from the untouched pinned
`analysis/optics-v1-measured-melanin-run-2026-11-09/simulate_optics_v1.py` (with
its SHA-256-verified CIE 1931 2-deg, D65, and Sarna & Swartz 1988 melanin
extinction tables) and couples it to a 9-state mass-conserving Radau ODE
combining topical prodrug unmasking, melanin-reservoir binding, optional added
pigment clearance (disposal complement), and optional persistent stromal pigment.

Outputs CIELAB (L*, a*, b*, chroma, hue), CIEDE2000 (ΔE00), ΔE76, and D65 sRGB
swatches across dosing and post-withdrawal recovery. Hypothetical normalized
times and uncalibrated 550 nm magnitudes — not a clinical eye-color forecast.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import math
import platform
from pathlib import Path
from typing import Any

import numpy as np
import scipy
from scipy.integrate import solve_ivp

TEAR, PROD, FC, FL, BM, BP, M, EXIT, ENTER = range(9)

SCRIPT_PATH = Path(__file__).resolve()
DEFAULT_ASSUMPTIONS = Path(__file__).resolve().parent / "coupled_pk_optics_assumptions.json"
DEFAULT_OUT = Path(__file__).resolve().parent / "coupled-pk-optics-run-2026-12-06"


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_optics_model(config: dict[str, Any]):
    base_dir = Path(__file__).resolve().parent
    script_path = base_dir / config["optics_script_relpath"]
    assump_path = base_dir / config["optics_assumptions_relpath"]
    spec = importlib.util.spec_from_file_location("pinned_optics_v1_measured", script_path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Could not load optics module from {script_path}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    optics_assumptions = json.loads(assump_path.read_text(encoding="utf-8"))
    return mod.OpticsV1Model(optics_assumptions), optics_assumptions, script_path, assump_path


def ciede2000(lab1: dict[str, float], lab2: dict[str, float]) -> float:
    """Exact CIEDE2000 color difference (Sharma, Wu, Dalal 2005)."""
    L1, a1, b1 = float(lab1["L_star"]), float(lab1["a_star"]), float(lab1["b_star"])
    L2, a2, b2 = float(lab2["L_star"]), float(lab2["a_star"]), float(lab2["b_star"])

    C1 = math.hypot(a1, b1)
    C2 = math.hypot(a2, b2)
    C_bar = 0.5 * (C1 + C2)
    C_bar7 = C_bar ** 7
    G = 0.5 * (1.0 - math.sqrt(C_bar7 / (C_bar7 + 25.0 ** 7)))

    a1p = (1.0 + G) * a1
    a2p = (1.0 + G) * a2
    C1p = math.hypot(a1p, b1)
    C2p = math.hypot(a2p, b2)

    def _hp(bp: float, ap: float) -> float:
        if bp == 0.0 and ap == 0.0:
            return 0.0
        ang = math.degrees(math.atan2(bp, ap))
        return ang + 360.0 if ang < 0.0 else ang

    h1p = _hp(b1, a1p)
    h2p = _hp(b2, a2p)

    dLp = L2 - L1
    dCp = C2p - C1p
    if C1p * C2p == 0.0:
        dhp = 0.0
    else:
        diff = h2p - h1p
        if abs(diff) <= 180.0:
            dhp = diff
        elif diff > 180.0:
            dhp = diff - 360.0
        else:
            dhp = diff + 360.0
    dHp = 2.0 * math.sqrt(C1p * C2p) * math.sin(math.radians(dhp / 2.0))

    L_barp = 0.5 * (L1 + L2)
    C_barp = 0.5 * (C1p + C2p)
    if C1p * C2p == 0.0:
        h_barp = h1p + h2p
    else:
        if abs(h1p - h2p) <= 180.0:
            h_barp = 0.5 * (h1p + h2p)
        elif (h1p + h2p) < 360.0:
            h_barp = 0.5 * (h1p + h2p + 360.0)
        else:
            h_barp = 0.5 * (h1p + h2p - 360.0)

    T = (
        1.0
        - 0.17 * math.cos(math.radians(h_barp - 30.0))
        + 0.24 * math.cos(math.radians(2.0 * h_barp))
        + 0.32 * math.cos(math.radians(3.0 * h_barp + 6.0))
        - 0.20 * math.cos(math.radians(4.0 * h_barp - 63.0))
    )
    d_theta = 30.0 * math.exp(-(((h_barp - 275.0) / 25.0) ** 2))
    C_barp7 = C_barp ** 7
    RC = 2.0 * math.sqrt(C_barp7 / (C_barp7 + 25.0 ** 7))
    Lm50_2 = (L_barp - 50.0) ** 2
    SL = 1.0 + (0.015 * Lm50_2) / math.sqrt(20.0 + Lm50_2)
    SC = 1.0 + 0.045 * C_barp
    SH = 1.0 + 0.015 * C_barp * T
    RT = -math.sin(math.radians(2.0 * d_theta)) * RC

    term_L = dLp / SL
    term_C = dCp / SC
    term_H = dHp / SH
    val = term_L ** 2 + term_C ** 2 + term_H ** 2 + RT * term_C * term_H
    return float(math.sqrt(max(0.0, val)))


def spectrum_to_srgb_hex(reflectance: list[float], colorimetry: dict[str, Any]) -> tuple[str, list[float], bool]:
    """Convert 400-700 nm reflectance spectrum under D65 to clamped sRGB hex."""
    # Normalized XYZ relative to D65 Y=1 white (D65 white point Xn=0.95047, Yn=1.0, Zn=1.08883)
    w = colorimetry["weights"]
    white = colorimetry["white"]
    # Scale by white[1] (Y_white) so perfect white reflector has Y=1.0
    X = sum(r * wi[0] for r, wi in zip(reflectance, w)) / white[1]
    Y = sum(r * wi[1] for r, wi in zip(reflectance, w)) / white[1]
    Z = sum(r * wi[2] for r, wi in zip(reflectance, w)) / white[1]

    # IEC 61966-2-1 XYZ (D65) -> linear sRGB
    rl = 3.2406 * X - 1.5372 * Y - 0.4986 * Z
    gl = -0.9689 * X + 1.8758 * Y + 0.0415 * Z
    bl = 0.0557 * X - 0.2040 * Y + 1.0570 * Z
    out_of_gamut = any(c < -1e-4 or c > 1.0001 for c in (rl, gl, bl))

    def _gamma(u: float) -> float:
        u = max(0.0, min(1.0, u))
        return 12.92 * u if u <= 0.0031308 else 1.055 * (u ** (1.0 / 2.4)) - 0.055

    rgb = [_gamma(rl), _gamma(gl), _gamma(bl)]
    hx = "#{:02x}{:02x}{:02x}".format(*(int(round(c * 255)) for c in rgb))
    return hx, [round(c, 4) for c in rgb], out_of_gamut


def build_ode_params(config: dict[str, Any], scen: dict[str, Any]) -> dict[str, float]:
    ln2 = math.log(2.0)
    k_tear = ln2 / float(config["tear_drain_half_time"])
    f_perm = float(scen["corneal_uptake_fraction"])
    k_perm = k_tear * f_perm / (1.0 - f_perm)
    k_aq = ln2 / float(config["aqueous_prodrug_half_time"])
    is_prodrug = bool(scen["is_prodrug"])
    prod_frac = 1.0 if is_prodrug else 0.0
    k_hyd = float(scen["hydrolysis_to_aqueous_ratio"]) * k_aq if is_prodrug else 0.0

    capacity = float(scen["melanin_capacity"])
    kd = float(config["base_binding_Kd"])
    koff = ln2 / float(config["base_off_half_time"])
    kon = koff / kd
    conductance = ln2 * float(config["melanosome_volume"]) / float(config["base_transport_half_time"])
    k0 = ln2 / float(config["hypothetical_native_pigment_half_time"])
    k_added = ln2 / float(config["hypothetical_added_disposal_half_time"]) if scen.get("added_disposal") else 0.0
    persistent = float(scen.get("persistent_fraction", 0.0))

    return {
        "k_tear": k_tear,
        "k_perm": k_perm,
        "f_perm": f_perm,
        "prod_frac": prod_frac,
        "k_aq": k_aq,
        "k_hyd": k_hyd,
        "ke": ln2,
        "capacity": capacity,
        "kd": kd,
        "koff": koff,
        "kon": kon,
        "conductance": conductance,
        "k0": k0,
        "k_added": k_added,
        "persistent": persistent,
        "q": 1.0,
    }


def integrate_coupled_ode(config: dict[str, Any], p: dict[str, float]) -> tuple[Any, Any, float]:
    vc = float(config["cytosol_volume"])
    vl = float(config["melanosome_volume"])
    tc = p["conductance"] / vc
    tl = p["conductance"] / vl

    def make_rhs(dose_rate: float):
        def rhs(_t: float, y: np.ndarray) -> list[float]:
            cyt = y[FC] / vc
            lum = max(0.0, float(y[FL]) / vl)
            eff = lum / (1.0 + lum)
            loss = p["k0"] + p["k_added"] * eff
            cm = p["capacity"] * y[M]
            cp = p["capacity"] * p["persistent"]
            jm = p["kon"] * lum * (cm - y[BM]) - p["koff"] * y[BM]
            jp = p["kon"] * lum * (cp - y[BP]) - p["koff"] * y[BP]
            transfer = p["conductance"] * (cyt - lum)
            carried = loss * y[BM]
            perm = p["k_perm"] * y[TEAR]
            hyd = p["k_hyd"] * y[PROD]
            return [
                dose_rate - (p["k_tear"] + p["k_perm"]) * y[TEAR],
                p["prod_frac"] * perm - (p["k_aq"] + p["k_hyd"]) * y[PROD],
                (1.0 - p["prod_frac"]) * perm + hyd - p["ke"] * y[FC] - transfer,
                transfer - jm - jp + p["q"] * carried,
                jm - carried,
                jp,
                p["k0"] * (1.0 - p["persistent"]) * (1.0 - eff) - loss * y[M],
                p["k_tear"] * y[TEAR] + p["k_aq"] * y[PROD] + p["ke"] * y[FC] + (1.0 - p["q"]) * carried,
                dose_rate,
            ]

        return rhs

    def jac(_t: float, y: np.ndarray) -> np.ndarray:
        lum = max(0.0, float(y[FL]) / vl)
        eff = lum / (1.0 + lum)
        deff = 1.0 / (vl * (1.0 + lum) ** 2)
        loss = p["k0"] + p["k_added"] * eff
        dloss = p["k_added"] * deff
        jm_l = p["kon"] * (p["capacity"] * y[M] - y[BM]) / vl
        jp_l = p["kon"] * (p["capacity"] * p["persistent"] - y[BP]) / vl
        j_bound = -p["kon"] * lum - p["koff"]
        jm_m = p["kon"] * lum * p["capacity"]

        J = np.zeros((9, 9), dtype=float)
        J[TEAR, TEAR] = -(p["k_tear"] + p["k_perm"])
        J[PROD, TEAR] = p["prod_frac"] * p["k_perm"]
        J[PROD, PROD] = -(p["k_aq"] + p["k_hyd"])
        J[FC, TEAR] = (1.0 - p["prod_frac"]) * p["k_perm"]
        J[FC, PROD] = p["k_hyd"]
        J[FC, FC] = -p["ke"] - tc
        J[FC, FL] = tl
        J[FL, FC] = tc
        J[FL, FL] = -tl - jm_l - jp_l + p["q"] * dloss * y[BM]
        J[FL, BM] = -j_bound + p["q"] * loss
        J[FL, BP] = -j_bound
        J[FL, M] = -jm_m
        J[BM, FL] = jm_l - dloss * y[BM]
        J[BM, BM] = j_bound - loss
        J[BM, M] = jm_m
        J[BP, FL] = jp_l
        J[BP, BP] = j_bound
        J[M, FL] = -p["k0"] * (1.0 - p["persistent"]) * deff - dloss * y[M]
        J[M, M] = -loss
        J[EXIT, TEAR] = p["k_tear"]
        J[EXIT, PROD] = p["k_aq"]
        J[EXIT, FC] = p["ke"]
        J[EXIT, FL] = (1.0 - p["q"]) * dloss * y[BM]
        J[EXIT, BM] = (1.0 - p["q"]) * loss
        return J

    y0 = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0 - p["persistent"], 0.0, 0.0], dtype=float)
    sol_load = solve_ivp(
        make_rhs(float(config["instilled_dose_rate"])),
        (0.0, float(config["loading_duration"])),
        y0,
        jac=jac,
        dense_output=True,
        **config["solver"],
    )
    if not sol_load.success:
        raise RuntimeError(f"Loading ODE failed: {sol_load.message}")

    sol_wd = solve_ivp(
        make_rhs(0.0),
        (0.0, float(config["withdrawal_horizon"])),
        sol_load.y[:, -1].copy(),
        jac=jac,
        dense_output=True,
        **config["solver"],
    )
    if not sol_wd.success:
        raise RuntimeError(f"Withdrawal ODE failed: {sol_wd.message}")

    max_rel_err = 0.0
    for sol in (sol_load, sol_wd):
        y = sol.y
        bal = y[TEAR] + y[PROD] + y[FC] + y[FL] + y[BM] + y[BP] + y[EXIT] - y[ENTER]
        err = float(np.max(np.abs(bal - bal[0])) / max(1.0, abs(float(bal[0])), float(np.max(y[ENTER]))))
        max_rel_err = max(max_rel_err, err)
        if err > 1e-7 or float(np.min(y)) < -1e-7:
            raise ValueError(f"Mass conservation or non-negativity violated: err={err}, min={np.min(y)}")

    return sol_load, sol_wd, max_rel_err


def evaluate_coupled_scenarios(config: dict[str, Any], optics_model) -> tuple[list[dict[str, Any]], list[dict[str, Any]], float]:
    load_dur = float(config["loading_duration"])
    wd_dur = float(config["withdrawal_horizon"])
    vl = float(config["melanosome_volume"])

    t_load_grid = np.linspace(0.0, load_dur, 31)
    t_wd_grid = np.linspace(0.0, wd_dur, 81)[1:]
    t_all = np.concatenate([t_load_grid, load_dur + t_wd_grid])

    summary_rows: list[dict[str, Any]] = []
    traj_rows: list[dict[str, Any]] = []
    max_rel_err = 0.0

    # Solve each PK scenario once, then map through every optical baseline
    solved_scens = []
    for scen in config["scenarios"]:
        p = build_ode_params(config, scen)
        sol_load, sol_wd, err = integrate_coupled_ode(config, p)
        max_rel_err = max(max_rel_err, err)
        y_load = sol_load.sol(t_load_grid)
        y_wd = sol_wd.sol(t_wd_grid)
        y_all = np.concatenate([y_load, y_wd], axis=1)
        solved_scens.append((scen, p, y_all))

    for base in config["baselines"]:
        base_opt = optics_model.compute(base["M_eu0"], base["M_ph0"], M_ipe=base["M_ipe"])
        base_hex, _, _ = spectrum_to_srgb_hex(base_opt["reflectance"], optics_model.colorimetry)

        for scen, p, y_all in solved_scens:
            pig_frac = p["persistent"] + y_all[M]
            lum = np.maximum(0.0, y_all[FL] / vl)
            eff = lum / (1.0 + lum)

            de00_series = []
            L_series = []
            b_series = []
            hex_series = []
            for idx, t in enumerate(t_all):
                pf = float(pig_frac[idx])
                opt = optics_model.compute(base["M_eu0"] * pf, base["M_ph0"] * pf, M_ipe=base["M_ipe"])
                de00 = ciede2000(base_opt, opt)
                hx, _, oog = spectrum_to_srgb_hex(opt["reflectance"], optics_model.colorimetry)
                de00_series.append(de00)
                L_series.append(opt["L_star"])
                b_series.append(opt["b_star"])
                hex_series.append(hx)
                traj_rows.append(
                    {
                        "baseline_id": base["id"],
                        "scenario_id": scen["id"],
                        "time": round(float(t), 3),
                        "phase": "loading" if t <= load_dur + 1e-9 else "withdrawal",
                        "target_effect": round(float(eff[idx]), 5),
                        "pigment_fraction": round(pf, 5),
                        "L_star": round(opt["L_star"], 3),
                        "a_star": round(opt["a_star"], 3),
                        "b_star": round(opt["b_star"], 3),
                        "delta_E00": round(de00, 3),
                        "srgb_hex": hx,
                        "srgb_out_of_gamut": oog,
                    }
                )

            de_arr = np.asarray(de00_series)
            peak_idx = int(np.argmax(de_arr))
            peak_de00 = float(de_arr[peak_idx])
            peak_t = float(t_all[peak_idx])
            stop_idx = len(t_load_grid) - 1
            de_at_stop = float(de_arr[stop_idx])
            de_at_end = float(de_arr[-1])

            # Post-withdrawal time until ΔE00 returns below 2.0 (just-noticeable) and 50% of peak ΔE00
            wd_de = de_arr[stop_idx:]
            wd_t = t_all[stop_idx:] - load_dur
            peak_after_stop_idx = int(np.argmax(wd_de))
            post_wd_recovery_below_2 = None
            for k in range(peak_after_stop_idx, len(wd_de)):
                if wd_de[k] < config["perceptual_thresholds_de00"]["just_noticeable"]:
                    post_wd_recovery_below_2 = round(float(wd_t[k]), 2)
                    break
            post_wd_half_recovery = None
            if peak_de00 > 0.2:
                for k in range(peak_after_stop_idx, len(wd_de)):
                    if wd_de[k] <= 0.5 * peak_de00:
                        post_wd_half_recovery = round(float(wd_t[k]), 2)
                        break

            summary_rows.append(
                {
                    "baseline_id": base["id"],
                    "scenario_id": scen["id"],
                    "baseline_L_star": round(base_opt["L_star"], 2),
                    "baseline_b_star": round(base_opt["b_star"], 2),
                    "baseline_srgb_hex": base_hex,
                    "min_pigment_fraction": round(float(np.min(pig_frac)), 4),
                    "peak_delta_E00": round(peak_de00, 2),
                    "time_of_peak_delta_E00": round(peak_t, 2),
                    "delta_E00_at_stop": round(de_at_stop, 2),
                    "peak_L_star": round(L_series[peak_idx], 2),
                    "peak_b_star": round(b_series[peak_idx], 2),
                    "peak_srgb_hex": hex_series[peak_idx],
                    "crosses_clear_shift_de00_ge_5": peak_de00 >= config["perceptual_thresholds_de00"]["clear_shift"],
                    "post_wd_time_to_50pct_color_recovery": post_wd_half_recovery,
                    "post_wd_time_below_de00_2": post_wd_recovery_below_2,
                    "delta_E00_at_withdrawal_end": round(de_at_end, 2),
                    "end_srgb_hex": hex_series[-1],
                }
            )

    return summary_rows, traj_rows, max_rel_err


def make_plot(
    config: dict[str, Any],
    summary_rows: list[dict[str, Any]],
    traj_rows: list[dict[str, Any]],
    out_svg: Path,
) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    plt.rcParams.update({"font.size": 8.5, "svg.hashsalt": "iris-coupled-pk-optics-2026-12-06"})
    fig, axes = plt.subplots(2, 2, figsize=(12.8, 8.8), layout="constrained")
    load_dur = float(config["loading_duration"])

    palette = {
        "diacetate_synthesis_only": "#4c72b0",
        "diacetate_plus_disposal": "#2ca02c",
        "diacetate_plus_disposal_persistent25": "#17becf",
        "dipivalate_slow_unmask_plus_disposal": "#ff7f0e",
        "cationic_depot_C10_plus_disposal": "#9467bd",
        "cationic_depot_C100_plus_disposal": "#d62728",
    }

    def _by_base_scen(base_id: str, scen_id: str) -> list[dict[str, Any]]:
        return [r for r in traj_rows if r["baseline_id"] == base_id and r["scenario_id"] == scen_id]

    # Panel A & B: ΔE00 trajectories for dark_brown and hazel_light_brown baselines
    for ax, base_id, title in [
        (axes[0, 0], "dark_brown", "A. Perceptual shift ΔE00 — Dark-brown baseline (M_eu=4.0)"),
        (axes[0, 1], "hazel_light_brown", "B. Perceptual shift ΔE00 — Light-brown/hazel baseline (M_eu=1.8)"),
    ]:
        for scen in config["scenarios"]:
            sid = scen["id"]
            pts = _by_base_scen(base_id, sid)
            ts = [r["time"] for r in pts]
            des = [r["delta_E00"] for r in pts]
            ax.plot(ts, des, lw=1.9, color=palette[sid], label=sid.replace("_", " "))
        ax.axvline(load_dur, color="#333333", ls="--", lw=1.0, alpha=0.8)
        ax.axhline(2.0, color="#888888", ls=":", lw=0.9)
        ax.axhline(5.0, color="#555555", ls="-.", lw=0.9)
        ax.text(load_dur + 6, 5.25, "Clear shift (ΔE00 = 5)", fontsize=7.2, color="#444444")
        ax.set_title(title)
        ax.set_xlabel("Normalized time (cytosolic t1/2 units; dashed = stop dosing)")
        ax.set_ylabel("CIEDE2000 ΔE00 vs untreated baseline")
        ax.grid(alpha=0.22)
        if base_id == "dark_brown":
            ax.legend(fontsize=6.9, loc="upper right", frameon=True)

    # Panel C: D65 sRGB visual iris swatch strips (Baseline -> Peak -> End of withdrawal) for dark_brown
    ax = axes[1, 0]
    db_rows = [r for r in summary_rows if r["baseline_id"] == "dark_brown"]
    for idx, r in enumerate(db_rows):
        y = len(db_rows) - 1 - idx
        for col_idx, (hx, lbl) in enumerate(
            [
                (r["baseline_srgb_hex"], f"Base\nL*={r['baseline_L_star']:.0f}"),
                (r["peak_srgb_hex"], f"Peak ΔE={r['peak_delta_E00']:.1f}\nL*={r['peak_L_star']:.0f}"),
                (r["end_srgb_hex"], f"End ΔE={r['delta_E00_at_withdrawal_end']:.1f}"),
            ]
        ):
            ax.add_patch(Rectangle((col_idx * 1.15, y - 0.36), 1.0, 0.72, facecolor=hx, edgecolor="#222222", lw=0.8))
            lum_txt = "white" if r["peak_L_star"] < 55 or col_idx == 0 else "black"
            if col_idx == 1 and r["peak_L_star"] >= 52:
                lum_txt = "black"
            ax.text(col_idx * 1.15 + 0.5, y, lbl, ha="center", va="center", fontsize=6.8, color=lum_txt, weight="bold")
        ax.text(-0.1, y, r["scenario_id"].replace("_", " "), ha="right", va="center", fontsize=7.4)
    ax.set_xlim(-2.6, 3.55)
    ax.set_ylim(-0.6, len(db_rows) - 0.3)
    ax.axis("off")
    ax.set_title("C. Hypothetical D65 sRGB swatches (Dark-brown baseline; Sarna & Swartz 1988)")

    # Panel D: Peak ΔE00 vs Post-withdrawal 50% optical recovery time (both baselines)
    ax = axes[1, 1]
    for base_id, mk in [("dark_brown", "o"), ("hazel_light_brown", "s")]:
        sub = [r for r in summary_rows if r["baseline_id"] == base_id]
        for r in sub:
            rec = r["post_wd_time_to_50pct_color_recovery"]
            x_val = float(config["withdrawal_horizon"]) if rec is None else float(rec)
            y_val = r["peak_delta_E00"]
            col = palette[r["scenario_id"]]
            ax.scatter([x_val], [y_val], s=65, marker=mk, color=col, edgecolor="black", lw=0.6, zorder=4)
            if base_id == "dark_brown":
                short = r["scenario_id"].replace("_plus_disposal", "").replace("_", " ")
                ax.annotate(short, (x_val, y_val), xytext=(5, 3), textcoords="offset points", fontsize=6.9, color=col)
    ax.axhline(5.0, color="#555555", ls="-.", lw=0.9)
    ax.set_xlabel("Post-withdrawal time to 50% optical ΔE00 recovery (normalized units)")
    ax.set_ylabel("Peak perceptual shift ΔE00")
    ax.set_title("D. Optical effect vs reversibility (circle=dark brown, square=hazel)")
    ax.grid(alpha=0.25)

    fig.suptitle(
        "Coupled Prodrug Ocular-PK -> Pigment Balance -> Pinned Measured-Melanin Optics (Sarna & Swartz 1988)\n"
        "Hypothetical normalized times & uncalibrated 550 nm absorbance magnitudes — not a human eye-color forecast",
        fontsize=11.0,
    )
    fig.savefig(out_svg, metadata={"Date": None})
    plt.close(fig)


def render_report(
    config: dict[str, Any],
    summary_rows: list[dict[str, Any]],
    max_rel_err: float,
) -> str:
    by_key = {(r["baseline_id"], r["scenario_id"]): r for r in summary_rows}
    db_syn = by_key[("dark_brown", "diacetate_synthesis_only")]
    db_disp = by_key[("dark_brown", "diacetate_plus_disposal")]
    db_pers = by_key[("dark_brown", "diacetate_plus_disposal_persistent25")]
    db_dip = by_key[("dark_brown", "dipivalate_slow_unmask_plus_disposal")]
    db_c10 = by_key[("dark_brown", "cationic_depot_C10_plus_disposal")]
    db_c100 = by_key[("dark_brown", "cationic_depot_C100_plus_disposal")]

    lines = [
        "# Coupled Prodrug-PK -> Pigment -> Measured-Melanin CIELAB/ΔE00 Optics Report (2026-12-06)",
        "",
        "*Generated 2026-12-06. Personal hobby and learning project; AI-run computation coupling the 9-state prodrug ocular-PK ODE into the untouched pinned Sarna & Swartz (1988) layered optics model (`optics-v1-measured-melanin-run-2026-11-09`). All times are normalized to one cytosolic unbound-drug elimination half-life and the 550 nm melanin absorbance magnitude remains an order-of-magnitude calibration (`hypothetical_uncalibrated_human_eye_color`).*",
        "",
        "## Numerical accounting & provenance",
        "",
        f"- **Mass conservation:** Across all {len(config['scenarios'])} coupled PK/disposal ODE scenarios (loading = `{config['loading_duration']}` units, withdrawal = `{config['withdrawal_horizon']}` units), maximum relative drug mass residual = `{max_rel_err:.2e}` (`< 1e-7` bound).",
        "- **Pinned optics reused directly:** `OpticsV1Model` loaded read-only with SHA-256-verified CIE 1931 2° observer, CIE D65 illuminant, and measured Sarna & Swartz (1988) eumelanin/pheomelanin extinction tables.",
        "",
        "## 1. Coupled perceptual color-shift (CIEDE2000 ΔE00) & optical recovery table",
        "",
        "| Baseline | Scenario | Min pigment | Peak ΔE00 | Time of peak | Peak L* | Peak b* | Clear shift (≥5)? | 50% recovery time | ΔE00 at end | Swatch Base -> Peak -> End |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | --- |",
    ]
    for r in summary_rows:
        rec = "n/a" if r["post_wd_time_to_50pct_color_recovery"] is None else f"{r['post_wd_time_to_50pct_color_recovery']:.1f}"
        lines.append(
            f"| `{r['baseline_id']}` | `{r['scenario_id']}` | {r['min_pigment_fraction']:.3f} | "
            f"**{r['peak_delta_E00']:.2f}** | {r['time_of_peak_delta_E00']:.1f} | {r['peak_L_star']:.1f} | "
            f"{r['peak_b_star']:+.1f} | `{r['crosses_clear_shift_de00_ge_5']}` | {rec} | "
            f"{r['delta_E00_at_withdrawal_end']:.2f} | `{r['baseline_srgb_hex']}` -> `{r['peak_srgb_hex']}` -> `{r['end_srgb_hex']}` |"
        )

    lines.extend(
        [
            "",
            "## 2. Key coupled PK-to-optics insights (Dark-brown baseline)",
            "",
            f"- **Why synthesis inhibition alone is optically slow:** Even with fast-unmasking `diacetate` (`Peak E = 0.857`), inhibiting synthesis alone (`diacetate_synthesis_only`, slow native turnover `h0 = 100`) reduces pigment only to `{db_syn['min_pigment_fraction']:.3f}` over the 60-unit loading window, producing a modest optical shift of **ΔE00 = `{db_syn['peak_delta_E00']:.2f}`** (`L*` `{db_syn['baseline_L_star']:.1f} -> {db_syn['peak_L_star']:.1f}`).",
            f"- **Combining synthesis inhibition + hypothetical added disposal (`diacetate_plus_disposal`):** Adding a reversible clearance complement (`h_added = 20`, e.g., melanophagy/TRPML1 concept) drops stromal pigment to `{db_disp['min_pigment_fraction']:.3f}`, lifting the perceptual shift to **ΔE00 = `{db_disp['peak_delta_E00']:.2f}`** (moving `b*` from `{db_disp['baseline_b_star']:+.1f}` toward blue-gray `{db_disp['peak_b_star']:+.1f}`) and returning halfway to baseline in `{db_disp['post_wd_time_to_50pct_color_recovery']}` units after stopping (`ΔE00 = {db_disp['delta_E00_at_withdrawal_end']:.2f}` by withdrawal end).",
            f"- **Persistent stromal pigment ceiling (`persistent25`):** Locking 25% of stromal melanin as non-turning-over cuts peak ΔE00 from `{db_disp['peak_delta_E00']:.2f}` down to **`{db_pers['peak_delta_E00']:.2f}`**, illustrating how persistent stromal pools cap achievable lightening even over a dark IPE.",
            f"- **Slow-unmasking dipivalate optical penalty:** Slow ester hydrolysis (`k_hyd/k_aq = 0.1`) lowers peak ΔE00 from `{db_disp['peak_delta_E00']:.2f}` to **`{db_dip['peak_delta_E00']:.2f}`** under the exact same disposal rate.",
            f"- **Cationic melanin-depot optical drift & double-squeeze:** At moderate melanin capacity (`C = 10`), bound drug keeps driving lightening *after* dosing stops (peak ΔE00 = `{db_c10['peak_delta_E00']:.2f}` occurs at `t = {db_c10['time_of_peak_delta_E00']:.1f}`, well past stop at `t = {config['loading_duration']:.0f}`!) and stretches 50% optical recovery to `{db_c10['post_wd_time_to_50pct_color_recovery']}` units (`ΔE00 = {db_c10['delta_E00_at_withdrawal_end']:.2f}` remaining at window end). At high melanin capacity (`C = 100`), finite-dosing sequestration blunts free drug and suppresses peak ΔE00 all the way down to **`{db_c100['peak_delta_E00']:.2f}`** while dragging peak timing out to `t = {db_c100['time_of_peak_delta_E00']:.1f}`!",
            "",
            "![Coupled PK to measured-melanin optics overview](coupled_pk_optics_overview.svg)",
            "",
            "## Interpretation boundaries",
            "",
            "- Real human iris reflectance spectra are still missing from the repo's calibration gate (`research/iris-spectra-access-gap.md`), so sRGB swatches and ΔE00 magnitudes are relative model sensitivities, not human clinical forecasts.",
            "- Stromal eumelanin and pheomelanin are scaled proportionally by `M(t)`; selective pheomelanin/eumelanin ratio shifts (e.g., MC1R/ASIP switch) are a distinct optical axis.",
        ]
    )
    return "\n".join(lines) + "\n"


def save_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Run coupled prodrug-PK to measured-melanin CIELAB optics model.")
    parser.add_argument("--assumptions", type=Path, default=DEFAULT_ASSUMPTIONS)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args(argv)

    config = json.loads(args.assumptions.read_text(encoding="utf-8"))
    args.out.mkdir(parents=True, exist_ok=True)
    optics_model, _, optics_script, optics_assump = load_optics_model(config)

    summary_rows, traj_rows, max_rel_err = evaluate_coupled_scenarios(config, optics_model)
    save_csv(args.out / "scenario_optics_summary.csv", summary_rows)
    save_csv(args.out / "optical_trajectories.csv", traj_rows)
    make_plot(config, summary_rows, traj_rows, args.out / "coupled_pk_optics_overview.svg")
    report = render_report(config, summary_rows, max_rel_err)
    (args.out / "COUPLED_PK_OPTICS_REPORT.md").write_text(report, encoding="utf-8")

    summary = {
        "schema": "reversible-iris-color-change/coupled-pk-optics/1",
        "generated_date": "2026-12-06",
        "status": config["status"],
        "max_relative_mass_residual": max_rel_err,
        "scenario_count": len(summary_rows),
        "scenarios": summary_rows,
    }
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    outputs = {}
    for fname in [
        "COUPLED_PK_OPTICS_REPORT.md",
        "scenario_optics_summary.csv",
        "optical_trajectories.csv",
        "coupled_pk_optics_overview.svg",
        "summary.json",
    ]:
        fpath = args.out / fname
        outputs[fname] = {"bytes": fpath.stat().st_size, "sha256": digest(fpath)}

    receipt = {
        "schema": "reversible-iris-color-change/coupled-pk-optics-receipt/1",
        "script": "analysis/simulate_coupled_pk_optics.py",
        "script_sha256": digest(SCRIPT_PATH),
        "assumptions_sha256": digest(args.assumptions),
        "pinned_optics_script_sha256": digest(optics_script),
        "pinned_optics_assumptions_sha256": digest(optics_assump),
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "outputs": outputs,
    }
    (args.out / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote coupled PK-optics run to {args.out} (max_rel_err={max_rel_err:.2e})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
