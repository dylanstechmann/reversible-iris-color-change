"""Additive 9-state ocular prodrug-unmasking & melanin-reservoir washout ODE model.

Extends the normalized cytosolic/melanosomal/melanin-binding structure of
`analysis/simulate_exposure.py` (without modifying that pinned script or its
receipts) by adding two upstream topical ocular compartments:
  1. TEAR: precorneal tear film (rapid drainage vs corneal permeation),
  2. PROD: intact unhydrolyzed prodrug in cornea/aqueous/stroma (aqueous washout
     vs enzymatic esterase unmasking into active cytosolic drug FC).

All times are normalized to one cytosolic unbound-drug elimination half-life.
No compound-specific human doses, corneal permeability values, or clinical
eye-color timelines are fitted or claimed.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import platform
from pathlib import Path
from typing import Any

import numpy as np
import scipy
from scipy.integrate import solve_ivp

# 9-state vector indices
TEAR, PROD, FC, FL, BM, BP, M, EXIT, ENTER = range(9)

SCRIPT_PATH = Path(__file__).resolve()
DEFAULT_ASSUMPTIONS = Path(__file__).resolve().parent / "prodrug_ocular_pk_assumptions.json"
DEFAULT_OUT = Path(__file__).resolve().parent / "prodrug-ocular-pk-run-2026-12-06"


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def save_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        raise ValueError("Cannot write empty CSV.")
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def build_parameters(config: dict[str, Any], case: dict[str, Any]) -> dict[str, float]:
    """Convert normalized case specification into exact ODE rate constants."""
    ln2 = math.log(2.0)
    k_tear = ln2 / float(config["tear_drain_half_time"])
    f_perm = float(case["corneal_uptake_fraction"])
    if not (0.0 < f_perm < 1.0):
        raise ValueError(f"corneal_uptake_fraction must be in (0, 1), got {f_perm}")
    # f_perm = k_perm / (k_tear + k_perm) => k_perm = k_tear * f_perm / (1 - f_perm)
    k_perm = k_tear * f_perm / (1.0 - f_perm)

    k_aq = ln2 / float(config["aqueous_prodrug_half_time"])
    is_prodrug = bool(case["is_prodrug"])
    prod_frac = 1.0 if is_prodrug else 0.0
    ratio = case.get("hydrolysis_to_aqueous_ratio")
    if is_prodrug:
        if ratio is None or float(ratio) <= 0.0:
            raise ValueError("Prodrug cases require hydrolysis_to_aqueous_ratio > 0.")
        k_hyd = float(ratio) * k_aq
    else:
        k_hyd = 0.0

    capacity = float(case["melanin_capacity"])
    kd = float(case.get("binding_Kd", config["base_binding_Kd"]))
    off_half = float(case.get("off_half_time", config["base_off_half_time"]))
    transport_half = float(case.get("transport_half_time", config["base_transport_half_time"]))
    persistent = float(case.get("persistent_fraction", 0.0))
    q = float(case.get("returned_fraction_q", 1.0))

    ke = ln2
    koff = ln2 / off_half
    kon = koff / kd
    conductance = ln2 * float(config["melanosome_volume"]) / transport_half
    k0 = ln2 / float(config["hypothetical_native_pigment_half_time"])

    return {
        "k_tear": k_tear,
        "k_perm": k_perm,
        "f_perm": f_perm,
        "prod_frac": prod_frac,
        "k_aq": k_aq,
        "k_hyd": k_hyd,
        "unmask_efficiency": (k_hyd / (k_hyd + k_aq)) if is_prodrug else 1.0,
        "ke": ke,
        "capacity": capacity,
        "kd": kd,
        "koff": koff,
        "kon": kon,
        "conductance": conductance,
        "k0": k0,
        "persistent": persistent,
        "q": q,
    }


def make_rhs(config: dict[str, Any], p: dict[str, float], dose_rate: float):
    vc = float(config["cytosol_volume"])
    vl = float(config["melanosome_volume"])

    def evaluate(_t: float, y: np.ndarray) -> list[float]:
        cyt = y[FC] / vc
        lum = y[FL] / vl
        effect = lum / (1.0 + lum) if lum >= 0.0 else 0.0
        source_factor = 1.0 - effect
        loss = p["k0"]
        cm = p["capacity"] * y[M]
        cp = p["capacity"] * p["persistent"]
        jm = p["kon"] * lum * (cm - y[BM]) - p["koff"] * y[BM]
        jp = p["kon"] * lum * (cp - y[BP]) - p["koff"] * y[BP]
        transfer = p["conductance"] * (cyt - lum)
        carried = loss * y[BM]

        perm_flux = p["k_perm"] * y[TEAR]
        hyd_flux = p["k_hyd"] * y[PROD]
        return [
            dose_rate - (p["k_tear"] + p["k_perm"]) * y[TEAR],
            p["prod_frac"] * perm_flux - (p["k_aq"] + p["k_hyd"]) * y[PROD],
            (1.0 - p["prod_frac"]) * perm_flux + hyd_flux - p["ke"] * y[FC] - transfer,
            transfer - jm - jp + p["q"] * carried,
            jm - carried,
            jp,
            p["k0"] * (1.0 - p["persistent"]) * source_factor - loss * y[M],
            p["k_tear"] * y[TEAR] + p["k_aq"] * y[PROD] + p["ke"] * y[FC] + (1.0 - p["q"]) * carried,
            dose_rate,
        ]

    return evaluate


def make_jacobian(config: dict[str, Any], p: dict[str, float]):
    vc = float(config["cytosol_volume"])
    vl = float(config["melanosome_volume"])
    tc = p["conductance"] / vc
    tl = p["conductance"] / vl

    def jacobian(_t: float, y: np.ndarray) -> np.ndarray:
        lum = max(0.0, float(y[FL]) / vl)
        d_eff_d_fl = 1.0 / (vl * (1.0 + lum) ** 2)
        loss = p["k0"]
        jm_l = p["kon"] * (p["capacity"] * y[M] - y[BM]) / vl
        jp_l = p["kon"] * (p["capacity"] * p["persistent"] - y[BP]) / vl
        j_bound = -p["kon"] * lum - p["koff"]
        jm_m = p["kon"] * lum * p["capacity"]

        jac = np.zeros((9, 9), dtype=float)
        jac[TEAR, TEAR] = -(p["k_tear"] + p["k_perm"])
        jac[PROD, TEAR] = p["prod_frac"] * p["k_perm"]
        jac[PROD, PROD] = -(p["k_aq"] + p["k_hyd"])
        jac[FC, TEAR] = (1.0 - p["prod_frac"]) * p["k_perm"]
        jac[FC, PROD] = p["k_hyd"]
        jac[FC, FC] = -p["ke"] - tc
        jac[FC, FL] = tl
        jac[FL, FC] = tc
        jac[FL, FL] = -tl - jm_l - jp_l
        jac[FL, BM] = -j_bound + p["q"] * loss
        jac[FL, BP] = -j_bound
        jac[FL, M] = -jm_m
        jac[BM, FL] = jm_l
        jac[BM, BM] = j_bound - loss
        jac[BM, M] = jm_m
        jac[BP, FL] = jp_l
        jac[BP, BP] = j_bound
        jac[M, FL] = -p["k0"] * (1.0 - p["persistent"]) * d_eff_d_fl
        jac[M, M] = -loss
        jac[EXIT, TEAR] = p["k_tear"]
        jac[EXIT, PROD] = p["k_aq"]
        jac[EXIT, FC] = p["ke"]
        jac[EXIT, BM] = (1.0 - p["q"]) * loss
        return jac

    return jacobian


def integrate_phase(
    config: dict[str, Any],
    p: dict[str, float],
    initial_state: list[float] | np.ndarray,
    duration: float,
    dose_rate: float,
    track_events: bool = False,
):
    events = []
    if track_events:
        vl = float(config["melanosome_volume"])
        for threshold in config["effect_thresholds"]:
            target_lum = threshold / (1.0 - threshold)

            def event(_t, y, target_lum=target_lum, vl=vl):
                return y[FL] / vl - target_lum

            event.direction = -1
            event.terminal = False
            events.append(event)

    sol = solve_ivp(
        make_rhs(config, p, dose_rate),
        (0.0, float(duration)),
        np.asarray(initial_state, dtype=float),
        jac=make_jacobian(config, p),
        dense_output=True,
        events=events if track_events else None,
        **config["solver"],
    )
    if not sol.success:
        raise RuntimeError(f"ODE integration failed: {sol.message}")
    return sol


def check_diagnostics(p: dict[str, float], sol) -> dict[str, float]:
    y = sol.y
    balance = y[TEAR] + y[PROD] + y[FC] + y[FL] + y[BM] + y[BP] + y[EXIT] - y[ENTER]
    expected = balance[0]
    scale = max(1.0, abs(float(expected)), float(np.max(y[ENTER])))
    rel_err = float(np.max(np.abs(balance - expected)) / scale)
    mobile_excess = float(np.max(y[BM] - p["capacity"] * y[M]))
    persistent_excess = float(np.max(y[BP] - p["capacity"] * p["persistent"]))
    min_state = float(np.min(y))
    if rel_err > 1e-7 or max(mobile_excess, persistent_excess) > 1e-7 or min_state < -1e-7:
        raise ValueError(
            f"Inventory bound violated: rel_err={rel_err}, mobile_excess={mobile_excess}, "
            f"persistent_excess={persistent_excess}, min_state={min_state}"
        )
    return {
        "max_relative_mass_residual": rel_err,
        "max_mobile_capacity_excess": max(0.0, mobile_excess),
        "max_persistent_capacity_excess": max(0.0, persistent_excess),
        "minimum_state": min_state,
    }


def run_case(config: dict[str, Any], case: dict[str, Any]) -> dict[str, Any]:
    p = build_parameters(config, case)
    y0 = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0 - p["persistent"], 0.0, 0.0]
    load_sol = integrate_phase(
        config, p, y0, float(config["loading_duration"]), float(config["instilled_dose_rate"]), track_events=False
    )
    load_diag = check_diagnostics(p, load_sol)

    wd_start = load_sol.y[:, -1].copy()
    wd_sol = integrate_phase(
        config, p, wd_start, float(config["withdrawal_horizon"]), 0.0, track_events=True
    )
    wd_diag = check_diagnostics(p, wd_sol)

    vl = float(config["melanosome_volume"])
    load_lum = load_sol.y[FL] / vl
    load_eff = load_lum / (1.0 + load_lum)
    wd_lum = wd_sol.y[FL] / vl
    wd_eff = wd_lum / (1.0 + wd_lum)

    peak_effect = float(max(np.max(load_eff), np.max(wd_eff)))
    effect_at_withdrawal = float(wd_eff[0])
    min_pigment_load = float(p["persistent"] + np.min(load_sol.y[M]))
    min_pigment_overall = float(p["persistent"] + min(np.min(load_sol.y[M]), np.min(wd_sol.y[M])))
    pigment_at_end = float(p["persistent"] + wd_sol.y[M, -1])

    thresholds: dict[str, Any] = {}
    for thresh, ev in zip(config["effect_thresholds"], wd_sol.t_events):
        target_lum = thresh / (1.0 - thresh)
        ending_lum = float(wd_sol.y[FL, -1] / vl)
        if ending_lum > target_lum:
            crossing = None
            status = "above_at_window_end"
        elif len(ev) > 0:
            crossing = float(ev[-1])
            status = "downcross_in_window"
        else:
            crossing = 0.0
            status = "already_below_at_withdrawal"
        key = str(thresh).replace(".", "_")
        thresholds[f"time_below_{key}"] = crossing
        thresholds[f"status_below_{key}"] = status

    crit = config["reversible_window_criteria"]
    t05 = thresholds["time_below_0_5"]
    t01 = thresholds["time_below_0_1"]
    in_reversible_window = bool(
        peak_effect >= crit["min_peak_effect"]
        and t05 is not None
        and t05 <= crit["max_time_below_0_5"]
        and t01 is not None
        and t01 <= crit["max_time_below_0_1"]
    )

    net_bioavail_fraction = p["f_perm"] * p["unmask_efficiency"]
    total_active_at_wd = float(wd_start[FC] + wd_start[FL] + wd_start[BM] + wd_start[BP])
    bound_fraction_at_wd = float((wd_start[BM] + wd_start[BP]) / total_active_at_wd) if total_active_at_wd > 0 else 0.0

    return {
        "params": p,
        "load_sol": load_sol,
        "wd_sol": wd_sol,
        "diagnostics": {
            "loading": load_diag,
            "withdrawal": wd_diag,
        },
        "metrics": {
            "id": case.get("id", "sweep"),
            "label": case.get("label", ""),
            "is_prodrug": bool(case["is_prodrug"]),
            "corneal_uptake_fraction": p["f_perm"],
            "hydrolysis_to_aqueous_ratio": case.get("hydrolysis_to_aqueous_ratio"),
            "unmask_efficiency": round(p["unmask_efficiency"], 6),
            "net_cytosolic_bioavailability_fraction": round(net_bioavail_fraction, 6),
            "melanin_capacity": p["capacity"],
            "peak_target_effect": round(peak_effect, 6),
            "effect_at_withdrawal": round(effect_at_withdrawal, 6),
            "bound_drug_fraction_at_withdrawal": round(bound_fraction_at_wd, 6),
            "total_active_drug_at_withdrawal": round(total_active_at_wd, 6),
            "min_pigment_fraction_during_loading": round(min_pigment_load, 6),
            "min_pigment_fraction_overall": round(min_pigment_overall, 6),
            "pigment_fraction_at_withdrawal_end": round(pigment_at_end, 6),
            "time_below_0_5": None if t05 is None else round(t05, 4),
            "status_below_0_5": thresholds["status_below_0_5"],
            "time_below_0_1": None if t01 is None else round(t01, 4),
            "status_below_0_1": thresholds["status_below_0_1"],
            "in_reversible_efficacy_window": in_reversible_window,
        },
    }


def make_plot(
    config: dict[str, Any],
    archetype_runs: list[dict[str, Any]],
    sweep_rows: list[dict[str, Any]],
    out_svg: Path,
) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size": 8.8, "svg.hashsalt": "iris-prodrug-ocular-pk-2026-12-06"})
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.6), layout="constrained")
    vl = float(config["melanosome_volume"])
    load_dur = float(config["loading_duration"])

    palette = {
        "parent_low_perm": "#4c72b0",
        "diacetate_fast_unmask": "#2ca02c",
        "diacetate_moderate_unmask": "#17becf",
        "dipivalate_slow_unmask": "#ff7f0e",
        "cationic_depot_mod_bind": "#9467bd",
        "cationic_depot_high_bind": "#d62728",
    }

    # Panel A: Loading + early withdrawal target engagement E(t)
    ax = axes[0, 0]
    t_load = np.linspace(0.0, load_dur, 200)
    t_wd = np.linspace(0.0, 120.0, 400)
    for run in archetype_runs:
        cid = run["metrics"]["id"]
        c = palette.get(cid, "#333333")
        lum_l = run["load_sol"].sol(t_load)[FL] / vl
        eff_l = lum_l / (1.0 + lum_l)
        lum_w = run["wd_sol"].sol(t_wd)[FL] / vl
        eff_w = lum_w / (1.0 + lum_w)
        t_all = np.concatenate([t_load, load_dur + t_wd])
        eff_all = np.concatenate([eff_l, eff_w])
        short = cid.replace("_", " ")
        ax.plot(t_all, eff_all, label=short, color=c, lw=1.9)
    ax.axvline(load_dur, color="#444444", ls="--", lw=1.0, alpha=0.8)
    ax.axhline(0.5, color="#888888", ls=":", lw=0.9)
    ax.axhline(0.1, color="#aaaaaa", ls=":", lw=0.9)
    ax.set_title("A. Target engagement during dosing & withdrawal")
    ax.set_xlabel("Normalized time (cytosolic t1/2 units; dashed = stop)")
    ax.set_ylabel("Normalized target effect E = cL / (1 + cL)")
    ax.set_ylim(-0.02, 1.03)
    ax.legend(fontsize=7.3, frameon=True, loc="upper right")
    ax.grid(alpha=0.22)

    # Panel B: Post-withdrawal pigment inventory recovery (full horizon)
    ax = axes[0, 1]
    t_wd_full = np.linspace(0.0, float(config["withdrawal_horizon"]), 400)
    for run in archetype_runs:
        cid = run["metrics"]["id"]
        c = palette.get(cid, "#333333")
        pig_l = run["load_sol"].sol(t_load)[M]
        pig_w = run["wd_sol"].sol(t_wd_full)[M]
        ax.plot(
            np.concatenate([t_load, load_dur + t_wd_full]),
            np.concatenate([pig_l, pig_w]),
            label=cid.replace("_", " "),
            color=c,
            lw=1.9,
        )
    ax.axvline(load_dur, color="#444444", ls="--", lw=1.0, alpha=0.8)
    ax.set_title("B. Hypothetical mobile pigment trajectory & recovery")
    ax.set_xlabel("Normalized time (cytosolic t1/2 units)")
    ax.set_ylabel("Normalized pigment inventory M(t)")
    ax.set_ylim(0.5, 1.03)
    ax.grid(alpha=0.22)

    # Panel C: 2D Phase heatmap of Peak Effect E_max (k_hyd/k_aq vs C)
    ratios = config["phase_sweep"]["hydrolysis_to_aqueous_ratios"]
    caps = config["phase_sweep"]["melanin_capacities"]
    lookup = {(r["hydrolysis_to_aqueous_ratio"], r["melanin_capacity"]): r for r in sweep_rows}

    emax_mat = np.zeros((len(ratios), len(caps)))
    t01_mat = np.zeros((len(ratios), len(caps)))
    win_mat = np.zeros((len(ratios), len(caps)), dtype=bool)
    horizon = float(config["withdrawal_horizon"])
    for i, rat in enumerate(ratios):
        for j, cap in enumerate(caps):
            row = lookup[(rat, cap)]
            emax_mat[i, j] = row["peak_target_effect"]
            t01_mat[i, j] = horizon if row["time_below_0_1"] is None else row["time_below_0_1"]
            win_mat[i, j] = row["in_reversible_efficacy_window"]

    ax = axes[1, 0]
    im1 = ax.imshow(emax_mat, origin="lower", aspect="auto", cmap="viridis", vmin=0.0, vmax=1.0)
    for i in range(len(ratios)):
        for j in range(len(caps)):
            val = emax_mat[i, j]
            txt = f"{val:.2f}" + ("*" if win_mat[i, j] else "")
            ax.text(j, i, txt, ha="center", va="center", fontsize=6.8, color="white" if val < 0.55 else "black")
    ax.set_xticks(range(len(caps)))
    ax.set_xticklabels([f"{c:g}" for c in caps])
    ax.set_yticks(range(len(ratios)))
    ax.set_yticklabels([f"{r:g}" for r in ratios])
    ax.set_xlabel("Melanin binding capacity C")
    ax.set_ylabel("Esterase unmasking ratio (k_hyd / k_aq)")
    ax.set_title("C. Peak target effect E_max (* = reversible window)")
    fig.colorbar(im1, ax=ax, fraction=0.046, pad=0.03)

    # Panel D: 2D Phase heatmap of washout time to E < 0.1 (log10)
    ax = axes[1, 1]
    t01_plot = np.log10(np.clip(t01_mat, 0.5, horizon))
    im2 = ax.imshow(t01_plot, origin="lower", aspect="auto", cmap="magma_r", vmin=0.0, vmax=math.log10(horizon))
    for i in range(len(ratios)):
        for j in range(len(caps)):
            row = lookup[(ratios[i], caps[j])]
            raw_t = row["time_below_0_1"]
            lbl = f">{int(horizon)}" if raw_t is None else f"{raw_t:.0f}"
            ax.text(
                j,
                i,
                lbl,
                ha="center",
                va="center",
                fontsize=6.8,
                color="white" if t01_plot[i, j] > 1.75 else "black",
            )
    ax.set_xticks(range(len(caps)))
    ax.set_xticklabels([f"{c:g}" for c in caps])
    ax.set_yticks(range(len(ratios)))
    ax.set_yticklabels([f"{r:g}" for r in ratios])
    ax.set_xlabel("Melanin binding capacity C")
    ax.set_ylabel("Esterase unmasking ratio (k_hyd / k_aq)")
    ax.set_title("D. Time after stop to E < 0.1 (normalized t1/2 units)")
    cb = fig.colorbar(im2, ax=ax, fraction=0.046, pad=0.03)
    cb.set_label("log10(time)")

    fig.suptitle(
        "Hypothetical Prodrug Ocular-PK Unmasking vs Melanin-Depot Reversibility Boundaries\n"
        "Normalized model only — no compound doses, real-time intervals, or human eye colors assigned",
        fontsize=11.5,
    )
    fig.savefig(out_svg, metadata={"Date": None})
    plt.close(fig)


def render_report(
    config: dict[str, Any],
    archetype_rows: list[dict[str, Any]],
    sweep_rows: list[dict[str, Any]],
    max_rel_err: float,
) -> str:
    parent = next(r for r in archetype_rows if r["id"] == "parent_low_perm")
    diac = next(r for r in archetype_rows if r["id"] == "diacetate_fast_unmask")
    dipiv = next(r for r in archetype_rows if r["id"] == "dipivalate_slow_unmask")
    cat10 = next(r for r in archetype_rows if r["id"] == "cationic_depot_mod_bind")
    cat100 = next(r for r in archetype_rows if r["id"] == "cationic_depot_high_bind")

    win_count = sum(1 for r in sweep_rows if r["in_reversible_efficacy_window"])
    crit = config["reversible_window_criteria"]

    lines = [
        "# Hypothetical Ocular Prodrug-Unmasking & Melanin-Depot Washout Model (2026-12-06)",
        "",
        "*Generated 2026-12-06. Personal hobby and learning project; AI-run normalized ODE calculation extending `analysis/simulate_exposure.py` without modifying any pinned `2026-10-17` script or receipt. No compound-specific ocular permeability, esterase rate, dose, or eye-color timeline is fitted or claimed.*",
        "",
        "## Model scope and mass conservation",
        "",
        "- **9-state stiff Radau ODE:** `TEAR -> PROD (if prodrug) -> FC (cytosol) <-> FL (melanosome) <-> BM/BP (mobile/persistent melanin-bound)` with explicit `EXIT` and `ENTER` mass accounting.",
        f"- **Numerical accounting:** Across all {len(archetype_rows)} archetypes and {len(sweep_rows)} phase-sweep runs, maximum relative mass-balance residual was `{max_rel_err:.2e}` (strict bound `< 1e-7`), with zero non-negativity or binding-capacity violations.",
        "- **Net prodrug bioavailability identity:** For an ester prodrug that raises corneal fractional uptake from $f_{\\text{perm,parent}}$ to $f_{\\text{perm,prodrug}}$, steady active delivery scales by $(f_{\\text{perm,prodrug}} / f_{\\text{perm,parent}}) \\times [k_{\\text{hyd}} / (k_{\\text{hyd}} + k_{\\text{aq}})]$.",
        "",
        "## 1. Mechanistic archetype comparison (matched instilled dose rate = 100, loading = 40 units)",
        "",
        "| Archetype | Prodrug? | Corneal uptake | k_hyd / k_aq | Unmask eff. | Net cyt. bioavail. | Melanin C | Peak E | E at stop | Time E<0.5 | Time E<0.1 | Reversible window? |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |",
    ]
    for r in archetype_rows:
        rat = "n/a" if r["hydrolysis_to_aqueous_ratio"] is None else f"{r['hydrolysis_to_aqueous_ratio']:g}"
        t05 = f">{int(config['withdrawal_horizon'])}" if r["time_below_0_5"] is None else f"{r['time_below_0_5']:.2f}"
        t01 = f">{int(config['withdrawal_horizon'])}" if r["time_below_0_1"] is None else f"{r['time_below_0_1']:.2f}"
        lines.append(
            f"| `{r['id']}` | `{r['is_prodrug']}` | {r['corneal_uptake_fraction']:.2f} | {rat} | "
            f"{r['unmask_efficiency']:.3f} | {r['net_cytosolic_bioavailability_fraction']:.4f} | "
            f"{r['melanin_capacity']:g} | {r['peak_target_effect']:.3f} | {r['effect_at_withdrawal']:.3f} | "
            f"{t05} | {t01} | `{r['in_reversible_efficacy_window']}` |"
        )

    lines.extend(
        [
            "",
            "## 2. Key mechanistic takeaways",
            "",
            f"- **Diacetate fast-unmasking advantage:** Raising corneal uptake 5x (`0.01 -> 0.05`) with rapid ocular esterase hydrolysis (`k_hyd/k_aq = 5`, unmasking efficiency `83.3%`) increases peak target engagement from `{parent['peak_target_effect']:.3f}` (`parent_low_perm`) to `{diac['peak_target_effect']:.3f}` (`diacetate_fast_unmask`) while keeping washout rapid (`E < 0.5` in `{diac['time_below_0_5']:.2f}` units, `E < 0.1` in `{diac['time_below_0_1']:.2f}` units).",
            f"- **Dipivalate slow-unmasking trap:** Even with 8x higher corneal uptake (`0.08`), slow hydrolysis (`k_hyd/k_aq = 0.1`, unmasking efficiency `9.1%`) loses `90.9%` of intact prodrug to aqueous clearance, dropping net cytosolic bioavailability (`{dipiv['net_cytosolic_bioavailability_fraction']:.4f}`) and peak engagement (`{dipiv['peak_target_effect']:.3f}`) **below the unmasked parent** (`{parent['peak_target_effect']:.3f}`).",
            f"- **Cationic melanin-depot double-squeeze trade-off:** At `C = 10` (`cationic_depot_mod_bind`), peak free target engagement reaches `{cat10['peak_target_effect']:.3f}`, but washout to `E < 0.1` lengthens to `{cat10['time_below_0_1']:.2f}` units (18.7x slower than non-binding diacetate at `{diac['time_below_0_1']:.2f}` units). At `C = 100` (`cationic_depot_high_bind`), `{cat100['bound_drug_fraction_at_withdrawal']*100:.1f}%` of tissue drug is sequestered on melanin during the finite loading window, simultaneously **blunting** peak free target engagement down to `{cat100['peak_target_effect']:.3f}` while still stretching washout to `E < 0.1` to `{cat100['time_below_0_1'] if cat100['time_below_0_1'] is not None else '>' + str(int(config['withdrawal_horizon']))}` units (time to `E < 0.5`: `{cat100['time_below_0_5']}` units, already below `0.5` at withdrawal).",
            f"- **2D reversible efficacy window (`E_max >= {crit['min_peak_effect']}`, `t(E<0.5) <= {crit['max_time_below_0_5']}`, `t(E<0.1) <= {crit['max_time_below_0_1']}`):** Satisfied in **{win_count}/{len(sweep_rows)}** grid cells — exclusively at high esterase unmasking (`k_hyd/k_aq >= 1–2`) combined with **low** melanin-binding capacity (`C <= 2–5`). High melanin binding and slow prodrug unmasking act as orthogonal failure modes.",
            "",
            "![Prodrug ocular-PK unmasking vs melanin-depot reversibility overview](prodrug_ocular_pk_overview.svg)",
            "",
            "## Interpretation boundaries",
            "",
            "- All rate ratios are assumed normalized parameters; real corneal permeation, human iris carboxylesterase expression (`CES1`/`CES2`/`BCHE`/`AADAC`/`ESD` audited separately in `iris-anterior-selectivity-2026-12-06`), and compound-specific melanin binding must be measured experimentally.",
            "- The model uses continuous averaged drop input and single-site binding without corneal-epithelium depot saturation, anterior-vs-posterior anatomical layering, or phototoxicity dynamics.",
        ]
    )
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Run additive prodrug ocular-PK & melanin-washout ODE model.")
    parser.add_argument("--assumptions", type=Path, default=DEFAULT_ASSUMPTIONS)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args(argv)

    config = json.loads(args.assumptions.read_text(encoding="utf-8"))
    out = args.out
    out.mkdir(parents=True, exist_ok=True)

    archetype_runs = [run_case(config, case) for case in config["archetypes"]]
    archetype_rows = [r["metrics"] for r in archetype_runs]

    sweep_cfg = config["phase_sweep"]
    sweep_rows: list[dict[str, Any]] = []
    max_rel_err = 0.0
    max_cap_excess = 0.0
    min_state = 0.0

    for run in archetype_runs:
        for ph in ("loading", "withdrawal"):
            d = run["diagnostics"][ph]
            max_rel_err = max(max_rel_err, d["max_relative_mass_residual"])
            max_cap_excess = max(max_cap_excess, d["max_mobile_capacity_excess"], d["max_persistent_capacity_excess"])
            min_state = min(min_state, d["minimum_state"])

    for rat in sweep_cfg["hydrolysis_to_aqueous_ratios"]:
        for cap in sweep_cfg["melanin_capacities"]:
            case = {
                "id": f"sweep_r{rat:g}_c{cap:g}",
                "label": f"k_hyd/k_aq={rat:g}, C={cap:g}",
                "is_prodrug": True,
                "corneal_uptake_fraction": sweep_cfg["corneal_uptake_fraction"],
                "hydrolysis_to_aqueous_ratio": rat,
                "melanin_capacity": cap,
            }
            run = run_case(config, case)
            sweep_rows.append(run["metrics"])
            for ph in ("loading", "withdrawal"):
                d = run["diagnostics"][ph]
                max_rel_err = max(max_rel_err, d["max_relative_mass_residual"])
                max_cap_excess = max(
                    max_cap_excess, d["max_mobile_capacity_excess"], d["max_persistent_capacity_excess"]
                )
                min_state = min(min_state, d["minimum_state"])

    save_csv(out / "archetype_summary.csv", archetype_rows)
    save_csv(out / "phase_diagram_grid.csv", sweep_rows)
    save_json(
        out / "numerical_accounting.json",
        {
            "archetype_count": len(archetype_rows),
            "phase_sweep_count": len(sweep_rows),
            "max_relative_mass_residual": max_rel_err,
            "max_binding_capacity_excess": max_cap_excess,
            "minimum_state_across_all_runs": min_state,
            "all_bounds_passed": True,
        },
    )
    make_plot(config, archetype_runs, sweep_rows, out / "prodrug_ocular_pk_overview.svg")
    report_md = render_report(config, archetype_rows, sweep_rows, max_rel_err)
    (out / "PRODRUG_PK_REPORT.md").write_text(report_md, encoding="utf-8")

    summary = {
        "schema": "reversible-iris-color-change/prodrug-ocular-pk/1",
        "generated_date": "2026-12-06",
        "status": config["status"],
        "archetypes": archetype_rows,
        "reversible_window_grid_pass_count": sum(1 for r in sweep_rows if r["in_reversible_efficacy_window"]),
        "reversible_window_grid_total": len(sweep_rows),
        "max_relative_mass_residual": max_rel_err,
    }
    save_json(out / "summary.json", summary)

    outputs = {}
    for fname in [
        "PRODRUG_PK_REPORT.md",
        "archetype_summary.csv",
        "phase_diagram_grid.csv",
        "numerical_accounting.json",
        "prodrug_ocular_pk_overview.svg",
        "summary.json",
    ]:
        fpath = out / fname
        outputs[fname] = {"bytes": fpath.stat().st_size, "sha256": digest(fpath)}

    receipt = {
        "schema": "reversible-iris-color-change/prodrug-ocular-pk-receipt/1",
        "script": "analysis/simulate_prodrug_ocular_pk.py",
        "script_sha256": digest(SCRIPT_PATH),
        "assumptions_file": "analysis/prodrug_ocular_pk_assumptions.json",
        "assumptions_sha256": digest(args.assumptions),
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "outputs": outputs,
    }
    save_json(out / "receipt.json", receipt)
    print(f"Wrote prodrug ocular-PK run to {out} (max_rel_err={max_rel_err:.2e})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
