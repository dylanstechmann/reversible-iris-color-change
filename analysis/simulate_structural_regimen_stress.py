#!/usr/bin/env python3
"""Wave 6 Structural-Assumption, Pulsed Topical Dosing, Recycling (q) & Optical Pathway Stress Test (2026-12-07).

Personal hobby and learning computational research project; AI-assisted structural
model sensitivity and dosing-regimen stress test extending the 9-state ocular
prodrug-PK ODE (`analysis/simulate_coupled_pk_optics.py`) and the untouched
pinned Sarna & Swartz (1988) layered `OpticsV1Model`
(`analysis/optics-v1-measured-melanin-run-2026-11-09/simulate_optics_v1.py`).

Directly addresses four structural caveats identified in `docs/WAVE1_4_ADVERSARIAL_AUDIT.md`:
1. Pulsed topical eyedrop dosing vs. continuous infusion at exact conserved total dose.
2. Carried-drug recycling fraction `q in [0.0, 1.0]` under added disposal (with exact
   `C = 0` invariance verification and co-cleared drug fraction tracking).
3. Continuous dense-output peak and 50% optical recovery root-finding (`brentq`) vs.
   the Wave 3 `dt = 5.0` discrete withdrawal grid quantization.
4. Decoupled stromal eumelanin-vs-pheomelanin pathways (pheomelanin sparing & MC1R/ASIP
   switch) and posterior IPE co-depletion optical-shielding stress.

Caveat: Hypothetical uncalibrated normalized times and order-of-magnitude 550 nm melanin
absorbance — not clinical dosing guidance, eye-color prediction, or safety validation.
"""
from __future__ import annotations

import argparse
import bisect
import csv
import json
import math
import platform
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import scipy
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar

SCRIPT_PATH = Path(__file__).resolve()
ANALYSIS_DIR = Path(__file__).resolve().parent
REPO_ROOT = Path(__file__).resolve().parent.parent
if str(ANALYSIS_DIR) not in sys.path:
    sys.path.insert(0, str(ANALYSIS_DIR))

import simulate_coupled_pk_optics as coupled

TEAR, PROD, FC, FL, BM, BP, M, EXIT, ENTER, COCLEARED = range(10)

DEFAULT_ASSUMPTIONS = ANALYSIS_DIR / "structural_regimen_stress_assumptions.json"
DEFAULT_OUT = ANALYSIS_DIR / "structural-regimen-stress-run-2026-12-07"
SVG_HASHSALT = "iris-structural-regimen-stress-2026-12-07"


def _repo_rel_or_str(path: Path) -> str:
    resolved = path.resolve()
    try:
        return resolved.relative_to(REPO_ROOT.resolve()).as_posix()
    except ValueError:
        return str(resolved)


def _require_finite(name: str, value: Any) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{name} must be a finite number, got {value!r}")
    out = float(value)
    if not math.isfinite(out):
        raise ValueError(f"{name} must be finite, got {value!r}")
    return out


def _unique_json_pairs(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON key not permitted: {k!r}")
        out[k] = v
    return out


def _reject_nonfinite_constant(token: str) -> Any:
    raise ValueError(f"Non-finite JSON constant not permitted: {token!r}")


def _load_strict_json(path: Path) -> Any:
    return json.loads(
        path.read_text(encoding="utf-8"),
        object_pairs_hook=_unique_json_pairs,
        parse_constant=_reject_nonfinite_constant,
    )


def build_validated_ode_params(
    coupled_config: dict[str, Any],
    scen: dict[str, Any],
    *,
    returned_fraction_q: float | None = None,
) -> dict[str, float]:
    """Build and strictly validate 9-state (+ co-cleared tracker) ODE parameters."""
    ln2 = math.log(2.0)

    tear_ht = _require_finite("tear_drain_half_time", coupled_config["tear_drain_half_time"])
    aq_ht = _require_finite("aqueous_prodrug_half_time", coupled_config["aqueous_prodrug_half_time"])
    kd = _require_finite("base_binding_Kd", coupled_config["base_binding_Kd"])
    off_ht = _require_finite("base_off_half_time", coupled_config["base_off_half_time"])
    trans_ht = _require_finite("base_transport_half_time", coupled_config["base_transport_half_time"])
    native_ht = _require_finite(
        "hypothetical_native_pigment_half_time",
        coupled_config["hypothetical_native_pigment_half_time"],
    )
    disposal_ht = _require_finite(
        "hypothetical_added_disposal_half_time",
        coupled_config["hypothetical_added_disposal_half_time"],
    )
    vc = _require_finite("cytosol_volume", coupled_config["cytosol_volume"])
    vl = _require_finite("melanosome_volume", coupled_config["melanosome_volume"])
    for nm, val in (
        ("tear_drain_half_time", tear_ht),
        ("aqueous_prodrug_half_time", aq_ht),
        ("base_binding_Kd", kd),
        ("base_off_half_time", off_ht),
        ("base_transport_half_time", trans_ht),
        ("hypothetical_native_pigment_half_time", native_ht),
        ("hypothetical_added_disposal_half_time", disposal_ht),
        ("cytosol_volume", vc),
        ("melanosome_volume", vl),
    ):
        if val <= 0.0:
            raise ValueError(f"{nm} must be strictly positive, got {val}")

    f_perm = _require_finite("corneal_uptake_fraction", scen["corneal_uptake_fraction"])
    if not (0.0 < f_perm < 1.0):
        raise ValueError(f"corneal_uptake_fraction must satisfy 0 < f_perm < 1, got {f_perm}")

    is_prodrug = bool(scen["is_prodrug"])
    k_aq = ln2 / aq_ht
    if is_prodrug:
        ratio = _require_finite("hydrolysis_to_aqueous_ratio", scen["hydrolysis_to_aqueous_ratio"])
        if ratio <= 0.0:
            raise ValueError(f"hydrolysis_to_aqueous_ratio must be > 0 for prodrug, got {ratio}")
        k_hyd = ratio * k_aq
        prod_frac = 1.0
    else:
        k_hyd = 0.0
        prod_frac = 0.0

    capacity = _require_finite("melanin_capacity", scen["melanin_capacity"])
    if capacity < 0.0:
        raise ValueError(f"melanin_capacity must be >= 0, got {capacity}")

    persistent = _require_finite("persistent_fraction", scen.get("persistent_fraction", 0.0))
    if not (0.0 <= persistent < 1.0):
        raise ValueError(f"persistent_fraction must satisfy 0 <= p < 1, got {persistent}")

    raw_q = scen.get("returned_fraction_q", 1.0) if returned_fraction_q is None else returned_fraction_q
    q = _require_finite("returned_fraction_q", raw_q)
    if not (0.0 <= q <= 1.0):
        raise ValueError(f"returned_fraction_q must satisfy 0 <= q <= 1, got {q}")

    k_tear = ln2 / tear_ht
    k_perm = k_tear * f_perm / (1.0 - f_perm)
    koff = ln2 / off_ht
    kon = koff / kd
    conductance = ln2 * vl / trans_ht
    k0 = ln2 / native_ht
    k_added = (ln2 / disposal_ht) if bool(scen.get("added_disposal")) else 0.0

    return {
        "vc": vc,
        "vl": vl,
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
        "q": q,
    }


def build_dosing_segments(
    loading_duration: float,
    continuous_dose_rate: float,
    dose_interval: float | None,
    pulse_width: float,
) -> tuple[list[tuple[float, float, float]], int, float]:
    """Return piecewise-constant (t0, t1, dose_rate) loading segments conserving exact total dose."""
    t_load = _require_finite("loading_duration", loading_duration)
    r_cont = _require_finite("instilled_dose_rate", continuous_dose_rate)
    if t_load <= 0.0 or r_cont <= 0.0:
        raise ValueError("loading_duration and instilled_dose_rate must be > 0")
    total_dose = r_cont * t_load

    if dose_interval is None:
        return [(0.0, t_load, r_cont)], 0, total_dose

    dt_dose = _require_finite("dose_interval", dose_interval)
    pw = _require_finite("pulse_width", pulse_width)
    if dt_dose <= 0.0:
        raise ValueError(f"dose_interval must be > 0, got {dt_dose}")
    if not (0.0 < pw < dt_dose):
        raise ValueError(f"pulse_width must satisfy 0 < pulse_width < dose_interval ({pw} vs {dt_dose})")

    n_pulses_f = t_load / dt_dose
    n_pulses = int(round(n_pulses_f))
    if n_pulses <= 0 or abs(n_pulses * dt_dose - t_load) > 1e-9:
        raise ValueError(
            f"loading_duration ({t_load}) must be an exact positive integer multiple of dose_interval ({dt_dose})"
        )

    pulse_mass = total_dose / float(n_pulses)
    pulse_rate = pulse_mass / pw
    segments: list[tuple[float, float, float]] = []
    for k in range(n_pulses):
        t_start = k * dt_dose
        t_pulse_end = t_start + pw
        t_next = (k + 1) * dt_dose
        segments.append((t_start, t_pulse_end, pulse_rate))
        segments.append((t_pulse_end, t_next, 0.0))

    realized_dose = sum((t1 - t0) * rate for t0, t1, rate in segments)
    if abs(realized_dose - total_dose) > 1e-8 * max(1.0, total_dose):
        raise ValueError(f"Pulsed schedule total dose mismatch: {realized_dose} vs {total_dose}")
    return segments, n_pulses, total_dose


@dataclass(frozen=True)
class PiecewiseTrajectory:
    """Continuous piecewise dense-output ODE trajectory with mass-conservation diagnostics."""

    t_load: float
    t_end: float
    segments: list[tuple[float, float, Any]]
    segment_ends: list[float]
    max_rel_err: float
    min_state_value: float
    total_enter: float
    total_cocleared: float
    final_exit: float
    persistent: float
    melanosome_volume: float

    def eval_state(self, t: float) -> np.ndarray:
        tc = min(max(float(t), 0.0), self.t_end)
        idx = bisect.bisect_left(self.segment_ends, tc)
        if idx >= len(self.segments):
            idx = len(self.segments) - 1
        _t0, _t1, sol = self.segments[idx]
        return np.asarray(sol.sol(tc), dtype=float)

    def eval_pigment_fraction(self, t: float) -> float:
        y = self.eval_state(t)
        return float(max(0.0, min(1.0, self.persistent + float(y[M]))))

    def eval_luminal_and_effect(self, t: float) -> tuple[float, float]:
        y = self.eval_state(t)
        lum = max(0.0, float(y[FL]) / self.melanosome_volume)
        return lum, lum / (1.0 + lum)


def integrate_piecewise_ode(
    coupled_config: dict[str, Any],
    p: dict[str, float],
    *,
    dose_interval: float | None = None,
    pulse_width: float = 0.05,
    solver_cfg: dict[str, Any] | None = None,
    invariants: dict[str, Any] | None = None,
) -> tuple[PiecewiseTrajectory, int, float]:
    """Integrate the 10-state ODE (9 physical + co-cleared tracker) across loading & withdrawal."""
    vc = p["vc"]
    vl = p["vl"]
    tc = p["conductance"] / vc
    tl = p["conductance"] / vl
    q = p["q"]

    t_load = _require_finite("loading_duration", coupled_config["loading_duration"])
    wd_horizon = _require_finite("withdrawal_horizon", coupled_config["withdrawal_horizon"])
    r_cont = _require_finite("instilled_dose_rate", coupled_config["instilled_dose_rate"])
    if wd_horizon <= 0.0:
        raise ValueError(f"withdrawal_horizon must be > 0, got {wd_horizon}")

    scfg = solver_cfg or {}
    method = str(scfg.get("method", "Radau"))
    rtol = float(scfg.get("rtol", 1e-9))
    atol = float(scfg.get("atol", 1e-11))
    max_step_load = float(scfg.get("max_step_load", 1.0))
    max_step_wd = float(scfg.get("max_step_withdrawal", 2.0))

    inv = invariants or {}
    max_rel_err_limit = float(inv.get("max_rel_err_limit", 1e-8))
    min_state_limit = float(inv.get("min_state_limit", -1e-8))

    load_segments, n_pulses, total_dose = build_dosing_segments(
        t_load, r_cont, dose_interval, pulse_width
    )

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
            cocleared_rate = (1.0 - q) * carried
            return [
                dose_rate - (p["k_tear"] + p["k_perm"]) * y[TEAR],
                p["prod_frac"] * perm - (p["k_aq"] + p["k_hyd"]) * y[PROD],
                (1.0 - p["prod_frac"]) * perm + hyd - p["ke"] * y[FC] - transfer,
                transfer - jm - jp + q * carried,
                jm - carried,
                jp,
                p["k0"] * (1.0 - p["persistent"]) * (1.0 - eff) - loss * y[M],
                p["k_tear"] * y[TEAR] + p["k_aq"] * y[PROD] + p["ke"] * y[FC] + cocleared_rate,
                dose_rate,
                cocleared_rate,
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

        J = np.zeros((10, 10), dtype=float)
        J[TEAR, TEAR] = -(p["k_tear"] + p["k_perm"])
        J[PROD, TEAR] = p["prod_frac"] * p["k_perm"]
        J[PROD, PROD] = -(p["k_aq"] + p["k_hyd"])
        J[FC, TEAR] = (1.0 - p["prod_frac"]) * p["k_perm"]
        J[FC, PROD] = p["k_hyd"]
        J[FC, FC] = -p["ke"] - tc
        J[FC, FL] = tl
        J[FL, FC] = tc
        J[FL, FL] = -tl - jm_l - jp_l + q * dloss * y[BM]
        J[FL, BM] = -j_bound + q * loss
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
        J[EXIT, FL] = (1.0 - q) * dloss * y[BM]
        J[EXIT, BM] = (1.0 - q) * loss
        J[COCLEARED, FL] = (1.0 - q) * dloss * y[BM]
        J[COCLEARED, BM] = (1.0 - q) * loss
        return J

    y_cur = np.zeros(10, dtype=float)
    y_cur[M] = 1.0 - p["persistent"]

    all_segments: list[tuple[float, float, Any]] = []
    segment_ends: list[float] = []
    max_rel_err = 0.0
    min_state = float(np.min(y_cur))

    def _record_segment(t0: float, t1: float, rate: float, max_step: float) -> None:
        nonlocal y_cur, max_rel_err, min_state
        seg_max_step = min(max_step, max(1e-4, (t1 - t0) / 2.0)) if rate > 0.0 and (t1 - t0) < max_step else max_step
        sol = solve_ivp(
            make_rhs(rate),
            (t0, t1),
            y_cur,
            method=method,
            jac=jac,
            dense_output=True,
            rtol=rtol,
            atol=atol,
            max_step=seg_max_step,
        )
        if not sol.success:
            raise RuntimeError(f"ODE segment [{t0}, {t1}] failed: {sol.message}")
        all_segments.append((t0, t1, sol))
        segment_ends.append(t1)

        total_acc = (
            sol.y[TEAR] + sol.y[PROD] + sol.y[FC] + sol.y[FL] + sol.y[BM] + sol.y[BP] + sol.y[EXIT]
        )
        rel_err = float(np.max(np.abs(total_acc - sol.y[ENTER]) / np.maximum(1.0, sol.y[ENTER])))
        if not math.isfinite(rel_err):
            raise RuntimeError(f"Non-finite mass residual on segment [{t0}, {t1}]")
        max_rel_err = max(max_rel_err, rel_err)
        seg_min = float(np.min(sol.y))
        if not math.isfinite(seg_min):
            raise RuntimeError(f"Non-finite ODE state on segment [{t0}, {t1}]")
        min_state = min(min_state, seg_min)
        y_cur = sol.y[:, -1].copy()

    for t0, t1, rate in load_segments:
        _record_segment(t0, t1, rate, max_step_load)

    t_end = t_load + wd_horizon
    _record_segment(t_load, t_end, 0.0, max_step_wd)

    if max_rel_err > max_rel_err_limit:
        raise RuntimeError(f"Mass conservation violated: {max_rel_err:.3e} > {max_rel_err_limit:.3e}")
    if min_state < min_state_limit:
        raise RuntimeError(f"Non-negativity violated: min_state={min_state:.3e} < {min_state_limit:.3e}")

    total_enter = float(y_cur[ENTER])
    if abs(total_enter - total_dose) > 1e-6 * max(1.0, total_dose):
        raise RuntimeError(f"Integrated ENTER ({total_enter}) differs from total_dose ({total_dose})")

    total_cocleared = float(y_cur[COCLEARED])
    final_exit = float(y_cur[EXIT])
    if total_cocleared < -1e-8 or total_cocleared > final_exit + 1e-8:
        raise RuntimeError(
            f"Co-cleared mass bound violated: cocleared={total_cocleared}, exit={final_exit}"
        )

    traj = PiecewiseTrajectory(
        t_load=t_load,
        t_end=t_end,
        segments=all_segments,
        segment_ends=segment_ends,
        max_rel_err=max_rel_err,
        min_state_value=min_state,
        total_enter=total_enter,
        total_cocleared=max(0.0, total_cocleared),
        final_exit=final_exit,
        persistent=p["persistent"],
        melanosome_volume=vl,
    )
    return traj, n_pulses, total_dose


def compute_pathway_masses(
    base: dict[str, Any],
    pigment_fraction: float,
    pathway: dict[str, Any],
) -> tuple[float, float, float]:
    """Map normalized stromal pigment fraction onto (M_eu, M_ph, M_ipe) under an optical pathway."""
    pf = float(max(0.0, min(1.0, pigment_fraction)))
    M_eu0 = _require_finite("M_eu0", base["M_eu0"])
    M_ph0 = _require_finite("M_ph0", base["M_ph0"])
    M_ipe0 = _require_finite("M_ipe", base["M_ipe"])
    kind = str(pathway["kind"])

    if kind == "proportional":
        return M_eu0 * pf, M_ph0 * pf, M_ipe0
    if kind == "pheo_spared":
        return M_eu0 * pf, M_ph0, M_ipe0
    if kind == "pheo_switch":
        sw = _require_finite("pheo_switch_fraction", pathway["pheo_switch_fraction"])
        if not (0.0 <= sw <= 1.0):
            raise ValueError(f"pheo_switch_fraction must be in [0, 1], got {sw}")
        return M_eu0 * pf, M_ph0 + sw * M_eu0 * (1.0 - pf), M_ipe0
    if kind == "ipe_leakage":
        alpha = _require_finite("ipe_depletion_coupling", pathway["ipe_depletion_coupling"])
        if not (0.0 <= alpha <= 1.0):
            raise ValueError(f"ipe_depletion_coupling must be in [0, 1], got {alpha}")
        return M_eu0 * pf, M_ph0 * pf, M_ipe0 * (1.0 - alpha * (1.0 - pf))
    raise ValueError(f"Unknown optical pathway kind: {kind!r}")


class PathwayOpticsEvaluator:
    """Fast exact evaluator matching pinned `OpticsV1Model.compute(...)` for any (M_eu, M_ph, M_ipe)."""

    def __init__(self, optics_model: Any, base: dict[str, Any]) -> None:
        self.optics_model = optics_model
        self.base = base
        self.base_opt = optics_model.compute(base["M_eu0"], base["M_ph0"], M_ipe=base["M_ipe"])
        self.phi = float(optics_model.assumptions["path_fraction"])
        L_s = float(optics_model.geom["stromal_thickness_cm"])
        self.ipe_base = float(optics_model.ipe["ipe_base_reflectance"])

        eu_eps_list = []
        ph_eps_list = []
        B_list = []
        for wl in optics_model.wls:
            eu_e, ph_e = optics_model.absorption_mass_coefficient(wl)
            _, mus_back = optics_model.scattering_coefficient(wl)
            eu_eps_list.append(eu_e)
            ph_eps_list.append(ph_e)
            B_list.append(min(1.0 - math.exp(-mus_back * L_s), 1.0))

        self.eu_eps = np.asarray(eu_eps_list, dtype=float)
        self.ph_eps = np.asarray(ph_eps_list, dtype=float)
        self.B = np.asarray(B_list, dtype=float)
        self.one_minus_B = 1.0 - self.B
        self.weights = np.asarray(optics_model.colorimetry["weights"], dtype=float)
        self.white = np.asarray(optics_model.colorimetry["white"], dtype=float)
        self._delta3 = (6.0 / 29.0) ** 3
        self._lin_slope = 1.0 / (3.0 * (6.0 / 29.0) ** 2)
        self._lin_offset = 4.0 / 29.0

        # Exact 550 nm eumelanin absorption coefficient for single-pass IPE shielding proxy
        eu_550, _ = optics_model.absorption_mass_coefficient(550.0)
        self.eu_eps_550 = float(eu_550)

    def eval_single(self, M_eu: float, M_ph: float, M_ipe: float) -> dict[str, Any]:
        A = self.eu_eps * M_eu + self.ph_eps * M_ph
        rho = self.ipe_base * np.exp(-2.0 * self.eu_eps * M_ipe)
        R = np.clip(self.B * np.exp(-2.0 * self.phi * A) + self.one_minus_B * np.exp(-2.0 * A) * rho, 0.0, 1.0)
        xyz = (R @ self.weights) / self.white
        f = np.where(
            xyz > self._delta3,
            np.cbrt(np.maximum(xyz, 0.0)),
            xyz * self._lin_slope + self._lin_offset,
        )
        L_star = float(116.0 * f[1] - 16.0)
        a_star = float(500.0 * (f[0] - f[1]))
        b_star = float(200.0 * (f[1] - f[2]))
        lab = {"L_star": L_star, "a_star": a_star, "b_star": b_star}
        de00 = coupled.ciede2000(self.base_opt, lab)
        chroma = math.hypot(a_star, b_star)
        hue_deg = (math.degrees(math.atan2(b_star, a_star)) + 360.0) % 360.0
        srgb_hex, _, _ = coupled.spectrum_to_srgb_hex(R.tolist(), self.optics_model.colorimetry)
        return {
            "L_star": L_star,
            "a_star": a_star,
            "b_star": b_star,
            "chroma": chroma,
            "hue_deg": hue_deg,
            "delta_E00": de00,
            "srgb_hex": srgb_hex,
            "ipe_550nm_transmittance_proxy": math.exp(-self.eu_eps_550 * M_ipe),
        }

    def eval_de00_only(self, M_eu: float, M_ph: float, M_ipe: float) -> float:
        A = self.eu_eps * M_eu + self.ph_eps * M_ph
        rho = self.ipe_base * np.exp(-2.0 * self.eu_eps * M_ipe)
        R = np.clip(self.B * np.exp(-2.0 * self.phi * A) + self.one_minus_B * np.exp(-2.0 * A) * rho, 0.0, 1.0)
        xyz = (R @ self.weights) / self.white
        f = np.where(
            xyz > self._delta3,
            np.cbrt(np.maximum(xyz, 0.0)),
            xyz * self._lin_slope + self._lin_offset,
        )
        lab = {
            "L_star": float(116.0 * f[1] - 16.0),
            "a_star": float(500.0 * (f[0] - f[1])),
            "b_star": float(200.0 * (f[1] - f[2])),
        }
        return coupled.ciede2000(self.base_opt, lab)


def extract_continuous_optical_metrics(
    traj: PiecewiseTrajectory,
    evaluator: PathwayOpticsEvaluator,
    pathway: dict[str, Any],
    *,
    recovery_peak_de00_floor: float = 0.2,
) -> dict[str, Any]:
    """Compute continuous peak ΔE00, continuous brentq 50% recovery, and dt=5.0 grid delta."""

    def de00_at(t: float) -> float:
        pf = traj.eval_pigment_fraction(t)
        m_eu, m_ph, m_ipe = compute_pathway_masses(evaluator.base, pf, pathway)
        return evaluator.eval_de00_only(m_eu, m_ph, m_ipe)

    # 1. Scan grid (fine loading + withdrawal + segment knots) to bracket continuous peak
    scan_set: set[float] = {0.0, traj.t_load, traj.t_end}
    for t_knot in traj.segment_ends:
        scan_set.add(t_knot)
    for t in np.linspace(0.0, traj.t_load, int(round(traj.t_load * 2)) + 1):
        scan_set.add(float(t))
    for t in np.linspace(traj.t_load, traj.t_end, int(round(traj.t_end - traj.t_load)) + 1):
        scan_set.add(float(t))
    scan_times = sorted(scan_set)
    scan_de = [de00_at(t) for t in scan_times]

    idx_max = int(np.argmax(scan_de))
    peak_t = scan_times[idx_max]
    peak_de = scan_de[idx_max]

    left_t = scan_times[max(0, idx_max - 1)]
    right_t = scan_times[min(len(scan_times) - 1, idx_max + 1)]
    if right_t > left_t + 1e-6:
        res = minimize_scalar(
            lambda x: -de00_at(float(x)),
            bounds=(left_t, right_t),
            method="bounded",
            options={"xatol": 1e-5},
        )
        if res.success:
            cand_t = float(res.x)
            cand_de = de00_at(cand_t)
            if cand_de > peak_de:
                peak_t = cand_t
                peak_de = cand_de

    # Full optical readout at continuous peak & window end, plus true trajectory minimum pigment
    peak_pf = traj.eval_pigment_fraction(peak_t)
    peak_masses = compute_pathway_masses(evaluator.base, peak_pf, pathway)
    peak_opt = evaluator.eval_single(*peak_masses)

    scan_pf = [traj.eval_pigment_fraction(t) for t in scan_times]
    idx_min_pf = int(np.argmin(scan_pf))
    min_pf = scan_pf[idx_min_pf]
    pf_left = scan_times[max(0, idx_min_pf - 1)]
    pf_right = scan_times[min(len(scan_times) - 1, idx_min_pf + 1)]
    if pf_right > pf_left + 1e-6:
        res_pf = minimize_scalar(
            lambda x: traj.eval_pigment_fraction(float(x)),
            bounds=(pf_left, pf_right),
            method="bounded",
            options={"xatol": 1e-5},
        )
        if res_pf.success:
            min_pf = min(min_pf, float(traj.eval_pigment_fraction(float(res_pf.x))))
    min_pf = min(min_pf, peak_pf)
    min_pf_masses = compute_pathway_masses(evaluator.base, min_pf, pathway)

    end_pf = traj.eval_pigment_fraction(traj.t_end)
    end_masses = compute_pathway_masses(evaluator.base, end_pf, pathway)
    end_opt = evaluator.eval_single(*end_masses)

    # 2. Continuous 50% post-withdrawal optical recovery via brentq
    rec_cont: float | None = None
    rec_censored = False
    rec_status = "evaluable"
    if peak_de <= recovery_peak_de00_floor:
        rec_censored = True
        rec_status = "censored_below_floor"
    else:
        target = 0.5 * peak_de
        t_start_search = max(traj.t_load, peak_t)
        wd_times = [t_start_search] + [t for t in scan_times if t > t_start_search]
        wd_vals = [de00_at(t) for t in wd_times]
        if wd_vals[0] <= target:
            rec_cont = max(0.0, t_start_search - traj.t_load)
        else:
            bracket: tuple[float, float] | None = None
            for i in range(1, len(wd_times)):
                if wd_vals[i] <= target:
                    bracket = (wd_times[i - 1], wd_times[i])
                    break
            if bracket is None:
                rec_censored = True
                rec_status = "censored_exceeds_horizon"
            else:
                t_a, t_b = bracket
                fa = de00_at(t_a) - target
                fb = de00_at(t_b) - target
                if fb == 0.0:
                    t_root = t_b
                elif fa == 0.0:
                    t_root = t_a
                else:
                    t_root = float(brentq(lambda x: de00_at(float(x)) - target, t_a, t_b, xtol=1e-6))
                rec_cont = max(0.0, t_root - traj.t_load)

    # 3. Wave 3 discrete dt=5.0 withdrawal grid recovery (quantization comparison)
    t_load_disc = np.linspace(0.0, traj.t_load, 31)
    t_wd_disc = np.linspace(traj.t_load, traj.t_end, 81)
    disc_times = np.concatenate([t_load_disc, t_wd_disc[1:]])
    disc_de = [de00_at(float(t)) for t in disc_times]
    disc_peak_idx = int(np.argmax(disc_de))
    disc_peak_de = disc_de[disc_peak_idx]
    rec_disc: float | None = None
    if disc_peak_de > recovery_peak_de00_floor:
        start_idx = max(len(t_load_disc) - 1, disc_peak_idx)
        for idx in range(start_idx, len(disc_times)):
            if disc_de[idx] <= 0.5 * disc_peak_de:
                rec_disc = float(disc_times[idx] - traj.t_load)
                break

    quant_delta: float | None = None
    if rec_cont is not None and rec_disc is not None:
        quant_delta = rec_disc - rec_cont

    return {
        "peak_delta_E00": float(peak_opt["delta_E00"]),
        "end_delta_E00": float(end_opt["delta_E00"]),
        "time_of_peak_delta_E00": float(peak_t),
        "min_pigment_fraction": float(min_pf),
        "end_pigment_fraction": float(end_pf),
        "recovery_50pct_time_continuous": None if rec_cont is None else float(rec_cont),
        "recovery_50pct_time_discrete_dt5": None if rec_disc is None else float(rec_disc),
        "grid_quantization_delta": None if quant_delta is None else float(quant_delta),
        "recovery_50pct_censored": rec_censored,
        "recovery_50pct_status": rec_status,
        "peak_L_star": float(peak_opt["L_star"]),
        "peak_a_star": float(peak_opt["a_star"]),
        "peak_b_star": float(peak_opt["b_star"]),
        "peak_chroma": float(peak_opt["chroma"]),
        "peak_hue_deg": float(peak_opt["hue_deg"]),
        "peak_srgb_hex": str(peak_opt["srgb_hex"]),
        "end_srgb_hex": str(end_opt["srgb_hex"]),
        "min_M_ipe_ug_per_cm2": float(min(peak_masses[2], min_pf_masses[2])),
        "peak_ipe_550nm_transmittance_proxy": float(peak_opt["ipe_550nm_transmittance_proxy"]),
    }


def compute_loading_effect_stats(
    traj: PiecewiseTrajectory,
    dose_interval: float | None,
) -> dict[str, float]:
    """Compute segment-aware loading mean effect, refined peak luminal free drug, and refined last-cycle trough."""
    eff_integral = 0.0
    peak_lum = 0.0
    peak_bracket: tuple[float, float] | None = None

    for t0, t1, sol in traj.segments:
        if t0 >= traj.t_load:
            continue
        seg_end = min(t1, traj.t_load)
        span = seg_end - t0
        if span <= 0.0:
            continue
        n_seg = max(25, min(201, int(math.ceil(span * 40.0)) + 1))
        ts = np.linspace(t0, seg_end, n_seg)
        ys = sol.sol(ts)
        lums = np.maximum(0.0, np.asarray(ys[FL], dtype=float) / traj.melanosome_volume)
        effs = lums / (1.0 + lums)
        eff_integral += float(np.trapezoid(effs, ts))
        idx_max = int(np.argmax(lums))
        seg_peak = float(lums[idx_max])
        if seg_peak > peak_lum:
            peak_lum = seg_peak
            lo = float(ts[max(0, idx_max - 1)])
            hi = float(ts[min(n_seg - 1, idx_max + 1)])
            peak_bracket = (lo, hi)

    if peak_bracket is not None and peak_bracket[1] > peak_bracket[0] + 1e-8:
        res_pk = minimize_scalar(
            lambda x: -traj.eval_luminal_and_effect(float(x))[0],
            bounds=peak_bracket,
            method="bounded",
            options={"xatol": 1e-6},
        )
        if res_pk.success:
            peak_lum = max(peak_lum, traj.eval_luminal_and_effect(float(res_pk.x))[0])

    mean_eff = eff_integral / traj.t_load

    if dose_interval is None:
        _, trough_eff = traj.eval_luminal_and_effect(traj.t_load)
    else:
        cycle_start = max(0.0, traj.t_load - dose_interval)
        cyc_pts: list[np.ndarray] = []
        for t0, t1, _sol in traj.segments:
            a = max(cycle_start, t0)
            b = min(traj.t_load, t1)
            if b > a:
                # Dense coverage inside pulse and early post-instillation hydrolysis/transport lag
                n_sub = max(33, min(161, int(math.ceil((b - a) * 60.0)) + 1))
                cyc_pts.append(np.linspace(a, b, n_sub))
                if b - a > 0.3:
                    cyc_pts.append(np.linspace(a, min(b, a + 0.3), 41))
        cyc_grid = np.unique(np.concatenate(cyc_pts)) if cyc_pts else np.linspace(cycle_start, traj.t_load, 81)
        cyc_effs = [traj.eval_luminal_and_effect(float(t))[1] for t in cyc_grid]
        idx_min = int(np.argmin(cyc_effs))
        trough_eff = float(cyc_effs[idx_min])
        lo = float(cyc_grid[max(0, idx_min - 1)])
        hi = float(cyc_grid[min(len(cyc_grid) - 1, idx_min + 1)])
        if hi > lo + 1e-8:
            res_min = minimize_scalar(
                lambda x: traj.eval_luminal_and_effect(float(x))[1],
                bounds=(lo, hi),
                method="bounded",
                options={"xatol": 1e-7},
            )
            if res_min.success:
                trough_eff = min(trough_eff, traj.eval_luminal_and_effect(float(res_min.x))[1])

    return {
        "mean_loading_effect": mean_eff,
        "trough_loading_effect_last_cycle": float(trough_eff),
        "peak_loading_free_luminal": peak_lum,
    }


def run_structural_stress_suite(
    stress_config: dict[str, Any],
    coupled_config: dict[str, Any],
    optics_model: Any,
) -> dict[str, Any]:
    """Execute all 3 Wave 6 structural/regimen stress analyses with strict invariant checks."""
    invariants = stress_config["invariants"]
    solver_cfg = stress_config["solver"]
    rec_floor = float(invariants["recovery_peak_de00_floor"])
    c0_tol = float(invariants["c0_q_invariance_tol"])

    baselines = coupled_config["baselines"]
    evaluators = {b["id"]: PathwayOpticsEvaluator(optics_model, b) for b in baselines}
    prop_pathway = {
        "id": "proportional_fixed_ipe",
        "kind": "proportional",
        "ipe_depletion_coupling": 0.0,
        "pheo_switch_fraction": 0.0,
    }

    ode_solve_count = 0
    max_rel_err_global = 0.0
    min_state_global = 0.0

    # --- Analysis 1: Pulsed topical eyedrop dosing vs continuous infusion ---
    pulsed_cfg = stress_config["pulsed_dosing"]
    pulse_width = float(pulsed_cfg["pulse_width"])
    cont_schedules = [s for s in pulsed_cfg["schedules"] if s["dose_interval"] is None]
    if len(cont_schedules) != 1:
        raise ValueError(
            f"pulsed_dosing.schedules must include exactly one continuous baseline (dose_interval=null), "
            f"found {len(cont_schedules)}"
        )
    pulsed_rows: list[dict[str, Any]] = []
    cont_peak_lookup: dict[tuple[str, str], float] = {}
    temp_pulsed: list[tuple[dict[str, Any], dict[str, Any], int, float, dict[str, float], float, dict[str, dict[str, Any]]]] = []
    total_dose_ref = float(coupled_config["instilled_dose_rate"]) * float(coupled_config["loading_duration"])
    t_end_ref = float(coupled_config["loading_duration"]) + float(coupled_config["withdrawal_horizon"])

    for reg in pulsed_cfg["regimens"]:
        p = build_validated_ode_params(coupled_config, reg)
        for sched in pulsed_cfg["schedules"]:
            traj, n_pulses, total_dose = integrate_piecewise_ode(
                coupled_config,
                p,
                dose_interval=sched["dose_interval"],
                pulse_width=pulse_width,
                solver_cfg=solver_cfg,
                invariants=invariants,
            )
            ode_solve_count += 1
            max_rel_err_global = max(max_rel_err_global, traj.max_rel_err)
            min_state_global = min(min_state_global, traj.min_state_value)
            load_stats = compute_loading_effect_stats(traj, sched["dose_interval"])
            base_metrics: dict[str, dict[str, Any]] = {}
            for base in baselines:
                bid = base["id"]
                metrics = extract_continuous_optical_metrics(
                    traj, evaluators[bid], prop_pathway, recovery_peak_de00_floor=rec_floor
                )
                base_metrics[bid] = metrics
                if sched["dose_interval"] is None:
                    cont_peak_lookup[(bid, reg["id"])] = metrics["peak_delta_E00"]
            temp_pulsed.append((reg, sched, n_pulses, total_dose, load_stats, traj.max_rel_err, base_metrics))

    for reg, sched, n_pulses, total_dose, load_stats, seg_err, base_metrics in temp_pulsed:
        for base in baselines:
            bid = base["id"]
            metrics = base_metrics[bid]
            cont_pk = cont_peak_lookup[(bid, reg["id"])]
            pulsed_rows.append(
                {
                    "baseline_id": bid,
                    "regimen_id": reg["id"],
                    "regimen_label": reg["label"],
                    "dosing_schedule_id": sched["id"],
                    "dose_interval": sched["dose_interval"],
                    "pulse_count": n_pulses,
                    "pulse_width": None if sched["dose_interval"] is None else pulse_width,
                    "total_instilled_dose": round(total_dose, 6),
                    "peak_delta_E00": round(metrics["peak_delta_E00"], 6),
                    "end_delta_E00": round(metrics["end_delta_E00"], 6),
                    "time_of_peak_delta_E00": round(metrics["time_of_peak_delta_E00"], 4),
                    "min_pigment_fraction": round(metrics["min_pigment_fraction"], 6),
                    "recovery_50pct_time_continuous": (
                        None
                        if metrics["recovery_50pct_time_continuous"] is None
                        else round(metrics["recovery_50pct_time_continuous"], 4)
                    ),
                    "recovery_50pct_time_discrete_dt5": (
                        None
                        if metrics["recovery_50pct_time_discrete_dt5"] is None
                        else round(metrics["recovery_50pct_time_discrete_dt5"], 4)
                    ),
                    "grid_quantization_delta": (
                        None
                        if metrics["grid_quantization_delta"] is None
                        else round(metrics["grid_quantization_delta"], 4)
                    ),
                    "recovery_50pct_censored": metrics["recovery_50pct_censored"],
                    "recovery_50pct_status": metrics["recovery_50pct_status"],
                    "pulsed_vs_continuous_peak_delta_E00": round(metrics["peak_delta_E00"] - cont_pk, 6),
                    "pulsed_vs_continuous_peak_ratio": round(
                        metrics["peak_delta_E00"] / cont_pk if cont_pk > 0.0 else 0.0, 6
                    ),
                    "mean_loading_effect": round(load_stats["mean_loading_effect"], 6),
                    "trough_loading_effect_last_cycle": round(
                        load_stats["trough_loading_effect_last_cycle"], 6
                    ),
                    "peak_loading_free_luminal": round(load_stats["peak_loading_free_luminal"], 6),
                    "peak_srgb_hex": metrics["peak_srgb_hex"],
                    "max_rel_err": seg_err,
                }
            )

    # --- Analysis 2: Carried-drug recycling fraction q in [0, 1] sweep ---
    q_cfg = stress_config["recycling_q_sweep"]
    q_values = [_require_finite("q_value", qv) for qv in q_cfg["q_values"]]
    if not any(abs(qv - 1.0) < 1e-12 for qv in q_values):
        raise ValueError("recycling_q_sweep.q_values must include reference value 1.0")
    recycling_rows: list[dict[str, Any]] = []
    q1_ref_lookup: dict[tuple[str, str], dict[str, Any]] = {}

    # Evaluate q=1.0 first to populate reference baselines cleanly, then preserve configured q ordering
    temp_q_results: dict[tuple[str, str, float], dict[str, Any]] = {}
    for reg in q_cfg["regimens"]:
        for qv in q_values:
            p = build_validated_ode_params(coupled_config, reg, returned_fraction_q=qv)
            traj, _, _ = integrate_piecewise_ode(
                coupled_config,
                p,
                dose_interval=None,
                solver_cfg=solver_cfg,
                invariants=invariants,
            )
            ode_solve_count += 1
            max_rel_err_global = max(max_rel_err_global, traj.max_rel_err)
            min_state_global = min(min_state_global, traj.min_state_value)
            cocleared_frac = traj.total_cocleared / max(1.0, traj.total_enter)
            for base in baselines:
                bid = base["id"]
                metrics = extract_continuous_optical_metrics(
                    traj, evaluators[bid], prop_pathway, recovery_peak_de00_floor=rec_floor
                )
                entry = {
                    "metrics": metrics,
                    "cocleared_frac": cocleared_frac,
                    "max_rel_err": traj.max_rel_err,
                }
                temp_q_results[(bid, reg["id"], qv)] = entry
                if abs(qv - 1.0) < 1e-12:
                    q1_ref_lookup[(bid, reg["id"])] = entry

    max_c0_q_drift = 0.0
    for reg in q_cfg["regimens"]:
        for base in baselines:
            bid = base["id"]
            ref_m = q1_ref_lookup[(bid, reg["id"])]["metrics"]
            for qv in q_values:
                entry = temp_q_results[(bid, reg["id"], qv)]
                m = entry["metrics"]
                d_peak = m["peak_delta_E00"] - ref_m["peak_delta_E00"]
                d_end = m["end_delta_E00"] - ref_m["end_delta_E00"]
                if float(reg["melanin_capacity"]) == 0.0:
                    max_c0_q_drift = max(max_c0_q_drift, abs(d_peak), abs(d_end))
                d_rec: float | None = None
                if (
                    m["recovery_50pct_time_continuous"] is not None
                    and ref_m["recovery_50pct_time_continuous"] is not None
                ):
                    d_rec = m["recovery_50pct_time_continuous"] - ref_m["recovery_50pct_time_continuous"]

                recycling_rows.append(
                    {
                        "baseline_id": bid,
                        "regimen_id": reg["id"],
                        "regimen_label": reg["label"],
                        "melanin_capacity": float(reg["melanin_capacity"]),
                        "is_prodrug": bool(reg["is_prodrug"]),
                        "returned_fraction_q": qv,
                        "peak_delta_E00": round(m["peak_delta_E00"], 6),
                        "end_delta_E00": round(m["end_delta_E00"], 6),
                        "time_of_peak_delta_E00": round(m["time_of_peak_delta_E00"], 4),
                        "min_pigment_fraction": round(m["min_pigment_fraction"], 6),
                        "recovery_50pct_time_continuous": (
                            None
                            if m["recovery_50pct_time_continuous"] is None
                            else round(m["recovery_50pct_time_continuous"], 4)
                        ),
                        "recovery_50pct_time_discrete_dt5": (
                            None
                            if m["recovery_50pct_time_discrete_dt5"] is None
                            else round(m["recovery_50pct_time_discrete_dt5"], 4)
                        ),
                        "grid_quantization_delta": (
                            None
                            if m["grid_quantization_delta"] is None
                            else round(m["grid_quantization_delta"], 4)
                        ),
                        "recovery_50pct_censored": m["recovery_50pct_censored"],
                        "recovery_50pct_status": m["recovery_50pct_status"],
                        "fraction_dose_cocleared_with_pigment": round(entry["cocleared_frac"], 6),
                        "delta_peak_vs_q1": round(d_peak, 6),
                        "delta_end_vs_q1": round(d_end, 6),
                        "delta_recovery_vs_q1": None if d_rec is None else round(d_rec, 4),
                        "max_rel_err": entry["max_rel_err"],
                    }
                )

    if max_c0_q_drift > c0_tol:
        raise RuntimeError(
            f"Physics invariant violated: C=0 control varied with q by {max_c0_q_drift:.3e} > {c0_tol:.3e}"
        )

    # --- Analysis 3: Decoupled eumelanin/pheomelanin & posterior IPE optical stress ---
    opt_cfg = stress_config["optical_pathway_stress"]
    prop_candidates = [pw for pw in opt_cfg["pathways"] if pw.get("kind") == "proportional"]
    if not prop_candidates:
        raise ValueError("optical_pathway_stress.pathways must include a 'proportional' baseline pathway")
    ref_prop_pw = prop_candidates[0]
    scen_by_id = {s["id"]: s for s in coupled_config["scenarios"]}
    optical_rows: list[dict[str, Any]] = []

    for sid in opt_cfg["reference_scenario_ids"]:
        scen = scen_by_id[sid]
        p = build_validated_ode_params(coupled_config, scen, returned_fraction_q=1.0)
        traj, _, _ = integrate_piecewise_ode(
            coupled_config,
            p,
            dose_interval=None,
            solver_cfg=solver_cfg,
            invariants=invariants,
        )
        ode_solve_count += 1
        max_rel_err_global = max(max_rel_err_global, traj.max_rel_err)
        min_state_global = min(min_state_global, traj.min_state_value)

        for base in baselines:
            bid = base["id"]
            ev = evaluators[bid]
            prop_metrics = extract_continuous_optical_metrics(
                traj, ev, ref_prop_pw, recovery_peak_de00_floor=rec_floor
            )
            for pw in opt_cfg["pathways"]:
                m = (
                    prop_metrics
                    if pw["id"] == ref_prop_pw["id"]
                    else extract_continuous_optical_metrics(
                        traj, ev, pw, recovery_peak_de00_floor=rec_floor
                    )
                )
                optical_rows.append(
                    {
                        "baseline_id": bid,
                        "scenario_id": sid,
                        "optical_pathway_id": pw["id"],
                        "optical_pathway_label": pw["label"],
                        "pathway_kind": pw["kind"],
                        "peak_delta_E00": round(m["peak_delta_E00"], 6),
                        "end_delta_E00": round(m["end_delta_E00"], 6),
                        "time_of_peak_delta_E00": round(m["time_of_peak_delta_E00"], 4),
                        "min_pigment_fraction": round(m["min_pigment_fraction"], 6),
                        "peak_L_star": round(m["peak_L_star"], 4),
                        "peak_a_star": round(m["peak_a_star"], 4),
                        "peak_b_star": round(m["peak_b_star"], 4),
                        "peak_chroma": round(m["peak_chroma"], 4),
                        "peak_hue_deg": round(m["peak_hue_deg"], 2),
                        "peak_srgb_hex": m["peak_srgb_hex"],
                        "delta_peak_E00_vs_proportional": round(
                            m["peak_delta_E00"] - prop_metrics["peak_delta_E00"], 6
                        ),
                        "delta_b_star_vs_proportional": round(
                            m["peak_b_star"] - prop_metrics["peak_b_star"], 4
                        ),
                        "min_M_ipe_ug_per_cm2": round(m["min_M_ipe_ug_per_cm2"], 4),
                        "peak_ipe_550nm_transmittance_proxy": round(
                            m["peak_ipe_550nm_transmittance_proxy"], 6
                        ),
                        "recovery_50pct_time_continuous": (
                            None
                            if m["recovery_50pct_time_continuous"] is None
                            else round(m["recovery_50pct_time_continuous"], 4)
                        ),
                        "recovery_50pct_censored": m["recovery_50pct_censored"],
                    }
                )

    return {
        "ode_solve_count": ode_solve_count,
        "total_instilled_dose": total_dose_ref,
        "t_end": t_end_ref,
        "max_relative_mass_residual": max_rel_err_global,
        "min_state_value": min_state_global,
        "max_c0_q_invariance_drift": max_c0_q_drift,
        "pulsed_dosing_rows": pulsed_rows,
        "recycling_q_rows": recycling_rows,
        "optical_pathway_rows": optical_rows,
    }


def write_csv(path: Path, rows: list[dict[str, Any]], fieldnames: list[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            clean = {k: ("" if row.get(k) is None else row.get(k)) for k in fieldnames}
            writer.writerow(clean)


def make_plot(eval_result: dict[str, Any], out_svg: Path) -> None:
    """Render deterministic 3-panel SVG overview (Pulsed Dosing, q-Recycling, Optical Pathways)."""
    import matplotlib

    matplotlib.use("Agg")
    matplotlib.rcParams["svg.hashsalt"] = SVG_HASHSALT
    matplotlib.rcParams["font.family"] = "DejaVu Sans"
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(15.6, 4.9), dpi=120)
    fig.patch.set_facecolor("#ffffff")

    def _pick_baseline(rows: list[dict[str, Any]]) -> str | None:
        if not rows:
            return None
        b_ids = [r["baseline_id"] for r in rows]
        return "dark_brown" if "dark_brown" in b_ids else b_ids[0]

    fallback_palette = ["#00738c", "#d97706", "#7c3aed", "#b91c1c", "#0f766e", "#4338ca", "#be123c"]
    fallback_markers = ["o", "s", "^", "D", "v", "P", "X"]
    total_dose_lbl = f"{eval_result.get('total_instilled_dose', 6000):.0f}"
    t_end_lbl = f"{eval_result.get('t_end', 460):.0f}"

    # Panel A: Pulsed topical eyedrop interval vs Peak ΔE00
    ax = axes[0]
    p_base = _pick_baseline(eval_result["pulsed_dosing_rows"])
    p_rows = [r for r in eval_result["pulsed_dosing_rows"] if r["baseline_id"] == p_base]
    reg_style_map = {
        "diacetate_plus_disposal": ("Prodrug diacetate (C=0)", "#00738c", "o"),
        "direct_parent_no_depot_plus_disposal": ("Direct parent (C=0)", "#d97706", "s"),
        "dipivalate_slow_unmask_plus_disposal": ("Slow dipivalate (C=0)", "#7c3aed", "^"),
        "cationic_depot_C10_plus_disposal": ("Moderate depot (C=10)", "#b91c1c", "D"),
    }
    sched_labels = {
        "continuous": "Cont.",
        "pulsed_dt_1": "dt=1",
        "pulsed_dt_2": "dt=2",
        "pulsed_dt_4": "dt=4",
        "pulsed_dt_6": "dt=6",
    }
    present_scheds: list[str] = []
    ordered_p_regs: list[str] = []
    for r in p_rows:
        if r["dosing_schedule_id"] not in present_scheds:
            present_scheds.append(r["dosing_schedule_id"])
        if r["regimen_id"] not in ordered_p_regs:
            ordered_p_regs.append(r["regimen_id"])
    x_labels = [sched_labels.get(s, s) for s in present_scheds]
    x_pos = list(range(len(present_scheds)))
    p_plotted = 0
    for idx, rid in enumerate(ordered_p_regs):
        lbl, col, mk = reg_style_map.get(
            rid,
            (rid, fallback_palette[idx % len(fallback_palette)], fallback_markers[idx % len(fallback_markers)]),
        )
        by_s = {r["dosing_schedule_id"]: r["peak_delta_E00"] for r in p_rows if r["regimen_id"] == rid}
        xs = [i for i, s in enumerate(present_scheds) if s in by_s]
        ys = [by_s[present_scheds[i]] for i in xs]
        if xs:
            ax.plot(xs, ys, marker=mk, color=col, linewidth=2.0, markersize=5.5, label=lbl)
            p_plotted += 1
    ax.axhline(5.0, color="#16a34a", linestyle="--", linewidth=1.1, alpha=0.75)
    if x_pos:
        ax.text(
            x_pos[-1],
            5.25,
            "Clear shift (ΔE00 = 5)",
            fontsize=7.0,
            color="#15803d",
            ha="right",
            va="bottom",
        )
    ax.set_xticks(x_pos)
    ax.set_xticklabels(x_labels, fontsize=8.5)
    base_title = (p_base or "baseline").replace("_", " ")
    ax.set_ylabel(f"Peak ΔE00 ({base_title} baseline)", fontsize=9)
    ax.set_title(
        f"A. Pulsed Eyedrops vs Continuous\n(Conserved Total Dose = {total_dose_lbl})",
        fontsize=9.8,
        fontweight="bold",
    )
    ax.grid(True, linestyle=":", alpha=0.45)
    if p_plotted > 0:
        ax.legend(fontsize=7.3, loc="center left", bbox_to_anchor=(0.01, 0.25), framealpha=0.9)

    # Panel B: Carried-drug recycling q vs End ΔE00 (washout retention)
    ax = axes[1]
    q_base = _pick_baseline(eval_result["recycling_q_rows"])
    q_rows = [r for r in eval_result["recycling_q_rows"] if r["baseline_id"] == q_base]
    q_style_map = {
        "diacetate_plus_disposal_c0_control": ("Diacetate C=0 (invariance ctrl)", "#00738c", "o"),
        "cationic_depot_C10_plus_disposal": ("Cationic depot C=10", "#d97706", "s"),
        "prodrug_moderate_depot_C20_plus_disposal": ("Prodrug depot C=20", "#7c3aed", "^"),
        "cationic_depot_C100_plus_disposal": ("Cationic depot C=100", "#b91c1c", "D"),
    }
    ordered_q_regs: list[str] = []
    for r in q_rows:
        if r["regimen_id"] not in ordered_q_regs:
            ordered_q_regs.append(r["regimen_id"])
    q_plotted = 0
    for idx, rid in enumerate(ordered_q_regs):
        lbl, col, mk = q_style_map.get(
            rid,
            (rid, fallback_palette[idx % len(fallback_palette)], fallback_markers[idx % len(fallback_markers)]),
        )
        sub = sorted([r for r in q_rows if r["regimen_id"] == rid], key=lambda r: r["returned_fraction_q"])
        xs = [r["returned_fraction_q"] for r in sub]
        ys = [r["end_delta_E00"] for r in sub]
        if xs:
            ax.plot(xs, ys, marker=mk, color=col, linewidth=2.0, markersize=5.5, label=lbl)
            q_plotted += 1
    ax.set_xlabel("Carried-drug recycling fraction q (0=co-clear, 1=recycle)", fontsize=8.5)
    ax.set_ylabel(f"End-of-Window Residual ΔE00 (t={t_end_lbl})", fontsize=9)
    ax.set_title("B. Melanin-Bound Drug Co-Clearance\nEffect on Post-Withdrawal Retention", fontsize=9.8, fontweight="bold")
    ax.grid(True, linestyle=":", alpha=0.45)
    if q_plotted > 0:
        ax.legend(fontsize=7.3, loc="upper left", framealpha=0.9)

    # Panel C: Optical pathway stress (peak L* vs peak b*)
    ax = axes[2]
    o_base = _pick_baseline(eval_result["optical_pathway_rows"])
    o_base_rows = [r for r in eval_result["optical_pathway_rows"] if r["baseline_id"] == o_base]
    scen_ids = [r["scenario_id"] for r in o_base_rows]
    o_scen = "diacetate_plus_disposal" if "diacetate_plus_disposal" in scen_ids else (scen_ids[0] if scen_ids else None)
    o_rows = [r for r in o_base_rows if r["scenario_id"] == o_scen]
    label_offsets = {
        "proportional_fixed_ipe": ("Proportional\n(fixed IPE)", (0.35, 1.35), "left"),
        "eumelanin_selective_pheo_spared": ("Pheo spared", (0.35, -1.75), "left"),
        "mc1r_switch_pheo_enriched_15pct": ("MC1R switch\n(+15% pheo)", (-0.35, -1.55), "right"),
        "ipe_leakage_25pct": ("IPE -25%", (-0.45, 0.95), "right"),
        "ipe_leakage_50pct": ("IPE -50%", (-0.45, 0.95), "right"),
        "ipe_leakage_75pct": ("IPE -75%", (-0.45, -1.45), "right"),
    }
    b_vals = [r["peak_b_star"] for r in o_rows]
    l_vals = [r["peak_L_star"] for r in o_rows]
    for r in o_rows:
        bx = r["peak_b_star"]
        ly = r["peak_L_star"]
        ax.scatter(
            [bx],
            [ly],
            s=135,
            color=r["peak_srgb_hex"],
            edgecolors="#0f172a",
            linewidths=1.3,
            zorder=4,
        )
        lbl, (dx, dy), ha = label_offsets.get(
            r["optical_pathway_id"], (r["optical_pathway_id"], (0.3, 0.4), "left")
        )
        ax.annotate(
            lbl,
            (bx, ly),
            xytext=(bx + dx, ly + dy),
            fontsize=7.4,
            ha=ha,
            va="center",
            arrowprops={"arrowstyle": "-", "color": "#94a3b8", "lw": 0.8},
        )
    if b_vals and l_vals:
        ax.set_xlim(min(b_vals) - 1.5, max(b_vals) + 2.5)
        ax.set_ylim(min(l_vals) - 3.0, max(l_vals) + 3.0)
    ax.set_xlabel("Peak CIELAB b* (higher = warmer/amber)", fontsize=8.5)
    ax.set_ylabel("Peak CIELAB L* (Lightness)", fontsize=9)
    o_base_title = (o_base or "baseline").replace("_", " ").title()
    o_scen_title = "Diacetate + Disposal" if o_scen == "diacetate_plus_disposal" else (o_scen or "scenario")
    ax.set_title(
        f"C. Optical Pathway & IPE Leakage Stress\n({o_base_title}, {o_scen_title})",
        fontsize=9.8,
        fontweight="bold",
    )
    ax.grid(True, linestyle=":", alpha=0.45)

    fig.suptitle(
        "Wave 6 Structural-Model & Regimen Stress Tests (Hypothetical Normalized Units; NOT Clinical Guidance)",
        fontsize=11,
        fontweight="bold",
        y=0.99,
    )
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.94])
    fig.savefig(out_svg, format="svg", metadata={"Date": None})
    plt.close(fig)


def render_report(
    stress_config: dict[str, Any],
    eval_result: dict[str, Any],
) -> str:
    """Render concise, auditable Markdown summary report."""
    total_dose_lbl = f"{eval_result.get('total_instilled_dose', 6000):.0f}"
    p_base = (
        "dark_brown"
        if any(r["baseline_id"] == "dark_brown" for r in eval_result["pulsed_dosing_rows"])
        else (eval_result["pulsed_dosing_rows"][0]["baseline_id"] if eval_result["pulsed_dosing_rows"] else "dark_brown")
    )
    q_base = (
        "dark_brown"
        if any(r["baseline_id"] == "dark_brown" for r in eval_result["recycling_q_rows"])
        else (eval_result["recycling_q_rows"][0]["baseline_id"] if eval_result["recycling_q_rows"] else "dark_brown")
    )
    o_base = (
        "dark_brown"
        if any(r["baseline_id"] == "dark_brown" for r in eval_result["optical_pathway_rows"])
        else (eval_result["optical_pathway_rows"][0]["baseline_id"] if eval_result["optical_pathway_rows"] else "dark_brown")
    )
    o_scens = [r["scenario_id"] for r in eval_result["optical_pathway_rows"] if r["baseline_id"] == o_base]
    o_scen = "diacetate_plus_disposal" if "diacetate_plus_disposal" in o_scens else (o_scens[0] if o_scens else "diacetate_plus_disposal")

    lines = [
        "# Wave 6 Structural-Model, Pulsed Topical Dosing, Recycling (`q`) & Optical Pathway Stress Report (2026-12-07)",
        "",
        "*Personal hobby and learning computational research project; AI-assisted structural stress analysis built on top of `analysis/simulate_coupled_pk_optics.py` and the untouched pinned Sarna & Swartz (1988) `OpticsV1Model` (`optics-v1-measured-melanin-run-2026-11-09`). External software credited: NumPy, SciPy, Matplotlib. **Hypothetical uncalibrated normalized units — NOT clinical dosing guidance, eye-color prediction, or safety validation.***",
        "",
        "## Numerical Accounting & Fail-Closed Invariants",
        "",
        f"- **Piecewise Radau ODE integrations executed:** `{eval_result['ode_solve_count']}` (exact piecewise-constant loading pulses + withdrawal horizon).",
        f"- **Drug-mass conservation & non-negativity:** Maximum relative mass residual across all solves = `{eval_result['max_relative_mass_residual']:.2e}` (`< 1e-8` guard); minimum ODE state = `{eval_result['min_state_value']:.2e}` (`>= -1e-8` guard).",
        f"- **Exact `C = 0` recycling invariance:** Maximum `|ΔE00|` drift across `q in [0.0, 1.0]` when `melanin_capacity = 0` = `{eval_result['max_c0_q_invariance_drift']:.2e}` (`< 1e-10` physics sanity guard).",
        "- **Continuous vs. `dt = 5.0` recovery quantization:** All 50% optical recovery times are solved continuously via `scipy.optimize.brentq` on the dense `Radau` interpolant (`sol.sol(t)`) alongside the Wave 3 `dt = 5.0` discrete withdrawal grid so quantization error (`discrete - continuous`) is reported explicitly without coercing censored windows.",
        "",
        f"## 1. Pulsed Topical Eyedrop Dosing vs. Continuous Infusion (`{p_base}`, Conserved Total Dose = {total_dose_lbl})",
        "",
        "| Regimen | Schedule | Drops | Peak ΔE00 | vs Continuous | Ratio | End ΔE00 | Mean Effect | Last-Cycle Trough | Continuous 50% Rec | `dt=5` Quant Δ |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]

    for r in eval_result["pulsed_dosing_rows"]:
        if r["baseline_id"] != p_base:
            continue
        rec_s = "censored" if r["recovery_50pct_time_continuous"] is None else f"{r['recovery_50pct_time_continuous']:.2f}"
        q_s = "n/a" if r["grid_quantization_delta"] is None else f"{r['grid_quantization_delta']:+.2f}"
        lines.append(
            f"| `{r['regimen_id']}` | `{r['dosing_schedule_id']}` | {r['pulse_count']} | "
            f"**{r['peak_delta_E00']:.2f}** | {r['pulsed_vs_continuous_peak_delta_E00']:+.2f} | "
            f"{r['pulsed_vs_continuous_peak_ratio']:.3f} | {r['end_delta_E00']:.2f} | "
            f"{r['mean_loading_effect']:.3f} | {r['trough_loading_effect_last_cycle']:.3f} | {rec_s} | {q_s} |"
        )

    lines.extend(
        [
            "",
            f"## 2. Carried-Drug Recycling Fraction `q` Sweep (`{q_base}`)",
            "",
            "| Regimen | Capacity `C` | `q` | Peak ΔE00 | End ΔE00 | `ΔEnd` vs `q=1` | Time of Peak | Continuous 50% Rec | `dt=5` Quant Δ | Co-Cleared Dose Frac |",
            "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
        ]
    )

    for r in eval_result["recycling_q_rows"]:
        if r["baseline_id"] != q_base:
            continue
        rec_s = "censored" if r["recovery_50pct_time_continuous"] is None else f"{r['recovery_50pct_time_continuous']:.2f}"
        q_s = "n/a" if r["grid_quantization_delta"] is None else f"{r['grid_quantization_delta']:+.2f}"
        lines.append(
            f"| `{r['regimen_id']}` | {r['melanin_capacity']:.0f} | {r['returned_fraction_q']:.2f} | "
            f"{r['peak_delta_E00']:.2f} | **{r['end_delta_E00']:.2f}** | {r['delta_end_vs_q1']:+.2f} | "
            f"{r['time_of_peak_delta_E00']:.2f} | {rec_s} | {q_s} | {r['fraction_dose_cocleared_with_pigment']:.4f} |"
        )

    lines.extend(
        [
            "",
            f"## 3. Decoupled Eumelanin/Pheomelanin & Posterior IPE Co-Depletion Stress (`{o_base}`, `{o_scen}`)",
            "",
            "| Optical Pathway | Peak ΔE00 | vs Proportional | Peak `L*` | Peak `a*` | Peak `b*` | `Δb*` vs Prop | Peak sRGB | Min `M_ipe` (μg/cm²) | 550 nm IPE Transm. Proxy |",
            "| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: |",
        ]
    )

    for r in eval_result["optical_pathway_rows"]:
        if r["baseline_id"] != o_base or r["scenario_id"] != o_scen:
            continue
        lines.append(
            f"| `{r['optical_pathway_id']}` | **{r['peak_delta_E00']:.2f}** | {r['delta_peak_E00_vs_proportional']:+.2f} | "
            f"{r['peak_L_star']:.2f} | {r['peak_a_star']:+.2f} | {r['peak_b_star']:+.2f} | "
            f"{r['delta_b_star_vs_proportional']:+.2f} | `{r['peak_srgb_hex']}` | "
            f"{r['min_M_ipe_ug_per_cm2']:.3f} | {r['peak_ipe_550nm_transmittance_proxy']:.5f} |"
        )

    lines.extend(
        [
            "",
            "![Wave 6 Structural-Model and Regimen Stress Overview](structural_regimen_stress_overview.svg)",
            "",
            "## Interpretation Boundaries",
            "",
            f"- {stress_config['caveat']}",
            "- Single-pass `550 nm` IPE transmittance proxy (`exp(-eps_eu(550) * M_ipe_min)`) is a purely optical model readout illustrating why posterior `Iris_PPE` sparing matters; it does not establish clinical photophobia or retinal irradiance safety thresholds.",
        ]
    )
    return "\n".join(lines) + "\n"


def run_structural_stress_pipeline(
    assumptions_path: Path,
    out_dir: Path,
    *,
    overwrite: bool = False,
) -> dict[str, Any]:
    if out_dir.exists() and not overwrite:
        raise FileExistsError(
            f"Output directory already exists: {out_dir} (pass --overwrite to replace)"
        )

    stress_config = _load_strict_json(assumptions_path)
    coupled_script_path = (ANALYSIS_DIR / stress_config["coupled_pk_optics_script_relpath"]).resolve()
    coupled_assump_path = (ANALYSIS_DIR / stress_config["coupled_pk_optics_assumptions_relpath"]).resolve()
    coupled_config = _load_strict_json(coupled_assump_path)
    optics_model, _, optics_script_path, optics_assump_path = coupled.load_optics_model(coupled_config)

    eval_result = run_structural_stress_suite(stress_config, coupled_config, optics_model)
    out_dir.mkdir(parents=True, exist_ok=True)

    pulsed_fields = [
        "baseline_id",
        "regimen_id",
        "regimen_label",
        "dosing_schedule_id",
        "dose_interval",
        "pulse_count",
        "pulse_width",
        "total_instilled_dose",
        "peak_delta_E00",
        "end_delta_E00",
        "time_of_peak_delta_E00",
        "min_pigment_fraction",
        "recovery_50pct_time_continuous",
        "recovery_50pct_time_discrete_dt5",
        "grid_quantization_delta",
        "recovery_50pct_censored",
        "recovery_50pct_status",
        "pulsed_vs_continuous_peak_delta_E00",
        "pulsed_vs_continuous_peak_ratio",
        "mean_loading_effect",
        "trough_loading_effect_last_cycle",
        "peak_loading_free_luminal",
        "peak_srgb_hex",
        "max_rel_err",
    ]
    write_csv(out_dir / "pulsed_dosing_sweep.csv", eval_result["pulsed_dosing_rows"], pulsed_fields)

    recycling_fields = [
        "baseline_id",
        "regimen_id",
        "regimen_label",
        "melanin_capacity",
        "is_prodrug",
        "returned_fraction_q",
        "peak_delta_E00",
        "end_delta_E00",
        "time_of_peak_delta_E00",
        "min_pigment_fraction",
        "recovery_50pct_time_continuous",
        "recovery_50pct_time_discrete_dt5",
        "grid_quantization_delta",
        "recovery_50pct_censored",
        "recovery_50pct_status",
        "fraction_dose_cocleared_with_pigment",
        "delta_peak_vs_q1",
        "delta_end_vs_q1",
        "delta_recovery_vs_q1",
        "max_rel_err",
    ]
    write_csv(out_dir / "recycling_q_sweep.csv", eval_result["recycling_q_rows"], recycling_fields)

    optical_fields = [
        "baseline_id",
        "scenario_id",
        "optical_pathway_id",
        "optical_pathway_label",
        "pathway_kind",
        "peak_delta_E00",
        "end_delta_E00",
        "time_of_peak_delta_E00",
        "min_pigment_fraction",
        "peak_L_star",
        "peak_a_star",
        "peak_b_star",
        "peak_chroma",
        "peak_hue_deg",
        "peak_srgb_hex",
        "delta_peak_E00_vs_proportional",
        "delta_b_star_vs_proportional",
        "min_M_ipe_ug_per_cm2",
        "peak_ipe_550nm_transmittance_proxy",
        "recovery_50pct_time_continuous",
        "recovery_50pct_censored",
    ]
    write_csv(out_dir / "optical_pathway_stress.csv", eval_result["optical_pathway_rows"], optical_fields)

    make_plot(eval_result, out_dir / "structural_regimen_stress_overview.svg")
    report_text = render_report(stress_config, eval_result)
    (out_dir / "STRUCTURAL_STRESS_REPORT.md").write_text(report_text, encoding="utf-8")

    summary_payload = {
        "schema": "reversible-iris-color-change/structural-regimen-stress/1",
        "generated_date": stress_config["generated_date"],
        "status": stress_config["status"],
        "caveat": stress_config["caveat"],
        "ode_solve_count": eval_result["ode_solve_count"],
        "pulsed_dosing_row_count": len(eval_result["pulsed_dosing_rows"]),
        "recycling_q_row_count": len(eval_result["recycling_q_rows"]),
        "optical_pathway_row_count": len(eval_result["optical_pathway_rows"]),
        "max_relative_mass_residual": eval_result["max_relative_mass_residual"],
        "min_state_value": eval_result["min_state_value"],
        "max_c0_q_invariance_drift": eval_result["max_c0_q_invariance_drift"],
        "pulsed_dosing_sweep": eval_result["pulsed_dosing_rows"],
        "recycling_q_sweep": eval_result["recycling_q_rows"],
        "optical_pathway_stress": eval_result["optical_pathway_rows"],
    }
    (out_dir / "summary.json").write_text(
        json.dumps(summary_payload, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )

    output_names = [
        "STRUCTURAL_STRESS_REPORT.md",
        "optical_pathway_stress.csv",
        "pulsed_dosing_sweep.csv",
        "recycling_q_sweep.csv",
        "structural_regimen_stress_overview.svg",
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
        "schema": "reversible-iris-color-change/structural-regimen-stress-receipt/1",
        "script": "analysis/simulate_structural_regimen_stress.py",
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
    return {"summary": summary_payload, "receipt": receipt}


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
        res = run_structural_stress_pipeline(args.assumptions, args.out, overwrite=args.overwrite)
    except FileExistsError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2

    s = res["summary"]
    print(
        f"Wrote Wave 6 structural/regimen stress run to {args.out} "
        f"(ode_solves={s['ode_solve_count']}, pulsed={s['pulsed_dosing_row_count']}, "
        f"recycling={s['recycling_q_row_count']}, optical={s['optical_pathway_row_count']}, "
        f"max_rel_err={s['max_relative_mass_residual']:.2e})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
