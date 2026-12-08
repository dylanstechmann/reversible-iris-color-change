"""Unit and verification tests for Wave 6 structural-assumption & regimen stress module."""
from __future__ import annotations

import csv
import json
import math
import sys
import tempfile
import unittest
from pathlib import Path

ANALYSIS_DIR = Path(__file__).resolve().parent
REPO_ROOT = ANALYSIS_DIR.parent
if str(ANALYSIS_DIR) not in sys.path:
    sys.path.insert(0, str(ANALYSIS_DIR))

import simulate_coupled_pk_optics as coupled
import simulate_structural_regimen_stress as mod
import verify_wave_receipts as verifier


class StructuralRegimenStressTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.assump_path = ANALYSIS_DIR / "structural_regimen_stress_assumptions.json"
        cls.stress_config = json.loads(cls.assump_path.read_text(encoding="utf-8"))
        cls.coupled_config = json.loads(
            (ANALYSIS_DIR / "coupled_pk_optics_assumptions.json").read_text(encoding="utf-8")
        )
        cls.optics_model, _, _, _ = coupled.load_optics_model(cls.coupled_config)

    def test_parameter_and_dosing_validators_fail_closed(self) -> None:
        base_scen = dict(self.stress_config["pulsed_dosing"]["regimens"][0])

        # Invalid f_perm
        for bad_f in (0.0, -0.05, 1.0, 1.2, float("nan"), float("inf"), True):
            s = dict(base_scen, corneal_uptake_fraction=bad_f)
            with self.assertRaises(ValueError):
                mod.build_validated_ode_params(self.coupled_config, s)

        # Invalid q
        for bad_q in (-0.01, 1.01, float("nan"), float("inf")):
            with self.assertRaises(ValueError):
                mod.build_validated_ode_params(self.coupled_config, base_scen, returned_fraction_q=bad_q)

        # Invalid hydrolysis ratio for prodrug
        for bad_r in (0.0, -2.0, float("nan")):
            s = dict(base_scen, hydrolysis_to_aqueous_ratio=bad_r)
            with self.assertRaises(ValueError):
                mod.build_validated_ode_params(self.coupled_config, s)

        # Invalid capacity & persistent fraction
        with self.assertRaises(ValueError):
            mod.build_validated_ode_params(self.coupled_config, dict(base_scen, melanin_capacity=-1.0))
        with self.assertRaises(ValueError):
            mod.build_validated_ode_params(self.coupled_config, dict(base_scen, persistent_fraction=1.0))

        # Invalid pulsed dosing schedules
        with self.assertRaises(ValueError):
            mod.build_dosing_segments(60.0, 100.0, dose_interval=7.0, pulse_width=0.05)
        with self.assertRaises(ValueError):
            mod.build_dosing_segments(60.0, 100.0, dose_interval=2.0, pulse_width=2.0)
        with self.assertRaises(ValueError):
            mod.build_dosing_segments(60.0, 100.0, dose_interval=2.0, pulse_width=0.0)

        # Valid schedule conserves exact dose
        segs, n_pulses, tot = mod.build_dosing_segments(60.0, 100.0, dose_interval=4.0, pulse_width=0.05)
        self.assertEqual(n_pulses, 15)
        self.assertEqual(len(segs), 30)
        self.assertAlmostEqual(tot, 6000.0, places=9)
        realized = sum((t1 - t0) * rate for t0, t1, rate in segs)
        self.assertAlmostEqual(realized, 6000.0, places=9)

    def test_pathway_optics_evaluator_matches_pinned_optics_v1_exact(self) -> None:
        pathways = self.stress_config["optical_pathway_stress"]["pathways"]
        for base in self.coupled_config["baselines"]:
            ev = mod.PathwayOpticsEvaluator(self.optics_model, base)
            base_ref = self.optics_model.compute(base["M_eu0"], base["M_ph0"], M_ipe=base["M_ipe"])
            for pw in pathways:
                for pf in (0.15, 0.5, 0.85, 1.0):
                    m_eu, m_ph, m_ipe = mod.compute_pathway_masses(base, pf, pw)
                    got = ev.eval_single(m_eu, m_ph, m_ipe)
                    ref = self.optics_model.compute(m_eu, m_ph, M_ipe=m_ipe)
                    ref_de = coupled.ciede2000(base_ref, ref)
                    self.assertAlmostEqual(got["L_star"], ref["L_star"], places=11)
                    self.assertAlmostEqual(got["a_star"], ref["a_star"], places=11)
                    self.assertAlmostEqual(got["b_star"], ref["b_star"], places=11)
                    self.assertAlmostEqual(got["delta_E00"], ref_de, places=11)
                    self.assertAlmostEqual(ev.eval_de00_only(m_eu, m_ph, m_ipe), ref_de, places=11)

        # Invalid pathway parameters fail closed
        with self.assertRaises(ValueError):
            mod.compute_pathway_masses(
                self.coupled_config["baselines"][0],
                0.5,
                {"kind": "ipe_leakage", "ipe_depletion_coupling": 1.5},
            )
        with self.assertRaises(ValueError):
            mod.compute_pathway_masses(
                self.coupled_config["baselines"][0],
                0.5,
                {"kind": "unknown_pathway"},
            )

    def test_continuous_q1_matches_wave3_coupled_ode_and_brentq_accuracy(self) -> None:
        scen = self.coupled_config["scenarios"][1]  # diacetate_plus_disposal
        p_w3 = coupled.build_ode_params(self.coupled_config, scen)
        sol_load, sol_wd, err_w3 = coupled.integrate_coupled_ode(self.coupled_config, p_w3)
        self.assertLess(err_w3, 1e-12)

        p_w6 = mod.build_validated_ode_params(self.coupled_config, scen, returned_fraction_q=1.0)
        traj, n_pulses, total_dose = mod.integrate_piecewise_ode(
            self.coupled_config,
            p_w6,
            dose_interval=None,
            solver_cfg=self.stress_config["solver"],
            invariants=self.stress_config["invariants"],
        )
        self.assertEqual(n_pulses, 0)
        self.assertAlmostEqual(total_dose, 6000.0, places=9)
        self.assertLess(traj.max_rel_err, 1e-12)
        self.assertAlmostEqual(traj.total_cocleared, 0.0, places=12)

        # Exact state parity against Wave 3 Radau solution
        for t in (0.0, 20.0, 60.0):
            y_w3 = sol_load.sol(t)
            y_w6 = traj.eval_state(t)[:9]
            for idx in range(9):
                self.assertAlmostEqual(float(y_w6[idx]), float(y_w3[idx]), places=6)
        for t in (65.0, 150.0, 460.0):
            y_w3 = sol_wd.sol(t - float(self.coupled_config["loading_duration"]))
            y_w6 = traj.eval_state(t)[:9]
            for idx in range(9):
                self.assertAlmostEqual(float(y_w6[idx]), float(y_w3[idx]), places=6)

        # Verify continuous brentq 50% recovery hits exact half-peak ΔE00
        base = self.coupled_config["baselines"][0]
        ev = mod.PathwayOpticsEvaluator(self.optics_model, base)
        pw = self.stress_config["optical_pathway_stress"]["pathways"][0]
        metrics = mod.extract_continuous_optical_metrics(traj, ev, pw)
        self.assertFalse(metrics["recovery_50pct_censored"])
        rec_t = metrics["recovery_50pct_time_continuous"]
        self.assertIsNotNone(rec_t)
        pf_at_rec = traj.eval_pigment_fraction(traj.t_load + float(rec_t))
        de_at_rec = ev.eval_de00_only(*mod.compute_pathway_masses(base, pf_at_rec, pw))
        self.assertAlmostEqual(de_at_rec, 0.5 * metrics["peak_delta_E00"], places=4)

    def test_c0_q_invariance_and_c100_coclearance_bifurcation(self) -> None:
        base = self.coupled_config["baselines"][0]
        ev = mod.PathwayOpticsEvaluator(self.optics_model, base)
        pw = self.stress_config["optical_pathway_stress"]["pathways"][0]

        # C = 0 invariance across q = 0.0 vs q = 1.0
        reg_c0 = self.stress_config["recycling_q_sweep"]["regimens"][0]
        p0 = mod.build_validated_ode_params(self.coupled_config, reg_c0, returned_fraction_q=0.0)
        p1 = mod.build_validated_ode_params(self.coupled_config, reg_c0, returned_fraction_q=1.0)
        t0, _, _ = mod.integrate_piecewise_ode(self.coupled_config, p0)
        t1, _, _ = mod.integrate_piecewise_ode(self.coupled_config, p1)
        m0 = mod.extract_continuous_optical_metrics(t0, ev, pw)
        m1 = mod.extract_continuous_optical_metrics(t1, ev, pw)
        self.assertAlmostEqual(m0["peak_delta_E00"], m1["peak_delta_E00"], places=11)
        self.assertAlmostEqual(m0["end_delta_E00"], m1["end_delta_E00"], places=11)
        self.assertAlmostEqual(t0.total_cocleared, 0.0, places=12)

        # C = 100 bifurcation: q = 0 co-clears bound drug, sharply reducing residual retention and peak shift
        reg_c100 = self.stress_config["recycling_q_sweep"]["regimens"][3]
        pc0 = mod.build_validated_ode_params(self.coupled_config, reg_c100, returned_fraction_q=0.0)
        pc1 = mod.build_validated_ode_params(self.coupled_config, reg_c100, returned_fraction_q=1.0)
        tc0, _, _ = mod.integrate_piecewise_ode(self.coupled_config, pc0)
        tc1, _, _ = mod.integrate_piecewise_ode(self.coupled_config, pc1)
        mc0 = mod.extract_continuous_optical_metrics(tc0, ev, pw)
        mc1 = mod.extract_continuous_optical_metrics(tc1, ev, pw)
        self.assertGreater(tc0.total_cocleared, 0.0)
        self.assertAlmostEqual(tc1.total_cocleared, 0.0, places=12)
        self.assertLess(mc0["peak_delta_E00"], mc1["peak_delta_E00"])
        self.assertLess(mc0["end_delta_E00"], mc1["end_delta_E00"])
        self.assertFalse(mc0["recovery_50pct_censored"])
        self.assertTrue(mc1["recovery_50pct_censored"])
        self.assertIsNone(mc1["recovery_50pct_time_continuous"])
        self.assertEqual(mc1["recovery_50pct_status"], "censored_exceeds_horizon")

    def test_pulsed_dosing_conserves_mass_and_shows_trough_drop_vs_depot_buffering(self) -> None:
        base = self.coupled_config["baselines"][0]
        ev = mod.PathwayOpticsEvaluator(self.optics_model, base)
        pw = self.stress_config["optical_pathway_stress"]["pathways"][0]

        reg_c0 = self.stress_config["pulsed_dosing"]["regimens"][0]
        reg_c10 = self.stress_config["pulsed_dosing"]["regimens"][3]
        p_c0 = mod.build_validated_ode_params(self.coupled_config, reg_c0)
        p_c10 = mod.build_validated_ode_params(self.coupled_config, reg_c10)

        t_c0_cont, _, _ = mod.integrate_piecewise_ode(self.coupled_config, p_c0, dose_interval=None)
        t_c0_dt6, n6, tot6 = mod.integrate_piecewise_ode(
            self.coupled_config, p_c0, dose_interval=6.0, pulse_width=0.05
        )
        t_c10_cont, _, _ = mod.integrate_piecewise_ode(self.coupled_config, p_c10, dose_interval=None)
        t_c10_dt6, _, _ = mod.integrate_piecewise_ode(
            self.coupled_config, p_c10, dose_interval=6.0, pulse_width=0.05
        )

        self.assertEqual(n6, 10)
        self.assertAlmostEqual(tot6, 6000.0, places=9)
        self.assertLess(t_c0_dt6.max_rel_err, 1e-10)
        self.assertLess(t_c10_dt6.max_rel_err, 1e-10)

        m_c0_cont = mod.extract_continuous_optical_metrics(t_c0_cont, ev, pw)
        m_c0_dt6 = mod.extract_continuous_optical_metrics(t_c0_dt6, ev, pw)
        m_c10_cont = mod.extract_continuous_optical_metrics(t_c10_cont, ev, pw)
        m_c10_dt6 = mod.extract_continuous_optical_metrics(t_c10_dt6, ev, pw)

        # Jensen saturation loss: pulsed dt=6 lowers Peak ΔE00 vs continuous
        self.assertLess(m_c0_dt6["peak_delta_E00"], m_c0_cont["peak_delta_E00"])
        # Moderate melanin depot C=10 buffers pulsed peak loss better than C=0
        c0_ratio = m_c0_dt6["peak_delta_E00"] / m_c0_cont["peak_delta_E00"]
        c10_ratio = m_c10_dt6["peak_delta_E00"] / m_c10_cont["peak_delta_E00"]
        self.assertGreater(c10_ratio, c0_ratio)

        # Last-cycle trough drops under pulsed dosing and captures post-instillation lag trough
        s_cont = mod.compute_loading_effect_stats(t_c0_cont, None)
        s_dt6 = mod.compute_loading_effect_stats(t_c0_dt6, 6.0)
        self.assertLess(s_dt6["trough_loading_effect_last_cycle"], s_cont["trough_loading_effect_last_cycle"])
        # Post-instillation transport/hydrolysis lag dips below t=54.0 value (~0.671) to ~0.6666
        eff_at_cycle_start = t_c0_dt6.eval_luminal_and_effect(54.0)[1]
        self.assertLess(s_dt6["trough_loading_effect_last_cycle"], eff_at_cycle_start - 3e-3)
        self.assertAlmostEqual(s_dt6["trough_loading_effect_last_cycle"], 0.666621, places=4)

    def test_censored_below_floor_reordered_schedules_and_custom_plot_robustness(self) -> None:
        # 1. persistent_fraction=0.99 hits censored_below_floor cleanly without crashing
        scen_p99 = dict(self.coupled_config["scenarios"][1], persistent_fraction=0.99)
        p99 = mod.build_validated_ode_params(self.coupled_config, scen_p99, returned_fraction_q=1.0)
        traj99, _, _ = mod.integrate_piecewise_ode(self.coupled_config, p99)
        ev_db = mod.PathwayOpticsEvaluator(self.optics_model, self.coupled_config["baselines"][0])
        pw0 = self.stress_config["optical_pathway_stress"]["pathways"][0]
        m99 = mod.extract_continuous_optical_metrics(traj99, ev_db, pw0)
        self.assertTrue(m99["recovery_50pct_censored"])
        self.assertEqual(m99["recovery_50pct_status"], "censored_below_floor")
        self.assertIsNone(m99["recovery_50pct_time_continuous"])
        self.assertIsNone(m99["grid_quantization_delta"])

        # 2. Reordered schedules (continuous last) + custom baseline/regimen IDs + non-default scenario
        small_coupled = json.loads(json.dumps(self.coupled_config))
        small_coupled["loading_duration"] = 12.0
        small_coupled["withdrawal_horizon"] = 40.0
        small_coupled["baselines"] = [dict(self.coupled_config["baselines"][1])]  # hazel_light_brown only

        small_stress = json.loads(json.dumps(self.stress_config))
        small_stress["pulsed_dosing"]["schedules"] = [
            self.stress_config["pulsed_dosing"]["schedules"][4],  # pulsed_dt_6 FIRST
            self.stress_config["pulsed_dosing"]["schedules"][0],  # continuous SECOND
        ]
        small_stress["pulsed_dosing"]["regimens"] = [
            dict(self.stress_config["pulsed_dosing"]["regimens"][0], id="custom_prodrug_regimen"),
        ]
        small_stress["recycling_q_sweep"]["q_values"] = [0.0, 1.0]
        small_stress["recycling_q_sweep"]["regimens"] = [
            dict(self.stress_config["recycling_q_sweep"]["regimens"][1], id="custom_depot_regimen"),
        ]
        small_stress["optical_pathway_stress"]["reference_scenario_ids"] = ["cationic_depot_C100_plus_disposal"]

        res = mod.run_structural_stress_suite(small_stress, small_coupled, self.optics_model)
        self.assertEqual(len(res["pulsed_dosing_rows"]), 2)
        self.assertAlmostEqual(res["total_instilled_dose"], 1200.0, places=6)
        with tempfile.TemporaryDirectory() as tmp:
            svg_path = Path(tmp) / "custom.svg"
            mod.make_plot(res, svg_path)
            svg_txt = svg_path.read_text(encoding="utf-8")
            self.assertIn("custom_prodrug_regimen", svg_txt)
            self.assertIn("custom_depot_regimen", svg_txt)
            self.assertIn("1200", svg_txt)
            self.assertIn("t=52", svg_txt)

        # 3. Missing continuous baseline, missing q=1.0, or missing proportional pathway fail closed
        bad_sched = json.loads(json.dumps(small_stress))
        bad_sched["pulsed_dosing"]["schedules"] = [self.stress_config["pulsed_dosing"]["schedules"][4]]
        with self.assertRaises(ValueError):
            mod.run_structural_stress_suite(bad_sched, small_coupled, self.optics_model)

        bad_q = json.loads(json.dumps(small_stress))
        bad_q["recycling_q_sweep"]["q_values"] = [0.0, 0.5]
        with self.assertRaises(ValueError):
            mod.run_structural_stress_suite(bad_q, small_coupled, self.optics_model)

        bad_opt = json.loads(json.dumps(small_stress))
        bad_opt["optical_pathway_stress"]["pathways"] = [self.stress_config["optical_pathway_stress"]["pathways"][1]]
        with self.assertRaises(ValueError):
            mod.run_structural_stress_suite(bad_opt, small_coupled, self.optics_model)

    def test_cli_determinism_and_fail_closed_overwrite(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            # Small fast synthetic assumptions subset for rapid deterministic round-trip test
            small_coupled = json.loads(
                (ANALYSIS_DIR / "coupled_pk_optics_assumptions.json").read_text(encoding="utf-8")
            )
            small_coupled["loading_duration"] = 12.0
            small_coupled["withdrawal_horizon"] = 40.0
            small_coupled_path = tmp_path / "coupled_small.json"
            small_coupled_path.write_text(json.dumps(small_coupled, indent=2), encoding="utf-8")

            small_stress = json.loads(self.assump_path.read_text(encoding="utf-8"))
            small_stress["coupled_pk_optics_assumptions_relpath"] = str(small_coupled_path)
            small_stress["pulsed_dosing"]["schedules"] = [
                small_stress["pulsed_dosing"]["schedules"][0],
                small_stress["pulsed_dosing"]["schedules"][4],
            ]
            small_stress["pulsed_dosing"]["regimens"] = [
                small_stress["pulsed_dosing"]["regimens"][0],
                small_stress["pulsed_dosing"]["regimens"][3],
            ]
            small_stress["recycling_q_sweep"]["q_values"] = [0.0, 1.0]
            small_stress["recycling_q_sweep"]["regimens"] = [
                small_stress["recycling_q_sweep"]["regimens"][0],
                small_stress["recycling_q_sweep"]["regimens"][1],
            ]
            small_stress["optical_pathway_stress"]["reference_scenario_ids"] = ["diacetate_plus_disposal"]
            cfg_path = tmp_path / "stress_small.json"
            cfg_path.write_text(json.dumps(small_stress, indent=2), encoding="utf-8")

            out1 = tmp_path / "run1"
            out2 = tmp_path / "run2"
            rc1 = mod.main(["--assumptions", str(cfg_path), "--out", str(out1)])
            rc2 = mod.main(["--assumptions", str(cfg_path), "--out", str(out2)])
            self.assertEqual(rc1, 0)
            self.assertEqual(rc2, 0)

            for fname in (
                "pulsed_dosing_sweep.csv",
                "recycling_q_sweep.csv",
                "optical_pathway_stress.csv",
                "summary.json",
                "structural_regimen_stress_overview.svg",
                "STRUCTURAL_STRESS_REPORT.md",
                "receipt.json",
            ):
                self.assertEqual(
                    (out1 / fname).read_bytes(),
                    (out2 / fname).read_bytes(),
                    msg=f"Non-deterministic output in {fname}",
                )

            # Fail closed on existing output dir without --overwrite
            rc_dup = mod.main(["--assumptions", str(cfg_path), "--out", str(out1)])
            self.assertEqual(rc_dup, 2)

    def test_committed_wave6_run_artifacts_physics_and_receipt(self) -> None:
        run_dir = ANALYSIS_DIR / "structural-regimen-stress-run-2026-12-07"
        receipt_path = run_dir / "receipt.json"
        self.assertTrue(receipt_path.is_file(), msg=f"Missing committed receipt: {receipt_path}")

        summary, errors = verifier.verify_single_receipt(receipt_path, REPO_ROOT)
        self.assertEqual(errors, [], msg=f"Receipt verification errors: {errors}")
        self.assertTrue(summary["ok"])
        self.assertEqual(summary["outputs_verified"], 6)
        self.assertEqual(len(summary["tracked_input_pins_verified"]), 5)

        data = json.loads((run_dir / "summary.json").read_text(encoding="utf-8"))
        self.assertEqual(data["schema"], "reversible-iris-color-change/structural-regimen-stress/1")
        self.assertEqual(data["ode_solve_count"], 43)
        self.assertEqual(data["pulsed_dosing_row_count"], 40)
        self.assertEqual(data["recycling_q_row_count"], 40)
        self.assertEqual(data["optical_pathway_row_count"], 36)
        self.assertLess(data["max_relative_mass_residual"], 1e-8)
        self.assertGreaterEqual(data["min_state_value"], -1e-8)
        self.assertLess(data["max_c0_q_invariance_drift"], 1e-10)

        # Optical pathway directional physics checks on committed CSV
        with (run_dir / "optical_pathway_stress.csv").open("r", encoding="utf-8") as fh:
            opt_rows = list(csv.DictReader(fh))
        self.assertEqual(len(opt_rows), 36)
        db_diac = {
            r["optical_pathway_id"]: r
            for r in opt_rows
            if r["baseline_id"] == "dark_brown" and r["scenario_id"] == "diacetate_plus_disposal"
        }
        # Pheomelanin sparing & MC1R switch increase b* (warmer shift) and lower ΔE00 vs proportional
        self.assertGreater(float(db_diac["eumelanin_selective_pheo_spared"]["delta_b_star_vs_proportional"]), 0.0)
        self.assertGreater(
            float(db_diac["mc1r_switch_pheo_enriched_15pct"]["delta_b_star_vs_proportional"]),
            float(db_diac["eumelanin_selective_pheo_spared"]["delta_b_star_vs_proportional"]),
        )
        # Posterior IPE leakage monotonically decreases M_ipe and increases 550 nm transmittance proxy & ΔE00
        ipe_chain = [
            db_diac["proportional_fixed_ipe"],
            db_diac["ipe_leakage_25pct"],
            db_diac["ipe_leakage_50pct"],
            db_diac["ipe_leakage_75pct"],
        ]
        for a, b in zip(ipe_chain, ipe_chain[1:]):
            self.assertLess(float(b["min_M_ipe_ug_per_cm2"]), float(a["min_M_ipe_ug_per_cm2"]))
            self.assertGreater(
                float(b["peak_ipe_550nm_transmittance_proxy"]),
                float(a["peak_ipe_550nm_transmittance_proxy"]),
            )
            self.assertGreater(float(b["peak_delta_E00"]), float(a["peak_delta_E00"]))

        # Verify no NaN/Infinity strings in any CSV output
        for csv_name in (
            "pulsed_dosing_sweep.csv",
            "recycling_q_sweep.csv",
            "optical_pathway_stress.csv",
        ):
            raw_txt = (run_dir / csv_name).read_text(encoding="utf-8").lower()
            self.assertNotIn("nan", raw_txt)
            self.assertNotIn("inf", raw_txt)


if __name__ == "__main__":
    unittest.main()
