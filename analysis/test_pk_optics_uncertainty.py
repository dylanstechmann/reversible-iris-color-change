"""Unit and verification tests for Wave 5 LHS/PRCC PK-optics uncertainty sweep."""
from __future__ import annotations

import csv
import json
import math
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

ANALYSIS_DIR = Path(__file__).resolve().parent
REPO_ROOT = ANALYSIS_DIR.parent
if str(ANALYSIS_DIR) not in sys.path:
    sys.path.insert(0, str(ANALYSIS_DIR))

import simulate_coupled_pk_optics as coupled
import simulate_pk_optics_uncertainty as mod
import verify_wave_receipts as verifier


class PKOpticsUncertaintyTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.assump_path = ANALYSIS_DIR / "pk_optics_uncertainty_assumptions.json"
        cls.uncertainty_config = json.loads(cls.assump_path.read_text(encoding="utf-8"))
        cls.coupled_config = json.loads(
            (ANALYSIS_DIR / "coupled_pk_optics_assumptions.json").read_text(encoding="utf-8")
        )
        cls.optics_model, _, _, _ = coupled.load_optics_model(cls.coupled_config)

    def test_lhs_stratification_and_parameter_bounds(self) -> None:
        n = 32
        rng = np.random.default_rng(20261206)
        u_mat = mod.generate_lhs_unit(n, 4, rng)
        self.assertEqual(u_mat.shape, (n, 4))
        self.assertTrue(np.all((u_mat >= 0.0) & (u_mat < 1.0)))
        for col_idx in range(4):
            strata = sorted(int(v * n) for v in u_mat[:, col_idx])
            self.assertEqual(strata, list(range(n)))

        param_order = list(self.uncertainty_config["parameter_order"])
        for reg in self.uncertainty_config["regimens"]:
            samples = mod.sample_regimen_priors(reg, param_order, n, rng)
            self.assertEqual(len(samples), n)
            for p_name in param_order:
                prior = reg["priors"][p_name]
                vals = [s[p_name] for s in samples]
                if prior["distribution"] == "fixed":
                    self.assertTrue(all(v is None for v in vals))
                    continue
                lo = float(prior["min"])
                hi = float(prior["max"])
                self.assertTrue(all(lo <= float(v) <= hi for v in vals))
                # Verify inverse-CDF maps back into N distinct [k/N, (k+1)/N) strata
                if prior["distribution"] == "uniform":
                    u_back = [(float(v) - lo) / (hi - lo) for v in vals]
                else:
                    u_back = [(math.log(float(v)) - math.log(lo)) / (math.log(hi) - math.log(lo)) for v in vals]
                bins = sorted(min(n - 1, max(0, int(u * n))) for u in u_back)
                self.assertEqual(bins, list(range(n)))

    def test_baseline_optics_evaluator_matches_pinned_model(self) -> None:
        pfs = np.array([0.05, 0.25, 0.5, 0.85, 1.0], dtype=float)
        for base in self.coupled_config["baselines"]:
            evaluator = mod.BaselineOpticsEvaluator(self.optics_model, base)
            base_opt = self.optics_model.compute(base["M_eu0"], base["M_ph0"], M_ipe=base["M_ipe"])
            L_arr, a_arr, b_arr, de_list = evaluator.compute_series(pfs)
            for idx, pf in enumerate(pfs):
                ref = self.optics_model.compute(
                    base["M_eu0"] * float(pf),
                    base["M_ph0"] * float(pf),
                    M_ipe=base["M_ipe"],
                )
                ref_de = coupled.ciede2000(base_opt, ref)
                self.assertAlmostEqual(float(L_arr[idx]), ref["L_star"], places=11)
                self.assertAlmostEqual(float(a_arr[idx]), ref["a_star"], places=11)
                self.assertAlmostEqual(float(b_arr[idx]), ref["b_star"], places=11)
                self.assertAlmostEqual(float(de_list[idx]), ref_de, places=11)

    def test_prcc_monotonic_exactness_and_zero_variance_guards(self) -> None:
        rng = np.random.default_rng(12345)
        n = 40
        x1 = np.linspace(0.5, 5.0, n)
        x2 = rng.permutation(np.linspace(1.0, 10.0, n))
        x3 = rng.permutation(np.linspace(-2.0, 2.0, n))

        # Strictly monotonic increasing function of x1 with active covariates x2, x3
        cols = {
            "x1": [float(v) for v in x1],
            "x2": [float(v) for v in x2],
            "x3": [float(v) for v in x3],
            "x_fixed_const": [3.14] * n,
            "x_fixed_null": [None] * n,
        }
        y_inc = [math.exp(0.8 * float(v)) for v in x1]
        res_inc = {r["parameter"]: r for r in mod.compute_spearman_and_prcc(cols, y_inc, list(cols.keys()))}
        self.assertAlmostEqual(res_inc["x1"]["spearman_rho"], 1.0, places=6)
        self.assertAlmostEqual(res_inc["x1"]["prcc"], 1.0, places=6)
        self.assertIsNone(res_inc["x_fixed_const"]["spearman_rho"])
        self.assertIsNone(res_inc["x_fixed_const"]["prcc"])
        self.assertEqual(res_inc["x_fixed_const"]["status"], "undefined_zero_variance")
        self.assertIsNone(res_inc["x_fixed_null"]["spearman_rho"])
        self.assertIsNone(res_inc["x_fixed_null"]["prcc"])
        self.assertEqual(res_inc["x_fixed_null"]["status"], "undefined_zero_variance")

        # Strictly monotonic decreasing function of x1
        y_dec = [-4.0 * float(v) ** 2 for v in x1]
        res_dec = {r["parameter"]: r for r in mod.compute_spearman_and_prcc(cols, y_dec, list(cols.keys()))}
        self.assertAlmostEqual(res_dec["x1"]["spearman_rho"], -1.0, places=6)
        self.assertAlmostEqual(res_dec["x1"]["prcc"], -1.0, places=6)

        # Zero-variance output guard
        res_const_y = mod.compute_spearman_and_prcc(cols, [7.0] * n, list(cols.keys()))
        for entry in res_const_y:
            self.assertIsNone(entry["spearman_rho"])
            self.assertIsNone(entry["prcc"])
            self.assertEqual(entry["status"], "undefined_zero_variance")

        # Rank-collinear matrix guard (x_dup has identical ranks to x1)
        collinear_cols = {
            "x1": [float(v) for v in x1],
            "x_dup": [float(v) * 2.0 for v in x1],
            "x2": [float(v) for v in x2],
        }
        res_collinear = {
            r["parameter"]: r
            for r in mod.compute_spearman_and_prcc(collinear_cols, y_inc, list(collinear_cols.keys()))
        }
        self.assertIsNone(res_collinear["x1"]["prcc"])
        self.assertEqual(res_collinear["x1"]["status"], "undefined_singular_rank_matrix")
        self.assertIsNone(res_collinear["x_dup"]["prcc"])
        self.assertEqual(res_collinear["x_dup"]["status"], "undefined_singular_rank_matrix")

    def test_empty_recovery_quantiles_never_nan(self) -> None:
        q = mod._compute_quantiles([])
        for k in ("p5", "p25", "p50", "p75", "p95"):
            self.assertIsNone(q[k])

    def test_cli_determinism_and_fail_closed_overwrite(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            small_cfg = json.loads(self.assump_path.read_text(encoding="utf-8"))
            small_cfg["sample_count"] = 6
            cfg_path = tmp_path / "small_assumptions.json"
            cfg_path.write_text(json.dumps(small_cfg, indent=2), encoding="utf-8")

            out1 = tmp_path / "run1"
            out2 = tmp_path / "run2"
            rc1 = mod.main(["--assumptions", str(cfg_path), "--out", str(out1)])
            rc2 = mod.main(["--assumptions", str(cfg_path), "--out", str(out2)])
            self.assertEqual(rc1, 0)
            self.assertEqual(rc2, 0)

            for fname in (
                "lhs_samples.csv",
                "regime_quantiles.csv",
                "sensitivity_prcc.csv",
                "pk_optics_uncertainty_overview.svg",
                "summary.json",
                "UNCERTAINTY_REPORT.md",
                "receipt.json",
            ):
                self.assertEqual(
                    (out1 / fname).read_bytes(),
                    (out2 / fname).read_bytes(),
                    msg=f"Non-deterministic output detected in {fname}",
                )

            # Fail closed when --out exists without --overwrite
            receipt_before = (out1 / "receipt.json").read_bytes()
            rc_fail = mod.main(["--assumptions", str(cfg_path), "--out", str(out1)])
            self.assertNotEqual(rc_fail, 0)
            self.assertEqual((out1 / "receipt.json").read_bytes(), receipt_before)

            # Succeeds when --overwrite is explicitly supplied
            rc_over = mod.main(["--assumptions", str(cfg_path), "--out", str(out1), "--overwrite"])
            self.assertEqual(rc_over, 0)

    def test_committed_run_invariants_censoring_and_receipt(self) -> None:
        run_dir = ANALYSIS_DIR / "pk-optics-uncertainty-run-2026-12-06"
        receipt_path = run_dir / "receipt.json"
        self.assertTrue(receipt_path.is_file(), "Committed Wave 5 uncertainty run missing")

        # Verify receipt via verify_single_receipt + check all 5 tracked pins explicitly
        summary_v, errors = verifier.verify_single_receipt(receipt_path, REPO_ROOT)
        self.assertEqual(errors, [], msg=f"Receipt verification errors: {errors}")
        self.assertTrue(summary_v["ok"])
        self.assertEqual(summary_v["outputs_verified"], 6)

        receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
        self.assertEqual(receipt["schema"], "reversible-iris-color-change/pk-optics-uncertainty-receipt/1")
        self.assertEqual(receipt["assumptions_file"], "analysis/pk_optics_uncertainty_assumptions.json")
        expected_pins = {
            "assumptions_sha256": ANALYSIS_DIR / "pk_optics_uncertainty_assumptions.json",
            "coupled_pk_optics_script_sha256": ANALYSIS_DIR / "simulate_coupled_pk_optics.py",
            "coupled_pk_optics_assumptions_sha256": ANALYSIS_DIR / "coupled_pk_optics_assumptions.json",
            "pinned_optics_script_sha256": ANALYSIS_DIR / "optics-v1-measured-melanin-run-2026-11-09" / "simulate_optics_v1.py",
            "pinned_optics_assumptions_sha256": ANALYSIS_DIR / "optics-v1-measured-melanin-run-2026-11-09" / "assumptions.json",
        }
        for key, path in expected_pins.items():
            self.assertIn(key, receipt)
            self.assertEqual(receipt[key], coupled.digest(path), msg=f"Pin mismatch for {key}")

        # Verify summary.json invariants & no NaNs
        summary_text = (run_dir / "summary.json").read_text(encoding="utf-8")
        self.assertNotIn("NaN", summary_text)
        summary = json.loads(summary_text)
        self.assertEqual(summary["seed"], 20261206)
        self.assertEqual(summary["sample_count_per_regimen"], 128)
        self.assertEqual(summary["ode_integration_count"], 256)
        self.assertEqual(summary["evaluation_row_count"], 512)
        self.assertLess(summary["max_relative_mass_residual"], 1e-8)
        self.assertGreaterEqual(summary["min_state_value"], -1e-8)

        # Verify lhs_samples.csv has 512 rows, valid mass conservation, and consistent censoring
        with (run_dir / "lhs_samples.csv").open("r", encoding="utf-8", newline="") as fh:
            lhs_rows = list(csv.DictReader(fh))
        self.assertEqual(len(lhs_rows), 512)
        for row in lhs_rows:
            self.assertLess(float(row["max_rel_err"]), 1e-8)
            self.assertIn(row["recovery_50pct_censored"], ("true", "false"))
            if row["recovery_50pct_censored"] == "true":
                self.assertEqual(row["recovery_50pct_time"], "")
            else:
                self.assertGreaterEqual(float(row["recovery_50pct_time"]), 0.0)

        # Verify regime_quantiles.csv censoring counts reconcile & no NaNs
        q_text = (run_dir / "regime_quantiles.csv").read_text(encoding="utf-8")
        self.assertNotIn("nan", q_text.lower())
        with (run_dir / "regime_quantiles.csv").open("r", encoding="utf-8", newline="") as fh:
            q_rows = list(csv.DictReader(fh))
        self.assertEqual(len(q_rows), 4)
        for qr in q_rows:
            ev = int(qr["recovery_50pct_evaluable_count"])
            ce = int(qr["recovery_50pct_censored_count"])
            self.assertEqual(ev + ce, 128)
            self.assertAlmostEqual(float(qr["recovery_50pct_censored_fraction"]), ce / 128.0, places=5)
            if ev == 0:
                self.assertEqual(qr["recovery_50pct_time_p50"], "")

        # Verify sensitivity_prcc.csv handles fixed hydrolysis_to_aqueous_ratio on cationic depot cleanly
        with (run_dir / "sensitivity_prcc.csv").open("r", encoding="utf-8", newline="") as fh:
            prcc_rows = list(csv.DictReader(fh))
        self.assertEqual(len(prcc_rows), 4 * 3 * 7)
        depot_hyd = [
            r
            for r in prcc_rows
            if r["regimen_id"] == "cationic_depot_plus_disposal"
            and r["parameter"] == "hydrolysis_to_aqueous_ratio"
        ]
        self.assertEqual(len(depot_hyd), 6)
        for r in depot_hyd:
            self.assertEqual(r["spearman_rho"], "")
            self.assertEqual(r["prcc"], "")
            self.assertEqual(r["status"], "undefined_zero_variance")


if __name__ == "__main__":
    unittest.main()
