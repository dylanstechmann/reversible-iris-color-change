import copy
import csv
import io
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import unittest

import numpy as np
from scipy.stats import qmc

from analysis import simulate_coupled_pk_optics as coupled
from analysis import simulate_ocular_pk_identifiability as sim
from analysis import verify_ocular_pk_identifiability as verifier


class OcularPKIdentifiabilityTests(unittest.TestCase):
    def setUp(self):
        area = tempfile.TemporaryDirectory()
        self.addCleanup(area.cleanup)
        self.archive = Path(area.name) / "relocated"
        shutil.copytree(verifier.DEFAULT_ARCHIVE, self.archive)
        self.manifest_path = self.archive / "dossier_manifest.json"
        self.pin = verifier.sha256_bytes(self.manifest_path.read_bytes())

    def _repin_manifest(self, manifest_obj: dict) -> str:
        for name in verifier.OUTPUT_FILES:
            raw = (self.archive / name).read_bytes()
            manifest_obj["outputs"][name] = {
                "bytes": len(raw),
                "sha256": verifier.sha256_bytes(raw),
            }
        raw_m = (json.dumps(manifest_obj, indent=2, sort_keys=True) + "\n").encode("utf-8")
        self.manifest_path.write_bytes(raw_m)
        return verifier.sha256_bytes(raw_m)

    def test_release_pin_and_live_and_relocated_verification(self):
        readme = (verifier.REPO_ROOT / "README.md").read_text(encoding="utf-8")
        documented = re.findall(
            r"verify_ocular_pk_identifiability\.py --manifest-sha256 ([0-9a-f]{64})",
            readme,
        )
        self.assertEqual(documented, [self.pin])

        live_report = verifier.verify(verifier.DEFAULT_ARCHIVE, self.pin, verifier.REPO_ROOT)
        self.assertTrue(live_report["ok"])
        self.assertEqual(live_report["solver_cases_checked"], 8)
        self.assertEqual(live_report["sobol_rows_recomputed"], 200)
        self.assertEqual(live_report["identifiability_designs_checked"], 18)
        self.assertEqual(live_report["optics_only_locally_identifiable"], 0)
        self.assertEqual(live_report["upstream_files_checked"], 7)
        self.assertTrue(live_report["all_gates_false"])

        relocated_report = verifier.verify(self.archive, self.pin, None)
        self.assertTrue(relocated_report["ok"])
        self.assertEqual(relocated_report["upstream_files_checked"], 0)

    def test_fast_lsoda_matches_frozen_radau_on_deterministic_case(self):
        coupled_cfg = sim.load_strict_json(
            verifier.REPO_ROOT / "analysis/coupled_pk_optics_assumptions.json"
        )
        t_load = np.linspace(0.0, float(coupled_cfg["loading_duration"]), 31)
        t_wd = np.linspace(0.0, float(coupled_cfg["withdrawal_horizon"]), 81)
        scen = coupled_cfg["scenarios"][1]  # diacetate_plus_disposal
        p = coupled.build_ode_params(coupled_cfg, scen)
        sol_l, sol_w, ref_err = coupled.integrate_coupled_ode(coupled_cfg, p)
        y_ref = np.concatenate([sol_l.sol(t_load), sol_w.sol(t_wd[1:])], axis=1)
        y_fast, fast_err, fast_min = sim.integrate_coupled_ode_fast(
            coupled_cfg, p, t_load, t_wd, method="LSODA", rtol=1e-9, atol=1e-11
        )
        self.assertLessEqual(float(np.max(np.abs(y_fast - y_ref))), 1e-6)
        self.assertLessEqual(float(np.max(np.abs(y_fast[coupled.M] - y_ref[coupled.M]))), 1e-7)
        self.assertLess(fast_err, 1e-8)
        self.assertLess(ref_err, 1e-8)
        self.assertGreaterEqual(fast_min, -1e-8)

    def test_sobol_estimator_matches_analytic_function(self):
        # f(x1, x2, x3) = 2*x1 + x2 + 3*x1*x3 for x_i ~ U(-1, 1)
        # Var(x_i) = 1/3; Var(x1*x3) = 1/9
        # Var(f) = 4/3 + 1/3 + 9/9 = 8/3
        # S1 = [ (4/3)/(8/3)=0.5, (1/3)/(8/3)=0.125, 0.0 ]
        # ST = [ (4/3 + 1)/(8/3)=0.875, 0.125, 1/(8/3)=0.375 ]
        rng = np.random.default_rng(12345)
        sampler = qmc.Sobol(d=6, scramble=True, rng=rng)
        u = 2.0 * sampler.random(n=2048) - 1.0
        a, b = u[:, :3], u[:, 3:]

        def f(x: np.ndarray) -> np.ndarray:
            return 2.0 * x[:, 0] + x[:, 1] + 3.0 * x[:, 0] * x[:, 2]

        ya = f(a)
        yb = f(b)
        expected_s1 = (0.5, 0.125, 0.0)
        expected_st = (0.875, 0.125, 0.375)
        for j in range(3):
            ab = a.copy()
            ab[:, j] = b[:, j]
            est = sim.compute_sobol_pair(
                ya,
                yb,
                f(ab),
                n_half=1024,
                bootstrap_replicates=50,
                bootstrap_rng=np.random.default_rng(99 + j),
                max_delta_s1=0.05,
                max_delta_st=0.05,
            )
            self.assertEqual(est["status"], "ok")
            self.assertAlmostEqual(est["s1"], expected_s1[j], delta=0.025)
            self.assertAlmostEqual(est["st"], expected_st[j], delta=0.025)
            self.assertTrue(est["converged_half_vs_full"])

        # Zero-variance output fails closed
        z = np.ones(16, dtype=float)
        est_zero = sim.compute_sobol_pair(
            z, z, z, n_half=8, bootstrap_replicates=20,
            bootstrap_rng=np.random.default_rng(1), max_delta_s1=0.08, max_delta_st=0.08
        )
        self.assertEqual(est_zero["status"], "undefined_zero_variance")
        self.assertIsNone(est_zero["s1"])
        self.assertIsNone(est_zero["st"])

    def test_fim_analyzer_detects_singularity_collinearity_and_identifiability(self):
        cutoffs = {
            "singular_rel_tol": 1e-6,
            "condition_number_max": 100.0,
            "rel_se_identifiable_max": 0.5,
            "rel_se_weak_max": 2.0,
        }
        # Exact singular matrix (col 1 = 2 * col 0)
        s_sing = np.array([[1.0, 2.0], [2.0, 4.0], [3.0, 6.0]])
        res_sing = sim.analyze_sensitivity_matrix(s_sing, ["p1", "p2"], cutoffs)
        self.assertEqual(res_sing["numerical_rank"], 1)
        self.assertIsNone(res_sing["condition_number"])
        self.assertEqual(res_sing["design_status"], "non_identifiable_singular")
        self.assertIsNone(res_sing["parameter_rel_se"]["p1"])

        # Nearly collinear columns
        s_col = np.array([[1.0, 1.001], [2.0, 2.000], [3.0, 2.999], [4.0, 4.000]])
        res_col = sim.analyze_sensitivity_matrix(s_col, ["p1", "p2"], cutoffs)
        self.assertEqual(res_col["numerical_rank"], 2)
        self.assertGreater(res_col["condition_number"], 100.0)
        self.assertGreater(res_col["worst_pair_abs_cosine"], 0.999)
        self.assertEqual(res_col["worst_collinear_pair"], "p1 <-> p2")
        self.assertNotEqual(res_col["design_status"], "locally_identifiable")

        # Well-conditioned orthogonal sensitivity
        s_ok = np.array([[4.0, 0.0], [0.0, 4.0], [3.0, 0.0], [0.0, 3.0]])
        res_ok = sim.analyze_sensitivity_matrix(s_ok, ["p1", "p2"], cutoffs)
        self.assertEqual(res_ok["design_status"], "locally_identifiable")
        self.assertAlmostEqual(res_ok["condition_number"], 1.0, places=4)
        self.assertEqual(res_ok["n_locally_identifiable_params"], 2)

    def test_stale_pin_duplicate_json_key_and_nan_rejected(self):
        self.manifest_path.write_bytes(b"not json")
        with self.assertRaisesRegex(ValueError, "manifest digest mismatch"):
            verifier.verify(self.archive, self.pin, None)

        for raw, msg in (
            (b'{"a": 1, "a": 2}', "duplicate JSON key"),
            (b'{"x": NaN}', "nonfinite JSON constant"),
        ):
            with self.subTest(raw=raw):
                self.manifest_path.write_bytes(raw)
                with self.assertRaisesRegex(ValueError, msg):
                    verifier.verify(self.archive, verifier.sha256_bytes(raw), None)

    def test_repin_cannot_flip_gate_flag(self):
        manifest = json.loads(self.manifest_path.read_text(encoding="utf-8"))
        manifest["gate_status"]["g1_cleared"] = True
        pin = self._repin_manifest(manifest)
        with self.assertRaisesRegex(ValueError, "gate flag must remain false"):
            verifier.verify(self.archive, pin, None)

    def test_repin_cannot_coerce_censored_recovery_time_to_zero_or_horizon(self):
        samples_path = self.archive / "sobol_samples.csv"
        with samples_path.open(encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        fieldnames = list(rows[0].keys())
        cens_row = next(r for r in rows if r["recovery_50pct_censored"] == "1")
        for forged in ("0", "400.0"):
            with self.subTest(forged=forged):
                cens_row["recovery_50pct_time"] = forged
                buf = io.StringIO()
                w = csv.DictWriter(buf, fieldnames=fieldnames)
                w.writeheader()
                w.writerows(rows)
                samples_path.write_text(buf.getvalue(), encoding="utf-8")
                manifest = json.loads(self.manifest_path.read_text(encoding="utf-8"))
                pin = self._repin_manifest(manifest)
                with self.assertRaisesRegex(ValueError, "censored recovery time must be empty/null"):
                    verifier.verify(self.archive, pin, None)

    def test_repin_cannot_falsify_sobol_index_against_raw_samples(self):
        idx_path = self.archive / "sobol_indices.csv"
        with idx_path.open(encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        fieldnames = list(rows[0].keys())
        target = next(r for r in rows if r["status"] == "ok")
        target["s1"] = f"{float(target['s1']) + 0.15:.6f}"
        buf = io.StringIO()
        w = csv.DictWriter(buf, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)
        idx_path.write_text(buf.getvalue(), encoding="utf-8")
        manifest = json.loads(self.manifest_path.read_text(encoding="utf-8"))
        pin = self._repin_manifest(manifest)
        with self.assertRaisesRegex(ValueError, "S1 mismatch"):
            verifier.verify(self.archive, pin, None)

    def test_repin_cannot_claim_optics_only_identifiable_with_high_cond(self):
        summary_path = self.archive / "summary.json"
        summary = json.loads(summary_path.read_text(encoding="utf-8"))
        opt_row = next(
            r for r in summary["identifiability_summary"]["design_results"] if r["design_id"] == "optics_only"
        )
        opt_row["design_status"] = "locally_identifiable"
        summary_path.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")

        ident_path = self.archive / "identifiability_designs.csv"
        with ident_path.open(encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        fieldnames = list(rows[0].keys())
        for r in rows:
            if r["reference_id"] == opt_row["reference_id"] and r["design_id"] == "optics_only":
                r["design_status"] = "locally_identifiable"
        buf = io.StringIO()
        w = csv.DictWriter(buf, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)
        ident_path.write_text(buf.getvalue(), encoding="utf-8")

        manifest = json.loads(self.manifest_path.read_text(encoding="utf-8"))
        pin = self._repin_manifest(manifest)
        with self.assertRaisesRegex(ValueError, "locally_identifiable status inconsistent"):
            verifier.verify(self.archive, pin, None)

    def test_symlinks_nonregular_members_and_unexpected_inventory_rejected(self):
        # Extra file
        extra = self.archive / "extra.txt"
        extra.write_text("x", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "unexpected archive inventory"):
            verifier.verify(self.archive, self.pin, None)
        extra.unlink()

        # Archive symlink
        alias = self.archive.parent / "alias"
        alias.symlink_to(self.archive, target_is_directory=True)
        with self.assertRaises(OSError):
            verifier.verify(alias, self.pin, None)

        # Member symlink
        outside = self.archive.parent / "outside.md"
        rep = self.archive / "report.md"
        rep.rename(outside)
        rep.symlink_to(outside)
        with self.assertRaises(OSError):
            verifier.verify(self.archive, self.pin, None)
        rep.unlink()

        # Directory member
        rep.mkdir()
        with self.assertRaisesRegex(ValueError, "nonregular archive member"):
            verifier.verify(self.archive, self.pin, None)
        rep.rmdir()

        # FIFO member
        os.mkfifo(rep)
        with self.assertRaisesRegex(ValueError, "nonregular archive member"):
            verifier.verify(self.archive, self.pin, None)
        rep.unlink()

        # Empty member
        rep.write_bytes(b"")
        with self.assertRaisesRegex(ValueError, "invalid archive member size"):
            verifier.verify(self.archive, self.pin, None)

    def test_cli_success_and_error_paths_stdlib_only(self):
        base_cmd = [sys.executable, "-B", "-S", str(verifier.SCRIPT_PATH), "--archive", str(self.archive), "--skip-upstream-check"]
        ok_proc = subprocess.run([*base_cmd, "--manifest-sha256", self.pin], check=False, capture_output=True, text=True, timeout=60)
        self.assertEqual(ok_proc.returncode, 0)
        self.assertTrue(json.loads(ok_proc.stdout)["ok"])

        bad_proc = subprocess.run([*base_cmd, "--manifest-sha256", "0" * 64], check=False, capture_output=True, text=True, timeout=60)
        self.assertEqual(bad_proc.returncode, 1)
        self.assertEqual(json.loads(bad_proc.stdout), {"ok": False, "error": "manifest digest mismatch"})

        mal_proc = subprocess.run([*base_cmd, "--manifest-sha256", "not-a-hex"], check=False, capture_output=True, text=True, timeout=60)
        self.assertEqual(mal_proc.returncode, 1)
        self.assertEqual(json.loads(mal_proc.stdout), {"ok": False, "error": "invalid manifest pin"})


if __name__ == "__main__":
    unittest.main()
