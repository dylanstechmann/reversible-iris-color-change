"""Unit tests for the additive prodrug ocular-PK & melanin-washout ODE model."""
from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

ANALYSIS_DIR = Path(__file__).resolve().parent
if str(ANALYSIS_DIR) not in sys.path:
    sys.path.insert(0, str(ANALYSIS_DIR))

import simulate_prodrug_ocular_pk as mod


class ProdrugOcularPKTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.config = json.loads((ANALYSIS_DIR / "prodrug_ocular_pk_assumptions.json").read_text(encoding="utf-8"))

    def test_mass_conservation_and_bounds_across_all_archetypes(self) -> None:
        for case in self.config["archetypes"]:
            res = mod.run_case(self.config, case)
            for phase in ("loading", "withdrawal"):
                diag = res["diagnostics"][phase]
                self.assertLess(diag["max_relative_mass_residual"], 1e-8, case["id"])
                self.assertLessEqual(diag["max_mobile_capacity_excess"], 1e-8, case["id"])
                self.assertGreaterEqual(diag["minimum_state"], -1e-8, case["id"])

    def test_fast_hydrolysis_converges_to_direct_parent(self) -> None:
        direct = mod.run_case(
            self.config,
            {
                "id": "direct",
                "is_prodrug": False,
                "corneal_uptake_fraction": 0.05,
                "hydrolysis_to_aqueous_ratio": None,
                "melanin_capacity": 0.0,
            },
        )
        ultra_fast = mod.run_case(
            self.config,
            {
                "id": "ultra_fast",
                "is_prodrug": True,
                "corneal_uptake_fraction": 0.05,
                "hydrolysis_to_aqueous_ratio": 5000.0,
                "melanin_capacity": 0.0,
            },
        )
        self.assertAlmostEqual(
            direct["metrics"]["peak_target_effect"],
            ultra_fast["metrics"]["peak_target_effect"],
            places=3,
        )
        self.assertAlmostEqual(
            direct["metrics"]["time_below_0_5"],
            ultra_fast["metrics"]["time_below_0_5"],
            places=2,
        )

    def test_slow_unmasking_penalizes_engagement_and_high_melanin_delays_washout(self) -> None:
        by_id = {c["id"]: mod.run_case(self.config, c)["metrics"] for c in self.config["archetypes"]}
        self.assertGreater(
            by_id["diacetate_fast_unmask"]["peak_target_effect"],
            by_id["parent_low_perm"]["peak_target_effect"],
        )
        self.assertLess(
            by_id["dipivalate_slow_unmask"]["peak_target_effect"],
            by_id["parent_low_perm"]["peak_target_effect"],
        )
        self.assertGreater(
            by_id["cationic_depot_mod_bind"]["time_below_0_1"],
            10.0 * by_id["diacetate_fast_unmask"]["time_below_0_1"],
        )
        # Double-squeeze at C=100: finite-window melanin sequestration lowers free Peak E while delaying washout
        self.assertLess(
            by_id["cationic_depot_high_bind"]["peak_target_effect"],
            by_id["cationic_depot_mod_bind"]["peak_target_effect"],
        )
        self.assertGreater(
            by_id["cationic_depot_high_bind"]["time_below_0_1"],
            by_id["cationic_depot_mod_bind"]["time_below_0_1"],
        )

    def test_cli_generates_complete_receipted_outputs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            cfg = json.loads(json.dumps(self.config))
            cfg["phase_sweep"]["hydrolysis_to_aqueous_ratios"] = [0.1, 5.0]
            cfg["phase_sweep"]["melanin_capacities"] = [0.0, 10.0]
            cfg_path = Path(tmp) / "assumptions.json"
            cfg_path.write_text(json.dumps(cfg), encoding="utf-8")
            out = Path(tmp) / "run"
            rc = mod.main(["--assumptions", str(cfg_path), "--out", str(out)])
            self.assertEqual(rc, 0)
            receipt = json.loads((out / "receipt.json").read_text(encoding="utf-8"))
            self.assertEqual(len(receipt["outputs"]), 6)
            for fname, meta in receipt["outputs"].items():
                fpath = out / fname
                self.assertTrue(fpath.is_file(), fname)
                self.assertEqual(fpath.stat().st_size, meta["bytes"])
                self.assertEqual(mod.digest(fpath), meta["sha256"])


if __name__ == "__main__":
    unittest.main()
