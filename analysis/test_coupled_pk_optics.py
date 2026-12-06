"""Unit tests for coupled prodrug-PK -> measured-melanin CIELAB/ΔE00 optics model."""
from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

ANALYSIS_DIR = Path(__file__).resolve().parent
if str(ANALYSIS_DIR) not in sys.path:
    sys.path.insert(0, str(ANALYSIS_DIR))

import simulate_coupled_pk_optics as mod


class CoupledPKOpticsTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.config = json.loads((ANALYSIS_DIR / "coupled_pk_optics_assumptions.json").read_text(encoding="utf-8"))
        cls.optics_model, _, _, _ = mod.load_optics_model(cls.config)

    def test_ciede2000_reference_pairs_and_zero_identity(self) -> None:
        a = {"L_star": 50.0, "a_star": 2.6772, "b_star": -79.7751}
        b = {"L_star": 50.0, "a_star": 0.0, "b_star": -82.7485}
        # Sharma, Wu, Dalal (2005) Table 1 pair 1 reference value: 2.0425
        self.assertAlmostEqual(mod.ciede2000(a, b), 2.0425, places=4)
        self.assertEqual(mod.ciede2000(a, a), 0.0)

    def test_disposal_amplifies_optical_shift_and_persistent_pool_caps_it(self) -> None:
        rows, _, max_err = mod.evaluate_coupled_scenarios(self.config, self.optics_model)
        self.assertLess(max_err, 1e-8)
        by_k = {(r["baseline_id"], r["scenario_id"]): r for r in rows}
        self.assertGreater(
            by_k[("dark_brown", "diacetate_plus_disposal")]["peak_delta_E00"],
            by_k[("dark_brown", "diacetate_synthesis_only")]["peak_delta_E00"],
        )
        self.assertLess(
            by_k[("dark_brown", "diacetate_plus_disposal_persistent25")]["peak_delta_E00"],
            by_k[("dark_brown", "diacetate_plus_disposal")]["peak_delta_E00"],
        )
        self.assertLess(
            by_k[("dark_brown", "dipivalate_slow_unmask_plus_disposal")]["peak_delta_E00"],
            by_k[("dark_brown", "diacetate_plus_disposal")]["peak_delta_E00"],
        )
        # Cationic C=10 peak occurs after dosing stops due to bound-drug release
        self.assertGreater(
            by_k[("dark_brown", "cationic_depot_C10_plus_disposal")]["time_of_peak_delta_E00"],
            float(self.config["loading_duration"]),
        )

    def test_cli_generates_verified_receipt(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "out"
            rc = mod.main(["--out", str(out)])
            self.assertEqual(rc, 0)
            receipt = json.loads((out / "receipt.json").read_text(encoding="utf-8"))
            self.assertEqual(len(receipt["outputs"]), 5)
            for fname, meta in receipt["outputs"].items():
                p = out / fname
                self.assertTrue(p.is_file(), fname)
                self.assertEqual(p.stat().st_size, meta["bytes"])
                self.assertEqual(mod.digest(p), meta["sha256"])


if __name__ == "__main__":
    unittest.main()
