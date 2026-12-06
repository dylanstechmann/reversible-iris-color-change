"""Unit tests for Track A/B MC1R/ASIP & AlphaFold TYR vs TYRP1 structural audit."""
from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path

import numpy as np

ANALYSIS_DIR = Path(__file__).resolve().parent
if str(ANALYSIS_DIR) not in sys.path:
    sys.path.insert(0, str(ANALYSIS_DIR))

import analyze_mc1r_tyr_structural_models as mod


class StructuralModelingAuditTests(unittest.TestCase):
    def test_kabsch_align_recovers_exact_rigid_transform(self) -> None:
        rng = np.random.default_rng(42)
        P = rng.normal(size=(30, 3)) * 10.0
        # Proper rotation (90 deg around z) + translation
        R_true = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
        t_true = np.array([3.5, -2.0, 7.1])
        Q = P @ R_true.T + t_true
        R_est, t_est, rmsd = mod.kabsch_align(P, Q)
        self.assertLess(rmsd, 1e-12)
        self.assertAlmostEqual(float(np.linalg.det(R_est)), 1.0, places=10)
        np.testing.assert_allclose(R_est, R_true, atol=1e-10)
        np.testing.assert_allclose(t_est, t_true, atol=1e-10)

    def test_needleman_wunsch_aligns_conserved_motifs(self) -> None:
        pairs = mod.needleman_wunsch("ACDEFGHIK", "ACDFGHIK")
        self.assertEqual(len(pairs), 8)
        self.assertEqual(pairs[0], (0, 0))
        self.assertEqual(pairs[-1], (8, 7))

    def test_generated_receipt_and_alphafold_guardrails(self) -> None:
        out = ANALYSIS_DIR / "structural-modeling-2026-12-06"
        if not (out / "receipt.json").is_file():
            self.skipTest("Run output not generated yet")
        receipt = json.loads((out / "receipt.json").read_text(encoding="utf-8"))
        self.assertEqual(len(receipt["outputs"]), 7)
        for fname, meta in receipt["outputs"].items():
            fpath = out / fname
            self.assertTrue(fpath.is_file(), fname)
            self.assertEqual(fpath.stat().st_size, meta["bytes"])
            self.assertEqual(mod.digest(fpath), meta["sha256"])

        summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
        self.assertFalse(summary["docking_score_fabricated"])
        self.assertEqual(summary["tyr_vs_tyrp1"]["model_tier"], "non_experimental_alphafold_hypothesis_only")
        self.assertEqual(summary["tyr_vs_tyrp1"]["metal_coordinating_histidines_mapped"], 6)
        self.assertTrue(summary["tyr_vs_tyrp1"]["metal_coordinating_histidines_all_conserved"])
        self.assertFalse(summary["mc1r_9k3p_has_ca2_ion"])


if __name__ == "__main__":
    unittest.main()
