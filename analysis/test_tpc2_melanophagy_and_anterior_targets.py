"""Unit tests for TPC2/TRPML1 cryo-EM & GSE199013 anterior-stroma target audit."""
from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path

ANALYSIS_DIR = Path(__file__).resolve().parent
if str(ANALYSIS_DIR) not in sys.path:
    sys.path.insert(0, str(ANALYSIS_DIR))

import audit_tpc2_melanophagy_and_anterior_targets as mod


class Tpc2MelanophagyAuditTests(unittest.TestCase):
    def test_modulator_rdkit_descriptors_and_basic_amines(self) -> None:
        rows = mod.compute_modulator_descriptors()
        by_name = {r["compound"]: r for r in rows}
        self.assertEqual(len(rows), 6)
        self.assertAlmostEqual(by_name["TPC2-A1-P"]["mw"], 460.3, delta=0.5)
        self.assertGreaterEqual(by_name["tetrandrine"]["basic_amines"], 2)
        self.assertEqual(by_name["naringenin"]["basic_amines"], 0)

    def test_generated_receipt_and_structural_invariants(self) -> None:
        out = ANALYSIS_DIR / "tpc2-melanophagy-anterior-run-2026-12-06"
        if not (out / "receipt.json").is_file():
            self.skipTest("Run output not generated yet")
        receipt = json.loads((out / "receipt.json").read_text(encoding="utf-8"))
        self.assertEqual(len(receipt["outputs"]), 8)
        for fname, meta in receipt["outputs"].items():
            fpath = out / fname
            self.assertTrue(fpath.is_file(), fname)
            self.assertEqual(fpath.stat().st_size, meta["bytes"])
            self.assertEqual(mod.digest_stream(fpath), meta["sha256"])

        summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
        self.assertFalse(summary["docking_score_fabricated"])
        self.assertEqual(summary["anchor_pairs_verified"], 36)
        self.assertTrue(summary["tpc2_sg094_distinct_from_pi35p2"])
        self.assertGreater(summary["trpml1_shared_agonist_antagonist_residues"], 0)
        self.assertEqual(summary["zero_pdb_targets"], ["GPRC5B", "OCA2", "SLC45A2"])


if __name__ == "__main__":
    unittest.main()
