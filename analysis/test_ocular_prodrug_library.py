"""Unit tests for the RDKit human-CES1/ESD/PON2 ocular prodrug screening library."""
from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

ANALYSIS_DIR = Path(__file__).resolve().parent
if str(ANALYSIS_DIR) not in sys.path:
    sys.path.insert(0, str(ANALYSIS_DIR))

import design_ocular_prodrug_library as mod


class OcularProdrugLibraryTests(unittest.TestCase):
    def test_library_specs_valid_smiles_and_pinned_kt939_mw(self) -> None:
        specs = mod.build_library_specs()
        mst_refs = mod.load_mst_fingerprints(mod.PINNED_MST_INPUTS)
        rows = mod.profile_library(specs, mst_refs)
        by_id = {r["id"]: r for r in rows}

        self.assertEqual(len(rows), 29)
        # Verify pinned oxetane KT-939 exact MW (306.34) and 2 free phenolic OH
        self.assertAlmostEqual(by_id["kt939_parent"]["mw"], 306.34, delta=0.1)
        self.assertEqual(by_id["kt939_parent"]["free_phenolic_oh"], 2)
        # Bis-esters have 0 free phenolic OH; mono-esters have 1
        self.assertEqual(by_id["thiamidol_bis_acetate"]["free_phenolic_oh"], 0)
        self.assertEqual(by_id["thiamidol_mono4_acetate"]["free_phenolic_oh"], 1)
        # Amino-acid esters introduce a basic amine and are excluded from non-binding G0b envelope
        self.assertEqual(by_id["thiamidol_mono4_L_valinate"]["basic_amines"], 1)
        self.assertFalse(by_id["thiamidol_mono4_L_valinate"]["passes_g0b_screening_envelope"])
        # Carbamate negative controls and bulky bis-pivalates excluded from pass list
        self.assertFalse(by_id["thiamidol_bis_dimethyl_carbamate"]["passes_g0b_screening_envelope"])
        self.assertFalse(by_id["thiamidol_bis_pivalate"]["passes_g0b_screening_envelope"])
        # Short acyl diacetates pass G0b screening envelope
        self.assertTrue(by_id["thiamidol_bis_acetate"]["passes_g0b_screening_envelope"])
        self.assertTrue(by_id["kt939_bis_acetate"]["passes_g0b_screening_envelope"])

    def test_cli_generates_verified_receipt(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "out"
            rc = mod.main(["--out", str(out)])
            self.assertEqual(rc, 0)
            receipt = json.loads((out / "receipt.json").read_text(encoding="utf-8"))
            self.assertEqual(len(receipt["outputs"]), 4)
            for fname, meta in receipt["outputs"].items():
                p = out / fname
                self.assertTrue(p.is_file(), fname)
                self.assertEqual(p.stat().st_size, meta["bytes"])
                self.assertEqual(mod.digest(p), meta["sha256"])


if __name__ == "__main__":
    unittest.main()
