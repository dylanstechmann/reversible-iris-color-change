"""Unit tests for the offline single-file HTML Iris Research Explorer generator."""
from __future__ import annotations

import json
import re
import sys
import tempfile
import unittest
from pathlib import Path

ANALYSIS_DIR = Path(__file__).resolve().parent
if str(ANALYSIS_DIR) not in sys.path:
    sys.path.insert(0, str(ANALYSIS_DIR))

import build_iris_explorer as mod


class IrisExplorerTests(unittest.TestCase):
    def test_explorer_build_is_self_contained_accessible_and_valid(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "explorer.html"
            meta = mod.build_explorer(out)
            html = out.read_text(encoding="utf-8")

            # Strictly offline: no external CDN script/stylesheet/img links
            self.assertNotRegex(html, r'<script[^>]+src=["\']https?://')
            self.assertNotRegex(html, r'<link[^>]+href=["\']https?://')
            self.assertNotRegex(html, r'<img[^>]+src=["\']https?://')

            # Modern Web Guidance accessibility, inline SVG favicon, dark/light mode, and print checks
            self.assertIn('<link rel="icon" type="image/svg+xml" href="data:image/svg+xml,', html)
            self.assertIn('<meta name="color-scheme" content="dark light">', html)
            self.assertIn(':root[data-theme="light"]', html)
            self.assertIn('id="theme-toggle"', html)
            self.assertIn('role="tablist"', html)
            self.assertEqual(len(re.findall(r'<div\s+role="tabpanel"', html)), 5)
            self.assertEqual(len(re.findall(r'aria-controls="panel-', html)), 5)
            self.assertIn('aria-selected="true"', html)
            self.assertIn('aria-live="polite"', html)
            self.assertIn('container-type: inline-size', html)
            self.assertIn('accent-color:', html)
            self.assertIn('@media print', html)

            # Wave 4-6 interactive controls: archetype overlay, zero-backend exports, URL hash, reset, Wave 5 LHS/PRCC, Wave 6 stress
            self.assertIn('id="pk-compare"', html)
            self.assertIn('id="pk-direct"', html)
            self.assertIn('id="export-pk-json"', html)
            self.assertIn('id="export-gse-csv"', html)
            self.assertIn('id="export-chem-csv"', html)
            self.assertIn('id="export-uncertainty-csv"', html)
            self.assertIn('id="export-stress-csv"', html)
            self.assertIn('id="unc-baseline"', html)
            self.assertIn('id="unc-regimen"', html)
            self.assertIn('id="unc-sort"', html)
            self.assertIn('id="stress-view"', html)
            self.assertIn('id="stress-baseline"', html)
            self.assertIn('id="stress-scenario"', html)
            self.assertIn('iris-wave6-stress-${suffix}.csv', html)
            self.assertIn('const fmtRec =', html)
            self.assertIn('id="copy-link-btn"', html)
            self.assertIn('id="reset-btn"', html)
            self.assertIn('loadStateFromHash()', html)
            self.assertIn('Copy Prompt', html)
            self.assertIn('Synthetic prior LHS sensitivity only', html)
            self.assertIn('Hypothetical structural stress test only', html)
            # Stiffness-safe substeps for C=100 melanin binding (fixes Euler overshoot)
            self.assertIn('25.0 * C', html)

            # Embedded DATA JSON parses cleanly and contains real Wave 1-5 records
            m = re.search(r"const DATA = (\{.*?\});\n", html)
            self.assertIsNotNone(m)
            data = json.loads(m.group(1).replace("<\\/", "</"))
            self.assertEqual(len(data["optics"]["wavelengths_nm"]), 31)
            self.assertEqual(len(data["coupled_trajectories"]), 12)
            self.assertGreaterEqual(len(data["gse_genes"]), 55)
            self.assertGreaterEqual(len(data["compounds"]), 30)
            self.assertEqual(len(data["herc2"]["abe"]), 5)
            self.assertGreaterEqual(len(data["structures"]), 9)
            self.assertGreater(meta["bytes"], 20000)

            # Wave 5 uncertainty & PRCC sensitivity assertions
            unc = data["uncertainty"]
            self.assertEqual(unc["sample_count_per_regimen"], 128)
            self.assertEqual(unc["evaluation_row_count"], 512)
            self.assertEqual(len(unc["regime_quantiles"]), 4)
            self.assertEqual(len(unc["sensitivity_prcc"]), 84)
            for q_row in unc["regime_quantiles"]:
                self.assertIn("recovery_50pct_evaluable_count", q_row)
                self.assertIn("recovery_50pct_censored_fraction", q_row)
                self.assertGreaterEqual(q_row["recovery_50pct_evaluable_count"], 0)
            cat_khyd = [
                r for r in unc["sensitivity_prcc"]
                if r["regimen_id"] == "cationic_depot_plus_disposal" and r["parameter"] == "hydrolysis_to_aqueous_ratio"
            ]
            self.assertEqual(len(cat_khyd), 6)
            for r in cat_khyd:
                self.assertIsNone(r["prcc"])
                self.assertEqual(r["status"], "undefined_zero_variance")

            # Wave 6 structural-model & regimen stress assertions
            stress = data["structural_stress"]
            self.assertEqual(stress["ode_solve_count"], 43)
            self.assertEqual(len(stress["pulsed_dosing_sweep"]), 40)
            self.assertEqual(len(stress["recycling_q_sweep"]), 40)
            self.assertEqual(len(stress["optical_pathway_stress"]), 36)
            self.assertLess(stress["max_relative_mass_residual"], 1e-8)
            self.assertLess(stress["max_c0_q_invariance_drift"], 1e-10)

    def test_wave7_corrected_comparator_subpanel(self) -> None:
        payload = mod.collect_explorer_payload()
        rec = payload["chemistry_reconciliation"]
        self.assertEqual(rec["reference_count"], 11)
        self.assertEqual(rec["library_structure_count"], 29)
        self.assertEqual(rec["followup_structure_count"], 22)
        self.assertEqual(rec["changed_metric_count"], 12)
        self.assertEqual(len(rec["changed"]), 12)
        by_key = {(r["id"], r["metric"]): r for r in rec["changed"]}
        self.assertEqual(by_key[("dipivefrin_ref", "nearest_mst_ref")]["recomputed_value"], "nadolol")
        self.assertEqual(by_key[("kt939_bis_pivalate", "nearest_mst_ref")]["recomputed_value"], "timolol")
        self.assertEqual(by_key[("kt939", "heavy_atoms")]["recomputed_value"], "21.000000")
        self.assertEqual(by_key[("kt939_diacetate", "heavy_atoms")]["recomputed_value"], "27.000000")

        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "explorer.html"
            mod.build_explorer(out)
            html = out.read_text(encoding="utf-8")
            self.assertIn('id="chem-reconcile-section"', html)
            self.assertIn('id="chem-reconcile-tbody"', html)
            self.assertIn("function renderChemReconcile()", html)
            self.assertIn("renderChemReconcile();", html)

    def test_committed_docs_explorer_matches_fresh_build(self) -> None:
        committed = mod.DEFAULT_OUT
        if not committed.is_file():
            self.skipTest("docs/iris-research-explorer.html not built yet")
        with tempfile.TemporaryDirectory() as tmp:
            fresh = Path(tmp) / "fresh.html"
            m1 = mod.build_explorer(fresh)
            self.assertEqual(committed.read_bytes(), fresh.read_bytes())
            self.assertEqual(committed.stat().st_size, m1["bytes"])


if __name__ == "__main__":
    unittest.main()
