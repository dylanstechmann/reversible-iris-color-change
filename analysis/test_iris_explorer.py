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

            # Modern Web Guidance accessibility, dark/light mode, and print checks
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

            # Wave 4 interactive controls: archetype overlay, zero-backend exports, URL hash, reset
            self.assertIn('id="pk-compare"', html)
            self.assertIn('id="export-pk-json"', html)
            self.assertIn('id="export-gse-csv"', html)
            self.assertIn('id="export-chem-csv"', html)
            self.assertIn('id="copy-link-btn"', html)
            self.assertIn('id="reset-btn"', html)
            self.assertIn('loadStateFromHash()', html)
            self.assertIn('Copy Prompt', html)

            # Embedded DATA JSON parses cleanly and contains real Wave 1-3 records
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
