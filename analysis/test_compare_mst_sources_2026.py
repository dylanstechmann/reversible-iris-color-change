"""Tests for the 2020-vs-2026 MST cross-source benchmark."""
from __future__ import annotations

import hashlib
import json
import math
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ANALYSIS = Path(__file__).resolve().parent
REPO = ANALYSIS.parent
RUN = ANALYSIS / "mst-cross-source-run-2026-12-11"
SCRIPT = ANALYSIS / "compare_mst_sources_2026.py"
ASSUMPTIONS = ANALYSIS / "mst-cross-source-2026-assumptions.json"
sys.path.insert(0, str(ANALYSIS))

import compare_mst_sources_2026 as m  # noqa: E402
from pypdf import PdfReader  # noqa: E402

CONFIG = json.loads(ASSUMPTIONS.read_text(encoding="utf-8"))
PDF = REPO / CONFIG["source_2026"]["pdf_cache_file"]
PIN = REPO / CONFIG["source_2026"]["source_pin_file"]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


class ParserTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        reader = PdfReader(str(PDF))
        cls.page2 = reader.pages[5].extract_text()
        cls.page3 = reader.pages[6].extract_text()
        cls.t2 = m.parse_table_2(cls.page2, CONFIG)
        cls.t3 = m.parse_table_3(cls.page3, CONFIG)

    def test_source_rows_and_counts(self):
        self.assertEqual(len(self.t2), 10)
        self.assertEqual(len(self.t3), 9)
        self.assertEqual(len({row["compound"] for row in self.t2}), 9)
        m.validate_extraction(self.t2, self.t3, CONFIG)

    def test_fail_closed_on_short_table(self):
        with self.assertRaises(ValueError):
            m.validate_extraction(self.t2[:-1], self.t3, CONFIG)
        with self.assertRaises(ValueError):
            m.validate_extraction(self.t2, self.t3[:-1], CONFIG)

    def test_fail_closed_on_missing_probe(self):
        broken = [dict(row) for row in self.t3]
        broken[-2]["compound"] = "atropine_typo"
        with self.assertRaises(ValueError):
            m.validate_extraction(self.t2, broken, CONFIG)

    def test_fail_closed_on_changed_value(self):
        broken = [dict(row) for row in self.t2]
        broken[0]["runs"] = [(6.49, 5.13), (5.70, 4.48), (12.5, 5.22)]
        with self.assertRaises(ValueError):
            m.validate_extraction(broken, self.t3, CONFIG)

    def test_run_3_exclusion(self):
        row = next(row for row in self.t2 if row["compound"] == "penicillin_g")
        self.assertIsNone(row["runs"][2])
        self.assertEqual(row["stars"], "*")
        self.assertEqual([r["mode"] for r in self.t2 if r["compound"] == "papaverine"], ["MST", "IF"])
        report = (RUN / "source_table_2.csv").read_text(encoding="utf-8")
        self.assertIn("penicillin_g,Penicillin G,MST,0.5-1.5,43.9,23.8,22.3,17.9,,,True,True", report)

    def test_methotrexate_na(self):
        row = next(row for row in self.t3 if row["compound"] == "methotrexate")
        self.assertTrue(row["na"])
        self.assertIsNone(row["kd_uM"])
        self.assertIsNone(row["p"])
        self.assertEqual(row["classification"], "Low / non-binder")
        table = (RUN / "source_table_3.csv").read_text(encoding="utf-8")
        self.assertIn('methotrexate,Methotrexate,,,"Low / non-binder1,3,5",low', table)

    def test_missing_mst_row_fails(self):
        reference = json.loads((REPO / CONFIG["source_2020"]["inputs_file"]).read_text(encoding="utf-8"))["reference_2020"]
        broken = [dict(row) for row in self.t2 if not (row["compound"] == "papaverine" and row["mode"] == "MST")]
        with self.assertRaisesRegex(ValueError, "No MST Table 2 row for shared compound 'papaverine'"):
            m.build_pairs(broken, self.t3, reference, CONFIG["expected"], 1.5)

    def test_missing_footnote_rows_fail(self):
        with self.assertRaisesRegex(ValueError, "No Table 2 row for 'penicillin_g' \\(MST\\)"):
            m.source_footnote([], "penicillin_g", "Table 2", "MST")
        with self.assertRaisesRegex(ValueError, "No Table 3 row for 'methotrexate'"):
            m.source_footnote([], "methotrexate", "Table 3")

    def test_missing_sensitivity_pair_fails(self):
        with self.assertRaisesRegex(ValueError, "No non-primary"):
            m.papaverine_sensitivity([{"role": "primary", "ratio_2026_over_2020": 1.0}])

    def test_threshold_from_assumptions_flips_verdict(self):
        self.assertEqual(m.verdict(1.6, 1.5), "2026_higher_kd_weaker")
        self.assertEqual(m.verdict(1.6, 2.0), "concordant_within_1.5x")
        self.assertEqual(m.verdict(0.6, 1.5), "2026_lower_kd_stronger")
        reference = json.loads((REPO / CONFIG["source_2020"]["inputs_file"]).read_text(encoding="utf-8"))["reference_2020"]
        primary = lambda threshold: [row["verdict"] for row in
                                     m.build_pairs(self.t2, self.t3, reference, CONFIG["expected"], threshold)
                                     if row["role"] == "primary"]
        self.assertNotEqual(primary(1.5), primary(3.0))
        self.assertEqual(primary(1.5), [row["verdict"] for row in
                                        m.build_pairs(self.t2, self.t3, reference, CONFIG["expected"], 1.5)
                                        if row["role"] == "primary"])

    def test_ratio_math(self):
        self.assertAlmostEqual(34.24 / 3.2, 10.7)
        self.assertAlmostEqual(math.log2(34.24 / 3.2), 3.4195388915137843)
        pairs = [0.3506896551724138, 10.7, 1.9060714285714284, 1.9737500000000001, 0.8140350877192982]
        self.assertAlmostEqual(m.geometric_mean(pairs), 1.6295820582176261)
        ba = m.bland_altman([math.log2(value) for value in pairs], 1.96)
        self.assertAlmostEqual(ba["bias_log2"], sum(math.log2(v) for v in pairs) / 5)
        self.assertAlmostEqual(ba["lower_log2"], ba["bias_log2"] - 1.96 * ba["sd_log2"])


class ConfigValidationTests(unittest.TestCase):
    def test_shared_count_mismatch_fails(self):
        config = json.loads(json.dumps(CONFIG))
        config["expected"]["shared_count"] = 4
        self.assertEqual(len(config["expected"]["shared_ids"]), 5)
        with self.assertRaisesRegex(ValueError, "shared_count=4 .* 5 IDs"):
            m.validate_config(config)

    def test_only_2026_count_mismatch_fails(self):
        config = json.loads(json.dumps(CONFIG))
        config["expected"]["only_2026_count"] = 4
        with self.assertRaisesRegex(ValueError, "only_2026_count=4 .* 3 IDs"):
            m.validate_config(config)

    def test_bool_count_rejected(self):
        config = json.loads(json.dumps(CONFIG))
        config["expected"]["shared_count"] = True
        with self.assertRaisesRegex(ValueError, "non-bool integer"):
            m.validate_config(config)

    def test_invalid_threshold_rejected(self):
        for bad in (0, -1, True, "1.5"):
            config = json.loads(json.dumps(CONFIG))
            config["statistics"]["verdict_ratio_threshold"] = bad
            with self.assertRaisesRegex(ValueError, "verdict_ratio_threshold"):
                m.validate_config(config)


class DerivedFieldTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.t2 = [{"compound": "penicillin_g", "mode": "MST", "time_window_s": "0.5-1.5",
                   "runs": [(43.9, 23.8), (22.3, 17.9), None]},
                  {"compound": "atropine", "mode": "MST", "time_window_s": "0.5-1.5",
                   "runs": [(923, 726), (587, 235), (645, 386)]}]

    def test_variability_flags_the_excluded_compound_not_a_literal(self):
        rows = m.variability(self.t2, {"penicillin_g"})
        self.assertEqual({row["compound_id"] for row in rows if row["run_3_excluded"]}, {"penicillin_g"})
        shifted = [{"compound": row["compound"], "mode": row["mode"],
                    "time_window_s": row["time_window_s"], "runs": list(row["runs"])} for row in self.t2]
        shifted[1]["runs"][2] = None
        rows = m.variability(shifted, {"atropine"})
        self.assertEqual({row["compound_id"] for row in rows if row["run_3_excluded"]}, {"atropine"})

    def test_write_csv_rejects_empty_rows(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaisesRegex(ValueError, "No rows to write"):
                m.write_csv(Path(tmp) / "empty.csv", [])


class CiAndClassTests(unittest.TestCase):
    def test_interval_overlap(self):
        self.assertTrue(m.overlaps((1.0, 2.0), (2.0, 3.0)))
        self.assertTrue(m.overlaps((1.0, 5.0), (4.0, 9.0)))
        self.assertFalse(m.overlaps((1.0, 2.0), (2.1, 3.0)))
        self.assertEqual(m.interval(3.2, 7.6), (0.0, 10.8))

    def test_penicillin_and_atropine_overlap_semantics(self):
        import csv
        with (RUN / "shared_pairs.csv").open(newline="", encoding="utf-8") as handle:
            rows = {row["compound_id"]: row for row in csv.DictReader(handle) if row["role"] == "primary"}
        self.assertEqual(rows["penicillin_g"]["ci_overlap_any_run"], "True")
        self.assertEqual(rows["penicillin_g"]["ci_overlap_all_runs"], "False")
        self.assertEqual(rows["atropine"]["ci_overlap_all_runs"], "True")

    def test_class_mapping(self):
        self.assertEqual(m.map_class("extreme")[0], "high")
        self.assertEqual(m.map_class("High / intermediate binder3")[0], "high")
        self.assertEqual(m.map_class("Intermediate binder1")[0], "intermediate")
        self.assertEqual(m.map_class("Low / non-binder1,3,5")[0], "low")
        with self.assertRaises(ValueError):
            m.map_class("Unknown")

    def test_bootstrap_determinism(self):
        values = [0.3507, 10.7, 1.906, 1.9738, 0.814]
        first = m.bootstrap(values, m.geometric_mean, 20261211, 500)
        second = m.bootstrap(values, m.geometric_mean, 20261211, 500)
        self.assertEqual(first, second)
        other = m.bootstrap(values, m.geometric_mean, 20261212, 500)
        self.assertNotEqual((first["lower"], first["upper"]), (other["lower"], other["upper"]))
        pairs = list(zip([29, 3.2, 28, 80, 912], [10.17, 34.24, 53.37, 157.9, 742.4]))
        rho_a = m.bootstrap(pairs, lambda s: m.spearman([p[0] for p in s], [p[1] for p in s]), 7, 200)
        rho_b = m.bootstrap(pairs, lambda s: m.spearman([p[0] for p in s], [p[1] for p in s]), 7, 200)
        self.assertEqual(rho_a, rho_b)


class RunTests(unittest.TestCase):
    def test_fresh_output_refusal_and_determinism(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "run"
            env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
            first = subprocess.run([sys.executable, str(SCRIPT), "--out", str(out)], env=env,
                                   capture_output=True, text=True)
            self.assertEqual(first.returncode, 0, first.stderr)
            before = {path.name: sha(path) for path in out.iterdir()}
            second = subprocess.run([sys.executable, str(SCRIPT), "--out", str(out)], env=env,
                                    capture_output=True, text=True)
            self.assertEqual(second.returncode, 2)
            self.assertIn("already exists", second.stderr)
            self.assertEqual(before, {path.name: sha(path) for path in out.iterdir()})
            for name, expected in before.items():
                if name != "receipt.json":
                    self.assertEqual(expected, sha(RUN / name), name)

    def test_receipt_completeness(self):
        receipt = json.loads((RUN / "receipt.json").read_text(encoding="utf-8"))
        for key in ("schema", "created_utc", "script", "script_sha256", "assumptions_file",
                    "assumptions_sha256", "inputs", "sources", "counts", "seed",
                    "bootstrap_resamples", "python_version", "rdkit_version", "pypdf_version", "outputs"):
            self.assertIn(key, receipt)
        self.assertEqual(receipt["schema"], m.RECEIPT_SCHEMA)
        self.assertEqual(receipt["script"], "analysis/compare_mst_sources_2026.py")
        self.assertEqual(receipt["script_sha256"], sha(SCRIPT))
        self.assertEqual(receipt["assumptions_sha256"], sha(ASSUMPTIONS))
        self.assertEqual(receipt["seed"], 20261211)
        self.assertEqual(receipt["bootstrap_resamples"], 10000)
        self.assertEqual(len(receipt["sources"]["pubchem"]), 3)
        self.assertEqual(receipt["sources"]["pdf"]["sha256"], sha(PDF))
        self.assertEqual(receipt["sources"]["pdf"]["licence"], "CC BY 4.0")
        self.assertEqual(receipt["sources"]["source_pin"]["sha256"], sha(PIN))
        files = {path.name for path in RUN.iterdir() if path.is_file()} - {"receipt.json"}
        self.assertEqual(set(receipt["outputs"]), files)
        for name, spec in receipt["outputs"].items():
            self.assertEqual(spec["sha256"], sha(RUN / name))
            self.assertEqual(spec["bytes"], (RUN / name).stat().st_size)
        self.assertEqual(receipt["counts"]["shared_pairs"], 5)

    def test_summary_and_neighbours(self):
        summary = json.loads((RUN / "summary.json").read_text(encoding="utf-8"))
        self.assertEqual(summary["counts"]["probes"], 9)
        self.assertEqual(summary["counts"]["shared_pairs"], 5)
        self.assertEqual(summary["counts"]["only_2026"], 3)
        self.assertEqual(summary["counts"]["neighbour_structures"], 14)
        self.assertEqual(summary["statistics"]["n_compounds"], 5)
        self.assertEqual(summary["statistics"]["ci_overlap_count_any_run"], 5)
        self.assertEqual(summary["classification"]["agreement_count"], 5)
        self.assertEqual(summary["classification"]["confusion_matrix_2020_rows_2026_cols"]["high"]["high"], 4)
        self.assertEqual(summary["classification"]["confusion_matrix_2020_rows_2026_cols"]["intermediate"]["intermediate"], 1)
        self.assertEqual(summary["counts"]["run_3_excluded"], 1)
        self.assertEqual(summary["papaverine_modes_preserved"], ["MST", "IF"])
        self.assertEqual(summary["classification"]["n"], 5)
        self.assertEqual(summary["direction_counts"]["2026_higher_kd_weaker"], 3)
        self.assertIn("independent method lineage", " ".join(summary["limits"]).lower())
        import csv
        with (RUN / "nearest_neighbors_14.csv").open(newline="", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual(len(rows), 42)
        self.assertEqual({row["role"] for row in rows}, {"reference_2020", "only_2026"})
        changed = {row["compound_id"] for row in rows if row["nearest_changed_by_2026_addition"] == "True"}
        self.assertEqual(changed, {"nadolol"})


if __name__ == "__main__":
    unittest.main()
