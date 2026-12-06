#!/usr/bin/env python3
"""Read-only verification tests for the 2026-12-06 GSE199013 iris signaling extension."""
from __future__ import annotations

import csv
import hashlib
import json
import unittest
from pathlib import Path

ANALYSIS_DIR = Path(__file__).resolve().parent
RUN_DIR = ANALYSIS_DIR / "iris-signaling-extension-run-2026-12-06"
PRIOR_DETECTION = ANALYSIS_DIR / "iris-atlas-run-2026-10-17" / "target_detection.csv"
SCRIPT_PATH = ANALYSIS_DIR / "check_iris_signaling_extension.py"

EXPECTED_PANEL = [
    "TYR", "OCA2", "MITF", "MLANA",
    "MC1R", "POMC", "ASIP", "MGRN1", "MRAP2",
    "KIT", "KITLG", "EDNRB", "EDN1", "PTGFR", "PTGER2", "ADRB2",
]


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


class IrisSignalingExtensionTest(unittest.TestCase):
    def test_receipt_hashes_and_script_pin(self) -> None:
        receipt = json.loads((RUN_DIR / "receipt.json").read_text(encoding="utf-8"))
        self.assertEqual(receipt["script_sha256"], sha256_file(SCRIPT_PATH))
        self.assertEqual(
            receipt["input_sha256"],
            "dc50696b177eb47b5bc5160df69a3ab74aba60dc6a402ad6ebca0e5057c5ec4c",
        )
        self.assertFalse(receipt["biological_efficacy_established"])
        self.assertFalse(receipt["human_intervention_authorized"])
        outputs = receipt["outputs"]
        self.assertGreaterEqual(len(outputs), 6)
        for filename, meta in outputs.items():
            fpath = RUN_DIR / filename
            self.assertTrue(fpath.is_file(), f"Missing output file {filename}")
            self.assertEqual(fpath.stat().st_size, meta["bytes"], f"Size mismatch for {filename}")
            self.assertEqual(sha256_file(fpath), meta["sha256"], f"SHA-256 mismatch for {filename}")

    def test_summary_invariants_and_guardrails(self) -> None:
        summary = json.loads((RUN_DIR / "summary.json").read_text(encoding="utf-8"))
        self.assertEqual(summary["source_accession"], "GSE199013")
        self.assertEqual(summary["n_primary_nuclei_analyzed"], 57422)
        self.assertEqual(summary["n_nonprimary_excluded"], 0)
        self.assertEqual(sum(summary["cell_type_counts"].values()), 57422)
        self.assertEqual(sum(summary["source_donor_label_counts"].values()), 57422)
        self.assertEqual([g["gene"] for g in summary["fixed_panel"]], EXPECTED_PANEL)
        self.assertTrue(summary["anchor_reproducibility_check"]["exact_match"])
        self.assertFalse(summary["biological_efficacy_established"])
        self.assertFalse(summary["human_intervention_authorized"])
        self.assertEqual(summary["scientific_review"], "not_established_by_this_tool")
        self.assertIn("overlap", summary["independence"].lower())

    def test_anchor_genes_match_pinned_2026_10_17_run_exactly(self) -> None:
        def load_cell_type_map(path: Path) -> dict[tuple[str, str], tuple[int, int, int]]:
            out: dict[tuple[str, str], tuple[int, int, int]] = {}
            with path.open(encoding="utf-8", newline="") as fh:
                for row in csv.DictReader(fh):
                    if row["aggregation"] == "cell_type":
                        out[(row["author_cell_type"], row["gene"])] = (
                            int(row["n_nuclei"]),
                            int(row["n_detected"]),
                            int(row["selected_raw_count_sum"]),
                        )
            return out

        prior_map = load_cell_type_map(PRIOR_DETECTION)
        cur_map = load_cell_type_map(RUN_DIR / "signaling_detection.csv")
        checked = 0
        for (ct, gene), vals in prior_map.items():
            if gene in {"TYR", "OCA2", "MITF", "MLANA"}:
                self.assertIn((ct, gene), cur_map)
                self.assertEqual(cur_map[(ct, gene)], vals, f"Anchor mismatch for {ct}/{gene}")
                checked += 1
        self.assertEqual(checked, 36)

    def test_codetection_bounds_and_denominators(self) -> None:
        with (RUN_DIR / "signaling_codetection.csv").open(encoding="utf-8", newline="") as fh:
            rows = list(csv.DictReader(fh))
        self.assertGreater(len(rows), 0)
        for row in rows:
            n_nuc = int(row["n_nuclei"])
            n_a = int(row["n_anchor_detected"])
            n_p = int(row["n_partner_detected"])
            n_both = int(row["n_both_detected"])
            self.assertGreaterEqual(n_both, 0)
            self.assertLessEqual(n_both, min(n_a, n_p))
            self.assertLessEqual(n_a, n_nuc)
            self.assertLessEqual(n_p, n_nuc)
            self.assertAlmostEqual(float(row["both_detected_fraction"]), n_both / n_nuc, places=9)


if __name__ == "__main__":
    unittest.main()
