#!/usr/bin/env python3
"""Regression tests for the general legacy-receipt checker in verify_artifacts.

The no-argument check() path verifies the pinned legacy run receipts and their
recorded artifact bytes. These tests pin that a duplicate JSON field anywhere in
a legacy receipt (top level or nested) fails closed instead of being silently
last-wins parsed, and that the archive remains byte-unchanged while still verifying
129 selected artifacts with matching analysis-script hashes after the Wave 8
additive MST cross-source pin checks extend the verifier.

All run data are synthetic. These are software archive-integrity checks, not
scientific or clinical validation.
"""
from __future__ import annotations

import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import verify_artifacts  # noqa: E402
from verify_artifacts import check, load_unique_json  # noqa: E402

LEGACY_RUN = "feasibility-run-2026-10-17"
LEGACY_RECEIPT = ROOT / LEGACY_RUN / "receipt.json"
EXPECTED_SELECTED_ARTIFACTS = 129


class GeneralCheckDuplicateFieldTests(unittest.TestCase):
    def _check_with_mutated_receipt(self, replacements):
        """Copy one legacy receipt into a temp root, inject duplicates, run check()."""
        with tempfile.TemporaryDirectory() as tmp:
            temp_root = Path(tmp)
            run_dir = temp_root / LEGACY_RUN
            run_dir.mkdir(parents=True)
            receipt_path = run_dir / "receipt.json"
            shutil.copy2(LEGACY_RECEIPT, receipt_path)
            original = receipt_path.read_bytes()
            mutated = original
            for old, new in replacements:
                mutated = mutated.replace(old, new, 1)
            self.assertNotEqual(original, mutated, "duplicate injection must change the bytes")
            receipt_path.write_bytes(mutated)
            with mock.patch.object(verify_artifacts, "ROOT", temp_root):
                with self.assertRaisesRegex(ValueError, "Duplicate archive JSON field"):
                    check()

    def test_top_level_duplicate_field_fails_closed(self):
        self._check_with_mutated_receipt([
            (b'"scenario_count": 720', b'"scenario_count": 720, "scenario_count": 1'),
        ])

    def test_nested_duplicate_field_fails_closed_at_any_depth(self):
        # "bytes" sits inside outputs["MODEL_REPORT.md"], nested below the receipt root.
        self._check_with_mutated_receipt([
            (b'"bytes": 1500', b'"bytes": 1500, "bytes": 1500'),
        ])

    def test_load_unique_json_rejects_deep_duplicates_directly(self):
        with self.assertRaisesRegex(ValueError, "Duplicate archive JSON field: bytes"):
            load_unique_json(b'{"outer": {"inner": {"bytes": 1, "bytes": 2}}}')

    def test_untouched_archive_still_verifies_129_selected_artifacts(self):
        output = subprocess.check_output(
            [sys.executable, "-B", str(ROOT / "verify_artifacts.py")],
            cwd=str(ROOT),
            text=True,
        )
        report = json.loads(output)
        self.assertEqual(report["selected_artifacts_verified"], EXPECTED_SELECTED_ARTIFACTS)
        self.assertIs(report["analysis_scripts_match_receipts"], True)


if __name__ == "__main__":
    unittest.main()
