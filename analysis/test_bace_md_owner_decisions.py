#!/usr/bin/env python3
"""Stdlib-only focused unit and adversarial tests for Work Package A owner decisions."""
from __future__ import annotations

import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from analysis import verify_bace_md_owner_decisions as verifier


REPO_ROOT = Path(__file__).resolve().parents[1]
DOSSIER = REPO_ROOT / verifier.DEFAULT_DOSSIER_REL


class BaceMdOwnerDecisionsTests(unittest.TestCase):
    def test_committed_decision_record_verifies_offline(self) -> None:
        res = verifier.verify_dossier(REPO_ROOT, DOSSIER, verifier.EXPECTED_DECISION_SHA256, check_upstream=True)
        self.assertTrue(res["ok"], msg=res["errors"])
        self.assertEqual(res["case_count"], 11)
        self.assertEqual(res["decision_sha256"], verifier.EXPECTED_DECISION_SHA256)

    def test_self_test_catches_all_semantic_mutations(self) -> None:
        res = verifier.run_self_test(REPO_ROOT, DOSSIER)
        self.assertTrue(res["ok"], msg=res)
        self.assertGreaterEqual(res["total_cases"], 12)
        self.assertEqual(res["cases_passed"], res["total_cases"])

    def test_rejects_symlink_dossier_and_duplicate_json_keys(self) -> None:
        with tempfile.TemporaryDirectory(prefix="wpa-sym-") as tmp:
            tmp_path = Path(tmp)
            alias = tmp_path / "alias"
            alias.symlink_to(DOSSIER, target_is_directory=True)
            res = verifier.verify_dossier(REPO_ROOT, alias, verifier.EXPECTED_DECISION_SHA256, check_upstream=False)
            self.assertFalse(res["ok"])
            self.assertIn("ARCHIVE_INVALID", res["error_codes"])

            copy_dir = tmp_path / "dup"
            shutil.copytree(DOSSIER, copy_dir)
            raw = b'{"a": 1, "a": 2}\n'
            (copy_dir / "decision_record.json").write_bytes(raw)
            dup_res = verifier.verify_dossier(REPO_ROOT, copy_dir, verifier._sha256_bytes(raw), check_upstream=False)
            self.assertFalse(dup_res["ok"])
            self.assertIn("JSON_INVALID", dup_res["error_codes"])

    def test_cli_stdlib_only_paths(self) -> None:
        script = str(REPO_ROOT / "analysis" / "verify_bace_md_owner_decisions.py")
        ok_proc = subprocess.run(
            [sys.executable, "-B", "-S", script, "--offline", "--decision-sha256", verifier.EXPECTED_DECISION_SHA256, "--json"],
            cwd=REPO_ROOT, capture_output=True, text=True, check=False, timeout=60,
        )
        self.assertEqual(ok_proc.returncode, 0, msg=ok_proc.stderr + ok_proc.stdout)
        self.assertTrue(json.loads(ok_proc.stdout)["ok"])

        nopin = subprocess.run(
            [sys.executable, "-B", "-S", script, "--offline"],
            cwd=REPO_ROOT, capture_output=True, text=True, check=False, timeout=60,
        )
        self.assertEqual(nopin.returncode, 2)

        bad = subprocess.run(
            [sys.executable, "-B", "-S", script, "--offline", "--decision-sha256", "0" * 64, "--json"],
            cwd=REPO_ROOT, capture_output=True, text=True, check=False, timeout=60,
        )
        self.assertEqual(bad.returncode, 1)
        self.assertIn("DECISION_HASH_MISMATCH", json.loads(bad.stdout)["error_codes"])


if __name__ == "__main__":
    unittest.main()
