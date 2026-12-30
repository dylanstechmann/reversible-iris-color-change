#!/usr/bin/env python3
"""Stdlib-only unit and adversarial tests for Wave 32 local CPU MD smoke verifier."""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from analysis import verify_bace_wave32_cpu_smoke as verifier

REPO_ROOT = Path(__file__).resolve().parents[1]
DOSSIER_DIR = REPO_ROOT / "analysis/bace-wave32-cpu-smoke-run-2026-12-29"
MANIFEST_PATH = DOSSIER_DIR / "smoke_manifest.json"


class Wave32SmokeVerifierTests(unittest.TestCase):
    def _current_manifest_sha(self) -> str:
        return hashlib.sha256(MANIFEST_PATH.read_bytes()).hexdigest()

    def test_committed_dossier_passes(self) -> None:
        pin = self._current_manifest_sha()
        res = verifier.verify_dossier(REPO_ROOT, DOSSIER_DIR, pin, check_upstream=True)
        self.assertTrue(res["ok"], res)
        self.assertEqual(res["cases_total"], 11)
        self.assertEqual(res["errors"], [])

    def test_self_test_catches_all_20_mutations(self) -> None:
        res = verifier.run_self_test(REPO_ROOT, DOSSIER_DIR)
        self.assertTrue(res["ok"], res)
        self.assertEqual(res["total_cases"], 20)
        self.assertEqual(res["cases_passed"], 20)

    def test_symlink_member_rejected(self) -> None:
        with tempfile.TemporaryDirectory(prefix="w32-symlink-") as tmp:
            copy_dir = Path(tmp) / "dossier"
            shutil.copytree(DOSSIER_DIR, copy_dir)
            target = copy_dir / "report.md"
            real_copy = Path(tmp) / "real_report.md"
            shutil.move(str(target), str(real_copy))
            os.symlink(real_copy, target)
            pin = self._current_manifest_sha()
            res = verifier.verify_dossier(REPO_ROOT, copy_dir, pin, check_upstream=False)
            self.assertFalse(res["ok"])
            self.assertIn("NONREGULAR_MEMBER", res["error_codes"])

    def test_cli_requires_pin_in_production_mode(self) -> None:
        proc = subprocess.run(
            [sys.executable, "-B", "-S", str(REPO_ROOT / "analysis/verify_bace_wave32_cpu_smoke.py"), "--offline"],
            capture_output=True,
            text=True,
            timeout=60,
        )
        self.assertEqual(proc.returncode, 2)
        self.assertIn("--manifest-sha256", proc.stderr)

    def test_cli_offline_stdlib_passes(self) -> None:
        pin = self._current_manifest_sha()
        proc = subprocess.run(
            [
                sys.executable,
                "-B",
                "-S",
                str(REPO_ROOT / "analysis/verify_bace_wave32_cpu_smoke.py"),
                "--offline",
                "--manifest-sha256",
                pin,
                "--json",
            ],
            capture_output=True,
            text=True,
            timeout=60,
        )
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        payload = json.loads(proc.stdout)
        self.assertTrue(payload["ok"])
        self.assertEqual(payload["cases_total"], 11)


if __name__ == "__main__":
    unittest.main()
