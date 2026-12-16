"""Unit tests for the unified Wave 1-9 cryptographic receipt verifier."""
from __future__ import annotations

import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ANALYSIS_DIR = Path(__file__).resolve().parent
REPO_ROOT = Path(__file__).resolve().parent.parent
if str(ANALYSIS_DIR) not in sys.path:
    sys.path.insert(0, str(ANALYSIS_DIR))

import verify_wave_receipts as mod


def _write_synthetic_run(
    root: Path,
    run_name: str = "demo-run-2026-12-06",
) -> tuple[Path, Path]:
    analysis_dir = root / "analysis"
    run_dir = analysis_dir / run_name
    run_dir.mkdir(parents=True, exist_ok=True)

    script_path = analysis_dir / "demo_script.py"
    script_path.write_text("print('ok')\n", encoding="utf-8")

    assump_path = analysis_dir / "demo_assumptions.json"
    assump_path.write_text('{"k": 1}\n', encoding="utf-8")

    out_file = run_dir / "summary.json"
    out_file.write_text('{"status": "ok"}\n', encoding="utf-8")

    receipt = {
        "schema": "demo/1",
        "script": "analysis/demo_script.py",
        "script_sha256": hashlib.sha256(script_path.read_bytes()).hexdigest(),
        "assumptions_file": "analysis/demo_assumptions.json",
        "assumptions_sha256": hashlib.sha256(assump_path.read_bytes()).hexdigest(),
        "outputs": {
            "summary.json": {
                "bytes": out_file.stat().st_size,
                "sha256": hashlib.sha256(out_file.read_bytes()).hexdigest(),
            }
        },
    }
    receipt_path = run_dir / "receipt.json"
    receipt_path.write_text(json.dumps(receipt, indent=2), encoding="utf-8")
    return analysis_dir, receipt_path


class WaveReceiptVerifierTests(unittest.TestCase):
    def test_committed_wave_receipts_and_explorer_all_pass(self) -> None:
        result = mod.verify_all_wave_receipts(check_explorer=True)
        self.assertTrue(result["ok"], msg=f"Unexpected errors: {result['errors']}")
        self.assertEqual(result["runs_verified"], 14)
        self.assertEqual(result["outputs_verified"], 85)
        self.assertEqual(result["tracked_input_pins_verified"], 21)
        self.assertIsNotNone(result["explorer"])
        self.assertTrue(result["explorer"]["ok"])

    def test_wave14_additive_receipt_stays_outside_unified_counts(self) -> None:
        receipt_path = REPO_ROOT / "analysis" / "bace-template-feasibility-run-2026-12-16" / "receipt.json"
        receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
        self.assertEqual(receipt["status"], "TEMPLATE_FEASIBILITY_BLOCKED")
        self.assertEqual(receipt["unified_wave_accounting"]["existing_unified_counts_expected"], {"runs": 14, "outputs": 85, "tracked_input_pins": 21})
        self.assertTrue(receipt["unified_wave_accounting"]["additive_template_feasibility_receipt"])
        self.assertFalse(receipt["unified_wave_accounting"]["included_in_unified_numerical_wave_count"])
        result = mod.verify_all_wave_receipts(check_explorer=True)
        self.assertTrue(result["ok"], msg=f"Unexpected errors: {result['errors']}")
        self.assertEqual((result["runs_verified"], result["outputs_verified"], result["tracked_input_pins_verified"]), (14, 85, 21))
        self.assertNotIn("bace-template-feasibility-run-2026-12-16", {row["run"] for row in result["runs"]})

    def test_default_min_runs_requires_all_current_receipts(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            analysis_dir = root / "analysis"
            analysis_dir.mkdir()
            result = mod.verify_all_wave_receipts(analysis_dir=analysis_dir, repo_root=root)
            self.assertFalse(result["ok"])
            self.assertTrue(any("expected at least 14" in error for error in result["errors"]))

    def test_cli_json_mode_succeeds(self) -> None:
        proc = subprocess.run(
            [sys.executable, "-B", str(ANALYSIS_DIR / "verify_wave_receipts.py"), "--check-explorer", "--json"],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr)
        payload = json.loads(proc.stdout)
        self.assertTrue(payload["ok"])
        self.assertEqual(payload["runs_verified"], 14)
        self.assertEqual(payload["outputs_verified"], 85)
        self.assertEqual(payload["tracked_input_pins_verified"], 21)

    def test_fails_closed_on_tampered_output_and_script_drift(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            analysis_dir, receipt_path = _write_synthetic_run(root)

            ok_res = mod.verify_all_wave_receipts(analysis_dir=analysis_dir, repo_root=root, min_runs=1)
            self.assertTrue(ok_res["ok"])

            # 1. Tamper output content (same byte length, different SHA-256)
            out_file = receipt_path.parent / "summary.json"
            out_file.write_text('{"status": "no"}\n', encoding="utf-8")
            bad_hash = mod.verify_all_wave_receipts(analysis_dir=analysis_dir, repo_root=root, min_runs=1)
            self.assertFalse(bad_hash["ok"])
            self.assertTrue(any("sha256 mismatch" in e for e in bad_hash["errors"]))

            # Restore output, tamper script
            out_file.write_text('{"status": "ok"}\n', encoding="utf-8")
            (analysis_dir / "demo_script.py").write_text("print('drifted')\n", encoding="utf-8")
            bad_script = mod.verify_all_wave_receipts(analysis_dir=analysis_dir, repo_root=root, min_runs=1)
            self.assertFalse(bad_script["ok"])
            self.assertTrue(any("script_sha256 mismatch" in e for e in bad_script["errors"]))

    def test_fails_closed_on_missing_output_assumptions_drift_and_path_traversal(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            analysis_dir, receipt_path = _write_synthetic_run(root)

            # Tamper assumptions file
            (analysis_dir / "demo_assumptions.json").write_text('{"k": 2}\n', encoding="utf-8")
            bad_assump = mod.verify_all_wave_receipts(analysis_dir=analysis_dir, repo_root=root, min_runs=1)
            self.assertFalse(bad_assump["ok"])
            self.assertTrue(any("assumptions_sha256 mismatch" in e for e in bad_assump["errors"]))

            # Restore assumptions, delete output
            (analysis_dir / "demo_assumptions.json").write_text('{"k": 1}\n', encoding="utf-8")
            (receipt_path.parent / "summary.json").unlink()
            missing_out = mod.verify_all_wave_receipts(analysis_dir=analysis_dir, repo_root=root, min_runs=1)
            self.assertFalse(missing_out["ok"])
            self.assertTrue(any("missing output file" in e for e in missing_out["errors"]))

            # Path traversal entry in outputs
            data = json.loads(receipt_path.read_text(encoding="utf-8"))
            data["outputs"] = {
                "../demo_assumptions.json": {
                    "bytes": 9,
                    "sha256": hashlib.sha256(b'{"k": 1}\n').hexdigest(),
                }
            }
            receipt_path.write_text(json.dumps(data), encoding="utf-8")
            trav = mod.verify_all_wave_receipts(analysis_dir=analysis_dir, repo_root=root, min_runs=1)
            self.assertFalse(trav["ok"])
            self.assertTrue(any("escapes run directory" in e for e in trav["errors"]))

    def test_fails_closed_on_duplicate_json_keys_and_nonfinite_constants(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            analysis_dir, receipt_path = _write_synthetic_run(root)

            # Duplicate top-level key
            dup_raw = '{"script": "analysis/demo_script.py", "script": "analysis/demo_script.py"}'
            receipt_path.write_text(dup_raw, encoding="utf-8")
            res_dup = mod.verify_all_wave_receipts(analysis_dir=analysis_dir, repo_root=root, min_runs=1)
            self.assertFalse(res_dup["ok"])
            self.assertTrue(any("duplicate JSON key" in e for e in res_dup["errors"]))

            # Non-finite NaN & Infinity constants
            for tok in ("NaN", "Infinity", "-Infinity"):
                nan_raw = f'{{"script": "analysis/demo_script.py", "extra": {tok}}}'
                receipt_path.write_text(nan_raw, encoding="utf-8")
                res_nan = mod.verify_all_wave_receipts(analysis_dir=analysis_dir, repo_root=root, min_runs=1)
                self.assertFalse(res_nan["ok"])
                self.assertTrue(any("non-finite JSON constant" in e for e in res_nan["errors"]))

            # Nested duplicate key
            nested_dup = '{"script": "analysis/demo_script.py", "nested": {"k": 1, "k": 2}}'
            receipt_path.write_text(nested_dup, encoding="utf-8")
            res_ndup = mod.verify_all_wave_receipts(analysis_dir=analysis_dir, repo_root=root, min_runs=1)
            self.assertFalse(res_ndup["ok"])
            self.assertTrue(any("duplicate JSON key" in e for e in res_ndup["errors"]))

    def test_fails_closed_on_half_present_assumptions_pin(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            analysis_dir, receipt_path = _write_synthetic_run(root)
            base_receipt = json.loads(receipt_path.read_text(encoding="utf-8"))

            # assumptions_file without assumptions_sha256 must fail closed
            no_sha = dict(base_receipt)
            no_sha.pop("assumptions_sha256")
            receipt_path.write_text(json.dumps(no_sha), encoding="utf-8")
            res1 = mod.verify_all_wave_receipts(analysis_dir=analysis_dir, repo_root=root, min_runs=1)
            self.assertFalse(res1["ok"])
            self.assertTrue(any("assumptions_file declared without assumptions_sha256" in e for e in res1["errors"]))

            # assumptions_sha256 without assumptions_file (and unmapped in TRACKED_INPUT_PINS) must fail closed
            no_file = dict(base_receipt)
            no_file.pop("assumptions_file")
            receipt_path.write_text(json.dumps(no_file), encoding="utf-8")
            res2 = mod.verify_all_wave_receipts(analysis_dir=analysis_dir, repo_root=root, min_runs=1)
            self.assertFalse(res2["ok"])
            self.assertTrue(any("assumptions_sha256 declared without assumptions_file" in e for e in res2["errors"]))


if __name__ == "__main__":
    unittest.main()
