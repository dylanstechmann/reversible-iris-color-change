"""Unit tests verifying additive G0b gate criteria against unmodified evaluate_gates.py."""
from __future__ import annotations

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ANALYSIS_DIR = Path(__file__).resolve().parent
CRITERIA_PATH = ANALYSIS_DIR / "g0b_gate_criteria.json"
EVALUATOR_PATH = ANALYSIS_DIR / "evaluate_gates.py"
FIXTURES_DIR = ANALYSIS_DIR / "g0b-gate-fixtures"


class G0bGateCriteriaTests(unittest.TestCase):
    def _run_evaluator(self, fixture_name: str, out_dir: Path) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            [
                sys.executable,
                "-B",
                str(EVALUATOR_PATH),
                "--report",
                str(FIXTURES_DIR / fixture_name),
                "--criteria",
                str(CRITERIA_PATH),
                "--out",
                str(out_dir),
            ],
            capture_output=True,
            text=True,
            check=False,
        )

    def test_pass_all_synthetic_fixture_evaluates_19_of_19_pass(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            out_dir = Path(tmp) / "out"
            proc = self._run_evaluator("pass_all_synthetic", out_dir)
            self.assertEqual(proc.returncode, 0, msg=proc.stderr + proc.stdout)
            self.assertIn("Evaluated 19 criteria: 19 pass, 0 fail, 0 not evaluable", proc.stdout)
            ev = json.loads((out_dir / "gate_evaluation.json").read_text(encoding="utf-8"))
            receipt = json.loads((out_dir / "receipt.json").read_text(encoding="utf-8"))
            self.assertEqual(ev["data_kind"], "synthetic")
            self.assertEqual(receipt["data_kind"], "synthetic")
            self.assertEqual(len(ev["gate_evaluations"]), 4)

    def test_fail_slow_unmask_synthetic_fixture_flags_two_failures(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            out_dir = Path(tmp) / "out"
            proc = self._run_evaluator("fail_slow_unmask_synthetic", out_dir)
            self.assertEqual(proc.returncode, 1, msg=proc.stderr + proc.stdout)
            self.assertIn("Evaluated 19 criteria: 17 pass, 2 fail, 0 not evaluable", proc.stdout)
            ev = json.loads((out_dir / "gate_evaluation.json").read_text(encoding="utf-8"))
            g2 = ev["gate_evaluations"]["gate_g0b_2_human_ocular_unmasking"]["results"]
            self.assertEqual(g2["thiamidol_mono4_ethyl_carbonate:c1_free_parent_conversion_60m_pct"]["result"], "fail")
            self.assertEqual(g2["thiamidol_mono4_ethyl_carbonate:c2_enzymatic_over_heat_inactivated_fold"]["result"], "fail")

    def test_fail_species_guard_synthetic_fixture_blocks_rabbit_only(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            out_dir = Path(tmp) / "out"
            proc = self._run_evaluator("fail_species_guard_synthetic", out_dir)
            self.assertEqual(proc.returncode, 1, msg=proc.stderr + proc.stdout)
            self.assertIn("Evaluated 19 criteria: 18 pass, 1 fail, 0 not evaluable", proc.stdout)
            ev = json.loads((out_dir / "gate_evaluation.json").read_text(encoding="utf-8"))
            g3 = ev["gate_evaluations"]["gate_g0b_3_human_isoform_species_guard"]["results"]
            self.assertEqual(g3["c2_human_isoform_confirmed_non_rabbit_aadac"]["result"], "fail")

    def test_malformed_report_fails_closed_before_creating_output(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            bad_dir = Path(tmp) / "bad_fixture"
            bad_dir.mkdir()
            # Copy one valid gate file and remove a required observation field
            src = FIXTURES_DIR / "pass_all_synthetic" / "gate_g0b_3_human_isoform_species_guard.json"
            payload = json.loads(src.read_text(encoding="utf-8"))
            del payload["observations"]["c2_human_isoform_confirmed_non_rabbit_aadac"]
            (bad_dir / src.name).write_text(json.dumps(payload, indent=2), encoding="utf-8")

            out_dir = Path(tmp) / "out"
            proc = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(EVALUATOR_PATH),
                    "--report",
                    str(bad_dir),
                    "--criteria",
                    str(CRITERIA_PATH),
                    "--out",
                    str(out_dir),
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(proc.returncode, 2)
            self.assertFalse(out_dir.exists())


if __name__ == "__main__":
    unittest.main()
