#!/usr/bin/env python3
"""Unit and CLI regression tests for strata reporting audit and desk receipt export.

All fixture data are synthetic. These tests verify software reporting invariants,
fail-closed rejection paths, deterministic provenance export, and read-only
preservation of pinned artifacts—not scientific or clinical validity.
"""
from __future__ import annotations

import copy
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent
REPO_ROOT = ROOT.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from audit_strata_reporting import (  # noqa: E402
    AUDIT_SCHEMA,
    DEFAULT_FIXTURE,
    FIXTURE_SCHEMA,
    StrataAuditError,
    audit_strata_file,
    audit_strata_fixture,
    load_strict_json,
    sha256_file,
)
from export_desk_receipt import (  # noqa: E402
    CANONICAL_PROJECT_ID,
    DEFAULT_ASSUMPTIONS,
    DEFAULT_EVIDENCE_GAP_MATRIX,
    DEFAULT_PAIRED_WASHOUT_DIR,
    PINNED_EVIDENCE_GAP_MATRIX_SHA256,
    RECEIPT_SCHEMA,
    RECEIPT_SCHEMA_V2,
    DeskReceiptError,
    build_desk_receipt,
    serialize_receipt,
)

EXPECTED_PAIRED_RECEIPT_SHA256 = (
    "1d148ac8e49a084824f42fedce94dfd74e1d621ce5d569e12329999ada575082"
)
EXPECTED_PAIRED_RESULTS_SHA256 = (
    "15b93eb9598093d710c57f0074604968c39dd5fecc1f778e75523a8d2ad3a11d"
)
EXPECTED_DESK_RECEIPT_SHA256 = (
    "6ed9608b6581c7bb5e1265f089d90eabde6b2c53984dbc918bbf127e4c58b662"
)
EXPECTED_DESK_RECEIPT_BYTES = 21957


def load_fixture_copy() -> dict:
    return copy.deepcopy(load_strict_json(DEFAULT_FIXTURE))


class StrataReportingAuditTests(unittest.TestCase):
    def test_valid_fixture_preserves_missing_unevaluable_and_evaluable_per_scenario(self):
        audit = audit_strata_file(DEFAULT_FIXTURE)
        self.assertEqual(audit["schema"], AUDIT_SCHEMA)
        self.assertEqual(audit["source_fixture_schema"], FIXTURE_SCHEMA)
        self.assertIs(audit["synthetic"], True)
        self.assertIs(audit["pooled_statistics_reported"], False)
        self.assertIs(audit["wilson_intervals_reported"], False)
        self.assertIs(audit["isotope_readout_retained"], True)
        self.assertEqual(audit["isotope_readout_field"], "old_fraction")
        self.assertEqual(audit["scientific_review"], "not_established_by_this_tool")
        self.assertEqual(audit["fixture_sha256"], sha256_file(DEFAULT_FIXTURE))
        self.assertEqual(audit["scenario_count"], 3)

        rows = {row["scenario_id"]: row for row in audit["per_scenario_counts"]}
        self.assertEqual(
            set(rows),
            {
                "kt939_thiamidol_ratio_1_50_boundary",
                "tpc2_a1_p_ladder_1_05_to_105uM_exploratory",
                "paired_washout_qc_and_uncollected_controls",
            },
        )

        # Scenario 1: 3 evaluable, 1 unevaluable, 2 missing
        s1 = rows["kt939_thiamidol_ratio_1_50_boundary"]
        self.assertEqual(
            s1["counts"],
            {"evaluable": 3, "unevaluable": 1, "missing": 2, "total_strata_records": 6},
        )
        self.assertEqual(
            s1["unevaluable_exclusion_reasons"],
            {"insufficient_post_withdrawal_timepoints": 1},
        )
        self.assertEqual(
            s1["missing_reasons"],
            {"uncollected_in_reduced_stratum": 1, "unmeasured_donor_stratum": 1},
        )
        self.assertEqual(
            s1["by_system"]["synthetic_donor_2"],
            {"evaluable": 0, "unevaluable": 0, "missing": 2, "total_strata_records": 2},
        )

        # Scenario 2: TPC2-A1-P ladder (1.05-105 uM), 2 evaluable, 2 unevaluable, 1 missing
        s2 = rows["tpc2_a1_p_ladder_1_05_to_105uM_exploratory"]
        self.assertEqual(
            s2["counts"],
            {"evaluable": 2, "unevaluable": 2, "missing": 1, "total_strata_records": 5},
        )
        self.assertEqual(
            s2["unevaluable_exclusion_reasons"],
            {
                "failed_qc_lcms_spike_recovery_out_of_range": 1,
                "solubility_cytotoxicity_gate_trip_at_105uM_exploratory_upper_end": 1,
            },
        )

        # Scenario 3: 1 evaluable, 2 unevaluable, 1 missing
        s3 = rows["paired_washout_qc_and_uncollected_controls"]
        self.assertEqual(
            s3["counts"],
            {"evaluable": 1, "unevaluable": 2, "missing": 1, "total_strata_records": 4},
        )
        self.assertEqual(
            s3["unevaluable_exclusion_reasons"],
            {
                "failed_qc_cell_viability_below_threshold": 1,
                "insufficient_post_withdrawal_timepoints": 1,
            },
        )

        # Verify every scenario's system breakdown reconciles to its scenario counts
        for row in audit["per_scenario_counts"]:
            for status_key in ("evaluable", "unevaluable", "missing", "total_strata_records"):
                self.assertEqual(
                    sum(sys_row[status_key] for sys_row in row["by_system"].values()),
                    row["counts"][status_key],
                )
            self.assertEqual(
                sum(row["unevaluable_exclusion_reasons"].values()),
                row["counts"]["unevaluable"],
            )

    def test_rejects_dropped_isotope_readout(self):
        fixture = load_fixture_copy()
        fixture["isotope_readout_present"] = False
        with self.assertRaisesRegex(StrataAuditError, "Mandatory isotope readout"):
            audit_strata_fixture(fixture)

        fixture = load_fixture_copy()
        fixture["scenarios"][0]["records"][0]["readouts"]["old_fraction"] = False
        with self.assertRaisesRegex(StrataAuditError, "mandatory readouts"):
            audit_strata_fixture(fixture)

        fixture = load_fixture_copy()
        fixture["scenarios"][0]["records"][3]["readouts"]["old_fraction"] = False
        with self.assertRaisesRegex(StrataAuditError, "old_fraction isotope readout"):
            audit_strata_fixture(fixture)

    def test_rejects_unknown_status(self):
        for bad_status in ("unreviewed", "partial", "", None, 1):
            fixture = load_fixture_copy()
            fixture["scenarios"][0]["records"][0]["status"] = bad_status
            with self.subTest(bad_status=bad_status):
                with self.assertRaisesRegex(StrataAuditError, "is unknown"):
                    audit_strata_fixture(fixture)

    def test_rejects_missing_exclusion_reason_on_unevaluable_record(self):
        for bad_reason in (None, "", "   ", " leading"):
            fixture = load_fixture_copy()
            # Record index 3 in scenario 0 is unevaluable
            fixture["scenarios"][0]["records"][3]["exclusion_reason"] = bad_reason
            with self.subTest(bad_reason=bad_reason):
                with self.assertRaisesRegex(StrataAuditError, "exclusion_reason"):
                    audit_strata_fixture(fixture)

    def test_rejects_injected_pooled_or_wilson_fields_and_flags(self):
        forbidden_keys = (
            "wilson_95_interval",
            "wilson_score",
            "pooled",
            "pooled_summary",
            "scenario_pooled",
            "cross_scenario_summary",
            "matched_aggregate",
        )
        for key in forbidden_keys:
            for location in ("top", "scenario", "record"):
                fixture = load_fixture_copy()
                if location == "top":
                    fixture[key] = {"value": 1}
                elif location == "scenario":
                    fixture["scenarios"][0][key] = {"value": 1}
                else:
                    fixture["scenarios"][0]["records"][0][key] = 1
                with self.subTest(key=key, location=location):
                    with self.assertRaisesRegex(
                        StrataAuditError, "Forbidden pooled or inferential reporting fields"
                    ):
                        audit_strata_fixture(fixture)

        fixture = load_fixture_copy()
        with self.assertRaisesRegex(StrataAuditError, "strictly forbidden"):
            audit_strata_fixture(fixture, allow_pooled=True)
        with self.assertRaisesRegex(StrataAuditError, "strictly forbidden"):
            audit_strata_fixture(fixture, allow_wilson=True)

    def test_rejects_tpc2_concentration_outside_declared_ladder(self):
        fixture = load_fixture_copy()
        # Scenario 1 is TPC2-A1-P ladder (1.05 - 105 uM)
        fixture["scenarios"][1]["records"][0]["concentration_uM"] = 200.0
        with self.assertRaisesRegex(StrataAuditError, "outside the declared TPC2-A1-P ladder"):
            audit_strata_fixture(fixture)

    def test_cli_succeeds_and_fails_closed_on_forbidden_flags(self):
        proc = subprocess.run(
            [sys.executable, "-B", str(ROOT / "audit_strata_reporting.py")],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        payload = json.loads(proc.stdout)
        self.assertEqual(payload["schema"], AUDIT_SCHEMA)
        self.assertIs(payload["pooled_statistics_reported"], False)
        self.assertIs(payload["wilson_intervals_reported"], False)
        self.assertIs(payload["isotope_readout_retained"], True)

        for forbidden_flag in ("--pool-scenarios", "--wilson-intervals"):
            bad = subprocess.run(
                [sys.executable, "-B", str(ROOT / "audit_strata_reporting.py"), forbidden_flag],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(bad.returncode, 2)
            self.assertIn("strictly forbidden", bad.stderr)


class DeskReceiptExportTests(unittest.TestCase):
    def test_deterministic_export_and_exact_sha256_pins(self):
        first = build_desk_receipt()
        second = build_desk_receipt()
        self.assertEqual(first, second)
        self.assertEqual(serialize_receipt(first), serialize_receipt(second))

        self.assertEqual(first["schema"], RECEIPT_SCHEMA)
        self.assertEqual(first["project"], "iris-color-without-contacts")
        self.assertIs(first["synthetic_only"], True)

        # Exact input SHA-256 pins
        self.assertEqual(
            first["evidence_gap_matrix_sha256"], PINNED_EVIDENCE_GAP_MATRIX_SHA256
        )
        self.assertEqual(
            first["input_pins"]["evidence_gap_matrix_sha256"],
            PINNED_EVIDENCE_GAP_MATRIX_SHA256,
        )
        self.assertEqual(first["strata_fixture_sha256"], sha256_file(DEFAULT_FIXTURE))
        self.assertEqual(
            first["paired_washout_receipt_sha256"], EXPECTED_PAIRED_RECEIPT_SHA256
        )
        self.assertEqual(
            first["input_pins"]["paired_washout_results_sha256"],
            EXPECTED_PAIRED_RESULTS_SHA256,
        )

        # Mandatory guardrails
        self.assertIs(first["isotope_readout_mandatory"], True)
        self.assertIs(first["human_intervention_authorized"], False)
        self.assertIs(first["owner_wet_lab_gates_pending"], True)
        self.assertEqual(
            first["robot_custody_scope"], "evidence_and_inert_barcode_logistics_only"
        )
        self.assertEqual(first["scientific_review"], "not_established_by_this_tool")
        self.assertEqual(first["guardrails"]["isotope_readout_mandatory"], True)
        self.assertEqual(first["guardrails"]["human_intervention_authorized"], False)
        self.assertEqual(first["guardrails"]["owner_wet_lab_gates_pending"], True)
        self.assertEqual(
            first["guardrails"]["robot_custody_scope"],
            "evidence_and_inert_barcode_logistics_only",
        )
        self.assertEqual(
            first["guardrails"]["scientific_review"], "not_established_by_this_tool"
        )

        # Non-pooled descriptive counts
        counts_block = first["descriptive_per_scenario_counts"]
        self.assertIs(counts_block["pooled_statistics_reported"], False)
        self.assertIs(counts_block["wilson_intervals_reported"], False)
        self.assertEqual(len(counts_block["paired_washout_scenarios"]), 4)
        self.assertEqual(
            counts_block["strata_reporting_audit"]["scenario_count"], 3
        )

    def test_untouched_archive_desk_receipt_is_byte_identical(self):
        payload = serialize_receipt(build_desk_receipt()).encode("utf-8")
        self.assertEqual(len(payload), EXPECTED_DESK_RECEIPT_BYTES)
        self.assertEqual(
            hashlib.sha256(payload).hexdigest(), EXPECTED_DESK_RECEIPT_SHA256
        )

    def test_rejects_mismatched_gap_matrix_pin(self):
        with self.assertRaisesRegex(DeskReceiptError, "Evidence gap matrix SHA-256 mismatch"):
            build_desk_receipt(expected_gap_matrix_sha256="0" * 64)

    def test_duplicate_results_fields_fail_closed_for_desk_receipt_and_nested_comparison(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp) / "paired-run"
            shutil.copytree(DEFAULT_PAIRED_WASHOUT_DIR, run)
            results_path = run / "results.json"
            ambiguous = results_path.read_bytes().replace(
                b'"replicate":', b'"replicate": 99, "replicate":', 1
            )
            results_path.write_bytes(ambiguous)
            receipt_path = run / "receipt.json"
            receipt = json.loads(receipt_path.read_bytes())
            receipt["outputs"]["results.json"] = {
                "sha256": hashlib.sha256(ambiguous).hexdigest(),
                "bytes": len(ambiguous),
            }
            receipt_path.write_text(json.dumps(receipt), encoding="utf-8")

            # Desk export must fail closed instead of emitting a receipt for ambiguous bytes.
            with self.assertRaisesRegex(DeskReceiptError, "Duplicate archive JSON field"):
                build_desk_receipt(paired_washout_dir=run)

            # Nested-comparison CLI already rejected the same document; keep it pinned.
            nested = subprocess.run(
                [
                    sys.executable,
                    str(ROOT / "verify_artifacts.py"),
                    "--paired-washout",
                    str(run),
                    "--compare-nested",
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(nested.returncode, 2)
            self.assertIn("Duplicate archive JSON field: replicate", nested.stderr)

    def test_cli_export_to_stdout_and_file_and_refuses_overwrite(self):
        proc = subprocess.run(
            [sys.executable, "-B", str(ROOT / "export_desk_receipt.py")],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        stdout_receipt = json.loads(proc.stdout)
        self.assertEqual(stdout_receipt["schema"], RECEIPT_SCHEMA)
        self.assertEqual(
            stdout_receipt["evidence_gap_matrix_sha256"],
            PINNED_EVIDENCE_GAP_MATRIX_SHA256,
        )

        with tempfile.TemporaryDirectory() as tmp:
            out_path = Path(tmp) / "desk_receipt.json"
            write_proc = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(ROOT / "export_desk_receipt.py"),
                    "--out",
                    str(out_path),
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(write_proc.returncode, 0, write_proc.stderr)
            self.assertEqual(out_path.read_text(encoding="utf-8"), proc.stdout)

            # Second write to existing file must fail closed
            overwrite_proc = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(ROOT / "export_desk_receipt.py"),
                    "--out",
                    str(out_path),
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(overwrite_proc.returncode, 2)
            self.assertIn("already exists", overwrite_proc.stderr)

    def test_v2_canonical_schema_emits_new_slug_and_preserves_v1_pins(self):
        v2 = build_desk_receipt(schema_version=2)
        self.assertEqual(v2["schema"], RECEIPT_SCHEMA_V2)
        self.assertEqual(v2["project"], CANONICAL_PROJECT_ID)
        self.assertEqual(v2["legacy_project_id"], "iris-color-without-contacts")
        self.assertEqual(v2["legacy_schema"], RECEIPT_SCHEMA)
        self.assertEqual(v2["evidence_gap_matrix_sha256"], PINNED_EVIDENCE_GAP_MATRIX_SHA256)
        self.assertIs(v2["human_intervention_authorized"], False)
        self.assertIs(v2["isotope_readout_mandatory"], True)

        proc = subprocess.run(
            [sys.executable, "-B", str(ROOT / "export_desk_receipt.py"), "--schema-version", "2"],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        cli_v2 = json.loads(proc.stdout)
        self.assertEqual(cli_v2, v2)

        with self.assertRaisesRegex(DeskReceiptError, "Unsupported receipt schema_version"):
            build_desk_receipt(schema_version=3)

    def test_pinned_evidence_gap_matrix_and_paired_verifier_unchanged(self):
        self.assertEqual(
            hashlib.sha256(DEFAULT_EVIDENCE_GAP_MATRIX.read_bytes()).hexdigest(),
            PINNED_EVIDENCE_GAP_MATRIX_SHA256,
        )
        verifier_output = subprocess.check_output(
            [
                sys.executable,
                "-B",
                str(ROOT / "verify_artifacts.py"),
                "--paired-washout",
                str(DEFAULT_PAIRED_WASHOUT_DIR),
                "--compare-nested",
            ],
            cwd=str(REPO_ROOT),
        )
        report = json.loads(verifier_output)
        self.assertEqual(report["receipt_sha256"], EXPECTED_PAIRED_RECEIPT_SHA256)
        self.assertEqual(report["results_sha256"], EXPECTED_PAIRED_RESULTS_SHA256)
        self.assertEqual((report["outputs_verified"], report["sources_verified"]), (2, 4))
        self.assertTrue(report["assumptions_verified"])
        self.assertTrue(report["reporting_invariants"]["isotope_readout_mandatory"])
        self.assertTrue(report["reporting_invariants"]["scenario_design_counts_separate"])
        self.assertEqual(report["reporting_invariants"]["unknown_decision_statuses"], 0)
        self.assertEqual(
            hashlib.sha256(DEFAULT_EVIDENCE_GAP_MATRIX.read_bytes()).hexdigest(),
            PINNED_EVIDENCE_GAP_MATRIX_SHA256,
        )


if __name__ == "__main__":
    unittest.main()
