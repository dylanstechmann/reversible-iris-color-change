#!/usr/bin/env python3
"""Unit and CLI regression tests for settlement-001 boundary summary and contribution.

All scenario, washout, and strata fixtures are synthetic. These tests verify
strict JSON parsing, vendored scenario SHA-256 pinning, deterministic
contribution emission, schema invariants, fail-closed rejection paths, and
read-only preservation of pinned repository artifacts — not scientific,
biological, clinical, or habitation readiness.
"""
from __future__ import annotations

import copy
import hashlib
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent
REPO_ROOT = ROOT.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from audit_scenario_coverage import (  # noqa: E402
    DEFAULT_ASSUMPTIONS,
    DEFAULT_RESULTS,
    audit_scenario_coverage_files,
    serialize_audit as serialize_coverage_audit,
)
from audit_strata_reporting import DEFAULT_FIXTURE  # noqa: E402
from export_desk_receipt import (  # noqa: E402
    DEFAULT_EVIDENCE_GAP_MATRIX,
    DEFAULT_PAIRED_WASHOUT_DIR,
    PINNED_EVIDENCE_GAP_MATRIX_SHA256,
    build_desk_receipt,
    serialize_receipt,
)
from settlement_contribution import (  # noqa: E402
    BOUNDARY_SUMMARY_SCHEMA,
    CANONICAL_RESOURCES,
    CONTRIBUTION_SCHEMA,
    DEFAULT_CONTRIBUTION_PATH,
    DEFAULT_SCENARIO_PATH,
    GENERATED_BY_COMMAND,
    PINNED_PAIRED_RECEIPT_SHA256,
    PINNED_SCENARIO_BYTES,
    PINNED_SCENARIO_SHA256,
    REPO_NAME,
    REQUIRED_CONTRIBUTION_KEYS,
    ZONE_ID,
    SettlementContributionError,
    build_ocular_evidence_boundary_summary,
    build_settlement_contribution,
    canonical_json_bytes,
    load_strict_json_bytes,
    load_strict_scenario,
    sha256_bytes,
    validate_contribution_contract,
)

EXPECTED_CONTRIBUTION_SHA256 = (
    "79defa13933f7c5e8e54626a211058407e269ad1f5125f1921e058f3bfa61b1c"
)
EXPECTED_CONTRIBUTION_BYTES = 7594
EXPECTED_PAIRED_RESULTS_SHA256 = (
    "15b93eb9598093d710c57f0074604968c39dd5fecc1f778e75523a8d2ad3a11d"
)
EXPECTED_STRATA_FIXTURE_SHA256 = (
    "c4571e17852ba2775b478118ab6b42440d6c17e6c7a6cf7e5e3e01a59e2aa974"
)
EXPECTED_ASSUMPTIONS_SHA256 = (
    "c16af9c21afaea313eb5bead6d229f67eb7c3e42b98c1e69378d19c81dc9ef3f"
)
EXPECTED_DESK_RECEIPT_SHA256 = (
    "eba61fbe9e831d9f0228ed86686144049025e84dbbc53a2c32933ca860bdac4b"
)
EXPECTED_DESK_RECEIPT_BYTES = 21957
EXPECTED_COVERAGE_AUDIT_SHA256 = (
    "42ef513796ed3b9f753e83956d57fdd435655ae8de29065313ba99e9f75b84ca"
)


class ScenarioPinAndStrictParsingTests(unittest.TestCase):
    def test_vendored_scenario_matches_exact_bytes_and_sha256(self):
        raw = DEFAULT_SCENARIO_PATH.read_bytes()
        self.assertEqual(len(raw), PINNED_SCENARIO_BYTES)
        self.assertEqual(sha256_bytes(raw), PINNED_SCENARIO_SHA256)

        scenario, actual_sha = load_strict_scenario(DEFAULT_SCENARIO_PATH)
        self.assertEqual(actual_sha, PINNED_SCENARIO_SHA256)
        self.assertEqual(scenario["scenario_id"], "settlement-001")
        self.assertIs(scenario["synthetic"], True)
        self.assertEqual(scenario["default_site"], "earth-subsurface")
        self.assertEqual(tuple(scenario["resources"]), CANONICAL_RESOURCES)

    def test_strict_json_rejects_duplicates_nonfinite_and_bad_utf8(self):
        with self.assertRaisesRegex(SettlementContributionError, "duplicate JSON object key"):
            load_strict_json_bytes(b'{"a": 1, "a": 2}', label="dup")
        for token in (b"NaN", b"Infinity", b"-Infinity"):
            with self.subTest(token=token):
                with self.assertRaisesRegex(SettlementContributionError, "non-finite"):
                    load_strict_json_bytes(b'{"v": ' + token + b"}", label="const")
        with self.assertRaisesRegex(SettlementContributionError, "invalid UTF-8"):
            load_strict_json_bytes(b"\xff\xfe", label="bad-utf8")

    def test_load_strict_scenario_fails_closed_on_sha_mismatch(self):
        with self.assertRaisesRegex(SettlementContributionError, "Scenario SHA-256 mismatch"):
            load_strict_scenario(DEFAULT_SCENARIO_PATH, expected_scenario_sha256="0" * 64)


class OcularEvidenceBoundarySummaryTests(unittest.TestCase):
    def test_boundary_summary_is_deterministic_and_verifies_all_pins(self):
        first = build_ocular_evidence_boundary_summary()
        second = build_ocular_evidence_boundary_summary()
        self.assertEqual(first, second)
        self.assertEqual(canonical_json_bytes(first), canonical_json_bytes(second))

        self.assertEqual(first["schema"], BOUNDARY_SUMMARY_SCHEMA)
        self.assertEqual(first["project"], REPO_NAME)
        self.assertIs(first["synthetic_only"], True)

        pins = first["artifact_pins"]
        self.assertEqual(pins["evidence_gap_matrix_sha256"], PINNED_EVIDENCE_GAP_MATRIX_SHA256)
        self.assertEqual(pins["paired_washout_receipt_sha256"], PINNED_PAIRED_RECEIPT_SHA256)
        self.assertEqual(pins["paired_washout_results_sha256"], EXPECTED_PAIRED_RESULTS_SHA256)
        self.assertEqual(pins["paired_washout_assumptions_sha256"], EXPECTED_ASSUMPTIONS_SHA256)
        self.assertEqual(pins["strata_fixture_sha256"], EXPECTED_STRATA_FIXTURE_SHA256)
        self.assertEqual(pins["desk_receipt_sha256"], EXPECTED_DESK_RECEIPT_SHA256)
        self.assertEqual(pins["scenario_coverage_audit_sha256"], EXPECTED_COVERAGE_AUDIT_SHA256)

        ver = first["verification_status"]
        self.assertEqual(ver["paired_washout_outputs_verified"], 2)
        self.assertEqual(ver["paired_washout_sources_verified"], 4)
        self.assertIs(ver["paired_washout_assumptions_verified"], True)
        self.assertEqual(ver["paired_washout_scenario_count"], 4)
        self.assertIs(ver["declared_vs_reported_scenarios_match"], True)
        self.assertEqual(ver["strata_scenario_count"], 3)
        self.assertIs(ver["evidence_gap_matrix_pin_verified"], True)

        strata = {row["scenario_id"]: row for row in first["strata_per_scenario"]}
        self.assertEqual(
            (strata["kt939_thiamidol_ratio_1_50_boundary"]["evaluable"],
             strata["kt939_thiamidol_ratio_1_50_boundary"]["unevaluable"],
             strata["kt939_thiamidol_ratio_1_50_boundary"]["missing"]),
            (3, 1, 2),
        )
        self.assertEqual(
            (strata["tpc2_a1_p_ladder_1_05_to_105uM_exploratory"]["evaluable"],
             strata["tpc2_a1_p_ladder_1_05_to_105uM_exploratory"]["unevaluable"],
             strata["tpc2_a1_p_ladder_1_05_to_105uM_exploratory"]["missing"]),
            (2, 2, 1),
        )
        self.assertEqual(
            (strata["paired_washout_qc_and_uncollected_controls"]["evaluable"],
             strata["paired_washout_qc_and_uncollected_controls"]["unevaluable"],
             strata["paired_washout_qc_and_uncollected_controls"]["missing"]),
            (1, 2, 1),
        )

        boundaries = first["boundaries"]
        self.assertIs(boundaries["non_clinical_evidence_only"], True)
        self.assertIs(boundaries["human_intervention_authorized"], False)
        self.assertIs(boundaries["owner_wet_lab_gates_pending"], True)
        self.assertIs(boundaries["isotope_readout_mandatory"], True)
        self.assertEqual(boundaries["isotope_readout_field"], "old_fraction")
        self.assertIs(boundaries["physical_settlement_resources_assessed"], False)
        self.assertEqual(boundaries["sustainability"], "not_assessed")
        self.assertEqual(boundaries["bg_gates_status"], "BG-001..015 UNRESOLVED")

    def test_boundary_summary_fails_closed_on_pin_mismatch_or_bad_strata(self):
        with self.assertRaisesRegex(SettlementContributionError, "Evidence gap matrix SHA-256"):
            build_ocular_evidence_boundary_summary(expected_gap_matrix_sha256="0" * 64)

        with self.assertRaisesRegex(SettlementContributionError, "receipt differs"):
            build_ocular_evidence_boundary_summary(expected_paired_receipt_sha256="f" * 64)

        with tempfile.TemporaryDirectory() as tmp:
            bad_strata = Path(tmp) / "bad_strata.json"
            fixture = json.loads(DEFAULT_FIXTURE.read_text(encoding="utf-8"))
            fixture["isotope_readout_present"] = False
            bad_strata.write_text(json.dumps(fixture), encoding="utf-8")
            with self.assertRaisesRegex(SettlementContributionError, "Mandatory isotope readout"):
                build_ocular_evidence_boundary_summary(strata_fixture_path=bad_strata)


class SettlementContributionContractTests(unittest.TestCase):
    def test_emitter_matches_committed_contribution_bytes_and_sha256(self):
        contribution = build_settlement_contribution()
        generated_bytes = canonical_json_bytes(contribution)
        committed_bytes = DEFAULT_CONTRIBUTION_PATH.read_bytes()

        self.assertEqual(generated_bytes, committed_bytes)
        self.assertEqual(len(committed_bytes), EXPECTED_CONTRIBUTION_BYTES)
        self.assertEqual(sha256_bytes(committed_bytes), EXPECTED_CONTRIBUTION_SHA256)
        self.assertNotIn(b"\r", committed_bytes)
        self.assertTrue(committed_bytes.endswith(b"\n"))

        # Top-level exact contract
        self.assertEqual(set(contribution.keys()), REQUIRED_CONTRIBUTION_KEYS)
        self.assertEqual(contribution["schema"], CONTRIBUTION_SCHEMA)
        self.assertEqual(contribution["scenario_id"], "settlement-001")
        self.assertEqual(contribution["scenario_sha256"], PINNED_SCENARIO_SHA256)
        self.assertEqual(contribution["repo"], REPO_NAME)
        self.assertEqual(contribution["zone_id"], ZONE_ID)
        self.assertEqual(contribution["site"], "earth-subsurface")
        self.assertIs(contribution["synthetic"], True)
        self.assertEqual(contribution["generated_by"], GENERATED_BY_COMMAND)

    def test_resources_cover_all_9_canonical_and_stay_honestly_not_assessed(self):
        contribution = build_settlement_contribution()
        resources = contribution["resources"]
        self.assertEqual(len(resources), 9)
        self.assertEqual([r["resource"] for r in resources], list(CANONICAL_RESOURCES))

        for entry in resources:
            self.assertEqual(entry["direction"], "demand")
            self.assertEqual(entry["status"], "not_assessed")
            self.assertIsNone(entry["value"])
            self.assertTrue(entry["basis"].strip())
            ref_path = (REPO_ROOT / entry["source_ref"]).resolve()
            self.assertTrue(ref_path.is_file(), f"missing source_ref: {entry['source_ref']}")
            self.assertTrue(ref_path.is_relative_to(REPO_ROOT.resolve()))

    def test_services_dependencies_and_gates_match_non_clinical_contract(self):
        contribution = build_settlement_contribution()
        svc_index = {
            (s["service_id"], s["direction"]): (s["counterpart_zone"], s["status"])
            for s in contribution["services"]
        }
        self.assertEqual(
            svc_index,
            {
                ("ocular_pharmacology_evidence", "provides"): ("medical-research", "evidence_only"),
                ("evidence_desk", "needs"): ("medical-research", "evidence_only"),
                ("power_and_water_utilities", "needs"): ("life-support", "planned"),
            },
        )
        dep_repos = {d["on_repo"] for d in contribution["dependencies"]}
        self.assertEqual(
            dep_repos,
            {"habitat-resource-sandbox", "regen-workbench", "humanoid-robotics"},
        )
        gates_text = "\n".join(contribution["gates"])
        self.assertEqual(len(contribution["gates"]), len(set(contribution["gates"])))
        self.assertIn("BG-001..015", gates_text)
        self.assertIn("sustainability", gates_text)
        self.assertIn("human_intervention_authorized=false", gates_text)
        self.assertIn("old_fraction", gates_text)
        self.assertIn(PINNED_EVIDENCE_GAP_MATRIX_SHA256, gates_text)
        self.assertIn(PINNED_PAIRED_RECEIPT_SHA256, gates_text)
        self.assertIn(EXPECTED_STRATA_FIXTURE_SHA256, gates_text)

    def test_contract_validator_rejects_mutations(self):
        scenario, scenario_sha = load_strict_scenario(DEFAULT_SCENARIO_PATH)
        base = build_settlement_contribution()
        self.assertEqual(validate_contribution_contract(base, scenario, scenario_sha), [])

        # Non-null value for not_assessed
        bad = copy.deepcopy(base)
        bad["resources"][0]["value"] = 1.0
        self.assertTrue(
            any("must be null" in err for err in validate_contribution_contract(bad, scenario, scenario_sha))
        )

        # Null value for derived
        bad = copy.deepcopy(base)
        bad["resources"][0]["status"] = "derived"
        bad["resources"][0]["value"] = None
        self.assertTrue(
            any("finite non-negative number" in err for err in validate_contribution_contract(bad, scenario, scenario_sha))
        )

        # Missing canonical resource
        bad = copy.deepcopy(base)
        bad["resources"].pop()
        self.assertTrue(
            any("missing canonical entries" in err for err in validate_contribution_contract(bad, scenario, scenario_sha))
        )

        # Duplicate resource + direction
        bad = copy.deepcopy(base)
        bad["resources"].append(copy.deepcopy(bad["resources"][0]))
        self.assertTrue(
            any("duplicates" in err for err in validate_contribution_contract(bad, scenario, scenario_sha))
        )

        # Extra top-level key
        bad = copy.deepcopy(base)
        bad["extra_field"] = True
        self.assertTrue(
            any("unexpected top-level keys" in err for err in validate_contribution_contract(bad, scenario, scenario_sha))
        )

        # Forbidden pooled/Wilson key
        bad = copy.deepcopy(base)
        bad["pooled_summary"] = {}
        self.assertTrue(
            any("forbidden reporting keys" in err for err in validate_contribution_contract(bad, scenario, scenario_sha))
        )


class SettlementContributionCLITests(unittest.TestCase):
    def test_cli_check_out_boundary_summary_and_safety_guards(self):
        check_proc = subprocess.run(
            [
                sys.executable,
                "-B",
                str(ROOT / "settlement_contribution.py"),
                "--scenario",
                str(DEFAULT_SCENARIO_PATH),
                "--check",
                str(DEFAULT_CONTRIBUTION_PATH),
            ],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(check_proc.returncode, 0, check_proc.stderr)
        self.assertIn(EXPECTED_CONTRIBUTION_SHA256, check_proc.stdout)

        summary_proc = subprocess.run(
            [
                sys.executable,
                "-B",
                str(ROOT / "settlement_contribution.py"),
                "--mode",
                "boundary-summary",
            ],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(summary_proc.returncode, 0, summary_proc.stderr)
        parsed_summary = json.loads(summary_proc.stdout)
        self.assertEqual(parsed_summary["schema"], BOUNDARY_SUMMARY_SCHEMA)

        with tempfile.TemporaryDirectory() as tmp:
            out_path = Path(tmp) / "contribution.json"
            write_proc = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(ROOT / "settlement_contribution.py"),
                    "--scenario",
                    str(DEFAULT_SCENARIO_PATH),
                    "--out",
                    str(out_path),
                ],
                cwd=str(REPO_ROOT),
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(write_proc.returncode, 0, write_proc.stderr)
            self.assertEqual(out_path.read_bytes(), DEFAULT_CONTRIBUTION_PATH.read_bytes())

            # Tamper and verify --check fails closed
            tampered = Path(tmp) / "tampered.json"
            tampered.write_bytes(out_path.read_bytes() + b"\n")
            bad_check = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(ROOT / "settlement_contribution.py"),
                    "--scenario",
                    str(DEFAULT_SCENARIO_PATH),
                    "--check",
                    str(tampered),
                ],
                cwd=str(REPO_ROOT),
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(bad_check.returncode, 2)
            self.assertIn("Byte mismatch", bad_check.stderr)

            # Refuse writing through a symlink
            link_path = Path(tmp) / "link.json"
            os.symlink(out_path, link_path)
            symlink_proc = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(ROOT / "settlement_contribution.py"),
                    "--scenario",
                    str(DEFAULT_SCENARIO_PATH),
                    "--out",
                    str(link_path),
                ],
                cwd=str(REPO_ROOT),
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(symlink_proc.returncode, 2)
            self.assertIn("symlink", symlink_proc.stderr)

            # Refuse overwriting a protected pinned input
            protected_proc = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(ROOT / "settlement_contribution.py"),
                    "--scenario",
                    str(DEFAULT_SCENARIO_PATH),
                    "--out",
                    str(DEFAULT_SCENARIO_PATH),
                ],
                cwd=str(REPO_ROOT),
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(protected_proc.returncode, 2)
            self.assertIn("protected pinned input", protected_proc.stderr)

    def test_existing_pinned_outputs_remain_byte_identical(self):
        self.assertEqual(
            hashlib.sha256(DEFAULT_EVIDENCE_GAP_MATRIX.read_bytes()).hexdigest(),
            PINNED_EVIDENCE_GAP_MATRIX_SHA256,
        )
        self.assertEqual(
            hashlib.sha256(DEFAULT_FIXTURE.read_bytes()).hexdigest(),
            EXPECTED_STRATA_FIXTURE_SHA256,
        )
        self.assertEqual(
            hashlib.sha256(DEFAULT_ASSUMPTIONS.read_bytes()).hexdigest(),
            EXPECTED_ASSUMPTIONS_SHA256,
        )
        self.assertEqual(
            hashlib.sha256((DEFAULT_PAIRED_WASHOUT_DIR / "receipt.json").read_bytes()).hexdigest(),
            PINNED_PAIRED_RECEIPT_SHA256,
        )
        self.assertEqual(
            hashlib.sha256(DEFAULT_RESULTS.read_bytes()).hexdigest(),
            EXPECTED_PAIRED_RESULTS_SHA256,
        )

        desk_bytes = serialize_receipt(build_desk_receipt()).encode("utf-8")
        self.assertEqual(len(desk_bytes), EXPECTED_DESK_RECEIPT_BYTES)
        self.assertEqual(sha256_bytes(desk_bytes), EXPECTED_DESK_RECEIPT_SHA256)

        cov_bytes = serialize_coverage_audit(audit_scenario_coverage_files()).encode("utf-8")
        self.assertEqual(sha256_bytes(cov_bytes), EXPECTED_COVERAGE_AUDIT_SHA256)


if __name__ == "__main__":
    unittest.main()
