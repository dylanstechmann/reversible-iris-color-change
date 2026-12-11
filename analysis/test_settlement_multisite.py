#!/usr/bin/env python3
"""Unit and CLI regression tests for settlement-002 multi-site contribution and Desk handoff.

All scenario, washout, strata, and 7-site ocular boundary fixtures are synthetic.
These tests verify strict JSON parsing, vendored scenario v2 SHA-256 pinning,
deterministic settlement-contribution/2 and settlement-desk-handoff/1 emission,
all-9 not_assessed resource invariants across all 7 sites, fail-closed rejection
paths, and read-only preservation of settlement-001 plus the 129-artifact archive
— not scientific, biological, ocular-delivery, clinical, or habitation readiness.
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
    CANONICAL_RESOURCES,
    DEFAULT_CONTRIBUTION_PATH as DEFAULT_S001_CONTRIBUTION_PATH,
    DEFAULT_SCENARIO_PATH as DEFAULT_S001_SCENARIO_PATH,
    PINNED_PAIRED_RECEIPT_SHA256,
    PINNED_SCENARIO_BYTES as PINNED_S001_SCENARIO_BYTES,
    PINNED_SCENARIO_SHA256 as PINNED_S001_SCENARIO_SHA256,
    REPO_NAME,
    ZONE_ID,
    canonical_json_bytes,
    sha256_bytes,
)
from settlement_multisite import (  # noqa: E402
    CANONICAL_SITES_SORTED,
    CONTRIBUTION_V2_SCHEMA,
    DEFAULT_CONTRIBUTION_V2_PATH,
    DEFAULT_DESK_HANDOFF_PATH,
    DEFAULT_EUMELANIN_SPECTRUM_PATH,
    DEFAULT_PHEOMELANIN_SPECTRUM_PATH,
    DEFAULT_SCENARIO_V2_PATH,
    DESK_HANDOFF_SCHEMA,
    GENERATED_BY_COMMAND,
    MULTISITE_BOUNDARY_SCHEMA,
    PINNED_EUMELANIN_SPECTRUM_SHA256,
    PINNED_PHEOMELANIN_SPECTRUM_SHA256,
    PINNED_SCENARIO_V2_BYTES,
    PINNED_SCENARIO_V2_SHA256,
    REQUIRED_CONTRIBUTION_V2_KEYS,
    REQUIRED_DESK_HANDOFF_KEYS,
    REQUIRED_PINNED_ARTIFACT_KEYS,
    REQUIRED_SITE_PROFILE_KEYS,
    SCIENTIFIC_REVIEW_HANDOFF,
    SERVICE_ID,
    SettlementMultisiteError,
    build_multisite_ocular_boundary_summary,
    build_settlement_multisite_bundle,
    load_strict_scenario_v2,
    validate_contribution_v2_contract,
    validate_desk_handoff_contract,
)

EXPECTED_CONTRIBUTION_V2_SHA256 = (
    "33f194d0c53329eb406f2fdd3c7d04551c7072b9bbd401ef182884c7f89ddc6e"
)
EXPECTED_CONTRIBUTION_V2_BYTES = 37454

EXPECTED_DESK_HANDOFF_SHA256 = (
    "323263e3e38ab6987cb9e5601783b83a55d42c93ff3a64bd67591a128348d48b"
)
EXPECTED_DESK_HANDOFF_BYTES = 6872

EXPECTED_S001_CONTRIBUTION_SHA256 = (
    "79defa13933f7c5e8e54626a211058407e269ad1f5125f1921e058f3bfa61b1c"
)
EXPECTED_S001_CONTRIBUTION_BYTES = 7594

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
EXPECTED_SELECTED_ARTIFACTS = 129


class ScenarioV2PinTests(unittest.TestCase):
    def test_vendored_scenario_v2_matches_exact_bytes_and_sha256(self):
        raw = DEFAULT_SCENARIO_V2_PATH.read_bytes()
        self.assertEqual(len(raw), PINNED_SCENARIO_V2_BYTES)
        self.assertEqual(sha256_bytes(raw), PINNED_SCENARIO_V2_SHA256)

        scenario, actual_sha = load_strict_scenario_v2(DEFAULT_SCENARIO_V2_PATH)
        self.assertEqual(actual_sha, PINNED_SCENARIO_V2_SHA256)
        self.assertEqual(scenario["scenario_id"], "settlement-002")
        self.assertEqual(scenario["schema"], "settlement-scenario/2")
        self.assertIs(scenario["synthetic"], True)
        self.assertEqual(tuple(scenario["resources"]), CANONICAL_RESOURCES)
        self.assertEqual(
            tuple(sorted(s["site_id"] for s in scenario["sites"])),
            CANONICAL_SITES_SORTED,
        )

    def test_load_strict_scenario_v2_fails_closed_on_sha_mismatch(self):
        with self.assertRaisesRegex(SettlementMultisiteError, "Scenario v2 SHA-256 mismatch"):
            load_strict_scenario_v2(
                DEFAULT_SCENARIO_V2_PATH, expected_scenario_sha256="0" * 64
            )


class MultisiteBoundarySummaryTests(unittest.TestCase):
    def test_multisite_boundary_summary_is_deterministic_and_verifies_all_pins(self):
        first = build_multisite_ocular_boundary_summary()
        second = build_multisite_ocular_boundary_summary()
        self.assertEqual(first, second)
        self.assertEqual(canonical_json_bytes(first), canonical_json_bytes(second))

        self.assertEqual(first["schema"], MULTISITE_BOUNDARY_SCHEMA)
        self.assertEqual(first["scenario_id"], "settlement-002")
        self.assertEqual(first["scenario_sha256"], PINNED_SCENARIO_V2_SHA256)
        self.assertEqual(first["project"], REPO_NAME)
        self.assertEqual(first["zone_id"], ZONE_ID)
        self.assertIs(first["synthetic_only"], True)
        self.assertEqual(first["participation_class"], "evidence_or_dimensionless_only")

        self.assertEqual(
            first["applicability_counts"],
            {"applicable": 1, "limited_envelope": 5, "not_applicable": 1},
        )
        self.assertEqual(
            tuple(sb["site_id"] for sb in first["site_boundaries"]),
            CANONICAL_SITES_SORTED,
        )

        pins = first["artifact_pins"]
        self.assertEqual(pins["scenario_v2_sha256"], PINNED_SCENARIO_V2_SHA256)
        self.assertEqual(pins["evidence_gap_matrix_sha256"], PINNED_EVIDENCE_GAP_MATRIX_SHA256)
        self.assertEqual(pins["paired_washout_receipt_sha256"], PINNED_PAIRED_RECEIPT_SHA256)
        self.assertEqual(pins["paired_washout_results_sha256"], EXPECTED_PAIRED_RESULTS_SHA256)
        self.assertEqual(pins["paired_washout_assumptions_sha256"], EXPECTED_ASSUMPTIONS_SHA256)
        self.assertEqual(pins["strata_fixture_sha256"], EXPECTED_STRATA_FIXTURE_SHA256)
        self.assertEqual(pins["eumelanin_spectrum_sha256"], PINNED_EUMELANIN_SPECTRUM_SHA256)
        self.assertEqual(pins["pheomelanin_spectrum_sha256"], PINNED_PHEOMELANIN_SPECTRUM_SHA256)

        boundaries = first["boundaries"]
        self.assertIs(boundaries["non_clinical_evidence_only"], True)
        self.assertIs(boundaries["human_intervention_authorized"], False)
        self.assertIs(boundaries["confirmatory_claim_allowed"], False)
        self.assertIs(boundaries["owner_wet_lab_gates_pending"], True)
        self.assertIs(boundaries["isotope_readout_mandatory"], True)
        self.assertEqual(boundaries["isotope_readout_field"], "old_fraction")
        self.assertEqual(boundaries["sustainability"], "not_assessed")
        self.assertEqual(boundaries["bg_gates_status"], "BG-001..015 UNRESOLVED")
        self.assertEqual(boundaries["deep_space_ship_status"], "deferred")

    def test_multisite_boundary_summary_fails_closed_on_melanin_or_upstream_pin_mismatch(self):
        with self.assertRaisesRegex(SettlementMultisiteError, "Measured eumelanin spectrum"):
            build_multisite_ocular_boundary_summary(expected_eumelanin_sha256="a" * 64)
        with self.assertRaisesRegex(SettlementMultisiteError, "Measured pheomelanin spectrum"):
            build_multisite_ocular_boundary_summary(expected_pheomelanin_sha256="b" * 64)
        with self.assertRaisesRegex(SettlementMultisiteError, "Evidence gap matrix SHA-256"):
            build_multisite_ocular_boundary_summary(expected_gap_matrix_sha256="0" * 64)
        with self.assertRaisesRegex(SettlementMultisiteError, "receipt differs"):
            build_multisite_ocular_boundary_summary(expected_paired_receipt_sha256="f" * 64)


class SettlementMultisiteContractTests(unittest.TestCase):
    def test_committed_contribution_v2_matches_emitter_bytes_sha256_and_schema(self):
        contribution, desk_handoff, _ = build_settlement_multisite_bundle()
        generated_bytes = canonical_json_bytes(contribution)
        committed_bytes = DEFAULT_CONTRIBUTION_V2_PATH.read_bytes()

        self.assertEqual(generated_bytes, committed_bytes)
        self.assertEqual(len(committed_bytes), EXPECTED_CONTRIBUTION_V2_BYTES)
        self.assertEqual(sha256_bytes(committed_bytes), EXPECTED_CONTRIBUTION_V2_SHA256)
        self.assertNotIn(b"\r", committed_bytes)
        self.assertTrue(committed_bytes.endswith(b"\n"))

        self.assertEqual(set(contribution.keys()), REQUIRED_CONTRIBUTION_V2_KEYS)
        self.assertEqual(contribution["schema"], CONTRIBUTION_V2_SCHEMA)
        self.assertEqual(contribution["scenario_id"], "settlement-002")
        self.assertEqual(contribution["scenario_sha256"], PINNED_SCENARIO_V2_SHA256)
        self.assertEqual(contribution["repo"], REPO_NAME)
        self.assertEqual(contribution["zone_id"], ZONE_ID)
        self.assertIs(contribution["synthetic"], True)
        self.assertEqual(contribution["generated_by"], GENERATED_BY_COMMAND)

        # Desk handoff byte-exact pin and schema
        handoff_generated = canonical_json_bytes(desk_handoff)
        handoff_committed = DEFAULT_DESK_HANDOFF_PATH.read_bytes()
        self.assertEqual(handoff_generated, handoff_committed)
        self.assertEqual(len(handoff_committed), EXPECTED_DESK_HANDOFF_BYTES)
        self.assertEqual(sha256_bytes(handoff_committed), EXPECTED_DESK_HANDOFF_SHA256)
        self.assertNotIn(b"\r", handoff_committed)
        self.assertTrue(handoff_committed.endswith(b"\n"))

        self.assertEqual(set(desk_handoff.keys()), REQUIRED_DESK_HANDOFF_KEYS)
        self.assertEqual(desk_handoff["schema"], DESK_HANDOFF_SCHEMA)
        self.assertEqual(desk_handoff["scenario_id"], "settlement-002")
        self.assertEqual(desk_handoff["repo"], REPO_NAME)
        self.assertEqual(desk_handoff["zone_id"], ZONE_ID)
        self.assertEqual(desk_handoff["service_id"], SERVICE_ID)
        self.assertIs(desk_handoff["synthetic"], True)
        self.assertEqual(desk_handoff["scientific_review"], SCIENTIFIC_REVIEW_HANDOFF)
        self.assertIs(desk_handoff["confirmatory_claim_allowed"], False)
        self.assertEqual(desk_handoff["generated_by"], GENERATED_BY_COMMAND)

    def test_all_7_sites_sorted_and_all_9_resources_stay_not_assessed(self):
        contribution, _, _ = build_settlement_multisite_bundle()
        site_profiles = contribution["site_profiles"]
        self.assertEqual(len(site_profiles), 7)
        self.assertEqual(
            tuple(sp["site_id"] for sp in site_profiles),
            CANONICAL_SITES_SORTED,
        )

        expected_app = {
            "earth-subsurface": "applicable",
            "earth-underwater": "limited_envelope",
            "mars-subsurface": "limited_envelope",
            "moon-subsurface": "limited_envelope",
            "orbital-station": "limited_envelope",
            "satellite-platform": "not_applicable",
            "sky-island": "limited_envelope",
        }

        total_resource_slots = 0
        for sp in site_profiles:
            self.assertEqual(set(sp.keys()), REQUIRED_SITE_PROFILE_KEYS)
            sid = sp["site_id"]
            self.assertEqual(sp["applicability"], expected_app[sid])
            self.assertIn("human_intervention_authorized=false", sp["applicability_note"])
            self.assertIn("not_assessed", sp["applicability_note"])
            if sid in ("earth-subsurface", "earth-underwater"):
                self.assertIn("LED", sp["applicability_note"])
            if sid in ("mars-subsurface", "moon-subsurface", "orbital-station", "sky-island"):
                self.assertIn("UV", sp["applicability_note"])
            if sid == "satellite-platform":
                self.assertIn("uncrewed", sp["applicability_note"].lower())

            resources = sp["resources"]
            self.assertEqual(len(resources), 9)
            self.assertEqual([r["resource"] for r in resources], list(CANONICAL_RESOURCES))
            for entry in resources:
                total_resource_slots += 1
                self.assertEqual(entry["direction"], "demand")
                self.assertEqual(entry["status"], "not_assessed")
                self.assertIsNone(entry["value"])
                self.assertTrue(entry["basis"].strip())
                ref_path = (REPO_ROOT / entry["source_ref"]).resolve()
                self.assertTrue(ref_path.is_file(), f"missing source_ref: {entry['source_ref']}")
                self.assertTrue(ref_path.is_relative_to(REPO_ROOT.resolve()))

        self.assertEqual(total_resource_slots, 63)

    def test_services_dependencies_gates_and_desk_handoff_pinned_artifacts(self):
        contribution, desk_handoff, _ = build_settlement_multisite_bundle()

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
        self.assertEqual(contribution["gates"], desk_handoff["open_gates"])
        for token in (
            "BG-001..015",
            "sustainability",
            "human_intervention_authorized=false",
            "confirmatory_claim_allowed=false",
            "old_fraction",
            "deep-space-ship",
            PINNED_EVIDENCE_GAP_MATRIX_SHA256,
            PINNED_PAIRED_RECEIPT_SHA256,
            EXPECTED_STRATA_FIXTURE_SHA256,
            PINNED_EUMELANIN_SPECTRUM_SHA256,
            PINNED_PHEOMELANIN_SPECTRUM_SHA256,
            PINNED_SCENARIO_V2_SHA256,
        ):
            self.assertIn(token, gates_text)

        # Every pinned_artifact in desk-handoff.json matches actual repo file bytes and sha256
        pinned = desk_handoff["pinned_artifacts"]
        self.assertEqual(len(pinned), 9)
        self.assertEqual([p["path"] for p in pinned], sorted(p["path"] for p in pinned))
        pinned_by_path = {}
        for item in pinned:
            self.assertEqual(set(item.keys()), REQUIRED_PINNED_ARTIFACT_KEYS)
            file_path = (REPO_ROOT / item["path"]).resolve()
            self.assertTrue(file_path.is_file(), f"missing pinned artifact: {item['path']}")
            self.assertTrue(file_path.is_relative_to(REPO_ROOT.resolve()))
            raw = file_path.read_bytes()
            self.assertEqual(item["bytes"], len(raw), item["path"])
            self.assertEqual(item["sha256"], sha256_bytes(raw), item["path"])
            pinned_by_path[item["path"]] = item

        self.assertEqual(
            pinned_by_path["examples/settlement-002/contribution.json"]["sha256"],
            EXPECTED_CONTRIBUTION_V2_SHA256,
        )
        self.assertEqual(
            pinned_by_path["examples/settlement-002/scenario.json"]["sha256"],
            PINNED_SCENARIO_V2_SHA256,
        )
        self.assertIn("evidence_or_dimensionless_only", desk_handoff["summary"])
        self.assertIn("human_intervention_authorized=false", desk_handoff["summary"])
        self.assertIn("confirmatory_claim_allowed=false", desk_handoff["summary"])
        self.assertIn("BG-001..015", desk_handoff["summary"])

    def test_contract_validators_reject_mutations(self):
        scenario, scenario_sha = load_strict_scenario_v2(DEFAULT_SCENARIO_V2_PATH)
        contrib, handoff, _ = build_settlement_multisite_bundle()
        self.assertEqual(validate_contribution_v2_contract(contrib, scenario, scenario_sha), [])
        self.assertEqual(validate_desk_handoff_contract(handoff, scenario), [])

        # Non-null value for not_assessed
        bad = copy.deepcopy(contrib)
        bad["site_profiles"][0]["resources"][0]["value"] = 1.0
        self.assertTrue(
            any("must be null" in e for e in validate_contribution_v2_contract(bad, scenario, scenario_sha))
        )

        # Unsorted site_profiles
        bad = copy.deepcopy(contrib)
        bad["site_profiles"].reverse()
        self.assertTrue(
            any("must be sorted" in e for e in validate_contribution_v2_contract(bad, scenario, scenario_sha))
        )

        # Missing site
        bad = copy.deepcopy(contrib)
        bad["site_profiles"].pop()
        self.assertTrue(
            any("missing scenario sites" in e for e in validate_contribution_v2_contract(bad, scenario, scenario_sha))
        )

        # Forbidden pooled/Wilson key
        bad = copy.deepcopy(contrib)
        bad["wilson_ci"] = {}
        self.assertTrue(
            any("forbidden reporting keys" in e for e in validate_contribution_v2_contract(bad, scenario, scenario_sha))
        )

        # Handoff mutations
        bad_h = copy.deepcopy(handoff)
        bad_h["confirmatory_claim_allowed"] = True
        self.assertTrue(
            any("confirmatory_claim_allowed" in e for e in validate_desk_handoff_contract(bad_h, scenario))
        )

        bad_h = copy.deepcopy(handoff)
        bad_h["scientific_review"] = "approved"
        self.assertTrue(
            any("scientific_review" in e for e in validate_desk_handoff_contract(bad_h, scenario))
        )

        bad_h = copy.deepcopy(handoff)
        bad_h["extra_key"] = 1
        self.assertTrue(
            any("unexpected top-level keys" in e for e in validate_desk_handoff_contract(bad_h, scenario))
        )

        bad_h = copy.deepcopy(handoff)
        bad_h["pinned_artifacts"].reverse()
        self.assertTrue(
            any("must be sorted by path" in e for e in validate_desk_handoff_contract(bad_h, scenario))
        )


class SettlementMultisiteCLITests(unittest.TestCase):
    def test_cli_check_emit_modes_and_safety_guards(self):
        check_proc = subprocess.run(
            [
                sys.executable,
                "-B",
                str(ROOT / "settlement_multisite.py"),
                "--scenario",
                str(DEFAULT_SCENARIO_V2_PATH),
                "--check",
                str(DEFAULT_CONTRIBUTION_V2_PATH),
                "--check-desk-handoff",
                str(DEFAULT_DESK_HANDOFF_PATH),
            ],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(check_proc.returncode, 0, check_proc.stderr)
        self.assertIn(EXPECTED_CONTRIBUTION_V2_SHA256, check_proc.stdout)
        self.assertIn(EXPECTED_DESK_HANDOFF_SHA256, check_proc.stdout)

        summary_proc = subprocess.run(
            [
                sys.executable,
                "-B",
                str(ROOT / "settlement_multisite.py"),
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
        self.assertEqual(parsed_summary["schema"], MULTISITE_BOUNDARY_SCHEMA)
        self.assertEqual(len(parsed_summary["site_boundaries"]), 7)

        with tempfile.TemporaryDirectory() as tmp:
            out_c = Path(tmp) / "contribution.json"
            out_h = Path(tmp) / "desk-handoff.json"
            write_proc = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(ROOT / "settlement_multisite.py"),
                    "--scenario",
                    str(DEFAULT_SCENARIO_V2_PATH),
                    "--out",
                    str(out_c),
                    "--desk-handoff-out",
                    str(out_h),
                ],
                cwd=str(REPO_ROOT),
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(write_proc.returncode, 0, write_proc.stderr)
            self.assertEqual(out_c.read_bytes(), DEFAULT_CONTRIBUTION_V2_PATH.read_bytes())
            self.assertEqual(out_h.read_bytes(), DEFAULT_DESK_HANDOFF_PATH.read_bytes())

            # Tamper and verify --check-desk-handoff fails closed
            tampered = Path(tmp) / "tampered-handoff.json"
            tampered.write_bytes(out_h.read_bytes() + b"\n")
            bad_check = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(ROOT / "settlement_multisite.py"),
                    "--scenario",
                    str(DEFAULT_SCENARIO_V2_PATH),
                    "--check-desk-handoff",
                    str(tampered),
                ],
                cwd=str(REPO_ROOT),
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(bad_check.returncode, 2)
            self.assertIn("Byte mismatch", bad_check.stderr)

            # Refuse symlink output
            link_path = Path(tmp) / "link.json"
            os.symlink(out_c, link_path)
            symlink_proc = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(ROOT / "settlement_multisite.py"),
                    "--scenario",
                    str(DEFAULT_SCENARIO_V2_PATH),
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

            # Refuse overwriting settlement-001 protected files
            s001_proc = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(ROOT / "settlement_multisite.py"),
                    "--scenario",
                    str(DEFAULT_SCENARIO_V2_PATH),
                    "--out",
                    str(DEFAULT_S001_CONTRIBUTION_PATH),
                ],
                cwd=str(REPO_ROOT),
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(s001_proc.returncode, 2)
            self.assertIn("protected pinned input", s001_proc.stderr)

    def test_settlement_001_and_existing_120_artifact_pins_remain_intact(self):
        # Settlement-001 artifacts untouched
        s001_sc = DEFAULT_S001_SCENARIO_PATH.read_bytes()
        self.assertEqual(len(s001_sc), PINNED_S001_SCENARIO_BYTES)
        self.assertEqual(sha256_bytes(s001_sc), PINNED_S001_SCENARIO_SHA256)

        s001_ct = DEFAULT_S001_CONTRIBUTION_PATH.read_bytes()
        self.assertEqual(len(s001_ct), EXPECTED_S001_CONTRIBUTION_BYTES)
        self.assertEqual(sha256_bytes(s001_ct), EXPECTED_S001_CONTRIBUTION_SHA256)

        # Core pinned repository files untouched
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
        self.assertEqual(
            hashlib.sha256(DEFAULT_EUMELANIN_SPECTRUM_PATH.read_bytes()).hexdigest(),
            PINNED_EUMELANIN_SPECTRUM_SHA256,
        )
        self.assertEqual(
            hashlib.sha256(DEFAULT_PHEOMELANIN_SPECTRUM_PATH.read_bytes()).hexdigest(),
            PINNED_PHEOMELANIN_SPECTRUM_SHA256,
        )

        # Deterministic desk-receipt/1 and coverage audit unchanged
        desk_bytes = serialize_receipt(build_desk_receipt()).encode("utf-8")
        self.assertEqual(len(desk_bytes), EXPECTED_DESK_RECEIPT_BYTES)
        self.assertEqual(sha256_bytes(desk_bytes), EXPECTED_DESK_RECEIPT_SHA256)

        cov_bytes = serialize_coverage_audit(audit_scenario_coverage_files()).encode("utf-8")
        self.assertEqual(sha256_bytes(cov_bytes), EXPECTED_COVERAGE_AUDIT_SHA256)

        # Existing 129-artifact archive verifier intact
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
