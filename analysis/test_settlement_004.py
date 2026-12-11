#!/usr/bin/env python3
"""Unit and CLI regression tests for settlement-004 operations contribution.

All scenario, task-hour, paired-washout, and strata fixtures are synthetic.
These tests verify vendored scenario.json and settlement_004_contract.py SHA-256
pins, deterministic operations-contribution/2 re-emission and byte-equality,
strict validate_contribution(..., repo_root=REPO_ROOT) compliance, fail-closed
rejection paths, honest non-clinical / no-aging-hallmark framing, cross-links to
regen-benchmark-kit and regen-workbench, and read-only preservation of
settlement-001, settlement-002, settlement-003, settlement_operations.py, and
pinned repository artifacts.
"""
from __future__ import annotations

import copy
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parent
REPO_ROOT = ROOT.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from audit_strata_reporting import DEFAULT_FIXTURE  # noqa: E402
from export_desk_receipt import (  # noqa: E402
    DEFAULT_ASSUMPTIONS,
    DEFAULT_EVIDENCE_GAP_MATRIX,
    DEFAULT_PAIRED_WASHOUT_DIR,
    PINNED_EVIDENCE_GAP_MATRIX_SHA256,
)
from settlement_004_contract import (  # noqa: E402
    CONTRIBUTION_SCHEMA,
    REQUIRED_CONTRIBUTION_KEYS,
    SCENARIO_ID,
    SCENARIO_SCHEMA,
    canonical_json_bytes,
    load_scenario,
    load_strict_json,
    sha256_bytes,
    validate_contribution,
)
from settlement_004_contribution import (  # noqa: E402
    ACTIVE_RESEARCH_SITES,
    DEFAULT_CONTRIBUTION_V4_PATH,
    DEFAULT_SCENARIO_V4_PATH,
    ENCLOSED_HABITAT_SITES,
    GENERATED_BY_COMMAND,
    LONGEVITY_NOTE,
    PINNED_CONTRACT_MODULE_BYTES,
    PINNED_CONTRACT_MODULE_SHA256,
    PINNED_SCENARIO_V4_BYTES,
    PINNED_SCENARIO_V4_SHA256,
    VENDORED_CONTRACT_MODULE_PATH,
    VENDORED_S003_OPERATIONS_MODULE_PATH,
    Settlement004ContributionError,
    build_settlement_004_contribution,
    load_pinned_scenario_v4,
)
from settlement_contribution import (  # noqa: E402
    DEFAULT_CONTRIBUTION_PATH as DEFAULT_S001_CONTRIBUTION_PATH,
    DEFAULT_SCENARIO_PATH as DEFAULT_S001_SCENARIO_PATH,
    PINNED_PAIRED_RECEIPT_SHA256,
    PINNED_SCENARIO_BYTES as PINNED_S001_SCENARIO_BYTES,
    PINNED_SCENARIO_SHA256 as PINNED_S001_SCENARIO_SHA256,
    REPO_NAME,
    ZONE_ID,
)
from settlement_multisite import (  # noqa: E402
    DEFAULT_CONTRIBUTION_V2_PATH,
    DEFAULT_DESK_HANDOFF_PATH,
    DEFAULT_EUMELANIN_SPECTRUM_PATH,
    DEFAULT_PHEOMELANIN_SPECTRUM_PATH,
    DEFAULT_SCENARIO_V2_PATH,
    PINNED_EUMELANIN_SPECTRUM_SHA256,
    PINNED_PHEOMELANIN_SPECTRUM_SHA256,
    PINNED_SCENARIO_V2_BYTES,
    PINNED_SCENARIO_V2_SHA256,
)
from settlement_operations_contribution import (  # noqa: E402
    DEFAULT_CONTRIBUTION_V3_PATH,
    DEFAULT_SCENARIO_V3_PATH,
    PINNED_OPERATIONS_MODULE_BYTES,
    PINNED_OPERATIONS_MODULE_SHA256,
    PINNED_SCENARIO_V3_BYTES,
    PINNED_SCENARIO_V3_SHA256,
)

EXPECTED_CONTRIBUTION_V4_SHA256 = (
    "f93faba1831f8c4126d5e7e074be2d8629b2fccc5fc28360b52dfdf3141c763a"
)
EXPECTED_CONTRIBUTION_V4_BYTES = 7989

EXPECTED_CONTRIBUTION_V3_SHA256 = (
    "f8f65125fab9c1fbcb375f92f058f8da9c750f0edfd67b3309ac27f7a1a3d2db"
)
EXPECTED_CONTRIBUTION_V3_BYTES = 7001

EXPECTED_S001_CONTRIBUTION_SHA256 = (
    "79defa13933f7c5e8e54626a211058407e269ad1f5125f1921e058f3bfa61b1c"
)
EXPECTED_S001_CONTRIBUTION_BYTES = 7594

EXPECTED_S002_CONTRIBUTION_SHA256 = (
    "33f194d0c53329eb406f2fdd3c7d04551c7072b9bbd401ef182884c7f89ddc6e"
)
EXPECTED_S002_CONTRIBUTION_BYTES = 37454

EXPECTED_S002_DESK_HANDOFF_SHA256 = (
    "323263e3e38ab6987cb9e5601783b83a55d42c93ff3a64bd67591a128348d48b"
)
EXPECTED_S002_DESK_HANDOFF_BYTES = 6872


class VendoredSettlement004PinsTests(unittest.TestCase):
    def test_vendored_scenario_v4_matches_exact_bytes_and_sha256(self) -> None:
        raw = DEFAULT_SCENARIO_V4_PATH.read_bytes()
        self.assertEqual(len(raw), PINNED_SCENARIO_V4_BYTES)
        self.assertEqual(sha256_bytes(raw), PINNED_SCENARIO_V4_SHA256)

        scenario, actual_sha = load_pinned_scenario_v4(DEFAULT_SCENARIO_V4_PATH)
        self.assertEqual(actual_sha, PINNED_SCENARIO_V4_SHA256)
        self.assertEqual(scenario["schema"], SCENARIO_SCHEMA)
        self.assertEqual(scenario["scenario_id"], SCENARIO_ID)
        self.assertEqual(scenario["horizon"], "week")
        self.assertEqual(len(scenario["sites"]), 9)
        self.assertEqual(len(scenario["contributing_repos"]), 20)
        self.assertIn(REPO_NAME, scenario["contributing_repos"])
        self.assertIn("regen-benchmark-kit", scenario["contributing_repos"])
        self.assertIn("regen-workbench", scenario["contributing_repos"])
        self.assertTrue(scenario["evidence_depth_grades"])

        sites_by_id = {s["site_id"]: s for s in scenario["sites"]}
        self.assertEqual(sites_by_id["deep-space-ship"]["tier"], "comparative_transit_ledger")

    def test_vendored_settlement_004_contract_matches_exact_bytes_and_sha256(self) -> None:
        raw = VENDORED_CONTRACT_MODULE_PATH.read_bytes()
        self.assertEqual(len(raw), PINNED_CONTRACT_MODULE_BYTES)
        self.assertEqual(sha256_bytes(raw), PINNED_CONTRACT_MODULE_SHA256)

    def test_load_pinned_scenario_v4_fails_closed_on_sha_mismatch(self) -> None:
        with self.assertRaisesRegex(
            Settlement004ContributionError, "Scenario v4 SHA-256 mismatch"
        ):
            load_pinned_scenario_v4(
                DEFAULT_SCENARIO_V4_PATH, expected_scenario_sha256="0" * 64
            )


class Settlement004ContributionTests(unittest.TestCase):
    def test_reemit_matches_committed_bytes_sha256_and_passes_validator(self) -> None:
        scenario, scenario_sha = load_scenario(DEFAULT_SCENARIO_V4_PATH)
        contribution = build_settlement_004_contribution()
        rebuilt_bytes = canonical_json_bytes(contribution)
        committed_bytes = DEFAULT_CONTRIBUTION_V4_PATH.read_bytes()

        self.assertEqual(rebuilt_bytes, committed_bytes)
        self.assertEqual(len(committed_bytes), EXPECTED_CONTRIBUTION_V4_BYTES)
        self.assertEqual(sha256_bytes(committed_bytes), EXPECTED_CONTRIBUTION_V4_SHA256)
        self.assertNotIn(b"\r", committed_bytes)
        self.assertTrue(committed_bytes.endswith(b"\n"))

        committed_obj, _ = load_strict_json(DEFAULT_CONTRIBUTION_V4_PATH)
        self.assertEqual(set(committed_obj.keys()), REQUIRED_CONTRIBUTION_KEYS)
        self.assertEqual(committed_obj["schema"], CONTRIBUTION_SCHEMA)
        self.assertEqual(committed_obj["scenario_id"], SCENARIO_ID)
        self.assertEqual(committed_obj["scenario_sha256"], PINNED_SCENARIO_V4_SHA256)
        self.assertEqual(committed_obj["repo"], REPO_NAME)
        self.assertEqual(committed_obj["zone_id"], ZONE_ID)
        self.assertEqual(committed_obj["generated_by"], GENERATED_BY_COMMAND)

        errors = validate_contribution(
            committed_obj, scenario, scenario_sha, repo_root=REPO_ROOT
        )
        self.assertEqual(errors, [])

    def test_tasks_capabilities_longevity_dependencies_and_source_refs_invariants(self) -> None:
        contribution = build_settlement_004_contribution()

        self.assertEqual(contribution["capabilities"], [])
        self.assertEqual(contribution["longevity_links"], [])
        self.assertEqual(contribution["longevity_note"], LONGEVITY_NOTE)
        note_lower = contribution["longevity_note"].lower()
        self.assertIn("non-clinical", note_lower)
        self.assertIn("iris-pigmentation", note_lower)
        self.assertIn("washout", note_lower)
        self.assertIn("no biological aging-hallmark", note_lower)
        self.assertIn("no evidence_depth", note_lower)

        self.assertEqual(len(ENCLOSED_HABITAT_SITES), 6)
        self.assertEqual(
            set(ACTIVE_RESEARCH_SITES),
            set(ENCLOSED_HABITAT_SITES) | {"deep-space-ship"},
        )

        tasks = contribution["tasks"]
        self.assertEqual(len(tasks), 3)
        safety_classes = {t["safety_class"] for t in tasks}
        self.assertEqual(safety_classes, {"S0_software_only", "S3_crew_judgement_only"})

        for task in tasks:
            self.assertTrue(task["task_id"].startswith(f"{REPO_NAME}:"))
            self.assertEqual(task["zone_id"], ZONE_ID)
            self.assertEqual(tuple(task["site_ids"]), ACTIVE_RESEARCH_SITES)
            self.assertIn("deep-space-ship", task["site_ids"])
            self.assertNotIn("satellite-platform", task["site_ids"])
            self.assertNotIn("earth-surface-rural-florida", task["site_ids"])
            self.assertEqual(task["required_skills"], ["data_review_evidence"])
            self.assertEqual(task["longevity_hallmarks"], [])
            src_path = REPO_ROOT / task["source_ref"]
            self.assertTrue(src_path.is_file(), f"missing source_ref: {task['source_ref']}")

        deps_by_repo = {d["on_repo"]: d["reason"] for d in contribution["dependencies"]}
        self.assertEqual(
            set(deps_by_repo.keys()),
            {
                "habitat-resource-sandbox",
                "humanoid-robotics",
                "regen-benchmark-kit",
                "regen-workbench",
            },
        )
        self.assertIn("grouped-split", deps_by_repo["regen-benchmark-kit"].lower())
        self.assertIn("evidence desk", deps_by_repo["regen-workbench"].lower())

    def test_validate_contribution_fails_closed_on_contract_violations(self) -> None:
        scenario, scenario_sha = load_scenario(DEFAULT_SCENARIO_V4_PATH)
        base = build_settlement_004_contribution()

        # Empty longevity_note when longevity_links is empty must fail
        no_note = copy.deepcopy(base)
        no_note["longevity_note"] = ""
        self.assertTrue(
            any(
                "longevity_note" in e
                for e in validate_contribution(no_note, scenario, scenario_sha, repo_root=REPO_ROOT)
            )
        )

        # Missing on-disk source_ref must fail when repo_root is provided
        bad_ref = copy.deepcopy(base)
        bad_ref["tasks"][0]["source_ref"] = "analysis/does_not_exist_placeholder.py"
        self.assertTrue(
            any(
                "does not exist" in e
                for e in validate_contribution(bad_ref, scenario, scenario_sha, repo_root=REPO_ROOT)
            )
        )

        # Unprefixed task_id must fail
        bad_id = copy.deepcopy(base)
        bad_id["tasks"][0]["task_id"] = "other-repo:automated-check"
        self.assertTrue(
            any(
                "must start with" in e
                for e in validate_contribution(bad_id, scenario, scenario_sha, repo_root=REPO_ROOT)
            )
        )

        # Extra top-level key must fail
        extra_key = copy.deepcopy(base)
        extra_key["unexpected_field"] = True
        self.assertTrue(
            any(
                "unexpected keys" in e
                for e in validate_contribution(extra_key, scenario, scenario_sha, repo_root=REPO_ROOT)
            )
        )

        # Invalid evidence_depth on a synthetic longevity link must fail
        bad_depth = copy.deepcopy(base)
        bad_depth["longevity_links"] = [
            {
                "link_id": f"{REPO_NAME}:invalid-test-link",
                "hallmarks": ["cellular_senescence"],
                "approach": "pharmacological",
                "evidence_level": "synthetic_fixture",
                "evidence_depth": "E99_not_declared",
                "description": "synthetic negative test only",
                "source_ref": "analysis/verify_artifacts.py",
            }
        ]
        self.assertTrue(
            any(
                "evidence_depth" in e
                for e in validate_contribution(bad_depth, scenario, scenario_sha, repo_root=REPO_ROOT)
            )
        )

    def test_emitter_fails_closed_on_upstream_evidence_pin_mismatch(self) -> None:
        with self.assertRaisesRegex(
            Settlement004ContributionError, "Evidence gap matrix"
        ):
            build_settlement_004_contribution(expected_gap_matrix_sha256="0" * 64)
        with self.assertRaisesRegex(
            Settlement004ContributionError, "Measured eumelanin spectrum"
        ):
            build_settlement_004_contribution(expected_eumelanin_sha256="a" * 64)
        with self.assertRaisesRegex(
            Settlement004ContributionError, "Measured pheomelanin spectrum"
        ):
            build_settlement_004_contribution(expected_pheomelanin_sha256="b" * 64)


class Settlement004CLITests(unittest.TestCase):
    def test_emit_check_and_vendored_validator_cli(self) -> None:
        check_proc = subprocess.run(
            [
                sys.executable,
                "-B",
                str(ROOT / "settlement_004_contribution.py"),
                "check",
            ],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(check_proc.returncode, 0, check_proc.stderr)
        self.assertIn("OK:", check_proc.stdout)

        val_proc = subprocess.run(
            [
                sys.executable,
                "-B",
                str(VENDORED_CONTRACT_MODULE_PATH),
                "validate-contribution",
                str(DEFAULT_CONTRIBUTION_V4_PATH),
                "--scenario",
                str(DEFAULT_SCENARIO_V4_PATH),
                "--repo-root",
                str(REPO_ROOT),
            ],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(val_proc.returncode, 0, val_proc.stderr)
        self.assertIn("OK:", val_proc.stdout)

        stdout_proc = subprocess.run(
            [
                sys.executable,
                "-B",
                str(ROOT / "settlement_004_contribution.py"),
                "emit-settlement-004",
                "--out",
                "-",
            ],
            cwd=str(REPO_ROOT),
            capture_output=True,
            check=False,
        )
        self.assertEqual(stdout_proc.returncode, 0, stdout_proc.stderr)
        self.assertEqual(stdout_proc.stdout, DEFAULT_CONTRIBUTION_V4_PATH.read_bytes())

        with tempfile.TemporaryDirectory() as tmp:
            out_path = Path(tmp) / "operations-contribution.json"
            emit_proc = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(ROOT / "settlement_004_contribution.py"),
                    "emit-settlement-004",
                    "--scenario",
                    str(DEFAULT_SCENARIO_V4_PATH),
                    "--out",
                    str(out_path),
                ],
                cwd=str(REPO_ROOT),
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(emit_proc.returncode, 0, emit_proc.stderr)
            self.assertEqual(
                out_path.read_bytes(), DEFAULT_CONTRIBUTION_V4_PATH.read_bytes()
            )

            # Tampered copy must fail check with exit 2
            tampered = Path(tmp) / "tampered.json"
            tampered.write_bytes(out_path.read_bytes() + b"\n")
            drift_proc = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(ROOT / "settlement_004_contribution.py"),
                    "check",
                    "--contribution",
                    str(tampered),
                ],
                cwd=str(REPO_ROOT),
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(drift_proc.returncode, 2)
            self.assertIn("DRIFT:", drift_proc.stderr)

            # Refuse symlink output
            link_path = Path(tmp) / "link.json"
            os.symlink(out_path, link_path)
            sym_proc = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(ROOT / "settlement_004_contribution.py"),
                    "emit-settlement-004",
                    "--out",
                    str(link_path),
                ],
                cwd=str(REPO_ROOT),
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(sym_proc.returncode, 2)
            self.assertIn("symlink", sym_proc.stderr)

            # Refuse overwriting settlement-001/002/003 or vendored contract/validator/scenario
            for protected_target in (
                DEFAULT_S001_CONTRIBUTION_PATH,
                DEFAULT_CONTRIBUTION_V2_PATH,
                DEFAULT_CONTRIBUTION_V3_PATH,
                DEFAULT_SCENARIO_V4_PATH,
                VENDORED_S003_OPERATIONS_MODULE_PATH,
                VENDORED_CONTRACT_MODULE_PATH,
            ):
                prot_proc = subprocess.run(
                    [
                        sys.executable,
                        "-B",
                        str(ROOT / "settlement_004_contribution.py"),
                        "emit-settlement-004",
                        "--out",
                        str(protected_target),
                    ],
                    cwd=str(REPO_ROOT),
                    capture_output=True,
                    text=True,
                    check=False,
                )
                self.assertEqual(prot_proc.returncode, 2)
                self.assertIn("protected pinned input", prot_proc.stderr)

    def test_settlement_001_002_003_and_core_pins_remain_untouched(self) -> None:
        # settlement-001 untouched
        s001_sc = DEFAULT_S001_SCENARIO_PATH.read_bytes()
        self.assertEqual(len(s001_sc), PINNED_S001_SCENARIO_BYTES)
        self.assertEqual(sha256_bytes(s001_sc), PINNED_S001_SCENARIO_SHA256)
        s001_ct = DEFAULT_S001_CONTRIBUTION_PATH.read_bytes()
        self.assertEqual(len(s001_ct), EXPECTED_S001_CONTRIBUTION_BYTES)
        self.assertEqual(sha256_bytes(s001_ct), EXPECTED_S001_CONTRIBUTION_SHA256)

        # settlement-002 untouched
        s002_sc = DEFAULT_SCENARIO_V2_PATH.read_bytes()
        self.assertEqual(len(s002_sc), PINNED_SCENARIO_V2_BYTES)
        self.assertEqual(sha256_bytes(s002_sc), PINNED_SCENARIO_V2_SHA256)
        s002_ct = DEFAULT_CONTRIBUTION_V2_PATH.read_bytes()
        self.assertEqual(len(s002_ct), EXPECTED_S002_CONTRIBUTION_BYTES)
        self.assertEqual(sha256_bytes(s002_ct), EXPECTED_S002_CONTRIBUTION_SHA256)
        s002_dh = DEFAULT_DESK_HANDOFF_PATH.read_bytes()
        self.assertEqual(len(s002_dh), EXPECTED_S002_DESK_HANDOFF_BYTES)
        self.assertEqual(sha256_bytes(s002_dh), EXPECTED_S002_DESK_HANDOFF_SHA256)

        # settlement-003 untouched
        s003_sc = DEFAULT_SCENARIO_V3_PATH.read_bytes()
        self.assertEqual(len(s003_sc), PINNED_SCENARIO_V3_BYTES)
        self.assertEqual(sha256_bytes(s003_sc), PINNED_SCENARIO_V3_SHA256)
        s003_ct = DEFAULT_CONTRIBUTION_V3_PATH.read_bytes()
        self.assertEqual(len(s003_ct), EXPECTED_CONTRIBUTION_V3_BYTES)
        self.assertEqual(sha256_bytes(s003_ct), EXPECTED_CONTRIBUTION_V3_SHA256)
        s003_mod = VENDORED_S003_OPERATIONS_MODULE_PATH.read_bytes()
        self.assertEqual(len(s003_mod), PINNED_OPERATIONS_MODULE_BYTES)
        self.assertEqual(sha256_bytes(s003_mod), PINNED_OPERATIONS_MODULE_SHA256)

        # Core evidence pins untouched
        self.assertEqual(
            hashlib.sha256(DEFAULT_EVIDENCE_GAP_MATRIX.read_bytes()).hexdigest(),
            PINNED_EVIDENCE_GAP_MATRIX_SHA256,
        )
        self.assertEqual(
            hashlib.sha256((DEFAULT_PAIRED_WASHOUT_DIR / "receipt.json").read_bytes()).hexdigest(),
            PINNED_PAIRED_RECEIPT_SHA256,
        )
        self.assertEqual(
            hashlib.sha256(DEFAULT_EUMELANIN_SPECTRUM_PATH.read_bytes()).hexdigest(),
            PINNED_EUMELANIN_SPECTRUM_SHA256,
        )
        self.assertEqual(
            hashlib.sha256(DEFAULT_PHEOMELANIN_SPECTRUM_PATH.read_bytes()).hexdigest(),
            PINNED_PHEOMELANIN_SPECTRUM_SHA256,
        )
        self.assertTrue(DEFAULT_FIXTURE.is_file())
        self.assertTrue(DEFAULT_ASSUMPTIONS.is_file())


if __name__ == "__main__":
    unittest.main()
