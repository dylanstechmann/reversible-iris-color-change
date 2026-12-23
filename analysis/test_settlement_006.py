#!/usr/bin/env python3
"""Unit and CLI regression tests for settlement-006 gate-readiness & contribution v4.

Verifies vendored Phase-1 pins (settlement_006_contract.py & scenario.json),
read-only G1..G5, G7 / M0..M6 gate-readiness summary emission & checking,
exact SHA-256 and byte-length pins for all 6 research/optics/gate artifacts
(plus 6 supporting optical/washout archive pins), exploratory virtual-cell
triage hooks (CellGemma, Arc State ST/SE, Tahoe-x1, LUNA (EPFL MLBio)) under
G0..G7 not_met, strict operations-contribution/4 compliance with empty
longevity_links / longevity_hallmarks / capabilities, fail-closed rejections,
zero host-workspace path leakage, and byte-identical preservation of all
settlement-001..005 artifacts and modules.
"""
from __future__ import annotations

import copy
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

from gate_readiness_summary import (  # noqa: E402
    DEFAULT_CIE_ILLUMINANT_PATH,
    DEFAULT_CIE_OBSERVER_PATH,
    DEFAULT_FEASIBILITY_VERDICT_PATH,
    DEFAULT_GATE_CRITERIA_PATH,
    DEFAULT_IRIS_CELL_SOURCING_PATH,
    DEFAULT_MILESTONE_LEDGER_PATH,
    DEFAULT_OPTICS_GATE_STATUS_PATH,
    DEFAULT_SCENARIO_V6_PATH,
    DEFAULT_SUMMARY_OUT_PATH,
    GATE_SUMMARY_SCHEMA,
    GateReadinessError,
    PINNED_SCENARIO_V6_BYTES,
    PINNED_SCENARIO_V6_SHA256,
    build_gate_readiness_summary,
)
from settlement_006_contract import (  # noqa: E402
    CONTRIBUTION_SCHEMA,
    PRIMARY_TIE_BREAK_MODE,
    REQUIRED_CONTRIBUTION_KEYS,
    SCENARIO_ID,
    SCENARIO_SCHEMA,
    canonical_json_bytes,
    load_scenario,
    load_strict_json,
    sha256_bytes,
    validate_contribution,
)
from settlement_006_contribution import (  # noqa: E402
    ACTIVE_DEPENDENCY_REPOS,
    ACTIVE_RESEARCH_SITES,
    DEFAULT_CONTRIBUTION_V6_PATH,
    ENCLOSED_HABITAT_SITES,
    GENERATED_BY_COMMAND,
    LONGEVITY_NOTE,
    PINNED_CONTRACT_V6_MODULE_BYTES,
    PINNED_CONTRACT_V6_MODULE_SHA256,
    VENDORED_CONTRACT_V6_MODULE_PATH,
    Settlement006ContributionError,
    build_settlement_006_contribution,
    load_pinned_scenario_v6,
)
from settlement_contribution import REPO_NAME, ZONE_ID  # noqa: E402

EXPECTED_GATE_SUMMARY_SHA256 = (
    "c8d4bfa41e127b24be0dc6d15a4eec72d9d6383fa492aabd236b880d8477931d"
)
EXPECTED_GATE_SUMMARY_BYTES = 21385

EXPECTED_CONTRIBUTION_V6_SHA256 = (
    "a53725d4b841532f1dee9624bc7bad823b43ee8e526efa2972a6e100e1106005"
)
EXPECTED_CONTRIBUTION_V6_BYTES = 12830

PRIOR_WAVE_PINS = (
    (REPO_ROOT / "examples/settlement-001/scenario.json", 6432, "7f0afd3e4553a3ba2560fba8256aba6ba68c4c8fb0c75b495e51cb2317f73e00"),
    (REPO_ROOT / "examples/settlement-001/contribution.json", 7594, "79defa13933f7c5e8e54626a211058407e269ad1f5125f1921e058f3bfa61b1c"),
    (REPO_ROOT / "examples/settlement-002/scenario.json", 9129, "6ea84242c01b3dfdb44ce62723e6de99651c0ccab531f7f120cfd0ea1b35e9ea"),
    (REPO_ROOT / "examples/settlement-002/contribution.json", 37454, "33f194d0c53329eb406f2fdd3c7d04551c7072b9bbd401ef182884c7f89ddc6e"),
    (REPO_ROOT / "examples/settlement-002/desk-handoff.json", 6872, "323263e3e38ab6987cb9e5601783b83a55d42c93ff3a64bd67591a128348d48b"),
    (REPO_ROOT / "examples/settlement-003/scenario.json", 11221, "c5ec0463af9f6ed752ff8cb39713ca837bd8c80b98f7d0114fa46f3c4c8219c6"),
    (REPO_ROOT / "examples/settlement-003/operations-contribution.json", 7001, "f8f65125fab9c1fbcb375f92f058f8da9c750f0edfd67b3309ac27f7a1a3d2db"),
    (ROOT / "settlement_operations.py", 43666, "fb45a5010c0db2917913efa9fc7dfab8d63b81b9a0612ff7718751b9122ec402"),
    (REPO_ROOT / "examples/settlement-004/scenario.json", 12094, "a6294aebab8d506ac3039c3cfb3256060952581cf8ce54d9908264246b12846b"),
    (REPO_ROOT / "examples/settlement-004/operations-contribution.json", 7989, "f93faba1831f8c4126d5e7e074be2d8629b2fccc5fc28360b52dfdf3141c763a"),
    (ROOT / "settlement_004_contract.py", 47100, "79caca0e4e5c874382bf08ba822a8ce6b73cd934e2cd99ef1244705afa416a47"),
    (ROOT / "settlement_004_contribution.py", 25465, "9c482541793f8933d18bb83a13ec997a3432d076cc7a3214e6bf836785129950"),
    (REPO_ROOT / "examples/settlement-005/scenario.json", 15581, "0be359efe13d7fd471f9e825d8a384507638dda0080895e984ff94ad61611217"),
    (REPO_ROOT / "examples/settlement-005/operations-contribution.json", 9962, "122a19bbec92255cdbd8fb0845b6855e65db84a7be4a28f01b5b4baa5f79cc09"),
    (ROOT / "settlement_005_contract.py", 66976, "e7835fac2ac0c7d4af753f0c92c229546ca0ee2c5e6a015a1b4ac8db3dfd5607"),
    (ROOT / "settlement_005_contribution.py", 30415, "5d059d3a2968ac8a6e441476da5607bfb537b746ea27eead83efffce8bac4b62"),
)


class VendoredSettlement006PinsTests(unittest.TestCase):
    def test_vendored_scenario_v6_and_contract_match_exact_bytes_and_sha256(self) -> None:
        raw_scen = DEFAULT_SCENARIO_V6_PATH.read_bytes()
        self.assertEqual(len(raw_scen), PINNED_SCENARIO_V6_BYTES)
        self.assertEqual(sha256_bytes(raw_scen), PINNED_SCENARIO_V6_SHA256)
        self.assertNotIn(b"\r\n", raw_scen)

        raw_contract = VENDORED_CONTRACT_V6_MODULE_PATH.read_bytes()
        self.assertEqual(len(raw_contract), PINNED_CONTRACT_V6_MODULE_BYTES)
        self.assertEqual(sha256_bytes(raw_contract), PINNED_CONTRACT_V6_MODULE_SHA256)
        self.assertNotIn(b"\r\n", raw_contract)

        scenario, actual_sha = load_pinned_scenario_v6(DEFAULT_SCENARIO_V6_PATH)
        self.assertEqual(actual_sha, PINNED_SCENARIO_V6_SHA256)
        self.assertEqual(scenario["schema"], SCENARIO_SCHEMA)
        self.assertEqual(scenario["scenario_id"], SCENARIO_ID)
        self.assertEqual(scenario["primary_tie_break_mode"], PRIMARY_TIE_BREAK_MODE)
        self.assertEqual(len(scenario["sites"]), 9)
        self.assertEqual(len(scenario["zones"]), 10)
        self.assertEqual(len(scenario["contributing_repos"]), 14)
        self.assertEqual(len(scenario["retired_repos"]), 6)

    def test_load_pinned_scenario_v6_fails_closed_on_sha_mismatch(self) -> None:
        with self.assertRaisesRegex(
            Settlement006ContributionError, "Scenario v6 SHA-256 mismatch"
        ):
            load_pinned_scenario_v6(
                DEFAULT_SCENARIO_V6_PATH, expected_scenario_sha256="0" * 64
            )


class GateReadinessSummaryTests(unittest.TestCase):
    def test_reemit_matches_committed_gate_readiness_summary_and_invariants(self) -> None:
        summary = build_gate_readiness_summary()
        rebuilt_bytes = canonical_json_bytes(summary)
        committed_bytes = DEFAULT_SUMMARY_OUT_PATH.read_bytes()

        self.assertEqual(rebuilt_bytes, committed_bytes)
        self.assertEqual(len(committed_bytes), EXPECTED_GATE_SUMMARY_BYTES)
        self.assertEqual(sha256_bytes(committed_bytes), EXPECTED_GATE_SUMMARY_SHA256)
        self.assertNotIn(b"\r", committed_bytes)
        self.assertTrue(committed_bytes.endswith(b"\n"))

        obj, _ = load_strict_json(DEFAULT_SUMMARY_OUT_PATH)
        self.assertEqual(obj["schema"], GATE_SUMMARY_SCHEMA)
        self.assertEqual(obj["scenario_id"], SCENARIO_ID)
        self.assertEqual(obj["scenario_sha256"], PINNED_SCENARIO_V6_SHA256)
        self.assertEqual(obj["repo"], REPO_NAME)
        self.assertEqual(obj["zone_id"], ZONE_ID)

        self.assertEqual(obj["overall_gate_status"], "not_started")
        self.assertIs(obj["owner_thresholds_confirmed"], False)
        self.assertIs(obj["owner_wet_lab_gates_pending"], True)
        self.assertIs(obj["human_intervention_authorized"], False)
        self.assertIs(obj["confirmatory_claim_allowed"], False)
        self.assertEqual(obj["committed_spend_usd"], 0)
        self.assertEqual(obj["quotes_sent"], 0)
        self.assertEqual(obj["contracts_signed"], 0)
        self.assertEqual(obj["facility_contacts_initiated"], 0)
        self.assertEqual(obj["longevity_links"], [])
        self.assertEqual(obj["longevity_hallmarks"], [])

        # Gates G1..G5, G7 all not_started and thresholds unconfirmed
        self.assertEqual(
            [g["gate_id"] for g in obj["gates"]],
            ["G1", "G2", "G3", "G4", "G5", "G7"],
        )
        for gate in obj["gates"]:
            self.assertEqual(gate["status"], "not_started")
            self.assertIs(gate["owner_thresholds_confirmed"], False)

        # Milestones M0..M6 with $0 committed spend and 0 quotes sent
        self.assertEqual(
            [m["milestone_id"] for m in obj["milestones"]],
            ["M0", "M1", "M2", "M3", "M4", "M5", "M6"],
        )
        for ms in obj["milestones"]:
            self.assertEqual(ms["committed_spend_usd"], 0)
            self.assertEqual(ms["quotes_sent"], 0)
            if ms["milestone_id"] == "M0":
                self.assertEqual(ms["status"], "in_progress_owner_actions_pending")
            else:
                self.assertEqual(ms["status"], "not_started")

        # Exact 6 pinned research/optics/gate artifacts + 6 optical/washout archive pins
        self.assertEqual(len(obj["pinned_artifacts"]), 6)
        self.assertEqual(len(obj["pinned_optics_and_washout_reference_artifacts"]), 6)
        for pin in obj["pinned_artifacts"] + obj["pinned_optics_and_washout_reference_artifacts"]:
            rel_path = pin["path"]
            self.assertFalse(rel_path.startswith("/"))
            target = REPO_ROOT / rel_path
            self.assertTrue(target.is_file(), f"missing pinned file {rel_path}")
            raw = target.read_bytes()
            self.assertEqual(len(raw), pin["bytes"])
            self.assertEqual(sha256_bytes(raw), pin["sha256"])

        # Virtual-cell exploratory triage hooks
        hooks_sec = obj["virtual_cell_in_silico_triage_hooks"]
        self.assertEqual(hooks_sec["counterpart_repo"], "regen-workbench")
        self.assertEqual(hooks_sec["evidence_depth"], "in_silico_or_synthetic_only")
        self.assertEqual(hooks_sec["gates_status"], "G0..G7 not_met")
        self.assertIs(hooks_sec["human_intervention_authorized"], False)
        self.assertIs(hooks_sec["confirmatory_claim_allowed"], False)
        self.assertIs(hooks_sec["substitutes_for_wet_lab_or_g1_g5_evidence"], False)
        self.assertIs(hooks_sec["longevity_claim_imported"], False)
        self.assertEqual(
            [h["tool_name"] for h in hooks_sec["hooks"]],
            ["CellGemma", "Arc State ST/SE", "Tahoe-x1", "LUNA (EPFL MLBio)"],
        )
        for hook in hooks_sec["hooks"]:
            self.assertEqual(hook["provider_repo"], "regen-workbench")
            self.assertEqual(hook["evidence_depth"], "in_silico_or_synthetic_only")
            self.assertEqual(hook["gates_status"], "G0..G7 not_met")
            self.assertIs(hook["human_intervention_authorized"], False)
            self.assertIs(hook["confirmatory_claim_allowed"], False)

    def test_gate_readiness_fails_closed_on_pin_mismatch(self) -> None:
        with self.assertRaisesRegex(GateReadinessError, "Milestone and budget ledger"):
            build_gate_readiness_summary(expected_milestone_ledger_sha256="0" * 64)
        with self.assertRaisesRegex(GateReadinessError, "Optics v1 measured-melanin gate status"):
            build_gate_readiness_summary(expected_optics_gate_status_sha256="a" * 64)


class Settlement006ContributionTests(unittest.TestCase):
    def test_reemit_matches_committed_contribution_v4_and_passes_validator(self) -> None:
        scenario, scenario_sha = load_scenario(DEFAULT_SCENARIO_V6_PATH)
        contribution = build_settlement_006_contribution()
        rebuilt_bytes = canonical_json_bytes(contribution)
        committed_bytes = DEFAULT_CONTRIBUTION_V6_PATH.read_bytes()

        self.assertEqual(rebuilt_bytes, committed_bytes)
        self.assertEqual(len(committed_bytes), EXPECTED_CONTRIBUTION_V6_BYTES)
        self.assertEqual(sha256_bytes(committed_bytes), EXPECTED_CONTRIBUTION_V6_SHA256)
        self.assertNotIn(b"\r", committed_bytes)
        self.assertTrue(committed_bytes.endswith(b"\n"))

        committed_obj, _ = load_strict_json(DEFAULT_CONTRIBUTION_V6_PATH)
        self.assertEqual(set(committed_obj.keys()), REQUIRED_CONTRIBUTION_KEYS)
        self.assertEqual(committed_obj["schema"], CONTRIBUTION_SCHEMA)
        self.assertEqual(committed_obj["scenario_id"], SCENARIO_ID)
        self.assertEqual(committed_obj["scenario_sha256"], PINNED_SCENARIO_V6_SHA256)
        self.assertEqual(committed_obj["repo"], REPO_NAME)
        self.assertEqual(committed_obj["zone_id"], ZONE_ID)
        self.assertEqual(committed_obj["generated_by"], GENERATED_BY_COMMAND)

        errors = validate_contribution(
            committed_obj, scenario, scenario_sha, repo_root=REPO_ROOT, raise_on_error=False
        )
        self.assertEqual(errors, [])

    def test_zero_longevity_claims_tasks_dependencies_and_source_refs(self) -> None:
        contribution = build_settlement_006_contribution()
        self.assertEqual(contribution["capabilities"], [])
        self.assertEqual(contribution["longevity_links"], [])
        self.assertEqual(contribution["longevity_note"], LONGEVITY_NOTE)
        self.assertEqual(len(ENCLOSED_HABITAT_SITES), 6)

        tasks = contribution["tasks"]
        self.assertEqual(len(tasks), 5)
        tasks_by_id = {t["task_id"]: t for t in tasks}
        self.assertIn(f"{REPO_NAME}:gate-readiness-and-triage-hook-audit", tasks_by_id)
        for task in tasks:
            self.assertEqual(task["zone_id"], ZONE_ID)
            self.assertEqual(tuple(task["site_ids"]), ACTIVE_RESEARCH_SITES)
            self.assertNotIn("satellite-platform", task["site_ids"])
            self.assertNotIn("earth-surface-rural-florida", task["site_ids"])
            self.assertEqual(task["required_skills"], ["data_review_evidence"])
            self.assertEqual(task["longevity_hallmarks"], [])
            self.assertTrue((REPO_ROOT / task["source_ref"]).is_file())

        deps_by_repo = {d["on_repo"]: d["reason"] for d in contribution["dependencies"]}
        self.assertEqual(set(deps_by_repo.keys()), set(ACTIVE_DEPENDENCY_REPOS))
        self.assertNotIn("regen-benchmark-kit", deps_by_repo)
        for tool_name in ("CellGemma", "Arc State ST/SE", "Tahoe-x1", "LUNA (EPFL MLBio)"):
            self.assertIn(tool_name, deps_by_repo["regen-workbench"])

    def test_contract_rejects_retired_dependency_and_non_overclaiming_violations(self) -> None:
        scenario, scenario_sha = load_scenario(DEFAULT_SCENARIO_V6_PATH)
        base = build_settlement_006_contribution()

        retired_dep = copy.deepcopy(base)
        retired_dep["dependencies"].append(
            {"on_repo": "regen-benchmark-kit", "reason": "retired negative test"}
        )
        self.assertTrue(
            any(
                "retired" in e and "regen-benchmark-kit" in e
                for e in validate_contribution(
                    retired_dep, scenario, scenario_sha, repo_root=REPO_ROOT, raise_on_error=False
                )
            )
        )

        no_note = copy.deepcopy(base)
        no_note["longevity_note"] = ""
        self.assertTrue(
            any(
                "longevity_note" in e
                for e in validate_contribution(
                    no_note, scenario, scenario_sha, repo_root=REPO_ROOT, raise_on_error=False
                )
            )
        )

    def test_no_host_workspace_paths_in_settlement_006_files(self) -> None:
        forbidden = "/" + "workspace/"
        for rel in (
            "analysis/gate_readiness_summary.py",
            "analysis/settlement_006_contribution.py",
            "analysis/test_settlement_006.py",
            "docs/settlement-006.md",
            "examples/settlement-006/scenario.json",
            "examples/settlement-006/gate-readiness-summary.json",
            "examples/settlement-006/operations-contribution.json",
        ):
            text = (REPO_ROOT / rel).read_text(encoding="utf-8")
            self.assertNotIn(forbidden, text, f"host workspace path found in {rel}")


class Settlement006CLITests(unittest.TestCase):
    def test_gate_readiness_and_contribution_clis_and_guardrails(self) -> None:
        for script_name in ("gate_readiness_summary.py", "settlement_006_contribution.py"):
            proc = subprocess.run(
                [sys.executable, "-B", str(ROOT / script_name), "check"],
                cwd=str(REPO_ROOT),
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertIn("OK:", proc.stdout)

        val_proc = subprocess.run(
            [
                sys.executable,
                "-B",
                str(VENDORED_CONTRACT_V6_MODULE_PATH),
                "validate-contribution",
                str(DEFAULT_CONTRIBUTION_V6_PATH),
                "--scenario",
                str(DEFAULT_SCENARIO_V6_PATH),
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

        with tempfile.TemporaryDirectory() as tmp:
            gate_out = Path(tmp) / "gate.json"
            g_emit = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(ROOT / "gate_readiness_summary.py"),
                    "emit",
                    "--out",
                    str(gate_out),
                ],
                cwd=str(REPO_ROOT),
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(g_emit.returncode, 0, g_emit.stderr)
            self.assertEqual(gate_out.read_bytes(), DEFAULT_SUMMARY_OUT_PATH.read_bytes())

            tampered_gate = Path(tmp) / "tampered-gate.json"
            tampered_gate.write_bytes(gate_out.read_bytes() + b"\n")
            g_drift = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(ROOT / "gate_readiness_summary.py"),
                    "check",
                    "--summary",
                    str(tampered_gate),
                ],
                cwd=str(REPO_ROOT),
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(g_drift.returncode, 2)
            self.assertIn("DRIFT:", g_drift.stderr)

            contrib_out = Path(tmp) / "contrib.json"
            c_emit = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(ROOT / "settlement_006_contribution.py"),
                    "emit-settlement-006",
                    "--out",
                    str(contrib_out),
                ],
                cwd=str(REPO_ROOT),
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(c_emit.returncode, 0, c_emit.stderr)
            self.assertEqual(
                contrib_out.read_bytes(), DEFAULT_CONTRIBUTION_V6_PATH.read_bytes()
            )

            link_out = Path(tmp) / "link.json"
            os.symlink(contrib_out, link_out)
            sym_proc = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(ROOT / "settlement_006_contribution.py"),
                    "emit-settlement-006",
                    "--out",
                    str(link_out),
                ],
                cwd=str(REPO_ROOT),
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(sym_proc.returncode, 2)
            self.assertIn("symlink", sym_proc.stderr)

            for protected in (
                DEFAULT_SCENARIO_V6_PATH,
                VENDORED_CONTRACT_V6_MODULE_PATH,
                DEFAULT_MILESTONE_LEDGER_PATH,
                DEFAULT_FEASIBILITY_VERDICT_PATH,
                DEFAULT_IRIS_CELL_SOURCING_PATH,
                DEFAULT_GATE_CRITERIA_PATH,
                DEFAULT_OPTICS_GATE_STATUS_PATH,
                DEFAULT_CIE_OBSERVER_PATH,
                DEFAULT_CIE_ILLUMINANT_PATH,
                REPO_ROOT / "examples/settlement-005/operations-contribution.json",
            ):
                prot_proc = subprocess.run(
                    [
                        sys.executable,
                        "-B",
                        str(ROOT / "settlement_006_contribution.py"),
                        "emit-settlement-006",
                        "--out",
                        str(protected),
                    ],
                    cwd=str(REPO_ROOT),
                    capture_output=True,
                    text=True,
                    check=False,
                )
                self.assertEqual(prot_proc.returncode, 2)
                self.assertIn("protected pinned input", prot_proc.stderr)

    def test_settlement_001_through_005_remain_byte_identical(self) -> None:
        for path, expected_bytes, expected_sha in PRIOR_WAVE_PINS:
            with self.subTest(path=str(path.relative_to(REPO_ROOT))):
                raw = path.read_bytes()
                self.assertEqual(len(raw), expected_bytes)
                self.assertEqual(sha256_bytes(raw), expected_sha)


if __name__ == "__main__":
    unittest.main()
