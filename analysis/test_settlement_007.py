#!/usr/bin/env python3
"""Unit and CLI regression tests for settlement-007 virtual-cell fixtures & contribution v5.

Verifies:
- Byte-exact vendored Phase-1A pins (settlement_007_contract.py & scenario.json),
- All 6 GSE199013 anterior-stromal melanocyte vs posterior-IPE offline dry-run
  fixtures + manifest.json (anchored to 57,422 nuclei, 6 overlapping donor labels,
  18 pigment/selectivity genes, 4 predeclared Phase-1 compounds, and pinned 529-aa
  human TYR P14679 FASTA),
- Strict operations-contribution/5 compliance with empty capabilities, empty
  longevity_links, empty longevity_hallmarks on all 5 tasks, and 6 fail-closed
  virtual_cell_tool_hooks capped at in_silico_or_synthetic_only,
- Fail-closed negative rejections, CLI drift/symlink/protected-path guardrails,
- Zero host-workspace path leakage,
- Byte-identical preservation of settlement-001..006 and pinned research/optics/atlas files.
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
)
from settlement_007_contract import (  # noqa: E402
    CONTRIBUTION_SCHEMA,
    OPTIONAL_CONTRIBUTION_KEYS,
    PRIMARY_TIE_BREAK_MODE,
    REQUIRED_CONTRIBUTION_KEYS,
    SCENARIO_ID,
    SCENARIO_SCHEMA,
    VIRTUAL_CELL_EVIDENCE_DEPTH_CAP,
    canonical_json_bytes,
    load_scenario,
    load_strict_json,
    sha256_bytes,
    validate_contribution,
)
from settlement_007_contribution import (  # noqa: E402
    ACTIVE_DEPENDENCY_REPOS,
    ACTIVE_RESEARCH_SITES,
    DEFAULT_CONTRIBUTION_V7_PATH,
    ENCLOSED_HABITAT_SITES,
    GENERATED_BY_COMMAND,
    LONGEVITY_NOTE,
    PINNED_CONTRACT_V7_MODULE_BYTES,
    PINNED_CONTRACT_V7_MODULE_SHA256,
    VENDORED_CONTRACT_V7_MODULE_PATH,
    Settlement007ContributionError,
    build_settlement_007_contribution,
    load_pinned_scenario_v7,
)
from settlement_contribution import REPO_NAME, ZONE_ID  # noqa: E402
from virtual_cell_request_fixtures import (  # noqa: E402
    ADAPTER_STATUS,
    ANCHORED_GENE_PANEL,
    DEFAULT_ATLAS_SUMMARY_PATH,
    DEFAULT_FIXTURES_DIR,
    DEFAULT_SCENARIO_V7_PATH,
    FIXTURE_FILENAMES,
    GATES_STATUS,
    MANIFEST_SCHEMA,
    PHASE1_COMPOUNDS,
    PINNED_ATLAS_SUMMARY_BYTES,
    PINNED_ATLAS_SUMMARY_SHA256,
    PINNED_SCENARIO_V7_BYTES,
    PINNED_SCENARIO_V7_SHA256,
    TPC2_A1_P_DRY_RUN_PLACEHOLDER_SMILES,
    VirtualCellFixtureError,
    build_virtual_cell_fixtures,
    validate_fixture_payload,
)

EXPECTED_CONTRIBUTION_V7_SHA256 = (
    "391c49705da0cba5f3ebbc83ae63b7ce913a333e47106d82d43487959576064e"
)
EXPECTED_CONTRIBUTION_V7_BYTES = 19458

EXPECTED_MANIFEST_SHA256 = (
    "04824aeef8c3dde2b4bf64cf4015fbcceab917e3262e62218962384ab539471a"
)
EXPECTED_MANIFEST_BYTES = 15414

EXPECTED_FIXTURE_PINS: dict[str, tuple[int, str, str, int, str]] = {
    "arc-state-se-gse199013-donors.json": (
        2109,
        "f4050edf7c5c29f9048a94213d9ab2f63ef3b2506645529f5d290250e7597c38",
        "arc-state-se-request/1",
        1981,
        "fcf7efc07f1ddfe2c0024d3b7f39fc75940b1b049fc894ebb8184d6c7e18aceb",
    ),
    "arc-state-st-iris-selectivity.json": (
        2301,
        "271c1fa1a4e99ff8c8aae5fa5085a3565c5dd0eb099c6f8582bcd3d88bb610aa",
        "arc-state-st-request/1",
        2156,
        "aad108bf3e4b301b078d2f91af9880ddc5022ee39e2d8784ef0215dc18c68b7f",
    ),
    "cellgemma-iris-melanocyte.json": (
        2342,
        "803c96f1a08e33a66d9df51cff98978d03d105e72e594c968f258f06002c219f",
        "cellgemma-perturbation-request/1",
        2144,
        "b7d60479c5e485b4ad24ad8be9b12381c178e5d7ebeae96fe8105ad87271b884",
    ),
    "luna-iris-stroma-ipe-3d.json": (
        2172,
        "4732072bf75f35847615d530c7e90cb19f45f08bb4832beeb8a4f3dbd4da8b62",
        "luna-spatial-request/1",
        2036,
        "114f413e7cafd5d690c3bb446725738871f4301ff1e92cfda481fe96e3ad8ffa",
    ),
    "omtx-tyr-tpcn2-screen.json": (
        3563,
        "e345251761e5bb454a0ce125f2eb95a39df0fb1a37a2d16c3bef6a9c1959b44b",
        "omtx-screen-request/1",
        3230,
        "59dcd92bcbde71133e5afe4eb2396a5f8124aeb3d0313d85bbd36a309454fc87",
    ),
    "tahoe-x1-iris-compounds.json": (
        3015,
        "f3b1bda3061d5bcb88223efe54dea64a6edef934ff99ea869734c9370e3ba9eb",
        "tahoe-x1-request/1",
        2604,
        "76298cfd0c92acec00f7cebb1631bdd7db87d277bbcae01b418df0a57d67b10f",
    ),
}

PRIOR_AND_PINNED_ARTIFACT_PINS = (
    (REPO_ROOT / "examples/settlement-001/scenario.json", 6432, "7f0afd3e4553a3ba2560fba8256aba6ba68c4c8fb0c75b495e51cb2317f73e00"),
    (REPO_ROOT / "examples/settlement-002/contribution.json", 37454, "33f194d0c53329eb406f2fdd3c7d04551c7072b9bbd401ef182884c7f89ddc6e"),
    (REPO_ROOT / "examples/settlement-003/operations-contribution.json", 7001, "f8f65125fab9c1fbcb375f92f058f8da9c750f0edfd67b3309ac27f7a1a3d2db"),
    (REPO_ROOT / "examples/settlement-004/operations-contribution.json", 7989, "f93faba1831f8c4126d5e7e074be2d8629b2fccc5fc28360b52dfdf3141c763a"),
    (REPO_ROOT / "examples/settlement-005/operations-contribution.json", 9962, "122a19bbec92255cdbd8fb0845b6855e65db84a7be4a28f01b5b4baa5f79cc09"),
    (REPO_ROOT / "examples/settlement-006/scenario.json", 16069, "ede4fbba0218b1fc2a05c4cf329e0730f952c81094161a45395d13ed16e92ff8"),
    (REPO_ROOT / "examples/settlement-006/gate-readiness-summary.json", 21385, "c8d4bfa41e127b24be0dc6d15a4eec72d9d6383fa492aabd236b880d8477931d"),
    (REPO_ROOT / "examples/settlement-006/operations-contribution.json", 12830, "a53725d4b841532f1dee9624bc7bad823b43ee8e526efa2972a6e100e1106005"),
    (ROOT / "settlement_006_contract.py", 96957, "334ecabac318a5b1de02e80c9c0de48862f680bea3ca8269428d02e5cadc6aca"),
    (ROOT / "settlement_006_contribution.py", 32927, "f824b558f541789974b10b0de9f48023d65a80da868296fc5b1d9446732b37c2"),
    (ROOT / "gate_readiness_summary.py", 44578, "02e599219b396fff93a7b2db0576a0a62c50b3f22660f5ca7d07b5a8ddc7bd8a"),
    (DEFAULT_ATLAS_SUMMARY_PATH, PINNED_ATLAS_SUMMARY_BYTES, PINNED_ATLAS_SUMMARY_SHA256),
    (DEFAULT_GATE_CRITERIA_PATH, 4413, "ce3c52322065695cc926b78c3cc00901d7a078d1d63c809fb72cb410eb848f96"),
    (DEFAULT_OPTICS_GATE_STATUS_PATH, 441, "ec7c77b66cd5ea073c1c79883b0f5da58832250ad1dcc7595f6e87de66600580"),
    (DEFAULT_IRIS_CELL_SOURCING_PATH, 8212, "3d9f0ea2e6fc4c06f38434b70210f110f6f45f1434074ec4c9a4a309dacf7166"),
)


class VendoredSettlement007PinsTests(unittest.TestCase):
    def test_vendored_scenario_v7_and_contract_match_exact_bytes_and_sha256(self) -> None:
        raw_scen = DEFAULT_SCENARIO_V7_PATH.read_bytes()
        self.assertEqual(len(raw_scen), PINNED_SCENARIO_V7_BYTES)
        self.assertEqual(sha256_bytes(raw_scen), PINNED_SCENARIO_V7_SHA256)
        self.assertNotIn(b"\r\n", raw_scen)

        raw_contract = VENDORED_CONTRACT_V7_MODULE_PATH.read_bytes()
        self.assertEqual(len(raw_contract), PINNED_CONTRACT_V7_MODULE_BYTES)
        self.assertEqual(sha256_bytes(raw_contract), PINNED_CONTRACT_V7_MODULE_SHA256)
        self.assertNotIn(b"\r\n", raw_contract)

        scenario, actual_sha = load_pinned_scenario_v7(DEFAULT_SCENARIO_V7_PATH)
        self.assertEqual(actual_sha, PINNED_SCENARIO_V7_SHA256)
        self.assertEqual(scenario["schema"], SCENARIO_SCHEMA)
        self.assertEqual(scenario["scenario_id"], SCENARIO_ID)
        self.assertEqual(scenario["primary_tie_break_mode"], PRIMARY_TIE_BREAK_MODE)
        self.assertEqual(len(scenario["sites"]), 9)
        self.assertEqual(len(scenario["zones"]), 10)
        self.assertEqual(len(scenario["contributing_repos"]), 14)
        self.assertEqual(len(scenario["retired_repos"]), 6)

    def test_load_pinned_scenario_v7_fails_closed_on_sha_mismatch(self) -> None:
        with self.assertRaisesRegex(
            Settlement007ContributionError, "Scenario v7 SHA-256 mismatch"
        ):
            load_pinned_scenario_v7(
                DEFAULT_SCENARIO_V7_PATH, expected_scenario_sha256="0" * 64
            )


class VirtualCellFixturesTests(unittest.TestCase):
    def test_reemit_matches_committed_fixtures_and_manifest_and_standing_invariants(self) -> None:
        fixtures_by_name, manifest = build_virtual_cell_fixtures()
        self.assertEqual(tuple(sorted(fixtures_by_name.keys())), FIXTURE_FILENAMES)

        manifest_bytes = canonical_json_bytes(manifest)
        committed_manifest_bytes = (DEFAULT_FIXTURES_DIR / "manifest.json").read_bytes()
        self.assertEqual(manifest_bytes, committed_manifest_bytes)
        self.assertEqual(len(committed_manifest_bytes), EXPECTED_MANIFEST_BYTES)
        self.assertEqual(sha256_bytes(committed_manifest_bytes), EXPECTED_MANIFEST_SHA256)
        self.assertNotIn(b"\r", committed_manifest_bytes)
        self.assertTrue(committed_manifest_bytes.endswith(b"\n"))

        committed_manifest, _ = load_strict_json(DEFAULT_FIXTURES_DIR / "manifest.json")
        self.assertEqual(committed_manifest["schema"], MANIFEST_SCHEMA)
        self.assertEqual(committed_manifest["scenario_id"], SCENARIO_ID)
        self.assertEqual(committed_manifest["scenario_sha256"], PINNED_SCENARIO_V7_SHA256)
        self.assertEqual(committed_manifest["repo"], REPO_NAME)
        self.assertEqual(committed_manifest["zone_id"], ZONE_ID)
        self.assertEqual(committed_manifest["evidence_depth_cap"], VIRTUAL_CELL_EVIDENCE_DEPTH_CAP)
        self.assertEqual(committed_manifest["adapter_status"], ADAPTER_STATUS)
        self.assertEqual(committed_manifest["gates_status"], GATES_STATUS)
        self.assertIs(committed_manifest["owner_thresholds_confirmed"], False)
        self.assertIs(committed_manifest["owner_wet_lab_gates_pending"], True)
        self.assertEqual(committed_manifest["committed_spend_usd"], 0)
        self.assertEqual(committed_manifest["quotes_sent"], 0)
        self.assertIs(committed_manifest["human_intervention_authorized"], False)
        self.assertIs(committed_manifest["confirmatory_claim_allowed"], False)
        self.assertIs(committed_manifest["clinical_or_therapeutic_authorized"], False)
        self.assertIs(committed_manifest["wet_lab_validation_required"], True)
        self.assertIs(committed_manifest["old_fraction_isotope_tracking_substituted"], False)
        self.assertEqual(committed_manifest["longevity_links"], [])
        self.assertEqual(committed_manifest["longevity_hallmarks"], [])

        # GSE199013 atlas pin & donor overlap caveat
        atlas_pin = committed_manifest["atlas_pin"]
        self.assertEqual(atlas_pin["path"], "analysis/iris-atlas-run-2026-10-17/summary.json")
        self.assertEqual(atlas_pin["bytes"], PINNED_ATLAS_SUMMARY_BYTES)
        self.assertEqual(atlas_pin["sha256"], PINNED_ATLAS_SUMMARY_SHA256)
        self.assertEqual(atlas_pin["source_accession"], "GSE199013")
        self.assertEqual(atlas_pin["n_primary_nuclei_analyzed"], 57422)
        self.assertEqual(atlas_pin["overlapping_donor_label_count"], 6)
        self.assertEqual(atlas_pin["cell_type_counts"]["Uveal_Melanocyte"], 17811)
        self.assertEqual(atlas_pin["cell_type_counts"]["Iris_PPE"], 15583)
        self.assertEqual(atlas_pin["cell_type_counts"]["Iris_Fibro"], 11909)
        self.assertEqual(atlas_pin["cell_type_counts"]["Iris_APE"], 9417)
        self.assertIn("not independent", atlas_pin["donor_label_overlap_caveat"].lower())

        # Anchored 18 genes and 4 Phase-1 compounds
        self.assertEqual(
            tuple(committed_manifest["anchored_gene_panel"]["all_genes_sorted"]),
            ANCHORED_GENE_PANEL,
        )
        self.assertEqual(committed_manifest["anchored_gene_panel"]["total_genes"], 18)
        self.assertEqual(
            tuple(c["name"] for c in committed_manifest["anchored_phase1_compounds"]),
            PHASE1_COMPOUNDS,
        )

        # Verify all 6 fixture files and exact compact/file digests
        entries_by_file = {item["filename"]: item for item in committed_manifest["fixtures"]}
        self.assertEqual(set(entries_by_file.keys()), set(FIXTURE_FILENAMES))

        for filename, (exp_bytes, exp_sha, exp_schema, exp_cbytes, exp_csha) in EXPECTED_FIXTURE_PINS.items():
            fpath = DEFAULT_FIXTURES_DIR / filename
            raw = fpath.read_bytes()
            self.assertEqual(raw, canonical_json_bytes(fixtures_by_name[filename]))
            self.assertEqual(len(raw), exp_bytes)
            self.assertEqual(sha256_bytes(raw), exp_sha)
            self.assertNotIn(b"\r", raw)
            self.assertTrue(raw.endswith(b"\n"))

            obj, _ = load_strict_json(fpath)
            self.assertEqual(obj["schema_version"], exp_schema)
            self.assertEqual(obj["target_repo"], REPO_NAME)

            entry = entries_by_file[filename]
            self.assertEqual(entry["bytes"], exp_bytes)
            self.assertEqual(entry["sha256"], exp_sha)
            self.assertEqual(entry["canonical_compact_bytes"], exp_cbytes)
            self.assertEqual(entry["canonical_compact_sha256"], exp_csha)
            self.assertEqual(entry["adapter_status"], ADAPTER_STATUS)
            self.assertEqual(entry["evidence_depth_cap"], VIRTUAL_CELL_EVIDENCE_DEPTH_CAP)
            self.assertIs(entry["wet_lab_validation_required"], True)
            self.assertIs(entry["clinical_or_therapeutic_authorized"], False)
            self.assertIs(entry["human_intervention_authorized"], False)
            self.assertIs(entry["confirmatory_claim_allowed"], False)
            self.assertIs(entry["old_fraction_isotope_tracking_substituted"], False)

            compact = validate_fixture_payload(entry["adapter_id"], obj)
            self.assertEqual(len(compact), exp_cbytes)
            self.assertEqual(sha256_bytes(compact), exp_csha)

        # Check specific biological content of fixtures
        cg = fixtures_by_name["cellgemma-iris-melanocyte.json"]
        self.assertEqual(tuple(cg["genes"]), ANCHORED_GENE_PANEL)

        tx1 = fixtures_by_name["tahoe-x1-iris-compounds.json"]
        self.assertEqual(tuple(tx1["genes"]), ANCHORED_GENE_PANEL)
        tx1_by_name = {c["name"]: c for c in tx1["compounds"]}
        for cmpd in PHASE1_COMPOUNDS:
            self.assertIn(cmpd, tx1_by_name)
        self.assertEqual(tx1_by_name["TPC2-A1-P"]["smiles"], TPC2_A1_P_DRY_RUN_PLACEHOLDER_SMILES)
        self.assertIn("placeholder", tx1_by_name["TPC2-A1-P"]["role"])

        omtx = fixtures_by_name["omtx-tyr-tpcn2-screen.json"]
        self.assertEqual(omtx["target_chembl_id"], "CHEMBL1973")
        self.assertEqual(len(omtx["protein_sequence"]), 529)
        self.assertTrue(omtx["protein_sequence"].startswith("MLLAVLYCLL"))

    def test_fixture_builder_and_validator_fail_closed(self) -> None:
        with self.assertRaisesRegex(VirtualCellFixtureError, "GSE199013 iris atlas"):
            build_virtual_cell_fixtures(expected_atlas_sha256="0" * 64)
        with self.assertRaisesRegex(VirtualCellFixtureError, "Scenario v7 SHA-256 mismatch"):
            build_virtual_cell_fixtures(expected_scenario_sha256="f" * 64)

        fixtures_by_name, _ = build_virtual_cell_fixtures()
        bad_cg = copy.deepcopy(fixtures_by_name["cellgemma-iris-melanocyte.json"])
        bad_cg["notes"] = "leaked /" + "workspace/iris-color-without-contacts"
        with self.assertRaisesRegex(VirtualCellFixtureError, "host filesystem paths"):
            validate_fixture_payload("cellgemma", bad_cg)

        bad_omtx = copy.deepcopy(fixtures_by_name["omtx-tyr-tpcn2-screen.json"])
        bad_omtx["hub_model"] = "unknown-model"
        with self.assertRaisesRegex(VirtualCellFixtureError, "hub_model"):
            validate_fixture_payload("omtx", bad_omtx)


class Settlement007ContributionTests(unittest.TestCase):
    def test_reemit_matches_committed_contribution_v5_and_passes_validator(self) -> None:
        scenario, scenario_sha = load_scenario(DEFAULT_SCENARIO_V7_PATH)
        contribution = build_settlement_007_contribution()
        rebuilt_bytes = canonical_json_bytes(contribution)
        committed_bytes = DEFAULT_CONTRIBUTION_V7_PATH.read_bytes()

        self.assertEqual(rebuilt_bytes, committed_bytes)
        self.assertEqual(len(committed_bytes), EXPECTED_CONTRIBUTION_V7_BYTES)
        self.assertEqual(sha256_bytes(committed_bytes), EXPECTED_CONTRIBUTION_V7_SHA256)
        self.assertNotIn(b"\r", committed_bytes)
        self.assertTrue(committed_bytes.endswith(b"\n"))

        committed_obj, _ = load_strict_json(DEFAULT_CONTRIBUTION_V7_PATH)
        self.assertEqual(
            set(committed_obj.keys()),
            REQUIRED_CONTRIBUTION_KEYS | OPTIONAL_CONTRIBUTION_KEYS,
        )
        self.assertEqual(committed_obj["schema"], CONTRIBUTION_SCHEMA)
        self.assertEqual(committed_obj["scenario_id"], SCENARIO_ID)
        self.assertEqual(committed_obj["scenario_sha256"], PINNED_SCENARIO_V7_SHA256)
        self.assertEqual(committed_obj["repo"], REPO_NAME)
        self.assertEqual(committed_obj["zone_id"], ZONE_ID)
        self.assertEqual(committed_obj["generated_by"], GENERATED_BY_COMMAND)

        errors = validate_contribution(
            committed_obj, scenario, scenario_sha, repo_root=REPO_ROOT, raise_on_error=False
        )
        self.assertEqual(errors, [])

    def test_zero_longevity_claims_tasks_hooks_dependencies_and_source_refs(self) -> None:
        contribution = build_settlement_007_contribution()
        self.assertEqual(contribution["capabilities"], [])
        self.assertEqual(contribution["longevity_links"], [])
        self.assertEqual(contribution["longevity_note"], LONGEVITY_NOTE)
        self.assertEqual(len(ENCLOSED_HABITAT_SITES), 6)

        tasks = contribution["tasks"]
        self.assertEqual(len(tasks), 5)
        for task in tasks:
            self.assertEqual(task["zone_id"], ZONE_ID)
            self.assertEqual(tuple(task["site_ids"]), ACTIVE_RESEARCH_SITES)
            self.assertNotIn("satellite-platform", task["site_ids"])
            self.assertNotIn("earth-surface-rural-florida", task["site_ids"])
            self.assertEqual(task["required_skills"], ["data_review_evidence"])
            self.assertEqual(task["longevity_hallmarks"], [])
            self.assertTrue((REPO_ROOT / task["source_ref"]).is_file())

        hooks = contribution["virtual_cell_tool_hooks"]
        self.assertEqual(len(hooks), 6)
        self.assertEqual([h["hook_id"] for h in hooks], sorted(h["hook_id"] for h in hooks))
        self.assertEqual(
            {h["model_family"] for h in hooks},
            {"arc-state-se", "arc-state-st", "cellgemma", "luna-epfl", "omtx-hosted-bio", "tahoe-x1"},
        )
        for hook in hooks:
            self.assertEqual(hook["adapter_status"], ADAPTER_STATUS)
            self.assertEqual(hook["evidence_depth_cap"], VIRTUAL_CELL_EVIDENCE_DEPTH_CAP)
            self.assertIs(hook["wet_lab_validation_required"], True)
            self.assertIs(hook["clinical_or_therapeutic_authorized"], False)
            self.assertTrue((REPO_ROOT / hook["source_ref"]).is_file())

        deps_by_repo = {d["on_repo"]: d["reason"] for d in contribution["dependencies"]}
        self.assertEqual(set(deps_by_repo.keys()), set(ACTIVE_DEPENDENCY_REPOS))
        self.assertNotIn("regen-benchmark-kit", deps_by_repo)

    def test_contract_rejects_hook_elevation_and_retired_dependencies(self) -> None:
        scenario, scenario_sha = load_scenario(DEFAULT_SCENARIO_V7_PATH)
        base = build_settlement_007_contribution()

        elevated = copy.deepcopy(base)
        elevated["virtual_cell_tool_hooks"][0]["evidence_depth_cap"] = "E1_in_vitro_or_correlative"
        self.assertTrue(
            any(
                "evidence_depth_cap" in e
                for e in validate_contribution(
                    elevated, scenario, scenario_sha, repo_root=REPO_ROOT, raise_on_error=False
                )
            )
        )

        no_wet_lab = copy.deepcopy(base)
        no_wet_lab["virtual_cell_tool_hooks"][0]["wet_lab_validation_required"] = False
        self.assertTrue(
            any(
                "wet_lab_validation_required" in e
                for e in validate_contribution(
                    no_wet_lab, scenario, scenario_sha, repo_root=REPO_ROOT, raise_on_error=False
                )
            )
        )

        clin_auth = copy.deepcopy(base)
        clin_auth["virtual_cell_tool_hooks"][0]["clinical_or_therapeutic_authorized"] = True
        self.assertTrue(
            any(
                "clinical_or_therapeutic_authorized" in e
                for e in validate_contribution(
                    clin_auth, scenario, scenario_sha, repo_root=REPO_ROOT, raise_on_error=False
                )
            )
        )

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

    def test_no_host_workspace_paths_in_settlement_007_files(self) -> None:
        forbidden = "/" + "workspace/"
        paths = [
            "analysis/virtual_cell_request_fixtures.py",
            "analysis/settlement_007_contribution.py",
            "analysis/test_settlement_007.py",
            "docs/settlement-007.md",
            "examples/settlement-007/scenario.json",
            "examples/settlement-007/operations-contribution.json",
            "examples/settlement-007/virtual-cell-fixtures/manifest.json",
        ] + [f"examples/settlement-007/virtual-cell-fixtures/{fn}" for fn in FIXTURE_FILENAMES]
        for rel in paths:
            text = (REPO_ROOT / rel).read_text(encoding="utf-8")
            self.assertNotIn(forbidden, text, f"host workspace path found in {rel}")


class Settlement007CLITests(unittest.TestCase):
    def test_fixtures_and_contribution_clis_and_guardrails(self) -> None:
        for script_name in ("virtual_cell_request_fixtures.py", "settlement_007_contribution.py"):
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
                str(VENDORED_CONTRACT_V7_MODULE_PATH),
                "validate-contribution",
                str(DEFAULT_CONTRIBUTION_V7_PATH),
                "--scenario",
                str(DEFAULT_SCENARIO_V7_PATH),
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
            fixtures_out = Path(tmp) / "vc-fixtures"
            f_emit = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(ROOT / "virtual_cell_request_fixtures.py"),
                    "emit",
                    "--out-dir",
                    str(fixtures_out),
                ],
                cwd=str(REPO_ROOT),
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(f_emit.returncode, 0, f_emit.stderr)
            for fn in (*FIXTURE_FILENAMES, "manifest.json"):
                self.assertEqual(
                    (fixtures_out / fn).read_bytes(),
                    (DEFAULT_FIXTURES_DIR / fn).read_bytes(),
                )

            # Tamper one fixture and confirm DRIFT detection
            tampered = fixtures_out / "cellgemma-iris-melanocyte.json"
            tampered.write_bytes(tampered.read_bytes() + b"\n")
            f_drift = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(ROOT / "virtual_cell_request_fixtures.py"),
                    "check",
                    "--fixtures-dir",
                    str(fixtures_out),
                ],
                cwd=str(REPO_ROOT),
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(f_drift.returncode, 2)
            self.assertIn("DRIFT:", f_drift.stderr)

            contrib_out = Path(tmp) / "contrib-v5.json"
            c_emit = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(ROOT / "settlement_007_contribution.py"),
                    "emit-settlement-007",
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
                contrib_out.read_bytes(), DEFAULT_CONTRIBUTION_V7_PATH.read_bytes()
            )

            link_out = Path(tmp) / "link.json"
            os.symlink(contrib_out, link_out)
            sym_proc = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(ROOT / "settlement_007_contribution.py"),
                    "emit-settlement-007",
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
                DEFAULT_SCENARIO_V7_PATH,
                VENDORED_CONTRACT_V7_MODULE_PATH,
                DEFAULT_ATLAS_SUMMARY_PATH,
                DEFAULT_MILESTONE_LEDGER_PATH,
                DEFAULT_FEASIBILITY_VERDICT_PATH,
                DEFAULT_IRIS_CELL_SOURCING_PATH,
                DEFAULT_GATE_CRITERIA_PATH,
                DEFAULT_OPTICS_GATE_STATUS_PATH,
                DEFAULT_CIE_OBSERVER_PATH,
                DEFAULT_CIE_ILLUMINANT_PATH,
                REPO_ROOT / "examples/settlement-006/operations-contribution.json",
            ):
                prot_proc = subprocess.run(
                    [
                        sys.executable,
                        "-B",
                        str(ROOT / "settlement_007_contribution.py"),
                        "emit-settlement-007",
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

    def test_prior_settlement_and_pinned_research_artifacts_remain_byte_identical(self) -> None:
        for path, expected_bytes, expected_sha in PRIOR_AND_PINNED_ARTIFACT_PINS:
            with self.subTest(path=str(path.relative_to(REPO_ROOT))):
                raw = path.read_bytes()
                self.assertEqual(len(raw), expected_bytes)
                self.assertEqual(sha256_bytes(raw), expected_sha)


if __name__ == "__main__":
    unittest.main()
