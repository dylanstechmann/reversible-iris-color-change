"""Unit tests for the unified Wave 1-9 cryptographic receipt verifier."""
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
from unittest import mock

ANALYSIS_DIR = Path(__file__).resolve().parent
REPO_ROOT = Path(__file__).resolve().parent.parent
if str(ANALYSIS_DIR) not in sys.path:
    sys.path.insert(0, str(ANALYSIS_DIR))

import verify_wave_receipts as mod

WAVE20_RECEIPT_SHA256 = "2483fd3f6dad9e96f802b9126ce9128c705a3736ffaf80512dc8c9f6ecf0d42f"
WAVE22_RECEIPT_SHA256 = "76112b754406bdb7ab30c5b586919efec221f451d7b0d26b385d5a3c453bca38"
WAVE23_RECEIPT_SHA256 = "bbf40e729cfd43c9a3057cffb05806a16d2f22557708261ed76f9e05b8eed384"
WAVE24_RECEIPT_SHA256 = "49a84749d230d75c7497f39ce28700041093acfad05ff1b29651193e71516c68"
WAVE25_RECEIPT_SHA256 = "fdc43ac1309592278602697e8469fdc20f14253df764ea2b344c731df17bc51d"
WAVE26_RECEIPT_SHA256 = "c5497fa8e67009b1ed9719c06d3f3f15a23b7525274fce7fceb59f1345be3710"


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
    _committed_success_result = None

    @classmethod
    def committed_success(cls) -> dict:
        """Compute the expensive committed success result once, then share read-only copies."""
        if cls._committed_success_result is None:
            result = mod.verify_all_wave_receipts(check_explorer=True)
            if not result["ok"]:
                raise AssertionError(f"Unexpected committed unified errors: {result['errors']}")
            cls._committed_success_result = result
        return copy.deepcopy(cls._committed_success_result)

    def test_committed_wave_receipts_and_explorer_all_pass(self) -> None:
        result = self.committed_success()
        self.assertTrue(result["ok"], msg=f"Unexpected errors: {result['errors']}")
        self.assertEqual(result["runs_verified"], 14)
        self.assertEqual(result["outputs_verified"], 85)
        self.assertEqual(result["tracked_input_pins_verified"], 21)
        self.assertEqual(result["historical_counts"], {"runs": 14, "outputs": 85, "tracked_input_pins": 21})
        self.assertIn("excluded", result["historical_count_exclusion"]["reason"].lower())
        self.assertIsNotNone(result["explorer"])
        self.assertTrue(result["explorer"]["ok"])
        additive = result["additive_wave15"]
        self.assertIsNotNone(additive)
        self.assertTrue(additive["ok"], msg=f"Additive lane errors: {additive['errors']}")
        self.assertEqual(len(additive["dossiers"]), 3)
        expected_hashes = {
            "expanded_donor": "5f747f44c789636ffbd2c8b930d38d6f1bdc9918ff0844413e4a67d052eabfd5",
            "human_iris_expression": "95b357d190561deee7625a24cd004072c393445e6472ac3aa9521e94290e6432",
            "esmfold2_hypotheses": "bedc4fec1162d00866fa0f0ffca5b37b3575d663e231af3e0b07f18a46609384",
        }
        for item in additive["dossiers"]:
            self.assertTrue(item["ok"], msg=item)
            self.assertTrue(item["hash_matches"])
            self.assertEqual(item["receipt_sha256"], expected_hashes[item["name"]])
            self.assertEqual(item["verifier_returncode"], 0)
            self.assertTrue(item["verifier_ok"])

    def test_wave14_additive_receipt_stays_outside_unified_counts(self) -> None:
        receipt_path = REPO_ROOT / "analysis" / "bace-template-feasibility-run-2026-12-16" / "receipt.json"
        receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
        self.assertEqual(receipt["status"], "TEMPLATE_FEASIBILITY_BLOCKED")
        self.assertEqual(receipt["unified_wave_accounting"]["existing_unified_counts_expected"], {"runs": 14, "outputs": 85, "tracked_input_pins": 21})
        self.assertTrue(receipt["unified_wave_accounting"]["additive_template_feasibility_receipt"])
        self.assertFalse(receipt["unified_wave_accounting"]["included_in_unified_numerical_wave_count"])
        result = self.committed_success()
        self.assertTrue(result["ok"], msg=f"Unexpected errors: {result['errors']}")
        self.assertEqual((result["runs_verified"], result["outputs_verified"], result["tracked_input_pins_verified"]), (14, 85, 21))
        self.assertNotIn("bace-template-feasibility-run-2026-12-16", {row["run"] for row in result["runs"]})

    def test_wave15_additive_receipt_stays_outside_unified_counts_and_prior_runs_are_unchanged(self) -> None:
        receipt_path = REPO_ROOT / "analysis" / "bace-expanded-donor-run-2026-12-16" / "receipt.json"
        receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
        self.assertEqual(receipt["status"], "EXPANDED_DONOR_MODELING_BLOCKED")
        self.assertEqual(receipt["unified_wave_accounting"]["existing_unified_counts_expected"], {"runs": 14, "outputs": 85, "tracked_input_pins": 21})
        self.assertTrue(receipt["unified_wave_accounting"]["additive_expanded_donor_receipt"])
        self.assertFalse(receipt["unified_wave_accounting"]["included_in_unified_numerical_wave_count"])
        result = self.committed_success()
        self.assertTrue(result["ok"], msg=f"Unexpected errors: {result['errors']}")
        self.assertEqual((result["runs_verified"], result["outputs_verified"], result["tracked_input_pins_verified"]), (14, 85, 21))
        self.assertNotIn("bace-expanded-donor-run-2026-12-16", {row["run"] for row in result["runs"]})
        self.assertNotIn("bace-template-feasibility-run-2026-12-16", {row["run"] for row in result["runs"]})
        self.assertNotIn("bace-receptor-state-policy-run-2026-12-16", {row["run"] for row in result["runs"]})

    def test_additive_human_iris_expression_receipt_stays_outside_unified_counts_and_wave15_is_unchanged(self) -> None:
        receipt_path = REPO_ROOT / "analysis" / "bace-human-iris-expression-run-2026-12-17" / "receipt.json"
        receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
        self.assertEqual(receipt["status"], "HUMAN_IRIS_EXPRESSION_AUDIT_COMPLETE_NO_CLINICAL_CLAIMS")
        self.assertEqual(receipt["unified_wave_accounting"]["existing_unified_counts_expected"], {"runs": 14, "outputs": 85, "tracked_input_pins": 21})
        self.assertTrue(receipt["unified_wave_accounting"]["additive_human_iris_expression_receipt"])
        self.assertFalse(receipt["unified_wave_accounting"]["included_in_unified_numerical_wave_count"])
        self.assertFalse(receipt["unified_wave_accounting"]["unified_wave_receipt_counts_modified"])
        self.assertFalse(receipt["unified_wave_accounting"]["wave15_expanded_donor_files_modified"])
        wave15_path = REPO_ROOT / "analysis" / "bace-expanded-donor-run-2026-12-16" / "receipt.json"
        self.assertEqual(hashlib.sha256(wave15_path.read_bytes()).hexdigest(), "5f747f44c789636ffbd2c8b930d38d6f1bdc9918ff0844413e4a67d052eabfd5")
        preservation = receipt["wave15_preservation"]
        self.assertTrue(preservation["unchanged"])
        self.assertEqual(preservation["expanded_donor_receipt_sha256"],
                         "5f747f44c789636ffbd2c8b930d38d6f1bdc9918ff0844413e4a67d052eabfd5")
        self.assertEqual(preservation["expanded_donor_tree"],
                         {"file_count": 13, "tree_sha256": "724ab8a5e669151f9722aa2261754f56e1a5bdc27d458e344d8519c17ae77ba3"})
        wave15 = json.loads(wave15_path.read_text(encoding="utf-8"))
        self.assertEqual(wave15["status"], "EXPANDED_DONOR_MODELING_BLOCKED")
        self.assertEqual(wave15["unified_wave_accounting"]["existing_unified_counts_expected"], {"runs": 14, "outputs": 85, "tracked_input_pins": 21})
        self.assertEqual([wave15[key] for key in ["generated_model_count", "eligible_state_count", "executable_planned_docking_run_count", "actual_docking_run_count", "donor_atoms_copied_to_target_count"]], [0, 0, 0, 0, 0])
        self.assertFalse(wave15["candidate_promotion_allowed"])
        self.assertFalse(wave15["native_contact_recovery_claimed"])
        result = self.committed_success()
        self.assertTrue(result["ok"], msg=f"Unexpected errors: {result['errors']}")
        self.assertEqual((result["runs_verified"], result["outputs_verified"], result["tracked_input_pins_verified"]), (14, 85, 21))
        self.assertNotIn("bace-human-iris-expression-run-2026-12-17", {row["run"] for row in result["runs"]})
        self.assertNotIn("bace-expanded-donor-run-2026-12-16", {row["run"] for row in result["runs"]})

    def test_additive_esmfold2_hypotheses_receipt_stays_outside_unified_and_preserves_packets(self) -> None:
        receipt_path = REPO_ROOT / "analysis" / "bace-esmfold2-hypotheses-run-2026-12-17" / "receipt.json"
        receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
        self.assertEqual(receipt["status"], "ESMFOLD2_PARTIAL_HYPOTHESES_NO_ELIGIBLE_STATES")
        self.assertEqual(receipt["unified_wave_accounting"]["existing_unified_counts_expected"], {"runs": 14, "outputs": 85, "tracked_input_pins": 21})
        self.assertTrue(receipt["unified_wave_accounting"]["additive_esmfold2_hypotheses_receipt"])
        self.assertFalse(receipt["unified_wave_accounting"]["included_in_unified_numerical_wave_count"])
        self.assertFalse(receipt["unified_wave_accounting"]["unified_wave_receipt_counts_modified"])
        self.assertFalse(receipt["unified_wave_accounting"]["wave13_wave14_receipts_modified"])
        self.assertFalse(receipt["unified_wave_accounting"]["expanded_donor_and_human_iris_packets_modified"])
        self.assertEqual([receipt[key] for key in ["planned_model_slots", "successful_validated_models", "technical_failed_attempt_count", "eligible_receptor_state_count", "docking_run_count", "candidate_promotion_count", "remaining_global_cap", "coordinate_cif_count", "complete_but_unvalidated_coordinate_cif_count"]], [6, 4, 2, 0, 0, 0, 24, 5, 1])
        self.assertFalse(receipt["claim_flags"]["docking_eligible"])
        self.assertEqual(receipt["claim_flags"]["eligible_states"], 0)
        self.assertTrue(receipt["claim_flags"]["all_19_wave13_blockers_unresolved"])
        for path, digest in [
            (REPO_ROOT / "analysis" / "bace-receptor-state-policy-run-2026-12-16" / "receipt.json", "c6c8476d725a6a58759f976311bcb72aec8d847411cc7889e7eb656ad9cad2fe"),
            (REPO_ROOT / "analysis" / "bace-template-feasibility-run-2026-12-16" / "receipt.json", "1dd55035fcc2039378de45c08c77f0bd65d803433b95e664e9b5a8240b2dc6c5"),
            (REPO_ROOT / "analysis" / "bace-expanded-donor-run-2026-12-16" / "receipt.json", "5f747f44c789636ffbd2c8b930d38d6f1bdc9918ff0844413e4a67d052eabfd5"),
            (REPO_ROOT / "analysis" / "bace-human-iris-expression-run-2026-12-17" / "receipt.json", "95b357d190561deee7625a24cd004072c393445e6472ac3aa9521e94290e6432"),
            (REPO_ROOT / "analysis" / "bace-esmfold2-hypotheses-run-2026-12-17" / "receipt.json", "bedc4fec1162d00866fa0f0ffca5b37b3575d663e231af3e0b07f18a46609384"),
        ]:
            self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(), digest)
        result = self.committed_success()
        self.assertTrue(result["ok"], msg=f"Unexpected errors: {result['errors']}")
        self.assertEqual((result["runs_verified"], result["outputs_verified"], result["tracked_input_pins_verified"]), (14, 85, 21))
        self.assertNotIn("bace-esmfold2-hypotheses-run-2026-12-17", {row["run"] for row in result["runs"]})
        self.assertNotIn("bace-human-iris-expression-run-2026-12-17", {row["run"] for row in result["runs"]})
        self.assertNotIn("bace-expanded-donor-run-2026-12-16", {row["run"] for row in result["runs"]})

    def test_additive_wave15_lane_pins_all_three_receipts_and_detects_mismatch(self) -> None:
        result = self.committed_success()
        additive = result["additive_wave15"]
        self.assertTrue(additive["ok"], msg=additive["errors"])
        pinned = {
            item["name"]: item["expected_receipt_sha256"] for item in additive["dossiers"]
        }
        self.assertEqual(pinned, {
            "expanded_donor": "5f747f44c789636ffbd2c8b930d38d6f1bdc9918ff0844413e4a67d052eabfd5",
            "human_iris_expression": "95b357d190561deee7625a24cd004072c393445e6472ac3aa9521e94290e6432",
            "esmfold2_hypotheses": "bedc4fec1162d00866fa0f0ffca5b37b3575d663e231af3e0b07f18a46609384",
        })
        self.assertEqual(result["historical_count_exclusion"]["additive_wave15_receipts"], [
            "analysis/bace-expanded-donor-run-2026-12-16/receipt.json",
            "analysis/bace-human-iris-expression-run-2026-12-17/receipt.json",
            "analysis/bace-esmfold2-hypotheses-run-2026-12-17/receipt.json",
        ])
        for rel in ["README.md", "analysis/README.md"]:
            text = (REPO_ROOT / rel).read_text(encoding="utf-8")
            self.assertIn("Wave15 lane", text)
        bad_specs = copy.deepcopy(mod.ADDITIVE_WAVE15_SPECS)
        bad_specs[2]["receipt_sha256"] = "0" * 64
        with mock.patch.object(mod, "ADDITIVE_WAVE15_SPECS", tuple(bad_specs)):
            bad = mod.verify_additive_wave15(ANALYSIS_DIR, REPO_ROOT)
        self.assertFalse(bad["ok"])
        self.assertFalse(bad["dossiers"][2]["hash_matches"])
        self.assertTrue(any("receipt SHA-256 mismatch" in error for error in bad["errors"]))

    def test_additive_wave16_refinement_receipt_stays_outside_unified_and_detects_mismatch(self) -> None:
        receipt_path = REPO_ROOT / "analysis" / "bace-esmfold2-refinement-run-2026-12-17" / "receipt.json"
        receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
        self.assertEqual(receipt["status"], "BOUNDED_REFINEMENT_GEOMETRY_ONLY_NO_ELIGIBLE_STATES")
        self.assertEqual(receipt["cap_accounting"]["consumed_total"], 10)
        self.assertEqual(receipt["cap_accounting"]["remaining_global_cap"], 20)
        self.assertEqual(receipt["wave13_blockers_resolved_count"], 0)
        self.assertTrue(receipt["all_19_wave13_blockers_unresolved"])
        self.assertFalse(receipt["docking_eligible"])
        self.assertEqual(receipt["eligible_states"], 0)
        self.assertFalse(receipt["docking_executed"])
        self.assertFalse(receipt["candidate_promotion_allowed"])
        self.assertFalse(receipt["synthetic_criterion_owner_approved"])
        self.assertTrue(receipt["refinement_results"]["no_selection_by_native_rmsd_contacts_confidence_or_rosetta_score"])
        hist = receipt["historical_preservation"]
        self.assertFalse(hist["historical_artifacts_modified"])
        self.assertEqual(hist["unified_wave_accounting"]["historical_runs"], 14)
        self.assertEqual(hist["unified_wave_accounting"]["historical_outputs"], 85)
        self.assertEqual(hist["unified_wave_accounting"]["historical_tracked_input_pins"], 21)
        self.assertTrue(hist["unified_wave_accounting"]["additive_wave16_refinement_receipt"])
        self.assertFalse(hist["unified_wave_accounting"]["included_in_unified_numerical_wave_count"])
        self.assertTrue(hist["unified_wave_accounting"]["prior_wave15_additive_lanes_unchanged"])
        self.assertEqual(len(receipt["outputs"]), 7)
        for path, digest in [
            (REPO_ROOT / "analysis" / "bace-expanded-donor-run-2026-12-16" / "receipt.json", "5f747f44c789636ffbd2c8b930d38d6f1bdc9918ff0844413e4a67d052eabfd5"),
            (REPO_ROOT / "analysis" / "bace-human-iris-expression-run-2026-12-17" / "receipt.json", "95b357d190561deee7625a24cd004072c393445e6472ac3aa9521e94290e6432"),
            (REPO_ROOT / "analysis" / "bace-esmfold2-hypotheses-run-2026-12-17" / "receipt.json", "bedc4fec1162d00866fa0f0ffca5b37b3575d663e231af3e0b07f18a46609384"),
        ]:
            self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(), digest)
        result = self.committed_success()
        self.assertTrue(result["ok"], msg=f"Unexpected errors: {result['errors']}")
        self.assertEqual((result["runs_verified"], result["outputs_verified"], result["tracked_input_pins_verified"]), (14, 85, 21))
        self.assertNotIn("bace-esmfold2-refinement-run-2026-12-17", {row["run"] for row in result["runs"]})
        lane = result["additive_wave16_refinement"]
        self.assertIsNotNone(lane)
        self.assertTrue(lane["ok"], msg=f"Wave16 lane errors: {lane['errors']}")
        self.assertEqual(len(lane["dossiers"]), 1)
        item = lane["dossiers"][0]
        self.assertEqual(item["name"], "esmfold2_refinement")
        self.assertTrue(item["ok"] and item["hash_matches"] and item["verifier_ok"])
        self.assertEqual(item["verifier_returncode"], 0)
        self.assertEqual(item["receipt_sha256"], hashlib.sha256(receipt_path.read_bytes()).hexdigest())
        self.assertEqual(lane["receipt_hashes"], {"esmfold2_refinement": item["receipt_sha256"]})
        self.assertEqual(result["historical_count_exclusion"]["additive_wave16_refinement_receipts"], [
            "analysis/bace-esmfold2-refinement-run-2026-12-17/receipt.json",
        ])
        for rel in ["README.md", "analysis/README.md"]:
            text = (REPO_ROOT / rel).read_text(encoding="utf-8")
            self.assertIn("Wave16 refinement lane", text)
        bad_specs = copy.deepcopy(mod.ADDITIVE_WAVE16_REFINEMENT_SPECS)
        bad_specs[0]["receipt_sha256"] = "0" * 64
        with mock.patch.object(mod, "ADDITIVE_WAVE16_REFINEMENT_SPECS", tuple(bad_specs)):
            bad = mod.verify_additive_wave16_refinement(ANALYSIS_DIR, REPO_ROOT)
        self.assertFalse(bad["ok"])
        self.assertFalse(bad["dossiers"][0]["hash_matches"])
        self.assertTrue(any("receipt SHA-256 mismatch" in error for error in bad["errors"]))

    def test_additive_wave17_donor_census_receipt_stays_outside_unified_and_detects_mismatch(self) -> None:
        receipt_path = REPO_ROOT / "analysis" / "bace2-donor-census-run-2026-12-18" / "receipt.json"
        receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
        self.assertEqual(receipt["status"], "BACE2_DONOR_CENSUS_COMPLETE_NO_MODELING_OR_DOCKING")
        self.assertEqual(receipt["model_accounting"], {"consumed_total": 10, "global_model_cap": 30, "remaining_global_cap": 20, "new_wave17_models": 0})
        self.assertEqual(receipt["chain_region_record_count"], 60)
        self.assertEqual(receipt["target_chain_residue_record_count"], 440)
        self.assertEqual(receipt["combined_experimental_Q9Y5Z0_entity_count"], 19)
        self.assertEqual(receipt["previous_A175_A183_files_verified"], 60)
        self.assertEqual(receipt["two_region_additive_files_verified"], 39)
        self.assertEqual(receipt["eligible_state_count"], 0)
        self.assertEqual(receipt["actual_docking_run_count"], 0)
        self.assertEqual(receipt["candidate_promotion_count"], 0)
        self.assertEqual(receipt["next_modeling_scope"], "not_authorized")
        self.assertFalse(receipt["unified_wave_accounting"]["included_in_unified_numerical_wave_count"])
        result = self.committed_success()
        self.assertTrue(result["ok"], msg=f"Unexpected errors: {result['errors']}")
        self.assertEqual((result["runs_verified"], result["outputs_verified"], result["tracked_input_pins_verified"]), (14, 85, 21))
        self.assertNotIn("bace2-donor-census-run-2026-12-18", {row["run"] for row in result["runs"]})
        lane = result["additive_wave17_donor_census"]
        self.assertIsNotNone(lane)
        self.assertTrue(lane["ok"], msg=f"Wave17 lane errors: {lane['errors']}")
        self.assertEqual(len(lane["dossiers"]), 1)
        item = lane["dossiers"][0]
        self.assertEqual(item["name"], "bace2_donor_census")
        self.assertTrue(item["ok"] and item["hash_matches"] and item["verifier_ok"])
        self.assertEqual(item["verifier_returncode"], 0)
        self.assertEqual(item["receipt_sha256"], hashlib.sha256(receipt_path.read_bytes()).hexdigest())
        self.assertEqual(result["historical_count_exclusion"]["additive_wave17_donor_census_receipts"], ["analysis/bace2-donor-census-run-2026-12-18/receipt.json"])
        bad_specs = copy.deepcopy(mod.ADDITIVE_WAVE17_DONOR_CENSUS_SPECS)
        bad_specs[0]["receipt_sha256"] = "0" * 64
        with mock.patch.object(mod, "ADDITIVE_WAVE17_DONOR_CENSUS_SPECS", tuple(bad_specs)):
            bad = mod.verify_additive_wave17_donor_census(ANALYSIS_DIR, REPO_ROOT)
        self.assertFalse(bad["ok"])
        self.assertFalse(bad["dossiers"][0]["hash_matches"])
        self.assertTrue(any("receipt SHA-256 mismatch" in error for error in bad["errors"]))

    def test_additive_wave18_envelope_receipt_stays_outside_unified_and_detects_mismatch(self) -> None:
        receipt_path = REPO_ROOT / "analysis" / "bace-missing-segment-envelope-run-2026-12-18" / "receipt.json"
        receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
        self.assertEqual(receipt["status"], "PREPARATION_BLOCKED")
        self.assertEqual(receipt["model_accounting"], {"consumed_total": 10, "global_model_cap": 30, "remaining_global_cap": 20, "new_wave18_models": 0})
        self.assertEqual(receipt["gap_classifications"], {"A176-182": "UNKNOWN", "A286-287": "UNKNOWN", "A323-329": "UNKNOWN"})
        self.assertEqual(receipt["derivative_blocker_count"], 19)
        self.assertEqual(receipt["heavy_atom_count"], 104)
        self.assertEqual(receipt["atom_anchor_bound_count"], 208)
        self.assertEqual(receipt["eligible_state_count"], 0)
        self.assertEqual(receipt["actual_docking_run_count"], 0)
        self.assertEqual(receipt["candidate_promotion_count"], 0)
        self.assertEqual(receipt["next_modeling_scope"], "not_authorized")
        self.assertFalse(receipt["unified_wave_accounting"]["included_in_unified_numerical_wave_count"])
        result = self.committed_success()
        self.assertTrue(result["ok"], msg=f"Unexpected errors: {result['errors']}")
        self.assertEqual((result["runs_verified"], result["outputs_verified"], result["tracked_input_pins_verified"]), (14, 85, 21))
        self.assertNotIn("bace-missing-segment-envelope-run-2026-12-18", {row["run"] for row in result["runs"]})
        lane = result["additive_wave18_missing_segment_envelope"]
        self.assertIsNotNone(lane)
        self.assertTrue(lane["ok"], msg=f"Wave18 lane errors: {lane['errors']}")
        self.assertEqual(len(lane["dossiers"]), 1)
        item = lane["dossiers"][0]
        self.assertEqual(item["name"], "missing_segment_envelope")
        self.assertTrue(item["ok"] and item["hash_matches"] and item["verifier_ok"])
        self.assertEqual(item["verifier_returncode"], 0)
        self.assertEqual(item["receipt_sha256"], hashlib.sha256(receipt_path.read_bytes()).hexdigest())
        self.assertEqual(result["historical_count_exclusion"]["additive_wave18_envelope_receipts"], ["analysis/bace-missing-segment-envelope-run-2026-12-18/receipt.json"])
        bad_specs = copy.deepcopy(mod.ADDITIVE_WAVE18_ENVELOPE_SPECS)
        bad_specs[0]["receipt_sha256"] = "0" * 64
        with mock.patch.object(mod, "ADDITIVE_WAVE18_ENVELOPE_SPECS", tuple(bad_specs)):
            bad = mod.verify_additive_wave18_envelope(ANALYSIS_DIR, REPO_ROOT)
        self.assertFalse(bad["ok"])
        self.assertFalse(bad["dossiers"][0]["hash_matches"])
        self.assertTrue(any("receipt SHA-256 mismatch" in error for error in bad["errors"]))

    def test_additive_wave19_raw_state_audit_receipt_stays_outside_unified_and_detects_mismatch(self) -> None:
        receipt_path = REPO_ROOT / "analysis" / "bace2-raw-state-audit-run-2026-12-19" / "receipt.json"
        receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
        self.assertEqual(receipt["status"], "BACE2_RAW_STATE_AUDIT_COMPLETE_PREPARATION_BLOCKED")
        self.assertEqual(receipt["model_accounting"], {"consumed_total": 10, "global_model_cap": 30, "remaining_global_cap": 20, "new_wave19_models": 0})
        self.assertEqual((receipt["experimental_entry_count"], receipt["scope_chain_count"], receipt["sidechain_row_count"], receipt["altloc_row_count"]), (19, 32, 248, 465))
        self.assertEqual((receipt["target_positive_water_count"], receipt["target_full_water_count"], receipt["target_partial_water_count"], receipt["target_displaced_full_water_count"]), (355, 342, 13, 12))
        self.assertEqual(receipt["target_uniform_altloc_heavy_atom_counts"], {"A": 117, "B": 117})
        self.assertEqual((receipt["scoped_wave12_blocker_count"], receipt["full_wave13_blocker_count"]), (12, 19))
        self.assertEqual(receipt["candidate_state_count"], 4)
        self.assertEqual(receipt["eligible_state_count"], 0)
        self.assertEqual(receipt["actual_docking_run_count"], 0)
        self.assertEqual(receipt["candidate_promotion_count"], 0)
        self.assertFalse(receipt["unified_wave_accounting"]["included_in_unified_numerical_wave_count"])
        result = self.committed_success()
        self.assertTrue(result["ok"], msg=f"Unexpected errors: {result['errors']}")
        self.assertEqual((result["runs_verified"], result["outputs_verified"], result["tracked_input_pins_verified"]), (14, 85, 21))
        self.assertNotIn("bace2-raw-state-audit-run-2026-12-19", {row["run"] for row in result["runs"]})
        lane = result["additive_wave19_raw_state_audit"]
        self.assertIsNotNone(lane)
        self.assertTrue(lane["ok"], msg=f"Wave19 lane errors: {lane['errors']}")
        self.assertEqual(len(lane["dossiers"]), 1)
        item = lane["dossiers"][0]
        self.assertEqual(item["name"], "bace2_raw_state_audit")
        self.assertTrue(item["ok"] and item["hash_matches"] and item["verifier_ok"])
        self.assertEqual(item["verifier_returncode"], 0)
        self.assertEqual(item["receipt_sha256"], hashlib.sha256(receipt_path.read_bytes()).hexdigest())
        self.assertEqual(result["historical_count_exclusion"]["additive_wave19_raw_state_audit_receipts"], ["analysis/bace2-raw-state-audit-run-2026-12-19/receipt.json"])
        bad_specs = copy.deepcopy(mod.ADDITIVE_WAVE19_RAW_STATE_AUDIT_SPECS)
        bad_specs[0]["receipt_sha256"] = "0" * 64
        with mock.patch.object(mod, "ADDITIVE_WAVE19_RAW_STATE_AUDIT_SPECS", tuple(bad_specs)):
            bad = mod.verify_additive_wave19_raw_state_audit(ANALYSIS_DIR, REPO_ROOT)
        self.assertFalse(bad["ok"])
        self.assertFalse(bad["dossiers"][0]["hash_matches"])
        self.assertTrue(any("receipt SHA-256 mismatch" in error for error in bad["errors"]))

    def test_additive_wave20_experimental_state_geometry_lane_and_corrections(self) -> None:
        spec = mod.ADDITIVE_WAVE20_EXPERIMENTAL_STATE_GEOMETRY_SPECS[0]
        self.assertEqual(spec["verifier"], "verify_bace2_experimental_state_geometry.py")
        self.assertEqual(spec["receipt_sha256"], WAVE20_RECEIPT_SHA256)
        receipt_path = ANALYSIS_DIR / spec["run"] / "receipt.json"
        self.assertEqual(hashlib.sha256(receipt_path.read_bytes()).hexdigest(), spec["receipt_sha256"])
        receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
        self.assertEqual(receipt["candidate_native_contact_pairs"], {"AA": 186, "AB": 186, "BA": 179, "BB": 179})
        self.assertEqual(receipt["candidate_receptor_positive_water_contact_pairs"], {"AA": 3186, "AB": 3188, "BA": 3188, "BB": 3190})
        self.assertEqual(receipt["candidate_receptor_water_heavy_atom_contact_pairs_2_2A"], {"AA": 0, "AB": 0, "BA": 0, "BB": 0})
        self.assertEqual(receipt["candidate_receptor_positive_water_unique_counts"], {"AA": 349, "AB": 349, "BA": 349, "BB": 349})
        self.assertTrue(receipt["planning_control_correction_documented"])
        self.assertTrue(receipt["all_four_wave13_full_candidate_records_exact"])
        self.assertEqual(receipt["polymer_C_N_bond_length_measurements"], 60)
        self.assertEqual(receipt["polymer_covalent_or_1_3_excluded_pairs_2_2A"], 60)
        self.assertEqual(receipt["nonbonded_direct_heavy_overlap_pairs_2_2A"], 0)
        self.assertEqual((receipt["historical_tree_pinned_runs"], receipt["historical_tree_pinned_files"]), (10, 373))
        result = self.committed_success()
        self.assertTrue(result["ok"], msg=result["errors"])
        self.assertEqual((result["runs_verified"], result["outputs_verified"], result["tracked_input_pins_verified"]), (14, 85, 21))
        self.assertEqual(result["historical_wave20_experimental_state_geometry_excluded_from_legacy_counters"], ["bace2-experimental-state-geometry-run-2026-12-21"])
        lane = result["additive_wave20_experimental_state_geometry"]
        self.assertTrue(lane["ok"], msg=lane["errors"])
        self.assertEqual(len(lane["dossiers"]), 1)
        self.assertTrue(lane["dossiers"][0]["verifier_ok"])
        bad_specs = copy.deepcopy(mod.ADDITIVE_WAVE20_EXPERIMENTAL_STATE_GEOMETRY_SPECS)
        bad_specs[0]["receipt_sha256"] = "0" * 64
        with mock.patch.object(mod, "ADDITIVE_WAVE20_EXPERIMENTAL_STATE_GEOMETRY_SPECS", tuple(bad_specs)):
            bad = mod.verify_additive_wave20_experimental_state_geometry(ANALYSIS_DIR, REPO_ROOT)
        self.assertFalse(bad["ok"])
        self.assertFalse(bad["dossiers"][0]["hash_matches"])
        self.assertTrue(any("receipt SHA-256 mismatch" in error for error in bad["errors"]))

    def test_additive_wave22_compound_triage_lane_and_counts(self) -> None:
        spec = mod.ADDITIVE_WAVE22_COMPOUND_TRIAGE_SPECS[0]
        self.assertEqual(spec["name"], "bace_compound_triage")
        self.assertEqual(spec["run"], "bace-compound-triage-run-2026-12-22")
        self.assertEqual(spec["verifier"], "verify_bace_compound_triage.py")
        self.assertEqual(spec["receipt_sha256"], WAVE22_RECEIPT_SHA256)
        receipt_path = ANALYSIS_DIR / spec["run"] / "receipt.json"
        self.assertEqual(hashlib.sha256(receipt_path.read_bytes()).hexdigest(), spec["receipt_sha256"])
        receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
        self.assertEqual(receipt["counts"]["unique_valid_structures"], 93)
        self.assertEqual(receipt["counts"]["docking_eligible_structures"], 72)
        self.assertEqual(receipt["docking"]["new_proxy_actual_docking_runs"], 64)
        self.assertEqual(receipt["historical_wave12"]["planned_native_configurations"], 80)
        self.assertEqual(receipt["historical_wave12"]["actual_native_runs"], 0)
        self.assertFalse(receipt["docking"]["native_gate_cleared"])
        self.assertEqual(receipt["status"], "BACE_COMPOUND_TRIAGE_DIAGNOSTIC_AFTER_FAILED_PROXY_CONTROL")
        self.assertEqual(receipt["diagnostic_status"], "diagnostic_after_failed_proxy_control")
        self.assertFalse(receipt["decision_grade"])
        self.assertFalse(receipt["candidate_promotion_allowed"])
        self.assertFalse(receipt["proxy_control_passed"])
        self.assertFalse(receipt["historical_native_execution_rule_satisfied"])
        self.assertFalse(receipt["candidate_proxy_results_decision_grade"])
        self.assertEqual(receipt["assay_calibration_panel"]["panel_type"], "assay_calibration_panel")
        self.assertFalse(receipt["assay_calibration_panel"]["animal_ready"])
        self.assertEqual(receipt["docking"]["reused_existing_pose_runs_in_this_rebuild"], 64)
        self.assertEqual(receipt["docking"]["vina_runs_executed_in_this_rebuild"], 0)
        self.assertIn("laboratory_handoff.md", receipt["outputs"])
        result = self.committed_success()
        self.assertTrue(result["ok"], msg=result["errors"])
        self.assertEqual((result["runs_verified"], result["outputs_verified"], result["tracked_input_pins_verified"]), (14, 85, 21))
        self.assertIn("bace-compound-triage-run-2026-12-22", result["historical_count_exclusion"]["excluded_from_historical_counts"])
        self.assertEqual(result["historical_count_exclusion"]["additive_wave22_compound_triage_receipts"], ["analysis/bace-compound-triage-run-2026-12-22/receipt.json"])
        self.assertEqual(result["historical_wave22_compound_triage_excluded_from_legacy_counters"], ["bace-compound-triage-run-2026-12-22"])
        lane = result["additive_wave22_compound_triage"]
        self.assertTrue(lane["ok"], msg=lane["errors"])
        self.assertEqual(len(lane["dossiers"]), 1)
        self.assertTrue(lane["dossiers"][0]["hash_matches"])
        self.assertTrue(lane["dossiers"][0]["verifier_ok"])
        self.assertEqual(lane["dossiers"][0]["verifier_returncode"], 0)
        bad_specs = copy.deepcopy(mod.ADDITIVE_WAVE22_COMPOUND_TRIAGE_SPECS)
        bad_specs[0]["receipt_sha256"] = "0" * 64
        with mock.patch.object(mod, "ADDITIVE_WAVE22_COMPOUND_TRIAGE_SPECS", tuple(bad_specs)):
            bad = mod.verify_additive_wave22_compound_triage(ANALYSIS_DIR, REPO_ROOT)
        self.assertFalse(bad["ok"])
        self.assertFalse(bad["dossiers"][0]["hash_matches"])
        self.assertTrue(any("receipt SHA-256 mismatch" in error for error in bad["errors"]))

    def test_additive_wave23_assay_readiness_lane_and_counts(self) -> None:
        spec = mod.ADDITIVE_WAVE23_ASSAY_READINESS_SPECS[0]
        self.assertEqual(spec["name"], "bace_assay_readiness")
        self.assertEqual(spec["run"], "bace-assay-readiness-run-2026-12-22")
        self.assertEqual(spec["verifier"], "verify_bace_assay_readiness.py")
        self.assertEqual(spec["receipt_sha256"], WAVE23_RECEIPT_SHA256)
        receipt_path = ANALYSIS_DIR / spec["run"] / "receipt.json"
        self.assertEqual(hashlib.sha256(receipt_path.read_bytes()).hexdigest(), spec["receipt_sha256"])
        receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
        self.assertEqual(receipt["status"], "BACE_ASSAY_READINESS_DESIGNED_NOT_EXECUTED")
        self.assertEqual(receipt["quotes_sent"], 0)
        self.assertFalse(receipt["vendor_contacted"])
        self.assertFalse(receipt["purchase_made"])
        self.assertEqual(receipt["committed_spend_usd"], 0)
        self.assertFalse(receipt["assay_executed"])
        self.assertEqual(receipt["measured_ic50_count"], 0)
        self.assertFalse(receipt["animal_work"])
        self.assertFalse(receipt["animal_ready"])
        self.assertFalse(receipt["candidate_promotion_allowed"])
        self.assertEqual(receipt["historical_preservation"]["wave12_planned_native_configurations"], 80)
        self.assertEqual(receipt["historical_preservation"]["wave12_actual_native_runs"], 0)
        self.assertEqual(receipt["historical_preservation"]["unresolved_structural_blockers"], 19)
        self.assertEqual(receipt["budget"]["initial_three_compound_chemical_subtotal_including_stated_us_chemical_shipping_usd"], 312.0)
        self.assertEqual(receipt["budget"]["bace2_only_reagent_catalog_subtotal_usd"], 1138.0)
        self.assertEqual(receipt["budget"]["matched_bace1_bace2_reagent_catalog_subtotal_usd"], 1750.0)
        self.assertEqual(receipt["budget"]["compound6_minimum_observed_exact_list_price_usd"], 1142.9)
        self.assertIsNone(receipt["budget"]["all_in_delivered_total_usd"])
        self.assertEqual(hashlib.sha256((ANALYSIS_DIR / "bace-compound-triage-run-2026-12-22" / "receipt.json").read_bytes()).hexdigest(), WAVE22_RECEIPT_SHA256)
        wave_text = (REPO_ROOT / ".github/workflows/wave-analysis-checks.yml").read_text(encoding="utf-8")
        self.assertIn("wave23-assay-readiness-2026-12-22", wave_text)
        workflow_text = (REPO_ROOT / ".github/workflows/bace-assay-readiness.yml").read_text(encoding="utf-8")
        self.assertIn("fetch-depth: 0", workflow_text)
        result = self.committed_success()
        self.assertTrue(result["ok"], msg=result["errors"])
        self.assertEqual((result["runs_verified"], result["outputs_verified"], result["tracked_input_pins_verified"]), (14, 85, 21))
        self.assertIn("bace-assay-readiness-run-2026-12-22", result["historical_count_exclusion"]["excluded_from_historical_counts"])
        self.assertEqual(result["historical_count_exclusion"]["additive_wave23_assay_readiness_receipts"], ["analysis/bace-assay-readiness-run-2026-12-22/receipt.json"])
        self.assertEqual(result["historical_wave23_assay_readiness_excluded_from_legacy_counters"], ["bace-assay-readiness-run-2026-12-22"])
        lane = result["additive_wave23_assay_readiness"]
        self.assertTrue(lane["ok"], msg=lane["errors"])
        self.assertEqual(len(lane["dossiers"]), 1)
        self.assertTrue(lane["dossiers"][0]["hash_matches"])
        self.assertTrue(lane["dossiers"][0]["verifier_ok"])
        self.assertEqual(lane["dossiers"][0]["verifier_returncode"], 0)
        bad_specs = copy.deepcopy(mod.ADDITIVE_WAVE23_ASSAY_READINESS_SPECS)
        bad_specs[0]["receipt_sha256"] = "0" * 64
        with mock.patch.object(mod, "ADDITIVE_WAVE23_ASSAY_READINESS_SPECS", tuple(bad_specs)):
            bad = mod.verify_additive_wave23_assay_readiness(ANALYSIS_DIR, REPO_ROOT)
        self.assertFalse(bad["ok"])
        self.assertFalse(bad["dossiers"][0]["hash_matches"])
        self.assertTrue(any("receipt SHA-256 mismatch" in error for error in bad["errors"]))

    def test_additive_wave24_prior_art_lane(self) -> None:
        spec = mod.ADDITIVE_WAVE24_PRIOR_ART_SPECS[0]
        self.assertEqual(spec["name"], "bace2_pmel_prior_art")
        self.assertEqual(spec["dossier"], "research/bace2-pmel-prior-art-2026-12-22")
        self.assertEqual(spec["verifier"], "verify_bace2_pmel_prior_art.py")
        self.assertEqual(spec["receipt_sha256"], WAVE24_RECEIPT_SHA256)
        receipt_path = REPO_ROOT / spec["dossier"] / "receipt.json"
        self.assertEqual(hashlib.sha256(receipt_path.read_bytes()).hexdigest(), spec["receipt_sha256"])
        receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
        self.assertEqual(receipt["status"], "BACE2_PMEL_PRIOR_ART_REVIEWED_NO_NEW_EXPERIMENTS")
        self.assertTrue(receipt["direct_genetic_mouse_iris_evidence"])
        self.assertFalse(receipt["adult_pharmacologic_iris_lightening_found"])
        self.assertFalse(receipt["reported_human_bace_iris_outcome_found"])
        self.assertIn("BACE2/PMEL/BACE-inhibitor", receipt["claim_flag_definitions"]["reported_human_bace_iris_outcome_found"])
        self.assertFalse(receipt["iris_reversibility_found"])
        self.assertEqual(receipt["new_experiments"], 0)
        self.assertEqual(receipt["purchases"], 0)
        self.assertEqual(receipt["animal_work"], 0)
        self.assertEqual(receipt["counts"]["total_exa_calls"], 31)
        self.assertEqual(receipt["counts"]["total_numResults"], 280)
        self.assertEqual(receipt["counts"]["unique_retained_evidence_records"], 51)
        self.assertEqual(hashlib.sha256((ANALYSIS_DIR / "bace-assay-readiness-run-2026-12-22" / "receipt.json").read_bytes()).hexdigest(), WAVE23_RECEIPT_SHA256)
        wave_text = (REPO_ROOT / ".github/workflows/wave-analysis-checks.yml").read_text(encoding="utf-8")
        self.assertIn("wave24-bace2-pmel-prior-art-2026-12-22", wave_text)
        workflow_text = (REPO_ROOT / ".github/workflows/bace2-pmel-prior-art.yml").read_text(encoding="utf-8")
        self.assertIn("fetch-depth: 0", workflow_text)
        result = self.committed_success()
        self.assertTrue(result["ok"], msg=result["errors"])
        self.assertEqual((result["runs_verified"], result["outputs_verified"], result["tracked_input_pins_verified"]), (14, 85, 21))
        self.assertIn("bace2-pmel-prior-art-2026-12-22", result["historical_count_exclusion"]["excluded_from_historical_counts"])
        self.assertEqual(result["historical_count_exclusion"]["additive_wave24_prior_art_receipts"], ["research/bace2-pmel-prior-art-2026-12-22/receipt.json"])
        self.assertEqual(result["historical_wave24_prior_art_excluded_from_legacy_counters"], ["research/bace2-pmel-prior-art-2026-12-22"])
        self.assertIn("Wave15-29", result["historical_count_exclusion"]["reason"])
        unified_source = (ANALYSIS_DIR / "verify_wave_receipts.py").read_text(encoding="utf-8")
        self.assertIn("additive Wave15-29 lanes", unified_source)
        self.assertNotIn("Wave15-24", unified_source)
        lane = result["additive_wave24_prior_art"]
        self.assertTrue(lane["ok"], msg=lane["errors"])
        self.assertEqual(len(lane["dossiers"]), 1)
        self.assertTrue(lane["dossiers"][0]["hash_matches"])
        self.assertTrue(lane["dossiers"][0]["verifier_ok"])
        self.assertEqual(lane["dossiers"][0]["verifier_returncode"], 0)
        bad_specs = copy.deepcopy(mod.ADDITIVE_WAVE24_PRIOR_ART_SPECS)
        bad_specs[0]["receipt_sha256"] = "0" * 64
        with mock.patch.object(mod, "ADDITIVE_WAVE24_PRIOR_ART_SPECS", tuple(bad_specs)):
            bad = mod.verify_additive_wave24_prior_art(ANALYSIS_DIR, REPO_ROOT)
        self.assertFalse(bad["ok"])
        self.assertFalse(bad["dossiers"][0]["hash_matches"])
        self.assertTrue(any("receipt SHA-256 mismatch" in error for error in bad["errors"]))

    def test_additive_wave25_reversal_power_lane(self) -> None:
        spec = mod.ADDITIVE_WAVE25_REVERSAL_POWER_SPECS[0]
        self.assertEqual(spec["name"], "iris_reversal_power")
        self.assertEqual(spec["run"], "iris-reversal-power-run-2026-12-23")
        self.assertEqual(spec["verifier"], "verify_iris_reversal_power.py")
        self.assertEqual(spec["receipt_sha256"], WAVE25_RECEIPT_SHA256)
        receipt_path = ANALYSIS_DIR / spec["run"] / "receipt.json"
        self.assertEqual(hashlib.sha256(receipt_path.read_bytes()).hexdigest(), spec["receipt_sha256"])
        receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
        self.assertEqual(receipt["status"], "REVERSAL_POWER_METHODS_AND_FAIL_CLOSED_DECISION_RULE_NO_NEW_EXPERIMENTS")
        self.assertEqual(receipt["claim_flags"]["new_experiments"], 0)
        self.assertEqual(receipt["claim_flags"]["purchases"], 0)
        self.assertEqual(receipt["claim_flags"]["vendor_contact"], 0)
        self.assertEqual(receipt["claim_flags"]["animal_work"], 0)
        self.assertEqual(receipt["claim_flags"]["hosted_model_inference"], 0)
        self.assertFalse(receipt["claim_flags"]["empirical_adult_human_iris_melanin_variance"])
        self.assertFalse(receipt["claim_flags"]["empirical_sample_size_estimable"])
        self.assertFalse(receipt["claim_flags"]["clinical_claim"])
        self.assertFalse(receipt["claim_flags"]["animal_ready"])
        self.assertEqual(receipt["methods_search_accounting"]["total_reviewed_result_slots"], 516)
        self.assertEqual(receipt["numerical_environment"]["published_float_decimals"], 4)
        self.assertEqual(hashlib.sha256((ANALYSIS_DIR / "bace-assay-readiness-run-2026-12-22" / "receipt.json").read_bytes()).hexdigest(), WAVE23_RECEIPT_SHA256)
        self.assertEqual(hashlib.sha256((REPO_ROOT / "research/bace2-pmel-prior-art-2026-12-22/PRIOR_ART_REVIEW.md").read_bytes()).hexdigest(), "1410f529aeffe529f59638f96bad70748a751178d67e74337a891e21d4c59f92")
        result = self.committed_success()
        self.assertTrue(result["ok"], msg=result["errors"])
        self.assertEqual((result["runs_verified"], result["outputs_verified"], result["tracked_input_pins_verified"]), (14, 85, 21))
        self.assertIn(spec["run"], result["historical_count_exclusion"]["excluded_from_historical_counts"])
        self.assertEqual(result["historical_count_exclusion"]["additive_wave25_reversal_power_receipts"], [f"analysis/{spec['run']}/receipt.json"])
        self.assertEqual(result["historical_wave25_reversal_power_excluded_from_legacy_counters"], [spec["run"]])
        self.assertIn("Wave15-29", result["historical_count_exclusion"]["reason"])
        unified_source = (ANALYSIS_DIR / "verify_wave_receipts.py").read_text(encoding="utf-8")
        self.assertIn("additive Wave15-29 lanes", unified_source)
        self.assertNotIn("Wave15-24", unified_source)
        lane = result["additive_wave25_reversal_power"]
        self.assertTrue(lane["ok"], msg=lane["errors"])
        self.assertEqual(len(lane["dossiers"]), 1)
        dossier = lane["dossiers"][0]
        self.assertTrue(dossier["hash_matches"])
        self.assertTrue(dossier["receipt_manifest_ok"])
        self.assertTrue(dossier["verifier_ok"])
        self.assertEqual(dossier["verifier_returncode"], 0)
        bad_specs = copy.deepcopy(mod.ADDITIVE_WAVE25_REVERSAL_POWER_SPECS)
        bad_specs[0]["receipt_sha256"] = "0" * 64
        with mock.patch.object(mod, "ADDITIVE_WAVE25_REVERSAL_POWER_SPECS", tuple(bad_specs)):
            bad = mod.verify_additive_wave25_reversal_power(ANALYSIS_DIR, REPO_ROOT)
        self.assertFalse(bad["ok"])
        self.assertFalse(bad["dossiers"][0]["hash_matches"])
        self.assertTrue(any("receipt SHA-256 mismatch" in error for error in bad["errors"]))
        with tempfile.TemporaryDirectory(prefix="wave25-unified-tamper-") as temporary:
            temp_analysis = Path(temporary) / "analysis"
            temp_analysis.mkdir(parents=True)
            shutil.copy(ANALYSIS_DIR / "verify_iris_reversal_power.py", temp_analysis / "verify_iris_reversal_power.py")
            shutil.copy(ANALYSIS_DIR / "iris_reversal_power.py", temp_analysis / "iris_reversal_power.py")
            shutil.copy(ANALYSIS_DIR / "wave_common.py", temp_analysis / "wave_common.py")
            shutil.copytree(ANALYSIS_DIR / spec["run"], temp_analysis / spec["run"])
            tampered_path = temp_analysis / spec["run"] / "sensitivity_grid.json"
            tampered = json.loads(tampered_path.read_text(encoding="utf-8"))
            tampered["empirical_power"] = True
            tampered_path.write_text(json.dumps(tampered, indent=2, sort_keys=True) + "\n", encoding="utf-8")
            tampered_result = mod.verify_additive_wave25_reversal_power(temp_analysis, REPO_ROOT)
        self.assertFalse(tampered_result["ok"])
        tampered_dossier = tampered_result["dossiers"][0]
        self.assertTrue(tampered_dossier["hash_matches"])
        self.assertFalse(tampered_dossier["receipt_manifest_ok"])
        self.assertFalse(tampered_dossier["verifier_ok"])
        self.assertTrue(any("output hash mismatch" in error for error in tampered_result["errors"]))

    def test_additive_wave26_program_cost_planning_lane(self) -> None:
        spec = mod.ADDITIVE_WAVE26_PROGRAM_COST_PLANNING_SPECS[0]
        self.assertEqual(spec["name"], "program_cost_planning")
        self.assertEqual(spec["run"], "program-cost-planning-run-2026-12-24")
        self.assertEqual(spec["verifier"], "verify_program_cost_planning.py")
        self.assertEqual(spec["receipt_sha256"], WAVE26_RECEIPT_SHA256)
        receipt_path = ANALYSIS_DIR / spec["run"] / "receipt.json"
        self.assertEqual(hashlib.sha256(receipt_path.read_bytes()).hexdigest(), spec["receipt_sha256"])
        receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
        self.assertEqual(receipt["status"], "PROGRAM_COST_PLANNING_ONLY_NO_PURCHASE")
        self.assertEqual(receipt["claim_flags"]["purchases"], 0)
        self.assertEqual(receipt["claim_flags"]["vendor_contacts"], 0)
        self.assertEqual(receipt["claim_flags"]["animal_work"], 0)
        self.assertFalse(receipt["scientific_gate"]["native_gate_cleared"])
        self.assertEqual(receipt["scientific_gate"]["unresolved_structural_blockers"], 19)
        result = self.committed_success()
        self.assertTrue(result["ok"], msg=result["errors"])
        self.assertEqual((result["runs_verified"], result["outputs_verified"], result["tracked_input_pins_verified"]), (14, 85, 21))
        self.assertIn(spec["run"], result["historical_count_exclusion"]["excluded_from_historical_counts"])
        self.assertEqual(result["historical_count_exclusion"]["additive_wave26_program_cost_planning_receipts"], [f"analysis/{spec['run']}/receipt.json"])
        self.assertEqual(result["historical_wave26_program_cost_planning_excluded_from_legacy_counters"], [spec["run"]])
        lane = result["additive_wave26_program_cost_planning"]
        self.assertTrue(lane["ok"], msg=lane["errors"])
        self.assertEqual(len(lane["dossiers"]), 1)
        dossier = lane["dossiers"][0]
        self.assertTrue(dossier["hash_matches"])
        self.assertTrue(dossier["verifier_ok"])
        self.assertEqual(dossier["verifier_returncode"], 0)
        bad_specs = copy.deepcopy(mod.ADDITIVE_WAVE26_PROGRAM_COST_PLANNING_SPECS)
        bad_specs[0]["receipt_sha256"] = "0" * 64
        with mock.patch.object(mod, "ADDITIVE_WAVE26_PROGRAM_COST_PLANNING_SPECS", tuple(bad_specs)), mock.patch.object(mod.subprocess, "run") as run_mock:
            bad = mod.verify_additive_wave26_program_cost_planning(ANALYSIS_DIR, REPO_ROOT)
        self.assertFalse(bad["ok"])
        self.assertFalse(bad["dossiers"][0]["hash_matches"])
        self.assertEqual(run_mock.call_count, 0)
        self.assertTrue(any("receipt SHA-256 mismatch" in error for error in bad["errors"]))
        with tempfile.TemporaryDirectory(prefix="wave26-unified-tamper-") as temporary:
            temp_analysis = Path(temporary) / "analysis"
            temp_analysis.mkdir(parents=True)
            shutil.copy(ANALYSIS_DIR / "verify_program_cost_planning.py", temp_analysis / "verify_program_cost_planning.py")
            shutil.copy(ANALYSIS_DIR / "wave_common.py", temp_analysis / "wave_common.py")
            shutil.copytree(ANALYSIS_DIR / spec["run"], temp_analysis / spec["run"])
            tampered_path = temp_analysis / spec["run"] / "cost_register.json"
            tampered = json.loads(tampered_path.read_text(encoding="utf-8"))
            tampered["rows"][0]["currency"] = "EUR"
            tampered_path.write_text(json.dumps(tampered, indent=2, sort_keys=True) + "\n", encoding="utf-8")
            tampered_result = mod.verify_additive_wave26_program_cost_planning(temp_analysis, REPO_ROOT)
        self.assertFalse(tampered_result["ok"])
        self.assertTrue(tampered_result["dossiers"][0]["hash_matches"])
        self.assertFalse(tampered_result["dossiers"][0]["verifier_ok"])

    def test_additive_wave27_native_control_lane(self) -> None:
        spec = mod.ADDITIVE_WAVE27_NATIVE_CONTROL_SPECS[0]
        self.assertEqual(spec["name"], "bace_wave27_native_control")
        self.assertEqual(spec["run"], "bace-wave27-native-control-run-2026-12-24")
        self.assertEqual(spec["verifier"], "verify_bace_wave27_native_control.py")
        self.assertRegex(spec["receipt_sha256"], r"^[0-9a-f]{64}$")
        receipt_path = ANALYSIS_DIR / spec["run"] / "receipt.json"
        self.assertEqual(hashlib.sha256(receipt_path.read_bytes()).hexdigest(), spec["receipt_sha256"])
        receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
        self.assertIn(receipt["status"], {
            "proxy_control_repaired_under_predeclared_sampling_increase",
            "proxy_control_not_repaired_sampling_only",
            "audit_gate_failed_fail_closed",
            "audit_gates_passed_native_not_executed",
            "not_executed_preflight_only",
        })
        self.assertFalse(receipt["claims"]["native_gate_cleared"])
        self.assertFalse(receipt["claims"]["candidate_promotion_allowed"])
        self.assertFalse(receipt["claims"]["clinical_claim"])
        self.assertFalse(receipt["claims"]["animal_ready"])
        self.assertTrue(receipt["claims"]["wave22_candidate_results_are_diagnostic"])
        result = self.committed_success()
        self.assertTrue(result["ok"], msg=result["errors"])
        self.assertEqual((result["runs_verified"], result["outputs_verified"], result["tracked_input_pins_verified"]), (14, 85, 21))
        self.assertIn(spec["run"], result["historical_count_exclusion"]["excluded_from_historical_counts"])
        self.assertEqual(result["historical_count_exclusion"]["additive_wave27_native_control_receipts"], [f"analysis/{spec['run']}/receipt.json"])
        self.assertEqual(result["historical_wave27_native_control_excluded_from_legacy_counters"], [spec["run"]])
        lane = result["additive_wave27_native_control"]
        self.assertTrue(lane["ok"], msg=lane["errors"])
        self.assertEqual(len(lane["dossiers"]), 1)
        dossier = lane["dossiers"][0]
        self.assertTrue(dossier["hash_matches"])
        self.assertTrue(dossier["verifier_ok"])
        self.assertEqual(dossier["verifier_returncode"], 0)
        bad_specs = copy.deepcopy(mod.ADDITIVE_WAVE27_NATIVE_CONTROL_SPECS)
        bad_specs[0]["receipt_sha256"] = "0" * 64
        with mock.patch.object(mod, "ADDITIVE_WAVE27_NATIVE_CONTROL_SPECS", tuple(bad_specs)):
            bad = mod.verify_additive_wave27_native_control(ANALYSIS_DIR, REPO_ROOT)
        self.assertFalse(bad["ok"])
        self.assertFalse(bad["dossiers"][0]["hash_matches"])
        self.assertTrue(any("receipt SHA-256 mismatch" in error for error in bad["errors"]))

    def test_additive_wave28_fail_closed_statuses_are_exact(self) -> None:
        self.assertEqual(
            mod.WAVE28_FOUR_STATE_CONTROL_ACCEPTED_STATUSES,
            frozenset({
                "four_state_control_passed_under_predeclared_settings",
                "four_state_control_completed_with_state_failures",
                "smoke_failed_fail_closed",
                "integrity_or_budget_fail_closed",
            }),
        )
        self.assertNotIn("aa_smoke_failed_fail_closed", mod.WAVE28_FOUR_STATE_CONTROL_ACCEPTED_STATUSES)
        self.assertNotIn("integrity_or_provenance_failure_fail_closed", mod.WAVE28_FOUR_STATE_CONTROL_ACCEPTED_STATUSES)
        self.assertIn("smoke_failed_fail_closed", mod.WAVE28_FOUR_STATE_CONTROL_ACCEPTED_STATUSES)
        self.assertIn("integrity_or_budget_fail_closed", mod.WAVE28_FOUR_STATE_CONTROL_ACCEPTED_STATUSES)

    def test_additive_wave28_four_state_control_lane(self) -> None:
        spec = mod.ADDITIVE_WAVE28_FOUR_STATE_CONTROL_SPECS[0]
        self.assertEqual(spec["name"], "bace_wave28_four_state_control")
        self.assertEqual(spec["run"], "bace-wave28-four-state-control-run-2026-12-25")
        self.assertEqual(spec["verifier"], "verify_bace_wave28_four_state_control.py")
        self.assertRegex(spec["receipt_sha256"], r"^[0-9a-f]{64}$")
        workflow = (REPO_ROOT / ".github/workflows/bace-wave28-four-state-control.yml").read_text(encoding="utf-8")
        self.assertIn(spec["receipt_sha256"], workflow)
        receipt_path = ANALYSIS_DIR / spec["run"] / "receipt.json"
        self.assertEqual(hashlib.sha256(receipt_path.read_bytes()).hexdigest(), spec["receipt_sha256"])
        receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
        self.assertIn(receipt["status"], mod.WAVE28_FOUR_STATE_CONTROL_ACCEPTED_STATUSES)
        self.assertFalse(receipt["claims"]["native_gate_cleared"])
        self.assertFalse(receipt["claims"]["candidate_promotion_allowed"])
        self.assertTrue(receipt["claims"]["pdb2pqr_coordinate_rebuilding_performed"])
        result = self.committed_success()
        self.assertTrue(result["ok"], msg=result["errors"])
        lane = result["additive_wave28_four_state_control"]
        self.assertTrue(lane["ok"], msg=lane["errors"])
        self.assertEqual(len(lane["dossiers"]), 1)
        dossier = lane["dossiers"][0]
        self.assertTrue(dossier["hash_matches"])
        self.assertTrue(dossier["verifier_ok"])
        self.assertEqual(dossier["verifier_returncode"], 0)
        bad_specs = copy.deepcopy(mod.ADDITIVE_WAVE28_FOUR_STATE_CONTROL_SPECS)
        bad_specs[0]["receipt_sha256"] = "0" * 64
        with mock.patch.object(mod, "ADDITIVE_WAVE28_FOUR_STATE_CONTROL_SPECS", tuple(bad_specs)):
            bad = mod.verify_additive_wave28_four_state_control(ANALYSIS_DIR, REPO_ROOT)
        self.assertFalse(bad["ok"])
        self.assertFalse(bad["dossiers"][0]["hash_matches"])
        self.assertTrue(any("receipt SHA-256 mismatch" in error for error in bad["errors"]))

    def test_additive_wave29_native_recognition_audit_lane(self) -> None:
        spec = mod.ADDITIVE_WAVE29_NATIVE_RECOGNITION_AUDIT_SPECS[0]
        self.assertEqual(spec["name"], "bace_wave29_native_recognition_audit")
        self.assertEqual(spec["run"], "bace-wave29-native-recognition-audit-run-2026-12-25")
        self.assertEqual(spec["verifier"], "verify_bace_wave29_native_recognition_audit.py")
        self.assertEqual(spec["receipt_sha256"], "f55eab20d4a4b15e71e9671fc2d59acf5d5ea086c44291a04f2a26bae6d823ae")
        workflow = (REPO_ROOT / ".github/workflows/bace-wave29-native-recognition-audit.yml").read_text(encoding="utf-8")
        self.assertIn(spec["receipt_sha256"], workflow)
        main_workflow = (REPO_ROOT / ".github/workflows/wave-analysis-checks.yml").read_text(encoding="utf-8")
        self.assertIn(spec["receipt_sha256"], main_workflow)
        self.assertIn("wave29-native-recognition-audit-2026-12-25", main_workflow)
        receipt_path = ANALYSIS_DIR / spec["run"] / "receipt.json"
        self.assertEqual(hashlib.sha256(receipt_path.read_bytes()).hexdigest(), spec["receipt_sha256"])
        receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
        self.assertEqual(receipt["status"], "audit_complete_no_action")
        self.assertFalse(receipt["claims"]["native_gate_cleared"])
        self.assertFalse(receipt["claims"]["candidate_promotion_allowed"])
        self.assertFalse(receipt["claims"]["network_access"])
        self.assertEqual(receipt["claims"]["candidate_runs"], 0)
        self.assertTrue(receipt["claims"]["distance_contacts_are_not_hbond_validation"])
        self.assertEqual(receipt["claims"]["required_wording"], "Distance contacts are not H-bond validation.")
        result = self.committed_success()
        self.assertTrue(result["ok"], msg=result["errors"])
        self.assertEqual((result["runs_verified"], result["outputs_verified"], result["tracked_input_pins_verified"]), (14, 85, 21))
        self.assertIn(spec["run"], result["historical_count_exclusion"]["excluded_from_historical_counts"])
        self.assertEqual(result["historical_count_exclusion"]["additive_wave29_native_recognition_audit_receipts"], [f"analysis/{spec['run']}/receipt.json"])
        self.assertEqual(result["historical_wave29_native_recognition_audit_excluded_from_legacy_counters"], [spec["run"]])
        lane = result["additive_wave29_native_recognition_audit"]
        self.assertTrue(lane["ok"], msg=lane["errors"])
        self.assertEqual(len(lane["dossiers"]), 1)
        dossier = lane["dossiers"][0]
        self.assertTrue(dossier["hash_matches"])
        self.assertTrue(dossier["verifier_ok"])
        self.assertEqual(dossier["verifier_status"], "verified")
        self.assertEqual(dossier["verifier_returncode"], 0)
        bad_specs = copy.deepcopy(mod.ADDITIVE_WAVE29_NATIVE_RECOGNITION_AUDIT_SPECS)
        bad_specs[0]["receipt_sha256"] = "0" * 64
        with mock.patch.object(mod, "ADDITIVE_WAVE29_NATIVE_RECOGNITION_AUDIT_SPECS", tuple(bad_specs)):
            bad = mod.verify_additive_wave29_native_recognition_audit(ANALYSIS_DIR, REPO_ROOT)
        self.assertFalse(bad["ok"])
        self.assertFalse(bad["dossiers"][0]["hash_matches"])
        self.assertTrue(any("receipt SHA-256 mismatch" in error for error in bad["errors"]))
        fake = mod.subprocess.CompletedProcess(
            args=[], returncode=0, stderr="",
            stdout=json.dumps({"ok": True, "status": "verification_failed", "wave": 30, "receipt_sha256": "0" * 64}),
        )
        with mock.patch.object(mod.subprocess, "run", return_value=fake):
            wrong_identity = mod.verify_additive_wave29_native_recognition_audit(ANALYSIS_DIR, REPO_ROOT)
        self.assertFalse(wrong_identity["ok"])
        self.assertFalse(wrong_identity["dossiers"][0]["ok"])
        self.assertTrue(any("standalone verifier status drift" in error for error in wrong_identity["errors"]))
        self.assertTrue(any("standalone verifier wave drift" in error for error in wrong_identity["errors"]))
        self.assertTrue(any("standalone verifier receipt identity drift" in error for error in wrong_identity["errors"]))

    def test_additive_wave29_renamed_duplicate_is_schema_excluded_from_historical_paths(self) -> None:
        spec = mod.ADDITIVE_WAVE29_NATIVE_RECOGNITION_AUDIT_SPECS[0]
        with tempfile.TemporaryDirectory(prefix="wave29-renamed-duplicate-") as temporary:
            analysis_dir = Path(temporary) / "analysis"
            renamed = analysis_dir / "bace-wave29-renamed-duplicate-2026-12-25" / "receipt.json"
            renamed.parent.mkdir(parents=True)
            shutil.copy(ANALYSIS_DIR / spec["run"] / "receipt.json", renamed)
            historical = analysis_dir / "historical-run-2026-12-20" / "receipt.json"
            historical.parent.mkdir(parents=True)
            historical.write_text("{}\n", encoding="utf-8")
            self.assertTrue(mod._receipt_is_additive_wave29_schema(renamed))
            self.assertEqual(mod._historical_receipt_paths(analysis_dir, "*-2026-12-*/receipt.json"), [historical])

    def test_wave20_relocated_launcher_forwards_only_relocated_paths(self) -> None:
        with tempfile.TemporaryDirectory(prefix="wave21-unified-relocation-") as temporary:
            moved = Path(temporary) / "checkout"
            spec = mod.ADDITIVE_WAVE20_EXPERIMENTAL_STATE_GEOMETRY_SPECS[0]
            analysis_dir = moved / "analysis"
            receipt_path = analysis_dir / spec["run"] / "receipt.json"
            receipt_path.parent.mkdir(parents=True)
            receipt_path.write_text("{}\n", encoding="utf-8")
            verifier_path = analysis_dir / spec["verifier"]
            verifier_path.write_text(f"""import argparse
import json
from pathlib import Path
parser = argparse.ArgumentParser()
parser.add_argument('--repo-root', required=True)
parser.add_argument('--dossier', required=True)
parser.add_argument('--offline', action='store_true')
parser.add_argument('--receipt-sha256', required=True)
parser.add_argument('--json', action='store_true')
args = parser.parse_args()
root = Path(__file__).resolve().parent.parent
dossier = root / 'analysis' / {spec['run']!r}
original = Path({str(REPO_ROOT)!r})
if Path(args.repo_root).resolve() != root or Path(args.dossier).resolve() != dossier:
    raise SystemExit('path forwarding drift')
if original == Path(args.repo_root).resolve() or original == Path(args.dossier).resolve():
    raise SystemExit('original checkout was read')
print(json.dumps({{'ok': True, 'status': 'PATH_FORWARDING_OK', 'repo_root': args.repo_root, 'dossier_root': args.dossier}}))
""", encoding="utf-8")
            result = mod.verify_additive_wave20_experimental_state_geometry(analysis_dir, moved)
            item = result["dossiers"][0]
            self.assertEqual(item["verifier_returncode"], 0, result["errors"])
            self.assertTrue(item["verifier_ok"], result["errors"])
            self.assertEqual(item["verifier_result"]["repo_root"], str(moved.resolve()))
            self.assertEqual(item["verifier_result"]["dossier_root"], str(receipt_path.parent.resolve()))
            self.assertFalse(item["hash_matches"])

    def test_skip_additive_option_and_wave15_compatibility_alias(self) -> None:
        for option in ("--skip-additive", "--skip-additive-wave15"):
            with self.subTest(option=option), mock.patch.object(mod, "verify_all_wave_receipts", return_value={"ok": True}) as verify, mock.patch("builtins.print"):
                self.assertEqual(mod.main([option, "--json"]), 0)
                self.assertIs(verify.call_args.kwargs["verify_additive"], False)
        completed = subprocess.run([sys.executable, "-B", str(ANALYSIS_DIR / "verify_wave_receipts.py"), "--help"],
                                   capture_output=True, text=True, timeout=60, check=False)
        self.assertEqual(completed.returncode, 0, completed.stderr)
        self.assertIn("--skip-additive", completed.stdout)
        self.assertIn("--skip-additive-wave15", completed.stdout)
        self.assertIn("compatibility alias", completed.stdout)

    def test_committed_success_fixture_is_lazy_shared_and_isolated(self) -> None:
        previous = type(self)._committed_success_result
        success = {"ok": True, "errors": [], "nested": []}
        try:
            type(self)._committed_success_result = None
            with mock.patch.object(mod, "verify_all_wave_receipts", return_value=success) as verify:
                first = self.committed_success()
                first["nested"].append("local mutation")
                second = self.committed_success()
            self.assertEqual(verify.call_count, 1)
            self.assertEqual(second["nested"], [])
            self.assertIsNot(first, second)
        finally:
            type(self)._committed_success_result = previous

    def test_additive_lane_nonzero_exit_fails_closed_even_when_json_ok(self) -> None:
        w29_pin = mod.ADDITIVE_WAVE29_NATIVE_RECOGNITION_AUDIT_SPECS[0]["receipt_sha256"]
        fake_w29 = mod.subprocess.CompletedProcess(
            args=[], returncode=1, stderr="simulated child stderr crash",
            stdout=json.dumps({"ok": True, "status": "verified", "wave": 29, "receipt_sha256": w29_pin}),
        )
        with mock.patch.object(mod.subprocess, "run", return_value=fake_w29):
            res29 = mod.verify_additive_wave29_native_recognition_audit(ANALYSIS_DIR, REPO_ROOT)
        self.assertFalse(res29["ok"])
        self.assertFalse(res29["dossiers"][0]["ok"])
        self.assertTrue(any("exited non-zero" in e and "simulated child stderr crash" in e for e in res29["errors"]), msg=res29["errors"])

        fake_w27 = mod.subprocess.CompletedProcess(
            args=[], returncode=2, stderr="posebusters runtime error",
            stdout=json.dumps({"ok": True, "status": "proxy_control_not_repaired_sampling_only", "deep_audit_recomputed": False, "deep_audit_skip_reason": "test_reason", "warnings": ["w1"]}),
        )
        with mock.patch.object(mod.subprocess, "run", return_value=fake_w27):
            res27 = mod.verify_additive_wave27_native_control(ANALYSIS_DIR, REPO_ROOT, allow_missing_posebusters=True)
        self.assertFalse(res27["ok"])
        self.assertEqual(res27["dossiers"][0]["deep_audit_recomputed"], False)
        self.assertEqual(res27["dossiers"][0]["deep_audit_skip_reason"], "test_reason")
        self.assertEqual(res27["dossiers"][0]["warnings"], ["w1"])
        self.assertTrue(any("exited non-zero" in e and "posebusters runtime error" in e for e in res27["errors"]), msg=res27["errors"])

    def test_wave_analysis_dependency_pins_and_rdkit_preflight(self) -> None:
        text = (REPO_ROOT / ".github/workflows/wave-analysis-checks.yml").read_text(encoding="utf-8")
        self.assertIn("timeout-minutes: 45", text)
        self.assertIn("wave25-iris-reversal-power-2026-12-23", text)
        dependency = "python -m pip install --only-binary=:all: numpy==2.5.4 scipy==1.18.1 matplotlib==3.11.2 rdkit==2026.9.3 pypdf==7.3.1"
        preflight = 'run: python -B -c "import rdkit; from rdkit import Chem; from rdkit.Chem import inchi; assert inchi.INCHI_AVAILABLE; mol=Chem.MolFromSmiles(\'CC\'); assert Chem.MolToInchi(mol) == \'InChI=1S/C2H6/c1-2/h1-2H3\'; assert Chem.MolToInchiKey(mol) == \'OTMSDBZUPAUEDD-UHFFFAOYSA-N\'; print(rdkit.__version__)"'
        self.assertIn(dependency, text)
        self.assertEqual(text.count(preflight), 1)
        self.assertLess(text.index(dependency), text.index(preflight))
        self.assertLess(text.index(preflight), text.index("- name: Verify pinned artifact SHA-256 receipts"))
        self.assertIn("actions/checkout@3d3c42e5aac5ba805825da76410c181273ba90b1", text)
        self.assertIn("persist-credentials: false", text)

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
            timeout=900,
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
