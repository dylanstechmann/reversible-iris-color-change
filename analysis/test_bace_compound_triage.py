"""Focused policy, registry, docking, mutation, notebook and preservation tests for Wave 22."""
from __future__ import annotations

import copy
import csv
import hashlib
import io
import json
import math
import os
import platform
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import unittest
from pathlib import Path
from unittest import mock

ANALYSIS = Path(__file__).resolve().parent
REPO_ROOT = ANALYSIS.parent
if str(ANALYSIS) not in sys.path:
    sys.path.insert(0, str(ANALYSIS))

import run_bace_compound_triage as driver
import verify_bace_compound_triage as verifier


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))

DOSSIER = REPO_ROOT / verifier.OUT_REL
POLICY_PATH = REPO_ROOT / verifier.POLICY_REL
RECEIPT_PATH = DOSSIER / "receipt.json"
WORKFLOW = REPO_ROOT / ".github/workflows/bace-compound-triage.yml"
WAVE_WORKFLOW = REPO_ROOT / ".github/workflows/wave-analysis-checks.yml"


def load(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def refresh_receipt_hashes(dossier: Path) -> None:
    receipt_path = dossier / "receipt.json"
    receipt = load(receipt_path)
    outputs = {}
    for path in sorted(dossier.rglob("*")):
        if path.is_file() and path.name != "receipt.json":
            rel = path.relative_to(dossier).as_posix()
            outputs[rel] = {"bytes": path.stat().st_size, "sha256": sha256(path)}
    receipt["outputs"] = outputs
    receipt["expected_file_inventory"] = sorted(outputs.keys())
    receipt_path.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def write_synthetic_source(root: Path, rows: list[dict[str, str]]) -> tuple[Path, dict]:
    path = root / "synthetic_inventory.csv"
    fields = ["name", "smiles", "cid", "role", "status", "note"]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: row.get(key, "") for key in fields})
    spec = {
        "key": "synthetic_inventory",
        "path": str(path),
        "smiles_column": "smiles",
        "name_column": "name",
        "identifier_column": "cid",
        "role_column": "role",
        "context_columns": ["status", "note"],
    }
    return path, spec


class PolicyAndPolicyBoundaryTests(unittest.TestCase):
    def test_policy_predeclares_hashes_caps_seeds_and_claim_flags(self) -> None:
        policy = load(POLICY_PATH)
        self.assertEqual(policy["schema"], "reversible-iris-color-change/bace-compound-triage-policy/1")
        self.assertTrue(policy["predeclared_before_docking_outcomes"])
        self.assertEqual(sha256(POLICY_PATH), verifier.TRUSTED_POLICY_SHA256)
        self.assertEqual(policy["scope"]["historical_wave12_planned_run_count"], 80)
        self.assertEqual(policy["scope"]["historical_wave12_actual_run_count"], 0)
        self.assertIn("not 80 compounds", policy["scope"]["historical_wave12_runs_meaning"])
        self.assertEqual(policy["ranking_policy"]["screening_cap"], 12)
        self.assertEqual(policy["ranking_policy"]["confirmation_cap"], 4)
        self.assertEqual(policy["ranking_policy"]["procurement_cap"], 4)
        self.assertEqual(policy["proxy_docking"]["screening"]["seed"], 20261222)
        self.assertEqual(policy["proxy_docking"]["confirmation"]["seeds"], [20261215, 20261216, 20261217, 20261218])
        self.assertFalse(policy["claim_flags"]["vina_score_is_measured_affinity"])
        self.assertFalse(policy["claim_flags"]["proxy_redocking_is_validated_native_redocking"])
        self.assertFalse(policy["claim_flags"]["native_gate_cleared"])
        self.assertFalse(policy["claim_flags"]["animal_dosing_readiness_claimed"])
        self.assertFalse(policy["claim_flags"]["decision_grade"])
        self.assertFalse(policy["proxy_docking"]["post_failed_proxy_control"]["decision_grade"])
        self.assertFalse(policy["proxy_docking"]["post_failed_proxy_control"]["candidate_promotion_allowed"])
        self.assertEqual(policy["proxy_docking"]["post_failed_proxy_control"]["diagnostic_status"], "diagnostic_after_failed_proxy_control")
        self.assertEqual(policy["proxy_docking"]["assay_calibration_panel"]["panel_type"], "assay_calibration_panel")
        self.assertFalse(policy["proxy_docking"]["assay_calibration_panel"]["commercial_availability_verified"])
        self.assertFalse(policy["proxy_docking"]["assay_calibration_panel"]["animal_ready"])
        self.assertIn("either-side failure", policy["proxy_docking"]["historical_native_execution_rule"])
        for source in policy["source_inventories"]:
            self.assertEqual(sha256(REPO_ROOT / source["path"]), source["sha256"])
        self.assertEqual(sha256(POLICY_PATH), load(RECEIPT_PATH)["policy_sha256"])

    def test_policy_load_rejects_source_hash_or_row_count_drift(self) -> None:
        policy, errors = verifier.load_policy(REPO_ROOT)
        self.assertEqual(errors, [])
        bad = copy.deepcopy(policy)
        bad["source_inventories"][0]["sha256"] = "0" * 64
        with tempfile.TemporaryDirectory(prefix="wave22-policy-") as temporary:
            root = Path(temporary)
            (root / "analysis").mkdir(parents=True)
            (root / verifier.POLICY_REL).write_text(json.dumps(bad, indent=2, sort_keys=True) + "\n", encoding="utf-8")
            for source in policy["source_inventories"]:
                target = root / source["path"]
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(REPO_ROOT / source["path"], target)
            _, temp_errors = verifier.load_policy(root)
            self.assertTrue(any("policy SHA" in err or "source inventory SHA" in err for err in temp_errors))


class SyntheticRegistryBoundaryTests(unittest.TestCase):
    def _build(self, rows: list[dict[str, str]]):
        policy = load(POLICY_PATH)
        with tempfile.TemporaryDirectory(prefix="wave22-registry-") as temporary:
            root = Path(temporary)
            _, spec = write_synthetic_source(root, rows)
            ranked, duplicates, info = driver.build_registry(REPO_ROOT, policy, [spec])
            return ranked, duplicates, info

    def test_duplicates_first_occurrence_wins_full_inchikey(self) -> None:
        ranked, duplicates, info = self._build([
            {"name": "first", "smiles": "CCO", "cid": "1", "role": "r1"},
            {"name": "dup", "smiles": "OCC", "cid": "2", "role": "r2"},
            {"name": "other", "smiles": "CC(=O)O", "cid": "3", "role": "r3"},
        ])
        valid = [row for row in ranked if row["parse_status"] == "ok"]
        self.assertEqual(len(valid), 2)
        self.assertEqual(len(duplicates), 1)
        self.assertEqual(duplicates[0]["duplicate_source_name"], "dup")
        self.assertEqual(duplicates[0]["kept_source_name"], "first")
        self.assertEqual(duplicates[0]["reason"], "duplicate_full_inchikey_first_occurrence_kept")
        self.assertEqual(info["counts"]["duplicate_rows"], 1)
        self.assertEqual(info["counts"]["unique_valid_structures"], 2)
        self.assertEqual({row["source_name"]: row["original_smiles"] for row in valid}["first"], "CCO")

    def test_missing_invalid_and_salts_are_explicit_and_not_silently_desalted(self) -> None:
        ranked, duplicates, info = self._build([
            {"name": "missing", "smiles": "", "cid": "1"},
            {"name": "invalid", "smiles": "C1CC", "cid": "2"},
            {"name": "salt", "smiles": "CC(=O)O.[Na+]", "cid": "3"},
            {"name": "single", "smiles": "CCCCCO", "cid": "4"},
        ])
        by_name = {row["source_name"]: row for row in ranked}
        self.assertEqual(by_name["missing"]["parse_status"], "missing_structure")
        self.assertEqual(by_name["missing"]["docking_eligible"], "false")
        self.assertEqual(by_name["invalid"]["parse_status"], "invalid_smiles")
        self.assertEqual(by_name["invalid"]["docking_eligible"], "false")
        salt = by_name["salt"]
        self.assertEqual(salt["docking_eligible"], "false")
        self.assertIn("multicomponent_salt_no_silent_desalting", salt["docking_exclusion_reason"])
        self.assertEqual(salt["original_smiles"], "CC(=O)O.[Na+]")
        self.assertIn(".", salt["canonical_isomeric_smiles"])
        self.assertIn("Na", salt["canonical_isomeric_smiles"])
        self.assertEqual(salt["component_count"], "2")
        self.assertEqual(by_name["single"]["docking_eligible"], "true")
        self.assertEqual(info["counts"]["missing_or_invalid_rows"], 2)
        self.assertEqual(info["counts"]["candidate_library_rows"], 4)
        self.assertEqual(info["counts"]["unique_valid_structures"], 2)
        self.assertEqual(info["counts"]["exclusion_reason_counts"]["multicomponent_salt_no_silent_desalting"], 1)

    def test_stereochemistry_protonation_and_tautomer_boundaries_are_explicit(self) -> None:
        ranked, duplicates, info = self._build([
            {"name": "unspecified_stereo", "smiles": "NC(C)C(=O)O", "cid": "1"},
            {"name": "stereo_a", "smiles": "N[C@@H](C)C(=O)O", "cid": "2"},
            {"name": "stereo_b", "smiles": "N[C@H](C)C(=O)O", "cid": "3"},
            {"name": "acid_neutral", "smiles": "CC(=O)O", "cid": "4"},
            {"name": "acid_deprotonated", "smiles": "CC(=O)[O-]", "cid": "5"},
            {"name": "keto", "smiles": "CC(=O)C", "cid": "6"},
            {"name": "enol", "smiles": "CC(O)=C", "cid": "7"},
        ])
        by_name = {row["source_name"]: row for row in ranked}
        self.assertEqual(by_name["unspecified_stereo"]["stereo_status"], "unspecified_present")
        self.assertEqual(by_name["unspecified_stereo"]["docking_eligible"], "false")
        self.assertIn("unspecified_stereochemistry", by_name["unspecified_stereo"]["docking_exclusion_reason"])
        self.assertEqual(by_name["stereo_a"]["stereo_status"], "fully_specified")
        self.assertEqual(by_name["stereo_b"]["stereo_status"], "fully_specified")
        self.assertNotEqual(by_name["stereo_a"]["full_inchikey"], by_name["stereo_b"]["full_inchikey"])
        self.assertEqual(by_name["acid_neutral"]["formal_charge"], "0")
        self.assertEqual(by_name["acid_deprotonated"]["formal_charge"], "-1")
        self.assertNotEqual(by_name["acid_neutral"]["full_inchikey"], by_name["acid_deprotonated"]["full_inchikey"])
        self.assertEqual(by_name["acid_deprotonated"]["protonation_status"], "source_form_preserved_no_ph_correction")
        self.assertEqual(by_name["keto"]["tautomer_status"], "source_form_preserved_no_tautomer_enumeration")
        self.assertNotEqual(by_name["keto"]["full_inchikey"], by_name["enol"]["full_inchikey"])
        self.assertEqual(len([row for row in ranked if row["parse_status"] == "ok"]), 7)
        self.assertEqual(duplicates, [])

    def test_deterministic_ordering_and_tie_break(self) -> None:
        rows_a = [
            {"name": "b", "smiles": "CCO", "cid": "2"},
            {"name": "a", "smiles": "CC(=O)O", "cid": "1"},
            {"name": "c", "smiles": "CCC", "cid": "3"},
        ]
        ranked1, dup1, info1 = self._build(rows_a)
        ranked2, dup2, info2 = self._build(rows_a)
        def normalized(rows):
            return [{key: ("" if key == "source_path" else value) for key, value in row.items()} for row in rows]
        self.assertEqual(normalized(ranked1), normalized(ranked2))
        self.assertEqual(dup1, dup2)
        self.assertEqual(info1, info2)
        valid = [row for row in ranked1 if row["parse_status"] == "ok"]
        keys = [(float(row["property_triage_score"]), row["full_inchikey"], row["registry_id"]) for row in valid]
        self.assertEqual(keys, sorted(keys))
        self.assertEqual([row["triage_rank"] for row in valid], [str(i) for i in range(1, len(valid) + 1)])
        self.assertTrue(all(row["registry_id"].startswith("BCT") for row in ranked1))


class DossierVerificationTests(unittest.TestCase):
    _result = None
    _mutations = None

    @classmethod
    def base_result(cls):
        if cls._result is None:
            cls._result = verifier.verify_dossier(REPO_ROOT, DOSSIER, expected_receipt_sha=None, check_release_pins=False)
        return copy.deepcopy(cls._result)

    @classmethod
    def mutation_result(cls):
        if cls._mutations is None:
            cls._mutations = verifier.run_mutation_tests(REPO_ROOT, DOSSIER)
        return copy.deepcopy(cls._mutations)

    def test_receipt_contract_counts_and_claims(self) -> None:
        receipt = load(RECEIPT_PATH)
        self.assertEqual(receipt["schema"], "reversible-iris-color-change/bace-compound-triage-receipt/1")
        self.assertEqual(receipt["branch"], "wave22-compound-triage-colab-2026-12-22")
        self.assertEqual(receipt["base_commit"], "8889e355ce1e55d92967ab8caaf021784126d915")
        self.assertEqual(receipt["status"], "BACE_COMPOUND_TRIAGE_DIAGNOSTIC_AFTER_FAILED_PROXY_CONTROL")
        self.assertEqual(receipt["diagnostic_status"], "diagnostic_after_failed_proxy_control")
        self.assertFalse(receipt["decision_grade"])
        self.assertFalse(receipt["candidate_promotion_allowed"])
        self.assertFalse(receipt["proxy_control_passed"])
        self.assertFalse(receipt["historical_native_execution_rule_satisfied"])
        self.assertFalse(receipt["candidate_proxy_results_decision_grade"])
        panel = receipt["assay_calibration_panel"]
        self.assertEqual(panel["panel_type"], "assay_calibration_panel")
        self.assertFalse(panel["commercial_availability_verified"])
        self.assertTrue(panel["vendor_quote_and_identity_purity_review_required"])
        self.assertFalse(panel["animal_ready"])
        self.assertTrue(panel["no_purchase_made"])
        self.assertEqual(receipt["laboratory_handoff"]["path"], "laboratory_handoff.md")
        self.assertTrue(receipt["laboratory_handoff"]["generated_and_receipted"])
        counts = receipt["counts"]
        self.assertEqual(counts["source_rows_total"], 100)
        self.assertEqual(counts["duplicate_rows"], 7)
        self.assertEqual(counts["unique_valid_structures"], 93)
        self.assertEqual(counts["candidate_library_rows"], 93)
        self.assertEqual(counts["docking_eligible_structures"], 72)
        self.assertEqual(counts["docking_excluded_structures"], 21)
        self.assertEqual(counts["exclusion_reason_counts"], {"multicomponent_salt_no_silent_desalting": 2, "unspecified_stereochemistry": 19})
        self.assertEqual(receipt["procurement_candidate_count"], 4)
        self.assertEqual(receipt["procurement_evidence_tier"], "diagnostic_after_failed_proxy_control")
        self.assertEqual(receipt["historical_wave12"]["planned_native_configurations"], 80)
        self.assertEqual(receipt["historical_wave12"]["actual_native_runs"], 0)
        self.assertTrue(receipt["historical_wave12"]["preserved_unchanged"])
        self.assertEqual(receipt["docking"]["new_proxy_actual_docking_runs"], 64)
        self.assertEqual(receipt["docking"]["new_proxy_completed_docking_runs"], 64)
        self.assertEqual(receipt["docking"]["new_proxy_failed_docking_runs"], 0)
        self.assertEqual(receipt["docking"]["reused_existing_pose_runs_in_this_rebuild"], 64)
        self.assertEqual(receipt["docking"]["vina_runs_executed_in_this_rebuild"], 0)
        self.assertFalse(receipt["docking"]["native_gate_cleared"])
        self.assertFalse(receipt["claim_flags"]["vina_score_is_measured_affinity"])
        self.assertFalse(receipt["claim_flags"]["animal_dosing_readiness_claimed"])
        self.assertFalse(receipt["claim_flags"]["proxy_control_passed"])

    def test_registry_csvs_preserve_sources_and_dedupe(self) -> None:
        library = read_csv(DOSSIER / "candidate_library.csv")
        triage = read_csv(DOSSIER / "triage_ranked.csv")
        duplicates = read_csv(DOSSIER / "duplicates_excluded.csv")
        self.assertEqual(len(library), 93)
        self.assertEqual(len(triage), 93)
        self.assertEqual(len(duplicates), 7)
        self.assertEqual([row["registry_id"] for row in library], sorted(row["registry_id"] for row in library))
        self.assertEqual(triage[0]["source_name"], "compound6")
        self.assertEqual(triage[0]["registry_id"], "BCT0004")
        selected = [row for row in triage if row["docking_screening_selected"] == "true"]
        self.assertEqual(len(selected), 12)
        self.assertTrue(all(row["docking_eligible"] == "true" for row in selected))
        salt_rows = [row for row in library if "multicomponent_salt_no_silent_desalting" in row["docking_exclusion_reason"]]
        self.assertEqual(len(salt_rows), 2)
        self.assertTrue(all("." in row["original_smiles"] for row in salt_rows))
        stereo_rows = [row for row in library if "unspecified_stereochemistry" in row["docking_exclusion_reason"]]
        self.assertEqual(len(stereo_rows), 19)
        self.assertTrue(all(row["stereo_status"] == "unspecified_present" for row in stereo_rows))
        self.assertTrue(all(row["protonation_status"] == "source_form_preserved_no_ph_correction" for row in library))
        self.assertTrue(all(row["tautomer_status"] == "source_form_preserved_no_tautomer_enumeration" for row in library))

    def test_procurement_panel_is_biochemical_only_and_flagged(self) -> None:
        rows = read_csv(DOSSIER / "procurement_candidates.csv")
        self.assertEqual(len(rows), 4)
        self.assertEqual([row["procurement_rank"] for row in rows], ["1", "2", "3", "4"])
        self.assertEqual([row["source_name"] for row in rows], ["compound6", "NB-360", "CNP520", "verubecestat"])
        expected_roles = {
            "compound6": ("exact paired BACE1/BACE2 structural control; no pigmentation role inferred", ""),
            "NB-360": ("literature dual BACE1/BACE2 inhibitor and PMEL/hair-depigmentation positive control", "https://doi.org/10.1038/srep21917"),
            "CNP520": ("BACE1-selective pigmentation-sparing comparator (umibecestat)", "https://doi.org/10.15252/emmm.201809316;https://doi.org/10.1021/acs.jmedchem.1c01300"),
            "verubecestat": ("exact paired structural control; no selectivity inference from proxy scores", ""),
        }
        for row in rows:
            self.assertIn("biochemical", row["purchase_hypothesis"])
            self.assertIn("not animal-ready", row["purchase_hypothesis"])
            self.assertIn("not a validated eye-drug candidate", row["purchase_hypothesis"])
            self.assertEqual(row["allowed_claim_scope"], "in_silico_triage_and_assay_calibration_panel_hypothesis_only_not_animal_ready")
            self.assertEqual(row["docking_evidence_tier"], "diagnostic_after_failed_proxy_control")
            self.assertEqual(row["panel_type"], "assay_calibration_panel")
            self.assertEqual(row["diagnostic_status"], "diagnostic_after_failed_proxy_control")
            self.assertEqual(row["decision_grade"], "false")
            self.assertEqual(row["proxy_control_passed"], "false")
            self.assertEqual(row["historical_native_execution_rule_satisfied"], "false")
            self.assertEqual(row["candidate_proxy_results_decision_grade"], "false")
            self.assertEqual(row["candidate_promotion_allowed"], "false")
            self.assertEqual(row["commercial_availability_verified"], "false")
            self.assertEqual(row["vendor_quote_and_identity_purity_review_required"], "true")
            self.assertEqual(row["animal_ready"], "false")
            self.assertEqual(row["pains_alerts"], "0")
            self.assertEqual(row["measured_activity_claim_status"], "requires_future_assay")
            role, cites = expected_roles[row["source_name"]]
            self.assertEqual(row["literature_role"], role)
            self.assertEqual(row["literature_citations"], cites)

    def test_proxy_docking_labels_counts_and_native_gate_preserved(self) -> None:
        results = load(DOSSIER / "proxy_docking_results.json")
        self.assertEqual(results["explicit_label"], "proxy_redocking")
        self.assertEqual(results["lane_name"], "exploratory_proxy_docking_not_validated_native_redocking")
        self.assertFalse(results["native_gate_cleared"])
        self.assertEqual(results["status"], "proxy_redocking_completed_not_native_gate_cleared")
        self.assertEqual(results["diagnostic_status"], "diagnostic_after_failed_proxy_control")
        self.assertFalse(results["decision_grade"])
        self.assertFalse(results["candidate_promotion_allowed"])
        self.assertFalse(results["proxy_control_passed"])
        self.assertFalse(results["historical_native_execution_rule_satisfied"])
        self.assertFalse(results["candidate_proxy_results_decision_grade"])
        self.assertIn("either-side failure", results["historical_native_execution_rule"])
        self.assertEqual(results["native_redocking"]["label"], "proxy_redocking_not_validated_native_redocking")
        self.assertEqual(results["native_redocking"]["runs_attempted"], 8)
        self.assertEqual(results["candidate_screening"]["summary"]["runs_attempted"], 24)
        self.assertEqual(len(results["candidate_confirmation"]["runs"]), 32)
        self.assertEqual(results["actual_proxy_docking_runs"], 64)
        self.assertEqual(results["completed_proxy_docking_runs"], 64)
        self.assertEqual(results["failed_proxy_docking_runs"], 0)
        self.assertEqual(results["reused_existing_pose_runs_in_this_rebuild"], 64)
        self.assertEqual(results["vina_runs_executed_in_this_rebuild"], 0)
        self.assertEqual(results["historical_wave12_planned_native_runs"], 80)
        self.assertEqual(results["historical_wave12_actual_native_runs"], 0)
        self.assertFalse(results["native_redocking"]["proxy_redocking_acceptance_under_existing_criteria"])
        self.assertEqual(results["candidate_screening"]["label"], "exploratory_proxy_screening_diagnostic_after_failed_proxy_control_not_measured_affinity")
        self.assertEqual(results["candidate_confirmation"]["label"], "exploratory_proxy_four_seed_diagnostic_repeatability_after_failed_proxy_control_not_measured_affinity")
        for section in ("candidate_screening", "candidate_confirmation"):
            self.assertEqual(results[section]["diagnostic_status"], "diagnostic_after_failed_proxy_control")
            self.assertFalse(results[section]["decision_grade"])
            self.assertFalse(results[section]["candidate_promotion_allowed"])
            self.assertFalse(results[section]["proxy_control_passed"])
        for pid in ("7D2V", "7D5B"):
            repair = results["receptor_origin_and_repairs"][pid]["repairs"]
            self.assertFalse(repair["waters_included"])
            self.assertEqual(repair["rebuilt_missing_heavy_atom_count_excluding_oxt"], 52 if pid == "7D2V" else 55)
            self.assertEqual(repair["added_oxt_count"], 1)
            disp = repair["retained_heavy_atom_displacements"]
            self.assertEqual(disp["moved_gt_0.001A_count"], 8 if pid == "7D2V" else 6)
            self.assertGreater(disp["max_displacement_angstrom"], 2.0)
        self.assertEqual(len(results["receptor_origin_and_repairs"]["7D5B"]["origin"]["altloc_residues"]), 15)
        self.assertEqual(len(results["receptor_origin_and_repairs"]["7D2V"]["origin"]["altloc_residues"]), 0)
        self.assertEqual(results["toolchain_versions"]["original_observed_docking_toolchain"]["vina"], "1.2.7")
        self.assertFalse(results["toolchain_versions"]["current_rebuild_observation"]["vina_executed_for_pose_generation_in_this_rebuild"])
        self.assertEqual(results["toolchain_versions"]["current_rebuild_observation"]["vina_runs_executed_in_this_rebuild"], 0)
        self.assertTrue(results["toolchain_versions"]["current_rebuild_observation"]["receptor_preparation_tools_executed_in_this_rebuild"])

    def test_reuse_metadata_and_energy_accounting(self) -> None:
        results = load(DOSSIER / "proxy_docking_results.json")
        all_runs = list(results["native_redocking"]["runs"]) + list(results["candidate_screening"]["runs"]) + list(results["candidate_confirmation"]["runs"])
        self.assertEqual(len(all_runs), 64)
        for run in all_runs:
            self.assertIs(run["reused_existing_pose"], True)
            self.assertEqual(run["energies"], [])
            self.assertIs(run["energies_unavailable_on_reuse"], True)
        for run in results["native_redocking"]["runs"]:
            self.assertEqual(len(run["pose_scores_kcal_per_mol"]), run["mode_count"])
            self.assertEqual(run["pose_scores_kcal_per_mol"][0], run["modes"][0]["vina_score_kcal_per_mol"])
        for run in results["candidate_screening"]["runs"] + results["candidate_confirmation"]["runs"]:
            self.assertEqual(len(run["all_mode_scores_kcal_per_mol"]), run["mode_count"])

    def test_laboratory_handoff_content_and_citations(self) -> None:
        path = DOSSIER / "laboratory_handoff.md"
        self.assertTrue(path.is_file())
        text = path.read_text(encoding="utf-8")
        for fragment in (
            "assay_calibration_panel", "commercial_availability_verified=false",
            "vendor_quote_and_identity_purity_review_required=true", "animal_ready=false",
            "No compound was purchased", "diagnostic_after_failed_proxy_control",
            "NB-360", "CNP520", "compound6", "verubecestat",
            "recombinant BACE2/BACE1 concentration-response", "PMEL", "washout",
            "BACE2-dependence", "primary adult human iris stromal melanocytes",
            "iris organ culture", "formulation", "melanin-binding", "ocular tolerance",
            "IACUC", "ARRIVE", "3Rs", "BCOP", "OECD TG437", "TG438",
            "acute corneal irritation", "not iris efficacy", "species differences",
            "slow or uncertain", "gross iris color", "qualified providers",
            "No direct animal dosing",
        ):
            self.assertIn(fragment.lower(), text.lower(), msg=f"missing: {fragment}")
        for url in verifier.LAB_CITATIONS:
            self.assertIn(url, text)
        self.assertIn("https://doi.org/10.1038/srep21917", text)
        self.assertIn("https://doi.org/10.15252/emmm.201809316", text)
        self.assertIn("https://doi.org/10.1021/acs.jmedchem.1c01300", text)
        self.assertIn("laboratory_handoff.md", (DOSSIER / "report.md").read_text(encoding="utf-8"))

    def test_independent_verifier_passes_and_mutations_detected(self) -> None:
        result = self.base_result()
        self.assertTrue(result["ok"], msg=result["errors"])
        self.assertEqual(result["status"], "BACE_COMPOUND_TRIAGE_VERIFIED")
        self.assertTrue(all(result["checks"].values()), msg=result["checks"])
        mutations = self.mutation_result()
        self.assertTrue(mutations["baseline_verification_ok"])
        self.assertTrue(mutations["all_passed"], msg=[c for c in mutations["cases"] if not c["passed"]])
        self.assertGreaterEqual(mutations["case_count"], 38)

    def test_docking_claim_native_proxy_confusion_and_run_inflation_detected(self) -> None:
        cases = {
            "claim": (lambda data: data["claim_flags"].__setitem__("vina_score_is_measured_affinity", True), "proxy_docking"),
            "native_proxy": (lambda data: data["native_redocking"].__setitem__("label", "validated_native_redocking"), "proxy_docking"),
            "native_gate": (lambda data: data.__setitem__("native_gate_cleared", True), "proxy_docking"),
            "run_inflation": (lambda data: data.__setitem__("actual_proxy_docking_runs", 80), "proxy_docking"),
            "decision_grade": (lambda data: data.__setitem__("decision_grade", True), "proxy_docking"),
            "proxy_control": (lambda data: data.__setitem__("proxy_control_passed", True), "proxy_docking"),
        }
        for name, (mutate, bucket) in cases.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory(prefix="wave22-adversarial-") as temporary:
                target = Path(temporary) / "dossier"
                shutil.copytree(DOSSIER, target)
                path = target / "proxy_docking_results.json"
                data = load(path)
                mutate(data)
                path.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n", encoding="utf-8")
                refresh_receipt_hashes(target)
                result = verifier.verify_dossier(REPO_ROOT, target, expected_receipt_sha=None, check_release_pins=False)
                self.assertFalse(result["ok"], msg=f"mutation {name} was not detected")
                self.assertFalse(result["checks"][bucket], msg=f"bucket {bucket} did not reflect failure for {name}")

    def test_verify_check_flags_reflect_actual_failures(self) -> None:
        mutations = [
            ("receipt_and_outputs", lambda d: (d / "candidate_library.csv").write_text((d / "candidate_library.csv").read_text(encoding="utf-8") + " \n", encoding="utf-8")),
            ("external_resources", verifier._mutate_external_resources),
            ("provenance", verifier._mutate_environment_patch),
            ("laboratory_handoff", verifier._mutate_lab_handoff_citation),
            ("proxy_docking", verifier._mutate_diagnostic_flag),
            ("registry_and_ranking", lambda d: verifier._mutate_csv_cell(d, "candidate_library.csv", 0, "protonation_status", "neutralized")),
        ]
        for bucket, mutate in mutations:
            with self.subTest(bucket=bucket), tempfile.TemporaryDirectory(prefix="wave22-checkflag-") as temporary:
                target = Path(temporary) / "dossier"
                shutil.copytree(DOSSIER, target)
                mutate(target)
                result = verifier.verify_dossier(REPO_ROOT, target, expected_receipt_sha=None, check_release_pins=False)
                self.assertFalse(result["ok"])
                self.assertFalse(result["checks"][bucket], msg=f"check {bucket} stayed true; errors={result['errors'][:3]}")
                self.assertTrue(any(result["check_errors"][bucket]), msg=f"no bucket errors for {bucket}")

    def test_receipt_output_hash_and_extra_file_tamper_detected(self) -> None:
        with tempfile.TemporaryDirectory(prefix="wave22-hash-") as temporary:
            target = Path(temporary) / "dossier"
            shutil.copytree(DOSSIER, target)
            path = target / "candidate_library.csv"
            path.write_text(path.read_text(encoding="utf-8") + " ", encoding="utf-8")
            result = verifier.verify_dossier(REPO_ROOT, target, expected_receipt_sha=None, check_release_pins=False)
            self.assertFalse(result["ok"])
            self.assertFalse(result["checks"]["receipt_and_outputs"])
            self.assertTrue(any("output" in error.lower() or "hash" in error.lower() for error in result["errors"]))
        with tempfile.TemporaryDirectory(prefix="wave22-extra-") as temporary:
            target = Path(temporary) / "dossier"
            shutil.copytree(DOSSIER, target)
            (target / "unexpected.txt").write_text("x\n", encoding="utf-8")
            result = verifier.verify_dossier(REPO_ROOT, target, expected_receipt_sha=None, check_release_pins=False)
            self.assertFalse(result["ok"])
            self.assertFalse(result["checks"]["receipt_and_outputs"])

    def test_pains_positive_excluded_on_docked_and_fallback_paths(self) -> None:
        policy = load(POLICY_PATH)
        library_rows = read_csv(DOSSIER / "candidate_library.csv")
        clean = copy.deepcopy(library_rows[0])
        clean.update({"registry_id": "BCT9001", "source_name": "clean_control", "pains_alerts": "0", "docking_eligible": "true"})
        pains = copy.deepcopy(clean)
        pains.update({"registry_id": "BCT9002", "source_name": "pains_positive", "pains_alerts": "1"})
        rows, tier = driver.build_procurement_rows([pains, clean], None, policy)
        self.assertEqual(tier, "property_only_lower_confidence")
        self.assertEqual([row["source_name"] for row in rows], ["clean_control"])
        self.assertTrue(all(row["pains_alerts"] == "0" for row in rows))
        def fake_conf(entry: dict[str, str], priority: float) -> dict:
            return {
                "registry_id": entry["registry_id"], "source_name": entry["source_name"],
                "full_inchikey": entry["full_inchikey"], "property_triage_score": 0.5,
                "median_bace1_vina_score_kcal_per_mol": -8.0,
                "median_bace2_vina_score_kcal_per_mol": -8.5,
                "bace2_minus_bace1_median_delta": -0.5,
                "bace2_seed_score_range": 0.2,
                "seeds_completed_bace1": 4, "seeds_completed_bace2": 4,
                "all_seeds_complete_both_targets": True,
                "procurement_priority_score": priority,
                "diagnostic_status": "diagnostic_after_failed_proxy_control",
                "decision_grade": False, "candidate_promotion_allowed": False,
            }
        docking = {
            "diagnostic_status": "diagnostic_after_failed_proxy_control",
            "proxy_control_passed": False,
            "candidate_screening": {"summary": {"per_compound": {}}},
            "procurement_ranking": [fake_conf(pains, 0.1), fake_conf(clean, 0.2)],
        }
        rows, tier = driver.build_procurement_rows([pains, clean], docking, policy)
        self.assertEqual(tier, "diagnostic_after_failed_proxy_control")
        self.assertEqual([row["source_name"] for row in rows], ["clean_control"])
        self.assertTrue(all(row["pains_alerts"] == "0" for row in rows))
        # Fallback path with all PAINS-positive yields empty panel, not a PAINS row.
        rows2, _ = driver.build_procurement_rows([pains], None, policy)
        self.assertEqual(rows2, [])

    def test_symmetry_contact_recovery_swapped_sulfone_oxygens(self) -> None:
        ref = verifier.reference_geometry(REPO_ROOT, "7D2V")
        rec = verifier.proxy_receptor_coordinates(DOSSIER / "proxy_docking/receptors/7D2V_proxy.pdbqt")
        report = load(REPO_ROOT / verifier.NATIVE_CONTACT_REPORT["7D2V"])
        pose = {i: coord for i, coord in enumerate(ref["coords"])}
        req0, nat0, _ = verifier.symmetry_contact_recovery(ref, rec, pose, report["required_catalytic_contacts"], report["native_contact_sets"]["blank"])
        o11 = ref["atom_name_to_index"]["O11"]
        o12 = ref["atom_name_to_index"]["O12"]
        self.assertNotEqual(o11, o12)
        swapped = dict(pose)
        swapped[o11], swapped[o12] = pose[o12], pose[o11]
        req1, nat1, _ = verifier.symmetry_contact_recovery(ref, rec, swapped, report["required_catalytic_contacts"], report["native_contact_sets"]["blank"])
        self.assertEqual(req1, req0)
        self.assertEqual(nat1, nat0)
        fixed_native = 0
        for contact in report["native_contact_sets"]["blank"]:
            r = contact["receptor"]
            key = (int(r["resseq"]), r["resname"], r["atom"])
            idx = ref["atom_name_to_index"][contact["ligand_atom"]]
            if key in rec and math.dist(rec[key], swapped[idx]) <= 4.5 + 1e-9:
                fixed_native += 1
        self.assertLess(fixed_native, nat1)

    def test_proxy_geometry_and_moved_retained_atom(self) -> None:
        results = load(DOSSIER / "proxy_docking_results.json")
        disp = results["receptor_origin_and_repairs"]["7D2V"]["repairs"]["retained_heavy_atom_displacements"]
        changed_keys = {(item["resseq"], item["resname"], item["atom"]): item["displacement_angstrom"] for item in disp["moved_atoms"]}
        self.assertGreater(changed_keys.get((12, "GLN", "NE2"), 0.0), 2.0)
        proxy = verifier.proxy_receptor_coordinates(DOSSIER / "proxy_docking/receptors/7D2V_proxy.pdbqt")
        raw_selected = verifier.select_proxy_atoms(REPO_ROOT / verifier.RAW_CIF["7D2V"])
        raw = {(a["resseq"], a["resname"], a["name"]): (a["x"], a["y"], a["z"]) for a in raw_selected["atoms"]}
        self.assertGreater(math.dist(proxy[(12, "GLN", "NE2")], raw[(12, "GLN", "NE2")]), 2.0)
        ref = verifier.reference_geometry(REPO_ROOT, "7D2V")
        report = load(REPO_ROOT / verifier.NATIVE_CONTACT_REPORT["7D2V"])
        pose = verifier.parse_pdbqt_models(DOSSIER / results["native_redocking"]["runs"][0]["pose_path"])[0]
        stored = results["native_redocking"]["runs"][0]["modes"][0]
        calc_proxy = verifier.native_metrics("7D2V", pose, ref, proxy, report, "blank")
        self.assertEqual(stored["native_contacts_recovered"], calc_proxy["native_contacts_recovered"])
        self.assertEqual(stored["required_contacts_recovered"], calc_proxy["required_contacts_recovered"])
        with tempfile.TemporaryDirectory(prefix="wave22-moved-") as temporary:
            target = Path(temporary) / "dossier"
            shutil.copytree(DOSSIER, target)
            verifier._mutate_proxy_receptor_atom(target)
            result = verifier.verify_dossier(REPO_ROOT, target, expected_receipt_sha=None, check_release_pins=False)
            self.assertFalse(result["ok"])
            self.assertFalse(result["checks"]["proxy_docking"])

    def test_notebook_static_contract_pins_and_tamper_rejection(self) -> None:
        errors: list[str] = []
        verifier.verify_notebook(REPO_ROOT, errors)
        self.assertEqual(errors, [])
        nb_path = REPO_ROOT / "notebooks/bace-compound-triage-colab.ipynb"
        readme_path = REPO_ROOT / "notebooks/README.md"
        nb = load(nb_path)
        text = "\n".join("".join(c["source"]) for c in nb["cells"])
        code_text = "\n".join("".join(c["source"]) for c in nb["cells"] if c["cell_type"] == "code")
        receipt_pin = re.search(r'CANONICAL_RECEIPT_SHA256\s*=\s*"([0-9a-f]{64})"', code_text)
        commit_pin = re.search(r'WAVE22_PIPELINE_COMMIT\s*=\s*"([0-9a-f]{40})"', code_text)
        self.assertIsNotNone(receipt_pin)
        self.assertIsNotNone(commit_pin)
        self.assertEqual(receipt_pin.group(1), sha256(RECEIPT_PATH))
        self.assertIn("require_pinned_pipeline_tree", code_text)
        self.assertIn("merge-base", code_text)
        self.assertIn("--is-ancestor", code_text)
        self.assertIn('"diff"', code_text)
        self.assertIn("--quiet", code_text)
        self.assertIn("diagnostic_after_failed_proxy_control", text)
        self.assertIn("laboratory_handoff.md", text)
        def temp_notebook_root(mutate_text):
            temporary = tempfile.TemporaryDirectory(prefix="wave22-notebook-")
            root = Path(temporary.name)
            (root / "notebooks").mkdir()
            (root / "notebooks/bace-compound-triage-colab.ipynb").write_text(mutate_text(json.dumps(nb)), encoding="utf-8")
            shutil.copy2(readme_path, root / "notebooks/README.md")
            target_receipt = root / verifier.OUT_REL / "receipt.json"
            target_receipt.parent.mkdir(parents=True)
            shutil.copy2(RECEIPT_PATH, target_receipt)
            return temporary, root
        for label, mutate, expected_error in [
            ("unpinned_rdkit", lambda t: t.replace("rdkit==2026.9.3", "rdkit"), "rdkit==2026.9.3"),
            ("receipt_pin", lambda t: t.replace(receipt_pin.group(1), "0" * 64, 1), "CANONICAL_RECEIPT_SHA256 does not match"),
            ("local_guard", lambda t: t.replace('git(repo_dir, \\"diff\\", \\"--quiet\\"', 'git(repo_dir, \\"diff\\", \\"--verbose\\"', 1), "git diff"),
        ]:
            temporary, root = temp_notebook_root(mutate)
            try:
                temp_errors: list[str] = []
                verifier.verify_notebook(root, temp_errors)
                self.assertTrue(any(expected_error in err for err in temp_errors), msg=(label, temp_errors))
            finally:
                temporary.cleanup()
        with tempfile.TemporaryDirectory(prefix="wave22-notebook-code-") as temporary:
            root = Path(temporary)
            (root / "notebooks").mkdir()
            nb_no_code = copy.deepcopy(nb)
            nb_no_code["cells"] = [cell for cell in nb_no_code["cells"] if cell["cell_type"] != "code"]
            (root / "notebooks/bace-compound-triage-colab.ipynb").write_text(json.dumps(nb_no_code), encoding="utf-8")
            shutil.copy2(readme_path, root / "notebooks/README.md")
            target_receipt = root / verifier.OUT_REL / "receipt.json"
            target_receipt.parent.mkdir(parents=True)
            shutil.copy2(RECEIPT_PATH, target_receipt)
            temp_errors = []
            verifier.verify_notebook(root, temp_errors)
            self.assertTrue(any("code cells" in err for err in temp_errors))

    def test_historical_preservation_and_tamper_detection(self) -> None:
        policy = load(POLICY_PATH)
        errors: list[str] = []
        verifier.verify_historical(REPO_ROOT, policy, errors)
        self.assertEqual(errors, [])
        with tempfile.TemporaryDirectory(prefix="wave22-history-") as temporary:
            root = Path(temporary)
            for item in policy["historical_preservation"]["historical_receipts"].values():
                target = root / item["path"]
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(REPO_ROOT / item["path"], target)
            first = next(iter(policy["historical_preservation"]["historical_receipts"].values()))
            (root / first["path"]).write_text("{}\n", encoding="utf-8")
            temp_errors: list[str] = []
            verifier.verify_historical(root, policy, temp_errors)
            self.assertTrue(any("historical receipt hash drift" in err for err in temp_errors))

    def test_python_patch_version_not_in_canonical_outputs(self) -> None:
        policy_sha = sha256(POLICY_PATH)
        with mock.patch("platform.python_version", return_value="3.12.3"), mock.patch("platform.python_version_tuple", return_value=("3", "12", "3")):
            env_a = driver.provenance_documents(tempfile.gettempdir(), None, policy_sha)
            runtime_a = driver.observed_runtime_document(None)
        with mock.patch("platform.python_version", return_value="3.12.16"), mock.patch("platform.python_version_tuple", return_value=("3", "12", "16")):
            env_b = driver.provenance_documents(tempfile.gettempdir(), None, policy_sha)
            runtime_b = driver.observed_runtime_document(None)
        self.assertEqual(env_a, env_b)
        self.assertNotIn(b"3.12.3", env_a["provenance/environment.json"])
        self.assertNotIn(b"3.12.16", env_b["provenance/environment.json"])
        self.assertEqual(runtime_a["python_version"], "3.12.3")
        self.assertEqual(runtime_b["python_version"], "3.12.16")
        self.assertFalse(runtime_a["canonical"])

    def test_deterministic_regeneration_across_simulated_python_patch(self) -> None:
        with tempfile.TemporaryDirectory(prefix="wave22-regen-") as temporary:
            root = Path(temporary)
            out = root / "run"
            fake_site = root / "fake_site"
            fake_site.mkdir()
            (fake_site / "sitecustomize.py").write_text(
                "import platform\nplatform.python_version = lambda: '3.12.99'\nplatform.python_version_tuple = lambda: ('3', '12', '99')\n",
                encoding="utf-8",
            )
            env = dict(os.environ, PYTHONPATH=str(fake_site), PYTHONDONTWRITEBYTECODE="1", PYTHONNOUSERSITE="1")
            completed = subprocess.run(
                [sys.executable, "-B", str(ANALYSIS / "run_bace_compound_triage.py"), "--execute", "--out-dir", str(out)],
                cwd=str(REPO_ROOT), env=env, capture_output=True, text=True, check=False,
            )
            self.assertEqual(completed.returncode, 0, msg=completed.stderr)
            observed_path = out.parent / f"{out.name}.observed_runtime.json"
            self.assertTrue(observed_path.is_file())
            self.assertEqual(load(observed_path)["python_version"], "3.12.99")
            canonical_files = {p.relative_to(DOSSIER).as_posix(): sha256(p) for p in DOSSIER.rglob("*") if p.is_file()}
            generated_files = {p.relative_to(out).as_posix(): sha256(p) for p in out.rglob("*") if p.is_file()}
            self.assertEqual(canonical_files, generated_files)
            self.assertNotIn(".observed_runtime.json", " ".join(generated_files))

    def test_relocated_git_archive_verification(self) -> None:
        archive = subprocess.run(["git", "archive", "--format=tar", "HEAD"], cwd=str(REPO_ROOT), stdout=subprocess.PIPE, check=True).stdout
        with tempfile.TemporaryDirectory(prefix="wave22-relocated-") as temporary:
            moved = Path(temporary) / "checkout"
            moved.mkdir()
            with tarfile.open(fileobj=io.BytesIO(archive), mode="r:") as handle:
                handle.extractall(moved, filter="data")
            pin = sha256(RECEIPT_PATH)
            command = [
                sys.executable, "-B", str(moved / "analysis" / "verify_bace_compound_triage.py"),
                "--repo-root", str(moved), "--dossier", str(moved / verifier.OUT_REL),
                "--offline", "--receipt-sha256", pin, "--json",
            ]
            completed = subprocess.run(command, cwd=temporary, capture_output=True, text=True, check=False)
            self.assertEqual(completed.returncode, 0, msg=completed.stderr[-2000:])
            self.assertNotIn(str(REPO_ROOT), completed.stdout)
            payload = json.loads(completed.stdout)
            self.assertTrue(payload["ok"])
            self.assertTrue(all(payload["checks"].values()))


if __name__ == "__main__":
    unittest.main()
