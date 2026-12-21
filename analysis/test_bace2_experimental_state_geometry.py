"""Focused policy, science, mutation, receipt and relocation tests for Wave20."""
from __future__ import annotations

import copy
import hashlib
import io
import json
import os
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
import run_bace2_experimental_state_geometry as driver
import verify_bace2_experimental_state_geometry as verifier
import verify_wave_receipts as unified

DOSSIER = REPO_ROOT / verifier.OUT_REL
WORKFLOW = REPO_ROOT / ".github/workflows/bace2-experimental-state-geometry.yml"
WAVE20_PATHS = [
    Path("analysis/run_bace2_experimental_state_geometry.py"), Path("analysis/verify_bace2_experimental_state_geometry.py"),
    Path("analysis/test_bace2_experimental_state_geometry.py"), Path("analysis/bace2-experimental-state-geometry-run-2026-12-21"),
    Path(".github/workflows/bace2-experimental-state-geometry.yml"), Path("README.md"), Path("analysis/README.md"),
    Path("analysis/verify_wave_receipts.py"), Path("analysis/test_verify_wave_receipts.py"),
]


def load(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def tree_hashes(root: Path) -> dict[str, str]:
    if root.is_file():
        return {root.name: hashlib.sha256(root.read_bytes()).hexdigest()}
    return {path.relative_to(root).as_posix(): hashlib.sha256(path.read_bytes()).hexdigest() for path in root.rglob("*") if path.is_file()}


def copy_current_tree_archive(destination: Path) -> None:
    archive = subprocess.run(["git", "archive", "--format=tar", "HEAD"], cwd=REPO_ROOT, stdout=subprocess.PIPE, check=True).stdout
    with tarfile.open(fileobj=io.BytesIO(archive), mode="r:") as handle:
        handle.extractall(destination, filter="data")
    for relative in WAVE20_PATHS:
        source, target = REPO_ROOT / relative, destination / relative
        if source.is_dir():
            if target.exists():
                shutil.rmtree(target)
            shutil.copytree(source, target)
        else:
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(source, target)


class GeometryPolicyPredeclarationTests(unittest.TestCase):
    def test_versioned_policy_and_tests_predeclare_every_threshold_and_control(self) -> None:
        policy = load(DOSSIER / "geometry_policy.json")
        self.assertEqual(policy["schema"], "reversible-iris-color-change/bace-wave20-geometry-policy/2")
        self.assertEqual(policy["policy_version"], 2)
        self.assertTrue(policy["predeclared_before_outcome_computation"])
        self.assertEqual(policy["thresholds"], verifier.THRESHOLDS)
        self.assertEqual(policy["expected_raw_controls"], verifier.EXPECTED_CONTROLS)
        self.assertFalse(policy["thresholds"]["thresholds_were_tuned_after_outcomes"])
        for key in ("geometry_pass_thresholds", "cis_trans_classification_thresholds", "chirality_pass_threshold", "planarity_pass_threshold"):
            self.assertIsNone(policy["thresholds"][key])
        self.assertFalse(policy["status_rules"]["independent_validator_provisioned"])
        self.assertEqual(policy["expected_raw_controls"]["candidate_native_contact_pairs"], {"AA": 186, "AB": 186, "BA": 179, "BB": 179})
        self.assertEqual(policy["expected_raw_controls"]["candidate_receptor_positive_water_contact_pairs"], {"AA": 3186, "AB": 3188, "BA": 3188, "BB": 3190})
        self.assertEqual(policy["expected_raw_controls"]["candidate_receptor_water_heavy_atom_contact_pairs_2_2A"], {"AA": 0, "AB": 0, "BA": 0, "BB": 0})
        self.assertEqual(policy["expected_raw_controls"]["candidate_receptor_positive_water_unique_counts"], {"AA": 349, "AB": 349, "BA": 349, "BB": 349})
        self.assertEqual(policy["expected_raw_controls"]["candidate_receptor_water_heavy_atom_unique_counts_2_2A"], {"AA": 0, "AB": 0, "BA": 0, "BB": 0})
        self.assertNotEqual(policy["expected_raw_controls"]["candidate_receptor_positive_water_contact_pairs"]["AA"], policy["expected_raw_controls"]["candidate_receptor_positive_water_unique_counts"]["AA"])
        self.assertEqual(policy["preservation_requirements"]["models_consumed_total"], 10)
        self.assertEqual(policy["preservation_requirements"]["models_remaining"], 20)

    def test_tokenized_cIF_quotes_multiline_separators_and_partial_rows(self) -> None:
        text = """data_demo
loop_
_demo.a
_demo.b
1 'two words'

# separator
2
wrapped
3 \"wrapped
quoted\"
loop_
_demo.a
_demo.b
;multi
line
;
\"quoted value\"
"""
        self.assertEqual(verifier.cif_rows(text, "demo"), [
            {"a": "1", "b": "two words"}, {"a": "2", "b": "wrapped"},
            {"a": "3", "b": "wrapped\nquoted"}, {"a": "multi\nline", "b": "quoted value"},
        ])
        reserved = ("loop_", "_value", "data_", "save_", "stop_")
        quoted = "\n".join(f"'{value}'" for value in reserved)
        multiline = "\n".join(f";{value}\n;" for value in reserved)
        self.assertEqual(verifier.cif_rows(f"loop_\n_demo.a\n{quoted}\n{multiline}\nstop_\n", "demo"),
                         [{"a": value} for value in (*reserved, *reserved)])
        with self.assertRaisesRegex(ValueError, "incomplete trailing mmCIF demo row"):
            verifier.cif_rows("loop_\n_demo.a\n_demo.b\n1\n", "demo")

    def test_canonical_json_is_sorted_strict_and_finite(self) -> None:
        self.assertEqual(verifier.json_bytes({"b": 1, "a": 2}), b'{\n  "a": 2,\n  "b": 1\n}\n')
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "bad.json"
            path.write_text('{"a":1,"a":2}', encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "duplicate JSON key"):
                verifier.load(path)
            path.write_text('{"x":NaN}', encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "nonfinite JSON constant"):
                verifier.load(path)


class Bace2ExperimentalStateGeometryTests(unittest.TestCase):
    def test_00_release_pin_equality_and_canonical_workflow_before_expensive_checks(self) -> None:
        values = verifier.release_pin_consistency(REPO_ROOT)
        self.assertEqual(set(values), {"receipt", "workflow", "analysis_README", "unified_spec", "unified_test"})
        self.assertEqual(len(set(values.values())), 1, values)
        release_pin = values["receipt"]
        workflow = WORKFLOW.read_text(encoding="utf-8")
        canonical = verifier.canonical_workflow(release_pin)
        self.assertEqual(workflow, canonical)
        self.assertEqual(hashlib.sha256(workflow.encode()).hexdigest(), hashlib.sha256(canonical.encode()).hexdigest())
        commands = [
            "python -B analysis/verify_bace2_experimental_state_geometry.py",
            "python -B -m unittest discover -s analysis -p 'test_bace2_experimental_state_geometry.py' -v",
            "python -B analysis/verify_wave_receipts.py --check-explorer --json",
            "python -B -m unittest discover -s analysis -p 'test_verify_wave_receipts.py' -v",
        ]
        for command in commands:
            with self.subTest(noop=command):
                mutated = workflow.replace(command, f"true # {command}", 1)
                self.assertNotEqual(mutated, canonical)
        deleted = workflow.replace("      - run: python -B analysis/verify_wave_receipts.py --check-explorer --json\n", "", 1)
        self.assertNotEqual(deleted, canonical)
        reordered = workflow.replace(commands[2], "__REORDER__").replace(commands[3], commands[2]).replace("__REORDER__", commands[3])
        self.assertNotEqual(reordered, canonical)
        with tempfile.TemporaryDirectory(prefix="wave20-cheap-pin-negative-") as temporary:
            root = Path(temporary)
            for relative in [f"{verifier.OUT_REL}/receipt.json", *(value[0] for value in verifier.PUBLIC_PIN_PATTERNS.values())]:
                target = root / relative
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(REPO_ROOT / relative, target)
            readme = root / "analysis/README.md"
            readme.write_text(readme.read_text(encoding="utf-8").replace(release_pin, "0" * 64), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "Wave20 public receipt pin mismatch"):
                verifier.release_pin_consistency(root)

    def test_exact_30_local_states_full_identities_and_unresolved_geometry_boundaries(self) -> None:
        document = load(DOSSIER / "local_state_geometry.json")
        self.assertEqual(document["local_state_count"], 30)
        self.assertEqual(document["deposited_altloc_residue_count"], 15)
        self.assertEqual(document["uniform_altloc_heavy_atom_counts"], {"A": 117, "B": 117})
        self.assertEqual(document["local_status_distribution"], {"MEASURED_NOT_INDEPENDENTLY_VALIDATED": 30})
        self.assertEqual(document["polymer_C_N_bond_length_measurement_count"], 60)
        self.assertEqual(document["polymer_covalent_or_1_3_excluded_pair_count_2_2A"], 60)
        self.assertEqual(document["nonbonded_direct_heavy_overlap_pair_count_2_2A"], 0)
        self.assertEqual(len(document["records"]), 30)
        ids = [row["state_id"] for row in document["records"]]
        self.assertEqual(ids, sorted(ids))
        self.assertEqual(len(set(ids)), 30)
        self.assertEqual(sum(row["positive_heavy_atom_count"] for row in document["records"]), 234)
        for row in document["records"]:
            self.assertTrue(row["complete_positive_heavy_state"])
            self.assertEqual(row["occupancies"], [0.5])
            self.assertEqual(row["all_atom_geometry_status"], "UNRESOLVED_HYDROGENS_NOT_GENERATED")
            self.assertEqual(row["independent_validation_status"], "UNRESOLVED_VALIDATOR_UNAVAILABLE")
            self.assertFalse(row["eligible_receptor_candidate"])
            self.assertEqual(row["blocker_clearance_contribution"], 0)
            self.assertFalse(row["hydrogens_generated"])
            self.assertFalse(any(row[key] for key in ("coordinate_averaged", "altloc_union", "A_promoted", "occupancy_rewritten")))
            self.assertEqual(len(row["atom_keys"]), row["positive_heavy_atom_count"])
            self.assertEqual(len(row["polymer_C_N_bond_length_measurements"]), 2)
            self.assertEqual(len(row["polymer_covalent_or_1_3_exclusions_2_2A"]), 2)
            self.assertEqual(row["direct_heavy_overlap_measurements_2_2A"], [])
            for peptide in row["polymer_C_N_bond_length_measurements"]:
                self.assertEqual(peptide["bond"], "C-N")
                self.assertEqual(peptide["status"], "MEASURED_NO_NUMERIC_IDEAL_RESTRAINT")
                self.assertGreater(peptide["distance_angstrom"], 0)
                self.assertEqual({atom["atom"] for atom in peptide["atom_keys"]}, {"C", "N"})
            for excluded in row["polymer_covalent_or_1_3_exclusions_2_2A"]:
                self.assertEqual(excluded["scope"], "polymer_covalent_or_1_3_excluded")
                self.assertEqual(excluded["graph_separation"], 1)
                self.assertEqual({atom["atom"] for atom in excluded["atoms"]}, {"C", "N"})
            for atom in row["atoms"]:
                self.assertEqual(set(verifier.atom_key(atom)), set(verifier.ATOM_KEY_FIELDS))
                self.assertEqual(atom["entry"], "7D5B")
                self.assertEqual(atom["model"], "1")
                self.assertGreater(atom["occupancy"], 0)
            self.assertTrue(row["bond_length_measurements"])
            self.assertTrue(row["bond_angle_measurements"])
            self.assertTrue(all(measurement["status"] == "UNRESOLVED_NO_IDEAL_ANGLE_RESTRAINT" for measurement in row["bond_angle_measurements"]))
            self.assertTrue(all(measurement["status"] == "UNRESOLVED_NO_INDEPENDENT_CHIRALITY_VALIDATOR" for measurement in row["chirality_measurements"]))
            self.assertTrue(all(measurement["status"] == "UNRESOLVED_NO_INDEPENDENT_PLANARITY_VALIDATOR" for measurement in row["planarity_measurements"]))
            self.assertNotEqual(row["peptide_omega_measurement"]["status"], "PASS")
        ile = next(row for row in document["records"] if row["state_id"] == "7D5B:1:A:ILE:134:A")
        self.assertTrue(any(row["center"] == "CA" for row in ile["chirality_measurements"]))
        self.assertTrue(any(row["center"] == "CB" for row in ile["chirality_measurements"]))
        glu = next(row for row in document["records"] if row["state_id"] == "7D5B:1:A:GLU:33:A")
        self.assertTrue(any(row["plane_id"] == "center:CD" for row in glu["planarity_measurements"]))
        self.assertIsNotNone(glu["peptide_omega_measurement"]["omega_degrees"])

    def test_exact_native_candidate_water_and_BACE1_controls(self) -> None:
        native = load(DOSSIER / "native_control_comparison.json")
        target = native["target_7D5B"]
        self.assertEqual(target["uniform_altloc_heavy_atom_counts"], {"A": 117, "B": 117})
        controls = target["exact_contact_controls"]
        self.assertEqual([controls["ILE:134"][state]["contact_pair_count"] for state in ("A", "B")], [8, 1])
        self.assertEqual([controls["ILE:134"][state]["minimum_control_distance_angstrom_4dp"] for state in ("A", "B")], [3.6606, 3.7172])
        self.assertEqual([controls["THR:245"][state]["contact_pair_count"] for state in ("A", "B")], [14, 14])
        self.assertEqual([controls["THR:245"][state]["minimum_control_distance_angstrom_4dp"] for state in ("A", "B")], [3.3141, 3.4723])
        self.assertEqual(controls["THR:245"]["A"]["control_atom"], "CG2")
        self.assertEqual(controls["THR:245"]["B"]["control_atom"], "OG1")
        self.assertEqual(target["candidate_native_contact_pairs"], {"AA": 186, "AB": 186, "BA": 179, "BB": 179})
        self.assertEqual(target["candidate_receptor_positive_water_contact_pairs"], {"AA": 3186, "AB": 3188, "BA": 3188, "BB": 3190})
        self.assertEqual(target["candidate_receptor_water_heavy_atom_contact_pairs_2_2A"], {"AA": 0, "AB": 0, "BA": 0, "BB": 0})
        self.assertEqual(target["candidate_receptor_positive_water_unique_counts"], {"AA": 349, "AB": 349, "BA": 349, "BB": 349})
        self.assertEqual(target["candidate_receptor_water_heavy_atom_unique_counts_2_2A"], {"AA": 0, "AB": 0, "BA": 0, "BB": 0})
        bace1 = native["BACE1_7D2V"]
        self.assertEqual((bace1["blank_altloc_residue_count"], bace1["positive_full_water_count"], bace1["displaced_sensitivity_water_count"]), (0, 231, 9))
        self.assertFalse(bace1["preparation_performed"])
        candidates = load(DOSSIER / "candidate_state_assessment.json")
        self.assertEqual([row["candidate_code"] for row in candidates["records"]], ["AA", "AB", "BA", "BB"])
        self.assertEqual(candidates["candidate_state_count"], 4)
        self.assertEqual(candidates["eligible_state_count"], 0)
        self.assertEqual(candidates["new_altloc_candidate_combinations_generated"], 0)
        for row in candidates["records"]:
            self.assertEqual(len(row["native_contact_measurements_4_5A"]), row["native_contact_pair_count_4_5A"])
            self.assertEqual(row["native_contact_pair_count_4_5A"], verifier.EXPECTED_NATIVE_CONTACT_PAIRS[row["candidate_code"]])
            self.assertEqual(row["positive_water_unique_count_4_5A"], 349)
            self.assertEqual(row["water_heavy_atom_unique_count_2_2A"], 0)
            self.assertEqual(len(row["local_state_evidence_ids"]), 2)
            self.assertFalse(row["eligible"])
            self.assertFalse(row["global_physical_conformer_claimed"])
            self.assertTrue(row["no_matching_letter_coherence_inference"])
            self.assertEqual(row["docking_run_count"], 0)
        water = load(DOSSIER / "water_state_assessment.json")
        self.assertEqual({key: water["target_summary"][key] for key in ("positive", "full", "partial", "displaced_full")}, {"positive": 355, "full": 342, "partial": 13, "displaced_full": 12})
        self.assertEqual(water["target_summary"]["partial_ids"], verifier.PARTIAL_WATER_IDS)
        self.assertEqual(water["target_summary"]["displaced_ids"], verifier.DISPLACED_WATER_IDS)
        self.assertEqual(water["helper_chain_D"], {"water_count": 180, "separate": True, "target_native_or_transfer": False})
        self.assertEqual(len(water["candidate_water_audits"]), 4)
        for code, audit in water["candidate_water_audits"].items():
            self.assertEqual(len(audit["waters"]), 355)
            self.assertEqual(audit["positive_water_contact_pair_count_4_5A"], verifier.EXPECTED_WATER_CONTACT_PAIRS[audit["candidate_code"]])
            self.assertEqual(audit["water_heavy_atom_contact_pair_count_2_2A"], verifier.EXPECTED_WATER_HEAVY_CONTACT_PAIRS[audit["candidate_code"]])
            self.assertEqual(audit["positive_water_unique_count_4_5A"], verifier.EXPECTED_UNIQUE_WATER_CONTACTS[audit["candidate_code"]])
            self.assertEqual(audit["water_heavy_atom_unique_count_2_2A"], verifier.EXPECTED_UNIQUE_WATER_HEAVY_CONTACTS[audit["candidate_code"]])
            self.assertEqual(audit["partial_water_ids"], verifier.PARTIAL_WATER_IDS)
            self.assertEqual(audit["displaced_water_ids"], verifier.DISPLACED_WATER_IDS)
            self.assertEqual(sum(len(row["candidate_receptor_contacts_4_5A"]) for row in audit["waters"]), audit["positive_water_contact_pair_count_4_5A"])
            self.assertEqual(sum(len(row["candidate_receptor_clashes_2_2A"]) for row in audit["waters"]), audit["water_heavy_atom_contact_pair_count_2_2A"])
            self.assertNotEqual(audit["positive_water_contact_pair_count_4_5A"], audit["positive_water_unique_count_4_5A"])
        source = load(DOSSIER / "source_provenance.json")
        for pdb in ("7D5B", "7D2V"):
            self.assertEqual(source["structures"][pdb]["sha256"], verifier.RAW_SHA256[pdb])
            self.assertEqual(source["structures"][pdb]["native_reference_sdf_sha256"], verifier.POSE_SHA256[pdb])
            self.assertEqual(source["structures"][pdb]["native_coordinate_sha256"], verifier.NATIVE_COORDINATE_SHA256[pdb])
            self.assertFalse(source["structures"][pdb]["preparation_performed"])

    def test_planning_correction_and_exact_wave13_full_record_comparison(self) -> None:
        correction = load(DOSSIER / "planning_control_correction.json")
        self.assertEqual(correction["old_unsupported_planning_values"], verifier.OLD_UNSUPPORTED_PLANNING_VALUES)
        self.assertEqual(correction["corrected_raw_derived_values"]["candidate_native_contact_pairs"], verifier.EXPECTED_NATIVE_CONTACT_PAIRS)
        self.assertEqual(correction["corrected_raw_derived_values"]["candidate_receptor_positive_water_contact_pairs"], verifier.EXPECTED_WATER_CONTACT_PAIRS)
        self.assertEqual(correction["corrected_raw_derived_values"]["candidate_receptor_water_heavy_atom_contact_pairs_2_2A"], verifier.EXPECTED_WATER_HEAVY_CONTACT_PAIRS)
        self.assertTrue(correction["raw_mmCIF_and_wave13_exact_candidate_artifacts_agree"])
        self.assertTrue(correction["all_four_full_records_compared_exactly"])
        self.assertFalse(correction["thresholds_changed"])
        self.assertFalse(correction["gates_weakened"])
        self.assertFalse(correction["wave13_artifacts_modified"])
        comparisons = correction["evidence"]["candidate_comparisons"]
        self.assertEqual([row["candidate_code"] for row in comparisons], ["AA", "AB", "BA", "BB"])
        for row in comparisons:
            self.assertTrue(row["full_record_exact"])
            historical = DOSSIER.parent / "bace-receptor-state-policy-run-2026-12-16" / "candidate-states" / f"7D5B__ILE134-{row['candidate_code'][0]}__THR245-{row['candidate_code'][1]}.json"
            self.assertEqual(row["sha256"], hashlib.sha256(historical.read_bytes()).hexdigest())
        report = (DOSSIER / "BACE2_EXPERIMENTAL_STATE_GEOMETRY.md").read_text(encoding="utf-8")
        self.assertIn("Planning-control correction", report)
        self.assertIn("218/230/159/187", report)
        self.assertIn("186 / AB 186 / BA 179 / BB 179", report)
        self.assertIn("3186/3188/3188/3190", report)
        self.assertIn("Pair counts are never interchanged with unique-water counts", report)
        required_negative_cases = {
            "pair_count_vs_unique_water_count_substitution", "old_planning_native_value_substitution",
            "old_planning_water_pair_value_substitution", "old_planning_water_heavy_value_substitution",
            "planning_correction_record_contradiction", "polymer_1_3_overlap_excluded",
            "interresidue_nonbonded_overlap_injection", "CI_comment_noop_substitution", "CI_command_deletion",
            "CI_command_reordering", "public_pin_cross_file_drift", "pair_readiness_receipt_edit",
            "listed_history_file_addition", "listed_history_file_deletion", "listed_history_content_edit",
        }
        self.assertTrue(required_negative_cases <= set(verifier.MUTATION_CASES))

    def test_historical_base_commit_tree_pin_coverage(self) -> None:
        self.assertEqual(verifier.BASE_COMMIT, "0ac1467eef599c3c87950d2140e2248f5b0f7d44")
        self.assertEqual(len(verifier.HISTORICAL), 10)
        self.assertEqual(len(verifier.EXPECTED_HISTORICAL_TREES), 10)
        self.assertEqual(verifier.HISTORICAL_PINNED_FILE_COUNT, 373)
        self.assertEqual(verifier.EXPECTED_HISTORICAL_TREES["pair_readiness"], {"file_count": 203, "tree_sha256": "9d7ba9a30a2ad352303cc697260fed1ea346148ab54f8f4b847f8c73c0c9c913"})
        for name, expected in verifier.EXPECTED_HISTORICAL_TREES.items():
            with self.subTest(historical=name):
                self.assertEqual(verifier.validate_historical_run(REPO_ROOT, name), expected)

    def test_blockers_UNKNOWN_no_actions_and_model_uncertainty(self) -> None:
        blockers = load(DOSSIER / "blocker_register.json")
        self.assertEqual(blockers["wave13_blocker_count"], 19)
        self.assertEqual(len(blockers["wave13_blockers"]), 19)
        codes = [row["code"] for row in blockers["wave13_blockers"]]
        self.assertEqual(codes.count("NATIVE_CONTACT_ALTLOC_STATE_UNRESOLVED"), 2)
        self.assertEqual(codes.count("OTHER_ALTLOC_COHERENCE_UNRESOLVED"), 1)
        self.assertTrue(blockers["all_three_wave18_outcomes_UNKNOWN"])
        self.assertEqual({row["classification"] for row in blockers["wave18_gap_outcomes"].values()}, {"UNKNOWN"})
        self.assertEqual((blockers["candidate_state_count"], blockers["eligible_state_count"], blockers["planned_wave12_docking_runs"], blockers["actual_docking_runs"]), (4, 0, 80, 0))
        self.assertFalse(blockers["local_evidence_clears_blockers"])
        self.assertFalse(blockers["donor_clearance_or_transfer_established"])
        for relative in ("run_manifest.json", "receipt.json"):
            document = load(DOSSIER / relative)
            self.assertEqual(document["model_accounting"], {"consumed_total": 10, "global_model_cap": 30, "remaining_global_cap": 20, "new_wave20_models": 0})
            self.assertEqual((document["candidate_state_count"], document["eligible_state_count"], document["actual_docking_run_count"], document["candidate_promotion_count"]), (4, 0, 0, 0))
            self.assertEqual(document["planned_wave12_docking_run_count"], 80)
            self.assertFalse(document["acceptance"]["passed"])
        no_actions = load(DOSSIER / "raw_outputs/no_actions.json")
        for key in ("new_wave20_models", "wave20_refinement_count", "wave20_transfer_count", "wave20_conversion_count", "actual_docking_run_count", "candidate_promotion_count"):
            self.assertEqual(no_actions[key], 0)
        self.assertEqual((no_actions["models_consumed_total"], no_actions["global_model_cap"], no_actions["models_remaining"]), (10, 30, 20))
        policy = load(DOSSIER / "model_uncertainty_policy.json")
        self.assertIsNone(policy["MolProbity_score"])
        self.assertIsNone(policy["quality_rank"])
        self.assertFalse(policy["whole_receptor_geometry_validated"])
        self.assertFalse(policy["all_atom_clash_validated"])
        self.assertFalse(policy["affinity_or_selectivity_inferred"])
        self.assertFalse(policy["clinical_or_PMEL_or_pigment_claimed"])
        self.assertFalse(policy["PK_or_safety_or_reversibility_or_dosing_or_human_use_claimed"])

    def test_standalone_offline_verifier_external_pin_and_ordered_mutations(self) -> None:
        expected = hashlib.sha256((DOSSIER / "receipt.json").read_bytes()).hexdigest()
        result = verifier.verify_dossier(expected_receipt_sha256=expected)
        self.assertTrue(result["ok"])
        self.assertEqual((result["local_states"], result["candidate_states"], result["eligible_states"], result["canonical_files_verified"]), (30, 4, 0, 15))
        self.assertTrue(result["all_four_wave13_full_candidate_records_exact"])
        self.assertTrue(result["planning_control_correction_documented"])
        self.assertEqual(result["polymer_C_N_bond_length_measurements"], 60)
        self.assertEqual(result["polymer_covalent_or_1_3_excluded_pairs_2_2A"], 60)
        self.assertEqual(result["nonbonded_direct_heavy_overlap_pairs_2_2A"], 0)
        self.assertEqual((result["historical_tree_pinned_runs"], result["historical_tree_pinned_files"]), (10, 373))
        self.assertEqual(result["local_status_distribution"], {"MEASURED_NOT_INDEPENDENTLY_VALIDATED": 30})
        self.assertEqual(result["mutation_cases_documented"], len(verifier.MUTATION_CASES))
        self.assertEqual(result["mutation_cases_executed"], 0)
        with self.assertRaisesRegex(ValueError, "receipt SHA-256 mismatch"):
            verifier.verify_dossier(expected_receipt_sha256="0" * 64)
        command = [sys.executable, "-B", str(ANALYSIS / "verify_bace2_experimental_state_geometry.py"), "--offline", "--receipt-sha256", expected, "--json"]
        completed = subprocess.run(command, capture_output=True, text=True, check=False)
        self.assertEqual(completed.returncode, 0, completed.stderr)
        self.assertEqual(completed.stderr, "")
        self.assertEqual(json.loads(completed.stdout)["local_states"], 30)
        missing = subprocess.run([sys.executable, "-B", str(ANALYSIS / "verify_bace2_experimental_state_geometry.py"), "--offline", "--json"], capture_output=True, text=True, check=False)
        self.assertNotEqual(missing.returncode, 0)
        mutations = verifier.run_mutation_tests(REPO_ROOT, DOSSIER)
        self.assertEqual(mutations, load(DOSSIER / "verification/mutation_results.json"))
        self.assertEqual(mutations["case_count"], mutations["passed_count"], len(verifier.MUTATION_CASES))
        self.assertEqual([row["case"] for row in mutations["cases"]], list(verifier.MUTATION_CASES))
        self.assertTrue(all(row["detected"] and row["passed"] and row["evidence"] for row in mutations["cases"]))

    def test_stored_mutation_order_schema_is_strict_without_harness(self) -> None:
        valid = load(DOSSIER / "verification/mutation_results.json")
        for name, change in {
            "duplicate": lambda value: value["cases"].insert(1, copy.deepcopy(value["cases"][0])),
            "reordered": lambda value: value["cases"].__setitem__(slice(0, 2), reversed(value["cases"][:2])),
            "truncated": lambda value: value["cases"].pop(),
        }.items():
            with self.subTest(name=name):
                changed = copy.deepcopy(valid); change(changed)
                with self.assertRaisesRegex(ValueError, "mutation case names/order drift"):
                    verifier.validate_mutation_document(changed)

    def test_deterministic_clean_regeneration_and_historical_immutability(self) -> None:
        protected = [REPO_ROOT / relative for relative, _ in verifier.HISTORICAL.values()] + [REPO_ROOT / verifier.RAW_REL, REPO_ROOT / verifier.POSE_REL]
        before = {str(path): tree_hashes(path) for path in protected}
        with tempfile.TemporaryDirectory(prefix="wave20-clean-") as temporary:
            out = Path(temporary) / "dossier"
            env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONNOUSERSITE="1", PYTHONPATH="")
            for mode in ("--execute", "--finalize"):
                completed = subprocess.run([sys.executable, "-B", "-S", str(ANALYSIS / "run_bace2_experimental_state_geometry.py"), mode, "--out", str(out)], cwd=temporary, env=env, capture_output=True, text=True, check=False)
                self.assertEqual(completed.returncode, 0, completed.stderr)
            self.assertEqual(tree_hashes(out), tree_hashes(DOSSIER))
        self.assertEqual(before, {str(path): tree_hashes(path) for path in protected})

    def test_exact_relocated_archive_verification(self) -> None:
        expected = hashlib.sha256((DOSSIER / "receipt.json").read_bytes()).hexdigest()
        with tempfile.TemporaryDirectory(prefix="wave20-relocated-") as temporary:
            moved = Path(temporary) / "checkout"; moved.mkdir(); copy_current_tree_archive(moved)
            moved_dossier = moved / verifier.OUT_REL
            command = [sys.executable, "-B", str(moved / "analysis/verify_bace2_experimental_state_geometry.py"), "--repo-root", str(moved), "--dossier", str(moved_dossier), "--offline", "--receipt-sha256", expected, "--json"]
            before = tree_hashes(moved)
            completed = subprocess.run(command, cwd=temporary, env=dict(os.environ, PYTHONPATH="", PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1"), capture_output=True, text=True, check=False)
            self.assertEqual(completed.returncode, 0, completed.stderr)
            self.assertEqual(completed.stderr, "")
            self.assertNotIn(str(REPO_ROOT), completed.stdout)
            result = json.loads(completed.stdout)
            self.assertEqual((result["repo_root"], result["dossier_root"]), (str(moved), str(moved_dossier)))
            self.assertEqual((result["local_states"], result["candidate_states"]), (30, 4))
            for relative in WAVE20_PATHS:
                self.assertEqual(tree_hashes(REPO_ROOT / relative), tree_hashes(moved / relative), relative.as_posix())
            self.assertEqual(before, tree_hashes(moved))

    def test_ci_readmes_and_additive_unified_receipt_lane(self) -> None:
        expected = hashlib.sha256((DOSSIER / "receipt.json").read_bytes()).hexdigest()
        text = WORKFLOW.read_text(encoding="utf-8")
        self.assertEqual(text, verifier.canonical_workflow(expected))
        self.assertEqual(hashlib.sha256(text.encode()).hexdigest(), hashlib.sha256(verifier.canonical_workflow(expected).encode()).hexdigest())
        self.assertEqual(verifier.release_pin_consistency(REPO_ROOT)["receipt"], expected)
        result = unified.verify_all_wave_receipts(check_explorer=True)
        self.assertTrue(result["ok"], msg=result["errors"])
        self.assertEqual((result["runs_verified"], result["outputs_verified"], result["tracked_input_pins_verified"]), (14, 85, 21))
        lane = result["additive_wave20_experimental_state_geometry"]
        self.assertTrue(lane["ok"], msg=lane["errors"])
        self.assertEqual(len(lane["dossiers"]), 1)
        self.assertTrue(lane["dossiers"][0]["verifier_ok"])
        bad_specs = copy.deepcopy(unified.ADDITIVE_WAVE20_EXPERIMENTAL_STATE_GEOMETRY_SPECS)
        bad_specs[0]["receipt_sha256"] = "0" * 64
        with mock.patch.object(unified, "ADDITIVE_WAVE20_EXPERIMENTAL_STATE_GEOMETRY_SPECS", tuple(bad_specs)):
            bad = unified.verify_additive_wave20_experimental_state_geometry(ANALYSIS, REPO_ROOT)
        self.assertFalse(bad["ok"])
        self.assertFalse(bad["dossiers"][0]["hash_matches"])
        self.assertTrue(any("receipt SHA-256 mismatch" in error for error in bad["errors"]))


if __name__ == "__main__":
    unittest.main()
