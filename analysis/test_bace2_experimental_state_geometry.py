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
    Path("analysis/test_bace2_experimental_state_geometry.py"), Path(verifier.TRUSTED_POLICY_REL),
    Path("analysis/bace2-experimental-state-geometry-run-2026-12-21"),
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


def refresh_relocated_release(root: Path) -> str:
    """Build a current source-consistent temporary release for CLI drift tests."""
    derived = verifier.derive_geometry(root)
    mutations = {
        "schema": verifier.SCHEMAS["verification/mutation_results.json"], "baseline_verification_ok": True,
        "case_count": len(verifier.MUTATION_CASES), "passed_count": len(verifier.MUTATION_CASES), "all_passed": True,
        "cases": [{"case": name, "detected": True, "evidence": "current-source test fixture", "passed": True}
                  for name in verifier.MUTATION_CASES],
        "required_mutation_coverage": list(verifier.MUTATION_CASES), "temporary_mutated_dossiers_retained": False,
        "raw_sources_modified": False, "historical_artifacts_modified": False,
    }
    documents = driver.build_documents(derived, verifier.verification_summary(derived), mutations)
    dossier = root / verifier.OUT_REL
    for relative, data in documents.items():
        target = dossier / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(data)
    receipt = driver.receipt_document(dossier, derived)
    receipt_path = dossier / "receipt.json"
    receipt_path.write_bytes(verifier.json_bytes(receipt))
    release_pin = hashlib.sha256(receipt_path.read_bytes()).hexdigest()
    verifier.synchronize_public_release(root, release_pin)
    return release_pin


class GeometryPolicyPredeclarationTests(unittest.TestCase):
    def test_versioned_trusted_policy_predeclares_every_threshold_and_control(self) -> None:
        source_path = REPO_ROOT / verifier.TRUSTED_POLICY_REL
        policy = load(source_path)
        self.assertEqual(policy["schema"], "reversible-iris-color-change/bace-wave20-geometry-policy/3")
        self.assertEqual(policy["policy_version"], 3)
        self.assertTrue(policy["predeclared_before_outcome_computation"])
        self.assertEqual(policy["next_modeling_scope"], "not_authorized")
        self.assertEqual(policy["thresholds"], verifier.THRESHOLDS)
        self.assertEqual(policy["expected_raw_controls"], verifier.EXPECTED_CONTROLS)
        self.assertFalse(policy["thresholds"]["thresholds_were_tuned_after_outcomes"])
        for key in ("geometry_pass_thresholds", "cis_trans_classification_thresholds", "chirality_pass_threshold", "planarity_pass_threshold"):
            self.assertIsNone(policy["thresholds"][key])
        self.assertFalse(policy["status_rules"]["independent_validator_provisioned"])
        self.assertIn("MEASURED_NOT_INDEPENDENTLY_VALIDATED", policy["status_rules"])
        self.assertNotIn("LOCAL_MEASURED_NOT_INDEPENDENTLY_VALIDATED", policy["status_rules"])
        self.assertEqual(policy["expected_raw_controls"]["candidate_native_contact_pairs"], {"AA": 186, "AB": 186, "BA": 179, "BB": 179})
        self.assertEqual(policy["expected_raw_controls"]["candidate_receptor_positive_water_contact_pairs"], {"AA": 3186, "AB": 3188, "BA": 3188, "BB": 3190})
        self.assertEqual(policy["expected_raw_controls"]["candidate_receptor_water_heavy_atom_contact_pairs_2_2A"], {"AA": 0, "AB": 0, "BA": 0, "BB": 0})
        self.assertEqual(policy["expected_raw_controls"]["candidate_receptor_positive_water_unique_counts"], {"AA": 349, "AB": 349, "BA": 349, "BB": 349})
        self.assertEqual(policy["expected_raw_controls"]["candidate_receptor_water_heavy_atom_unique_counts_2_2A"], {"AA": 0, "AB": 0, "BA": 0, "BB": 0})
        self.assertNotEqual(policy["expected_raw_controls"]["candidate_receptor_positive_water_contact_pairs"]["AA"], policy["expected_raw_controls"]["candidate_receptor_positive_water_unique_counts"]["AA"])
        self.assertEqual(policy["preservation_requirements"]["models_consumed_total"], 10)
        self.assertEqual(policy["preservation_requirements"]["models_remaining"], 20)
        self.assertEqual(source_path.read_bytes(), verifier.json_bytes(policy))
        self.assertEqual(hashlib.sha256(source_path.read_bytes()).hexdigest(), verifier.TRUSTED_POLICY_SHA256)

    def test_policy_rejects_status_predeclaration_unknown_key_and_scope_drift(self) -> None:
        source = load(REPO_ROOT / verifier.TRUSTED_POLICY_REL)
        cases = {}
        status = copy.deepcopy(source)
        status["status_rules"]["LOCAL_MEASURED_NOT_INDEPENDENTLY_VALIDATED"] = status["status_rules"].pop("MEASURED_NOT_INDEPENDENTLY_VALIDATED")
        cases["status"] = (status, "geometry policy status-rule drift")
        predeclaration = copy.deepcopy(source); predeclaration["predeclared_before_outcome_computation"] = False
        cases["predeclaration"] = (predeclaration, "geometry policy predeclaration drift")
        unknown = copy.deepcopy(source); unknown["unexpected_policy_key"] = True
        cases["unknown_key"] = (unknown, "geometry policy top-level/unknown-key drift")
        scope = copy.deepcopy(source); scope["next_modeling_scope"] = "authorized"
        cases["next_modeling_scope"] = (scope, "geometry policy next-modeling-scope drift")
        for name, (policy, error) in cases.items():
            with self.subTest(name=name):
                with self.assertRaisesRegex(ValueError, error):
                    verifier.validate_policy_against_module(policy)

    def test_trusted_policy_sha_pins_all_semantic_fields(self) -> None:
        changed = load(REPO_ROOT / verifier.TRUSTED_POLICY_REL)
        changed["scope"]["target_entry"] = "7D2V"
        changed["preservation_requirements"]["global_model_cap"] = 999
        changed["preservation_requirements"]["actual_docking_runs"] = 80
        changed["preservation_requirements"]["eligible_states"] = 1
        changed["measurement_rules"]["coordinate_frame"] = "generated and aligned coordinates are allowed"
        changed["status_rules"]["whole_receptor_geometry_validation_claimed"] = True
        changed["status_rules"]["candidate"] = "candidate states are eligible"
        with tempfile.TemporaryDirectory(prefix="wave21-policy-sha-") as temporary:
            root = Path(temporary)
            target = root / verifier.TRUSTED_POLICY_REL
            target.parent.mkdir(parents=True)
            target.write_bytes(verifier.json_bytes(changed))
            with self.assertRaisesRegex(ValueError, "trusted geometry policy canonical SHA-256 drift"):
                verifier.policy_document(root)
        with tempfile.TemporaryDirectory(prefix="wave21-policy-production-mutant-") as temporary:
            dossier = Path(temporary) / "dossier"
            verifier.clone_dossier_for_mutation(DOSSIER, dossier, "geometry_policy.json")
            receipt_path = dossier / "receipt.json"
            receipt = load(receipt_path)
            receipt["mutation_case_count"] = len(verifier.MUTATION_CASES)
            receipt["analysis_sources"] = {relative: hashlib.sha256((REPO_ROOT / relative).read_bytes()).hexdigest()
                                           for relative in verifier.SOURCE_SCRIPTS}
            receipt_path.write_bytes(verifier.json_bytes(receipt))
            (dossier / "geometry_policy.json").write_bytes(verifier.json_bytes(changed))
            pin = verifier.rehash_mutant(dossier, "geometry_policy.json")
            with self.assertRaisesRegex(ValueError, "target geometry policy trusted-source drift"):
                verifier.verify_dossier(dossier, REPO_ROOT, expected_receipt_sha256=pin, execute_mutations=False, check_public_integration=False)

    def test_generator_policy_bytes_and_receipt_source_hash_are_trusted(self) -> None:
        source_path = REPO_ROOT / verifier.TRUSTED_POLICY_REL
        trusted = verifier.policy_document(REPO_ROOT)
        derived = {name: {} for name in (
            "geometry_policy.json", "source_provenance.json", "local_state_geometry.json", "candidate_state_assessment.json",
            "native_control_comparison.json", "water_state_assessment.json", "planning_control_correction.json",
            "blocker_register.json", "model_uncertainty_policy.json",
        )}
        derived["geometry_policy.json"] = trusted
        derived["local_state_geometry.json"] = {"local_status_distribution": {}}
        derived["historical_preservation"] = {}
        outputs = driver.build_documents(derived, {}, {})
        self.assertEqual(outputs["geometry_policy.json"], source_path.read_bytes())
        self.assertIn(verifier.TRUSTED_POLICY_REL, driver.SOURCE_SCRIPTS)
        with tempfile.TemporaryDirectory(prefix="wave21-policy-receipt-") as temporary:
            receipt = driver.receipt_document(Path(temporary), {"historical_preservation": {}})
        self.assertEqual(receipt["analysis_sources"][verifier.TRUSTED_POLICY_REL], hashlib.sha256(source_path.read_bytes()).hexdigest())

    def test_custom_out_policy_is_compared_to_trusted_source(self) -> None:
        source = load(REPO_ROOT / verifier.TRUSTED_POLICY_REL)
        with tempfile.TemporaryDirectory(prefix="wave21-custom-out-policy-") as temporary:
            out = Path(temporary) / "custom-dossier"
            out.mkdir()
            target = out / "geometry_policy.json"
            target.write_bytes(verifier.json_bytes(source))
            driver.validate_existing_output(out)
            drifted = copy.deepcopy(source); drifted["policy_version"] = 2
            target.write_bytes(verifier.json_bytes(drifted))
            with self.assertRaisesRegex(ValueError, "target geometry policy trusted-source drift"):
                driver.validate_existing_output(out)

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


class CorrectiveGeometryRegressionTests(unittest.TestCase):
    def test_synthetic_ccd_hydrogen_classification_preserves_raw_alternatives(self) -> None:
        atom_rows = [{"comp_id": "TST", "atom_id": name, "type_symbol": element} for name, element in (
            ("N", "N"), ("CA", "C"), ("C", "C"), ("O", "O"), ("OXT", "O"),
            ("H", "H"), ("H2", "H"), ("H3", "H"),
        )]
        bond_rows = [{"comp_id": "TST", "atom_id_1": left, "atom_id_2": right} for left, right in (
            ("N", "CA"), ("CA", "C"), ("C", "O"), ("C", "OXT"),
            ("N", "H"), ("N", "H2"), ("N", "H3"),
        )]
        heavy = {"N", "CA", "C", "O"}
        inventory = verifier.component_attached_hydrogens("TST", heavy, atom_rows, bond_rows)
        self.assertEqual(inventory, {"N": ["H", "H2", "H3"], "CA": [], "C": [], "O": []})
        self.assertNotIn("OXT", inventory["C"])
        for missing in ("?", "X"):
            with self.subTest(missing_element=missing):
                changed = copy.deepcopy(atom_rows)
                next(row for row in changed if row["atom_id"] == "H3")["type_symbol"] = missing
                with self.assertRaisesRegex(ValueError, "unresolved chemical-component element metadata"):
                    verifier.component_attached_hydrogens("TST", heavy, changed, bond_rows)

    def test_aromatic_connected_component_traverses_full_six_member_ring(self) -> None:
        names = [f"C{index}" for index in range(1, 7)]
        adjacency = {name: {names[(index - 1) % 6], names[(index + 1) % 6]}
                     for index, name in reversed(list(enumerate(names)))}
        self.assertEqual(verifier.connected_components(adjacency), [names])
        current = load(DOSSIER / "local_state_geometry.json")
        self.assertFalse(any(plane["plane_id"].startswith("aromatic:") for record in current["records"]
                             for plane in record["planarity_measurements"]))

    def test_missing_restraints_leave_known_close_pairs_unclassified(self) -> None:
        entries = verifier.load_entries(REPO_ROOT)
        ligand = verifier.native_ligand(entries["7D5B"], REPO_ROOT)
        baseline = verifier.measure_local_state(entries["7D5B"], ligand, 33, "GLU", "A")
        known_close = [row for row in baseline["polymer_covalent_or_1_3_exclusions_2_2A"]
                       if row["graph_separation"] in {1, 2} and row["distance_angstrom"] <= 2.2]
        self.assertTrue(known_close)
        del entries["7D5B"]["restraints"]["GLU"]
        unresolved = verifier.measure_local_state(entries["7D5B"], ligand, 33, "GLU", "A")
        self.assertEqual(unresolved["local_status"], "UNRESOLVED")
        self.assertEqual(unresolved["direct_heavy_overlap_measurements_2_2A"], [])
        self.assertEqual(unresolved["polymer_covalent_or_1_3_exclusions_2_2A"], [])
        for field in ("polymer_covalent_or_1_3_exclusions_2_2A", "direct_heavy_overlap_measurements_2_2A"):
            self.assertEqual(unresolved[f"{field}_status"], "UNRESOLVED_MISSING_RESTRAINTS")
            self.assertIn("cannot classify", unresolved[f"{field}_reason"])
        self.assertTrue(all(row["status"] == "UNRESOLVED_MISSING_RESTRAINTS" and row["reason"]
                            for row in unresolved["polymer_C_N_bond_length_measurements"]))
        self.assertFalse(unresolved["hydrogens_generated"])
        self.assertNotEqual(unresolved["all_atom_geometry_status"], "PASS")
        self.assertNotEqual(unresolved["independent_validation_status"], "PASS")

    def test_generator_receipt_write_and_replace_failures_preserve_previous_receipt(self) -> None:
        for failure in ("write", "replace"):
            with self.subTest(failure=failure), tempfile.TemporaryDirectory(prefix="wave21-receipt-atomic-") as temporary:
                receipt = Path(temporary) / "receipt.json"
                receipt.write_bytes(b"previous receipt\n")
                if failure == "write":
                    original = driver.write_bytes
                    def injected_write(path: Path, data: bytes) -> None:
                        original(path, data)
                        raise OSError("injected receipt write failure")
                    patch = mock.patch.object(driver, "write_bytes", side_effect=injected_write)
                else:
                    patch = mock.patch.object(driver.os, "replace", side_effect=OSError("injected receipt replace failure"))
                with patch:
                    with self.assertRaisesRegex(OSError, "injected receipt"):
                        driver.atomic_write_bytes(receipt, b"replacement receipt\n")
                self.assertEqual(receipt.read_bytes(), b"previous receipt\n")
                self.assertFalse((Path(temporary) / ".receipt.tmp").exists())

    def test_verifier_public_write_and_replace_failures_preserve_previous_file(self) -> None:
        for failure in ("write", "replace"):
            with self.subTest(failure=failure), tempfile.TemporaryDirectory(prefix="wave21-public-atomic-") as temporary:
                public = Path(temporary) / "public.txt"
                public.write_text("previous public pin\n", encoding="utf-8")
                if failure == "write":
                    original = Path.write_text
                    def injected_write(path: Path, text: str, **kwargs) -> None:
                        original(path, text, **kwargs)
                        raise OSError("injected public write failure")
                    patch = mock.patch.object(Path, "write_text", new=injected_write)
                else:
                    patch = mock.patch.object(verifier.os, "replace", side_effect=OSError("injected public replace failure"))
                with patch:
                    with self.assertRaisesRegex(OSError, "injected public"):
                        verifier.atomic_write_text(public, "replacement public pin\n")
                self.assertEqual(public.read_text(encoding="utf-8"), "previous public pin\n")
                self.assertFalse((Path(temporary) / ".public.txt.wave20-release.tmp").exists())

    def test_ci_mutations_execute_production_release_gates(self) -> None:
        with tempfile.TemporaryDirectory(prefix="wave21-external-workflow-mutations-") as temporary:
            dossier = Path(temporary) / "dossier"; dossier.mkdir()
            (dossier / "receipt.json").write_bytes((DOSSIER / "receipt.json").read_bytes() + b"\n")
            release_pin = hashlib.sha256((dossier / "receipt.json").read_bytes()).hexdigest()
            canonical = verifier.canonical_workflow(release_pin)
            comment = canonical.replace("        run: python -B analysis/verify_bace2_experimental_state_geometry.py",
                                        "        run: true # python -B analysis/verify_bace2_experimental_state_geometry.py", 1)
            deleted = canonical.replace("        run: python -B -m unittest discover -s analysis -p 'test_bace2_experimental_state_geometry.py' -v\n", "", 1)
            unified_verify = "        run: python -B analysis/verify_wave_receipts.py --check-explorer --json"
            unified_test = "        run: python -B -m unittest discover -s analysis -p 'test_verify_wave_receipts.py' -v"
            reordered = canonical.replace(unified_verify, "__REORDER__").replace(unified_test, unified_verify).replace("__REORDER__", unified_test)
            for name, mutated in (("comment_noop", comment), ("deleted", deleted), ("reordered", reordered)):
                with self.subTest(name=name):
                    self.assertNotEqual(mutated, canonical)
                    verifier.exercise_workflow_mutation(REPO_ROOT, dossier, mutated, check_public_integration=name == "comment_noop")

    def test_public_action_boundaries_and_generator_help(self) -> None:
        required = ("next_modeling_scope=not_authorized", "all 19 blockers remain unresolved",
                    "four candidates remain ineligible", "0 eligible receptor states",
                    "80 planned / 0 actual docking runs", "0 candidate promotions")
        report = verifier.report_text({"local_state_geometry.json": {"local_status_distribution": {}}})
        for text in (report, (REPO_ROOT / "README.md").read_text(encoding="utf-8"),
                     (REPO_ROOT / "analysis/README.md").read_text(encoding="utf-8")):
            for phrase in required:
                self.assertIn(phrase, text)
        analysis = (REPO_ROOT / "analysis/README.md").read_text(encoding="utf-8")
        self.assertLess(analysis.index("--execute --out /tmp/bace2-wave20-external"), analysis.index("--finalize --out /tmp/bace2-wave20-external"))
        self.assertIn("--skip-additive-wave15` remains a documented compatibility alias", analysis)
        completed = subprocess.run([sys.executable, "-B", str(ANALYSIS / "run_bace2_experimental_state_geometry.py"), "--help"],
                                   capture_output=True, text=True, check=False)
        self.assertEqual(completed.returncode, 0, completed.stderr)
        self.assertIn("External reproduction: --execute --out PATH, then --finalize --out PATH", completed.stdout)
        self.assertIn("Default finalization writes the canonical receipt", completed.stdout)
        self.assertIn("custom PATH writes only that dossier and never updates public pins", completed.stdout)

    def test_root_readme_pin_and_stable_mutation_prose(self) -> None:
        self.assertIn("root_README", verifier.PUBLIC_PIN_PATTERNS)
        analysis = (REPO_ROOT / "analysis/README.md").read_text(encoding="utf-8")
        self.assertNotIn("62 ordered mutations", analysis)
        self.assertIn("current report and receipt for the executable mutation count", analysis)
        verifier.exercise_root_readme_pin_drift(REPO_ROOT, DOSSIER)

    def test_occupancy_999999_is_not_promoted_to_full(self) -> None:
        entries = verifier.load_entries(REPO_ROOT)
        water = next(atom for atom in entries["7D5B"]["atoms"] if atom["auth_chain"] == "A" and atom["auth_resname"] == "HOH")
        water["occupancy"] = 0.999999
        audit = verifier.candidate_water_audit({"atoms": [water]}, [], [])
        row = audit["waters"][0]
        self.assertEqual(row["occupancy"], 0.999999)
        self.assertEqual(row["occupancy_class"], "partial")
        self.assertEqual((audit["full_count"], audit["partial_count"], audit["displaced_full_count"]), (0, 1, 0))

    def test_no_action_boundaries_preserve_every_honest_value(self) -> None:
        self.assertEqual(verifier.no_action_fields(), {
            "status": verifier.STATUS, "network_access": False, "downloads_invoked": False,
            "credentials_or_research_desk_used": False, "package_installation_invoked": False,
            "models_or_model_slots_invoked": False, "coordinate_generation_invoked": False,
            "coordinate_transfer_invoked": False, "coordinate_alignment_invoked": False,
            "refinement_invoked": False, "receptor_conversion_invoked": False,
            "conformer_generation_invoked": False, "docking_engine_invoked": False,
            "generated_model_count": 0, "new_wave20_models": 0, "wave20_refinement_count": 0,
            "wave20_transfer_count": 0, "wave20_conversion_count": 0, "actual_docking_run_count": 0,
            "candidate_promotion_count": 0, "models_consumed_total": 10, "global_model_cap": 30,
            "models_remaining": 20, "candidate_state_count": 4, "eligible_state_count": 0,
            "planned_wave12_docking_run_count": 80, "new_altloc_candidate_combination_count": 0,
            "donor_to_target_atom_transfer_count": 0, "native_7D5B_geometry_established": False,
            "donor_or_water_transferability_established": False, "next_modeling_scope": "not_authorized",
            "other_repositories_modified": False, "historical_artifacts_modified": False,
        })
        self.assertTrue({
            "stored_local_geometry_tamper", "stored_independent_verification_tamper",
            "geometry_policy_status_drift", "geometry_policy_predeclaration_drift", "trusted_policy_semantic_drift",
            "root_readme_receipt_pin_drift", "source_provenance_tamper",
            "native_control_comparison_tamper", "model_uncertainty_policy_tamper", "no_action_boundary_contradictions",
            "generator_source_drift", "verifier_source_drift", "focused_test_source_drift",
        } <= set(verifier.MUTATION_CASES))

    def test_analysis_source_drift_gate_precedes_derivation(self) -> None:
        with tempfile.TemporaryDirectory(prefix="wave21-source-gate-fixture-") as temporary:
            dossier = Path(temporary) / "dossier"
            verifier.clone_dossier_for_mutation(DOSSIER, dossier)
            receipt_path = dossier / "receipt.json"
            receipt = load(receipt_path)
            receipt["mutation_case_count"] = len(verifier.MUTATION_CASES)
            receipt["analysis_sources"] = {relative: hashlib.sha256((REPO_ROOT / relative).read_bytes()).hexdigest()
                                           for relative in verifier.SOURCE_SCRIPTS}
            receipt_path.write_bytes(verifier.json_bytes(receipt))
            for relative in ("analysis/run_bace2_experimental_state_geometry.py",
                             "analysis/verify_bace2_experimental_state_geometry.py",
                             "analysis/test_bace2_experimental_state_geometry.py"):
                with self.subTest(relative=relative), mock.patch.object(verifier, "derive_geometry", side_effect=AssertionError("derivation reached")):
                    verifier.exercise_analysis_source_drift(REPO_ROOT, dossier, relative)

    def test_generator_protected_paths_and_rerun_rollback(self) -> None:
        for out in (REPO_ROOT, REPO_ROOT / verifier.RAW_REL, REPO_ROOT / verifier.HISTORICAL["wave13"][0]):
            with self.subTest(protected=out):
                with self.assertRaises(ValueError):
                    driver.validate_output_path(out)
        with tempfile.TemporaryDirectory(prefix="wave21-generator-rerun-") as temporary:
            parent = Path(temporary)
            self.assertEqual(driver.validate_output_path(parent / "valid-out"), (parent / "valid-out").resolve())
            for failure in ("backup", "stage"):
                with self.subTest(failure=failure):
                    out = parent / f"dossier-{failure}"
                    out.mkdir()
                    previous = b'{"previous": true}\n'
                    (out / "run_manifest.json").write_bytes(previous)
                    before = tree_hashes(out)
                    real_replace = driver.os.replace
                    def injected_replace(source, destination):
                        src, dst = Path(source), Path(destination)
                        stage_failure = failure == "stage" and dst == out and f".{out.name}.stage-" in src.name
                        backup_failure = failure == "backup" and dst != out and f".{out.name}.backup-" in dst.name
                        if stage_failure or backup_failure:
                            raise OSError(f"injected {failure} failure")
                        return real_replace(source, destination)
                    with mock.patch.object(driver, "GENERATED_FILES", {"run_manifest.json"}), \
                         mock.patch.object(driver, "validate_existing_output"), \
                         mock.patch.object(driver.independent, "derive_geometry", return_value={"historical_preservation": {}}), \
                         mock.patch.object(driver.independent, "verification_summary", return_value={}), \
                         mock.patch.object(driver, "bootstrap_mutations", return_value={}), \
                         mock.patch.object(driver, "build_documents", return_value={"run_manifest.json": b"{}\n"}), \
                         mock.patch.object(driver, "manifest_document", return_value={}), \
                         mock.patch.object(driver.os, "replace", side_effect=injected_replace):
                        with self.assertRaisesRegex(OSError, f"injected {failure} failure"):
                            driver.scientific_run(out)
                    self.assertEqual(tree_hashes(out), before)
                    self.assertFalse(any(path.name.startswith(f".{out.name}.stage-") or path.name.startswith(f".{out.name}.backup-")
                                         for path in parent.iterdir()))

    def test_canonical_finalize_rolls_back_complete_release(self) -> None:
        for failure in ("write", "replace"):
            with self.subTest(failure=failure), tempfile.TemporaryDirectory(prefix="wave21-release-rollback-") as temporary:
                root = Path(temporary) / "release"
                out = root / verifier.OUT_REL
                out.mkdir(parents=True)
                for relative in [f"{verifier.OUT_REL}/receipt.json", *(value[0] for value in verifier.PUBLIC_PIN_PATTERNS.values())]:
                    target = root / relative
                    target.parent.mkdir(parents=True, exist_ok=True)
                    shutil.copy2(REPO_ROOT / relative, target)
                (out / "run_manifest.json").write_text("{}\n", encoding="utf-8")
                before = tree_hashes(root)
                failure_target = root / verifier.PUBLIC_PIN_PATTERNS["analysis_README"][0]
                if failure == "replace":
                    real_replace = verifier.os.replace
                    def replace_once(source, destination):
                        if Path(destination) == failure_target and not fired_flags[0]:
                            fired_flags[0] = True
                            raise OSError("injected mid-synchronization replace failure")
                        return real_replace(source, destination)
                    fired_flags = [False]
                    patch = mock.patch.object(verifier.os, "replace", side_effect=replace_once)
                else:
                    original_write = Path.write_text
                    temporary_target = failure_target.with_name(f".{failure_target.name}.wave20-release.tmp")
                    def write_once(path: Path, text: str, **kwargs) -> None:
                        original_write(path, text, **kwargs)
                        if path == temporary_target and not fired_flags[0]:
                            fired_flags[0] = True
                            raise OSError("injected mid-synchronization write failure")
                    fired_flags = [False]
                    patch = mock.patch.object(Path, "write_text", new=write_once)
                with mock.patch.object(driver, "REPO_ROOT", root), mock.patch.object(driver, "OUT", out), \
                     mock.patch.object(driver, "GENERATED_FILES", {"run_manifest.json"}), \
                     mock.patch.object(driver, "validate_existing_output"), \
                     mock.patch.object(driver.independent, "derive_geometry", return_value={"historical_preservation": {}}), \
                     mock.patch.object(driver, "manifest_document", return_value={}), \
                     mock.patch.object(driver, "receipt_document", return_value={"schema": "new-release"}), patch:
                    with self.assertRaisesRegex(OSError, "injected mid-synchronization"):
                        driver.finalize(out)
                self.assertEqual(tree_hashes(root), before)
                self.assertFalse(list(root.rglob("*.tmp")))


class Wave20JsonFailureTests(unittest.TestCase):
    def run_json_failure(self, repo_root: Path, dossier: Path, receipt_pin: str) -> dict:
        completed = subprocess.run([
            sys.executable, "-B", str(ANALYSIS / "verify_bace2_experimental_state_geometry.py"),
            "--repo-root", str(repo_root), "--dossier", str(dossier), "--offline",
            "--receipt-sha256", receipt_pin, "--json",
        ], capture_output=True, text=True, check=False)
        self.assertNotEqual(completed.returncode, 0)
        self.assertEqual(completed.stderr, "")
        self.assertNotIn("Traceback", completed.stdout)
        self.assertLessEqual(len(completed.stdout.encode("utf-8")), 16 * 1024)
        payload = json.loads(completed.stdout)
        self.assertIs(payload["ok"], False)
        self.assertEqual(set(payload), {"ok", "error"})
        self.assertEqual(set(payload["error"]), {"type", "message"})
        return payload

    def test_malformed_receipt_wrong_pin_and_missing_file_emit_json(self) -> None:
        with tempfile.TemporaryDirectory(prefix="wave21-json-failures-") as temporary:
            root = Path(temporary)
            malformed = root / "malformed"; malformed.mkdir()
            receipt = malformed / "receipt.json"
            receipt.write_text('{"receipt":', encoding="utf-8")
            pin = hashlib.sha256(receipt.read_bytes()).hexdigest()
            payload = self.run_json_failure(REPO_ROOT, malformed, pin)
            self.assertEqual(payload["error"]["type"], "JSONDecodeError")

            wrong_pin = self.run_json_failure(REPO_ROOT, DOSSIER, "0" * 64)
            self.assertEqual(wrong_pin["error"]["type"], "ValueError")
            self.assertIn("receipt SHA-256 mismatch", wrong_pin["error"]["message"])

            missing = root / "missing"; missing.mkdir()
            missing_payload = self.run_json_failure(REPO_ROOT, missing, "0" * 64)
            self.assertEqual(missing_payload["error"]["type"], "FileNotFoundError")

    def test_filesystem_failures_deep_nesting_and_non_json_traceback(self) -> None:
        with tempfile.TemporaryDirectory(prefix="wave21-json-os-and-recursion-") as temporary:
            root = Path(temporary)
            not_directory = root / "not-a-directory"
            not_directory.write_text("file", encoding="utf-8")
            payload = self.run_json_failure(REPO_ROOT, not_directory, "0" * 64)
            self.assertEqual(payload["error"]["type"], "NotADirectoryError")

            filesystem = root / "filesystem"; filesystem.mkdir()
            (filesystem / "receipt.json").mkdir()
            payload = self.run_json_failure(REPO_ROOT, filesystem, "0" * 64)
            self.assertEqual(payload["error"]["type"], "IsADirectoryError")

            deep = root / "deep"; deep.mkdir()
            receipt = deep / "receipt.json"
            receipt.write_text("[" * 2000 + "0" + "]" * 2000, encoding="utf-8")
            pin = hashlib.sha256(receipt.read_bytes()).hexdigest()
            payload = self.run_json_failure(REPO_ROOT, deep, pin)
            self.assertIn(payload["error"]["type"], {"RecursionError", "AttributeError"})

        completed = subprocess.run([
            sys.executable, "-B", str(ANALYSIS / "verify_bace2_experimental_state_geometry.py"),
            "--repo-root", str(REPO_ROOT), "--dossier", str(DOSSIER), "--offline", "--receipt-sha256", "0" * 64,
        ], capture_output=True, text=True, check=False)
        self.assertNotEqual(completed.returncode, 0)
        self.assertIn("Traceback", completed.stderr)

    def test_long_keys_and_giant_messages_are_deterministically_bounded(self) -> None:
        long_key = "x" * 10000
        paths = verifier.drift_paths({long_key: 1}, {}, "root")
        self.assertEqual(len(paths), 1)
        self.assertLessEqual(len(paths[0]), 128)
        with self.assertRaises(ValueError) as caught:
            verifier.require_no_drift({long_key: 1}, {}, "root", "drift")
        payload = verifier.json_failure_payload(caught.exception)
        self.assertLessEqual(len(json.dumps(payload, sort_keys=True).encode("utf-8")), 16 * 1024)
        giant = verifier.json_failure_payload(AttributeError("m" * 100000))
        self.assertEqual(giant["error"]["type"], "AttributeError")
        self.assertLessEqual(len(json.dumps(giant, sort_keys=True).encode("utf-8")), 16 * 1024)
        recursion = verifier.json_failure_payload(RecursionError("nested input"))
        self.assertEqual(recursion["error"]["type"], "RecursionError")
        self.assertLessEqual(len(json.dumps(recursion, sort_keys=True).encode("utf-8")), 16 * 1024)

    def test_stored_candidate_tampering_emits_bounded_nested_json_path(self) -> None:
        with tempfile.TemporaryDirectory(prefix="wave21-json-stored-tamper-") as temporary:
            moved = Path(temporary) / "checkout"; moved.mkdir()
            copy_current_tree_archive(moved)
            release_pin = refresh_relocated_release(moved)
            moved_dossier = moved / verifier.OUT_REL
            baseline = verifier.verify_dossier(moved_dossier, moved, release_pin, execute_mutations=False)
            self.assertTrue(baseline["ok"])
            candidate_path = moved_dossier / "candidate_state_assessment.json"
            candidate = load(candidate_path)
            candidate["records"][0]["native_contact_pair_count_4_5A"] += 1
            candidate_path.write_bytes(verifier.json_bytes(candidate))
            release_pin = verifier.rehash_mutant(moved_dossier, "candidate_state_assessment.json")
            verifier.synchronize_public_release(moved, release_pin)
            payload = self.run_json_failure(moved, moved_dossier, release_pin)
            self.assertEqual(payload["error"]["type"], "ValueError")
            self.assertIn("candidate_state_assessment.json.records[0].native_contact_pair_count_4_5A", payload["error"]["message"])
            self.assertLess(len(payload["error"]["message"]), 2000)


class Bace2ExperimentalStateGeometryTests(unittest.TestCase):
    def test_00_release_pin_equality_and_canonical_workflow_before_expensive_checks(self) -> None:
        values = verifier.release_pin_consistency(REPO_ROOT)
        self.assertEqual(set(values), {"receipt", "workflow", "root_README", "analysis_README", "unified_spec", "unified_test"})
        self.assertEqual(len(set(values.values())), 1, values)
        release_pin = values["receipt"]
        workflow = WORKFLOW.read_text(encoding="utf-8")
        canonical = verifier.canonical_workflow(release_pin)
        self.assertEqual(workflow, canonical)
        self.assertEqual(hashlib.sha256(workflow.encode()).hexdigest(), hashlib.sha256(canonical.encode()).hexdigest())
        self.assertIn("permissions:\n  contents: read", workflow)
        self.assertNotIn("ubuntu-latest", workflow)
        self.assertEqual(workflow.count("runs-on: ubuntu-24.04"), 4)
        self.assertEqual(workflow.count("timeout-minutes: 30"), 1)
        self.assertEqual(workflow.count("timeout-minutes: 90"), 2)
        self.assertEqual(workflow.count("timeout-minutes: 15"), 1)
        self.assertEqual(workflow.count("actions/checkout@3d3c42e5aac5ba805825da76410c181273ba90b1"), 1)
        self.assertEqual(workflow.count("actions/setup-python@a26af69be951a213d495a4c3e4e4022e16d87065"), 1)
        self.assertEqual(workflow.count("persist-credentials: false"), 1)
        self.assertEqual(workflow.count("fetch-depth: 0"), 1)
        self.assertEqual(workflow.count("- *checkout"), 3)
        self.assertEqual(workflow.count("run: python -m pip install numpy==2.5.4 rdkit==2026.9.3"), 1)
        self.assertEqual(workflow.count('run: python -B -c "import rdkit; from rdkit import Chem; from rdkit.Chem import inchi; assert inchi.INCHI_AVAILABLE; mol=Chem.MolFromSmiles(\'CC\'); assert Chem.MolToInchi(mol) == \'InChI=1S/C2H6/c1-2/h1-2H3\'; assert Chem.MolToInchiKey(mol) == \'OTMSDBZUPAUEDD-UHFFFAOYSA-N\'; print(rdkit.__version__)"'), 1)
        self.assertEqual(workflow.count("- *install-verification-dependencies"), 2)
        self.assertEqual(workflow.count("- *assert-rdkit"), 2)
        verifier_job = workflow.split("  verify-bace2-experimental-state-geometry:\n", 1)[1].split("  test-bace2-experimental-state-geometry:\n", 1)[0]
        self.assertNotIn("pip install", verifier_job)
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
        deleted = workflow.replace("        run: python -B analysis/verify_wave_receipts.py --check-explorer --json\n", "", 1)
        self.assertNotEqual(deleted, canonical)
        reordered = workflow.replace(commands[2], "__REORDER__").replace(commands[3], commands[2]).replace("__REORDER__", commands[3])
        self.assertNotEqual(reordered, canonical)
        for name in ("analysis_README", "root_README"):
            with self.subTest(pin_file=name), tempfile.TemporaryDirectory(prefix="wave20-cheap-pin-negative-") as temporary:
                root = Path(temporary)
                for relative in [f"{verifier.OUT_REL}/receipt.json", *(value[0] for value in verifier.PUBLIC_PIN_PATTERNS.values())]:
                    target = root / relative
                    target.parent.mkdir(parents=True, exist_ok=True)
                    shutil.copy2(REPO_ROOT / relative, target)
                readme = root / verifier.PUBLIC_PIN_PATTERNS[name][0]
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
        lane = unified.verify_additive_wave20_experimental_state_geometry(ANALYSIS, REPO_ROOT)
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
