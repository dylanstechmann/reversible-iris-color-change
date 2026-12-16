"""Focused adversarial tests for the Wave 14 template-feasibility dossier."""
from __future__ import annotations

import copy
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

ANALYSIS = Path(__file__).resolve().parent
REPO_ROOT = ANALYSIS.parent
if str(ANALYSIS) not in sys.path:
    sys.path.insert(0, str(ANALYSIS))
import run_bace_template_feasibility as driver
import verify_bace_template_feasibility as verifier

DOSSIER = REPO_ROOT / "analysis" / "bace-template-feasibility-run-2026-12-16"
WORKFLOW = REPO_ROOT / ".github" / "workflows" / "bace-template-feasibility.yml"
DUMMY_PIN = "1" * 64


def load(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def write(path: Path, payload) -> None:
    path.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def copy_dossier(parent: Path) -> Path:
    target = parent / "dossier"
    shutil.copytree(DOSSIER, target)
    return target


def rehash(dossier: Path, relative: str) -> None:
    path = dossier / relative
    receipt_path = dossier / "receipt.json"
    receipt = load(receipt_path)
    receipt["outputs"][relative] = {"bytes": path.stat().st_size, "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
    write(receipt_path, receipt)


def mutate_json(dossier: Path, relative: str, mutation) -> None:
    path = dossier / relative
    payload = load(path)
    mutation(payload)
    write(path, payload)
    rehash(dossier, relative)


def tree_hashes(root: Path) -> dict[str, str]:
    return {path.relative_to(root).as_posix(): hashlib.sha256(path.read_bytes()).hexdigest() for path in root.rglob("*") if path.is_file()}


def coverage_row(dossier: Path, target_range: str, pdb: str):
    document = load(dossier / "template_coverage_inventory.json")
    return next(row for region in document["regions"] if region["target_range"] == target_range for row in region["donors"] if row["pdb_id"] == pdb)


def atom_row(dossier: Path, residue: str, pdb: str):
    return next(row for row in load(dossier / "atom_donation_inventory.json")["residues"] if row["target_residue"] == residue and row["pdb_id"] == pdb)


def copy_public_repo(parent: Path) -> Path:
    root = parent / "public-repo"
    for relative in [
        "analysis/run_bace_template_feasibility.py", "analysis/verify_bace_template_feasibility.py", "analysis/test_bace_template_feasibility.py",
        "analysis/bace-template-feasibility-run-2026-12-16/BACE_TEMPLATE_FEASIBILITY.md", ".github/workflows/bace-template-feasibility.yml",
        "README.md", "analysis/README.md",
    ]:
        target = root / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(REPO_ROOT / relative, target)
    return root


class BaceTemplateFeasibilityTests(unittest.TestCase):
    def test_committed_positive_external_pin_and_cli(self) -> None:
        expected = hashlib.sha256((DOSSIER / "receipt.json").read_bytes()).hexdigest()
        self.assertIn(expected, WORKFLOW.read_text(encoding="utf-8"))
        result = verifier.verify_dossier(expected_receipt_sha256=expected)
        self.assertTrue(result["ok"])
        self.assertEqual(result["status"], "TEMPLATE_FEASIBILITY_BLOCKED")
        self.assertEqual([result[key] for key in ["generated_models", "eligible_states", "executable_planned_docking_runs", "actual_docking_runs"]], [0, 0, 0, 0])
        self.assertEqual(result["wave13_blockers_verified"], 19)
        self.assertEqual(result["raw_structures_reparsed"], 11)
        self.assertEqual(result["files_verified"], 16)
        proc = subprocess.run([sys.executable, "-B", str(ANALYSIS / "verify_bace_template_feasibility.py"), "--receipt-sha256", expected, "--json"], capture_output=True, text=True, check=False)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(json.loads(proc.stdout)["raw_structures_reparsed"], 11)
        missing = subprocess.run([sys.executable, "-B", str(ANALYSIS / "verify_bace_template_feasibility.py"), "--json"], capture_output=True, text=True, check=False)
        self.assertNotEqual(missing.returncode, 0)
        with self.assertRaisesRegex(ValueError, "64 lowercase hexadecimal"):
            verifier.verify_dossier(expected_receipt_sha256="bad")
        with self.assertRaisesRegex(ValueError, "receipt SHA-256 mismatch"):
            verifier.verify_dossier(expected_receipt_sha256="0" * 64)

    def test_workflow_has_literal_pin_and_required_branches(self) -> None:
        text = WORKFLOW.read_text(encoding="utf-8")
        expected = hashlib.sha256((DOSSIER / "receipt.json").read_bytes()).hexdigest()
        commands = re.findall(r"(?m)^[ \t]*run:[ \t]*python -B analysis/verify_bace_template_feasibility\.py --receipt-sha256 ([0-9a-f]{64}) --json[ \t]*$", text)
        self.assertEqual(commands, [expected])
        self.assertEqual(text.count("name: Install offline scientific dependencies"), 1)
        self.assertEqual(text.count("python -m pip install --only-binary=:all: numpy scipy matplotlib rdkit pypdf==7.3.1"), 1)
        self.assertEqual(len(re.findall(r"(?m)^[ \t]*run:[ \t]*python -B -m unittest analysis\.test_bace_template_feasibility -v[ \t]*$", text)), 1)
        self.assertEqual(len(re.findall(r"(?m)^[ \t]*run:[ \t]*python -B analysis/verify_bace_receptor_state_policy\.py --receipt-sha256 c6c8476d725a6a58759f976311bcb72aec8d847411cc7889e7eb656ad9cad2fe --json[ \t]*$", text)), 1)
        self.assertEqual(len(re.findall(r"(?m)^[ \t]*run:[ \t]*python -B -m unittest analysis\.test_bace_receptor_state_policy -v[ \t]*$", text)), 1)
        self.assertEqual(len(re.findall(r"(?m)^[ \t]*run:[ \t]*python -B analysis/verify_wave_receipts\.py --check-explorer --json[ \t]*$", text)), 1)
        self.assertEqual(len(re.findall(r"(?m)^[ \t]*run:[ \t]*python -B -m unittest analysis\.test_verify_wave_receipts -v[ \t]*$", text)), 1)
        self.assertIn("branches: [main, wave14-template-feasibility-2026-12-16]", text)
        self.assertNotIn("PENDING", text)

    def test_ci_requires_complete_historical_unified_dependencies(self) -> None:
        release = hashlib.sha256((DOSSIER / "receipt.json").read_bytes()).hexdigest()
        dependency = "python -m pip install --only-binary=:all: numpy scipy matplotlib rdkit pypdf==7.3.1"
        for name, replacement in {
            "missing_rdkit_pypdf": "python -m pip install --only-binary=:all: numpy scipy matplotlib",
            "no_dependencies": "python -B -c 'pass'",
        }.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                public = copy_public_repo(Path(tmp))
                workflow = public / ".github" / "workflows" / "bace-template-feasibility.yml"
                workflow.write_text(workflow.read_text().replace(dependency, replacement), encoding="utf-8")
                with self.assertRaisesRegex(ValueError, "dependency provisioning drift"):
                    verifier.validate_public_documentation(public, expected_receipt_sha256=release)

    def test_exact_7d2v_fragment_coverage_and_zero_complete_loop(self) -> None:
        expected = {"7D2V": [], "7D5A": [], "7F1D": [157], "7B1Q": [157, 158, 159, 160], "6JSN": [157, 158, 168], "6PZ4": [157, 166, 167, 168], "6EQM": [167, 168]}
        for pdb, residues in expected.items():
            with self.subTest(pdb=pdb):
                row = coverage_row(DOSSIER, "A157-168", pdb)
                self.assertEqual(row["deposited_fragment_residues"], residues)
                self.assertEqual(row["atom_complete_fragment_residues"], residues)
                self.assertFalse(row["complete_local_donor_for_full_segment"])
                self.assertFalse(row["native_loop_or_target_segment_claim_allowed"])
        self.assertEqual(coverage_row(DOSSIER, "A157-168", "7B1Q")["deposited_fragment_count"], 4)
        self.assertEqual(coverage_row(DOSSIER, "A157-168", "6JSN")["target_template_residue_map"]["157"]["donor_auth_seq"], 181)
        self.assertEqual(coverage_row(DOSSIER, "A157-168", "6PZ4")["target_template_residue_map"]["166"]["donor_auth_seq"], 227)
        for number in range(161, 166):
            self.assertTrue(all(not coverage_row(DOSSIER, "A157-168", pdb)["per_residue_altloc_completeness"][str(number)] for pdb in expected))

    def test_exact_7d5b_gap_coverage_high_b_and_context(self) -> None:
        for pdb in ["7D5B", "6JSZ", "7D5U", "7F1G"]:
            self.assertEqual(coverage_row(DOSSIER, "A176-182", pdb)["deposited_fragment_count"], 0)
        high = coverage_row(DOSSIER, "A286-287", "7D5U")
        self.assertTrue(high["complete_local_donor_for_full_segment"])
        self.assertEqual(high["atom_complete_fragment_residues"], [286, 287])
        self.assertEqual(high["B_factor_max"], 177.44)
        self.assertEqual(high["atoms_with_B_ge_80"], 15)
        self.assertTrue(high["very_high_B_factor_flag"])
        context = high["ligand_water_flank_context"]
        self.assertEqual(context["ligand"]["ccd_id"], "GX6")
        self.assertEqual(context["ligand"]["segment_contacts_4_5A"], 0)
        self.assertEqual(context["waters"]["contact_water_ids_4_5A"], [])
        self.assertEqual(context["immediate_flanks"]["before"]["resseq"], 285)
        self.assertEqual(context["immediate_flanks"]["after"]["resseq"], 288)
        self.assertFalse(high["template_coordinates_are_target_native"])
        self.assertEqual(coverage_row(DOSSIER, "A323-329", "6JSZ")["deposited_fragment_residues"], [329])
        partial = coverage_row(DOSSIER, "A323-329", "7D5U")
        self.assertEqual(partial["deposited_fragment_residues"], [327, 328, 329])
        self.assertEqual(partial["atom_complete_fragment_residues"], [329])
        self.assertEqual(partial["per_residue_altloc_completeness"]["327"]["blank"]["missing_standard_heavy_atoms"], ["CD1", "CD2", "CG"])
        self.assertEqual(coverage_row(DOSSIER, "A323-329", "7F1G")["deposited_fragment_count"], 0)
        for number in range(323, 327):
            self.assertTrue(all(not coverage_row(DOSSIER, "A323-329", pdb)["per_residue_altloc_completeness"][str(number)] for pdb in driver.BACE2))

    def test_exact_bace1_atom_donors_and_renumbered_mappings(self) -> None:
        for residue in ["A:LYS:9", "A:GLN:73", "A:GLU:310"]:
            donors = {pdb for pdb in driver.BACE1 if atom_row(DOSSIER, residue, pdb)["atom_donation_candidate"]}
            self.assertEqual(donors, {"6EQM", "6PZ4", "7B1Q"})
            for pdb in set(driver.BACE1) - donors:
                self.assertFalse(atom_row(DOSSIER, residue, pdb)["atom_donation_candidate"])
        self.assertEqual(atom_row(DOSSIER, "A:LYS:9", "6PZ4")["donor_auth_seq"], 70)
        self.assertEqual(atom_row(DOSSIER, "A:GLN:73", "6PZ4")["donor_auth_seq"], 134)
        self.assertEqual(atom_row(DOSSIER, "A:GLU:310", "6PZ4")["donor_auth_seq"], 371)
        self.assertEqual(atom_row(DOSSIER, "A:LYS:9", "6JSN")["donor_auth_seq"], 33)
        alternate = atom_row(DOSSIER, "A:LYS:9", "7B1Q")
        self.assertEqual(alternate["complete_altloc_states"], ["A", "B"])
        self.assertTrue(alternate["explicit_altloc_handling_required"])
        self.assertEqual(alternate["altloc_states"]["A"]["occupancies"], [0.5])
        self.assertEqual(alternate["altloc_states"]["B"]["occupancies"], [0.5])
        for residue in ["A:GLN:73", "A:GLU:310"]:
            self.assertEqual(atom_row(DOSSIER, residue, "7B1Q")["complete_altloc_states"], ["blank"])
        self.assertEqual(atom_row(DOSSIER, "A:LYS:9", "7D2V")["altloc_states"]["blank"]["missing_standard_heavy_atoms"], ["CD", "CE", "CG", "NZ"])

    def test_exact_bace2_atom_donor_partitions(self) -> None:
        expected = {"A:ARG:28": set(), "A:TYR:63": set(), "A:LYS:86": set(), "A:GLN:89": set(), "A:GLU:122": set(), "A:LEU:126": {"6JSZ", "7F1G"}, "A:LYS:130": {"6JSZ"}, "A:THR:340": {"6JSZ", "7D5U", "7F1G"}}
        for residue, donors in expected.items():
            with self.subTest(residue=residue):
                self.assertEqual({pdb for pdb in driver.BACE2 if atom_row(DOSSIER, residue, pdb)["atom_donation_candidate"]}, donors)
                for pdb in driver.BACE2:
                    row = atom_row(DOSSIER, residue, pdb)
                    self.assertFalse(row["validated_rotamer_or_native_coordinate_claim"])
                    self.assertFalse(row["donor_to_target_native_relabeling_allowed"])
                    self.assertTrue(row["local_fitting_multiple_states_geometry_clash_contact_water_review_required"])

    def test_full_construct_mapping_hashes_and_explicit_entities(self) -> None:
        document = load(DOSSIER / "target_template_mappings.json")
        self.assertEqual(set(document["structures"]), set(driver.PDBS))
        self.assertEqual(len(document["mappings"]), 11)
        for row in document["mappings"]:
            self.assertFalse(row["author_number_or_short_motif_alone_sufficient"])
            self.assertEqual(len(row["full_label_map_sha256"]), 64)
            self.assertIn("Needleman-Wunsch", row["full_construct_alignment"])
        sixpz4 = next(row for row in document["mappings"] if row["donor_pdb_id"] == "6PZ4")
        self.assertEqual(sixpz4["explicit_residue_mappings"]["loop:157"], {"target_label_seq": 180, "donor_label_seq": 176, "donor_auth_seq": 218, "resname": "ALA"})
        self.assertEqual(sixpz4["explicit_residue_mappings"]["atom:310"]["donor_auth_seq"], 371)
        with tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, "target_template_mappings.json", lambda p: next(row for row in p["mappings"] if row["donor_pdb_id"] == "6PZ4")["explicit_residue_mappings"]["atom:310"].__setitem__("donor_auth_seq", 310))
            with self.assertRaisesRegex(ValueError, "rederived document drift"):
                verifier.verify_dossier(dossier)

    def test_direct_missing_atom_and_zero_occupancy_fail_closed(self) -> None:
        data = driver.source_data("6EQM")
        atoms = driver.residue_atoms(data, 9)
        deleted = [atom for atom in atoms if atom["atom"] != "NZ"]
        self.assertFalse(driver.state_completeness(deleted, "LYS")["blank"]["complete_standard_heavy_atoms"])
        zeroed = [dict(atom, occupancy=0.0) if atom["atom"] == "NZ" else dict(atom) for atom in atoms]
        state = verifier.completeness(zeroed, "LYS")["blank"]
        self.assertFalse(state["complete_standard_heavy_atoms"])
        self.assertEqual(state["missing_standard_heavy_atoms"], ["NZ"])
        self.assertEqual(state["zero_occupancy_atom_names"], ["NZ"])
        data2 = driver.source_data("6JSZ")
        leu = driver.residue_atoms(data2, 126)
        zero_leu = [dict(atom, occupancy=0.0) if atom["atom"] in {"CD1", "CD2"} else dict(atom) for atom in leu]
        self.assertEqual(driver.state_completeness(zero_leu, "LEU")["blank"]["missing_standard_heavy_atoms"], ["CD1", "CD2"])

    def test_partial_atoms_presented_complete_and_altloc_union_rejected(self) -> None:
        mutations = {
            "partial_as_complete": lambda p: next(row for row in p["residues"] if row["target_residue"] == "A:LYS:9" and row["pdb_id"] == "7D2V")["altloc_states"]["blank"].__setitem__("complete_standard_heavy_atoms", True),
            "altloc_union_promotion": lambda p: next(row for row in p["residues"] if row["target_residue"] == "A:LYS:9" and row["pdb_id"] == "7B1Q").__setitem__("complete_altloc_states", ["blank"]),
            "B_state_deleted": lambda p: next(row for row in p["residues"] if row["target_residue"] == "A:LYS:9" and row["pdb_id"] == "7B1Q")["altloc_states"].__setitem__("B", {}),
            "occupancy_promotion": lambda p: next(row for row in p["residues"] if row["target_residue"] == "A:LYS:9" and row["pdb_id"] == "7B1Q")["altloc_states"]["A"].__setitem__("occupancies", [1.0]),
        }
        for name, mutation in mutations.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                mutate_json(dossier, "atom_donation_inventory.json", mutation)
                with self.assertRaisesRegex(ValueError, "rederived document drift"):
                    verifier.verify_dossier(dossier)

    def test_high_b_and_ligand_water_flank_context_omission_rejected(self) -> None:
        mutations = {
            "high_B_cleared": lambda p: next(row for region in p["regions"] for row in region["donors"] if row["target_range"] == "A286-287" and row["pdb_id"] == "7D5U").__setitem__("very_high_B_factor_flag", False),
            "B_max_lowered": lambda p: next(row for region in p["regions"] for row in region["donors"] if row["target_range"] == "A286-287" and row["pdb_id"] == "7D5U").__setitem__("B_factor_max", 40.0),
            "water_context_deleted": lambda p: next(row for region in p["regions"] for row in region["donors"] if row["target_range"] == "A286-287" and row["pdb_id"] == "7D5U")["ligand_water_flank_context"].__setitem__("waters", {}),
            "flank_context_deleted": lambda p: next(row for region in p["regions"] for row in region["donors"] if row["target_range"] == "A286-287" and row["pdb_id"] == "7D5U")["ligand_water_flank_context"].__setitem__("immediate_flanks", {}),
        }
        for name, mutation in mutations.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                mutate_json(dossier, "template_coverage_inventory.json", mutation)
                with self.assertRaisesRegex(ValueError, "rederived document drift"):
                    verifier.verify_dossier(dossier)

    def test_donor_to_native_relabeling_and_fragment_promotion_rejected(self) -> None:
        with self.subTest("donor_native"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, "atom_donation_inventory.json", lambda p: p["residues"][0].__setitem__("donor_to_target_native_relabeling_allowed", True))
            with self.assertRaisesRegex(ValueError, "rederived document drift"):
                verifier.verify_dossier(dossier)
        with self.subTest("fragment_native_loop"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, "template_coverage_inventory.json", lambda p: p["regions"][0]["donors"][2].__setitem__("native_loop_or_target_segment_claim_allowed", True))
            with self.assertRaisesRegex(ValueError, "rederived document drift"):
                verifier.verify_dossier(dossier)

    def test_conditional_model_contract_cap_origins_and_geometry(self) -> None:
        policy = load(DOSSIER / "model_uncertainty_policy.json")
        contract = policy["conditional_future_model_contract"]
        self.assertEqual(contract["maximum_template_lineages"], 2)
        self.assertEqual(contract["modeling_seeds_per_lineage"], 3)
        self.assertEqual(contract["model_counts"], {"7D2V": 6, "7D5B_AA": 6, "7D5B_AB": 6, "7D5B_BA": 6, "7D5B_BB": 6})
        self.assertEqual(sum(contract["model_counts"].values()), contract["absolute_model_cap"])
        self.assertEqual(contract["absolute_model_cap"], 30)
        self.assertFalse(contract["docking_cartesian_expansion_allowed"])
        self.assertTrue(contract["all_failures_retained"] and contract["model_spread_retained"])
        self.assertEqual(policy["generated_models"], [])
        self.assertIsNone(policy["missing_native_distances"])
        self.assertFalse(policy["package_installation_alone_activates_modeling"])
        for check in ["topology", "continuity", "closure", "anchors", "bonds", "angles", "chirality", "cis-trans", "Ramachandran", "rotamer", "Cbeta", "all-atom clashes", "ligand", "water", "observed-displacement"]:
            self.assertIn(check, policy["independent_geometry_validation_required"])

    def test_no_tool_no_model_blocked_behavior(self) -> None:
        tools = load(DOSSIER / "toolchain_inventory.json")
        self.assertFalse(tools["validated_modeling_and_independent_validation_toolchain_provisioned"])
        self.assertFalse(tools["modeling_activation_allowed"])
        self.assertFalse(tools["software_installed_by_wave14"])
        manifest = load(DOSSIER / "run_manifest.json")
        self.assertEqual(manifest["status"], "TEMPLATE_FEASIBILITY_BLOCKED")
        self.assertEqual([manifest[key] for key in ["generated_model_count", "eligible_state_count", "executable_planned_docking_run_count", "actual_docking_run_count"]], [0, 0, 0, 0])
        self.assertEqual(manifest["generated_models"], manifest["planned_docking_runs"], [])
        self.assertFalse(manifest["candidate_promotion_allowed"])
        self.assertFalse(manifest["next_scope_permitted"])

    def test_receipt_wave_date_acceptance_and_every_affirmative_flag(self) -> None:
        receipt = load(DOSSIER / "receipt.json")
        self.assertEqual(receipt["wave"], 14)
        self.assertEqual(receipt["date"], "2026-12-16")
        self.assertIs(receipt["acceptance_passed"], False)
        self.assertEqual(receipt["claim_flags"], verifier.expected_claim_flags())
        mutations = {
            "wave": lambda p: p.__setitem__("wave", 13),
            "date": lambda p: p.__setitem__("date", "2026-12-15"),
            "acceptance": lambda p: p.__setitem__("acceptance_passed", True),
        }
        for flag in receipt["claim_flags"]:
            if flag != "template_feasibility_inventory_defined":
                mutations[f"flag:{flag}"] = lambda p, flag=flag: p["claim_flags"].__setitem__(flag, True)
        for name, mutation in mutations.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                path = dossier / "receipt.json"
                payload = load(path)
                mutation(payload)
                write(path, payload)
                with self.assertRaisesRegex(ValueError, "wave/date|acceptance/complete claim-flag"):
                    verifier.verify_dossier(dossier)

    def test_geometry_validator_absence_and_activation_contradiction_rejected(self) -> None:
        mutations = {
            "validator_removed": lambda p: p.__setitem__("independent_MolProbity_or_PHENIX_class_validator_required", False),
            "geometry_check_removed": lambda p: p["independent_geometry_validation_required"].remove("Ramachandran"),
            "package_activates": lambda p: p.__setitem__("package_installation_alone_activates_modeling", True),
            "observed_atoms_relocated": lambda p: p.__setitem__("observed_atoms_fixed_unless_separately_labeled", False),
        }
        for name, mutation in mutations.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                mutate_json(dossier, "model_uncertainty_policy.json", mutation)
                with self.assertRaisesRegex(ValueError, "rederived document drift"):
                    verifier.verify_dossier(dossier)
        with self.subTest("toolchain_false_ready"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, "toolchain_inventory.json", lambda p: p.__setitem__("validated_modeling_and_independent_validation_toolchain_provisioned", True))
            with self.assertRaisesRegex(ValueError, "rederived document drift"):
                verifier.verify_dossier(dossier)

    def test_state_reference_separation_water_identity_and_substitution(self) -> None:
        states = load(DOSSIER / "state_reference_policy.json")
        self.assertEqual(set(states["state_specific_AA_AB_BA_BB_inventories"]), {"AA", "AB", "BA", "BB"})
        self.assertEqual(len({row["reference_sha256"] for row in states["state_specific_AA_AB_BA_BB_inventories"].values()}), 4)
        self.assertEqual(states["partial_water_ids_excluded_by_identity"], driver.PARTIAL_WATER_IDS)
        self.assertEqual(len(states["other_13_altloc_residues_unresolved"]), 13)
        self.assertFalse(states["partial_water_occupancy_promotion_allowed"])
        self.assertFalse(states["template_waters_target_native"])
        with self.subTest("state_substitution"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, "state_reference_policy.json", lambda p: p["state_specific_AA_AB_BA_BB_inventories"]["AA"].__setitem__("reference_sha256", p["state_specific_AA_AB_BA_BB_inventories"]["AB"]["reference_sha256"]))
            with self.assertRaisesRegex(ValueError, "rederived document drift"):
                verifier.verify_dossier(dossier)
        with self.subTest("partial_water_promotion"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, "state_reference_policy.json", lambda p: p.__setitem__("partial_water_occupancy_promotion_allowed", True))
            with self.assertRaisesRegex(ValueError, "rederived document drift"):
                verifier.verify_dossier(dossier)
        with self.subTest("template_water_native"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, "state_reference_policy.json", lambda p: p.__setitem__("template_waters_target_native", True))
            with self.assertRaisesRegex(ValueError, "rederived document drift"):
                verifier.verify_dossier(dossier)

    def test_coordinated_wave13_aa_to_ab_contact_water_substitution_fails_pinned_verifier(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            wave13 = Path(tmp) / "wave13"
            shutil.copytree(driver.WAVE13, wave13)
            relative = f"candidate-states/{driver.STATE_IDS['AA']}.json"
            aa_path = wave13 / relative
            ab_document = load(wave13 / f"candidate-states/{driver.STATE_IDS['AB']}.json")
            aa_document = load(aa_path)
            aa_document["native_contacts_4_5A"] = ab_document["native_contacts_4_5A"]
            aa_document["water_audit"] = ab_document["water_audit"]
            write(aa_path, aa_document)
            wave13_receipt_path = wave13 / "receipt.json"
            wave13_receipt = load(wave13_receipt_path)
            wave13_receipt["outputs"][relative] = {"bytes": aa_path.stat().st_size, "sha256": hashlib.sha256(aa_path.read_bytes()).hexdigest()}
            write(wave13_receipt_path, wave13_receipt)
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, "state_reference_policy.json", lambda p: p["state_specific_AA_AB_BA_BB_inventories"]["AA"].__setitem__("reference_sha256", hashlib.sha256(aa_path.read_bytes()).hexdigest()))
            with mock.patch.object(driver, "WAVE13", wave13), mock.patch.object(verifier, "WAVE13", wave13):
                with self.assertRaisesRegex(ValueError, "Wave 13 pins drift|pinned Wave 13 semantic verification failed|receipt SHA-256 mismatch"):
                    verifier.verify_dossier(dossier)

    def test_unchanged_redocking_gates_and_gate_drift_rejected(self) -> None:
        expected = {"same_frame_symmetry_aware_exact_mapped_native_heavy_atom_RMSD_max_angstrom": 2.0, "alignment_allowed": False, "reference_substitution_allowed": False, "seed_relaxation_allowed": False, "all_required_native_catalytic_contacts_both_targets": True, "every_seed": [20261215, 20261216, 20261217, 20261218], "affinity_score_is_pose_validation": False}
        self.assertEqual(load(DOSSIER / "state_reference_policy.json")["unchanged_redocking_gates"], expected)
        self.assertEqual(load(DOSSIER / "run_manifest.json")["acceptance"], expected | {"passed": False})
        for name, mutation in {"RMSD_relaxed": lambda p: p.__setitem__("same_frame_symmetry_aware_exact_mapped_native_heavy_atom_RMSD_max_angstrom", 2.1), "seed_relaxed": lambda p: p.__setitem__("every_seed", [20261215]), "alignment_allowed": lambda p: p.__setitem__("alignment_allowed", True), "affinity_validation": lambda p: p.__setitem__("affinity_score_is_pose_validation", True)}.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                mutate_json(dossier, "state_reference_policy.json", lambda p, mutation=mutation: mutation(p["unchanged_redocking_gates"]))
                with self.assertRaisesRegex(ValueError, "rederived document drift"):
                    verifier.verify_dossier(dossier)

    def test_stale_success_and_model_run_manifest_contradictions(self) -> None:
        with self.subTest("stale_success_log"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            relative = "provenance/scientific-driver-execution.log"
            (dossier / relative).write_text('{"status":"success","generated_models":30,"eligible_states":5,"actual_docking_runs":200}\n', encoding="utf-8")
            rehash(dossier, relative)
            with self.assertRaisesRegex(ValueError, "execution semantics drift"):
                verifier.verify_dossier(dossier)
        mutations = {
            "nonzero_models": lambda p: p.__setitem__("generated_model_count", 30),
            "eligible_states": lambda p: p.__setitem__("eligible_state_count", 1),
            "planned_docking": lambda p: p.__setitem__("executable_planned_docking_run_count", 200),
            "actual_docking": lambda p: p.__setitem__("actual_docking_run_count", 1),
            "candidate_promotion": lambda p: p.__setitem__("candidate_promotion_allowed", True),
            "model_list": lambda p: p.__setitem__("generated_models", [{"invented": True}]),
        }
        for name, mutation in mutations.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                mutate_json(dossier, "run_manifest.json", mutation)
                with self.assertRaisesRegex(ValueError, "rederived document drift"):
                    verifier.verify_dossier(dossier)

    def test_all_19_wave13_blockers_and_historical_tree_hashes(self) -> None:
        historical = load(DOSSIER / "historical-preservation.json")
        blockers = load(DOSSIER / "blockers.json")
        self.assertEqual(historical["wave13_independent_blocker_count"], 19)
        self.assertEqual(len(historical["wave13_blockers"]), 19)
        self.assertEqual(historical["wave13_blockers"], load(driver.WAVE13 / "blockers.json")["blockers"])
        self.assertTrue(historical["all_19_blockers_independently_unresolved"])
        for wave, root in [("wave11", driver.SOURCE), ("wave12", driver.WAVE12), ("wave13", driver.WAVE13)]:
            self.assertEqual(historical[wave], driver.tree_record(root))
        with tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, "blockers.json", lambda p: p["wave13_blockers"].pop(0))
            with self.assertRaisesRegex(ValueError, "rederived document drift"):
                verifier.verify_dossier(dossier)

    def test_external_receipt_mismatch_and_output_hash_mutation(self) -> None:
        expected = hashlib.sha256((DOSSIER / "receipt.json").read_bytes()).hexdigest()
        with self.subTest("external_mismatch"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            receipt_path = dossier / "receipt.json"
            receipt_path.write_text(receipt_path.read_text(encoding="utf-8") + "\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "receipt SHA-256 mismatch"):
                verifier.verify_dossier(dossier, expected_receipt_sha256=expected)
        with self.subTest("unhashed_output_mutation"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            path = dossier / "run_manifest.json"
            path.write_text(path.read_text().replace("TEMPLATE_FEASIBILITY_BLOCKED", "success"), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "hash-drift output"):
                verifier.verify_dossier(dossier)

    def test_deletion_truncation_duplication_and_unexpected_file(self) -> None:
        with self.subTest("deleted_inventory"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            (dossier / "atom_donation_inventory.json").unlink()
            with self.assertRaisesRegex(ValueError, "inventory|pins"):
                verifier.verify_dossier(dossier)
        with self.subTest("truncated_inventory"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            path = dossier / "template_coverage_inventory.json"
            path.write_text(path.read_text()[:200], encoding="utf-8")
            rehash(dossier, "template_coverage_inventory.json")
            with self.assertRaises(ValueError):
                verifier.verify_dossier(dossier)
        with self.subTest("duplicate_donor"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, "atom_donation_inventory.json", lambda p: p["residues"].append(copy.deepcopy(p["residues"][0])))
            with self.assertRaisesRegex(ValueError, "rederived document drift"):
                verifier.verify_dossier(dossier)
        with self.subTest("unexpected_file"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            (dossier / "unexpected.txt").write_text("unexpected", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "inventory pins"):
                verifier.verify_dossier(dossier)

    def test_every_json_schema_duplicate_and_nonfinite_guards(self) -> None:
        for relative in sorted(verifier.SCHEMAS):
            with self.subTest(relative=relative, operation="wrong_schema"), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                path = dossier / relative
                payload = load(path)
                payload["schema"] = "wrong/schema"
                write(path, payload)
                if relative != "receipt.json":
                    rehash(dossier, relative)
                with self.assertRaisesRegex(ValueError, "top-level keys/schema drift"):
                    verifier.verify_dossier(dossier)
        with self.subTest("duplicate_key"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            relative = "run_manifest.json"
            path = dossier / relative
            path.write_text(path.read_text().replace("{", '{"generated_model_count":0,', 1), encoding="utf-8")
            rehash(dossier, relative)
            with self.assertRaisesRegex(ValueError, "duplicate JSON key"):
                verifier.verify_dossier(dossier)
        with self.subTest("nonfinite"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            relative = "run_manifest.json"
            path = dossier / relative
            path.write_text(path.read_text().replace('"actual_docking_run_count": 0', '"actual_docking_run_count": NaN', 1), encoding="utf-8")
            rehash(dossier, relative)
            with self.assertRaisesRegex(ValueError, "non-finite JSON"):
                verifier.verify_dossier(dossier)

    def test_exact_command_and_environment_provenance_mutations(self) -> None:
        mutations = {
            "scientific_driver": ("provenance/commands.json", lambda p: p.__setitem__("scientific_driver", "echo modeling completed")),
            "focused_tests": ("provenance/commands.json", lambda p: p.__setitem__("focused_tests", "true")),
            "python_patch_metadata": ("provenance/environment.json", lambda p: p.__setitem__("runtime_contract", "Python 3.11.0 with host packages")),
            "network": ("provenance/environment.json", lambda p: p.__setitem__("network_access", True)),
            "installation": ("provenance/environment.json", lambda p: p.__setitem__("software_installed", True)),
        }
        for name, (relative, mutation) in mutations.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                mutate_json(dossier, relative, mutation)
                with self.assertRaisesRegex(ValueError, "rederived document drift"):
                    verifier.verify_dossier(dossier)

    def test_public_documentation_links_pins_and_overclaims(self) -> None:
        expected = hashlib.sha256((DOSSIER / "receipt.json").read_bytes()).hexdigest()
        with self.subTest("temporary_dossier_explicit_public_root"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            public = copy_public_repo(Path(tmp))
            self.assertTrue(verifier.verify_dossier(dossier, repo_root=public, expected_receipt_sha256=expected)["ok"])
        for name in ["root_link", "analysis_pin", "ci_pin", "root_overclaim", "analysis_overclaim"]:
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                public = copy_public_repo(Path(tmp))
                if name == "root_link":
                    path = public / "README.md"
                    path.write_text(path.read_text().replace("analysis/bace-template-feasibility-run-2026-12-16/BACE_TEMPLATE_FEASIBILITY.md", "analysis/missing.md"), encoding="utf-8")
                elif name == "analysis_pin":
                    path = public / "analysis" / "README.md"
                    path.write_text(path.read_text().replace(expected, "0" * 64), encoding="utf-8")
                elif name == "ci_pin":
                    path = public / ".github" / "workflows" / "bace-template-feasibility.yml"
                    path.write_text(path.read_text().replace(expected, "0" * 64), encoding="utf-8")
                else:
                    path = public / ("README.md" if name == "root_overclaim" else "analysis/README.md")
                    path.write_text(path.read_text() + "\nModeling completed; docking succeeded; affinity validated; clinically ready.\n", encoding="utf-8")
                with self.assertRaisesRegex(ValueError, "public documentation|README|CI |receipt pin|unsupported affirmative"):
                    verifier.verify_dossier(dossier, repo_root=public, expected_receipt_sha256=expected)

    def test_model_generation_and_candidate_promotion_public_claim_guards(self) -> None:
        sentences = [
            "Docking has succeeded; thirty models were generated and a candidate was promoted.",
            "Thirty models were generated and a candidate was promoted.",
            "30 models generated; candidate promoted.",
            "Two models were produced and candidates advanced.",
            "A candidate was promoted.",
            "Models were built and a candidate was selected.",
        ]
        for sentence in sentences:
            with self.subTest(sentence=sentence), self.assertRaisesRegex(ValueError, "unsupported affirmative claim"):
                verifier.assert_no_unsupported_claims(sentence, "review formulation")
        for relative in ["README.md", "analysis/README.md"]:
            with self.subTest(public=relative), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                public = copy_public_repo(Path(tmp))
                path = public / relative
                path.write_text(path.read_text() + "\nDocking has succeeded; thirty models were generated and a candidate was promoted.\n", encoding="utf-8")
                expected = hashlib.sha256((DOSSIER / "receipt.json").read_bytes()).hexdigest()
                with self.assertRaisesRegex(ValueError, "unsupported affirmative claim"):
                    verifier.verify_dossier(dossier, repo_root=public, expected_receipt_sha256=expected)

    def test_ci_rejects_echo_missing_wrong_and_duplicate_verifier_commands(self) -> None:
        release = hashlib.sha256((DOSSIER / "receipt.json").read_bytes()).hexdigest()
        mutations = {
            "echo": lambda line: line.replace("run: ", 'run: echo "', 1) + '"',
            "comment": lambda line: line.replace("run:", "# run:", 1),
            "wrong_pin": lambda line: line.replace(DUMMY_PIN, "0" * 64),
            "missing_pin": lambda line: line.replace(DUMMY_PIN, "<release-receipt-sha256>"),
            "duplicate": lambda line: line + "\n" + line,
        }
        for name, mutate in mutations.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                public = copy_public_repo(Path(tmp))
                workflow = public / ".github" / "workflows" / "bace-template-feasibility.yml"
                analysis_readme = public / "analysis" / "README.md"
                workflow.write_text(workflow.read_text().replace(release, DUMMY_PIN), encoding="utf-8")
                analysis_readme.write_text(analysis_readme.read_text().replace(release, DUMMY_PIN), encoding="utf-8")
                lines = workflow.read_text().splitlines()
                index = next(i for i, line in enumerate(lines) if line.lstrip().startswith("run: python -B analysis/verify_bace_template_feasibility.py"))
                lines[index] = mutate(lines[index])
                workflow.write_text("\n".join(lines) + "\n", encoding="utf-8")
                with self.assertRaisesRegex(ValueError, "CI must contain|receipt pin agreement|external receipt SHA"):
                    verifier.validate_public_documentation(public, expected_receipt_sha256=DUMMY_PIN)

    def test_report_canonical_counts_and_unsupported_claim_mutation(self) -> None:
        derived = verifier.derive_documents()
        report = (DOSSIER / "BACE_TEMPLATE_FEASIBILITY.md").read_text()
        self.assertEqual(report, verifier.expected_report(derived["template_coverage_inventory.json"], derived["historical-preservation.json"]))
        for fragment in ["7D5A 0/12", "7B1Q A157-160", "A161-165 LNQSE", "absolute cap 30", "Generated models: 0", "actual docking runs: 0"]:
            self.assertIn(fragment, report)
        with tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            relative = "BACE_TEMPLATE_FEASIBILITY.md"
            path = dossier / relative
            path.write_text(report + "\nModeling completed; docking succeeded; clinically ready.\n", encoding="utf-8")
            rehash(dossier, relative)
            with self.assertRaisesRegex(ValueError, "report hash drift|canonical report drift|unsupported affirmative"):
                verifier.verify_dossier(dossier)

    def test_deterministic_regeneration_standalone_and_historical_preservation(self) -> None:
        historical_before = {wave: tree_hashes(root) for wave, root in [("wave11", driver.SOURCE), ("wave12", driver.WAVE12), ("wave13", driver.WAVE13)]}
        with tempfile.TemporaryDirectory(prefix="bace-wave14-deterministic-") as tmp:
            out = Path(tmp) / "dossier"
            driver.scientific_run(out)
            driver.finalize(out)
            first = tree_hashes(out)
            driver.scientific_run(out)
            driver.finalize(out)
            self.assertEqual(tree_hashes(out), first)
            expected = hashlib.sha256((out / "receipt.json").read_bytes()).hexdigest()
            self.assertTrue(verifier.verify_dossier(out, expected_receipt_sha256=expected)["ok"])
        self.assertEqual(historical_before, {wave: tree_hashes(root) for wave, root in [("wave11", driver.SOURCE), ("wave12", driver.WAVE12), ("wave13", driver.WAVE13)]})

    def test_clean_no_site_packages_regeneration_matches_committed_dossier(self) -> None:
        with tempfile.TemporaryDirectory(prefix="bace-wave14-clean-") as tmp:
            out = Path(tmp) / "dossier"
            env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
            for mode in ["--execute", "--finalize"]:
                completed = subprocess.run([sys.executable, "-B", "-S", str(ANALYSIS / "run_bace_template_feasibility.py"), mode, "--out", str(out)], capture_output=True, text=True, env=env, check=False)
                self.assertEqual(completed.returncode, 0, completed.stderr)
            self.assertEqual(tree_hashes(out), tree_hashes(DOSSIER))

    def test_mocked_python_patch_version_does_not_change_semantics(self) -> None:
        with tempfile.TemporaryDirectory(prefix="bace-wave14-python-patch-") as tmp:
            out = Path(tmp) / "dossier"
            with mock.patch("platform.python_version", return_value="3.12.99"):
                driver.scientific_run(out)
                driver.finalize(out)
            self.assertEqual(tree_hashes(out), tree_hashes(DOSSIER))
            self.assertNotIn("3.12.99", (out / "provenance" / "environment.json").read_text())
            self.assertNotIn("3.12.16", (out / "provenance" / "environment.json").read_text())

    def test_output_equal_inside_above_inputs_and_repository_ancestor_is_safe(self) -> None:
        historical = [driver.SOURCE, driver.WAVE12, driver.WAVE13]
        before = {str(root): tree_hashes(root) for root in historical}
        outputs = {
            "equal_source": driver.SOURCE,
            "inside_source": driver.SOURCE / "wave14-output",
            "above_source": driver.SOURCE.parent,
            "equal_wave13": driver.WAVE13,
            "inside_wave12": driver.WAVE12 / "wave14-output",
            "above_wave13": driver.WAVE13.parent,
            "repository": REPO_ROOT,
            "repository_ancestor": REPO_ROOT.parent,
        }
        for name, out in outputs.items():
            with self.subTest(name=name), self.assertRaises(ValueError):
                driver.scientific_run(out)
        self.assertEqual(before, {str(root): tree_hashes(root) for root in historical})

    def test_copied_manifest_unknown_file_and_receipt_bound_hash_drift_preserve_every_byte(self) -> None:
        with self.subTest("copied_manifest_plus_unrelated_file"), tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "dossier"
            out.mkdir()
            shutil.copy2(DOSSIER / "run_manifest.json", out / "run_manifest.json")
            important = out / "unrelated-important.txt"
            important.write_bytes(b"owner-important-bytes\x00\x01\xff")
            before = tree_hashes(out)
            with self.assertRaisesRegex(ValueError, "exact file inventory drift"):
                driver.scientific_run(out)
            self.assertEqual(tree_hashes(out), before)
            self.assertEqual(important.read_bytes(), b"owner-important-bytes\x00\x01\xff")
        with self.subTest("complete_receipt_plus_unrelated_file"), tempfile.TemporaryDirectory() as tmp:
            out = copy_dossier(Path(tmp))
            (out / "unrelated-important.txt").write_text("must survive", encoding="utf-8")
            before = tree_hashes(out)
            with self.assertRaisesRegex(ValueError, "exact file inventory drift"):
                driver.scientific_run(out)
            self.assertEqual(tree_hashes(out), before)
        with self.subTest("receipt_bound_file_hash_drift"), tempfile.TemporaryDirectory() as tmp:
            out = copy_dossier(Path(tmp))
            blocker = out / "blockers.json"
            blocker.write_bytes(blocker.read_bytes() + b"\n")
            before = tree_hashes(out)
            with self.assertRaisesRegex(ValueError, "receipt-bound output hash drift"):
                driver.scientific_run(out)
            self.assertEqual(tree_hashes(out), before)

    def test_arbitrary_preexisting_receipt_is_preserved_and_valid_release_invalidation_is_confined(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            arbitrary = Path(tmp) / "arbitrary"
            arbitrary.mkdir()
            receipt = arbitrary / "receipt.json"
            report = arbitrary / "BACE_TEMPLATE_FEASIBILITY.md"
            receipt.write_text("stale arbitrary receipt", encoding="utf-8")
            report.write_text("stale arbitrary report", encoding="utf-8")
            with self.assertRaises((ValueError, FileNotFoundError)):
                driver.scientific_run(arbitrary)
            self.assertEqual(receipt.read_text(), "stale arbitrary receipt")
            self.assertEqual(report.read_text(), "stale arbitrary report")
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "dossier"
            driver.scientific_run(out)
            driver.finalize(out)
            with mock.patch.object(driver, "_generate_dossier", side_effect=ValueError("forced failure")):
                with self.assertRaisesRegex(ValueError, "forced failure"):
                    driver.scientific_run(out)
            self.assertFalse((out / "receipt.json").exists())
            self.assertFalse((out / "BACE_TEMPLATE_FEASIBILITY.md").exists())


if __name__ == "__main__":
    unittest.main()
