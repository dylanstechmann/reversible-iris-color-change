"""Focused adversarial tests for the Wave 15 expanded-donor evidence dossier."""
from __future__ import annotations

import copy
import hashlib
import json
import os
import re
import shlex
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
import run_bace_expanded_donor as driver
import verify_bace_expanded_donor as verifier
import verify_wave_receipts as unified

DOSSIER = REPO_ROOT / "analysis" / "bace-expanded-donor-run-2026-12-16"
WORKFLOW = REPO_ROOT / ".github" / "workflows" / "bace-expanded-donor.yml"
DUMMY_PIN = "1" * 64


def load(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def write(path: Path, payload) -> None:
    path.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def copy_dossier(parent: Path) -> Path:
    target = parent / "dossier"
    shutil.copytree(DOSSIER, target)
    return target


def copy_raw(parent: Path) -> Path:
    target = parent / "raw"
    shutil.copytree(driver.RAW_ROOT, target)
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


def coverage_row(dossier: Path, region_id: str, pdb: str, chain: str):
    document = load(dossier / "expanded_donor_coverage.json")
    return next(row for region in document["regions"] if region["region_id"] == region_id for row in region["donors"] if row["pdb_id"] == pdb and row["chain"] == chain)


def copy_public_repo(parent: Path) -> Path:
    root = parent / "public-repo"
    for relative in [
        "analysis/run_bace_expanded_donor.py", "analysis/verify_bace_expanded_donor.py", "analysis/test_bace_expanded_donor.py",
        "analysis/bace-expanded-donor-run-2026-12-16/BACE_EXPANDED_DONOR.md", ".github/workflows/bace-expanded-donor.yml",
        "README.md", "analysis/README.md",
    ]:
        target = root / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(REPO_ROOT / relative, target)
    return root


def clear_raw_caches() -> None:
    verifier.read_raw.cache_clear()
    verifier.alignment.cache_clear()
    verifier.label_auth.cache_clear()


class BaceExpandedDonorTests(unittest.TestCase):
    def test_committed_positive_external_pin_and_cli(self) -> None:
        expected = hashlib.sha256((DOSSIER / "receipt.json").read_bytes()).hexdigest()
        self.assertIn(expected, WORKFLOW.read_text(encoding="utf-8"))
        result = verifier.verify_dossier(expected_receipt_sha256=expected)
        self.assertTrue(result["ok"])
        self.assertEqual(result["status"], "EXPANDED_DONOR_MODELING_BLOCKED")
        self.assertEqual([result[key] for key in ["generated_models", "eligible_states", "executable_planned_docking_runs", "actual_docking_runs", "donor_atoms_copied_to_target"]], [0, 0, 0, 0, 0])
        self.assertEqual(result["wave13_blockers_verified"], 19)
        self.assertEqual(result["raw_structures_reparsed"], 10)
        self.assertEqual(result["expanded_donor_chain_records"], 29)
        self.assertEqual(result["files_verified"], 13)
        proc = subprocess.run([sys.executable, "-B", str(ANALYSIS / "verify_bace_expanded_donor.py"), "--receipt-sha256", expected, "--json"], capture_output=True, text=True, check=False)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(json.loads(proc.stdout)["raw_structures_reparsed"], 10)
        missing = subprocess.run([sys.executable, "-B", str(ANALYSIS / "verify_bace_expanded_donor.py"), "--json"], capture_output=True, text=True, check=False)
        self.assertNotEqual(missing.returncode, 0)
        with self.assertRaisesRegex(ValueError, "64 lowercase hexadecimal"):
            verifier.verify_dossier(expected_receipt_sha256="bad")
        with self.assertRaisesRegex(ValueError, "receipt SHA-256 mismatch"):
            verifier.verify_dossier(expected_receipt_sha256="0" * 64)

    def test_workflow_literal_pin_and_complete_historical_lanes(self) -> None:
        text = WORKFLOW.read_text(encoding="utf-8")
        expected = hashlib.sha256((DOSSIER / "receipt.json").read_bytes()).hexdigest()
        self.assertEqual(re.findall(r"(?m)^[ \t]*run:[ \t]*python -B analysis/verify_bace_expanded_donor\.py --receipt-sha256 ([0-9a-f]{64}) --json[ \t]*$", text), [expected])
        for pattern in [
            r"analysis\.test_bace_expanded_donor -v", r"verify_bace_template_feasibility\.py --receipt-sha256 1dd55035fcc2039378de45c08c77f0bd65d803433b95e664e9b5a8240b2dc6c5",
            r"analysis\.test_bace_template_feasibility -v", r"verify_bace_receptor_state_policy\.py --receipt-sha256 c6c8476d725a6a58759f976311bcb72aec8d847411cc7889e7eb656ad9cad2fe",
            r"analysis\.test_bace_receptor_state_policy -v", r"verify_wave_receipts\.py --check-explorer --json", r"analysis\.test_verify_wave_receipts -v",
        ]:
            self.assertEqual(len(re.findall(pattern, text)), 1, pattern)
        self.assertEqual(text.count("name: Install offline scientific dependencies"), 1)
        self.assertEqual(text.count("python -m pip install --only-binary=:all: numpy scipy matplotlib rdkit pypdf==7.3.1"), 1)
        self.assertIn("branches: [main, wave15-expanded-donor-modeling-2026-12-16]", text)
        self.assertNotIn("PENDING", text)

    def test_exact_bace1_complete_copies_and_5hu1_renumbered_mapping(self) -> None:
        full = list(range(157, 169))
        for pdb in ["7MYI", "7MYR", "1FKN"]:
            for chain in ["A", "B"]:
                row = coverage_row(DOSSIER, "7D2V_A157-168", pdb, chain)
                self.assertEqual(row["deposited_fragment_residues"], full)
                self.assertEqual(row["atom_complete_fragment_residues"], full)
                self.assertTrue(row["complete_local_donor_for_full_segment"])
                self.assertFalse(row["validated_native_like_template"])
                self.assertEqual(row["per_residue_altloc_completeness"]["163"]["blank"]["occupancies"], [1.0])
        for chain in ["A", "B"]:
            row = coverage_row(DOSSIER, "7D2V_A157-168", "5HU1", chain)
            self.assertEqual(row["deposited_fragment_residues"], full)
            self.assertEqual(row["atom_complete_fragment_residues"], [157, 158, 159, 160, 161, 162, 164, 165, 166, 167, 168])
            self.assertFalse(row["complete_local_donor_for_full_segment"])
            self.assertEqual(row["target_template_residue_map"]["163"], {"target_label_seq": 186, "donor_label_seq": 182, "donor_auth_seq": 224, "resname": "GLN"})

    def test_exact_bace2_chain_partitions_and_unobserved_179_182(self) -> None:
        for pdb in driver.BACE2:
            for chain in driver.SPECS[pdb]["chains"]:
                loop = coverage_row(DOSSIER, "7D5B_A176-182", pdb, chain)
                expected = [176, 177, 178] if pdb == "4BFB" else []
                self.assertEqual(loop["deposited_fragment_residues"], expected)
                self.assertEqual(loop["atom_complete_fragment_residues"], expected)
                self.assertTrue(all(n not in loop["deposited_fragment_residues"] for n in range(179, 183)))
                middle = coverage_row(DOSSIER, "7D5B_A286-287", pdb, chain)
                self.assertEqual(middle["atom_complete_fragment_residues"], [] if pdb == "7N4N" else [286, 287])
                terminal = coverage_row(DOSSIER, "7D5B_A323-329", pdb, chain)
                self.assertEqual(terminal["atom_complete_fragment_residues"], [329] if pdb == "7N4N" else list(range(323, 330)))
                for row in [loop, middle, terminal]:
                    self.assertFalse(row["donor_atoms_copied_to_target"])
                    self.assertFalse(row["native_contact_recovery_inferred"])

    def test_partial_gln_altloc_occupancy_and_quality_boundaries(self) -> None:
        for chain in ["A", "B"]:
            gln = coverage_row(DOSSIER, "7D2V_A157-168", "5HU1", chain)["per_residue_altloc_completeness"]["163"]["blank"]
            self.assertEqual(gln["deposited_atom_names"], ["C", "CA", "CB", "N", "O"])
            self.assertEqual(gln["missing_standard_heavy_atoms"], ["CD", "CG", "NE2", "OE1"])
            self.assertFalse(gln["complete_standard_heavy_atoms"])
            glu = coverage_row(DOSSIER, "7D5B_A286-287", "3ZKM", chain)["per_residue_altloc_completeness"]["287"]
            self.assertEqual(set(glu), {"A", "B"})
            for state in ["A", "B"]:
                self.assertTrue(glu[state]["complete_standard_heavy_atoms"])
                self.assertEqual(glu[state]["occupancies"], [0.5])
        half = coverage_row(DOSSIER, "7D5B_A286-287", "4BFB", "A")
        self.assertEqual((half["occupancy_min"], half["occupancy_max"]), (0.5, 0.5))
        high = coverage_row(DOSSIER, "7D5B_A286-287", "4BFB", "B")
        self.assertEqual(high["B_factor_max"], 86.34)
        self.assertTrue(high["very_high_B_factor_flag"])
        self.assertEqual(high["atoms_with_B_ge_80"], 5)
        self.assertEqual(high["per_residue_quality"]["286"]["B_factor_max"], 86.34)
        self.assertEqual(high["per_residue_quality"]["287"]["B_factor_max"], 79.40)
        self.assertTrue(high["B_factor_flag_is_not_a_validation_cutoff"])

    def test_exact_b_factors_and_observed_flank_partitions(self) -> None:
        self.assertEqual(coverage_row(DOSSIER, "7D2V_A157-168", "7MYI", "A")["B_factor_max"], 47.99)
        self.assertEqual(coverage_row(DOSSIER, "7D2V_A157-168", "7MYI", "B")["B_factor_max"], 48.64)
        partial = coverage_row(DOSSIER, "7D5B_A176-182", "4BFB", "A")
        self.assertTrue(partial["observed_flanks"]["before"]["deposited"])
        self.assertFalse(partial["observed_flanks"]["after"]["deposited"])
        self.assertIsNone(partial["observed_flanks"]["after"]["minimum_segment_distance_angstrom"])
        terminal = coverage_row(DOSSIER, "7D5B_A323-329", "7N4N", "A")
        self.assertEqual(terminal["observed_flanks"]["before"]["target_resseq"], 322)
        self.assertGreater(terminal["observed_flanks"]["before"]["minimum_segment_distance_angstrom"], 6.0)
        self.assertEqual(terminal["observed_flanks"]["after"]["target_resseq"], 330)
        for pdb in ["3ZKM", "3ZKN"]:
            for chain in ["A", "B"]:
                flanks = coverage_row(DOSSIER, "7D5B_A323-329", pdb, chain)["observed_flanks"]
                self.assertEqual(flanks["before"]["complete_altloc_states"], ["blank"])
                self.assertEqual(flanks["after"]["complete_altloc_states"], ["blank"])
                self.assertLess(flanks["before"]["minimum_segment_distance_angstrom"], 1.5)

    def test_retrieval_accession_mutation_ligand_and_helper_metadata(self) -> None:
        provenance = load(DOSSIER / "source_provenance.json")
        self.assertEqual(provenance["raw_file_count"], 8)
        self.assertEqual(set(provenance["structures"]), set(driver.PDBS))
        for pdb, row in provenance["structures"].items():
            self.assertEqual(row["download_url"], f"https://files.rcsb.org/download/{pdb}.cif")
            self.assertEqual(row["raw_mmcif_sha256"], driver.RAW_SHA256[pdb])
            self.assertEqual(row["raw_mmcif_bytes"], driver.RAW_BYTES[pdb])
            self.assertTrue(row["retrieval_succeeded"])
            self.assertFalse(row["coordinates_modeled"])
            self.assertFalse(row["donor_atoms_copied_to_target"])
            self.assertFalse(row["validated_native_like_template"])
        self.assertEqual(provenance["structures"]["7MYI"]["resolution_angstrom"], 1.25)
        self.assertEqual(provenance["structures"]["7MYI"]["ligand_context"][0]["ccd_id"], "ZQS")
        self.assertEqual(provenance["structures"]["3ZKM"]["helper_context"]["class"], "Fab")
        self.assertIn("7D5B", provenance["structures"]["4BFB"]["helper_context"]["class"])
        self.assertEqual(provenance["structures"]["4BFB"]["ligand_context"][0]["chains"], ["B"])
        self.assertEqual(provenance["structures"]["5HU1"]["ligand_context"][0]["ccd_id"], "66F")
        self.assertEqual(len(provenance["structures"]["7MYI"]["struct_ref_seq_dif"]), 2)
        self.assertEqual(provenance["structures"]["3ZKM"]["struct_ref_seq_dif"], [])
        self.assertEqual(provenance["structures"]["7MYI"]["entry_id"], "7MYI")
        self.assertEqual(provenance["structures"]["7MYI"]["deposition_date"], "2021-05-21")
        self.assertEqual(provenance["structures"]["7MYI"]["current_mmcif_revision"], {"ordinal": "3", "data_content_type": "Structure model", "major_revision": "1", "minor_revision": "2", "revision_date": "2024-11-06"})
        self.assertEqual(len(provenance["structures"]["7MYI"]["mmcif_revision_history"]), 3)
        self.assertEqual(provenance["structures"]["3ZKN"]["current_mmcif_revision"]["minor_revision"], "2")
        self.assertEqual(provenance["structures"]["3ZKN"]["current_mmcif_revision"]["revision_date"], "2024-11-13")
        self.assertEqual(provenance["raw_acquisition"], {"attempted_file_count": 8, "successful_file_count": 8, "failed_file_count": 0, "failed_retrievals": [], "failure_retention_policy": "every failed or partial retrieval is retained in failed_retrievals; no failed or substituted source may be silently omitted"})
        self.assertEqual(provenance["source_revision_policy"], "per-structure current mmCIF major/minor revision, revision date and full history parsed from raw _pdbx_audit_revision_history; exact download URL, byte count and SHA-256 are pinned")
        for pdb, row in provenance["structures"].items():
            self.assertTrue(row["current_mmcif_revision"]["revision_date"])
            self.assertEqual(row["current_mmcif_revision"], row["mmcif_revision_history"][-1])
            self.assertIsNone(row["retrieval_failure"])

    def test_direct_missing_atom_zero_occupancy_and_altloc_union_fail_closed(self) -> None:
        data = driver.source_data("7MYI")
        atoms = driver.residue_atoms(data, "A", 163)
        deleted = [atom for atom in atoms if atom["atom"] != "NE2"]
        self.assertFalse(driver.state_completeness(deleted, "GLN")["blank"]["complete_standard_heavy_atoms"])
        zeroed = [dict(atom, occupancy=0.0) if atom["atom"] == "NE2" else dict(atom) for atom in atoms]
        state = verifier.completeness(zeroed, "GLN")["blank"]
        self.assertFalse(state["complete_standard_heavy_atoms"])
        self.assertEqual(state["missing_standard_heavy_atoms"], ["NE2"])
        self.assertEqual(state["zero_occupancy_atom_names"], ["NE2"])
        glu = driver.residue_atoms(driver.source_data("3ZKM"), "A", 287)
        self.assertFalse(driver.state_completeness(glu, "GLU").get("blank", {}).get("complete_standard_heavy_atoms", False))
        self.assertEqual(set(driver.state_completeness(glu, "GLU")), {"A", "B"})

    def test_full_construct_mapping_hashes_entities_and_author_substitution(self) -> None:
        document = load(DOSSIER / "target_template_mappings.json")
        self.assertEqual(set(document["structures"]), set(driver.PDBS))
        self.assertEqual(len(document["mappings"]), 8)
        for row in document["mappings"]:
            self.assertFalse(row["author_number_or_short_motif_alone_sufficient"])
            self.assertEqual(len(row["full_label_map_sha256"]), 64)
            self.assertIn("Needleman-Wunsch", row["full_construct_alignment"])
        five = next(row for row in document["mappings"] if row["donor_pdb_id"] == "5HU1")
        self.assertEqual(five["explicit_chain_residue_mappings"]["A"]["163"], {"target_label_seq": 186, "donor_label_seq": 182, "donor_auth_seq": 224, "resname": "GLN"})
        with tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, "target_template_mappings.json", lambda p: next(row for row in p["mappings"] if row["donor_pdb_id"] == "5HU1")["explicit_chain_residue_mappings"]["A"]["163"].__setitem__("donor_auth_seq", 163))
            with self.assertRaisesRegex(ValueError, "rederived document drift"):
                verifier.verify_dossier(dossier)

    def test_raw_coordinate_tampering_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            raw = copy_raw(Path(tmp))
            path = raw / "7MYI.cif"
            lines = path.read_text(encoding="utf-8").splitlines()
            changed = False
            for index, line in enumerate(lines):
                fields = shlex.split(line, posix=True)
                if len(fields) > 20 and "GLN" in fields and "163" in fields and "NE2" in fields and fields[0] == "ATOM":
                    atom = next(a for a in driver.residue_atoms(driver.source_data("7MYI"), "A", 163) if a["atom"] == "NE2")
                    old = f"{atom['xyz'][0]:.3f}"
                    self.assertIn(old, line)
                    lines[index] = line.replace(old, f"{atom['xyz'][0] + 1.0:.3f}", 1)
                    changed = True
                    break
            self.assertTrue(changed)
            path.write_text("\n".join(lines) + "\n", encoding="utf-8")
            clear_raw_caches()
            try:
                with mock.patch.object(verifier, "RAW_ROOT", raw):
                    with self.assertRaisesRegex(ValueError, "raw donor byte/hash drift"):
                        verifier.verify_dossier(DOSSIER)
            finally:
                clear_raw_caches()

    def test_raw_metadata_tampering_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            raw = copy_raw(Path(tmp))
            path = raw / "7MYI.cif"
            text = path.read_text(encoding="utf-8")
            self.assertIn("BACE-1 in complex with compound #6", text)
            path.write_text(text.replace("BACE-1 in complex with compound #6", "BACE-1 in complex with compound #999", 1), encoding="utf-8")
            clear_raw_caches()
            try:
                with mock.patch.object(verifier, "RAW_ROOT", raw):
                    with self.assertRaisesRegex(ValueError, "raw donor byte/hash drift"):
                        verifier.verify_dossier(DOSSIER)
            finally:
                clear_raw_caches()

    def test_accession_hash_ligand_helper_and_mutation_substitutions(self) -> None:
        mutations = {
            "accession": lambda p: p["structures"]["7MYI"].__setitem__("accession_title", "substituted title"),
            "raw_hash": lambda p: p["structures"]["7MYI"].__setitem__("raw_mmcif_sha256", "0" * 64),
            "ligand": lambda p: p["structures"]["7MYI"]["ligand_context"][0].__setitem__("ccd_id", "66F"),
            "helper": lambda p: p["structures"]["3ZKM"].__setitem__("helper_context", {"class": "none", "chains": []}),
            "mutation": lambda p: p["structures"]["7MYI"].__setitem__("struct_ref_seq_dif", []),
            "retrieval_url": lambda p: p["structures"]["7MYI"].__setitem__("download_url", "https://example.invalid/7MYI.cif"),
            "revision_date": lambda p: p["structures"]["7MYI"]["current_mmcif_revision"].__setitem__("revision_date", "2020-01-01"),
            "revision_history": lambda p: p["structures"]["3ZKN"]["mmcif_revision_history"].pop(),
            "retrieval_failure": lambda p: p["structures"]["7MYI"].__setitem__("retrieval_failure", "timeout"),
            "failed_retrieval": lambda p: p["raw_acquisition"]["failed_retrievals"].append({"pdb_id": "7MYI", "error": "timeout"}),
        }
        for name, mutation in mutations.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                mutate_json(dossier, "source_provenance.json", mutation)
                with self.assertRaisesRegex(ValueError, "rederived document drift"):
                    verifier.verify_dossier(dossier)

    def test_coverage_b_factor_flank_and_native_claim_substitutions(self) -> None:
        mutations = {
            "complete_loop_removed": lambda p: next(row for region in p["regions"] if region["region_id"] == "7D2V_A157-168" for row in region["donors"] if row["pdb_id"] == "7MYI" and row["chain"] == "A")["atom_complete_fragment_residues"].remove(163),
            "5hu1_promoted": lambda p: next(row for region in p["regions"] if region["region_id"] == "7D2V_A157-168" for row in region["donors"] if row["pdb_id"] == "5HU1" and row["chain"] == "A")["per_residue_altloc_completeness"]["163"]["blank"].__setitem__("complete_standard_heavy_atoms", True),
            "179_added": lambda p: next(row for region in p["regions"] if region["region_id"] == "7D5B_A176-182" for row in region["donors"] if row["pdb_id"] == "4BFB" and row["chain"] == "A")["deposited_fragment_residues"].append(179),
            "B_lowered": lambda p: next(row for region in p["regions"] if region["region_id"] == "7D5B_A286-287" for row in region["donors"] if row["pdb_id"] == "4BFB" and row["chain"] == "B").__setitem__("B_factor_max", 40.0),
            "flank_removed": lambda p: next(row for region in p["regions"] if region["region_id"] == "7D2V_A157-168" for row in region["donors"] if row["pdb_id"] == "7MYI" and row["chain"] == "A")["observed_flanks"]["before"].__setitem__("deposited", False),
            "native_promotion": lambda p: p["regions"][0]["donors"][0].__setitem__("validated_native_like_template", True),
        }
        for name, mutation in mutations.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                mutate_json(dossier, "expanded_donor_coverage.json", mutation)
                with self.assertRaisesRegex(ValueError, "rederived document drift"):
                    verifier.verify_dossier(dossier)

    def test_altloc_union_occupancy_promotion_and_zero_occupancy_mutations(self) -> None:
        mutations = {
            "altloc_union": lambda p: next(row for region in p["regions"] if region["region_id"] == "7D5B_A286-287" for row in region["donors"] if row["pdb_id"] == "3ZKM" and row["chain"] == "A")["per_residue_altloc_completeness"]["287"].__setitem__("blank", {"complete_standard_heavy_atoms": True}),
            "occupancy_promotion": lambda p: next(row for region in p["regions"] if region["region_id"] == "7D5B_A286-287" for row in region["donors"] if row["pdb_id"] == "3ZKM" and row["chain"] == "A")["per_residue_altloc_completeness"]["287"]["A"].__setitem__("occupancies", [1.0]),
            "B_state_deleted": lambda p: next(row for region in p["regions"] if region["region_id"] == "7D5B_A286-287" for row in region["donors"] if row["pdb_id"] == "3ZKM" and row["chain"] == "A")["per_residue_altloc_completeness"]["287"].__setitem__("B", {}),
        }
        for name, mutation in mutations.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                mutate_json(dossier, "expanded_donor_coverage.json", mutation)
                with self.assertRaisesRegex(ValueError, "rederived document drift"):
                    verifier.verify_dossier(dossier)

    def test_no_model_no_docking_no_transfer_and_activation_guards(self) -> None:
        manifest = load(DOSSIER / "run_manifest.json")
        self.assertEqual(manifest["status"], "EXPANDED_DONOR_MODELING_BLOCKED")
        self.assertEqual([manifest[key] for key in ["generated_model_count", "eligible_state_count", "executable_planned_docking_run_count", "actual_docking_run_count", "donor_atoms_copied_to_target_count"]], [0, 0, 0, 0, 0])
        self.assertEqual(manifest["generated_models"], manifest["planned_docking_runs"], [])
        self.assertFalse(manifest["candidate_promotion_allowed"])
        self.assertFalse(manifest["native_contact_recovery_claimed"])
        self.assertFalse(manifest["validated_modeler_and_independent_validator_activation_gate_satisfied"])
        self.assertFalse(manifest["next_scope_permitted"])
        policy = load(DOSSIER / "model_uncertainty_policy.json")
        self.assertFalse(policy["atom_complete_donor_coordinates_are_validated_native_like_templates"])
        self.assertFalse(policy["donor_atoms_copied_to_target_models"])
        self.assertFalse(policy["native_contact_recovery_inferred"])
        self.assertFalse(policy["package_installation_alone_activates_modeling"])
        self.assertEqual(policy["conditional_future_model_contract"]["absolute_model_cap"], 30)
        for check in ["topology", "continuity", "closure", "anchors", "bonds", "angles", "chirality", "cis-trans", "Ramachandran", "rotamer", "Cbeta", "all-atom clashes", "ligand", "water", "observed-displacement"]:
            self.assertIn(check, policy["independent_geometry_validation_required"])

    def test_stale_success_model_docking_transfer_and_promotion_contradictions(self) -> None:
        with self.subTest("stale_success"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            relative = "provenance/scientific-driver-execution.log"
            (dossier / relative).write_text('{"status":"success","generated_models":30,"actual_docking_runs":200}\n', encoding="utf-8")
            rehash(dossier, relative)
            with self.assertRaisesRegex(ValueError, "execution semantics drift"):
                verifier.verify_dossier(dossier)
        mutations = {
            "models": lambda p: p.__setitem__("generated_model_count", 30),
            "eligible": lambda p: p.__setitem__("eligible_state_count", 1),
            "planned_docking": lambda p: p.__setitem__("executable_planned_docking_run_count", 200),
            "actual_docking": lambda p: p.__setitem__("actual_docking_run_count", 1),
            "promotion": lambda p: p.__setitem__("candidate_promotion_allowed", True),
            "atom_transfer": lambda p: p.__setitem__("donor_atoms_copied_to_target_count", 1),
            "native_recovery": lambda p: p.__setitem__("native_contact_recovery_claimed", True),
        }
        for name, mutation in mutations.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                mutate_json(dossier, "run_manifest.json", mutation)
                with self.assertRaisesRegex(ValueError, "rederived document drift"):
                    verifier.verify_dossier(dossier)

    def test_receipt_wave_date_acceptance_and_every_affirmative_flag(self) -> None:
        receipt = load(DOSSIER / "receipt.json")
        self.assertEqual(receipt["wave"], 15)
        self.assertEqual(receipt["date"], "2026-12-16")
        self.assertIs(receipt["acceptance_passed"], False)
        self.assertEqual(receipt["claim_flags"], verifier.expected_claim_flags())
        mutations = {"wave": lambda p: p.__setitem__("wave", 14), "date": lambda p: p.__setitem__("date", "2026-12-15"), "acceptance": lambda p: p.__setitem__("acceptance_passed", True)}
        for flag in receipt["claim_flags"]:
            if flag != "expanded_donor_evidence_inventory_defined":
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

    def test_geometry_activation_and_donor_policy_contradictions(self) -> None:
        mutations = {
            "validator_removed": lambda p: p.__setitem__("independent_MolProbity_or_PHENIX_class_validator_required", False),
            "geometry_removed": lambda p: p["independent_geometry_validation_required"].remove("Ramachandran"),
            "package_activates": lambda p: p.__setitem__("package_installation_alone_activates_modeling", True),
            "native_template": lambda p: p.__setitem__("atom_complete_donor_coordinates_are_validated_native_like_templates", True),
            "atom_transfer": lambda p: p.__setitem__("donor_atoms_copied_to_target_models", True),
            "contact_recovery": lambda p: p.__setitem__("native_contact_recovery_inferred", True),
        }
        for name, mutation in mutations.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                mutate_json(dossier, "model_uncertainty_policy.json", mutation)
                with self.assertRaisesRegex(ValueError, "rederived document drift"):
                    verifier.verify_dossier(dossier)

    def test_all_19_blockers_historical_trees_and_pinned_semantics(self) -> None:
        historical = load(DOSSIER / "historical-preservation.json")
        self.assertEqual(historical["wave13_independent_blocker_count"], 19)
        self.assertEqual(len(historical["wave13_blockers"]), 19)
        self.assertEqual(historical["wave13_blockers"], load(driver.WAVE13 / "blockers.json")["blockers"])
        self.assertTrue(historical["all_19_blockers_independently_unresolved"])
        self.assertTrue(historical["wave14_sidechain_modeling_and_activation_policy_unchanged"])
        for wave, root in [("wave11", driver.WAVE11), ("wave12", driver.WAVE12), ("wave13", driver.WAVE13), ("wave14", driver.WAVE14)]:
            self.assertEqual(historical[wave], driver.tree_record(root))
        self.assertEqual(historical["pinned_semantic_verification"]["wave13"]["semantics"]["blockers_verified"], 19)
        self.assertEqual(historical["pinned_semantic_verification"]["wave14"]["semantics"]["raw_structures_reparsed"], 11)
        for name, mutation in {
            "wave13_blocker_removed": lambda p: p["wave13_blockers"].pop(0),
            "limitation_removed": lambda p: p["limitations"].pop(0),
            "A179_182_limitation_changed": lambda p: p["limitations"].__setitem__(0, "BACE2 A179-182 fully observed"),
            "4BFB_high_B_limitation_changed": lambda p: p["limitations"].__setitem__(4, "4BFB chain-B coordinates have low B factors"),
        }.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                mutate_json(dossier, "blockers.json", mutation)
                with self.assertRaisesRegex(ValueError, "rederived document drift"):
                    verifier.verify_dossier(dossier)

    def test_wave14_manifest_tampering_fails_historical_pin(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            wave14 = Path(tmp) / "wave14"
            shutil.copytree(driver.WAVE14, wave14)
            manifest = wave14 / "run_manifest.json"
            manifest.write_text(manifest.read_text(encoding="utf-8") + "\n", encoding="utf-8")
            verifier.verify_historical_semantics.cache_clear()
            try:
                with mock.patch.object(verifier, "WAVE14", wave14):
                    with self.assertRaisesRegex(ValueError, "Wave 14 historical pins drift"):
                        verifier.verify_dossier(DOSSIER)
            finally:
                verifier.verify_historical_semantics.cache_clear()

    def test_unchanged_redocking_gates_and_gate_drift(self) -> None:
        expected = {"same_frame_symmetry_aware_exact_mapped_native_heavy_atom_RMSD_max_angstrom": 2.0, "alignment_allowed": False, "reference_substitution_allowed": False, "seed_relaxation_allowed": False, "all_required_native_catalytic_contacts_both_targets": True, "every_seed": [20261215, 20261216, 20261217, 20261218], "affinity_score_is_pose_validation": False, "passed": False}
        self.assertEqual(load(DOSSIER / "run_manifest.json")["acceptance"], expected)
        for name, mutation in {"RMSD": lambda p: p.__setitem__("same_frame_symmetry_aware_exact_mapped_native_heavy_atom_RMSD_max_angstrom", 2.1), "seed": lambda p: p.__setitem__("every_seed", [20261215]), "alignment": lambda p: p.__setitem__("alignment_allowed", True), "affinity": lambda p: p.__setitem__("affinity_score_is_pose_validation", True)}.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                mutate_json(dossier, "run_manifest.json", lambda p, mutation=mutation: mutation(p["acceptance"]))
                with self.assertRaisesRegex(ValueError, "rederived document drift"):
                    verifier.verify_dossier(dossier)

    def test_external_receipt_mismatch_and_output_hash_mutation(self) -> None:
        expected = hashlib.sha256((DOSSIER / "receipt.json").read_bytes()).hexdigest()
        with self.subTest("external_mismatch"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            path = dossier / "receipt.json"
            path.write_text(path.read_text(encoding="utf-8") + "\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "receipt SHA-256 mismatch"):
                verifier.verify_dossier(dossier, expected_receipt_sha256=expected)
        with self.subTest("unhashed_output"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            path = dossier / "run_manifest.json"
            path.write_text(path.read_text().replace("EXPANDED_DONOR_MODELING_BLOCKED", "success"), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "hash-drift output"):
                verifier.verify_dossier(dossier)

    def test_deletion_truncation_duplication_and_unexpected_file(self) -> None:
        with self.subTest("deleted"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            (dossier / "expanded_donor_coverage.json").unlink()
            with self.assertRaisesRegex(ValueError, "inventory"):
                verifier.verify_dossier(dossier)
        with self.subTest("truncated"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            path = dossier / "expanded_donor_coverage.json"
            path.write_text(path.read_text()[:200], encoding="utf-8")
            rehash(dossier, "expanded_donor_coverage.json")
            with self.assertRaises(ValueError):
                verifier.verify_dossier(dossier)
        with self.subTest("duplicated"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, "expanded_donor_coverage.json", lambda p: p["regions"][0]["donors"].append(copy.deepcopy(p["regions"][0]["donors"][0])))
            with self.assertRaisesRegex(ValueError, "rederived document drift"):
                verifier.verify_dossier(dossier)
        with self.subTest("unexpected"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            (dossier / "unexpected.txt").write_text("unexpected", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "inventory drift"):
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
            "driver": ("provenance/commands.json", lambda p: p.__setitem__("scientific_driver", "echo modeling completed")),
            "tests": ("provenance/commands.json", lambda p: p.__setitem__("focused_tests", "true")),
            "runtime": ("provenance/environment.json", lambda p: p.__setitem__("runtime_contract", "host packages allowed")),
            "network": ("provenance/environment.json", lambda p: p.__setitem__("generation_network_access", True)),
            "installation": ("provenance/environment.json", lambda p: p.__setitem__("software_installed", True)),
            "docking": ("provenance/environment.json", lambda p: p.__setitem__("docking_engine_invoked", True)),
        }
        for name, (relative, mutation) in mutations.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                mutate_json(dossier, relative, mutation)
                with self.assertRaisesRegex(ValueError, "rederived document drift"):
                    verifier.verify_dossier(dossier)

    def test_public_documentation_links_pins_and_overclaims(self) -> None:
        expected = hashlib.sha256((DOSSIER / "receipt.json").read_bytes()).hexdigest()
        with self.subTest("temporary_explicit_public_root"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            public = copy_public_repo(Path(tmp))
            self.assertTrue(verifier.verify_dossier(dossier, repo_root=public, expected_receipt_sha256=expected)["ok"])
        for name in ["root_link", "analysis_pin", "ci_pin", "root_overclaim", "analysis_overclaim", "dependency"]:
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                public = copy_public_repo(Path(tmp))
                if name == "root_link":
                    path = public / "README.md"
                    path.write_text(path.read_text().replace("analysis/bace-expanded-donor-run-2026-12-16/BACE_EXPANDED_DONOR.md", "analysis/missing.md"), encoding="utf-8")
                elif name == "analysis_pin":
                    path = public / "analysis" / "README.md"
                    path.write_text(path.read_text().replace(expected, "0" * 64), encoding="utf-8")
                elif name == "ci_pin":
                    path = public / ".github" / "workflows" / "bace-expanded-donor.yml"
                    path.write_text(path.read_text().replace(expected, "0" * 64), encoding="utf-8")
                elif name == "dependency":
                    path = public / ".github" / "workflows" / "bace-expanded-donor.yml"
                    path.write_text(path.read_text().replace("python -m pip install --only-binary=:all: numpy scipy matplotlib rdkit pypdf==7.3.1", "python -B -c 'pass'"), encoding="utf-8")
                else:
                    path = public / ("README.md" if name == "root_overclaim" else "analysis/README.md")
                    path.write_text(path.read_text() + "\nModeling completed; docking succeeded; affinity validated; clinically ready.\n", encoding="utf-8")
                with self.assertRaisesRegex(ValueError, "public documentation|README|CI |receipt pin|dependency provisioning|unsupported affirmative"):
                    verifier.verify_dossier(dossier, repo_root=public, expected_receipt_sha256=expected)

    def test_model_generation_candidate_and_contact_recovery_public_claim_guards(self) -> None:
        sentences = ["Docking has succeeded; thirty models were generated and a candidate was promoted.", "30 models generated; candidate promoted.", "Two models were produced and candidates advanced.", "A candidate was promoted.", "Models were built and a candidate was selected."]
        for sentence in sentences:
            with self.subTest(sentence=sentence), self.assertRaisesRegex(ValueError, "unsupported affirmative claim"):
                verifier.assert_no_unsupported_claims(sentence, "review formulation")
        with tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            public = copy_public_repo(Path(tmp))
            path = public / "README.md"
            path.write_text(path.read_text() + "\nDocking has succeeded; thirty models were generated and a candidate was promoted.\n", encoding="utf-8")
            expected = hashlib.sha256((DOSSIER / "receipt.json").read_bytes()).hexdigest()
            with self.assertRaisesRegex(ValueError, "unsupported affirmative claim"):
                verifier.verify_dossier(dossier, repo_root=public, expected_receipt_sha256=expected)

    def test_ci_rejects_echo_missing_wrong_and_duplicate_verifier_commands(self) -> None:
        release = hashlib.sha256((DOSSIER / "receipt.json").read_bytes()).hexdigest()
        mutations = {"echo": lambda line: line.replace("run: ", 'run: echo "', 1) + '"', "comment": lambda line: line.replace("run:", "# run:", 1), "wrong_pin": lambda line: line.replace(DUMMY_PIN, "0" * 64), "missing_pin": lambda line: line.replace(DUMMY_PIN, "<release-receipt-sha256>"), "duplicate": lambda line: line + "\n" + line}
        for name, mutate in mutations.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                public = copy_public_repo(Path(tmp))
                workflow = public / ".github" / "workflows" / "bace-expanded-donor.yml"
                analysis_readme = public / "analysis" / "README.md"
                workflow.write_text(workflow.read_text().replace(release, DUMMY_PIN), encoding="utf-8")
                analysis_readme.write_text(analysis_readme.read_text().replace(release, DUMMY_PIN), encoding="utf-8")
                lines = workflow.read_text().splitlines()
                index = next(i for i, line in enumerate(lines) if line.lstrip().startswith("run: python -B analysis/verify_bace_expanded_donor.py"))
                lines[index] = mutate(lines[index])
                workflow.write_text("\n".join(lines) + "\n", encoding="utf-8")
                with self.assertRaisesRegex(ValueError, "CI must contain|receipt pin agreement|external receipt SHA"):
                    verifier.validate_public_documentation(public, expected_receipt_sha256=DUMMY_PIN)

    def test_report_canonical_counts_and_unsupported_claim_mutation(self) -> None:
        derived = verifier.derive_documents()
        report = (DOSSIER / "BACE_EXPANDED_DONOR.md").read_text()
        self.assertEqual(report, verifier.expected_report(derived["expanded_donor_coverage.json"], derived["historical-preservation.json"]))
        for fragment in ["Generated models: 0", "actual docking runs: 0", "donor atoms copied into target models: 0", "A179-182 remain unobserved", "CD, CG, OE1 and NE2", "29 donor-chain/region records", "validated modeler + independent-validator activation gate is not satisfied", "4BFB chain-B S286/E287 are high-B donor-quality limited", "SER286 Bmax 86.34 A^2", "GLU287 Bmax 79.40 A^2", "five atoms with B >= 80 A^2"]:
            self.assertIn(fragment, report)
        with tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            relative = "BACE_EXPANDED_DONOR.md"
            path = dossier / relative
            path.write_text(report + "\nModeling completed; docking succeeded; clinically ready.\n", encoding="utf-8")
            rehash(dossier, relative)
            with self.assertRaisesRegex(ValueError, "canonical report drift|unsupported affirmative"):
                verifier.verify_dossier(dossier)

    def test_deterministic_regeneration_standalone_and_historical_preservation(self) -> None:
        historical_before = {wave: tree_hashes(root) for wave, root in [("wave11", driver.WAVE11), ("wave12", driver.WAVE12), ("wave13", driver.WAVE13), ("wave14", driver.WAVE14)]}
        with tempfile.TemporaryDirectory(prefix="bace-wave15-deterministic-") as tmp:
            out = Path(tmp) / "dossier"
            driver.scientific_run(out)
            driver.finalize(out)
            first = tree_hashes(out)
            driver.scientific_run(out)
            driver.finalize(out)
            self.assertEqual(tree_hashes(out), first)
            expected = hashlib.sha256((out / "receipt.json").read_bytes()).hexdigest()
            self.assertTrue(verifier.verify_dossier(out, expected_receipt_sha256=expected)["ok"])
        self.assertEqual(historical_before, {wave: tree_hashes(root) for wave, root in [("wave11", driver.WAVE11), ("wave12", driver.WAVE12), ("wave13", driver.WAVE13), ("wave14", driver.WAVE14)]})

    def test_clean_no_site_packages_regeneration_matches_committed_dossier(self) -> None:
        with tempfile.TemporaryDirectory(prefix="bace-wave15-clean-container-") as tmp:
            out = Path(tmp) / "dossier"
            env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONNOUSERSITE="1", PYTHONPATH="")
            for mode in ["--execute", "--finalize"]:
                completed = subprocess.run([sys.executable, "-B", "-S", str(ANALYSIS / "run_bace_expanded_donor.py"), mode, "--out", str(out)], cwd=tmp, env=env, capture_output=True, text=True, check=False)
                self.assertEqual(completed.returncode, 0, completed.stderr)
            self.assertEqual(tree_hashes(out), tree_hashes(DOSSIER))

    def test_output_equal_inside_above_inputs_and_repository_ancestor_is_safe(self) -> None:
        historical = [driver.WAVE11, driver.WAVE12, driver.WAVE13, driver.WAVE14, driver.RAW_ROOT]
        before = {str(root): tree_hashes(root) for root in historical}
        outputs = {"equal_raw": driver.RAW_ROOT, "inside_raw": driver.RAW_ROOT / "output", "above_raw": driver.RAW_ROOT.parent, "equal_wave14": driver.WAVE14, "inside_wave13": driver.WAVE13 / "output", "above_wave14": driver.WAVE14.parent, "repository": REPO_ROOT, "repository_ancestor": REPO_ROOT.parent}
        for name, out in outputs.items():
            with self.subTest(name=name), self.assertRaises(ValueError):
                driver.scientific_run(out)
        self.assertEqual(before, {str(root): tree_hashes(root) for root in historical})

    def test_copied_manifest_unknown_file_and_receipt_bound_hash_drift_preserve_every_byte(self) -> None:
        with self.subTest("copied_manifest_plus_unrelated"), tempfile.TemporaryDirectory() as tmp:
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
        with self.subTest("complete_receipt_plus_unrelated"), tempfile.TemporaryDirectory() as tmp:
            out = copy_dossier(Path(tmp))
            (out / "unrelated-important.txt").write_text("must survive", encoding="utf-8")
            before = tree_hashes(out)
            with self.assertRaisesRegex(ValueError, "exact file inventory drift"):
                driver.scientific_run(out)
            self.assertEqual(tree_hashes(out), before)
        with self.subTest("receipt_bound_hash_drift"), tempfile.TemporaryDirectory() as tmp:
            out = copy_dossier(Path(tmp))
            blocker = out / "blockers.json"
            blocker.write_bytes(blocker.read_bytes() + b"\n")
            before = tree_hashes(out)
            with self.assertRaisesRegex(ValueError, "receipt-bound output hash drift"):
                driver.scientific_run(out)
            self.assertEqual(tree_hashes(out), before)

    def test_arbitrary_preexisting_receipt_is_preserved_and_failed_release_invalidation_is_confined(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            arbitrary = Path(tmp) / "arbitrary"
            arbitrary.mkdir()
            receipt = arbitrary / "receipt.json"
            report = arbitrary / "BACE_EXPANDED_DONOR.md"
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
            self.assertFalse((out / "BACE_EXPANDED_DONOR.md").exists())

    def test_receipt_wave13_blocker_count_matches_derived_19(self) -> None:
        receipt = load(DOSSIER / "receipt.json")
        derived = verifier.derive_documents()
        self.assertEqual(receipt["wave13_independent_structural_blocker_count"], 19)
        self.assertEqual(derived["blockers.json"]["wave13_independent_structural_blocker_count"], 19)
        self.assertEqual(len(derived["blockers.json"]["wave13_blockers"]), 19)
        for bad in [18, 20, 0, "19", None]:
            with self.subTest(bad=bad), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                mutate_json(dossier, "blockers.json", lambda p: p.__setitem__("wave13_independent_structural_blocker_count", bad))
                with self.assertRaisesRegex(ValueError, "rederived document drift"):
                    verifier.verify_dossier(dossier)
            with self.subTest(bad=bad, target="receipt"), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                path = dossier / "receipt.json"
                payload = load(path)
                payload["wave13_independent_structural_blocker_count"] = bad
                write(path, payload)
                with self.assertRaisesRegex(ValueError, "receipt/derived Wave13 independent structural blocker count drift"):
                    verifier.verify_dossier(dossier)

    def test_raw_root_exact_eight_cif_set_and_tree_count(self) -> None:
        self.assertEqual(verifier.raw_root_record()["file_count"], 8)
        self.assertEqual(sorted(p.name for p in verifier.RAW_ROOT.iterdir() if p.is_file()), sorted(f"{pdb}.cif" for pdb in verifier.PDBS))
        with tempfile.TemporaryDirectory() as tmp:
            raw = copy_raw(Path(tmp))
            (raw / "extra.cif").write_text("data_extra\n", encoding="utf-8")
            clear_raw_caches()
            try:
                with mock.patch.object(verifier, "RAW_ROOT", raw):
                    with self.assertRaisesRegex(ValueError, "raw root exact eight CIF file set drift"):
                        verifier.verify_dossier(DOSSIER)
            finally:
                clear_raw_caches()
        with tempfile.TemporaryDirectory() as tmp:
            raw = copy_raw(Path(tmp))
            (raw / "nested").mkdir()
            (raw / "nested" / "extra.cif").write_text("data_extra\n", encoding="utf-8")
            clear_raw_caches()
            try:
                with mock.patch.object(verifier, "RAW_ROOT", raw):
                    with self.assertRaisesRegex(ValueError, "raw root exact eight CIF file set drift|raw root tree file count drift"):
                        verifier.verify_dossier(DOSSIER)
            finally:
                clear_raw_caches()

    def test_wave15_receipt_stays_outside_unified_14_85_21_accounting(self) -> None:
        receipt = load(DOSSIER / "receipt.json")
        self.assertTrue(receipt["unified_wave_accounting"]["additive_expanded_donor_receipt"])
        self.assertFalse(receipt["unified_wave_accounting"]["included_in_unified_numerical_wave_count"])
        self.assertEqual(receipt["unified_wave_accounting"]["existing_unified_counts_expected"], {"runs": 14, "outputs": 85, "tracked_input_pins": 21})
        result = unified.verify_all_wave_receipts(check_explorer=True)
        self.assertTrue(result["ok"], msg=f"Unexpected errors: {result['errors']}")
        self.assertEqual((result["runs_verified"], result["outputs_verified"], result["tracked_input_pins_verified"]), (14, 85, 21))
        self.assertNotIn("bace-expanded-donor-run-2026-12-16", {row["run"] for row in result["runs"]})


if __name__ == "__main__":
    unittest.main()
