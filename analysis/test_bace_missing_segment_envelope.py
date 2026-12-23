"""Focused mathematical, mutation, receipt and relocation tests for Wave 18."""
from __future__ import annotations

import copy
import csv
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

ANALYSIS = Path(__file__).resolve().parent
REPO_ROOT = ANALYSIS.parent
if str(ANALYSIS) not in sys.path:
    sys.path.insert(0, str(ANALYSIS))
import run_bace_missing_segment_envelope as driver
import verify_bace_missing_segment_envelope as verifier
import verify_wave_receipts as unified

DOSSIER = REPO_ROOT / "analysis" / "bace-missing-segment-envelope-run-2026-12-18"
WORKFLOW = REPO_ROOT / ".github" / "workflows" / "bace-missing-segment-envelope.yml"


def load(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def write(path: Path, value) -> None:
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def tree_hashes(root: Path) -> dict[str, str]:
    if root.is_file():
        return {root.name: hashlib.sha256(root.read_bytes()).hexdigest()}
    return {path.relative_to(root).as_posix(): hashlib.sha256(path.read_bytes()).hexdigest() for path in root.rglob("*") if path.is_file()}


def copy_dossier(parent: Path) -> Path:
    target = parent / "dossier"
    shutil.copytree(DOSSIER, target)
    return target


def rehash(dossier: Path, relative: str) -> str:
    path = dossier / "receipt.json"
    receipt = load(path)
    changed = dossier / relative
    receipt["outputs"][relative] = {"bytes": changed.stat().st_size, "sha256": hashlib.sha256(changed.read_bytes()).hexdigest()}
    write(path, receipt)
    return hashlib.sha256(path.read_bytes()).hexdigest()


class MissingSegmentEnvelopeTests(unittest.TestCase):
    def test_corrected_raw_templates_outcomes_and_exact_GLU_OE2_margin(self) -> None:
        analysis = load(DOSSIER / "analysis_results.json")
        self.assertEqual(analysis["totals"], {"gap_count": 3, "residue_count": 16, "heavy_atom_count": 104, "attached_hydrogen_count": 97, "atom_anchor_bound_count": 208})
        outcomes = {gap["gap_range"]: gap for gap in analysis["gaps"]}
        self.assertTrue(all(gap["classification"] == "UNKNOWN" for gap in analysis["gaps"]))
        self.assertEqual([row["heavy_atom_count"] for row in analysis["gaps"]], [40, 15, 49])
        self.assertEqual([row["attached_hydrogen_count"] for row in analysis["gaps"]], [39, 12, 46])
        corrected = outcomes["A286-287"]
        self.assertEqual(sum(row["classification"] == "CERTIFIED_SEPARATION" for row in corrected["atom_best_bounds"]), 14)
        self.assertEqual(sum(row["status"] == "CERTIFIED_SEPARATION" for row in corrected["atom_anchor_bounds"]), 23)
        oe2_c = next(row for row in corrected["atom_anchor_bounds"] if row["resseq"] == 287 and row["atom"] == "OE2" and row["direction"] == "C")
        oe2_n = next(row for row in corrected["atom_anchor_bounds"] if row["resseq"] == 287 and row["atom"] == "OE2" and row["direction"] == "N")
        self.assertEqual(oe2_c["attached_hydrogen_names"], ["HE2"])
        self.assertEqual(oe2_c["inflated_radius_angstrom"], 14.300000001)
        self.assertAlmostEqual(oe2_c["anchor_box_distance_angstrom"], 14.276166783912684, places=14)
        self.assertAlmostEqual(oe2_c["inflated_clearance_angstrom"], -0.023833217087316, places=14)
        self.assertLess(oe2_n["inflated_clearance_angstrom"], 0)
        self.assertTrue(all(row["classification"] == "UNKNOWN" and row["worst_inflated_clearance_angstrom"] is None for row in corrected["sensitivity_controls"]))
        self.assertEqual(next(row for row in outcomes["A323-329"]["residues"] if row["resseq"] == 329)["standard_attached_hydrogen_count"], 9)
        self.assertEqual(len(analysis["chemical_template_audit"]), 11)
        glu = next(row for row in analysis["chemical_template_audit"] if row["resname"] == "GLU")
        tyr = next(row for row in analysis["chemical_template_audit"] if row["resname"] == "TYR")
        self.assertEqual(glu["attached_hydrogen_by_parent"]["OE2"], ["HE2"])
        self.assertEqual(tyr["attached_hydrogen_by_parent"]["CZ"], [])
        self.assertEqual(tyr["attached_hydrogen_by_parent"]["OH"], ["HH"])
        self.assertTrue(all(row["exact_raw_named_atom_bond_and_H_inventory_match"] for row in analysis["chemical_template_audit"]))
        for gap in analysis["gaps"]:
            self.assertEqual(gap["coherent_state_combination_count"], 1)
            self.assertEqual(gap["coherent_state_classifications"][0]["coherent_state_id"], "N:blank|C:blank")
        self.assertEqual(corrected["coherent_state_classifications"][0]["uncleared_atoms"], ["A287:OE2"])
        with (DOSSIER / "atom_margins.csv").open(newline="", encoding="utf-8") as handle:
            self.assertEqual(len(list(csv.DictReader(handle))), 208)

    def test_standalone_offline_online_and_cli_exact_counts(self) -> None:
        expected = hashlib.sha256((DOSSIER / "receipt.json").read_bytes()).hexdigest()
        for mode in ["offline", "online"]:
            with self.subTest(mode=mode):
                result = verifier.verify_dossier(expected_receipt_sha256=expected, network_mode=mode)
                self.assertTrue(result["ok"])
                self.assertFalse(result["network_fetch_performed"])
                self.assertEqual([result[key] for key in ["gap_count", "residue_count", "heavy_atom_count", "attached_hydrogen_count", "atom_anchor_bound_count", "canonical_files_verified", "mutation_cases_documented", "derivative_blocker_count"]], [3, 16, 104, 97, 208, 28, 31, 19])
                self.assertEqual(result["certified_gap_count"], 0)
                self.assertTrue(all(value is None for value in result["gap_worst_inflated_clearance_angstrom"].values()))
                self.assertEqual(result["semantic_mutations_executed"], 7 if mode == "offline" else 0)
        command = [sys.executable, "-B", str(ANALYSIS / "verify_bace_missing_segment_envelope.py"), "--offline", "--receipt-sha256", expected, "--json"]
        completed = subprocess.run(command, capture_output=True, text=True, check=False)
        self.assertEqual(completed.returncode, 0, completed.stderr)
        self.assertEqual(json.loads(completed.stdout)["atom_anchor_bound_count"], 208)
        with self.assertRaisesRegex(ValueError, "receipt SHA-256 mismatch"):
            verifier.verify_dossier(expected_receipt_sha256="0" * 64)

    def test_thirty_one_mutations_and_semantic_rechecks_reproduce_committed_output(self) -> None:
        result = verifier.run_mutation_tests(REPO_ROOT)
        self.assertEqual(result, load(DOSSIER / "verification" / "mutation_results.json"))
        self.assertEqual(result["case_count"], result["passed_count"], 31)
        self.assertTrue(result["all_passed"])
        required = {"straight_graph_and_internal_peptide", "terminal_peptide_connections", "branched_graph_and_proline_ring", "both_direction_shortest_paths", "off_by_one_residue_edge", "sidechain_and_attached_H_coverage", "zero_occupancy_anchor", "mixed_altloc_anchor", "partial_or_missing_anchor", "nonfinite_anchor", "face_box_distance", "edge_box_distance", "corner_box_distance", "tangent_NaN_and_positive_margins", "disconnected_graph_UNKNOWN", "nonstandard_residue_UNKNOWN", "raw_template_acidic_and_polar_H", "derive_all_four_pairs_clear", "derive_last_pair_overwrite_detected", "derive_AA_BB_clear_AB_overlap", "derive_unmatched_altloc_evaluated", "derive_blank_one_pair_unchanged", "primary_analysis_comparison_source_mutation", "radius_tamper", "box_size_tamper", "box_center_tamper", "tolerance_tamper", "swapped_anchor_identity", "omitted_atom_UNKNOWN", "control_clearance_tamper", "other_blocker_tamper"}
        self.assertEqual({row["case"] for row in result["cases"]}, required)
        self.assertEqual(len(result["semantic_mutations"]), 7)
        self.assertTrue(all(row["semantic_error"] for row in result["semantic_mutations"]))

    def test_no_action_historical_and_derivative_blockers(self) -> None:
        manifest = load(DOSSIER / "run_manifest.json")
        receipt = load(DOSSIER / "receipt.json")
        blockers = load(DOSSIER / "blockers.json")
        self.assertEqual(blockers["derivative_blocker_count"], 19)
        self.assertEqual(len(blockers["blockers"]), 19)
        self.assertEqual(blockers["cleared_gap_blockers"], [])
        self.assertEqual(next(row for row in blockers["blockers"] if row.get("range") == "A286-287")["code"], "INTERNAL_CHAIN_GAP_NO_CONSERVATIVE_ENVELOPE")
        for document in [manifest, receipt]:
            self.assertEqual(document["model_accounting"], {"consumed_total": 10, "global_model_cap": 30, "remaining_global_cap": 20, "new_wave18_models": 0})
            self.assertEqual(document["eligible_state_count"], 0)
            self.assertEqual(document["actual_docking_run_count"], 0)
            self.assertEqual(document["candidate_promotion_count"], 0)
            self.assertFalse(document["native_segment_geometry_established"])
            self.assertFalse(document["missing_coordinates_assigned"])
            self.assertFalse(document["coordinate_transfer_invoked"])
            self.assertFalse(document["model_generation_invoked"])
            self.assertEqual(document["next_modeling_scope"], "not_authorized")
            self.assertFalse(document["acceptance"]["passed"])
        self.assertEqual(manifest["acceptance"], receipt["acceptance"])
        self.assertEqual(receipt["historical_wave13_blockers"], receipt["historical_wave17_blockers"], 19)

    def test_analysis_report_receipt_and_other_blocker_tampering(self) -> None:
        with self.subTest("control_clearance"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            path = dossier / "analysis_results.json"
            value = load(path)
            next(gap for gap in value["gaps"] if gap["gap_range"] == "A176-182")["classification"] = "DISJOINT_UNDER_ASSUMPTIONS"
            write(path, value)
            pin = rehash(dossier, "analysis_results.json")
            with self.assertRaisesRegex(ValueError, "canonical output pin mismatch"):
                verifier.verify_dossier(dossier, expected_receipt_sha256=pin)
        with self.subTest("other_blocker"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            path = dossier / "blockers.json"
            value = load(path)
            value["blockers"].pop()
            value["derivative_blocker_count"] = 17
            write(path, value)
            pin = rehash(dossier, "blockers.json")
            with self.assertRaisesRegex(ValueError, "canonical output pin mismatch"):
                verifier.verify_dossier(dossier, expected_receipt_sha256=pin)
        with self.subTest("report"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            path = dossier / "BACE_MISSING_SEGMENT_ENVELOPE.md"
            path.write_text(path.read_text() + "\nNative loop geometry was built and docking succeeded.\n", encoding="utf-8")
            pin = rehash(dossier, "BACE_MISSING_SEGMENT_ENVELOPE.md")
            with self.assertRaisesRegex(ValueError, "canonical output pin mismatch|canonical report"):
                verifier.verify_dossier(dossier, expected_receipt_sha256=pin)
        with self.subTest("receipt"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            path = dossier / "receipt.json"
            value = load(path)
            value["derivative_blocker_count"] = 18
            write(path, value)
            pin = hashlib.sha256(path.read_bytes()).hexdigest()
            with self.assertRaisesRegex(ValueError, "receipt blocker accounting drift"):
                verifier.verify_dossier(dossier, expected_receipt_sha256=pin)

    def test_derive_analysis_anchor_bound_membership_regressions(self) -> None:
        all_clear_atoms = verifier.synthetic_gap_anchor_atoms(REPO_ROOT, "A286-287", {"N": [("A", "far"), ("B", "far")], "C": [("A", "far"), ("B", "far")]})
        all_clear_analysis = verifier.derive_analysis(REPO_ROOT, atoms_override=all_clear_atoms)
        all_clear = next(gap for gap in all_clear_analysis["gaps"] if gap["gap_range"] == "A286-287")
        self.assertEqual(all_clear["classification"], "DISJOINT_UNDER_ASSUMPTIONS")
        self.assertEqual(all_clear["coherent_state_combination_count"], 4)
        self.assertEqual([(row["coherent_state_id"], row["classification"], row["cleared_atom_count"]) for row in all_clear["coherent_state_classifications"]], [("N:A|C:A", "DISJOINT_UNDER_ASSUMPTIONS", 15), ("N:A|C:B", "DISJOINT_UNDER_ASSUMPTIONS", 15), ("N:B|C:A", "DISJOINT_UNDER_ASSUMPTIONS", 15), ("N:B|C:B", "DISJOINT_UNDER_ASSUMPTIONS", 15)])
        self.assertTrue(all(len(row["coherent_pair_ids"]) == 2 for row in all_clear["atom_anchor_bounds"]))
        n_a = next(row for row in all_clear["atom_anchor_bounds"] if row["direction"] == "N" and row["anchor_hypothesis_id"] == "N:A")
        self.assertEqual(n_a["coherent_pair_ids"], ["N:A|C:A", "N:A|C:B"])
        legacy_last = {}
        for combo in verifier.build_anchor_combinations({"N": [row for row in all_clear["anchors"] if row["direction"] == "N"], "C": [row for row in all_clear["anchors"] if row["direction"] == "C"]}):
            for direction in ("N", "C"):
                legacy_last[(direction, combo[direction]["hypothesis_id"])] = combo["coherent_state_id"]
        self.assertEqual(legacy_last[("N", "N:A")], "N:A|C:B")
        self.assertNotEqual(n_a["coherent_pair_ids"], [legacy_last[("N", "N:A")]])
        cross_atoms = verifier.synthetic_gap_anchor_atoms(REPO_ROOT, "A286-287", {"N": [("A", "near"), ("B", "far")], "C": [("A", "far"), ("B", "near")]})
        cross_analysis = verifier.derive_analysis(REPO_ROOT, atoms_override=cross_atoms)
        cross = next(gap for gap in cross_analysis["gaps"] if gap["gap_range"] == "A286-287")
        states = {row["coherent_state_id"]: row for row in cross["coherent_state_classifications"]}
        self.assertEqual((states["N:A|C:A"]["classification"], states["N:A|C:A"]["cleared_atom_count"]), ("DISJOINT_UNDER_ASSUMPTIONS", 15))
        self.assertEqual((states["N:B|C:B"]["classification"], states["N:B|C:B"]["cleared_atom_count"]), ("DISJOINT_UNDER_ASSUMPTIONS", 15))
        self.assertEqual((states["N:A|C:B"]["classification"], states["N:A|C:B"]["cleared_atom_count"]), ("UNKNOWN", 0))
        self.assertEqual(cross["classification"], "UNKNOWN")
        unmatched_atoms = verifier.synthetic_gap_anchor_atoms(REPO_ROOT, "A286-287", {"N": [("A", "near")], "C": [("B", "far")]})
        unmatched_analysis = verifier.derive_analysis(REPO_ROOT, atoms_override=unmatched_atoms)
        unmatched = next(gap for gap in unmatched_analysis["gaps"] if gap["gap_range"] == "A286-287")
        self.assertEqual(unmatched["coherent_state_combination_count"], 1)
        self.assertEqual(unmatched["coherent_state_classifications"][0]["coherent_state_id"], "N:A|C:B")
        self.assertEqual(unmatched["coherent_state_classifications"][0]["cleared_atom_count"], 15)
        self.assertEqual(unmatched["classification"], "DISJOINT_UNDER_ASSUMPTIONS")
        blank = verifier.derive_analysis(REPO_ROOT)
        for gap in blank["gaps"]:
            self.assertEqual(gap["coherent_state_combination_count"], 1)
            self.assertEqual(gap["coherent_state_classifications"][0]["coherent_state_id"], "N:blank|C:blank")
            self.assertEqual(gap["classification"], "UNKNOWN")


    def test_primary_analysis_comparison_source_mutation_fails_regression(self) -> None:
        result = verifier.primary_analysis_comparison_source_mutation(DOSSIER, REPO_ROOT)
        self.assertTrue(result["passed"])
        self.assertEqual(result["case"], "primary_analysis_comparison_source_mutation")

    def test_deterministic_clean_regeneration_and_historical_immutability(self) -> None:
        protected = [driver.RAW.parent.parent.parent, driver.REALIZED_BOX.parent, driver.WAVE13, driver.WAVE17]
        before = {str(path): tree_hashes(path) for path in protected}
        with tempfile.TemporaryDirectory(prefix="wave18-clean-") as tmp:
            out = Path(tmp) / "dossier"
            env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONNOUSERSITE="1", PYTHONPATH="")
            for mode in ["--execute", "--finalize"]:
                completed = subprocess.run([sys.executable, "-B", "-S", str(ANALYSIS / "run_bace_missing_segment_envelope.py"), mode, "--out", str(out)], cwd=tmp, env=env, capture_output=True, text=True, check=False)
                self.assertEqual(completed.returncode, 0, completed.stderr)
            self.assertEqual(tree_hashes(out), tree_hashes(DOSSIER))
        self.assertEqual(before, {str(path): tree_hashes(path) for path in protected})

    def test_exact_committed_archive_relocated_cli_is_byte_identical(self) -> None:
        expected = hashlib.sha256((DOSSIER / "receipt.json").read_bytes()).hexdigest()
        archive = subprocess.run(["git", "archive", "--format=tar", "HEAD"], cwd=REPO_ROOT, stdout=subprocess.PIPE, check=True).stdout
        with tempfile.TemporaryDirectory(prefix="wave18-relocated-archive-") as tmp:
            moved = Path(tmp) / "checkout"
            moved.mkdir()
            with tarfile.open(fileobj=io.BytesIO(archive), mode="r:") as handle:
                committed = [member.name for member in handle.getmembers() if member.isfile()]
                handle.extractall(moved, filter="data")
            moved_dossier = moved / DOSSIER.relative_to(REPO_ROOT)
            command = [sys.executable, "-B", str(moved / "analysis" / "verify_bace_missing_segment_envelope.py"), "--repo-root", str(moved), "--dossier", str(moved_dossier), "--offline", "--receipt-sha256", expected, "--json"]
            before = tree_hashes(moved)
            completed = subprocess.run(command, cwd=tmp, env=dict(os.environ, PYTHONPATH="", PYTHONNOUSERSITE="1"), capture_output=True, text=True, check=False)
            self.assertEqual(completed.returncode, 0, completed.stderr)
            self.assertEqual(completed.stderr, "")
            self.assertNotIn(str(REPO_ROOT), completed.stdout)
            result = json.loads(completed.stdout)
            self.assertEqual((result["repo_root"], result["dossier_root"]), (str(moved), str(moved_dossier)))
            self.assertEqual([result[key] for key in ["gap_count", "residue_count", "heavy_atom_count", "attached_hydrogen_count", "atom_anchor_bound_count", "canonical_files_verified", "mutation_cases_documented", "derivative_blocker_count"]], [3, 16, 104, 97, 208, 28, 31, 19])
            protected = [DOSSIER.relative_to(REPO_ROOT), driver.RAW.parent.parent.parent.relative_to(REPO_ROOT), driver.REALIZED_BOX.parent.relative_to(REPO_ROOT), driver.WAVE13.relative_to(REPO_ROOT), driver.WAVE17.relative_to(REPO_ROOT), Path("analysis/run_bace_missing_segment_envelope.py"), Path("analysis/verify_bace_missing_segment_envelope.py"), Path("analysis/test_bace_missing_segment_envelope.py"), Path("analysis/verify_wave_receipts.py"), Path("analysis/test_verify_wave_receipts.py"), Path("README.md"), Path("analysis/README.md"), Path(".github/workflows/bace-missing-segment-envelope.yml")]
            for relative in protected:
                for name in committed:
                    candidate = Path(name)
                    if candidate == relative or candidate.is_relative_to(relative):
                        self.assertEqual((REPO_ROOT / candidate).read_bytes(), (moved / candidate).read_bytes(), name)
            self.assertEqual(before, tree_hashes(moved))

    def test_ci_and_additive_unified_lane_preserve_14_85_21(self) -> None:
        expected = hashlib.sha256((DOSSIER / "receipt.json").read_bytes()).hexdigest()
        text = WORKFLOW.read_text(encoding="utf-8")
        self.assertIn(f"branches: [main, {verifier.BRANCH}]", text)
        self.assertEqual(text.count("run: python -m pip install numpy rdkit"), 1)
        self.assertEqual(text.count('run: python -B -c "import rdkit; from rdkit import Chem; from rdkit.Chem import inchi; print(rdkit.__version__)"'), 1)
        self.assertEqual(text.count(f"verify_bace_missing_segment_envelope.py --offline --receipt-sha256 {expected} --json"), 1)
        result = unified.verify_all_wave_receipts(check_explorer=True)
        self.assertTrue(result["ok"], msg=result["errors"])
        self.assertEqual((result["runs_verified"], result["outputs_verified"], result["tracked_input_pins_verified"]), (14, 85, 21))
        lane = result["additive_wave18_missing_segment_envelope"]
        self.assertTrue(lane["ok"], msg=lane["errors"])
        self.assertEqual(len(lane["dossiers"]), 1)
        self.assertTrue(lane["dossiers"][0]["verifier_ok"])


if __name__ == "__main__":
    unittest.main()
