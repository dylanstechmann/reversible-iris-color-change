"""Focused scientific, receipt, relocation and mutation tests for Wave 17."""
from __future__ import annotations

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
import run_bace2_donor_census as driver
import verify_bace2_donor_census as verifier
import verify_wave_receipts as unified

DOSSIER = REPO_ROOT / "analysis" / "bace2-donor-census-run-2026-12-18"
RAW = REPO_ROOT / "analysis" / "bace2-donor-census-raw-2026-12-18"
WORKFLOW = REPO_ROOT / ".github" / "workflows" / "bace2-donor-census.yml"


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
    receipt_path = dossier / "receipt.json"
    receipt = load(receipt_path)
    path = dossier / relative
    receipt["outputs"][relative] = {"bytes": path.stat().st_size, "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
    write(receipt_path, receipt)
    return hashlib.sha256(receipt_path.read_bytes()).hexdigest()


def chain_row(region: str, pdb: str, chain: str) -> dict[str, str]:
    with (DOSSIER / "chain_census.csv").open(newline="", encoding="utf-8") as handle:
        return next(row for row in csv.DictReader(handle) if (row["region_id"], row["pdb_id"], row["chain"]) == (region, pdb, chain))


class Bace2DonorCensusTests(unittest.TestCase):
    def test_offline_standalone_and_cli_exact_counts(self) -> None:
        expected = hashlib.sha256((DOSSIER / "receipt.json").read_bytes()).hexdigest()
        result = verifier.verify_dossier(expected_receipt_sha256=expected, network_mode="offline")
        self.assertTrue(result["ok"])
        self.assertEqual([result[key] for key in ["entries_reparsed", "receptor_chains_recomputed", "chain_region_records_verified", "target_chain_residues_recomputed", "combined_experimental_Q9Y5Z0_entities"]], [11, 20, 60, 440, 19])
        self.assertEqual([result[key] for key in ["previous_A175_A183_files_verified", "two_region_additive_files_verified", "original_raw_evidence_files_verified_including_manifests", "additive_rereview_correction_files", "raw_evidence_files_verified_including_manifests", "canonical_files_verified", "canonical_residue_B_extrema_records_verified", "mutation_cases_documented"]], [60, 39, 101, 4, 105, 18, 440, 13])
        self.assertEqual([result[key] for key in ["models_consumed_total", "model_cap", "models_remaining", "generated_models", "eligible_states", "docking_runs", "candidate_promotions"]], [10, 30, 20, 0, 0, 0, 0])
        command = [sys.executable, "-B", str(ANALYSIS / "verify_bace2_donor_census.py"), "--offline", "--receipt-sha256", expected, "--json"]
        completed = subprocess.run(command, capture_output=True, text=True, check=False)
        self.assertEqual(completed.returncode, 0, completed.stderr)
        self.assertEqual(json.loads(completed.stdout)["target_chain_residues_recomputed"], 440)
        missing = subprocess.run([sys.executable, "-B", str(ANALYSIS / "verify_bace2_donor_census.py"), "--offline", "--json"], capture_output=True, text=True, check=False)
        self.assertNotEqual(missing.returncode, 0)
        with self.assertRaisesRegex(ValueError, "receipt SHA-256 mismatch"):
            verifier.verify_dossier(expected_receipt_sha256="0" * 64)

    def test_exact_three_region_scientific_partitions(self) -> None:
        self.assertEqual(chain_row("A175_A183_GSGT", "6UJ0", "A")["core_complete_residues"], "[176,177,178]")
        self.assertEqual(chain_row("A175_A183_GSGT", "6UJ0", "B")["core_complete_residues"], "[176,177]")
        self.assertEqual(chain_row("A175_A183_GSGT", "6UJ1", "A")["core_complete_residues"], "[176,181,182]")
        self.assertEqual(chain_row("A285_A288_NSET", "6UJ0", "A")["full_including_flanks_complete"], "False")
        self.assertEqual(chain_row("A285_A288_NSET", "6UJ0", "B")["full_including_flanks_complete"], "True")
        self.assertEqual(chain_row("A285_A288_NSET", "6UJ1", "B")["classification"], "fragment_only")
        self.assertEqual(chain_row("A322_A330_MMGAGLNYE", "2EWY", "D")["core_complete_residues"], "[323,324,325,326,327,328,329]")
        with (DOSSIER / "residue_census.csv").open(newline="", encoding="utf-8") as handle:
            residues = list(csv.DictReader(handle))
        self.assertEqual(len(residues), 440)
        n285 = next(row for row in residues if row["region_id"] == "A285_A288_NSET" and row["pdb_id"] == "6UJ0" and row["chain"] == "A" and row["target_auth_seq"] == "285")
        self.assertEqual(n285["deposited_heavy_record_count"], "0")
        self.assertEqual(n285["complete_states"], "[]")
        summary = load(DOSSIER / "census_summary.json")
        self.assertEqual(summary["region_residue_counts"], {"A175_A183_GSGT": 180, "A285_A288_NSET": 80, "A322_A330_MMGAGLNYE": 180})
        self.assertTrue(summary["G179_S180_unobserved_in_all_20_new_chains"])
        self.assertEqual(summary["NSET_full_including_flanks_complete_count"], 11)
        self.assertEqual(summary["MMGAGLNYE_full_including_flanks_complete_count"], 6)

    def test_raw_provenance_sequences_revisions_and_19_entity_boundary(self) -> None:
        source = load(DOSSIER / "source_provenance.json")
        self.assertEqual(set(source["structures"]), set(verifier.PDBS))
        for pdb, row in source["structures"].items():
            raw = RAW / "sources" / f"{pdb}.cif"
            self.assertEqual(row["download"]["requested_url"], f"https://files.rcsb.org/download/{pdb}.cif")
            self.assertEqual(row["download"]["effective_url"], row["download"]["requested_url"])
            self.assertEqual(row["download"]["redirect_count"], 0)
            self.assertEqual(row["download"]["raw_mmcif_bytes"], raw.stat().st_size)
            self.assertEqual(row["download"]["raw_mmcif_sha256"], hashlib.sha256(raw.read_bytes()).hexdigest())
            self.assertTrue(row["download"]["retrieved_at_utc"].endswith("Z"))
            self.assertEqual(row["current_revision"], row["revision_history"][-1])
            self.assertEqual(row["coordinate_model_reviewed"], 1)
            self.assertFalse(row["coordinates_modeled"])
        self.assertEqual(source["raw_acquisition"]["failed"], 0)
        entities = load(DOSSIER / "experimental_entity_census.json")
        self.assertEqual(entities["combined_experimental_entity_count"], 19)
        self.assertEqual(len(entities["experimental_entries"]), 19)
        self.assertEqual(sum(row["evidence_class"] == "new_experimental_raw_analysis" for row in entities["experimental_entries"]), 11)
        self.assertEqual(sum(row["evidence_class"] == "prior_independently_pinned_experimental_not_reanalyzed" for row in entities["experimental_entries"]), 8)
        predicted = entities["predicted_not_experimental"][0]
        self.assertEqual((predicted["model_id"], predicted["version"], predicted["classification"]), ("AF-Q9Y5Z0-F1", 6, "predicted_not_experimental"))
        self.assertFalse(predicted["donor"] or predicted["coordinates_included"] or predicted["counted_in_19_experimental_entities"])
        raw_verification = load(DOSSIER / "verification" / "independent_verification.json")
        self.assertEqual(raw_verification["previous_A175_A183_files_verified"], 60)
        self.assertEqual(raw_verification["two_region_additive_files_verified"], 39)
        self.assertEqual(raw_verification["original_raw_evidence_files_verified_including_manifests"], 101)
        self.assertEqual(raw_verification["additive_rereview_correction_files"], 4)
        self.assertEqual(raw_verification["raw_evidence_files_verified_including_manifests"], 105)
        self.assertEqual(raw_verification["raw_residue_B_extrema_records_verified"], 440)
        self.assertTrue(raw_verification["raw_per_state_B_extrema_and_positive_occupancy_means_verified"])

    def test_no_actions_cap_blockers_and_redocking_gates(self) -> None:
        manifest = load(DOSSIER / "run_manifest.json")
        receipt = load(DOSSIER / "receipt.json")
        for document in [manifest, receipt]:
            self.assertEqual(document["model_accounting"], {"consumed_total": 10, "global_model_cap": 30, "remaining_global_cap": 20, "new_wave17_models": 0})
            self.assertEqual(document["eligible_state_count"], 0)
            self.assertEqual(document["actual_docking_run_count"], 0)
            self.assertEqual(document["candidate_promotion_count"], 0)
            self.assertEqual(document["next_modeling_scope"], "not_authorized")
        self.assertEqual(manifest["acceptance"], receipt["redocking_gates"])
        self.assertFalse(manifest["acceptance"]["passed"])
        self.assertEqual(manifest["acceptance"]["every_seed"], [20261215, 20261216, 20261217, 20261218])
        blockers = load(DOSSIER / "blockers.json")
        self.assertEqual(blockers["wave13_blockers_total"], blockers["wave13_blockers_remaining"], 19)
        self.assertEqual(len(blockers["wave13_blockers"]), 19)
        self.assertIn("INTERNAL_CHAIN_GAP_NO_CONSERVATIVE_ENVELOPE", blockers["local_donor_coordinates_do_not_clear"])
        self.assertFalse(manifest["INTERNAL_CHAIN_GAP_NO_CONSERVATIVE_ENVELOPE_cleared"])

    def test_thirteen_mutation_cases_reproduce_committed_output(self) -> None:
        result = verifier.run_mutation_tests(RAW, REPO_ROOT)
        self.assertEqual(result, load(DOSSIER / "verification" / "mutation_results.json"))
        self.assertEqual(result["case_count"], result["passed_count"], 13)
        self.assertTrue(result["all_passed"])
        self.assertEqual(set(result["required_mutation_coverage"]), {"swapped_residues", "missing_atoms", "zero_occupancy", "altloc_union", "wrong_mapping", "source_hash_change", "raw_source_byte_change", "omitted_chain", "stale_receipt", "contradictory_receipt", "report_tampering", "raw_artifact_deletion", "B_extrema_only_with_internal_rehash"})
        self.assertTrue(next(row for row in result["cases"] if row["case"] == "B_extrema_only_with_internal_rehash")["detected"])

    def test_report_manifest_receipt_and_output_tampering_fail_closed(self) -> None:
        with self.subTest("report"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            report = dossier / "BACE2_DONOR_CENSUS.md"
            report.write_text(report.read_text() + "\nDocking succeeded and a candidate was promoted.\n", encoding="utf-8")
            pin = rehash(dossier, "BACE2_DONOR_CENSUS.md")
            with self.assertRaisesRegex(ValueError, "canonical output pin mismatch|canonical report"):
                verifier.verify_dossier(dossier, expected_receipt_sha256=pin)
        with self.subTest("manifest"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            path = dossier / "run_manifest.json"
            value = load(path)
            value["eligible_state_count"] = 1
            write(path, value)
            pin = rehash(dossier, "run_manifest.json")
            with self.assertRaisesRegex(ValueError, "canonical output pin mismatch"):
                verifier.verify_dossier(dossier, expected_receipt_sha256=pin)
        with self.subTest("contradictory_receipt"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            path = dossier / "receipt.json"
            value = load(path)
            value["model_accounting"]["remaining_global_cap"] = 0
            write(path, value)
            pin = hashlib.sha256(path.read_bytes()).hexdigest()
            with self.assertRaisesRegex(ValueError, "receipt count/cap/claim accounting drift"):
                verifier.verify_dossier(dossier, expected_receipt_sha256=pin)

    def test_all_canonical_B_extrema_match_fresh_raw_atoms_and_supersession(self) -> None:
        fresh = verifier.fresh_residue_extrema(RAW)
        self.assertEqual(len(fresh), 440)
        verifier.verify_canonical_csv_extrema(DOSSIER, fresh)
        correction = load(RAW / "corrections" / "b-extrema-rereview-2026-12-18.json")
        self.assertFalse(correction["raw_mmcif_changed"] or correction["scientific_ledger_values_changed"])
        for relative, record in correction["superseded_verifiers"].items():
            original = RAW / record["superseded_path"]
            self.assertEqual(hashlib.sha256(original.read_bytes()).hexdigest(), record["original_sha256"])
            self.assertEqual(hashlib.sha256((RAW / relative).read_bytes()).hexdigest(), record["current_sha256"])
        for relative, record in correction["preserved_scientific_ledgers"].items():
            path = RAW / relative
            self.assertEqual((path.stat().st_size, hashlib.sha256(path.read_bytes()).hexdigest()), (record["bytes"], record["sha256"]))

    def test_deterministic_clean_regeneration_and_history_immutability(self) -> None:
        protected = [driver.WAVE11, driver.WAVE12, driver.WAVE13, driver.WAVE14, driver.WAVE15, driver.WAVE15_RAW, driver.WAVE16, driver.WAVE16_RAW, RAW]
        before = {str(path): tree_hashes(path) for path in protected}
        with tempfile.TemporaryDirectory(prefix="wave17-clean-") as tmp:
            out = Path(tmp) / "dossier"
            env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONNOUSERSITE="1", PYTHONPATH="")
            for mode in ["--execute", "--finalize"]:
                completed = subprocess.run([sys.executable, "-B", "-S", str(ANALYSIS / "run_bace2_donor_census.py"), mode, "--out", str(out)], cwd=tmp, env=env, capture_output=True, text=True, check=False)
                self.assertEqual(completed.returncode, 0, completed.stderr)
            self.assertEqual(tree_hashes(out), tree_hashes(DOSSIER))
        self.assertEqual(before, {str(path): tree_hashes(path) for path in protected})

    def test_exact_committed_archive_relocated_cli_is_byte_identical(self) -> None:
        expected = hashlib.sha256((DOSSIER / "receipt.json").read_bytes()).hexdigest()
        archive = subprocess.run(["git", "archive", "--format=tar", "HEAD"], cwd=REPO_ROOT, stdout=subprocess.PIPE, check=True).stdout
        with tempfile.TemporaryDirectory(prefix="wave17-relocated-archive-") as tmp:
            moved = Path(tmp) / "checkout"
            moved.mkdir()
            with tarfile.open(fileobj=io.BytesIO(archive), mode="r:") as handle:
                handle.extractall(moved, filter="data")
            moved_raw = moved / RAW.relative_to(REPO_ROOT)
            moved_dossier = moved / DOSSIER.relative_to(REPO_ROOT)
            command = [sys.executable, "-B", str(moved / "analysis" / "verify_bace2_donor_census.py"), "--repo-root", str(moved), "--dossier", str(moved_dossier), "--raw", str(moved_raw), "--offline", "--receipt-sha256", expected, "--json"]
            before = tree_hashes(moved)
            completed = subprocess.run(command, cwd=tmp, env=dict(os.environ, PYTHONPATH="", PYTHONNOUSERSITE="1"), capture_output=True, text=True, check=False)
            self.assertEqual(completed.returncode, 0, completed.stderr)
            self.assertEqual(completed.stderr, "")
            self.assertNotIn(str(REPO_ROOT), completed.stdout)
            result = json.loads(completed.stdout)
            self.assertEqual((result["repo_root"], result["dossier_root"], result["raw_root"]), (str(moved), str(moved_dossier), str(moved_raw)))
            self.assertEqual([result[key] for key in ["entries_reparsed", "receptor_chains_recomputed", "chain_region_records_verified", "target_chain_residues_recomputed", "combined_experimental_Q9Y5Z0_entities", "raw_evidence_files_verified_including_manifests", "canonical_files_verified", "canonical_residue_B_extrema_records_verified", "mutation_cases_documented"]], [11, 20, 60, 440, 19, 105, 18, 440, 13])
            protected = [DOSSIER.relative_to(REPO_ROOT), RAW.relative_to(REPO_ROOT), Path("analysis/run_bace2_donor_census.py"), Path("analysis/verify_bace2_donor_census.py"), Path("analysis/test_bace2_donor_census.py"), Path("analysis/verify_wave_receipts.py"), Path("analysis/test_verify_wave_receipts.py"), Path("README.md"), Path("analysis/README.md"), Path(".github/workflows/bace2-donor-census.yml")]
            protected.extend(Path(path) for path in verifier.PRIOR_TREES.values())
            for relative in protected:
                self.assertEqual(tree_hashes(REPO_ROOT / relative), tree_hashes(moved / relative), relative.as_posix())
            self.assertEqual(before, tree_hashes(moved))

    def test_ci_and_additive_unified_lane_preserve_14_85_21(self) -> None:
        expected = hashlib.sha256((DOSSIER / "receipt.json").read_bytes()).hexdigest()
        text = WORKFLOW.read_text(encoding="utf-8")
        self.assertIn(f"branches: [main, {verifier.BRANCH}]", text)
        self.assertEqual(text.count("run: python -m pip install numpy rdkit"), 1)
        self.assertEqual(text.count('run: python -B -c "import rdkit; from rdkit import Chem; from rdkit.Chem import inchi; print(rdkit.__version__)"'), 1)
        self.assertLess(text.index("run: python -m pip install numpy rdkit"), text.index("test_bace2_donor_census.py"))
        self.assertEqual(text.count(f"verify_bace2_donor_census.py --offline --receipt-sha256 {expected} --json"), 1)
        self.assertIn("test_bace2_donor_census.py", text)
        result = unified.verify_all_wave_receipts(check_explorer=True)
        self.assertTrue(result["ok"], msg=result["errors"])
        self.assertEqual((result["runs_verified"], result["outputs_verified"], result["tracked_input_pins_verified"]), (14, 85, 21))
        lane = result["additive_wave17_donor_census"]
        self.assertTrue(lane["ok"], msg=lane["errors"])
        self.assertEqual(len(lane["dossiers"]), 1)
        self.assertTrue(lane["dossiers"][0]["verifier_ok"])


if __name__ == "__main__":
    unittest.main()
