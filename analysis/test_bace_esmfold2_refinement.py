"""Focused adversarial tests for the additive Wave 16 bounded refinement dossier."""
from __future__ import annotations

import contextlib
import copy
import hashlib
import io
import json
import os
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
import run_bace_esmfold2_refinement as driver
import verify_bace_esmfold2_refinement as verifier

RAW = REPO_ROOT / "analysis" / "bace-esmfold2-refinement-raw-2026-12-17"
DOSSIER = REPO_ROOT / "analysis" / "bace-esmfold2-refinement-run-2026-12-17"
WORKFLOW = REPO_ROOT / ".github" / "workflows" / "bace-esmfold2-refinement.yml"


def load(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def write(path: Path, payload) -> None:
    path.write_text(json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def meta(path: Path) -> dict:
    return {"bytes": path.stat().st_size, "sha256": sha(path)}


def copy_dossier(parent: Path) -> Path:
    target = parent / "dossier"
    shutil.copytree(DOSSIER, target)
    for path in target.rglob("*"):
        if path.is_file():
            path.chmod(path.stat().st_mode | 0o200)
    return target


def copy_raw(parent: Path) -> Path:
    target = parent / "raw"
    shutil.copytree(RAW, target)
    for path in target.rglob("*"):
        if path.is_file():
            path.chmod(path.stat().st_mode | 0o200)
    return target


def rehash_output(dossier: Path, relative: str) -> None:
    receipt_path = dossier / "receipt.json"
    receipt = load(receipt_path)
    receipt["outputs"][relative] = meta(dossier / relative)
    write(receipt_path, receipt)


def mutate_doc(dossier: Path, relative: str, mutator) -> str:
    path = dossier / relative
    payload = load(path)
    result = mutator(payload)
    if result is not None:
        payload = result
    write(path, payload)
    rehash_output(dossier, relative)
    return sha(dossier / "receipt.json")


def mutate_receipt(dossier: Path, mutator) -> str:
    path = dossier / "receipt.json"
    receipt = load(path)
    mutator(receipt)
    write(path, receipt)
    return sha(path)


def verify_structural(dossier: Path, raw_dir: Path = RAW):
    with mock.patch.object(verifier, "verify_workflow_receipt_pin", lambda expected: None):
        return verifier.verify_dossier(dossier=dossier, raw_dir=raw_dir,
                                       expected_receipt_sha256=sha(dossier / "receipt.json"))


class RefinementDossierTests(unittest.TestCase):
    def test_repository_dossier_verifies_with_rdkit(self):
        self.assertTrue(verifier.rdkit_ready(), "RDKit must be importable for Wave 16 refinement tests")
        receipt_sha = sha(DOSSIER / "receipt.json")
        result = verifier.verify_dossier(dossier=DOSSIER, raw_dir=RAW, expected_receipt_sha256=receipt_sha)
        self.assertEqual(result["receipt_sha256"], receipt_sha)
        self.assertEqual(result["raw_file_count"], 176)
        self.assertEqual(result["categories"], verifier.CATEGORIES)
        self.assertEqual(len(result["categories"]), 15)
        self.assertTrue(result["rdkit_used"])
        receipt = load(DOSSIER / "receipt.json")
        self.assertEqual(receipt["cap_accounting"]["consumed_total"], 10)
        self.assertEqual(receipt["cap_accounting"]["remaining_global_cap"], 20)
        self.assertEqual(receipt["wave13_blockers_resolved_count"], 0)
        self.assertFalse(receipt["docking_eligible"])
        self.assertEqual(receipt["eligible_states"], 0)
        self.assertFalse(receipt["docking_executed"])
        self.assertFalse(receipt["candidate_promotion_allowed"])
        self.assertFalse(receipt["synthetic_criterion_owner_approved"])

    def test_workflow_has_literal_receipt_hash_and_rdkit(self):
        receipt_sha = sha(DOSSIER / "receipt.json")
        text = WORKFLOW.read_text(encoding="utf-8")
        self.assertIn(f"--receipt-sha256 {receipt_sha}", text)
        self.assertIn("verify_bace_esmfold2_refinement.py", text)
        self.assertIn("test_bace_esmfold2_refinement", text)
        self.assertIn("verify_wave_receipts.py", text)
        self.assertIn("test_verify_wave_receipts", text)
        self.assertIn("numpy rdkit", text)
        self.assertIn("rdkit", text.lower())

    def test_rdkit_recomputation_is_mandatory(self):
        with mock.patch.object(verifier, "rdkit_ready", return_value=False):
            with self.assertRaises(ValueError):
                verify_structural(DOSSIER)

    def test_failed_slot_admission_retries_cap_and_model_counts(self):
        def add_failed(receipt):
            receipt["inputs"].append({"slot_id": "7D2V_seed20261220", "pdb_id": "7D2V"})
        def retries(receipt):
            receipt["settings"]["retries_allowed"] = True
        def cap(receipt):
            receipt["cap_accounting"]["consumed_total"] = 11
        def remove_model(receipt):
            receipt["refinement_results"]["slots"].pop("7D2V_seed20261221")
        def extra_slot(slot_inv):
            slot_inv["slots"]["7D2V_seed20261220"] = copy.deepcopy(slot_inv["slots"]["7D2V_seed20261221"])
        def drop_paired(paired):
            paired["slots"].pop("7D5B_seed20261221")
        def dup_ledger(ledger):
            lst = ledger["slots"]["7D2V_seed20261221"]["output_atoms"]
            lst.append(copy.deepcopy(lst[0]))
        cases = [
            ("failed_slot_admitted", None, add_failed),
            ("retries_allowed", None, retries),
            ("cap_consumed", None, cap),
            ("missing_model_receipt", None, remove_model),
            ("extra_model_slot_inventory", "slot_inventory.json", extra_slot),
            ("missing_model_paired", "paired_validation.json", drop_paired),
            ("duplicate_model_atom", "atom_origin_ledger.json", dup_ledger),
        ]
        for name, rel, mutator in cases:
            with self.subTest(name=name), tempfile.TemporaryDirectory() as td:
                d = copy_dossier(Path(td))
                if rel is None:
                    mutate_receipt(d, mutator)
                else:
                    mutate_doc(d, rel, mutator)
                with self.assertRaises(ValueError):
                    verify_structural(d)

    def test_all_15_validation_categories_mutation(self):
        def mutate_cat(slot, cat, mutate):
            def fn(paired):
                mutate(paired["slots"][slot]["categories"][cat]["refined"])
            return fn
        mutations = {
            "topology": mutate_cat("7D2V_seed20261221", "topology", lambda x: x.__setitem__("sequence_exact", False)),
            "continuity": mutate_cat("7D2V_seed20261221", "continuity", lambda x: x.__setitem__("peptide_bonds_complete", False)),
            "closure": mutate_cat("7D2V_seed20261221", "closure", lambda x: x.__setitem__("all_unresolved_ranges_closed", False)),
            "anchors": mutate_cat("7D2V_seed20261221", "anchors", lambda x: x.__setitem__("all_anchor_residues_present", False)),
            "bonds": mutate_cat("7D2V_seed20261221", "bonds", lambda x: x.__setitem__("num_outliers", x["num_outliers"] + 1)),
            "angles": mutate_cat("7D2V_seed20261221", "angles", lambda x: x.__setitem__("num_outliers", x["num_outliers"] + 1)),
            "chirality": mutate_cat("7D2V_seed20261221", "chirality", lambda x: x["chiral_validation"].__setitem__("num_outliers", x["chiral_validation"]["num_outliers"] + 1)),
            "cis_trans_omega": mutate_cat("7D2V_seed20261221", "cis_trans_omega", lambda x: x["omegalyze"].__setitem__("num_cis_general", x["omegalyze"]["num_cis_general"] + 1)),
            "ramachandran": mutate_cat("7D2V_seed20261221", "ramachandran", lambda x: x["ramalyze"].__setitem__("num_outliers", x["ramalyze"]["num_outliers"] + 1)),
            "rotamer": mutate_cat("7D2V_seed20261221", "rotamer", lambda x: x["rotalyze"].__setitem__("num_outliers", x["rotalyze"]["num_outliers"] + 1)),
            "cbeta": mutate_cat("7D2V_seed20261221", "cbeta", lambda x: x["cbetadev"].__setitem__("num_outliers", x["cbetadev"]["num_outliers"] + 1)),
            "all_atom_clashes": mutate_cat("7D2V_seed20261221", "all_atom_clashes", lambda x: x["clashscore2"].__setitem__("num_clashes", x["clashscore2"]["num_clashes"] + 1)),
            "ligand": mutate_cat("7D2V_seed20261221", "ligand", lambda x: x["rdkit"].__setitem__("isomeric_inchikey", "BAD")),
            "water": mutate_cat("7D2V_seed20261221", "water", lambda x: x.__setitem__("water_atom_count", 1)),
            "observed_predicted_displacement": mutate_cat("7D2V_seed20261221", "observed_predicted_displacement",
                                                         lambda x: x["deposited_alignment"].__setitem__("receptor_ca_kabsch_rmsd_angstrom",
                                                                                                        x["deposited_alignment"]["receptor_ca_kabsch_rmsd_angstrom"] + 0.1)),
        }
        self.assertEqual(set(mutations), set(verifier.CATEGORIES))
        for cat, mutator in mutations.items():
            with self.subTest(category=cat), tempfile.TemporaryDirectory() as td:
                d = copy_dossier(Path(td))
                self.assertNotEqual(mutate_doc(d, "paired_validation.json", mutator), "")
                with self.assertRaises(ValueError):
                    verify_structural(d)

    def test_atom_origin_drift_and_hydrogen_oxt(self):
        def mutate_origin(ledger):
            ledger["slots"]["7D2V_seed20261221"]["output_atoms"][0]["output_origin"] = "predicted_hypothesis"
        def mutate_source(ledger):
            ledger["slots"]["7D2V_seed20261221"]["output_atoms"][0]["source_origin"] = "observed_deposited"
        def mutate_h(ledger):
            ledger["slots"]["7D2V_seed20261221"]["hydrogen_groups"][0]["origin"] = "relaxed"
        def mutate_oxt(ledger):
            ledger["slots"]["7D2V_seed20261221"]["terminal_oxt_excluded_from_refined_cif"] = False
        def mutate_disp(ledger):
            ledger["slots"]["7D2V_seed20261221"]["output_atoms"][0]["displacement_angstrom"] += 0.01
        for name, fn in [("output_origin", mutate_origin), ("source_origin", mutate_source),
                         ("hydrogen_origin", mutate_h), ("oxt_flag", mutate_oxt), ("displacement", mutate_disp)]:
            with self.subTest(name=name), tempfile.TemporaryDirectory() as td:
                d = copy_dossier(Path(td))
                mutate_doc(d, "atom_origin_ledger.json", fn)
                with self.assertRaises(ValueError):
                    verify_structural(d)

    def test_ligand_identity_chirality_and_outlier_hiding(self):
        def mutate_inchikey(paired):
            paired["slots"]["7D2V_seed20261221"]["categories"]["ligand"]["refined"]["rdkit"]["isomeric_inchikey"] = "X"
        def mutate_chirality(paired):
            paired["slots"]["7D2V_seed20261221"]["categories"]["ligand"]["refined"]["chirality_all_centers_match_geostd"] = False
        def mutate_outlier_count(paired):
            paired["slots"]["7D2V_seed20261221"]["categories"]["ligand"]["refined"]["cctbx_ligand_outlier_counts"]["bonds"] += 1
        def mutate_outlier_value(paired):
            paired["slots"]["7D2V_seed20261221"]["categories"]["ligand"]["refined"]["bonds_over_4esd"] += 1
        for name, fn in [("inchikey", mutate_inchikey), ("chirality", mutate_chirality),
                         ("outlier_count_hiding", mutate_outlier_count), ("outlier_value_hiding", mutate_outlier_value)]:
            with self.subTest(name=name), tempfile.TemporaryDirectory() as td:
                d = copy_dossier(Path(td))
                mutate_doc(d, "paired_validation.json", fn)
                with self.assertRaises(ValueError):
                    verify_structural(d)

    def test_docking_gates_blockers_claim_flags(self):
        def flag_true(receipt):
            receipt["claim_flags"]["docking_eligible"] = True
        def tops_true(receipt):
            receipt["docking_eligible"] = True
        def gate_seed(receipt):
            receipt["unchanged_redocking_gates"]["every_seed"] = [20261215, 20261216, 20261217, 20261218, 20261219]
        def blocker_resolved(receipt):
            receipt["wave13_blockers_retained"][0]["resolved_by_wave16_refinement"] = True
        def blocker_removed(receipt):
            receipt["wave13_blockers_retained"].pop()
        def synthetic(receipt):
            receipt["synthetic_criterion_owner_approved"] = True
        for name, fn in [("flag_true", flag_true), ("tops_true", tops_true), ("gate_seed", gate_seed),
                         ("blocker_resolved", blocker_resolved), ("blocker_removed", blocker_removed),
                         ("synthetic", synthetic)]:
            with self.subTest(name=name), tempfile.TemporaryDirectory() as td:
                d = copy_dossier(Path(td))
                mutate_receipt(d, fn)
                with self.assertRaises(ValueError):
                    verify_structural(d)

    def test_validator_version_pin_and_contract_sha_drift(self):
        def env_drift(source):
            source["environment"]["pyrosetta"]["version"] = "2026.99"
        def protocol_drift(source):
            source["protocol"]["minimizer"]["max_iter"] = 100
        def receipt_contract(receipt):
            receipt["contract_sha256"] = "0" * 64
        def source_pin(receipt):
            receipt["analysis_sources"]["analysis/run_bace_esmfold2_refinement.py"]["sha256"] = "1" * 64
        for name, rel, fn in [
            ("environment_version", "source_provenance.json", env_drift),
            ("protocol_max_iter", "source_provenance.json", protocol_drift),
        ]:
            with self.subTest(name=name), tempfile.TemporaryDirectory() as td:
                d = copy_dossier(Path(td))
                mutate_doc(d, rel, fn)
                with self.assertRaises(ValueError):
                    verify_structural(d)
        for name, fn in [("contract_sha", receipt_contract), ("analysis_source_pin", source_pin)]:
            with self.subTest(name=name), tempfile.TemporaryDirectory() as td:
                d = copy_dossier(Path(td))
                mutate_receipt(d, fn)
                with self.assertRaises(ValueError):
                    verify_structural(d)

    def test_historical_preservation_drift(self):
        def wave15_tree(hist):
            hist["wave15_esmfold2_run"]["tree_sha256"] = "0" * 64
        def blocker_count(hist):
            hist["wave13_blocker_count"] = 18
        def unified(hist):
            hist["unified_wave_accounting"]["historical_runs"] = 15
        for name, fn in [("wave15_tree", wave15_tree), ("blocker_count", blocker_count), ("unified", unified)]:
            with self.subTest(name=name), tempfile.TemporaryDirectory() as td:
                d = copy_dossier(Path(td))
                mutate_doc(d, "historical_preservation.json", fn)
                with self.assertRaises(ValueError):
                    verify_structural(d)

    def test_raw_pin_drift_and_extra_or_missing_output_safety(self):
        with tempfile.TemporaryDirectory() as td:
            raw = copy_raw(Path(td))
            p = raw / "provenance/inputs.json"
            p.write_text(p.read_text().replace("2026-12-17", "2026-12-18", 1), encoding="utf-8")
            with self.assertRaises(ValueError):
                verify_structural(DOSSIER, raw)
        with tempfile.TemporaryDirectory() as td:
            d = copy_dossier(Path(td))
            (d / "extra.txt").write_text("extra\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                verify_structural(d)
        with tempfile.TemporaryDirectory() as td:
            d = copy_dossier(Path(td))
            receipt = load(d / "receipt.json")
            receipt["outputs"]["slot_inventory.json"]["sha256"] = "0" * 64
            write(d / "receipt.json", receipt)
            with self.assertRaises(ValueError):
                verify_structural(d)

    def test_strict_json_and_generator_no_clobber_determinism(self):
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "dup.json"
            p.write_text('{"a": 1, "a": 2}\n', encoding="utf-8")
            with self.assertRaises(ValueError):
                verifier.load_strict(p)
            p.write_text('{"a": NaN}\n', encoding="utf-8")
            with self.assertRaises(ValueError):
                verifier.load_strict(p)
        committed_sha = sha(DOSSIER / "receipt.json")
        with tempfile.TemporaryDirectory() as td:
            out = Path(td) / "out"
            out.mkdir()
            (out / "existing.txt").write_text("x", encoding="utf-8")
            with self.assertRaises(SystemExit):
                with contextlib.redirect_stdout(io.StringIO()):
                    driver.main(["--out-dir", str(out)])
            with contextlib.redirect_stdout(io.StringIO()):
                driver.main(["--out-dir", str(out), "--force", "--json"])
            self.assertEqual(sha(out / "receipt.json"), committed_sha)
            self.assertNotIn("NaN", (out / "receipt.json").read_text())

    def test_verifier_cli_requires_literal_receipt_sha(self):
        # argparse enforces the option; wrong literal hash must fail.
        cp = subprocess.run([sys.executable, "-B", str(ANALYSIS / "verify_bace_esmfold2_refinement.py"),
                             "--receipt-sha256", "0" * 64, "--json"], capture_output=True, text=True)
        self.assertNotEqual(cp.returncode, 0)
        cp_missing = subprocess.run([sys.executable, "-B", str(ANALYSIS / "verify_bace_esmfold2_refinement.py")],
                                    capture_output=True, text=True)
        self.assertNotEqual(cp_missing.returncode, 0)

    def test_preflight_failure_history_and_all_attempts_logged(self):
        pre = load(RAW / "provenance/preflight.json")
        self.assertEqual(pre["status"], "PREFLIGHT_PASSED")
        self.assertEqual(pre["attempt_count"], 14)
        self.assertEqual(pre["passed_count"], 14)
        self.assertEqual(pre["failed_count"], 0)
        failed_hist = load(RAW / "preflight/attempt1-failed/attempts.json")
        self.assertEqual(failed_hist["failed_count"], 3)
        self.assertTrue((RAW / "preflight/attempt1-failed/attempts.json").is_file())

    def test_trial_resource_outcomes_and_cap_accounting(self):
        runs = load(RAW / "provenance/trial_index.json")
        self.assertEqual(runs["successful_slot_count"], 4)
        self.assertEqual(runs["technical_failed_attempt_count"], 0)
        self.assertEqual(runs["not_attempted_total_budget_count"], 0)
        self.assertLessEqual(runs["total_trial_wall_seconds"], 3600.0)
        for e in runs["entries"]:
            self.assertEqual(e["status"], "success")
            self.assertLessEqual(e["wall_seconds"], 900.0)
            self.assertLessEqual(e["wrapper"]["peak_rss_anon_bytes"], 8589934592)
            self.assertLessEqual(e["wrapper"]["peak_vm_rss_bytes"], 12884901888)
        receipt = load(DOSSIER / "receipt.json")
        self.assertEqual(receipt["cap_accounting"]["consumed_total"], 10)
        self.assertEqual(receipt["cap_accounting"]["remaining_global_cap"], 20)
        self.assertEqual(receipt["refinement_results"]["successful_refined_output_count"], 4)


if __name__ == "__main__":
    unittest.main()
