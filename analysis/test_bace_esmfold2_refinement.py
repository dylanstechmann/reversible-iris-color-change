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


def mutate_text(dossier: Path, relative: str, old: str, new: str) -> str:
    path = dossier / relative
    text = path.read_text(encoding="utf-8")
    assert old in text, f"mutation anchor missing in {relative}: {old}"
    path.write_text(text.replace(old, new, 1), encoding="utf-8")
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
        self.assertEqual(result["raw_file_count"], 288)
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
        self.assertIn("python -B analysis/verify_bace_esmfold2_refinement.py --receipt-sha256 " + receipt_sha + " --json", text)
        self.assertIn("python -B -m unittest discover -s analysis -p 'test_bace_esmfold2_refinement.py' -v", text)
        self.assertIn("python -B analysis/verify_wave_receipts.py --check-explorer --json", text)
        self.assertIn("python -B -m unittest discover -s analysis -p 'test_verify_wave_receipts.py' -v", text)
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

    def test_review_terminal_tail_separation_truth_and_mutations(self) -> None:
        paired = load(DOSSIER / "paired_validation.json")
        ledger = load(DOSSIER / "atom_origin_ledger.json")
        receipt = load(DOSSIER / "receipt.json")
        contract = load(RAW / "provenance/contract.json")
        report = (DOSSIER / "BACE_ESMFOLD2_REFINEMENT.md").read_text(encoding="utf-8")
        slot = "7D2V_seed20261221"
        tails = paired["slots"][slot]["categories"]["observed_predicted_displacement"]["refined"]["input_vs_refined"]["terminal_tail_drift"]
        self.assertEqual([r["label_range"] for r in tails["ranges"]], [[1, 17], [409, 416]])
        self.assertAlmostEqual(tails["ranges"][0]["all_atom_max_angstrom"], 2.082689847, places=6)
        self.assertAlmostEqual(tails["ranges"][0]["backbone_max_angstrom"], 0.242855924, places=6)
        self.assertAlmostEqual(tails["ranges"][1]["all_atom_max_angstrom"], 1.609372859, places=6)
        self.assertAlmostEqual(tails["ranges"][1]["backbone_max_angstrom"], 0.366941412, places=6)
        self.assertFalse(tails["executed_tighter_unresolved_restraint_included"])
        self.assertFalse(tails["ranges"][0]["tighter_unresolved_restraint_applied"])
        loop = paired["slots"][slot]["categories"]["observed_predicted_displacement"]["refined"]["input_vs_refined"]["loop_drift"]
        self.assertEqual([r["label_range"] for r in loop["ranges"]], [[180, 191]])
        self.assertAlmostEqual(loop["ranges"][0]["all_atom_max_angstrom"], 0.0213, places=3)
        self.assertFalse(contract["protocol"]["unobserved_terminal_tails"]["7D2V"][0]["tighter_unresolved_restraint_applied"])
        self.assertIn("were NOT included", contract["protocol"]["unresolved_restraint_execution_truth"])
        self.assertIn("terminal-tail max all-atom drift 2.0827 A (backbone max 0.3669 A; executed tighter unresolved restraint included=false)", report)
        self.assertIn("terminal-unobserved-tail label 409-416", report)
        self.assertIn("tighter-unresolved-restraint-executed=false", report)
        self.assertFalse(receipt["refinement_results"]["geometry_cleanliness"]["terminal_tail_tight_restraints_executed"])
        self.assertEqual(ledger["slots"][slot]["terminal_tail_drift"], tails)
        def mut_pair(p):
            p["slots"][slot]["categories"]["observed_predicted_displacement"]["refined"]["input_vs_refined"]["terminal_tail_drift"]["ranges"][0]["backbone_max_angstrom"] += 0.01
        def mut_ledger(l):
            for e in l["slots"][slot]["output_atoms"]:
                if e["label_seq"] == 1 and e["atom"] == "N":
                    e["drift_region"] = "resolved_region"
                    break
        with tempfile.TemporaryDirectory() as td:
            d = copy_dossier(Path(td)); mutate_doc(d, "paired_validation.json", mut_pair)
            with self.assertRaises(ValueError):
                verify_structural(d)
        with tempfile.TemporaryDirectory() as td:
            d = copy_dossier(Path(td)); mutate_doc(d, "atom_origin_ledger.json", mut_ledger)
            with self.assertRaises(ValueError):
                verify_structural(d)
        with tempfile.TemporaryDirectory() as td:
            d = copy_dossier(Path(td)); mutate_text(d, "BACE_ESMFOLD2_REFINEMENT.md", "max 2.0827 A", "max 0.0213 A")
            with self.assertRaises(ValueError):
                verify_structural(d)

    def test_review_ligand_outlier_reporting_and_not_clean_blocker(self) -> None:
        paired = load(DOSSIER / "paired_validation.json")
        receipt = load(DOSSIER / "receipt.json")
        report = (DOSSIER / "BACE_ESMFOLD2_REFINEMENT.md").read_text(encoding="utf-8")
        slots = ["7D2V_seed20261221", "7D5B_seed20261219", "7D5B_seed20261220", "7D5B_seed20261221"]
        dihedrals, planarities = [], []
        for slot in slots:
            cat = paired["slots"][slot]["categories"]["ligand"]
            counts = cat["refined"]["cctbx_ligand_outlier_counts"]
            dihedrals.append(counts["dihedrals"])
            planarities.append(counts["planarities"])
            self.assertFalse(cat["refined"]["ligand_geometry_clean"])
            self.assertIn(f"dihedrals {cat['unrefined']['cctbx_ligand_outlier_counts']['dihedrals']}->{counts['dihedrals']}", report)
        self.assertEqual(dihedrals, [5, 0, 6, 6])
        self.assertEqual(planarities, [0, 1, 1, 1])
        self.assertIn("Geometry is NOT clean: residual refined 66F CCTBX dihedral outliers are 5,0,6,6 and planarity outliers are 0,1,1,1", report)
        self.assertFalse(receipt["refined_ligand_geometry_clean"])
        self.assertTrue(receipt["ligand_geometry_outliers_remain"])
        self.assertTrue(receipt["geometry_cleanliness_blocker"])
        self.assertFalse(receipt["claim_flags"]["refined_ligand_geometry_clean"])
        self.assertTrue(receipt["claim_flags"]["ligand_geometry_outliers_remain"])
        self.assertTrue(receipt["claim_flags"]["geometry_cleanliness_blocker"])
        def mut_receipt(r):
            r["refinement_results"]["geometry_cleanliness"]["residual_refined_66F_outlier_counts"]["7D5B_seed20261221"]["planarities"] = 0
        with tempfile.TemporaryDirectory() as td:
            d = copy_dossier(Path(td)); mutate_receipt(d, mut_receipt)
            with self.assertRaises(ValueError):
                verify_structural(d)
        with tempfile.TemporaryDirectory() as td:
            d = copy_dossier(Path(td)); mutate_text(d, "BACE_ESMFOLD2_REFINEMENT.md", "dihedrals 5->5", "dihedrals 5->4")
            with self.assertRaises(ValueError):
                verify_structural(d)

    def test_review_failed_preflight_exact_wording_and_history(self) -> None:
        raw_fr = load(RAW / "provenance/failure_retention.json")
        doc = load(DOSSIER / "failure_retention.json")
        source = load(DOSSIER / "source_provenance.json")
        report = (DOSSIER / "BACE_ESMFOLD2_REFINEMENT.md").read_text(encoding="utf-8")
        fh = raw_fr["preflight_failed_attempt_history"]
        self.assertEqual((fh["attempt_count"], fh["passed_count"], fh["failed_count"]), (14, 11, 3))
        self.assertEqual(sorted(fh["failed_attempt_ids"]), ["bace_7D2V_read_score", "bace_7D5B_read_score", "tiny_preflight"])
        self.assertTrue(fh["tiny_preflight_post_minimization_output"])
        self.assertFalse(fh["bace_read_score_minimized"])
        self.assertFalse(fh["bace_read_score_coordinate_output_written"])
        self.assertIn("11 passed / 3 failed checks (tiny_preflight, bace_7D2V_read_score, bace_7D5B_read_score)", report)
        self.assertIn("only tiny_preflight was post-minimization/output", report)
        self.assertEqual(doc["preflight_failed_checks_count"], 3)
        self.assertEqual(source["reporting_corrections"]["preflight_attempt1_counts"]["failed_count"], 3)
        def mut_failure(f):
            f["preflight_failed_attempt_history"]["failed_count"] = 1
        def mut_source(src):
            src["reporting_corrections"]["preflight_attempt1_counts"]["passed_count"] = 14
        for rel, fn in [("failure_retention.json", mut_failure), ("source_provenance.json", mut_source)]:
            with self.subTest(rel=rel), tempfile.TemporaryDirectory() as td:
                d = copy_dossier(Path(td)); mutate_doc(d, rel, fn)
                with self.assertRaises(ValueError):
                    verify_structural(d)

    def test_review_mp_geo_bond_angle_split(self) -> None:
        paired = load(DOSSIER / "paired_validation.json")
        slot = "7D2V_seed20261221"
        b = paired["slots"][slot]["categories"]["bonds"]["refined"]
        a = paired["slots"][slot]["categories"]["angles"]["refined"]
        self.assertEqual(b["mp_geo_bond_outlier_line_count"], 1)
        self.assertEqual(a["mp_geo_angle_outlier_line_count"], 6)
        self.assertEqual(b["mp_geo_combined_outlier_line_count"], 7)
        self.assertEqual(a["mp_geo_combined_outlier_line_count"], 7)
        self.assertNotIn("mp_geo_outlier_line_count", b)
        self.assertNotIn("mp_geo_outlier_line_count", a)
        self.assertIn("mp_geo outlier lines (bond/angle) 84/15 -> 1/6", (DOSSIER / "BACE_ESMFOLD2_REFINEMENT.md").read_text())
        def mut_bonds(p):
            p["slots"][slot]["categories"]["bonds"]["refined"]["mp_geo_bond_outlier_line_count"] = 0
        def mut_angles(p):
            p["slots"][slot]["categories"]["angles"]["refined"]["mp_geo_angle_outlier_line_count"] = 5
        for fn in (mut_bonds, mut_angles):
            with tempfile.TemporaryDirectory() as td:
                d = copy_dossier(Path(td)); mutate_doc(d, "paired_validation.json", fn)
                with self.assertRaises(ValueError):
                    verify_structural(d)

    def test_review_complete_validation_artifacts_committed(self) -> None:
        vi = load(RAW / "provenance/validation_index.json")
        expected = set(); count = 0
        for entry in vi["entries"]:
            for state, st in entry["states"].items():
                if "artifacts" not in st:
                    continue
                for rel, pin in st["artifacts"].items():
                    expected.add(f"validation/{entry['slot_id']}/{state}/{rel}")
                    path = RAW / "validation" / entry["slot_id"] / state / rel
                    self.assertTrue(path.is_file(), rel)
                    self.assertEqual(meta(path), pin)
                    count += 1
        actual = {p.relative_to(RAW).as_posix() for p in (RAW / "validation").rglob("*") if p.is_file()}
        self.assertEqual(count, 200)
        self.assertEqual(actual, expected)
        with tempfile.TemporaryDirectory() as td:
            raw = copy_raw(Path(td))
            (raw / "validation/7D2V_seed20261221/refined/cctbx-cablam.log").unlink()
            with self.assertRaises(ValueError):
                verify_structural(DOSSIER, raw)

    def test_review_explicit_oxt_ledger_records(self) -> None:
        ledger = load(DOSSIER / "atom_origin_ledger.json")
        for slot in ["7D2V_seed20261221", "7D5B_seed20261219", "7D5B_seed20261220", "7D5B_seed20261221"]:
            oxt = ledger["slots"][slot]["terminal_oxt_atoms"]
            self.assertEqual(len(oxt), 1)
            rec = oxt[0]
            self.assertEqual(rec["atom"], "OXT")
            self.assertEqual(rec["origin"], "non_input_terminal_atom")
            self.assertTrue(rec["non_input"] and rec["in_full_atom_trace"] and rec["excluded_from_refined_cif"])
            self.assertEqual(len(rec["xyz"]), 3)
            self.assertTrue(ledger["slots"][slot]["terminal_oxt_excluded_from_refined_cif"])
        def mut(l):
            l["slots"]["7D2V_seed20261221"]["terminal_oxt_atoms"][0]["origin"] = "relaxed"
        def mut_xyz(l):
            l["slots"]["7D5B_seed20261219"]["terminal_oxt_atoms"][0]["xyz"][0] += 0.01
        for fn in (mut, mut_xyz):
            with tempfile.TemporaryDirectory() as td:
                d = copy_dossier(Path(td)); mutate_doc(d, "atom_origin_ledger.json", fn)
                with self.assertRaises(ValueError):
                    verify_structural(d)

    def test_review_duplicated_receipt_blocks_and_slot_inventory_and_report(self) -> None:
        receipt_mutations = [
            lambda r: r["settings"].__setitem__("seed", 20261223),
            lambda r: r["refinement_results"]["geometry_findings"]["7D2V_seed20261221"].__setitem__("clashscore_refined", 1.0),
            lambda r: r["paired_validation"].__setitem__("category_count", 14),
            lambda r: r["historical_preservation"]["unified_wave_accounting"].__setitem__("historical_runs", 15),
            lambda r: r["failure_retention"].__setitem__("selection_performed", True),
            lambda r: r["preflight"].__setitem__("passed_count", 13),
            lambda r: r["atom_origin_ledger"]["per_slot_counts"]["7D2V_seed20261221"].__setitem__("terminal_oxt_entries", 0),
        ]
        for i, fn in enumerate(receipt_mutations):
            with self.subTest(receipt_block=i), tempfile.TemporaryDirectory() as td:
                d = copy_dossier(Path(td)); mutate_receipt(d, fn)
                with self.assertRaises(ValueError):
                    verify_structural(d)
        def mut_geo(si):
            si["slots"]["7D2V_seed20261221"]["geometry_summary"]["clashscore_refined"] += 0.1
        def mut_score(si):
            si["slots"]["7D5B_seed20261219"]["score_after_minimization"] += 0.1
        for fn in (mut_geo, mut_score):
            with tempfile.TemporaryDirectory() as td:
                d = copy_dossier(Path(td)); mutate_doc(d, "slot_inventory.json", fn)
                with self.assertRaises(ValueError):
                    verify_structural(d)
        def mut_source_preflight(src):
            src["preflight"]["passed_count"] = 13
        with tempfile.TemporaryDirectory() as td:
            d = copy_dossier(Path(td)); mutate_doc(d, "source_provenance.json", mut_source_preflight)
            with self.assertRaises(ValueError):
                verify_structural(d)
        def mut_anchor_count(p):
            p["slots"]["7D2V_seed20261221"]["categories"]["anchors"]["refined"]["anchor_count"] = 99
        def mut_anchor_list(p):
            p["slots"]["7D2V_seed20261221"]["categories"]["anchors"]["refined"]["anchors"][0]["model_resname"] = "SER"
        for fn in (mut_anchor_count, mut_anchor_list):
            with tempfile.TemporaryDirectory() as td:
                d = copy_dossier(Path(td)); mutate_doc(d, "paired_validation.json", fn)
                with self.assertRaises(ValueError):
                    verify_structural(d)
        with tempfile.TemporaryDirectory() as td:
            d = copy_dossier(Path(td)); mutate_text(d, "BACE_ESMFOLD2_REFINEMENT.md", "Score 236.468 -> -1049.749", "Score 236.468 -> -1000.000")
            with self.assertRaises(ValueError):
                verify_structural(d)

    def test_review_live_external_pin_resolution_and_drift(self) -> None:
        from pathlib import Path as _P
        raw_inputs = load(RAW / "provenance/inputs.json")
        raw_trial = load(RAW / "provenance/trial_index.json")
        raw_val = load(RAW / "provenance/validation_index.json")
        raw_env = load(RAW / "provenance/external_environment.json")
        source_doc = load(DOSSIER / "source_provenance.json")
        # Actual raw documents must pass exact inventory metadata checks (even without synthetic substitutions).
        actual = verifier.verify_live_external_evidence(
            raw_inputs, raw_trial, raw_val, source_doc, raw_env,
            repo_root=REPO_ROOT, external_root=_P("/tmp/bace-esmfold2-refinement-run-2026-12-17"))
        self.assertEqual(set(raw_inputs["confidence_arrays_link"]["slots"]), set(verifier.SLOTS[i][0] for i in range(4)))
        # Required actual-document entries: mutate copies and require failure.
        for label, mutate in [
            ("remove_confidence_slot", lambda d: d["inputs"]["confidence_arrays_link"]["slots"].pop("7D5B_seed20261221")),
            ("remove_confidence_external_path", lambda d: d["inputs"]["confidence_arrays_link"]["slots"]["7D2V_seed20261221"].pop("external_path")),
            ("remove_trial_retained_artifacts_key", lambda d: d["trial"]["entries"][0]["retained_artifacts"].pop("status.json")),
            ("remove_trial_retained_artifacts_field", lambda d: d["trial"]["entries"][0].pop("retained_artifacts")),
            ("remove_validation_summary_path", lambda d: d["validation"]["entries"][0]["states"]["refined"].pop("summary_path")),
            ("remove_validation_driver_log", lambda d: d["validation"]["entries"][0]["states"]["refined"].pop("driver_log")),
            ("remove_validation_artifact", lambda d: d["validation"]["entries"][0]["states"]["refined"]["artifacts"].pop("cctbx-cablam.log")),
            ("remove_validation_model", lambda d: d["validation"]["entries"][0]["states"]["refined"].pop("model")),
        ]:
            docs = {"inputs": copy.deepcopy(raw_inputs), "trial": copy.deepcopy(raw_trial),
                    "validation": copy.deepcopy(raw_val)}
            with self.subTest(actual_docs=label):
                mutate(docs)
                with self.assertRaises(ValueError):
                    verifier.verify_live_external_evidence(
                        docs["inputs"], docs["trial"], docs["validation"], source_doc, raw_env,
                        repo_root=REPO_ROOT, external_root=_P("/tmp/bace-esmfold2-refinement-run-2026-12-17"))
        # Complete synthetic temp fixture for drift isolation (no original writes).
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            ext = td / "external"; repo = td / "repo"
            (ext / "preflight").mkdir(parents=True)
            (ext / "conf").mkdir(parents=True)
            (repo / "inputs").mkdir(parents=True)
            for slot in [s[0] for s in verifier.SLOTS]:
                dst = repo / "analysis/bace-esmfold2-hypotheses-raw-2026-12-17/predictions" / slot / "prediction.cif"
                dst.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(REPO_ROOT / "analysis/bace-esmfold2-hypotheses-raw-2026-12-17/predictions" / slot / "prediction.cif", dst)
            inputs_doc = copy.deepcopy(raw_inputs)
            def copy_repo_pins(obj):
                if isinstance(obj, dict):
                    rel = obj.get("repo_relative_path")
                    if isinstance(rel, str):
                        src = REPO_ROOT / rel
                        dst = repo / rel
                        if src.is_file():
                            dst.parent.mkdir(parents=True, exist_ok=True)
                            if not dst.exists():
                                shutil.copyfile(src, dst)
                    for v in obj.values():
                        copy_repo_pins(v)
                elif isinstance(obj, list):
                    for v in obj:
                        copy_repo_pins(v)
            copy_repo_pins(inputs_doc)
            trial_index = copy.deepcopy(raw_trial)
            validation_index = copy.deepcopy(raw_val)
            env_doc = copy.deepcopy(raw_env)
            base_source = copy.deepcopy(source_doc); base_source["external_root"] = str(ext)
            base_source.pop("inputs", None)
            # confidence slots exact four synthetic files
            conf_files = {}
            for slot in [s[0] for s in verifier.SLOTS]:
                p = ext / "conf" / f"{slot}.npz"; p.write_bytes(f"conf-{slot}".encode())
                conf_files[slot] = p
                inputs_doc["confidence_arrays_link"]["slots"][slot] = {
                    "bytes": p.stat().st_size, "sha256": sha(p), "external_path": str(p),
                }
            # trial entries exact retained artifact inventories
            trial_files = {}
            for entry in trial_index["entries"]:
                slot = entry["slot_id"]
                d = ext / "runs" / slot; d.mkdir(parents=True)
                trial_files[slot] = {}
                for art in sorted(verifier.EXPECTED_TRIAL_RETAINED_ARTIFACTS):
                    p = d / art
                    p.write_bytes(f"{slot}-{art}".encode())
                    trial_files[slot][art] = p
                    entry["retained_artifacts"][art] = {"bytes": p.stat().st_size, "sha256": sha(p)}
                entry["retained_artifact_count"] = len(entry["retained_artifacts"])
                entry["input_cif"] = {"path": f"runs/{slot}/input.cif",
                                      "bytes": trial_files[slot]["input.cif"].stat().st_size,
                                      "sha256": sha(trial_files[slot]["input.cif"])}
                entry["bridge"]["input_pdb"] = {"path": f"runs/{slot}/input.pdb",
                                                "bytes": trial_files[slot]["input.pdb"].stat().st_size,
                                                "sha256": sha(trial_files[slot]["input.pdb"])}
            params_file = ext / "preflight/66F.params"; params_file.write_bytes(b"params")
            trial_index["params"] = {"path": str(params_file), "bytes": params_file.stat().st_size, "sha256": sha(params_file)}
            # validation artifacts/models exact 25 per state
            validation_files = {}
            for entry in validation_index["entries"]:
                slot = entry["slot_id"]
                validation_files[slot] = {}
                for state in ("unrefined", "refined"):
                    st = entry["states"][state]
                    d = ext / "validation" / slot / state; d.mkdir(parents=True)
                    validation_files[slot][state] = {}
                    for art in sorted(verifier.EXPECTED_VALIDATION_ARTIFACTS):
                        p = d / art; p.write_bytes(f"{slot}-{state}-{art}".encode())
                        validation_files[slot][state][art] = p
                        st["artifacts"][art] = {"bytes": p.stat().st_size, "sha256": sha(p)}
                    if state == "unrefined":
                        model_path = (repo / "analysis/bace-esmfold2-hypotheses-raw-2026-12-17/predictions" / slot / "prediction.cif").resolve()
                        st["model"] = f"analysis/bace-esmfold2-hypotheses-raw-2026-12-17/predictions/{slot}/prediction.cif"
                        st["model_path_kind"] = "repo_relative"
                    else:
                        model_path = trial_files[slot]["refined.cif"]
                        st["model"] = str(model_path.resolve())
                        st["model_path_kind"] = "external_absolute"
                    st["model_bytes"] = model_path.stat().st_size
                    st["model_sha256"] = sha(model_path)
                    st["summary_path"] = f"validation/{slot}/{state}/cctbx-summary.json"
                    st["summary_sha256"] = sha(validation_files[slot][state]["cctbx-summary.json"])
                    st["driver_log"] = f"validation/{slot}/{state}/driver.log"
                    st["driver_log_sha256"] = sha(validation_files[slot][state]["driver.log"])
            result = verifier.verify_live_external_evidence(
                inputs_doc, trial_index, validation_index, base_source, env_doc,
                repo_root=repo, external_root=ext)
            self.assertTrue(result["external_root_present"])
            self.assertGreaterEqual(result["checked_count"], 200)
            f_conf = conf_files["7D2V_seed20261221"]
            f_trial = trial_files["7D5B_seed20261219"]["status.json"]
            f_val = validation_files["7D5B_seed20261220"]["refined"]["cctbx-cablam.log"]
            for label, target in [("confidence", f_conf), ("trial", f_trial), ("validation", f_val)]:
                good = target.read_bytes(); target.write_bytes(good + b"-drift")
                with self.subTest(label=label):
                    with self.assertRaises(ValueError):
                        verifier.verify_live_external_evidence(
                            inputs_doc, trial_index, validation_index, base_source, env_doc,
                            repo_root=repo, external_root=ext)
                target.write_bytes(good)
            # Present root + missing required artifact must fail closed.
            f_val.unlink()
            with self.assertRaises(ValueError):
                verifier.verify_live_external_evidence(
                    inputs_doc, trial_index, validation_index, base_source, env_doc,
                    repo_root=repo, external_root=ext)
            f_val.write_bytes(f"7D5B_seed20261220-refined-cctbx-cablam.log".encode())
            # repo_relative_path pin check
            f_repo = repo / "inputs/pred.cif"; f_repo.write_bytes(b"input-live")
            inputs_doc["inputs"] = [{"slot_id": "7D2V_seed20261221", "repo_relative_path": "inputs/pred.cif",
                                     "bytes": f_repo.stat().st_size, "sha256": sha(f_repo)}]
            verifier.verify_live_external_evidence(inputs_doc, trial_index, validation_index, base_source, env_doc,
                                                   repo_root=repo, external_root=ext)
            f_repo.write_bytes(b"input-drift")
            with self.assertRaises(ValueError):
                verifier.verify_live_external_evidence(inputs_doc, trial_index, validation_index, base_source, env_doc,
                                                       repo_root=repo, external_root=ext)
            with self.assertRaises(ValueError):
                verifier.resolve_safe(repo, "../outside")

    def test_review_safe_force_output_protection_and_atomic_stage(self) -> None:
        raw_tree_before = verifier.tree_record(RAW)
        protected = [RAW, REPO_ROOT, REPO_ROOT / "analysis/bace-esmfold2-hypotheses-raw-2026-12-17",
                     REPO_ROOT / "analysis/bace-esmfold2-hypotheses-run-2026-12-17", REPO_ROOT / ".github",
                     REPO_ROOT.parent, Path("/tmp"), Path("/"), Path("/workspace"), Path("/home"),
                     Path("/tmp/bace-esmfold2-refinement-run-2026-12-17"),
                     Path("/tmp/bace-esmfold2-bace-run-2026-12-17"),
                     Path("/tmp/bace-esmfold2-provision-2026-12-17"),
                     Path("/tmp/bace-provisioning-smoke-20261216T2140Z"),
                     Path("/tmp/bace-esmfold2-refinement-run-2026-12-17/subdir")]
        for target in protected:
            with self.subTest(target=str(target)):
                with self.assertRaises(ValueError):
                    driver.main(["--out-dir", str(target), "--force"])
        self.assertEqual(verifier.tree_record(RAW), raw_tree_before)
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            sibling = td / "unrelated"; sibling.mkdir(); (sibling / "keep.txt").write_text("keep", encoding="utf-8")
            out = td / "out"; out.mkdir(); (out / "old.txt").write_text("old", encoding="utf-8")
            with contextlib.redirect_stdout(io.StringIO()):
                driver.main(["--out-dir", str(out), "--force", "--json"])
            self.assertTrue((sibling / "keep.txt").is_file())
            self.assertEqual((sibling / "keep.txt").read_text(), "keep")
            self.assertEqual(sorted(p.name for p in out.iterdir()), sorted(["receipt.json"] + driver.RUN_FILES))
            self.assertFalse(list(td.glob(".out.stage-*")) or list(td.glob(".out.backup-*")))
            (out / "old.txt").write_text("old", encoding="utf-8")
            old_sha = sha(out / "old.txt")
            with mock.patch.object(driver, "validate_stage", side_effect=ValueError("stage failure")):
                with self.assertRaises(ValueError):
                    driver.main(["--out-dir", str(out), "--force"])
            self.assertEqual(sha(out / "old.txt"), old_sha)
            self.assertFalse(list(td.glob(".out.stage-*")) or list(td.glob(".out.backup-*")))

    def test_review_strict_restraints_jsonl_duplicate_and_nonfinite(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            good_lines = (RAW / "validation/7D2V_seed20261221/refined/restraints-five-class.jsonl").read_text().splitlines()
            dup = td / "dup.jsonl"; dup.write_text(good_lines[0][:-1] + ', "restraint_class": "bonds"}\n')
            nan = td / "nan.jsonl"; nan.write_text(good_lines[0][:-1] + ', "bad": NaN}\n', encoding="utf-8")
            blank = td / "blank.jsonl"; blank.write_text("\n".join(good_lines) + "\n\n", encoding="utf-8")
            foo = td / "foo.jsonl"; foo.write_text('{"foo": 1}\n', encoding="utf-8")
            missing_field = td / "missing.jsonl"
            missing_field.write_text('{"restraint_class": "bonds", "summary_results": {"": {"num_outliers": 0, "num_total": 1}}}\n', encoding="utf-8")
            for path in (dup, nan, blank, foo, missing_field):
                with self.subTest(path=path.name):
                    with self.assertRaises(ValueError):
                        verifier.raw_restraint_classes(path)
                    with self.assertRaises(ValueError):
                        driver.restraint_data_from_raw(path)

    def test_review_failed_slot_admission_exact_directories(self) -> None:
        excluded = {"7D2V_seed20261219", "7D2V_seed20261220"}
        slots = {s[0] for s in verifier.SLOTS}
        for rel in ("refined", "trials", "validation"):
            dirs = {p.name for p in (RAW / rel).iterdir() if p.is_dir()}
            self.assertEqual(dirs, slots)
            self.assertFalse(dirs & excluded)
        with tempfile.TemporaryDirectory() as td:
            raw = copy_raw(Path(td))
            extra = raw / "refined/7D2V_seed20261220/refined.cif"
            extra.parent.mkdir(); extra.write_bytes((raw / "refined/7D2V_seed20261221/refined.cif").read_bytes())
            d = copy_dossier(Path(td))
            receipt = load(d / "receipt.json")
            receipt["raw_artifacts"] = {p.relative_to(raw).as_posix(): meta(p) for p in sorted(raw.rglob("*")) if p.is_file()}
            receipt["raw_tree"] = verifier.tree_record(raw)
            write(d / "receipt.json", receipt)
            new_tree = verifier.tree_record(raw)
            with mock.patch.object(verifier, "EXPECTED_RAW_TREE", new_tree), \
                 mock.patch.object(verifier, "verify_workflow_receipt_pin", lambda expected: None):
                with self.assertRaises(ValueError):
                    verifier.verify_dossier(dossier=d, raw_dir=raw, expected_receipt_sha256=sha(d / "receipt.json"))

    def test_review_workflow_required_lines_and_deletion_command_drift(self) -> None:
        receipt_sha = sha(DOSSIER / "receipt.json")
        self.assertTrue(WORKFLOW.is_file())
        verifier.verify_workflow_receipt_pin(receipt_sha)
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            (root / ".github/workflows").mkdir(parents=True)
            with mock.patch.object(verifier, "REPO_ROOT", root):
                with self.assertRaises(ValueError):
                    verifier.verify_workflow_receipt_pin(receipt_sha)
                wf = root / ".github/workflows/bace-esmfold2-refinement.yml"
                wf.write_text(WORKFLOW.read_text().replace("--receipt-sha256 " + receipt_sha, "--receipt-sha256 " + "0" * 64), encoding="utf-8")
                with self.assertRaises(ValueError):
                    verifier.verify_workflow_receipt_pin(receipt_sha)
                wf.write_text(WORKFLOW.read_text().replace("verify_wave_receipts.py --check-explorer --json", "verify_wave_receipts.py --json"), encoding="utf-8")
                with self.assertRaises(ValueError):
                    verifier.verify_workflow_receipt_pin(receipt_sha)

    def test_review2_failure_retention_summary_fields_and_sha_mutations(self) -> None:
        raw_attempts = load(RAW / "preflight/attempt1-failed/attempts.json")
        raw_fr = load(RAW / "provenance/failure_retention.json")
        derived = load(DOSSIER / "failure_retention.json")
        errs = [a["attempt_id"] for a in raw_attempts["attempts"] if a["status"] == "failed"]
        self.assertEqual(errs, ["tiny_preflight", "bace_7D2V_read_score", "bace_7D5B_read_score"])
        self.assertEqual(derived["preflight_failed_checks_count"], raw_attempts["failed_count"])
        self.assertEqual(derived["preflight_failed_check_ids"], errs)
        self.assertEqual(derived["preflight_failed_cause"], raw_fr["preflight_failed_attempt_history"]["cause"])
        self.assertEqual(derived["raw_failure_retention"], {"path": "provenance/failure_retention.json", **meta(RAW / "provenance/failure_retention.json")})
        self.assertEqual(derived["preflight_failed_attempt_history"]["path"], "preflight/attempt1-failed/attempts.json")
        self.assertEqual(derived["preflight_failed_attempt_history"]["sha256"], sha(RAW / "preflight/attempt1-failed/attempts.json"))
        mutators = [
            lambda d: d["raw_failure_retention"].__setitem__("sha256", "0" * 64),
            lambda d: d["raw_failure_retention"].__setitem__("bytes", 1),
            lambda d: d["raw_failure_retention"].__setitem__("path", "provenance/other.json"),
            lambda d: d.__setitem__("preflight_failed_checks_count", 1),
            lambda d: d.__setitem__("preflight_failed_check_ids", ["tiny_preflight"]),
            lambda d: d.__setitem__("preflight_failed_cause", "wrong cause"),
            lambda d: d["preflight_failed_attempt_history"].__setitem__("sha256", "1" * 64),
            lambda d: d["preflight_failed_attempt_history"].__setitem__("path", "preflight/other.json"),
        ]
        for i, fn in enumerate(mutators):
            with self.subTest(mutation=i), tempfile.TemporaryDirectory() as td:
                d = copy_dossier(Path(td)); mutate_doc(d, "failure_retention.json", fn)
                with self.assertRaises(ValueError):
                    verify_structural(d)

    def test_review2_slot_paths_bytes_and_receipt_duplicates(self) -> None:
        si = load(DOSSIER / "slot_inventory.json")
        receipt = load(DOSSIER / "receipt.json")
        slot = "7D2V_seed20261221"
        canonical = f"analysis/bace-esmfold2-hypotheses-raw-2026-12-17/predictions/{slot}/prediction.cif"
        self.assertEqual(si["slots"][slot]["input_prediction_path"], canonical)
        self.assertEqual(si["slots"][slot]["refined_output_path"], f"refined/{slot}/refined.cif")
        self.assertEqual(si["slots"][slot]["refined_output_bytes"], (RAW / "refined" / slot / "refined.cif").stat().st_size)
        self.assertEqual(receipt["refinement_results"]["slots"][slot]["refined_output_bytes"], si["slots"][slot]["refined_output_bytes"])
        doc_mutators = [
            lambda d: d["slots"][slot].__setitem__("input_prediction_path", "analysis/other/prediction.cif"),
            lambda d: d["slots"][slot].__setitem__("refined_output_path", "refined/other.cif"),
            lambda d: d["slots"][slot].__setitem__("refined_output_bytes", d["slots"][slot]["refined_output_bytes"] + 1),
        ]
        for i, fn in enumerate(doc_mutators):
            with self.subTest(doc_mutation=i), tempfile.TemporaryDirectory() as td:
                d = copy_dossier(Path(td)); mutate_doc(d, "slot_inventory.json", fn)
                with self.assertRaises(ValueError):
                    verify_structural(d)
        receipt_mutators = [
            lambda r: r["refinement_results"]["slots"][slot].__setitem__("input_prediction_path", "analysis/other/prediction.cif"),
            lambda r: r["refinement_results"]["slots"][slot].__setitem__("refined_output_path", "refined/other.cif"),
            lambda r: r["refinement_results"]["slots"][slot].__setitem__("refined_output_bytes", r["refinement_results"]["slots"][slot]["refined_output_bytes"] + 1),
        ]
        for i, fn in enumerate(receipt_mutators):
            with self.subTest(receipt_mutation=i), tempfile.TemporaryDirectory() as td:
                d = copy_dossier(Path(td)); mutate_receipt(d, fn)
                with self.assertRaises(ValueError):
                    verify_structural(d)

    def test_review2_validation_source_checks_and_duplicate_audit_mutations(self) -> None:
        paired = load(DOSSIER / "paired_validation.json")
        slot = "7D5B_seed20261219"
        self.assertEqual(paired["validation_source_checks"][slot]["unrefined"]["summary_sha256"],
                         meta(RAW / "validation" / slot / "unrefined/cctbx-summary.json")["sha256"])
        self.assertEqual(paired["validation_source_checks"][slot]["refined"]["summary_sha256"],
                         meta(RAW / "validation" / slot / "refined/cctbx-summary.json")["sha256"])
        doc_cases = [
            ("paired_validation.json", lambda p: p["validation_source_checks"][slot]["refined"].__setitem__("model_sha256", "0" * 64)),
            ("paired_validation.json", lambda p: p["validation_source_checks"][slot]["unrefined"].__setitem__("summary_sha256", "1" * 64)),
            ("paired_validation.json", lambda p: p.__setitem__("alignment_frame", "wrong frame")),
            ("paired_validation.json", lambda p: p["slots"][slot].__setitem__("status", "incomplete")),
            ("source_provenance.json", lambda p: p.__setitem__("alignment_frame", "wrong frame")),
            ("source_provenance.json", lambda p: p["authorization"].__setitem__("docking_authorized", True)),
            ("source_provenance.json", lambda p: p.__setitem__("claim_boundary", "no blockers")),
            ("source_provenance.json", lambda p: p["runtime"].__setitem__("total_trial_wall_seconds", 0.0)),
            ("atom_origin_ledger.json", lambda p: p.__setitem__("moved_rule", "wrong rule")),
            ("historical_preservation.json", lambda p: p.__setitem__("wave13_blocker_codes", ["X"])),
        ]
        for i, (rel, fn) in enumerate(doc_cases):
            with self.subTest(doc_case=i), tempfile.TemporaryDirectory() as td:
                d = copy_dossier(Path(td)); mutate_doc(d, rel, fn)
                with self.assertRaises(ValueError):
                    verify_structural(d)
        receipt_cases = [
            lambda r: r["paired_validation"].__setitem__("no_hard_geometry_gate_or_accuracy_claim", False),
            lambda r: r["paired_validation"].__setitem__("rdkit_isomeric_identity_recomputed", False),
            lambda r: r["source_provenance_missing"] if False else r["historical_preservation"].__setitem__("prior_wave15_additive_lanes_unchanged", False),
        ]
        for i, fn in enumerate(receipt_cases):
            with self.subTest(receipt_case=i), tempfile.TemporaryDirectory() as td:
                d = copy_dossier(Path(td)); mutate_receipt(d, fn)
                with self.assertRaises(ValueError):
                    verify_structural(d)

    def test_offline_absent_root_and_relocated_checkout_verification(self) -> None:
        raw_inputs = load(RAW / "provenance/inputs.json")
        raw_trial = load(RAW / "provenance/trial_index.json")
        raw_val = load(RAW / "provenance/validation_index.json")
        raw_env = load(RAW / "provenance/external_environment.json")
        source_doc = load(DOSSIER / "source_provenance.json")
        # Actual validation_index path normalization: unrefined repo-relative, refined exact external absolute.
        for entry in raw_val["entries"]:
            slot = entry["slot_id"]
            u = entry["states"]["unrefined"]; r = entry["states"]["refined"]
            self.assertEqual(u["model_path_kind"], "repo_relative")
            self.assertEqual(u["model"], f"analysis/bace-esmfold2-hypotheses-raw-2026-12-17/predictions/{slot}/prediction.cif")
            self.assertEqual(r["model_path_kind"], "external_absolute")
            self.assertTrue(r["model"].startswith("/tmp/bace-esmfold2-refinement-run-2026-12-17/runs/"))
        with tempfile.TemporaryDirectory() as td:
            absent = Path(td) / "absent-external-root"
            res = verifier.verify_live_external_evidence(
                raw_inputs, raw_trial, raw_val, source_doc, raw_env,
                repo_root=REPO_ROOT, external_root=absent)
            self.assertFalse(res["external_root_present"])
            self.assertFalse(res["live_enabled"])
            self.assertGreater(res["skipped_optional_count"], 0)
            self.assertGreaterEqual(res["checked_count"], 4)  # four committed unrefined repo model pins checked offline
            res_offline = verifier.verify_live_external_evidence(
                raw_inputs, raw_trial, raw_val, source_doc, raw_env,
                repo_root=REPO_ROOT, external_root=Path("/tmp/bace-esmfold2-refinement-run-2026-12-17"), offline=True)
            self.assertTrue(res_offline["offline"] and not res_offline["live_enabled"])
            self.assertGreater(res_offline["skipped_optional_count"], 0)
            self.assertGreaterEqual(res_offline["checked_count"], 4)
        # Actual relocated checkout verification via copied analysis + workflow tree, offline mode.
        receipt_sha = sha(DOSSIER / "receipt.json")
        with tempfile.TemporaryDirectory() as td:
            relocated = Path(td) / "relocated-checkout"
            shutil.copytree(REPO_ROOT / "analysis", relocated / "analysis")
            shutil.copytree(REPO_ROOT / ".github", relocated / ".github")
            cp = subprocess.run(
                [sys.executable, "-B", str(relocated / "analysis/verify_bace_esmfold2_refinement.py"),
                 "--receipt-sha256", receipt_sha, "--offline", "--json"],
                cwd=str(relocated), capture_output=True, text=True, timeout=300)
            self.assertEqual(cp.returncode, 0, msg=cp.stderr[-3000:] or cp.stdout[-3000:])
            result = json.loads(cp.stdout)
            self.assertTrue(result["ok"])
            self.assertTrue(result["offline"])
            self.assertFalse(result["live_external_check"]["live_enabled"])
            self.assertGreater(result["live_external_check"]["skipped_optional_count"], 0)
            self.assertEqual(result["receipt_sha256"], receipt_sha)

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
