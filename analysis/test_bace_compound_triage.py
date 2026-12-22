"""Focused policy, registry, docking, mutation, notebook and preservation tests for Wave 22."""
from __future__ import annotations

import copy
import csv
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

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
        counts = receipt["counts"]
        self.assertEqual(counts["source_rows_total"], 100)
        self.assertEqual(counts["duplicate_rows"], 7)
        self.assertEqual(counts["unique_valid_structures"], 93)
        self.assertEqual(counts["candidate_library_rows"], 93)
        self.assertEqual(counts["docking_eligible_structures"], 72)
        self.assertEqual(counts["docking_excluded_structures"], 21)
        self.assertEqual(counts["exclusion_reason_counts"], {"multicomponent_salt_no_silent_desalting": 2, "unspecified_stereochemistry": 19})
        self.assertEqual(receipt["procurement_candidate_count"], 4)
        self.assertEqual(receipt["procurement_evidence_tier"], "proxy_docking_and_property_hypothesis")
        self.assertEqual(receipt["historical_wave12"]["planned_native_configurations"], 80)
        self.assertEqual(receipt["historical_wave12"]["actual_native_runs"], 0)
        self.assertTrue(receipt["historical_wave12"]["preserved_unchanged"])
        self.assertEqual(receipt["docking"]["new_proxy_actual_docking_runs"], 64)
        self.assertEqual(receipt["docking"]["new_proxy_completed_docking_runs"], 64)
        self.assertEqual(receipt["docking"]["new_proxy_failed_docking_runs"], 0)
        self.assertFalse(receipt["docking"]["native_gate_cleared"])
        self.assertFalse(receipt["claim_flags"]["vina_score_is_measured_affinity"])
        self.assertFalse(receipt["claim_flags"]["animal_dosing_readiness_claimed"])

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
        self.assertTrue(all(row["original_smiles"] == row["canonical_isomeric_smiles"] or "." in row["original_smiles"] for row in salt_rows))
        stereo_rows = [row for row in library if "unspecified_stereochemistry" in row["docking_exclusion_reason"]]
        self.assertEqual(len(stereo_rows), 19)
        self.assertTrue(all(row["stereo_status"] == "unspecified_present" for row in stereo_rows))
        self.assertTrue(all(row["protonation_status"] == "source_form_preserved_no_ph_correction" for row in library))
        self.assertTrue(all(row["tautomer_status"] == "source_form_preserved_no_tautomer_enumeration" for row in library))

    def test_procurement_shortlist_is_biochemical_only_and_finite(self) -> None:
        rows = read_csv(DOSSIER / "procurement_candidates.csv")
        self.assertEqual(len(rows), 4)
        self.assertEqual([row["procurement_rank"] for row in rows], ["1", "2", "3", "4"])
        self.assertEqual([row["source_name"] for row in rows], ["compound6", "NB-360", "CNP520", "verubecestat"])
        for row in rows:
            self.assertIn("biochemical", row["purchase_hypothesis"])
            self.assertIn("not animal-ready", row["purchase_hypothesis"])
            self.assertEqual(row["allowed_claim_scope"], "in_silico_triage_and_purchase_hypothesis_only")
            self.assertEqual(row["docking_evidence_tier"], "proxy_docking_and_property_hypothesis")

    def test_proxy_docking_labels_counts_and_native_gate_preserved(self) -> None:
        results = load(DOSSIER / "proxy_docking_results.json")
        self.assertEqual(results["explicit_label"], "proxy_redocking")
        self.assertEqual(results["lane_name"], "exploratory_proxy_docking_not_validated_native_redocking")
        self.assertFalse(results["native_gate_cleared"])
        self.assertEqual(results["native_redocking"]["label"], "proxy_redocking_not_validated_native_redocking")
        self.assertEqual(results["native_redocking"]["runs_attempted"], 8)
        self.assertEqual(results["candidate_screening"]["summary"]["runs_attempted"], 24)
        self.assertEqual(len(results["candidate_confirmation"]["runs"]), 32)
        self.assertEqual(results["actual_proxy_docking_runs"], 64)
        self.assertEqual(results["historical_wave12_planned_native_runs"], 80)
        self.assertEqual(results["historical_wave12_actual_native_runs"], 0)
        self.assertFalse(results["native_redocking"]["proxy_redocking_acceptance_under_existing_criteria"])
        for pid in ("7D2V", "7D5B"):
            repair = results["receptor_origin_and_repairs"][pid]["repairs"]
            self.assertFalse(repair["waters_included"])
            self.assertEqual(repair["rebuilt_missing_heavy_atom_count_excluding_oxt"], 52 if pid == "7D2V" else 55)
            self.assertEqual(repair["added_oxt_count"], 1)
        self.assertEqual(len(results["receptor_origin_and_repairs"]["7D5B"]["origin"]["altloc_residues"]), 15)
        self.assertEqual(len(results["receptor_origin_and_repairs"]["7D2V"]["origin"]["altloc_residues"]), 0)

    def test_independent_verifier_passes_and_mutations_detected(self) -> None:
        result = self.base_result()
        self.assertTrue(result["ok"], msg=result["errors"])
        self.assertEqual(result["status"], "BACE_COMPOUND_TRIAGE_VERIFIED")
        mutations = self.mutation_result()
        self.assertTrue(mutations["baseline_verification_ok"])
        self.assertTrue(mutations["all_passed"], msg=[c for c in mutations["cases"] if not c["passed"]])
        self.assertGreaterEqual(mutations["case_count"], 24)

    def test_docking_claim_native_proxy_confusion_and_run_inflation_detected(self) -> None:
        cases = {
            "claim": lambda data: data["claim_flags"].__setitem__("vina_score_is_measured_affinity", True),
            "native_proxy": lambda data: data["native_redocking"].__setitem__("label", "validated_native_redocking"),
            "native_gate": lambda data: data.__setitem__("native_gate_cleared", True),
            "run_inflation": lambda data: data.__setitem__("actual_proxy_docking_runs", 80),
        }
        for name, mutate in cases.items():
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

    def test_receipt_output_hash_and_extra_file_tamper_detected(self) -> None:
        with tempfile.TemporaryDirectory(prefix="wave22-hash-") as temporary:
            target = Path(temporary) / "dossier"
            shutil.copytree(DOSSIER, target)
            path = target / "candidate_library.csv"
            path.write_text(path.read_text(encoding="utf-8") + " ", encoding="utf-8")
            result = verifier.verify_dossier(REPO_ROOT, target, expected_receipt_sha=None, check_release_pins=False)
            self.assertFalse(result["ok"])
            self.assertTrue(any("output" in error.lower() or "hash" in error.lower() for error in result["errors"]))
        with tempfile.TemporaryDirectory(prefix="wave22-extra-") as temporary:
            target = Path(temporary) / "dossier"
            shutil.copytree(DOSSIER, target)
            (target / "unexpected.txt").write_text("x\n", encoding="utf-8")
            result = verifier.verify_dossier(REPO_ROOT, target, expected_receipt_sha=None, check_release_pins=False)
            self.assertFalse(result["ok"])

    def test_notebook_static_contract_and_tamper_rejection(self) -> None:
        errors: list[str] = []
        verifier.verify_notebook(REPO_ROOT, errors)
        self.assertEqual(errors, [])
        nb_path = REPO_ROOT / "notebooks/bace-compound-triage-colab.ipynb"
        readme_path = REPO_ROOT / "notebooks/README.md"
        with tempfile.TemporaryDirectory(prefix="wave22-notebook-") as temporary:
            root = Path(temporary)
            (root / "notebooks").mkdir()
            nb = load(nb_path)
            text = json.dumps(nb)
            text = text.replace("rdkit==2026.9.3", "rdkit")
            (root / "notebooks/bace-compound-triage-colab.ipynb").write_text(text, encoding="utf-8")
            shutil.copy2(readme_path, root / "notebooks/README.md")
            temp_errors: list[str] = []
            verifier.verify_notebook(root, temp_errors)
            self.assertTrue(any("rdkit==2026.9.3" in err for err in temp_errors))
        with tempfile.TemporaryDirectory(prefix="wave22-notebook-code-") as temporary:
            root = Path(temporary)
            (root / "notebooks").mkdir()
            nb = load(nb_path)
            nb["cells"] = [cell for cell in nb["cells"] if cell["cell_type"] != "code"]
            (root / "notebooks/bace-compound-triage-colab.ipynb").write_text(json.dumps(nb), encoding="utf-8")
            shutil.copy2(readme_path, root / "notebooks/README.md")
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

    def test_deterministic_regeneration_matches_committed_outputs(self) -> None:
        with tempfile.TemporaryDirectory(prefix="wave22-regen-") as temporary:
            out = Path(temporary) / "run"
            completed = subprocess.run(
                [sys.executable, "-B", str(ANALYSIS / "run_bace_compound_triage.py"), "--execute", "--out-dir", str(out)],
                cwd=str(REPO_ROOT), capture_output=True, text=True, check=False,
            )
            self.assertEqual(completed.returncode, 0, msg=completed.stderr)
            for rel in ("candidate_library.csv", "triage_ranked.csv", "procurement_candidates.csv", "duplicates_excluded.csv", "external_resources.json", "report.md", "proxy_docking_results.json", "receipt.json"):
                self.assertEqual(sha256(out / rel), sha256(DOSSIER / rel), msg=f"deterministic regeneration drift: {rel}")


if __name__ == "__main__":
    unittest.main()
