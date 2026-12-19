"""Focused scientific, mutation, receipt and relocation tests for Wave 19."""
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

ANALYSIS = Path(__file__).resolve().parent
REPO_ROOT = ANALYSIS.parent
if str(ANALYSIS) not in sys.path:
    sys.path.insert(0, str(ANALYSIS))
import run_bace2_raw_state_audit as driver
import verify_bace2_raw_state_audit as verifier
import verify_wave_receipts as unified

DOSSIER = REPO_ROOT / "analysis" / "bace2-raw-state-audit-run-2026-12-19"
WORKFLOW = REPO_ROOT / ".github" / "workflows" / "bace2-raw-state-audit.yml"
WAVE19_PATHS = [
    Path("analysis/run_bace2_raw_state_audit.py"), Path("analysis/verify_bace2_raw_state_audit.py"),
    Path("analysis/test_bace2_raw_state_audit.py"), Path("analysis/bace2-raw-state-audit-run-2026-12-19"),
    Path(".github/workflows/bace2-raw-state-audit.yml"), Path("README.md"), Path("analysis/README.md"),
    Path("analysis/verify_wave_receipts.py"), Path("analysis/test_verify_wave_receipts.py"),
]


def load(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def tree_hashes(root: Path) -> dict[str, str]:
    if root.is_file():
        return {root.name: hashlib.sha256(root.read_bytes()).hexdigest()}
    return {path.relative_to(root).as_posix(): hashlib.sha256(path.read_bytes()).hexdigest() for path in root.rglob("*") if path.is_file()}


def copy_current_tree_archive(destination: Path) -> None:
    """Archive HEAD, then overlay the exact uncommitted Wave19 working-tree files."""
    archive = subprocess.run(["git", "archive", "--format=tar", "HEAD"], cwd=REPO_ROOT, stdout=subprocess.PIPE, check=True).stdout
    with tarfile.open(fileobj=io.BytesIO(archive), mode="r:") as handle:
        handle.extractall(destination, filter="data")
    for relative in WAVE19_PATHS:
        source = REPO_ROOT / relative
        target = destination / relative
        if source.is_dir():
            if target.exists():
                shutil.rmtree(target)
            shutil.copytree(source, target)
        else:
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(source, target)


class Bace2RawStateAuditTests(unittest.TestCase):
    def test_exact_scope_censuses_waters_and_contact_controls(self) -> None:
        source = load(DOSSIER / "source_provenance.json")
        self.assertEqual((source["experimental_entry_count"], source["bace2_receptor_chain_count"], source["declared_scope_chain_count"]), (19, 31, 32))
        self.assertEqual(len(source["scope_chains"]), 32)
        self.assertEqual(source["residue_census_chain_count"], 31)
        self.assertEqual(len(source["residue_census_chains"]), 31)
        self.assertNotIn(("7D5B", "D"), {(row["pdb_id"], row["auth_chain"]) for row in source["residue_census_chains"]})
        self.assertEqual(sum(row["role"] == "donor_receptor" for row in source["scope_chains"]), 30)
        self.assertEqual(source["scope_chains"][-1], {"pdb_id": "7D5B", "auth_chain": "D", "role": "target_helper_separate"})
        self.assertEqual(set(source["structures"]), set(verifier.PDBS))
        for pdb, row in source["structures"].items():
            raw = verifier.raw_path(REPO_ROOT, pdb)
            self.assertEqual((row["bytes"], row["sha256"]), (raw.stat().st_size, hashlib.sha256(raw.read_bytes()).hexdigest()))
            self.assertTrue(row["entity_mappings"]["1"]["three_letter_sequence"])
            self.assertTrue(row["full_author_label_insertion_chain_mappings"])
        side = load(DOSSIER / "sidechain_state_census.json")
        alt = load(DOSSIER / "altloc_state_census.json")
        self.assertEqual((side["row_count"], alt["row_count"]), (248, 465))
        self.assertEqual((side["scope_chain_count"], alt["scope_chain_count"]), (31, 31))
        self.assertEqual(len(side["rows"]), 248)
        self.assertEqual(len(alt["rows"]), 465)
        self.assertEqual(len({row["row_id"] for row in side["rows"]}), 248)
        self.assertEqual(len({row["row_id"] for row in alt["rows"]}), 465)
        self.assertFalse(any(row["pdb_id"] == "7D5B" and row["auth_chain"] == "D" for row in side["rows"] + alt["rows"]))
        self.assertTrue(all(row["clearance"] == "DONOR_COVERAGE_ONLY_NO_CLEARANCE" for row in side["rows"] if row["chain_role"] == "donor_receptor"))
        target = load(DOSSIER / "target_state_coherence.json")
        self.assertEqual(target["uniform_altloc_heavy_atom_counts"], {"A": 117, "B": 117})
        controls = target["exact_contact_controls"]
        self.assertEqual([controls["ILE:134"][state]["contact_pair_count"] for state in ["A", "B"]], [8, 1])
        self.assertEqual([controls["ILE:134"][state]["minimum_control_distance_angstrom_4dp"] for state in ["A", "B"]], [3.6606, 3.7172])
        self.assertEqual([controls["THR:245"][state]["contact_pair_count"] for state in ["A", "B"]], [14, 14])
        self.assertEqual([controls["THR:245"][state]["minimum_control_distance_angstrom_4dp"] for state in ["A", "B"]], [3.3141, 3.4723])
        self.assertEqual(controls["THR:245"]["A"]["control_atom"], "CG2")
        self.assertEqual(controls["THR:245"]["B"]["control_atom"], "OG1")
        self.assertEqual(target["water_summary"]["positive"], 355)
        self.assertEqual(target["water_summary"]["full"], 342)
        self.assertEqual(target["water_summary"]["partial"], 13)
        self.assertEqual(target["water_summary"]["displaced_full"], 12)
        self.assertEqual([row["atom"]["auth_seq"] for row in target["partial_waters"]], verifier.PARTIAL_WATER_IDS)
        self.assertEqual([row["atom"]["auth_seq"] for row in target["displaced_sensitivity_waters"]], verifier.DISPLACED_WATER_IDS)
        self.assertEqual(target["chain_D_helper_water_count"], 180)
        self.assertEqual(target["candidate_state_count"], 4)
        self.assertEqual(target["eligible_state_count"], 0)
        self.assertEqual(target["new_altloc_candidate_combinations_generated"], 0)
        water = load(DOSSIER / "water_state_inventory.json")
        self.assertEqual(water["water_oxygen_record_count"], 6426)
        self.assertEqual(water["declared_scope_water_oxygen_count"], 4260)
        self.assertEqual(len(water["waters"]), 6426)
        self.assertEqual(len({row["water_id"] for row in water["waters"]}), 6426)
        self.assertEqual(water["water_identity_sha256"], verifier.EXPECTED_WATER_IDENTITY_SHA256)
        self.assertEqual(water["expected_water_chain_counts"], verifier.EXPECTED_WATER_CHAIN_COUNTS)
        self.assertEqual(len(water["expected_water_chain_counts"]), 55)
        self.assertEqual(water["expected_water_chain_counts"]["7D5B:D"], 180)
        clearance = load(DOSSIER / "clearance_assessment.json")
        self.assertEqual(len(clearance["chain_assessments"]), 31)
        self.assertEqual(clearance["helper_control_ledger"], {"pdb_id": "7D5B", "auth_chain": "D", "sidechain_row_count": 0, "altloc_row_count": 0, "water_oxygen_count": 180, "clearance": "HELPER_SEPARATE_NO_CLEARANCE"})

    def test_water_identity_digest_binds_every_canonical_field(self) -> None:
        atom = {field: f"raw_{field}" for field in verifier.WATER_IDENTITY_FIELDS}
        identity = verifier.water_identity_record("7D5B", atom)
        self.assertEqual(set(identity), {"pdb_id"} | set(verifier.WATER_IDENTITY_FIELDS))
        waters = [{"pdb_id": "7D5B", "atom": atom}]
        baseline = verifier.water_identity_digest(waters)
        for field in ("pdb_id", *verifier.WATER_IDENTITY_FIELDS):
            with self.subTest(field=field):
                changed = copy.deepcopy(waters)
                target = changed[0] if field == "pdb_id" else changed[0]["atom"]
                target[field] = f"mutated_{field}"
                self.assertNotEqual(verifier.water_identity_digest(changed), baseline, field)

    def test_wholly_unobserved_residues_keep_full_missing_inventories(self) -> None:
        side = load(DOSSIER / "sidechain_state_census.json")["rows"]
        alt = load(DOSSIER / "altloc_state_census.json")["rows"]
        expected = {
            "3ZKS:A:ARG28": (side, 11, ["C", "CA", "CB", "CD", "CG", "CZ", "N", "NE", "NH1", "NH2", "O"], ["CB", "CD", "CG", "CZ", "NE", "NH1", "NH2"]),
            "4BEL:B:SER265": (alt, 6, ["C", "CA", "CB", "N", "O", "OG"], ["CB", "OG"]),
        }
        for row_id, (rows, required_count, required_heavy, required_sidechain) in expected.items():
            row = next(row for row in rows if row["row_id"] == row_id)
            self.assertEqual(row["mapping_status"], "SEQUENCE_MAP_WHOLE_RESIDUE_UNOBSERVED")
            self.assertIsNone(row["donor_auth_seq"])
            self.assertIsNotNone(row["donor_pdb_seq_num"])
            self.assertEqual(row["deposited_state_count"], 0)
            state = row["deposited_states"]["whole_residue_unobserved"]
            self.assertEqual(state["required_standard_heavy_atom_count"], required_count)
            self.assertEqual(state["deposited_standard_heavy_record_count"], 0)
            self.assertEqual(state["positive_occupancy_standard_heavy_record_count"], 0)
            self.assertEqual(state["observed_standard_heavy_atom_names"], [])
            self.assertEqual(state["missing_standard_heavy_atom_names"], required_heavy)
            self.assertEqual(state["observed_sidechain_heavy_atom_names"], [])
            self.assertEqual(state["missing_sidechain_heavy_atom_names"], required_sidechain)
            self.assertFalse(state["complete_positive_occupancy_standard_heavy_state"])
            self.assertFalse(state["complete_positive_occupancy_sidechain_state"])
        source = load(DOSSIER / "source_provenance.json")
        arg_scheme = next(row for row in source["structures"]["3ZKS"]["full_author_label_insertion_chain_mappings"]["A"] if row["pdb_seq_num"] == "28")
        self.assertIsNone(arg_scheme["auth_seq"])
        self.assertEqual(arg_scheme["pdb_seq_num"], "28")

    def test_cif_parser_separators_quotes_multiline_and_partial_rows(self) -> None:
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
        with self.assertRaisesRegex(ValueError, "incomplete trailing mmCIF demo row"):
            verifier.cif_rows("loop_\n_demo.a\n_demo.b\n1\n", "demo")

    def test_cif_reserved_words_remain_values_when_quoted_or_multiline(self) -> None:
        reserved = ("loop_", "_value", "data_", "save_", "stop_")
        quoted = "\n".join(f"'{value}'" for value in reserved)
        multiline = "\n".join(f";{value}\n;" for value in reserved)
        text = f"loop_\n_demo.a\n{quoted}\n{multiline}\nstop_\n"
        self.assertEqual(
            verifier.cif_rows(text, "demo"),
            [{"a": value} for value in (*reserved, *reserved)],
        )

    def test_standalone_offline_cli_and_external_receipt_pin(self) -> None:
        expected = hashlib.sha256((DOSSIER / "receipt.json").read_bytes()).hexdigest()
        result = verifier.verify_dossier(expected_receipt_sha256=expected)
        self.assertTrue(result["ok"])
        self.assertFalse(result["network_fetch_performed"])
        self.assertEqual([result[key] for key in ["experimental_entries_reparsed", "bace2_receptor_chains", "scope_chains", "sidechain_rows", "altloc_rows", "water_oxygens", "scope_water_oxygens", "target_positive_waters", "target_full_waters", "target_partial_waters", "target_displaced_full_waters", "canonical_files_verified", "mutation_cases_documented", "mutation_cases_executed"]], [19, 31, 32, 248, 465, 6426, 4260, 355, 342, 13, 12, 17, 58, 0])
        command = [sys.executable, "-B", str(ANALYSIS / "verify_bace2_raw_state_audit.py"), "--offline", "--receipt-sha256", expected, "--mutation-tests", "--json"]
        completed = subprocess.run(command, capture_output=True, text=True, check=False)
        self.assertEqual(completed.returncode, 0, completed.stderr)
        self.assertEqual(completed.stderr, "")
        self.assertEqual(json.loads(completed.stdout)["sidechain_rows"], 248)
        self.assertEqual(json.loads(completed.stdout)["mutation_cases_executed"], len(verifier.MUTATION_CASES))
        with self.assertRaisesRegex(ValueError, "receipt SHA-256 mismatch"):
            verifier.verify_dossier(expected_receipt_sha256="0" * 64)
        missing = subprocess.run([sys.executable, "-B", str(ANALYSIS / "verify_bace2_raw_state_audit.py"), "--offline", "--json"], capture_output=True, text=True, check=False)
        self.assertNotEqual(missing.returncode, 0)

    def test_expanded_mutation_cases_reproduce_committed_output(self) -> None:
        result = verifier.run_mutation_tests(REPO_ROOT, DOSSIER)
        self.assertEqual(result, load(DOSSIER / "verification" / "mutation_results.json"))
        self.assertEqual(result["case_count"], result["passed_count"], len(verifier.MUTATION_CASES))
        self.assertTrue(result["all_passed"])
        self.assertEqual([row["case"] for row in result["cases"]], list(verifier.MUTATION_CASES))
        self.assertTrue(all(row["detected"] and row["passed"] and row["evidence"] for row in result["cases"]))

    def test_stored_mutation_case_names_require_exact_order_without_harness(self) -> None:
        valid = {
            "schema": verifier.SCHEMAS["verification/mutation_results.json"],
            "baseline_verification_ok": True,
            "case_count": len(verifier.MUTATION_CASES),
            "passed_count": len(verifier.MUTATION_CASES),
            "all_passed": True,
            "cases": [
                {"case": name, "detected": True, "evidence": "standalone validation fixture", "passed": True}
                for name in verifier.MUTATION_CASES
            ],
            "required_mutation_coverage": list(verifier.MUTATION_CASES),
            "temporary_mutated_dossiers_retained": False,
            "raw_sources_modified": False,
            "historical_artifacts_modified": False,
        }
        verifier.validate_mutation_document(valid)
        mutations = {
            "renamed": lambda value: value["cases"][0].update(case="renamed_case"),
            "duplicated": lambda value: value["cases"].__setitem__(1, copy.deepcopy(value["cases"][0])),
            "omitted": lambda value: value["cases"].pop(),
            "reordered": lambda value: value["cases"].__setitem__(slice(0, 2), reversed(value["cases"][:2])),
        }
        for name, mutate in mutations.items():
            with self.subTest(mutation=name):
                changed = copy.deepcopy(valid)
                mutate(changed)
                with self.assertRaisesRegex(ValueError, "mutation case names/order drift"):
                    verifier.validate_mutation_document(changed)

    def test_no_actions_blockers_gap_noninterference_and_accounting(self) -> None:
        manifest = load(DOSSIER / "run_manifest.json")
        receipt = load(DOSSIER / "receipt.json")
        blockers = load(DOSSIER / "blocker_register.json")
        self.assertEqual((blockers["scoped_wave12_blocker_count"], blockers["full_wave13_blocker_count"]), (12, 19))
        self.assertEqual(len(blockers["scoped_wave12_blockers"]), 12)
        self.assertEqual(len(blockers["full_wave13_blockers"]), 19)
        self.assertEqual(blockers["candidate_state_count"], 4)
        self.assertEqual(blockers["eligible_state_count"], 0)
        self.assertEqual(len(blockers["four_ineligible_candidates"]), 4)
        gap = load(DOSSIER / "gap_noninterference.json")
        self.assertEqual([gap[key] for key in ["gap_count", "residue_count", "heavy_atom_count", "attached_hydrogen_count", "atom_anchor_bound_count", "certified_gap_count", "wave18_derivative_blocker_count"]], [3, 16, 104, 97, 208, 0, 19])
        self.assertEqual(set(gap["gap_classifications"].values()), {"UNKNOWN"})
        self.assertTrue(gap["noninterference"])
        for document in [manifest, receipt]:
            self.assertEqual(document["model_accounting"], {"consumed_total": 10, "global_model_cap": 30, "remaining_global_cap": 20, "new_wave19_models": 0})
            self.assertEqual(document["candidate_state_count"], 4)
            self.assertEqual(document["eligible_state_count"], 0)
            self.assertEqual(document["actual_docking_run_count"], 0)
            self.assertEqual(document["candidate_promotion_count"], 0)
            self.assertEqual(document["new_altloc_candidate_combination_count"], 0)
            self.assertEqual(document["next_modeling_scope"], "not_authorized")
            self.assertFalse(document["acceptance"]["passed"])
        no_actions = load(DOSSIER / "raw_outputs" / "no_actions.json")
        self.assertEqual(no_actions["models_consumed_total"], 10)
        self.assertEqual(no_actions["models_remaining"], 20)
        self.assertFalse(no_actions["coordinate_transfer_invoked"])
        self.assertFalse(no_actions["coordinate_generation_invoked"])
        self.assertFalse(no_actions["docking_engine_invoked"])

    def test_deterministic_clean_regeneration_and_historical_immutability(self) -> None:
        protected = [REPO_ROOT / relative for relative in verifier.RAW_DIRS.values()] + [verifier.WAVE12, verifier.WAVE13, verifier.WAVE17, verifier.WAVE18]
        before = {str(path): tree_hashes(path) for path in protected}
        with tempfile.TemporaryDirectory(prefix="wave19-clean-") as tmp:
            out = Path(tmp) / "dossier"
            env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONNOUSERSITE="1", PYTHONPATH="")
            for mode in ["--execute", "--finalize"]:
                completed = subprocess.run([sys.executable, "-B", "-S", str(ANALYSIS / "run_bace2_raw_state_audit.py"), mode, "--out", str(out)], cwd=tmp, env=env, capture_output=True, text=True, check=False)
                self.assertEqual(completed.returncode, 0, completed.stderr)
            self.assertEqual(tree_hashes(out), tree_hashes(DOSSIER))
        self.assertEqual(before, {str(path): tree_hashes(path) for path in protected})

    def test_exact_current_archive_relocated_cli_is_byte_identical(self) -> None:
        expected = hashlib.sha256((DOSSIER / "receipt.json").read_bytes()).hexdigest()
        with tempfile.TemporaryDirectory(prefix="wave19-relocated-archive-") as tmp:
            moved = Path(tmp) / "checkout"
            moved.mkdir()
            copy_current_tree_archive(moved)
            moved_dossier = moved / DOSSIER.relative_to(REPO_ROOT)
            command = [sys.executable, "-B", str(moved / "analysis" / "verify_bace2_raw_state_audit.py"), "--repo-root", str(moved), "--dossier", str(moved_dossier), "--offline", "--receipt-sha256", expected, "--json"]
            before = tree_hashes(moved)
            completed = subprocess.run(command, cwd=tmp, env=dict(os.environ, PYTHONPATH="", PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1"), capture_output=True, text=True, check=False)
            self.assertEqual(completed.returncode, 0, completed.stderr)
            self.assertEqual(completed.stderr, "")
            self.assertNotIn(str(REPO_ROOT), completed.stdout)
            result = json.loads(completed.stdout)
            self.assertEqual((result["repo_root"], result["dossier_root"]), (str(moved), str(moved_dossier)))
            self.assertEqual((result["sidechain_rows"], result["altloc_rows"], result["water_oxygens"]), (248, 465, 6426))
            for relative in WAVE19_PATHS:
                self.assertEqual(tree_hashes(REPO_ROOT / relative), tree_hashes(moved / relative), relative.as_posix())
            self.assertEqual(before, tree_hashes(moved))

    def test_ci_readmes_and_additive_unified_lane_preserve_14_85_21(self) -> None:
        expected = hashlib.sha256((DOSSIER / "receipt.json").read_bytes()).hexdigest()
        text = WORKFLOW.read_text(encoding="utf-8")
        self.assertIn(f"branches: [main, {verifier.BRANCH}]", text)
        self.assertEqual(text.count("run: python -m pip install numpy rdkit"), 1)
        self.assertEqual(text.count('run: python -B -c "import rdkit; from rdkit import Chem; from rdkit.Chem import inchi; print(rdkit.__version__)"'), 1)
        self.assertEqual(text.count(f"verify_bace2_raw_state_audit.py --offline --receipt-sha256 {expected} --mutation-tests --json"), 1)
        self.assertIn("test_bace2_raw_state_audit.py", text)
        self.assertIn(expected, (REPO_ROOT / "analysis" / "README.md").read_text(encoding="utf-8"))
        result = unified.verify_all_wave_receipts(check_explorer=True)
        self.assertTrue(result["ok"], msg=result["errors"])
        self.assertEqual((result["runs_verified"], result["outputs_verified"], result["tracked_input_pins_verified"]), (14, 85, 21))
        lane = result["additive_wave19_raw_state_audit"]
        self.assertTrue(lane["ok"], msg=lane["errors"])
        self.assertEqual(len(lane["dossiers"]), 1)
        self.assertTrue(lane["dossiers"][0]["verifier_ok"])


if __name__ == "__main__":
    unittest.main()
