"""Adversarial tests for the corrected Wave 12 blocker dossier.

No-pin in-process calls are used only on temporary mutation copies.  Release
verification requires the external workflow/commit receipt pin.
"""
from __future__ import annotations

import copy
import hashlib
import json
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest import mock
from pathlib import Path

ANALYSIS = Path(__file__).resolve().parent
REPO_ROOT = ANALYSIS.parent
if str(ANALYSIS) not in sys.path:
    sys.path.insert(0, str(ANALYSIS))
import run_bace_verubecestat_redocking as driver
import verify_bace_verubecestat_redocking as verifier

DOSSIER = REPO_ROOT / "analysis" / "bace-verubecestat-redocking-run-2026-12-15"
WORKFLOW = REPO_ROOT / ".github" / "workflows" / "bace-verubecestat-redocking.yml"
MK_EXPORT = Path("/tmp/kilo/bace-wave12/venv/bin/mk_export.py") if Path("/tmp/kilo/bace-wave12/venv/bin/mk_export.py").is_file() else Path(sys.executable).with_name("mk_export.py")


def verify(dossier: Path = DOSSIER, **kwargs):
    return verifier.verify_dossier(dossier, mk_export=MK_EXPORT, **kwargs)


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


def mutate_text(dossier: Path, relative: str, mutation) -> None:
    path = dossier / relative
    path.write_text(mutation(path.read_text(encoding="utf-8")), encoding="utf-8")
    rehash(dossier, relative)


def coordinated_blocker_mutation(dossier: Path, mutation) -> None:
    blockers_path = dossier / "blockers.json"
    blockers_document = load(blockers_path)
    mutation(blockers_document["blockers"])
    write(blockers_path, blockers_document)
    rehash(dossier, "blockers.json")
    mutate_json(dossier, "run_manifest.json", lambda payload: payload.__setitem__("blockers", blockers_document["blockers"]))
    mutate_json(dossier, "raw_outputs/no_docking_runs.json", lambda payload: payload.__setitem__("blocker_codes", [row["code"] for row in blockers_document["blockers"]]))


def falsify_b_contact_altloc(payload) -> None:
    for pair in payload["targets"]["7D5B"]["native_contact_sets"]["B"]:
        if pair["receptor"]["altloc"] == "B":
            pair["receptor"]["altloc"] = "A"
            return
    raise AssertionError("no B-specific native contact found")


class BaceVerubecestatRedockingTests(unittest.TestCase):
    def test_committed_positive_and_production_cli_pin(self) -> None:
        expected = hashlib.sha256((DOSSIER / "receipt.json").read_bytes()).hexdigest()
        result = verify(expected_receipt_sha256=expected)
        self.assertTrue(result["ok"])
        self.assertFalse(result["docking_executed"])
        self.assertEqual(result["planned_runs"], 80)
        self.assertEqual(result["actual_runs"], 0)
        self.assertEqual(result["blockers_verified"], 12)
        proc = subprocess.run([sys.executable, "-B", str(ANALYSIS / "verify_bace_verubecestat_redocking.py"), "--mk-export", str(MK_EXPORT), "--receipt-sha256", expected, "--json"], capture_output=True, text=True, check=False)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(json.loads(proc.stdout)["blockers_verified"], 12)
        missing_pin = subprocess.run([sys.executable, "-B", str(ANALYSIS / "verify_bace_verubecestat_redocking.py"), "--json"], capture_output=True, text=True, check=False)
        self.assertNotEqual(missing_pin.returncode, 0)
        with self.assertRaisesRegex(ValueError, "64 lowercase hexadecimal"):
            verify(expected_receipt_sha256="bad")
        with self.assertRaisesRegex(ValueError, "receipt SHA-256 mismatch"):
            verify(expected_receipt_sha256="0" * 64)

    def test_external_workflow_contains_literal_release_pin(self) -> None:
        text = WORKFLOW.read_text(encoding="utf-8")
        self.assertRegex(text, r"--receipt-sha256 [0-9a-f]{64}")
        self.assertIn("analysis.test_bace_verubecestat_redocking", text)
        self.assertNotIn("PENDING", text)

    def test_whole_residue_absence_declared_ranges_direct(self) -> None:
        for pdb, resname, resseq in [("7D2V", "GLN", 73), ("7D5B", "ARG", 28)]:
            with self.subTest(removed=pdb, residue=resseq):
                atoms, missing = driver.source_atoms(pdb)
                filtered = [a for a in atoms if not (a["chain"] == "A" and a["resname"] == resname and a["resseq"] == str(resseq))]
                audit = driver.audit_atom_inputs(filtered, pdb, missing)
                row = next(row for row in audit["required_residue_audit"]["unresolved"] if row["resname"] == resname and row["resseq"] == str(resseq))
                self.assertEqual(row["missing_heavy_atoms"], sorted(driver.HEAVY[resname]))
                independent = verifier.expected_unresolved(filtered, pdb)
                self.assertEqual(next(row for row in independent if row["resname"] == resname and row["resseq"] == str(resseq))["missing_heavy_atoms"], sorted(verifier.HEAVY[resname]))

    def test_zero_and_partial_zero_occupancy_are_unobserved(self) -> None:
        for pdb, resname, resseq, atom_name in [("7D2V", "GLN", 73, "CA"), ("7D5B", "ARG", 28, "CD")]:
            with self.subTest(pdb=pdb, residue=resseq, atom=atom_name):
                atoms, missing = driver.source_atoms(pdb)
                mutated = [dict(a, occupancy=0.0) if a["chain"] == "A" and a["resname"] == resname and a["resseq"] == str(resseq) and a["atom"] == atom_name else dict(a) for a in atoms]
                audit = driver.audit_atom_inputs(mutated, pdb, missing)
                row = next(row for row in audit["required_residue_audit"]["unresolved"] if row["resname"] == resname and row["resseq"] == str(resseq))
                self.assertIn(atom_name, row["missing_heavy_atoms"])
            with self.subTest(pdb=pdb, residue=resseq, atom=atom_name, zero_rewrite=True):
                with self.assertRaisesRegex(ValueError, "cannot be rewritten docking-eligible"):
                    driver.require_positive_occupancy_inputs(pdb, [f"A:{resname}:{resseq}:{atom_name}:blank"])

    def test_chain_gap_exact_records_and_mutations(self) -> None:
        document = load(DOSSIER / "blockers.json")
        gaps = [row for row in document["blockers"] if row["code"] == "UNRESOLVED_DEPOSITED_CHAIN_GAP"]
        self.assertEqual([(row["pdb_id"], row["range"]) for row in gaps], [("7D2V", "A157-168"), ("7D5B", "A176-182"), ("7D5B", "A286-287"), ("7D5B", "A323-329")])
        with tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, "receptor_preparation.json", lambda p: p["targets"]["7D5B"]["chain_gap_audit"].pop())
            with self.assertRaisesRegex(ValueError, "receptor gap/altloc/completeness audit drift"):
                verify(dossier)

    def test_altloc_complete_inventories_and_negative_mutations(self) -> None:
        native = load(DOSSIER / "native_contacts.json")
        sets = native["targets"]["7D5B"]["native_contact_sets"]
        self.assertEqual(set(sets), {"A", "B"})
        self.assertNotEqual(sets["A"], sets["B"])
        for residue in ["ILE", "THR"]:
            for state in ["A", "B"]:
                self.assertTrue(any(pair["receptor"]["resname"] == residue and pair["receptor"]["altloc"] == state for pair in sets[state]))
        mutations = {
            "B_contact_inventory_deleted": lambda p: p["targets"]["7D5B"]["native_contact_sets"].__setitem__("B", []),
            "B_contact_altloc_falsified": falsify_b_contact_altloc,
            "altloc_B_atoms_deleted": lambda p: p["targets"]["7D5B"]["altloc_audit"][next(i for i, row in enumerate(p["targets"]["7D5B"]["altloc_audit"]) if row["resname"] == "ILE" and row["resseq"] == "134")]["altloc_states"]["B"].__setitem__("atom_keys", []),
            "altloc_occupancy_flipped": lambda p: p["targets"]["7D5B"]["altloc_audit"][next(i for i, row in enumerate(p["targets"]["7D5B"]["altloc_audit"]) if row["resname"] == "ILE" and row["resseq"] == "134")]["altloc_states"]["A"].__setitem__("occupancies", [0.6]),
        }
        for name, mutation in mutations.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                relative = "native_contacts.json" if "contact" in name else "receptor_preparation.json"
                mutate_json(dossier, relative, mutation)
                with self.assertRaisesRegex(ValueError, "native-contact inventory drift|receptor gap/altloc/completeness audit drift"):
                    verify(dossier)

    def test_direct_occupancy_flip_changes_altloc_audit(self) -> None:
        atoms, _ = driver.source_atoms("7D5B")
        mutated = [dict(a, occupancy=0.6 if a["altloc"] == "A" else 0.4) if a["chain"] == "A" and a["resname"] == "ILE" and a["resseq"] == "134" and a["altloc"] in {"A", "B"} else dict(a) for a in atoms]
        contacts = driver.contact_pairs(mutated, "7D5B", "A")[1] | driver.contact_pairs(mutated, "7D5B", "B")[1]
        audit, blockers = verifier.expected_altloc_audit(mutated, contacts)
        row = next(row for row in audit if row["resname"] == "ILE" and row["resseq"] == "134")
        self.assertEqual(row["altloc_states"]["A"]["occupancies"], [0.6])
        self.assertEqual(row["altloc_states"]["B"]["occupancies"], [0.4])
        self.assertFalse(row["equal_occupancy_native_contact_altlocs_unresolved"])
        self.assertNotIn("ILE A 134", [row["residue"] for row in blockers])

    def test_duplicate_water_direct_and_dossier(self) -> None:
        atoms, _ = driver.source_atoms("7D5B")
        water = next(a for a in atoms if a["chain"] == "A" and a["resname"] == "HOH" and a["atom"] == "O")
        with self.assertRaisesRegex(ValueError, "duplicate oxygen/residue/altloc water records"):
            driver.audit_water_inputs(atoms + [dict(water)], "7D5B")
        xaperone_water = next(a for a in atoms if a["chain"] == "D" and a["resname"] == "HOH" and a["atom"] == "O")
        with self.assertRaisesRegex(ValueError, "duplicate Xaperone-chain oxygen/residue/altloc water records"):
            driver.audit_atom_inputs(atoms + [dict(xaperone_water)], "7D5B", [])
        with tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, "receptor_preparation.json", lambda p: p["targets"]["7D5B"]["waters"].append(copy.deepcopy(p["targets"]["7D5B"]["waters"][0])))
            with self.assertRaisesRegex(ValueError, "unique water inventory drift"):
                verify(dossier)

    def test_blocker_substitution_duplicate_deletion_reorder(self) -> None:
        mutations = {
            "substitution": lambda rows: rows[0].__setitem__("range", "A157-167"),
            "duplicate": lambda rows: rows.insert(1, copy.deepcopy(rows[0])),
            "deletion": lambda rows: rows.pop(0),
            "reorder": lambda rows: rows.__setitem__(slice(0, 2), [rows[1], rows[0]]),
        }
        for name, mutation in mutations.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                coordinated_blocker_mutation(dossier, mutation)
                with self.assertRaisesRegex(ValueError, "independently derived exact blocker list/order drift"):
                    verify(dossier)

    def test_manifest_blocker_list_must_equal_blockers_document(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, "run_manifest.json", lambda p: p["blockers"].pop())
            with self.assertRaisesRegex(ValueError, "manifest/no-run blocker lists differ"):
                verify(dossier)

    def test_pdbqt_bare_atom_and_topology_corruption(self) -> None:
        relative = "prepared_ligand/7D2V_66F_native.pdbqt"
        mutations = {
            "bare_ATOM": lambda text: text.replace("ATOM      1", "ATOM", 1),
            "deleted_TORSDOF": lambda text: text.replace("TORSDOF 3\n", ""),
            "deleted_ENDBRANCH": lambda text: text.replace("ENDBRANCH   1   8\n", "", 1),
            "branch_corruption": lambda text: text.replace("BRANCH   1   8", "BRANCH   1   9", 1),
        }
        for name, mutation in mutations.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                mutate_text(dossier, relative, mutation)
                with self.assertRaises(ValueError):
                    verify(dossier)

    def test_pdbqt_index_type_reorder_duplicate_corruption(self) -> None:
        relative = "prepared_ligand/7D2V_66F_native.pdbqt"
        def reorder(text):
            lines = text.splitlines()
            indices = [i for i, line in enumerate(lines) if line.startswith("ATOM")][:2]
            lines[indices[0]], lines[indices[1]] = lines[indices[1]], lines[indices[0]]
            return "\n".join(lines) + "\n"
        mutations = {
            "INDEX_MAP_corruption": lambda text: text.replace("REMARK INDEX MAP 1 1", "REMARK INDEX MAP 1 2", 1),
            "SMILES_IDX_corruption": lambda text: text.replace("REMARK SMILES IDX 8 1", "REMARK SMILES IDX 8 2", 1),
            "atom_type_corruption": lambda text: text.replace("+0.018 A ", "+0.018 C ", 1),
            "atom_reorder": reorder,
            "atom_duplicate": lambda text: text.replace("ATOM      2", "ATOM      1", 1),
        }
        for name, mutation in mutations.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                mutate_text(dossier, relative, mutation)
                with self.assertRaisesRegex(ValueError, "PDBQT|SMILES|INDEX MAP"):
                    verify(dossier)

    def test_fresh_export_invoked_for_both_targets_and_retained_comparison(self) -> None:
        expected = hashlib.sha256((DOSSIER / "receipt.json").read_bytes()).hexdigest()
        with mock.patch.object(verifier.subprocess, "run", wraps=subprocess.run) as exporter:
            verify(expected_receipt_sha256=expected)
        calls = [call for call in exporter.call_args_list if call.args and "mk_export.py" in call.args[0][0]]
        self.assertEqual(len(calls), 2)
        for call in calls:
            command = call.args[0]
            self.assertEqual(command[2], "-s")
            fresh_path = Path(command[3])
            self.assertIn("bace-wave12-fresh-export-", fresh_path.parts[-2])
            self.assertNotEqual(fresh_path, DOSSIER / command[1].split("/")[-1])
            self.assertFalse(fresh_path.exists(), "fresh export must remain temporary and be removed")

    def test_smiles_idx_and_h_parent_exact_mutations_fresh_export(self) -> None:
        relative = "prepared_ligand/7D2V_66F_native.pdbqt"
        mutations = {
            "SMILES_IDX_exact_swap": lambda text: text.replace("REMARK SMILES IDX 8 1 9 2", "REMARK SMILES IDX 8 2 9 1", 1),
            "H_PARENT_exact_parent_swap": lambda text: text.replace("REMARK H PARENT 4 19 4 20 11 24", "REMARK H PARENT 11 19 4 20 11 24", 1),
            "H_PARENT_hydrogen_swap": lambda text: text.replace("REMARK H PARENT 4 19 4 20", "REMARK H PARENT 4 20 4 19", 1),
            "INDEX_MAP_hydrogen_swap": lambda text: text.replace("34 19 35 20", "35 19 34 20", 1),
        }
        for name, mutation in mutations.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                mutate_text(dossier, relative, mutation)
                with mock.patch.object(verifier.subprocess, "run", wraps=subprocess.run) as exporter:
                    with self.assertRaisesRegex(ValueError, "heavy-coordinate|H PARENT chemical parent|polar-H|SMILES/native|fresh/retained"):
                        verify(dossier)
                self.assertTrue(any(call.args and "mk_export.py" in call.args[0][0] for call in exporter.call_args_list), name)

    def test_execution_log_semantics_and_exact_report_hash(self) -> None:
        with self.subTest("execution success fabrication"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            relative = "provenance/scientific-driver-execution.log"
            (dossier / relative).write_text('{"actual_runs":1,"docking_executed":true,"native_ligand_pdbqt_validated":["7D2V","7D5B"],"planned_runs":80,"status":"success"}', encoding="utf-8")
            rehash(dossier, relative)
            with self.assertRaisesRegex(ValueError, "scientific-driver execution semantics drift"):
                verify(dossier)
        with self.subTest("report appended RMSD success"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            relative = "VERUBECESTAT_REDOCKING.md"
            mutate_text(dossier, relative, lambda text: text + "\nRMSD 1.0 A; docking succeeded.\n")
            with self.assertRaisesRegex(ValueError, "exact report hash drift"):
                verify(dossier)

    def test_diagnostic_pdb_pqr_structural_parse_negative(self) -> None:
        for relative in ["prepared_receptors/diagnostic/7D2V_deprotonated_reference_pdb2pqr_attempt.pdb", "prepared_receptors/diagnostic/7D2V_deprotonated_reference_pdb2pqr_attempt.pqr"]:
            with self.subTest(relative=relative), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                mutate_text(dossier, relative, lambda text: "ATOM truncated stale text\n")
                with self.assertRaisesRegex(ValueError, "diagnostic|truncated"):
                    verify(dossier)

    def test_top_level_schema_and_keys_for_every_json_document(self) -> None:
        for relative in sorted(verifier.SCHEMAS):
            for operation in ["wrong_schema", "missing_key", "extra_key"]:
                with self.subTest(relative=relative, operation=operation), tempfile.TemporaryDirectory() as tmp:
                    dossier = copy_dossier(Path(tmp))
                    path = dossier / relative
                    payload = load(path)
                    if operation == "wrong_schema":
                        payload["schema"] = "wrong/schema"
                    elif operation == "missing_key":
                        payload.pop(sorted(key for key in payload if key != "schema")[0])
                    else:
                        payload["unexpected_extra_key"] = True
                    write(path, payload)
                    if relative != "receipt.json":
                        rehash(dossier, relative)
                    with self.assertRaisesRegex(ValueError, "top-level keys/schema drift"):
                        verify(dossier)

    def test_security_relevant_nested_keys(self) -> None:
        cases = {
            "run_manifest.json": lambda p: p["settings"].__setitem__("unexpected", True),
            "ligand_preparation.json": lambda p: p["targets"]["7D2V"]["pdbqt_validation"].pop("torsdof"),
            "native_contacts.json": lambda p: p["targets"]["7D2V"].__setitem__("unexpected", True),
            "receptor_preparation.json": lambda p: p["targets"]["7D5B"]["waters"][0].__setitem__("unexpected", True),
            "blockers.json": lambda p: p["blockers"][0].__setitem__("unexpected", True),
            "provenance/packages.json": lambda p: p["packages"][0].__setitem__("unexpected", True),
            "provenance/commands.json": lambda p: p.__setitem__("mutation_test_pin_policy", "unpinned production allowed"),
        }
        for relative, mutation in cases.items():
            with self.subTest(relative=relative), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                mutate_json(dossier, relative, mutation)
                with self.assertRaises(ValueError):
                    verify(dossier)

    def test_duplicate_key_nonfinite_and_unexpected_inventory(self) -> None:
        with self.subTest("duplicate JSON key"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            relative = "run_manifest.json"
            mutate_text(dossier, relative, lambda text: text.replace("{", '{"docking_executed":false,', 1))
            with self.assertRaisesRegex(ValueError, "duplicate JSON key"):
                verify(dossier)
        with self.subTest("nonfinite JSON"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            relative = "run_manifest.json"
            mutate_text(dossier, relative, lambda text: text.replace('"run_count": 0', '"run_count": NaN', 1))
            with self.assertRaisesRegex(ValueError, "non-finite JSON"):
                verify(dossier)
        with self.subTest("unexpected file"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            (dossier / "unexpected.txt").write_text("unexpected", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "file/directory pins|inventory"):
                verify(dossier)

    def test_failed_rerun_invalidates_stale_receipt_and_report(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "dossier"
            out.mkdir()
            (out / "receipt.json").write_text("stale", encoding="utf-8")
            (out / "VERUBECESTAT_REDOCKING.md").write_text("stale", encoding="utf-8")
            (out / "keep.txt").write_text("keep", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "tool bin directory is incomplete"):
                driver.scientific_run(Path(tmp) / "missing-tools", out=out)
            self.assertFalse((out / "receipt.json").exists())
            self.assertFalse((out / "VERUBECESTAT_REDOCKING.md").exists())
            self.assertTrue((out / "keep.txt").exists())


if __name__ == "__main__":
    unittest.main()
