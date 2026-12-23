"""Focused adversarial tests for the additive ESMFold2 BACE hypotheses dossier."""
from __future__ import annotations

import copy
import hashlib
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
import run_bace_esmfold2_hypotheses as driver
import verify_bace_esmfold2_hypotheses as verifier

RAW = REPO_ROOT / "analysis" / "bace-esmfold2-hypotheses-raw-2026-12-17"
DOSSIER = REPO_ROOT / "analysis" / "bace-esmfold2-hypotheses-run-2026-12-17"
WORKFLOW = REPO_ROOT / ".github" / "workflows" / "bace-esmfold2-hypotheses.yml"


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
    return target


def copy_raw(parent: Path) -> Path:
    target = parent / "raw"
    shutil.copytree(RAW, target)
    for path in target.rglob("*"):
        if path.is_file():
            path.chmod(path.stat().st_mode | 0o200)
    return target


def rehash_output(dossier: Path, relative: str) -> None:
    path = dossier / relative
    receipt_path = dossier / "receipt.json"
    receipt = load(receipt_path)
    receipt["outputs"][relative] = meta(path)
    write(receipt_path, receipt)


def raw_pins(raw_dir: Path) -> tuple[dict, dict]:
    files = sorted(p for p in raw_dir.rglob("*") if p.is_file())
    pins = {p.relative_to(raw_dir).as_posix(): meta(p) for p in files}
    tree = "".join(f"{p.relative_to(raw_dir).as_posix()}\0{sha(p)}\n" for p in files)
    return pins, {"file_count": len(files), "tree_sha256": hashlib.sha256(tree.encode()).hexdigest()}


def repin_raw(dossier: Path, raw_dir: Path) -> tuple[dict, dict]:
    pins, tree = raw_pins(raw_dir)
    receipt_path = dossier / "receipt.json"
    receipt = load(receipt_path)
    receipt["raw_artifacts"] = pins
    receipt["raw_tree"] = tree
    write(receipt_path, receipt)
    return pins, tree


def verify(dossier: Path, raw_dir: Path = RAW, expected: str | None = None, docs: bool = False):
    return verifier.verify_dossier(dossier=dossier, raw_dir=raw_dir, repo_root=REPO_ROOT,
                                   expected_receipt_sha256=expected, validate_docs=docs)


def mutate_receipt(dossier: Path, mutator) -> None:
    path = dossier / "receipt.json"
    receipt = load(path)
    mutator(receipt)
    write(path, receipt)


def mutate_output(dossier: Path, relative: str, mutator) -> None:
    path = dossier / relative
    if relative.endswith(".json"):
        payload = load(path)
        mutator(payload)
        write(path, payload)
    else:
        text = path.read_text(encoding="utf-8")
        path.write_text(mutator(text), encoding="utf-8")
    rehash_output(dossier, relative)


def swap_ligand_atoms_in_prediction(path: Path, atom_a: str, atom_b: str) -> None:
    lines = path.read_text(encoding="utf-8").splitlines()
    start = next(i for i, line in enumerate(lines) if line.startswith("_atom_site."))
    cols = []
    i = start
    while i < len(lines) and lines[i].startswith("_atom_site."):
        cols.append(lines[i].strip())
        i += 1
    comp_idx = cols.index("_atom_site.auth_comp_id")
    atom_idx = cols.index("_atom_site.auth_atom_id")
    xyz_idx = [cols.index("_atom_site.Cartn_x"), cols.index("_atom_site.Cartn_y"), cols.index("_atom_site.Cartn_z")]
    found = {}
    while i < len(lines) and lines[i].strip() and not lines[i].startswith(("#", "loop_", "_")):
        vals = lines[i].split()
        if len(vals) == len(cols) and vals[comp_idx] == "66F" and vals[atom_idx] in (atom_a, atom_b):
            found[vals[atom_idx]] = (i, vals)
        i += 1
    if set(found) != {atom_a, atom_b}:
        raise AssertionError("ligand atoms not found in prediction cif")
    coords_a = [found[atom_a][1][j] for j in xyz_idx]
    coords_b = [found[atom_b][1][j] for j in xyz_idx]
    for j, value in zip(xyz_idx, coords_b):
        lines[found[atom_a][0]].split()
    row_a = found[atom_a][1]
    row_b = found[atom_b][1]
    for j, value in zip(xyz_idx, coords_b):
        row_a[j] = value
    for j, value in zip(xyz_idx, coords_a):
        row_b[j] = value
    lines[found[atom_a][0]] = " ".join(row_a)
    lines[found[atom_b][0]] = " ".join(row_b)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


class TestBaceEsmfold2Hypotheses(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.receipt_sha = sha(DOSSIER / "receipt.json")

    def test_committed_dossier_verifies_and_counts(self):
        result = verify(DOSSIER, expected=self.receipt_sha, docs=False)
        self.assertTrue(result["ok"])
        self.assertEqual(result["receipt_sha256"], self.receipt_sha)
        self.assertEqual(result["raw_file_count"], 59)
        self.assertEqual(result["successful_validated_models"], 4)
        self.assertEqual(result["coordinate_cif_count"], 5)
        self.assertEqual(result["complete_but_unvalidated_coordinate_cif_count"], 1)
        self.assertFalse(result["docking_eligible"])
        self.assertEqual(result["eligible_receptor_states"], 0)
        self.assertEqual(result["remaining_global_model_slots"], 24)
        self.assertEqual(result["wave13_blockers_unresolved"], 19)

    def test_committed_dossier_verifies_with_public_docs(self):
        result = verify(DOSSIER, expected=self.receipt_sha, docs=True)
        self.assertTrue(result["ok"])

    def test_rdkit_ligand_recomputation_mandatory(self):
        self.assertTrue(verifier.rdkit_ready(), "RDKit must be importable for the Wave15 ESMFold2 suite")
        workflow = WORKFLOW.read_text(encoding="utf-8")
        self.assertIn("python -m pip install numpy rdkit", workflow)
        self.assertIn("Assert mandatory RDKit availability", workflow)
        self.assertIn("from rdkit import Chem", workflow)
        result = verify(DOSSIER, expected=self.receipt_sha, docs=False)
        self.assertTrue(result["rdkit_recomputed"])
        with mock.patch.object(verifier, "rdkit_ready", return_value=False):
            with self.assertRaisesRegex(ValueError, "RDKit is required"):
                verify(DOSSIER, expected=self.receipt_sha, docs=False)
        with tempfile.TemporaryDirectory() as td:
            shadow = Path(td)
            (shadow / "rdkit").mkdir()
            (shadow / "rdkit" / "__init__.py").write_text("raise ImportError('blocked rdkit')\n", encoding="utf-8")
            env = os.environ.copy()
            env["PYTHONPATH"] = str(shadow) + os.pathsep + str(ANALYSIS)
            proc = subprocess.run(
                [sys.executable, "-B", str(ANALYSIS / "verify_bace_esmfold2_hypotheses.py"),
                 "--receipt-sha256", self.receipt_sha, "--json", "--no-docs-check"],
                cwd=REPO_ROOT, env=env, capture_output=True, text=True)
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("RDKit is required", proc.stdout + proc.stderr)

    def test_regeneration_no_clobber_deterministic(self):
        with tempfile.TemporaryDirectory() as td:
            out = Path(td) / "new-root"
            driver.main(["--raw-dir", str(RAW), "--out-dir", str(out), "--repo-root", str(REPO_ROOT)])
            self.assertEqual(sha(out / "receipt.json"), self.receipt_sha)
            for relative in verifier.RUN_FILES:
                self.assertEqual(sha(out / relative), sha(DOSSIER / relative))
            with self.assertRaises(FileExistsError):
                driver.main(["--raw-dir", str(RAW), "--out-dir", str(out), "--repo-root", str(REPO_ROOT)])
            driver.main(["--raw-dir", str(RAW), "--out-dir", str(out), "--repo-root", str(REPO_ROOT), "--force"])
            self.assertEqual(sha(out / "receipt.json"), self.receipt_sha)

    def test_dropped_success_prediction_fails_raw_inventory(self):
        with tempfile.TemporaryDirectory() as td:
            raw = copy_raw(Path(td))
            dossier = copy_dossier(Path(td))
            (raw / "predictions" / "7D5B_seed20261220" / "prediction.cif").unlink()
            with self.assertRaises(ValueError):
                verify(dossier, raw_dir=raw)

    def test_dropped_model_from_validation_document_fails(self):
        with tempfile.TemporaryDirectory() as td:
            dossier = copy_dossier(Path(td))
            mutate_output(dossier, "model_validation.json",
                          lambda d: d["models"].pop("7D5B_seed20261221"))
            with self.assertRaises(ValueError):
                verify(dossier)

    def test_failed_partial_slot_cannot_be_promoted(self):
        with tempfile.TemporaryDirectory() as td:
            dossier = copy_dossier(Path(td))
            def promote(d):
                for slot in d["slots"]:
                    if slot["slot_id"] == "7D2V_seed20261220":
                        slot["status"] = "success"
                        slot["reason"] = None
            mutate_output(dossier, "slot_inventory.json", promote)
            with self.assertRaises(ValueError):
                verify(dossier)

    def test_failed_partial_artifact_hash_tamper_fails(self):
        with tempfile.TemporaryDirectory() as td:
            dossier = copy_dossier(Path(td))
            mutate_output(dossier, "slot_inventory.json",
                          lambda d: d["failed_slots"][1]["partial_artifacts"]["prediction.cif"].update({"sha256": "0" * 64}))
            with self.assertRaises(ValueError):
                verify(dossier)

    def test_seed_and_status_changes_fail(self):
        with tempfile.TemporaryDirectory() as td:
            dossier = copy_dossier(Path(td))
            mutate_receipt(dossier, lambda r: r["slots"][2].update({"seed": 20261220}))
            with self.assertRaises(ValueError):
                verify(dossier)
        with tempfile.TemporaryDirectory() as td:
            raw = copy_raw(Path(td))
            dossier = copy_dossier(Path(td))
            path = raw / "provenance" / "runs-index.json"
            runs = load(path)
            for entry in runs["entries"]:
                if entry["slot_id"] == "7D5B_seed20261221":
                    entry["seed"] = 20261220
            write(path, runs)
            pins, tree = repin_raw(dossier, raw)
            with mock.patch.object(verifier, "RAW_FILE_PINS", pins), mock.patch.object(verifier, "RAW_TREE", tree):
                with self.assertRaises(ValueError):
                    verify(dossier, raw_dir=raw)

    def test_ligand_stereochemistry_mutation_fails(self):
        with tempfile.TemporaryDirectory() as td:
            raw = copy_raw(Path(td))
            dossier = copy_dossier(Path(td))
            path = raw / "predictions" / "7D2V_seed20261221" / "prediction.cif"
            swap_ligand_atoms_in_prediction(path, "C1", "C3")
            status_path = raw / "validation" / "7D2V_seed20261221" / "slot-status.json"
            status = load(status_path)
            status["child_result"]["output_hashes"]["prediction.cif"] = sha(path)
            write(status_path, status)
            runs_path = raw / "provenance" / "runs-index.json"
            runs_index = load(runs_path)
            for entry in runs_index["entries"]:
                if entry["slot_id"] == "7D2V_seed20261221":
                    entry["child_result"]["output_hashes"]["prediction.cif"] = sha(path)
            write(runs_path, runs_index)
            ext_path = raw / "provenance" / "external_receipts.json"
            ext = load(ext_path)
            ext["runs_index"].update({"bytes": runs_path.stat().st_size, "sha256": sha(runs_path)})
            write(ext_path, ext)
            pins, tree = repin_raw(dossier, raw)
            external_pins = copy.deepcopy(verifier.EXPECTED_EXTERNAL_RECEIPT_PINS)
            external_pins["runs_index"].update({"bytes": runs_path.stat().st_size, "sha256": sha(runs_path)})
            with mock.patch.object(verifier, "RAW_FILE_PINS", pins), \
                    mock.patch.object(verifier, "RAW_TREE", tree), \
                    mock.patch.object(verifier, "EXPECTED_EXTERNAL_RECEIPT_PINS", external_pins):
                with self.assertRaises(ValueError) as ctx:
                    verify(dossier, raw_dir=raw)
                self.assertIn("chirality", str(ctx.exception).lower())

    def test_ligand_rdkit_identity_mutations_fail(self):
        mutations = {
            "inchikey": lambda p: p.update({"isomeric_inchikey_from_predicted_3d": "AAAAAAAAAAAAAA-BBBBBBBBBB-N"}),
            "formula": lambda p: p.update({"formula": "C27H28F3N3O4S"}),
            "smiles": lambda p: p.update({"smiles_from_predicted_3d": "CCO"}),
            "chiral_centers": lambda p: p["chiral_centers"][0].update({"cip": "S"}),
            "chiral_center_count": lambda p: p.update({"chirality_center_count": 2}),
        }
        for name, mutation in mutations.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as td:
                raw = copy_raw(Path(td))
                dossier = copy_dossier(Path(td))
                path = raw / "validation" / "7D2V_seed20261221" / "ligand-rdkit.json"
                payload = load(path)
                mutation(payload)
                write(path, payload)
                pins, tree = repin_raw(dossier, raw)
                with mock.patch.object(verifier, "RAW_FILE_PINS", pins), mock.patch.object(verifier, "RAW_TREE", tree):
                    with self.assertRaisesRegex(ValueError, "RDKit recomputed|ligand RDKit|InChIKey"):
                        verify(dossier, raw_dir=raw)

    def test_ligand_cctbx_chirality_center_mutations_fail(self):
        mutations = {
            "predicted_sign": lambda p: p["chirality"][0].update({"predicted_sign": -p["chirality"][0]["predicted_sign"]}),
            "match_false": lambda p: p["chirality"][0].update({"stereocenter_matches_deposited": False}),
            "deposited_sign": lambda p: p["chirality"][0].update({"deposited_sign": -p["chirality"][0]["deposited_sign"]}),
            "extra_center": lambda p: p["chirality"].append(dict(p["chirality"][0])),
        }
        for name, mutation in mutations.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as td:
                raw = copy_raw(Path(td))
                dossier = copy_dossier(Path(td))
                path = raw / "validation" / "7D2V_seed20261221" / "ligand-cctbx.json"
                payload = load(path)
                mutation(payload)
                write(path, payload)
                pins, tree = repin_raw(dossier, raw)
                with mock.patch.object(verifier, "RAW_FILE_PINS", pins), mock.patch.object(verifier, "RAW_TREE", tree):
                    with self.assertRaisesRegex(ValueError, "CCTBX chirality|chirality"):
                        verify(dossier, raw_dir=raw)

    def test_success_slot_status_and_output_hash_mutations_fail(self):
        mutations = {
            "technical_failure": lambda s: s.update({"technical_failure": True}),
            "reason": lambda s: s.update({"reason": "technical_failure"}),
            "returncode": lambda s: s["wrapper"].update({"returncode": 1}),
            "timed_out": lambda s: s["wrapper"].update({"timed_out": True}),
            "terminated_reason": lambda s: s["wrapper"].update({"terminated_reason": "signal"}),
            "prediction_hash": lambda s: s["child_result"]["output_hashes"].update({"prediction.cif": "0" * 64}),
            "prediction_path": lambda s: s.update({"prediction_cif": "/tmp/wrong/prediction.cif"}),
        }
        for name, mutation in mutations.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as td:
                raw = copy_raw(Path(td))
                dossier = copy_dossier(Path(td))
                path = raw / "validation" / "7D2V_seed20261221" / "slot-status.json"
                payload = load(path)
                mutation(payload)
                write(path, payload)
                pins, tree = repin_raw(dossier, raw)
                with mock.patch.object(verifier, "RAW_FILE_PINS", pins), mock.patch.object(verifier, "RAW_TREE", tree):
                    with self.assertRaisesRegex(ValueError, "slot-status|wrapper status|prediction"):
                        verify(dossier, raw_dir=raw)

    def test_runs_index_success_and_failure_entry_mutations_fail(self):
        success_mutations = {
            "technical_failure": lambda e: e.update({"technical_failure": True}),
            "returncode": lambda e: e["wrapper"].update({"returncode": 1}),
            "timed_out": lambda e: e["wrapper"].update({"timed_out": True}),
            "terminated_reason": lambda e: e["wrapper"].update({"terminated_reason": "signal"}),
            "prediction_path": lambda e: e.update({"prediction_cif": "/tmp/wrong/prediction.cif"}),
            "prediction_hash": lambda e: e["child_result"]["output_hashes"].update({"prediction.cif": "0" * 64}),
            "output_inspection_hash": lambda e: e["child_result"]["output_hashes"].update(
                {"output-inspection.json": "0" * 64}),
            "child_result_drift": lambda e: e["child_result"].update(
                {"elapsed_seconds": e["child_result"]["elapsed_seconds"] + 1.0}),
        }
        failure_mutations = {
            "technical_failure": lambda e: e.update({"technical_failure": False}),
            "returncode": lambda e: e["wrapper"].update({"returncode": 0}),
            "timed_out": lambda e: e["wrapper"].update({"timed_out": False}),
            "terminated_reason_none": lambda e: e["wrapper"].update({"terminated_reason": None}),
            "terminated_reason_wrong": lambda e: e["wrapper"].update({"terminated_reason": "memory_limit"}),
            "prediction_path": lambda e: e.update({"prediction_cif": "/tmp/wrong/prediction.cif"}),
            "child_result": lambda e: e.update({"child_result": {}}),
        }
        for slot, mutations in [("7D2V_seed20261221", success_mutations),
                                ("7D2V_seed20261220", failure_mutations)]:
            for name, mutation in mutations.items():
                with self.subTest(slot=slot, name=name), tempfile.TemporaryDirectory() as td:
                    raw = copy_raw(Path(td))
                    dossier = copy_dossier(Path(td))
                    path = raw / "provenance" / "runs-index.json"
                    runs = load(path)
                    entry = next(item for item in runs["entries"] if item["slot_id"] == slot)
                    mutation(entry)
                    write(path, runs)
                    ext_path = raw / "provenance" / "external_receipts.json"
                    ext = load(ext_path)
                    ext["runs_index"].update({"bytes": path.stat().st_size, "sha256": sha(path)})
                    write(ext_path, ext)
                    with self.assertRaisesRegex(ValueError, "runs-index|failure-retention"):
                        driver.derive(raw)
                    pins, tree = repin_raw(dossier, raw)
                    external_pins = copy.deepcopy(verifier.EXPECTED_EXTERNAL_RECEIPT_PINS)
                    external_pins["runs_index"].update({"bytes": path.stat().st_size, "sha256": sha(path)})
                    with mock.patch.object(verifier, "RAW_FILE_PINS", pins), \
                            mock.patch.object(verifier, "RAW_TREE", tree), \
                            mock.patch.object(verifier, "EXPECTED_EXTERNAL_RECEIPT_PINS", external_pins):
                        with self.assertRaisesRegex(ValueError, "runs-index|failure-retention"):
                            verify(dossier, raw_dir=raw)

    def test_frozen_settings_resources_and_report_contradictions_fail(self):
        self.assertEqual(verifier.EXPECTED_INFERENCE_SETTINGS["num_loops"], 1)
        self.assertEqual(verifier.EXPECTED_INFERENCE_SETTINGS["num_sampling_steps"], 20)
        self.assertEqual(verifier.EXPECTED_INFERENCE_SETTINGS["num_diffusion_samples"], 1)
        self.assertEqual(verifier.EXPECTED_RESOURCE_LIMITS["per_run_wall_limit_seconds"], 1800)
        self.assertEqual(verifier.EXPECTED_RESOURCE_LIMITS["total_evaluation_wall_budget_seconds"], 10800)
        for field, value, message in [
            ("num_loops", 2, "fixed inference settings"),
            ("num_sampling_steps", 10, "fixed inference settings"),
            ("num_diffusion_samples", 32, "fixed inference settings"),
        ]:
            with self.subTest(field=field), tempfile.TemporaryDirectory() as td:
                raw = copy_raw(Path(td))
                dossier = copy_dossier(Path(td))
                contract_path = raw / "provenance" / "contract.json"
                contract = load(contract_path)
                contract["fixed_inference_settings"][field] = value
                write(contract_path, contract)
                ext_path = raw / "provenance" / "external_receipts.json"
                ext = load(ext_path)
                ext["contract"].update({"bytes": contract_path.stat().st_size, "sha256": sha(contract_path)})
                write(ext_path, ext)
                pins, tree = repin_raw(dossier, raw)
                with mock.patch.object(verifier, "RAW_FILE_PINS", pins), mock.patch.object(verifier, "RAW_TREE", tree):
                    with self.assertRaisesRegex(ValueError, message):
                        verify(dossier, raw_dir=raw)
        for field, value, message in [
            ("per_run_wall_limit_seconds", 3600, "resource limits"),
            ("total_evaluation_wall_budget_seconds", 21600, "resource limits"),
            ("per_run_memory_limit_rss_anon_bytes", 1, "resource limits"),
        ]:
            with self.subTest(field=field), tempfile.TemporaryDirectory() as td:
                raw = copy_raw(Path(td))
                dossier = copy_dossier(Path(td))
                contract_path = raw / "provenance" / "contract.json"
                contract = load(contract_path)
                contract["resource_limits"][field] = value
                write(contract_path, contract)
                ext_path = raw / "provenance" / "external_receipts.json"
                ext = load(ext_path)
                ext["contract"].update({"bytes": contract_path.stat().st_size, "sha256": sha(contract_path)})
                write(ext_path, ext)
                pins, tree = repin_raw(dossier, raw)
                with mock.patch.object(verifier, "RAW_FILE_PINS", pins), mock.patch.object(verifier, "RAW_TREE", tree):
                    with self.assertRaisesRegex(ValueError, message):
                        verify(dossier, raw_dir=raw)
        for old, new, message in [
            ("1 loop, 20 diffusion steps, 1 sample", "2 loops, 20 diffusion steps, 1 sample", "report"),
            ("1800 s wall", "3600 s wall", "report"),
            ("total budget 10800 s", "total budget 21600 s", "report"),
        ]:
            with self.subTest(report=old), tempfile.TemporaryDirectory() as td:
                dossier = copy_dossier(Path(td))
                mutate_output(dossier, "BACE_ESMFOLD2_HYPOTHESES.md",
                              lambda text, old=old, new=new: text.replace(old, new))
                with self.assertRaises(ValueError):
                    verify(dossier)

    def test_external_receipt_pins_paths_and_live_file_mutations_fail(self):
        mutations = {
            "run_report_hash": lambda e: e["run_report"].update({"sha256": "0" * 64}),
            "provisioning_md_hash": lambda e: e["provisioning_receipt_md"].update({"sha256": "0" * 64}),
            "run_report_path": lambda e: e["run_report"].update({"path": "/tmp/wrong/REPORT.md"}),
            "provisioning_md_path": lambda e: e["provisioning_receipt_md"].update({"path": "/tmp/wrong/RECEIPT.md"}),
            "confidence_success_path": lambda e: None,
        }
        for name, mutation in mutations.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as td:
                raw = copy_raw(Path(td))
                dossier = copy_dossier(Path(td))
                if name == "confidence_success_path":
                    path = raw / "provenance" / "confidence_arrays.json"
                    payload = load(path)
                    payload["successful_slots"]["7D2V_seed20261221"]["external_path"] = "/tmp/wrong/confidence-arrays.npz"
                    write(path, payload)
                    needle = "confidence NPZ external path drift"
                elif name == "confidence_failed_path":
                    path = raw / "provenance" / "confidence_arrays.json"
                    payload = load(path)
                    payload["failed_partial_slots"]["7D2V_seed20261220"]["external_path"] = "/tmp/wrong/confidence-arrays.npz"
                    write(path, payload)
                    needle = "failed partial confidence NPZ external path drift"
                else:
                    path = raw / "provenance" / "external_receipts.json"
                    payload = load(path)
                    mutation(payload)
                    write(path, payload)
                    needle = "external receipt path/hash/bytes pin drift"
                pins, tree = repin_raw(dossier, raw)
                with mock.patch.object(verifier, "RAW_FILE_PINS", pins), mock.patch.object(verifier, "RAW_TREE", tree):
                    with self.assertRaisesRegex(ValueError, needle):
                        verify(dossier, raw_dir=raw)
        with self.subTest(name="confidence_failed_path"), tempfile.TemporaryDirectory() as td:
            raw = copy_raw(Path(td))
            dossier = copy_dossier(Path(td))
            path = raw / "provenance" / "confidence_arrays.json"
            payload = load(path)
            payload["failed_partial_slots"]["7D2V_seed20261220"]["external_path"] = "/tmp/wrong/confidence-arrays.npz"
            write(path, payload)
            pins, tree = repin_raw(dossier, raw)
            with mock.patch.object(verifier, "RAW_FILE_PINS", pins), mock.patch.object(verifier, "RAW_TREE", tree):
                with self.assertRaisesRegex(ValueError, "failed partial confidence NPZ external path drift"):
                    verify(dossier, raw_dir=raw)
        with tempfile.TemporaryDirectory() as td:
            live = Path(td) / "live.txt"
            live.write_text("abc", encoding="utf-8")
            pins = {"run_report": {"path": str(live), "bytes": 3, "sha256": sha(live)}}
            with mock.patch.object(verifier, "EXPECTED_EXTERNAL_RECEIPT_PINS", pins), \
                    mock.patch.object(verifier, "EXPECTED_CONFIDENCE_PINS", {"successful": {}, "failed_partial": {}}):
                verifier.verify_live_external_files_if_present({}, {})
                pins["run_report"]["sha256"] = "0" * 64
                with self.assertRaisesRegex(ValueError, "live external file drift"):
                    verifier.verify_live_external_files_if_present({}, {})

    def test_5hu1_both_chain_range_and_66f_restraint_outlier_profile(self):
        result = verify(DOSSIER, expected=self.receipt_sha, docs=False)
        self.assertTrue(result["ok"])
        report = (DOSSIER / "BACE_ESMFOLD2_HYPOTHESES.md").read_text(encoding="utf-8")
        for phrase in ["5HU1 both-chain conformer 0.08–0.21 A", "0.1121–0.1398 A",
                       "66F itself has at least one CCTBX combined-restraint outlier in 4/4 models",
                       "bond outliers in 3/4 models", "ligand dihedral outliers (5, 0, 6, 6)",
                       "planarity outliers (0, 1, 1, 1)", "within 0.052 A"]:
            self.assertIn(phrase, report)
        self.assertAlmostEqual(verifier.EXPECTED_5HU1_BOTH_CHAIN_RANGE["min"], 0.08390554228672782, places=14)
        self.assertAlmostEqual(verifier.EXPECTED_5HU1_BOTH_CHAIN_RANGE["max"], 0.2110044065297028, places=14)
        with tempfile.TemporaryDirectory() as td:
            dossier = copy_dossier(Path(td))
            mutate_receipt(dossier, lambda r: r["ligand_conformer_leakage_ranges"]["5HU1_B"].update({"min": 0.10}))
            with self.assertRaises(ValueError):
                verify(dossier)
        for name, field, value in [
            ("bond_count", "bonds_over_4esd", 0),
            ("dihedral_count", None, None),
        ]:
            with self.subTest(name=name), tempfile.TemporaryDirectory() as td:
                raw = copy_raw(Path(td))
                dossier = copy_dossier(Path(td))
                if field:
                    path = raw / "validation" / "7D2V_seed20261221" / "ligand-cctbx.json"
                    payload = load(path)
                    payload[field] = value
                    write(path, payload)
                else:
                    path = raw / "validation" / "7D2V_seed20261221" / "cctbx-summary.json"
                    payload = load(path)
                    payload["cctbx_validators"]["restraints_combined"]["classes"]["dihedrals"]["ligand_66F_outlier_count"] = 0
                    write(path, payload)
                pins, tree = repin_raw(dossier, raw)
                with mock.patch.object(verifier, "RAW_FILE_PINS", pins), mock.patch.object(verifier, "RAW_TREE", tree):
                    with self.assertRaisesRegex(ValueError, "ligand 66F|restraint|profile|drift"):
                        verify(dossier, raw_dir=raw)

    def test_primary_metric_tampering_fails(self):
        with tempfile.TemporaryDirectory() as td:
            dossier = copy_dossier(Path(td))
            def tamper(d):
                d["models"]["7D2V_seed20261221"]["ligand_primary_optimal_sulfone"]["rmsd_angstrom"] = 0.8
            mutate_output(dossier, "model_validation.json", tamper)
            with self.assertRaises(ValueError):
                verify(dossier)
        with tempfile.TemporaryDirectory() as td:
            dossier = copy_dossier(Path(td))
            mutate_receipt(dossier, lambda r: r["ranges"]["clashscore2"].update({"max": 5.5}))
            with self.assertRaises(ValueError):
                verify(dossier)
        with tempfile.TemporaryDirectory() as td:
            dossier = copy_dossier(Path(td))
            mutate_receipt(dossier, lambda r: r["cross_seed"]["7D5B"]["pairwise"][0].update(
                {"ligand_primary_optimal_sulfone_rmsd": 0.6768553745813943}))
            with self.assertRaises(ValueError):
                verify(dossier)

    def test_contact_recovery_primary_and_auxiliary_not_interchangeable(self):
        with tempfile.TemporaryDirectory() as td:
            dossier = copy_dossier(Path(td))
            def tamper(d):
                rec = d["models"]["7D5B_seed20261219"]["native_contact_recovery"]["A"]
                rec["recovered_count"] = rec["recovered_count_same_name_auxiliary"]
            mutate_output(dossier, "model_validation.json", tamper)
            with self.assertRaises(ValueError):
                verify(dossier)

    def test_raw_cctbx_bond_outlier_tamper_fails(self):
        with tempfile.TemporaryDirectory() as td:
            raw = copy_raw(Path(td))
            dossier = copy_dossier(Path(td))
            path = raw / "validation" / "7D5B_seed20261221" / "cctbx-restraints.log"
            lines = path.read_text(encoding="utf-8").splitlines()
            new_lines = []
            for line in lines:
                if line.strip().startswith("{"):
                    payload = json.loads(line)
                    if payload["restraint_class"] == "bonds":
                        for item in payload["flat_results"]:
                            if item["score"] > 40.0:
                                item["score"] = 1.0
                                item["model"] = 0.9
                        payload["summary_results"][""]["num_outliers"] = 140
                        line = json.dumps(payload, sort_keys=True)
                new_lines.append(line)
            path.write_text("\n".join(new_lines) + "\n", encoding="utf-8")
            pins, tree = repin_raw(dossier, raw)
            with mock.patch.object(verifier, "RAW_FILE_PINS", pins), mock.patch.object(verifier, "RAW_TREE", tree):
                with self.assertRaises(ValueError):
                    verify(dossier, raw_dir=raw)

    def test_confidence_as_accuracy_mutations_fail(self):
        with tempfile.TemporaryDirectory() as td:
            dossier = copy_dossier(Path(td))
            mutate_output(dossier, "BACE_ESMFOLD2_HYPOTHESES.md",
                          lambda t: t.replace("Confidence is not accuracy", "Confidence is accuracy"))
            with self.assertRaises(ValueError):
                verify(dossier)
        with tempfile.TemporaryDirectory() as td:
            dossier = copy_dossier(Path(td))
            mutate_receipt(dossier, lambda r: r["claim_flags"].update({"confidence_is_not_accuracy": False}))
            with self.assertRaises(ValueError):
                verify(dossier)

    def test_leakage_claim_mutations_fail(self):
        with tempfile.TemporaryDirectory() as td:
            dossier = copy_dossier(Path(td))
            mutate_output(dossier, "BACE_ESMFOLD2_HYPOTHESES.md",
                          lambda t: t.replace("leakage-prone and not blind validation",
                                              "clean blind validation").replace("leakage-prone", "leakage-free"))
            with self.assertRaises(ValueError):
                verify(dossier)
        with tempfile.TemporaryDirectory() as td:
            dossier = copy_dossier(Path(td))
            def tamper(p):
                p["training_leakage"]["targets"]["7D2V"]["blind_validation"] = True
            mutate_output(dossier, "source_provenance.json", tamper)
            with self.assertRaises(ValueError):
                verify(dossier)
        with tempfile.TemporaryDirectory() as td:
            dossier = copy_dossier(Path(td))
            mutate_output(dossier, "BACE_ESMFOLD2_HYPOTHESES.md",
                          lambda t: t.replace("leakage-exposed evidence, not independent generation",
                                              "leakage-exposed evidence"))
            with self.assertRaises(ValueError):
                verify(dossier)

    def test_models_eligible_is_not_docking_eligibility(self):
        with tempfile.TemporaryDirectory() as td:
            dossier = copy_dossier(Path(td))
            mutate_receipt(dossier, lambda r: r.update({"docking_eligible": True}))
            with self.assertRaises(ValueError):
                verify(dossier)
        with tempfile.TemporaryDirectory() as td:
            dossier = copy_dossier(Path(td))
            mutate_receipt(dossier, lambda r: r.update({"eligible_states": 4}))
            with self.assertRaises(ValueError):
                verify(dossier)

    def test_conformer_leakage_mutation_fails(self):
        with tempfile.TemporaryDirectory() as td:
            dossier = copy_dossier(Path(td))
            mutate_output(dossier, "model_validation.json",
                          lambda d: d["models"]["7D2V_seed20261221"]["ligand_conformer_leakage"]["ccd_Computed"].update({"rmsd_angstrom": 0.1}))
            with self.assertRaises(ValueError):
                verify(dossier)
        with tempfile.TemporaryDirectory() as td:
            dossier = copy_dossier(Path(td))
            mutate_receipt(dossier, lambda r: r["ligand_conformer_leakage_ranges"]["ccd_Model"].update({"max": 0.5}))
            with self.assertRaises(ValueError):
                verify(dossier)

    def test_chemistry_caveat_and_geometry_mutations_fail(self):
        with tempfile.TemporaryDirectory() as td:
            dossier = copy_dossier(Path(td))
            mutate_output(dossier, "source_provenance.json",
                          lambda p: p["chemistry_caveat"].update({"protomer": "anionic"}))
            with self.assertRaises(ValueError):
                verify(dossier)
        with tempfile.TemporaryDirectory() as td:
            dossier = copy_dossier(Path(td))
            mutate_receipt(dossier, lambda r: r["bond_outlier_summary"]["worst"]["7D5B_seed20261221"].update({"score": 1.0}))
            with self.assertRaises(ValueError):
                verify(dossier)

    def test_failed_complete_unvalidated_cif_retention_and_flags(self):
        with tempfile.TemporaryDirectory() as td:
            raw = copy_raw(Path(td))
            dossier = copy_dossier(Path(td))
            (raw / "failures" / "7D2V_seed20261220" / "prediction.cif").unlink()
            with self.assertRaises(ValueError):
                verify(dossier, raw_dir=raw)
        with tempfile.TemporaryDirectory() as td:
            dossier = copy_dossier(Path(td))
            def tamper(d):
                d["unvalidated_failed_slot_coordinate_cif"]["validated"] = True
            mutate_output(dossier, "slot_inventory.json", tamper)
            with self.assertRaises(ValueError):
                verify(dossier)
        with tempfile.TemporaryDirectory() as td:
            raw = copy_raw(Path(td))
            dossier = copy_dossier(Path(td))
            path = raw / "provenance" / "failure_retention.json"
            payload = load(path)
            for f in payload["failed_slots"]:
                if f["slot_id"] == "7D2V_seed20261220":
                    f["confidence_array_truncated_not_zip"] = False
            write(path, payload)
            pins, tree = repin_raw(dossier, raw)
            with mock.patch.object(verifier, "RAW_FILE_PINS", pins), mock.patch.object(verifier, "RAW_TREE", tree):
                with self.assertRaises(ValueError):
                    verify(dossier, raw_dir=raw)

    def test_unobserved_terminal_ranges_and_preflight_mutations_fail(self):
        with tempfile.TemporaryDirectory() as td:
            dossier = copy_dossier(Path(td))
            mutate_output(dossier, "source_provenance.json",
                          lambda p: p["targets"]["7D2V"]["unobserved_terminal_ranges"].pop())
            with self.assertRaises(ValueError):
                verify(dossier)
        with tempfile.TemporaryDirectory() as td:
            dossier = copy_dossier(Path(td))
            mutate_receipt(dossier, lambda r: r["preflight"].update({"after_load_rss_anon_kib": 12800000}))
            with self.assertRaises(ValueError):
                verify(dossier)
        with tempfile.TemporaryDirectory() as td:
            raw = copy_raw(Path(td))
            dossier = copy_dossier(Path(td))
            path = raw / "provenance" / "preflight-load-rss.json"
            payload = load(path)
            payload["after_load"]["RssAnon"] = "12800000 kB"
            write(path, payload)
            pins, tree = repin_raw(dossier, raw)
            with mock.patch.object(verifier, "RAW_FILE_PINS", pins), mock.patch.object(verifier, "RAW_TREE", tree):
                with self.assertRaises(ValueError):
                    verify(dossier, raw_dir=raw)

    def test_directional_iptm_mutation_fails(self):
        with tempfile.TemporaryDirectory() as td:
            dossier = copy_dossier(Path(td))
            mutate_receipt(dossier, lambda r: r["directional_iptm"]["ranges"]["pair_chains_iptm_1_0"].update({"max": 0.999}))
            with self.assertRaises(ValueError):
                verify(dossier)
        with tempfile.TemporaryDirectory() as td:
            raw = copy_raw(Path(td))
            dossier = copy_dossier(Path(td))
            path = raw / "provenance" / "confidence_arrays.json"
            payload = load(path)
            payload["successful_slots"]["7D2V_seed20261221"]["directional_iptm"]["entry_0_1"] = 0.5
            payload["successful_slots"]["7D2V_seed20261221"]["directional_iptm"]["matrix"][0][1] = 0.5
            write(path, payload)
            pins, tree = repin_raw(dossier, raw)
            with mock.patch.object(verifier, "RAW_FILE_PINS", pins), mock.patch.object(verifier, "RAW_TREE", tree):
                with self.assertRaises(ValueError):
                    verify(dossier, raw_dir=raw)

    def test_historical_packets_byte_preserved(self):
        for key, expected in verifier.EXPECTED_HISTORICAL.items():
            path = REPO_ROOT / {
                "wave11": verifier.WAVE11, "wave12": verifier.WAVE12, "wave13": verifier.WAVE13,
                "wave14": verifier.WAVE14, "expanded_donor_raw": verifier.EXPANDED_RAW,
                "expanded_donor_run": verifier.EXPANDED_RUN, "human_iris_raw": verifier.HUMAN_RAW,
                "human_iris_run": verifier.HUMAN_RUN,
            }[key]
            self.assertEqual(verifier.tree_record(path), expected)

    def test_strict_json_duplicate_key_and_extra_file_fail(self):
        with tempfile.TemporaryDirectory() as td:
            dossier = copy_dossier(Path(td))
            receipt_path = dossier / "receipt.json"
            text = receipt_path.read_text(encoding="utf-8")
            receipt_path.write_text(text.replace('"packet":', '"packet": "duplicate",\n  "packet":', 1), encoding="utf-8")
            with self.assertRaises(ValueError):
                verify(dossier)
        with tempfile.TemporaryDirectory() as td:
            dossier = copy_dossier(Path(td))
            (dossier / "extra.txt").write_text("x", encoding="utf-8")
            with self.assertRaises(ValueError):
                verify(dossier)

    def test_public_docs_validation_and_pin_mutations(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td) / "repo"
            for relative in [
                "analysis/run_bace_esmfold2_hypotheses.py",
                "analysis/verify_bace_esmfold2_hypotheses.py",
                "analysis/test_bace_esmfold2_hypotheses.py",
                "analysis/bace-esmfold2-hypotheses-run-2026-12-17/BACE_ESMFOLD2_HYPOTHESES.md",
                "analysis/bace-esmfold2-hypotheses-run-2026-12-17/receipt.json",
                ".github/workflows/bace-esmfold2-hypotheses.yml",
                "README.md",
                "analysis/README.md",
            ]:
                source = REPO_ROOT / relative
                target = root / relative
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(source, target)
            verifier.validate_public_documentation(root, self.receipt_sha)
            workflow = root / ".github" / "workflows" / "bace-esmfold2-hypotheses.yml"
            workflow.write_text(workflow.read_text(encoding="utf-8").replace(self.receipt_sha, "0" * 64), encoding="utf-8")
            with self.assertRaises(ValueError):
                verifier.validate_public_documentation(root, self.receipt_sha)
        with tempfile.TemporaryDirectory() as td:
            root = Path(td) / "repo"
            for relative in [
                "analysis/bace-esmfold2-hypotheses-run-2026-12-17/BACE_ESMFOLD2_HYPOTHESES.md",
                ".github/workflows/bace-esmfold2-hypotheses.yml",
                "README.md",
                "analysis/README.md",
            ]:
                source = REPO_ROOT / relative
                target = root / relative
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(source, target)
            readme = root / "README.md"
            readme.write_text(readme.read_text(encoding="utf-8").replace("all 19 Wave13 blockers", "zero blockers"), encoding="utf-8")
            with self.assertRaises(ValueError):
                verifier.validate_public_documentation(root, self.receipt_sha)


if __name__ == "__main__":
    unittest.main()
