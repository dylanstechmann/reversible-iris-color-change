"""Focused positive and negative controls for the Wave 12 docking verifier."""
from __future__ import annotations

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
import verify_bace_verubecestat_redocking as verifier

DOSSIER = REPO_ROOT / "analysis" / "bace-verubecestat-redocking-run-2026-12-15"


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


class BaceVerubecestatRedockingTests(unittest.TestCase):
    def test_committed_blocker_dossier_and_cli_verify(self) -> None:
        expected = hashlib.sha256((DOSSIER / "receipt.json").read_bytes()).hexdigest()
        result = verifier.verify_dossier(expected_receipt_sha256=expected)
        self.assertTrue(result["ok"])
        self.assertFalse(result["docking_executed"])
        self.assertEqual(result["planned_runs"], 80)
        self.assertEqual(result["actual_runs"], 0)
        self.assertEqual(result["native_targets_verified"], 2)
        with self.assertRaisesRegex(ValueError, "64 lowercase hexadecimal"):
            verifier.verify_dossier(expected_receipt_sha256="bad")
        wrong = "0" * 64 if expected != "0" * 64 else "1" * 64
        with self.assertRaisesRegex(ValueError, "receipt SHA-256 mismatch"):
            verifier.verify_dossier(expected_receipt_sha256=wrong)
        proc = subprocess.run([sys.executable, "-B", str(ANALYSIS / "verify_bace_verubecestat_redocking.py"), "--receipt-sha256", expected, "--json"], capture_output=True, text=True, check=False)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(json.loads(proc.stdout)["actual_runs"], 0)

    def test_missing_and_truncated_provenance_fail(self) -> None:
        with self.subTest("missing log"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            (dossier / "provenance/7D2V-receptor-pdb2pqr-attempt.log").unlink()
            with self.assertRaisesRegex(ValueError, "file-set digest|inventory|missing/empty output"):
                verifier.verify_dossier(dossier)
        with self.subTest("truncated diagnostic log"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            relative = "provenance/7D2V-receptor-pdb2pqr-attempt.log"
            (dossier / relative).write_text("RETURN_CODE: 0\ntruncated\n", encoding="utf-8")
            rehash(dossier, relative)
            with self.assertRaisesRegex(ValueError, "diagnostic repair log missing/truncated"):
                verifier.verify_dossier(dossier)

    def test_wrong_ligand_identity_fails(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, "ligand_preparation.json", lambda p: p["targets"]["7D2V"].__setitem__("isomeric_inchikey", "DZTJZUAOGBUBNK-HXUWFJFHSA-N"))
            with self.assertRaisesRegex(ValueError, "7D2V: ligand identity/conformer/status drift"):
                verifier.verify_dossier(dossier)

    def test_native_contact_truncation_fails(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, "native_contacts.json", lambda p: p["targets"]["7D2V"]["required_catalytic_contacts"].pop())
            with self.assertRaisesRegex(ValueError, "native contact count drift/truncation"):
                verifier.verify_dossier(dossier)

    def test_rmsd_reference_substitution_fails(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, "native_contacts.json", lambda p: p["targets"]["7D2V"]["rmsd_contract"].__setitem__("reference_sdf", "analysis/bace-pair-readiness-run-2026-12-15/reference-poses/7D5B_66F.sdf"))
            with self.assertRaisesRegex(ValueError, "RMSD reference substitution"):
                verifier.verify_dossier(dossier)

    def test_box_and_seed_setting_mutations_fail(self) -> None:
        with self.subTest("box center"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, "box_definitions.json", lambda p: p["targets"]["7D2V"]["center_angstrom"].__setitem__(0, p["targets"]["7D2V"]["center_angstrom"][0] + 0.1))
            with self.assertRaisesRegex(ValueError, "box center drift"):
                verifier.verify_dossier(dossier)
        with self.subTest("seed"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, "run_manifest.json", lambda p: p["settings"]["seeds"].__setitem__(0, 1))
            with self.assertRaisesRegex(ValueError, "seeds/settings/all-mode contract drift"):
                verifier.verify_dossier(dossier)
        with self.subTest("exhaustiveness"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, "run_manifest.json", lambda p: p["settings"].__setitem__("exhaustiveness", 8))
            with self.assertRaisesRegex(ValueError, "seeds/settings/all-mode contract drift"):
                verifier.verify_dossier(dossier)

    def test_unsupported_success_and_fabricated_scores_fail(self) -> None:
        with self.subTest("success claim"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, "run_manifest.json", lambda p: (p.__setitem__("docking_executed", True), p.__setitem__("run_count", 1)))
            with self.assertRaisesRegex(ValueError, "unsupported docking execution/result counts"):
                verifier.verify_dossier(dossier)
        with self.subTest("score fabrication"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, "run_manifest.json", lambda p: p["results"]["scores"].append(-9.9))
            with self.assertRaisesRegex(ValueError, "fabricated scores/contacts/passing modes"):
                verifier.verify_dossier(dossier)
        with self.subTest("receipt acceptance"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            receipt_path = dossier / "receipt.json"
            receipt = load(receipt_path)
            receipt["acceptance_passed"] = True
            write(receipt_path, receipt)
            with self.assertRaisesRegex(ValueError, "unsupported acceptance/promotion claim"):
                verifier.verify_dossier(dossier)

    def test_protonation_and_water_variant_mutations_fail(self) -> None:
        with self.subTest("protonation state dropped"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, "receptor_preparation.json", lambda p: p["targets"]["7D5B"]["protonation_variants"].pop())
            with self.assertRaisesRegex(ValueError, "catalytic protonation variant drift"):
                verifier.verify_dossier(dossier)
        with self.subTest("displaced water dropped"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, "receptor_preparation.json", lambda p: p["targets"]["7D5B"]["water_variants"][1]["displaced_water_ids"].pop())
            with self.assertRaisesRegex(ValueError, "water displacement IDs drift"):
                verifier.verify_dossier(dossier)

    def test_diagnostic_receptor_cannot_be_accepted(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, "receptor_preparation.json", lambda p: p["targets"]["7D2V"]["diagnostic_attempt"].__setitem__("accepted_for_docking", True))
            with self.assertRaisesRegex(ValueError, "diagnostic receptor incorrectly accepted"):
                verifier.verify_dossier(dossier)

    def test_native_pdbqt_coordinate_loss_fails(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            relative = "prepared_ligand/7D2V_66F_native.pdbqt"
            path = dossier / relative
            lines = path.read_text().splitlines()
            for index, line in enumerate(lines):
                if line.startswith(("ATOM", "HETATM")):
                    lines[index] = line[:30] + f"{float(line[30:38]) + 5.0:8.3f}" + line[38:]
                    break
            path.write_text("\n".join(lines) + "\n", encoding="utf-8")
            rehash(dossier, relative)
            with self.assertRaisesRegex(ValueError, "PDBQT native heavy coordinate missing"):
                verifier.verify_dossier(dossier)

    def test_unexpected_file_and_duplicate_json_key_fail(self) -> None:
        with self.subTest("unexpected file"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            (dossier / "unexpected.txt").write_text("unexpected", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "file-set digest|inventory"):
                verifier.verify_dossier(dossier)
        with self.subTest("duplicate JSON key"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            relative = "run_manifest.json"
            path = dossier / relative
            path.write_text(path.read_text().replace("{", '{"docking_executed": false,', 1), encoding="utf-8")
            rehash(dossier, relative)
            with self.assertRaisesRegex(ValueError, "duplicate JSON key"):
                verifier.verify_dossier(dossier)


if __name__ == "__main__":
    unittest.main()
