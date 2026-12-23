"""Positive and fail-closed mutation tests for the BACE readiness dossier."""
from __future__ import annotations

import csv
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from rdkit import Chem

ANALYSIS = Path(__file__).resolve().parent
REPO_ROOT = ANALYSIS.parent
if str(ANALYSIS) not in sys.path:
    sys.path.insert(0, str(ANALYSIS))
import verify_bace_pair_structural_readiness as verifier

DOSSIER = REPO_ROOT / 'analysis' / 'bace-pair-readiness-run-2026-12-15'


def copy_dossier(destination: Path) -> Path:
    target = destination / 'dossier'
    shutil.copytree(DOSSIER, target)
    return target


def load_json(path: Path):
    return json.loads(path.read_text(encoding='utf-8'))


def write_json(path: Path, payload) -> None:
    path.write_text(json.dumps(payload, indent=2, allow_nan=False) + '\n', encoding='utf-8')


def rehash(dossier: Path, relative: str) -> None:
    receipt_path = dossier / 'receipt.json'
    receipt = load_json(receipt_path)
    path = dossier / relative
    receipt['outputs'][relative] = {'bytes': path.stat().st_size, 'sha256': hashlib.sha256(path.read_bytes()).hexdigest()}
    write_json(receipt_path, receipt)


def rehash_reference_mutation(dossier: Path, relative: str) -> None:
    """Update only hash declarations so coordinate/frame checks are exercised."""
    new_hash = hashlib.sha256((dossier / relative).read_bytes()).hexdigest()
    rehash(dossier, relative)
    inventory_path = dossier / 'structure_inventory.csv'
    rows = read_csv(inventory_path)
    row = next(row for row in rows if row['reference_pose_path'] == relative)
    row['reference_pose_sha256'] = new_hash
    write_csv(inventory_path, rows)
    rehash(dossier, 'structure_inventory.csv')
    metadata_relative = relative.replace('.sdf', '.json')
    metadata_path = dossier / metadata_relative
    metadata = load_json(metadata_path)
    metadata['reference_pose_sha256'] = new_hash
    write_json(metadata_path, metadata)
    rehash(dossier, metadata_relative)


def mutate_json(dossier: Path, relative: str, mutate) -> None:
    path = dossier / relative
    payload = load_json(path)
    mutate(payload)
    write_json(path, payload)
    rehash(dossier, relative)


def read_csv(path: Path):
    with path.open(encoding='utf-8', newline='') as handle:
        return list(csv.DictReader(handle))


def write_csv(path: Path, rows: list[dict[str, str]]) -> None:
    with path.open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def mutate_csv(dossier: Path, relative: str, mutate) -> None:
    path = dossier / relative
    rows = read_csv(path)
    mutate(rows)
    write_csv(path, rows)
    rehash(dossier, relative)


class BacePairReadinessTests(unittest.TestCase):
    def test_committed_dossier_and_all_four_exact_pairs_verify(self) -> None:
        expected = hashlib.sha256((DOSSIER / 'receipt.json').read_bytes()).hexdigest()
        result = verifier.verify_dossier(expected_receipt_sha256=expected)
        self.assertTrue(result['ok'])
        self.assertEqual(result['structures_verified'], 11)
        self.assertEqual(result['exact_pairs_verified'], 4)
        self.assertEqual(result['reference_poses_verified'], 11)
        self.assertEqual(result['ligand_identities_verified'], 14)
        self.assertEqual(result['desk_runs_verified'], 31)
        self.assertEqual(result['unified_wave_counts'], {'runs': 14, 'outputs': 85, 'tracked_input_pins': 21})
        with self.assertRaisesRegex(ValueError, '64 lowercase hexadecimal'):
            verifier.verify_dossier(expected_receipt_sha256='bad')
        wrong = '0' * 64 if expected != '0' * 64 else '1' * 64
        with self.assertRaisesRegex(ValueError, 'receipt SHA-256 mismatch'):
            verifier.verify_dossier(expected_receipt_sha256=wrong)
        proc = subprocess.run([sys.executable, '-B', str(ANALYSIS / 'verify_bace_pair_structural_readiness.py'), '--receipt-sha256', expected, '--json'], capture_output=True, text=True, check=False)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(json.loads(proc.stdout)['exact_pairs_verified'], 4)

    def test_chain_and_uniprot_swaps_fail(self) -> None:
        with self.subTest('chain swap'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_csv(dossier, 'structure_inventory.csv', lambda rows: rows[0].__setitem__('ligand_chain', 'B'))
            with self.assertRaisesRegex(ValueError, 'chain/receptor entity drift'):
                verifier.verify_dossier(dossier)
        with self.subTest('UniProt swap'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_csv(dossier, 'structure_inventory.csv', lambda rows: rows[0].__setitem__('uniprot_accession', 'Q9Y5Z0'))
            with self.assertRaisesRegex(ValueError, 'UniProt mapping drift'):
                verifier.verify_dossier(dossier)

    def test_pair_ligand_inchikey_mismatch_fails(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_csv(dossier, 'structure_pairs.csv', lambda rows: rows[0].__setitem__('bace2_ligand_inchikey', 'DZTJZUAOGBUBNK-HXUWFJFHSA-N'))
            with self.assertRaisesRegex(ValueError, 'independently compared ligand identities differ'):
                verifier.verify_dossier(dossier)

    def test_raw_ccd_and_template_stereo_changes_fail(self) -> None:
        with self.subTest('raw CCD stereo'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, 'raw/metadata/7D2V/chemcomp-66F.json', lambda payload: payload['rcsb_chem_comp_descriptor'].__setitem__('InChIKey', 'DZTJZUAOGBUBNK-HXUWFJFHSA-N'))
            with self.assertRaisesRegex(ValueError, 'raw CCD stereo/InChIKey mismatch'):
                verifier.verify_dossier(dossier)
        with self.subTest('CCD ideal template drift'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            relative = 'raw/ccd-templates/66F_ideal.sdf'
            path = dossier / relative
            mol = Chem.MolFromMolFile(str(path), removeHs=False)
            chiral = next(atom for atom in mol.GetAtoms() if atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED)
            chiral.InvertChirality()
            Chem.MolToMolFile(mol, str(path))
            rehash(dossier, relative)
            with self.assertRaisesRegex(ValueError, 'template|stereo|hash', ):
                verifier.verify_dossier(dossier)

    def test_missing_and_non3d_reference_coordinates_fail(self) -> None:
        with self.subTest('missing reference'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            (dossier / 'reference-poses/7D2V_66F.sdf').unlink()
            with self.assertRaisesRegex(ValueError, 'file-set digest|file/path inventory|reference pose path invalid|output path escapes or missing'):
                verifier.verify_dossier(dossier)
        with self.subTest('flattened reference'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            relative = 'reference-poses/7D2V_66F.sdf'
            mol = Chem.MolFromMolFile(str(dossier / relative), removeHs=False)
            conf = mol.GetConformer()
            for index in range(mol.GetNumAtoms()):
                point = conf.GetAtomPosition(index)
                conf.SetAtomPosition(index, (point.x, point.y, 0.0))
            Chem.MolToMolFile(mol, str(dossier / relative))
            rehash_reference_mutation(dossier, relative)
            with self.assertRaisesRegex(ValueError, 'coordinate frame|not 3D'):
                verifier.verify_dossier(dossier)

    def test_coordinate_frame_translation_fails_even_after_rehash(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            relative = 'reference-poses/7D2V_66F.sdf'
            mol = Chem.MolFromMolFile(str(dossier / relative), removeHs=False)
            conf = mol.GetConformer()
            for index in range(mol.GetNumAtoms()):
                point = conf.GetAtomPosition(index)
                conf.SetAtomPosition(index, (point.x + 10.0, point.y, point.z))
            Chem.MolToMolFile(mol, str(dossier / relative))
            rehash_reference_mutation(dossier, relative)
            with self.assertRaisesRegex(ValueError, 'coordinate frame loss/drift'):
                verifier.verify_dossier(dossier)

    def test_raw_and_reference_hash_drift_fail(self) -> None:
        with self.subTest('raw coordinate hash'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            relative = 'raw/structures/7D2V.cif'
            with (dossier / relative).open('ab') as handle:
                handle.write(b'\n# drift\n')
            rehash(dossier, relative)
            with self.assertRaisesRegex(ValueError, 'raw coordinate hash/bytes drift'):
                verifier.verify_dossier(dossier)
        with self.subTest('reference hash'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            relative = 'reference-poses/7D2V_66F.sdf'
            with (dossier / relative).open('ab') as handle:
                handle.write(b'\n')
            rehash(dossier, relative)
            with self.assertRaisesRegex(ValueError, 'reference pose hash drift'):
                verifier.verify_dossier(dossier)

    def test_source_label_and_run_linkage_removal_fail(self) -> None:
        with self.subTest('source label'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_csv(dossier, 'selectivity_mechanism_matrix.csv', lambda rows: rows[0].__setitem__('primary_pmid', 'removed'))
            with self.assertRaisesRegex(ValueError, 'source/water/score boundary drift'):
                verifier.verify_dossier(dossier)
        with self.subTest('Desk run linkage'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_csv(dossier, 'ligand_identities.csv', lambda rows: next(row for row in rows if row['ligand_name'] == 'lanabecestat').__setitem__('source_desk_run_id', 'removed'))
            with self.assertRaisesRegex(ValueError, 'exact Desk run binding drift|Desk identity provenance drift'):
                verifier.verify_dossier(dossier)

    def test_candidate_promotion_while_not_ready_fails(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, 'redocking_validation_plan.json', lambda payload: payload.__setitem__('candidate_promotion_allowed', True))
            with self.assertRaisesRegex(ValueError, 'plan docking/candidate flags drift'):
                verifier.verify_dossier(dossier)

    def test_unexpected_file_directory_and_path_escape_fail(self) -> None:
        with self.subTest('unexpected file'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            (dossier / 'unexpected.txt').write_text('unexpected', encoding='utf-8')
            with self.assertRaisesRegex(ValueError, 'verifier-owned exact file-set digest drift|file/path inventory drift'):
                verifier.verify_dossier(dossier)
        with self.subTest('unexpected directory'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            (dossier / 'unexpected-empty').mkdir()
            with self.assertRaisesRegex(ValueError, 'verifier-owned exact directory-set digest drift|unexpected or missing directories'):
                verifier.verify_dossier(dossier)
        with self.subTest('path escape'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            receipt = load_json(dossier / 'receipt.json')
            first = next(iter(receipt['outputs']))
            receipt['outputs']['../escape.json'] = receipt['outputs'].pop(first)
            write_json(dossier / 'receipt.json', receipt)
            with self.assertRaisesRegex(ValueError, 'file/path inventory|receipt outputs|invalid output path|escapes'):
                verifier.verify_dossier(dossier)

    def test_duplicate_json_key_fails(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            relative = 'redocking_validation_plan.json'
            path = dossier / relative
            text = path.read_text(encoding='utf-8')
            path.write_text(text.replace('{', '{"docking_ready": false,', 1), encoding='utf-8')
            rehash(dossier, relative)
            with self.assertRaisesRegex(ValueError, 'duplicate JSON key'):
                verifier.verify_dossier(dossier)

    def test_exact_desk_run_binding_and_compound_artifact_identity(self) -> None:
        with self.subTest('lanabecestat to verubecestat run'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_csv(dossier, 'ligand_identities.csv', lambda rows: next(row for row in rows if row['ligand_name'] == 'lanabecestat').__setitem__('source_desk_run_id', '0475f6964ac847598f0aa9c7f49404d6'))
            with self.assertRaisesRegex(ValueError, 'lanabecestat: exact Desk run binding drift'):
                verifier.verify_dossier(dossier)
        with self.subTest('compound artifact CID mismatch'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            run_id = 'aa9637f7f6604e67910206a975a04077'
            relative = f'desk-artifacts/{run_id}/result.json'
            mutate_json(dossier, relative, lambda payload: payload['molecules'][0].__setitem__('cid', 51352361))
            index_relative = 'desk-artifacts/index.json'
            index_path = dossier / index_relative
            index = load_json(index_path)
            artifact = next(row for row in index['artifacts'] if row['path'] == relative)
            stored = dossier / relative
            artifact['stored_bytes'] = stored.stat().st_size
            artifact['stored_sha256'] = hashlib.sha256(stored.read_bytes()).hexdigest()
            write_json(index_path, index)
            rehash(dossier, index_relative)
            with self.assertRaisesRegex(ValueError, 'lanabecestat: compound artifact CID/full InChIKey mismatch'):
                verifier.verify_dossier(dossier)

    def test_canonical_raw_path_survives_coordinated_rename_and_rehash(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            old_relative = 'raw/structures/7D2V.cif'
            new_relative = 'raw/structures/renamed.cif'
            (dossier / old_relative).rename(dossier / new_relative)
            receipt = load_json(dossier / 'receipt.json')
            receipt['outputs'][new_relative] = receipt['outputs'].pop(old_relative)
            receipt['expected_file_inventory'] = sorted(new_relative if path == old_relative else path for path in receipt['expected_file_inventory'])
            receipt['structure_identity_pins']['7D2V']['raw_mmcif_path'] = new_relative
            write_json(dossier / 'receipt.json', receipt)
            mutate_csv(dossier, 'structure_inventory.csv', lambda rows: rows[0].__setitem__('raw_mmcif_path', new_relative))
            mutate_json(dossier, 'reference-poses/7D2V_66F.json', lambda payload: payload.__setitem__('raw_mmcif_path', new_relative))
            with self.assertRaisesRegex(ValueError, 'canonical raw coordinate path|file-set digest'):
                verifier.verify_dossier(dossier)

    def test_verifier_owned_inventory_rejects_coordinated_unexpected_entries(self) -> None:
        with self.subTest('unexpected file included in regenerated receipt'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            relative = 'unexpected.txt'
            path = dossier / relative
            path.write_text('unexpected', encoding='utf-8')
            receipt = load_json(dossier / 'receipt.json')
            receipt['outputs'][relative] = {'bytes': path.stat().st_size, 'sha256': hashlib.sha256(path.read_bytes()).hexdigest()}
            receipt['expected_file_inventory'] = sorted([*receipt['expected_file_inventory'], relative])
            write_json(dossier / 'receipt.json', receipt)
            with self.assertRaisesRegex(ValueError, 'verifier-owned exact file-set digest drift'):
                verifier.verify_dossier(dossier)
        with self.subTest('empty directory included in regenerated receipt'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            (dossier / 'unexpected-empty').mkdir()
            receipt = load_json(dossier / 'receipt.json')
            receipt['expected_directories'] = sorted([*receipt['expected_directories'], 'unexpected-empty'])
            write_json(dossier / 'receipt.json', receipt)
            with self.assertRaisesRegex(ValueError, 'verifier-owned exact directory-set digest drift'):
                verifier.verify_dossier(dossier)

    def test_mechanism_control_label_vocabulary_is_exact(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_csv(dossier, 'selectivity_mechanism_matrix.csv', lambda rows: rows[0].__setitem__('control_label', 'missing_control_label'))
            with self.assertRaisesRegex(ValueError, 'mechanism semantic control contract drift'):
                verifier.verify_dossier(dossier)

    def test_pair_only_chain_metadata_mutation_fails(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_csv(dossier, 'structure_pairs.csv', lambda rows: rows[0].__setitem__('bace1_ligand_chain', 'B'))
            with self.assertRaisesRegex(ValueError, 'bace1 ligand_chain metadata drift'):
                verifier.verify_dossier(dossier)

    def test_receipt_and_analysis_source_hash_drift_fail(self) -> None:
        with self.subTest('receipt output drift'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            receipt = load_json(dossier / 'receipt.json')
            first = next(iter(receipt['outputs']))
            receipt['outputs'][first]['sha256'] = '0' * 64
            write_json(dossier / 'receipt.json', receipt)
            with self.assertRaisesRegex(ValueError, 'output bytes/SHA256 drift'):
                verifier.verify_dossier(dossier)
        with self.subTest('receipt pinned CLI mismatch'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            proc = subprocess.run([sys.executable, '-B', str(ANALYSIS / 'verify_bace_pair_structural_readiness.py'), '--dossier', str(dossier), '--receipt-sha256', '0' * 64], capture_output=True, text=True, check=False)
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn('receipt SHA-256 mismatch', proc.stderr)


if __name__ == '__main__':
    unittest.main()
