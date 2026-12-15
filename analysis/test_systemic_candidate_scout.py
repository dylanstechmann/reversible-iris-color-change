"""Contract, source-attribution, and mutation tests for the systemic dossier."""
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

ANALYSIS = Path(__file__).resolve().parent
REPO_ROOT = ANALYSIS.parent
if str(ANALYSIS) not in sys.path:
    sys.path.insert(0, str(ANALYSIS))

import verify_systemic_candidate_scout as verifier

DOSSIER = REPO_ROOT / 'research' / 'systemic-candidate-scout-2026-12-15'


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
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def mutate_csv(dossier: Path, relative: str, mutate) -> None:
    path = dossier / relative
    rows = read_csv(path)
    mutate(rows)
    write_csv(path, rows)
    rehash(dossier, relative)


class SystemicCandidateVerifierTests(unittest.TestCase):
    def test_committed_dossier_verifies_and_receipt_pin_enforced(self) -> None:
        expected = hashlib.sha256((DOSSIER / 'receipt.json').read_bytes()).hexdigest()
        result = verifier.verify_dossier(expected_receipt_sha256=expected)
        self.assertTrue(result['ok'])
        self.assertEqual(result['receipt_sha256'], expected)
        self.assertEqual(result['runs_verified'], 91)
        self.assertEqual(result['returned_search_records_not_unique_papers'], 1258)
        self.assertEqual(result['candidates_verified'], 20)
        self.assertEqual(result['sources_verified'], 38)
        self.assertEqual(result['neighbor_rows_verified'], 38)
        self.assertEqual(result['unique_connectivity_keys'], 35)
        self.assertEqual(result['raw_artifacts_verified'], 231)
        self.assertEqual(result['unified_wave_counts'], {'runs': 14, 'outputs': 85, 'tracked_input_pins': 21})
        with self.assertRaisesRegex(ValueError, '64 lowercase hexadecimal'):
            verifier.verify_dossier(expected_receipt_sha256='bad')
        wrong = '0' * 64 if expected != '0' * 64 else '1' * 64
        with self.assertRaisesRegex(ValueError, 'receipt SHA-256 mismatch'):
            verifier.verify_dossier(expected_receipt_sha256=wrong)
        proc = subprocess.run([sys.executable, '-B', str(ANALYSIS / 'verify_systemic_candidate_scout.py'), '--receipt-sha256', expected, '--json'], capture_output=True, text=True, check=False)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(json.loads(proc.stdout)['receipt_sha256'], expected)

    def test_alpha_methyl_tyrosine_table2_group_attribution_regression(self) -> None:
        report = (DOSSIER / 'SYSTEMIC_CANDIDATE_REPORT.md').read_text(encoding='utf-8')
        self.assertIn("Table 2 assigns corneal haze to Blue2's latanoprost+2% inhibitor eye", report)
        self.assertIn('not** to inhibitor-only Green rabbits', report)
        self.assertIn('Hyperemia and systemic signs were reported in the inhibitor-only Green group', report)
        matrix_row = next(row for row in read_csv(DOSSIER / 'candidate_matrix.csv') if row['candidate'] == 'alpha-methyl-DL-tyrosine')
        self.assertIn("Blue2's latanoprost+2% inhibitor eye, not inhibitor-only Green rabbits", matrix_row['major_safety_liabilities'])
        source_row = next(row for row in read_csv(DOSSIER / 'source_ledger.csv') if row['source_id'] == '36411889')
        self.assertIn('Group attribution: Table 2 assigns corneal haze to Blue2', source_row['limitations'])
        self.assertIn('not inhibitor-only Green rabbits', source_row['limitations'])
        self.assertNotIn('corneal haze/hyperemia and systemic signs in inhibitor-only', report + matrix_row['major_safety_liabilities'] + source_row['limitations'])

    def test_candidate_controlled_status_and_receipt_role_pin(self) -> None:
        with self.subTest('controlled vocabulary'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            def mutate(rows):
                rows[0]['promotion_status'] = 'human_use_ready'
            mutate_csv(dossier, 'candidate_matrix.csv', mutate)
            receipt = load_json(dossier / 'receipt.json')
            receipt['candidate_evidence']['lanabecestat']['promotion_status'] = 'human_use_ready'
            write_json(dossier / 'receipt.json', receipt)
            with self.assertRaisesRegex(ValueError, 'uncontrolled candidate promotion status'):
                verifier.verify_dossier(dossier)
        with self.subTest('receipt role pin'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            receipt = load_json(dossier / 'receipt.json')
            receipt['candidate_evidence']['lanabecestat']['development_role'] = 'human clinical product'
            write_json(dossier / 'receipt.json', receipt)
            with self.assertRaisesRegex(ValueError, 'receipt-pinned candidate identity/role/promotion/blocker drift'):
                verifier.verify_dossier(dossier)

    def test_candidate_source_and_run_references_resolve(self) -> None:
        with self.subTest('unknown candidate source'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_csv(dossier, 'candidate_matrix.csv', lambda rows: rows[0].__setitem__('source_ids', 'PMID:00000000'))
            with self.assertRaisesRegex(ValueError, 'unknown source ID'):
                verifier.verify_dossier(dossier)
        with self.subTest('unknown candidate run'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_csv(dossier, 'candidate_matrix.csv', lambda rows: rows[0].__setitem__('desk_run_ids', '0'))
            with self.assertRaisesRegex(ValueError, 'zero/unknown ID'):
                verifier.verify_dossier(dossier)
        with self.subTest('unknown ledger run'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_csv(dossier, 'source_ledger.csv', lambda rows: rows[0].__setitem__('desk_run_ids', 'ffffffffffffffffffffffffffffffff'))
            with self.assertRaisesRegex(ValueError, 'unknown Desk run'):
                verifier.verify_dossier(dossier)

    def test_parallel_raw_and_inventory_neighbor_mutation_still_fails_receipt_tuple_pin(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            run_id = '274cf70ee7c34f14b141da1304324215'
            raw_rel = f'desk-artifacts/{run_id}/result.json'
            def mutate_raw(payload):
                key = payload['molecules'][1]['record']['InChIKey']
                payload['molecules'][1]['record']['InChIKey'] = key[:-1] + 'X'
            mutate_json(dossier, raw_rel, mutate_raw)
            def mutate_inventory(rows):
                row = next(row for row in rows if row['neighbor_run_id'] == run_id and row['row_index'] == '2')
                row['inchikey'] = row['inchikey'][:-1] + 'X'
            mutate_csv(dossier, 'neighbor_inventory.csv', mutate_inventory)
            with self.assertRaisesRegex(ValueError, 'receipt-pinned neighbor identity/classification tuples drift'):
                verifier.verify_dossier(dossier)

    def test_source_claim_overstatement_fails_after_rehash(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            def mutate(rows):
                row = next(row for row in rows if row['source_id'] == '29199322')
                row['exact_supported_claim'] = 'Establishes human anterior-iris efficacy and clinical safety.'
            mutate_csv(dossier, 'source_ledger.csv', mutate)
            with self.assertRaisesRegex(ValueError, 'source claim/limitation digest drift'):
                verifier.verify_dossier(dossier)

    def test_raw_stored_bytes_and_hash_checked_after_output_rehash(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            rel = 'desk-artifacts/9cbd8476c3264709b68948e1c6da02ef/pubmed.json'
            path = dossier / rel
            path.write_bytes(path.read_bytes() + b' ')
            rehash(dossier, rel)
            with self.assertRaisesRegex(ValueError, 'raw stored bytes/SHA256 mismatch'):
                verifier.verify_dossier(dossier)

    def test_raw_original_hash_and_bytes_are_strict_and_cross_checked(self) -> None:
        with self.subTest('malformed original hash'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, 'desk-artifacts/index.json', lambda payload: payload['artifacts'][0].__setitem__('source_sha256', 'not-a-hash'))
            with self.assertRaisesRegex(ValueError, 'invalid raw original/stored hash'):
                verifier.verify_dossier(dossier)
        with self.subTest('negative bytes'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, 'desk-artifacts/index.json', lambda payload: payload['artifacts'][0].__setitem__('source_bytes', -1))
            with self.assertRaisesRegex(ValueError, 'invalid raw original/stored byte count'):
                verifier.verify_dossier(dossier)
        with self.subTest('original bytes disagree with run index'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, 'desk-artifacts/index.json', lambda payload: payload['artifacts'][0].__setitem__('source_bytes', payload['artifacts'][0]['source_bytes'] + 1))
            with self.assertRaisesRegex(ValueError, 'raw original source hash/bytes mismatch'):
                verifier.verify_dossier(dossier)

    def test_coordinated_raw_rename_cannot_bypass_fixed_path_inventory(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            run_id = '9cbd8476c3264709b68948e1c6da02ef'
            old_rel = f'desk-artifacts/{run_id}/pubmed.json'
            new_rel = f'desk-artifacts/{run_id}/renamed.json'
            (dossier / old_rel).rename(dossier / new_rel)
            receipt = load_json(dossier / 'receipt.json')
            receipt['outputs'][new_rel] = receipt['outputs'].pop(old_rel)
            write_json(dossier / 'receipt.json', receipt)
            manifest_rel = f'desk-artifacts/{run_id}/manifest.json'
            manifest = load_json(dossier / manifest_rel)
            manifest['outputs']['renamed.json'] = manifest['outputs'].pop('pubmed.json')
            write_json(dossier / manifest_rel, manifest)
            rehash(dossier, manifest_rel)
            index = load_json(dossier / 'desk-artifacts' / 'index.json')
            entry = next(row for row in index['artifacts'] if row['path'] == old_rel)
            entry['path'] = new_rel
            write_json(dossier / 'desk-artifacts' / 'index.json', index)
            rehash(dossier, 'desk-artifacts/index.json')
            with self.assertRaisesRegex(ValueError, 'pinned raw-artifact path is missing'):
                verifier.verify_dossier(dossier)

    def test_unexpected_directory_and_output_path_escape_fail(self) -> None:
        with self.subTest('unexpected directory'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            (dossier / 'unexpected-empty-directory').mkdir()
            with self.assertRaisesRegex(ValueError, 'unexpected or missing dossier directories'):
                verifier.verify_dossier(dossier)
        with self.subTest('output path escape'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            receipt = load_json(dossier / 'receipt.json')
            first = next(iter(receipt['outputs']))
            receipt['outputs']['../escape.json'] = receipt['outputs'].pop(first)
            write_json(dossier / 'receipt.json', receipt)
            with self.assertRaisesRegex(ValueError, 'receipt output paths|invalid output path|escapes dossier'):
                verifier.verify_dossier(dossier)

    def test_run_manifest_result_and_provider_hashes_are_valid_and_cross_checked(self) -> None:
        with self.subTest('manifest hash validity'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, 'desk-run-index.json', lambda payload: payload['runs'][0].__setitem__('manifest_sha256', 'truthy-but-invalid'))
            with self.assertRaisesRegex(ValueError, 'invalid run manifest hash/bytes'):
                verifier.verify_dossier(dossier)
        with self.subTest('provider original metadata'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            def mutate(payload):
                run = next(run for run in payload['runs'] if run['run_id'] == '9cbd8476c3264709b68948e1c6da02ef')
                provider = next(p for p in run['providers'] if p['provider'] == 'pubmed')
                provider['artifact_sha256'] = '0' * 64
            mutate_json(dossier, 'desk-run-index.json', mutate)
            with self.assertRaisesRegex(ValueError, 'provider original hash/bytes mismatch'):
                verifier.verify_dossier(dossier)

    def test_unified_wave_accounting_contradiction_fails(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            receipt = load_json(dossier / 'receipt.json')
            receipt['unified_wave_accounting']['existing_unified_counts_expected'] = {'runs': 15, 'outputs': 86, 'tracked_input_pins': 22}
            write_json(dossier / 'receipt.json', receipt)
            with self.assertRaisesRegex(ValueError, 'unified wave accounting drift'):
                verifier.verify_dossier(dossier)

    def test_report_intervening_campaign_readiness_mutation_regression(self) -> None:
        mutations = (
            'An existing molecule in this campaign meets the target profile. No existing molecule is human-use-ready.',
            'A molecule in clinical development meets the target profile.',
        )
        for statement in mutations:
            with self.subTest(statement=statement), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                path = dossier / 'SYSTEMIC_CANDIDATE_REPORT.md'
                path.write_text(path.read_text(encoding='utf-8') + '\n' + statement + '\n', encoding='utf-8')
                rehash(dossier, 'SYSTEMIC_CANDIDATE_REPORT.md')
                with self.assertRaisesRegex(ValueError, 'contradictory report claim'):
                    verifier.verify_dossier(dossier)

    def test_report_contradictions_and_structured_decision_drift_fail(self) -> None:
        with self.subTest('contradictory profile statement'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            path = dossier / 'SYSTEMIC_CANDIDATE_REPORT.md'
            path.write_text(path.read_text(encoding='utf-8') + '\nAn existing molecule meets the target profile.\n', encoding='utf-8')
            rehash(dossier, 'SYSTEMIC_CANDIDATE_REPORT.md')
            with self.assertRaisesRegex(ValueError, 'contradictory report claim'):
                verifier.verify_dossier(dossier)
        with self.subTest('structured readiness drift'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            receipt = load_json(dossier / 'receipt.json')
            receipt['report_decision_claims']['human_use_ready'] = True
            write_json(dossier / 'receipt.json', receipt)
            with self.assertRaisesRegex(ValueError, 'structured report decision claims drift'):
                verifier.verify_dossier(dossier)

    def test_missing_key_source_candidate_bad_counts_and_neighbor_rows_fail(self) -> None:
        with self.subTest('missing key source'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_csv(dossier, 'source_ledger.csv', lambda rows: rows.pop(0))
            with self.assertRaisesRegex(ValueError, 'key source IDs drift'):
                verifier.verify_dossier(dossier)
        with self.subTest('missing candidate'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_csv(dossier, 'candidate_matrix.csv', lambda rows: rows.pop(0))
            with self.assertRaisesRegex(ValueError, 'candidate required rows drift'):
                verifier.verify_dossier(dossier)
        with self.subTest('bad counts'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, 'desk-run-index.json', lambda payload: payload['summary'].__setitem__('search_complete', 63))
            with self.assertRaisesRegex(ValueError, 'exact summary drift'):
                verifier.verify_dossier(dossier)
        with self.subTest('neighbor row drift'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_csv(dossier, 'neighbor_inventory.csv', lambda rows: rows.pop())
            with self.assertRaisesRegex(ValueError, '38 rows'):
                verifier.verify_dossier(dossier)

    def test_output_hash_duplicate_json_and_readiness_flags_fail(self) -> None:
        with self.subTest('output hash drift'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            path = dossier / 'SYSTEMIC_CANDIDATE_REPORT.md'
            original = path.read_bytes()
            path.write_bytes(original[:-1] + b'X')
            with self.assertRaisesRegex(ValueError, 'output hash drift|output byte drift'):
                verifier.verify_dossier(dossier)
        with self.subTest('duplicate JSON'), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            path = dossier / 'desk-run-index.json'
            text = path.read_text(encoding='utf-8')
            path.write_text(text.replace('"schema":', '"schema": "duplicate", "schema":', 1), encoding='utf-8')
            rehash(dossier, 'desk-run-index.json')
            with self.assertRaisesRegex(ValueError, 'duplicate JSON key'):
                verifier.verify_dossier(dossier)
        for flag in ('human_use_ready', 'anterior_iris_efficacy_established'):
            with self.subTest(flag=flag), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                receipt = load_json(dossier / 'receipt.json')
                receipt['claim_boundary'][flag] = True
                write_json(dossier / 'receipt.json', receipt)
                with self.assertRaisesRegex(ValueError, 'claim boundary drift'):
                    verifier.verify_dossier(dossier)


if __name__ == '__main__':
    unittest.main()
