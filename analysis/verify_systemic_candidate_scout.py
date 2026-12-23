#!/usr/bin/env python3
"""Read-only, fail-closed verifier for the additive systemic-candidate dossier.

Standard library only. Validates strict JSON/path confinement, exact campaign
and receipt accounting, candidate/source/run links, pinned evidence claims,
neighbor identities, raw original/stored artifacts, report decisions, and the
unchanged 14/85/21 unified-wave boundary. No network or workbench data is read.
Hashes establish byte identity, not biological or clinical validity.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sys
from collections import Counter
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_DOSSIER = REPO_ROOT / 'research' / 'systemic-candidate-scout-2026-12-15'
CAMPAIGN = 'ae046a7f2eb9422ab26d490e85180624'  # SECRETS-GUARD-IGNORE: public campaign ID
BLUEPRINT = 'e76067b152af423186516d038575e59b'  # SECRETS-GUARD-IGNORE: public blueprint ID
WORKBENCH_COMMIT = '6b53ce26f09ffa2bb0719815104c24ed3e2c95d1'
EXPECTED_SUMMARY = {
    'total_runs': 91, 'search_runs': 75, 'search_complete': 64, 'search_partial': 11,
    'compound_runs': 13, 'compound_complete': 7, 'compound_failed': 6,
    'neighbor_runs': 3, 'neighbor_complete': 3, 'neighbor_failed': 0,
    'returned_search_records_not_unique_papers': 1258, 'unique_papers_claimed': False,
}
EXPECTED_RUN_IDS = set(['03c4c8914dcd46e5a1290a89fbef76ba', '0428bcae204e423e8e854009f7c36ab7', '061a5225b58d466ba0825101ba653d59', '09be28d9858b4cfb871793e02947c8fa', '0a382feeeac9498bb9a10547c48cf585', '0e5df8b734d347d99c6d7474bc946140', '0f8a00755ca349b394b8c33cdaad2e65', '10f394b9b5c34e4ea1287d5c23a1242d', '1602f4db48124a5f9f26f39cf15a8ec9', '192b54155d1f4a8cac1038763aa17b1e', '1994e9d2c23d44b9b9f6692748728626', '1b3f1ea37d1d49d88b248df983caa47f', '22b966223b8e4da081a974402eb1168d', '253a25b261534435aa20a33eef8c2830', '274cf70ee7c34f14b141da1304324215', '29612a23ee4f43448d8c85065e5ccce9', '2b9f65e801d34d77b959c1a6d3a56632', '2d3bd4eba6164e57b4e8651f6c70bd6f', '2f8c64b146a44a58b6b8350aff5d6f3b', '333d6da9fe2b4c8c9e065582d736f5e1', '3355aad17726443bbb0d4bf5579565dd', '34ac06f9e55e49bfb5e4c3fc03d80999', '375977bd172940cdb47bdc63b3f403be', '3af4c67b234145fa8e0137e6a4e10c18', '3d87b7c33839472e9b49feace892e184', '4280315ae1c94865867d22c738815ce6', '434979c1e5af4bdd9dfff62d0f4f404b', '43badf29caf6443ab126e8cf8861991c', '4d5272ca1e61432b85694df4f18da179', '521bfe9682814f58b3a57a60dc2bc07b', '53413829d633494f91653ed524c9c6d6', '5ef12ed6f99540669a2953e875746ed7', '61fecc7450054f7cbdb1f81cde28cd63', '64cc0badf9134c79a446594145f851f1', '653fb6e73a7f4325b2fd4a327243bffb', '6bffc00952144ba3be8ef4fd6d66d7fd', '6d00fb92cd6842d6b2439873f5ee4022', '717e5685c2aa47d78028e4006dbeb520', '718fd369abfa4a3798b7d3d3dbbcd698', '745cb2961cbe4d5ebc70c7bf2638d0ab', '74ff355e865647b1b7bc1fcdf4d1f372', '7a01a294f8b0422ba2dd9c115cc3012c', '7ad466c2a38144799c3b1a7d3da756ef', '8350b0beedd3456a97ffedbc84563829', '83cf96e3d0d743e19b5598ed75a671f4', '84951d72f13a4f9ca000c16423b90b62', '8cd086ee6a454df1911ec1db6e4fae3e', '951a11d418314f1a9261cf2fdec59ecd', '97f7eada82a8470b98da861bd85cec7e', '99ebd96ba15f440fa6d3636d3de9c045', '9abf3edceaaa46ec8b221d7bd1e2793b', '9cbd8476c3264709b68948e1c6da02ef', '9f2b2952057746738ff74ac8336212f1', '9fa235f588f147d197d98b8ee6e224a5', 'a049746b7c504c429acbaa2d9b4ce683', 'a3891fc0c618425bb4489102c42ca411', 'a9bbf62296994e3c8ebc5588ca95e969', 'a9d153b0b934481b9d11f7ab9b44dabe', 'a9f03be96ce4467a8c4c96b6e69aea63', 'ad83e8c66a0446b3a9528ea2a85667d3', 'aec16a6c7fd74a6abe90b17a5662d22a', 'b2e4e895632d417e9c5521df7f61b89d', 'b563c7d0e7854f398e398212abaec325', 'b5f9b2c673f746dbb6d9cc8701a29184', 'b8bb8c9e1ea64b609279bab2c71786ed', 'b8fd498e3c0d46ba820205acae1d6056', 'ba12b6c321b945688207b11bf9087bdf', 'bcbd69fce1cf442cb10a329cd65659d1', 'c091be12fe1e45c2bc405e10509b1917', 'c6fa8a643a0448a18a7e528c0f7c5c89', 'c9aeb272b4874dafae4c64e8f8fba6d3', 'cbda31135eeb4d6ab9afd88e0b8672dd', 'd0c3b180f7354d6c8ded6e5e25a7a975', 'd59cba83fe3c4511a0ed8dc76ca73ef1', 'd83bddc4603c4b048050654b8a29ec52', 'd8414d608f2346cfa89ba8e9e711c1eb', 'ddc220ddd8b74a5ba1d2cda995a1fc38', 'de07c41624d543afafc848f9fd01b0e7', 'e27887dd50194e8dbe33a10e00d992fa', 'e3176736a05d4e28a0fa2fb6ee605eb2', 'e37272e41b004bd888755c487d950b0e', 'e3f4213117d84dbfbf110c9ef36dff2a', 'e4538de94db742028877b451522e7b12', 'e5b074812fa44eeeae46c6930d1b6ca0', 'e7b46ef9a1da4ef69ab6b8586f540beb', 'eb2dfaf3d5ef4d959056a7993d188429', 'eec767c9115245ebb5c36da92d58638e', 'ef4545fc8fa6415a8c3d386dc6861f01', 'f3e3dc2c79c141d3a2a5e6cb0724151f', 'f3e6a5a6243944fda4582b8ee324095c', 'fecd24b10bca41e2824f09605fdb5052'])
SUCCESS_COMPOUNDS = {'ad83e8c66a0446b3a9528ea2a85667d3': 'lanabecestat', '9fa235f588f147d197d98b8ee6e224a5': 'ML233', 'b5f9b2c673f746dbb6d9cc8701a29184': 'T1', '2f8c64b146a44a58b6b8350aff5d6f3b': 'alpha-methyl-DL-tyrosine', 'b8fd498e3c0d46ba820205acae1d6056': 'neferine', 'a3891fc0c618425bb4489102c42ca411': 'liensinine', '61fecc7450054f7cbdb1f81cde28cd63': 'methimazole'}
FAILED_COMPOUNDS = {'253a25b261534435aa20a33eef8c2830', '2d3bd4eba6164e57b4e8651f6c70bd6f', '3af4c67b234145fa8e0137e6a4e10c18', '7a01a294f8b0422ba2dd9c115cc3012c', 'e27887dd50194e8dbe33a10e00d992fa', 'eb2dfaf3d5ef4d959056a7993d188429'}
NEIGHBOR_RUNS = {'274cf70ee7c34f14b141da1304324215': 12, '34ac06f9e55e49bfb5e4c3fc03d80999': 13, 'e5b074812fa44eeeae46c6930d1b6ca0': 13}
KEY_SEARCH_RUNS = {'9cbd8476c3264709b68948e1c6da02ef', '09be28d9858b4cfb871793e02947c8fa', '4280315ae1c94865867d22c738815ce6', 'c091be12fe1e45c2bc405e10509b1917', 'c6fa8a643a0448a18a7e528c0f7c5c89', 'de07c41624d543afafc848f9fd01b0e7', 'aec16a6c7fd74a6abe90b17a5662d22a', '64cc0badf9134c79a446594145f851f1', '0f8a00755ca349b394b8c33cdaad2e65', '2b9f65e801d34d77b959c1a6d3a56632', '10f394b9b5c34e4ea1287d5c23a1242d', 'b2e4e895632d417e9c5521df7f61b89d', 'e7b46ef9a1da4ef69ab6b8586f540beb', '83cf96e3d0d743e19b5598ed75a671f4', '1602f4db48124a5f9f26f39cf15a8ec9', 'f3e3dc2c79c141d3a2a5e6cb0724151f', '521bfe9682814f58b3a57a60dc2bc07b', '1994e9d2c23d44b9b9f6692748728626', '375977bd172940cdb47bdc63b3f403be', 'd59cba83fe3c4511a0ed8dc76ca73ef1', '745cb2961cbe4d5ebc70c7bf2638d0ab', '653fb6e73a7f4325b2fd4a327243bffb', '717e5685c2aa47d78028e4006dbeb520', '951a11d418314f1a9261cf2fdec59ecd', '9f2b2952057746738ff74ac8336212f1'}
REQUIRED_CANDIDATES = {'lanabecestat', 'NB-360', 'AM-6494', 'PF-06751979', 'CNP520', 'alpha-methyl-DL-tyrosine', 'ML233', 'T1', 'neferine', 'liensinine', 'thiamidol', 'KT-939', 'methimazole', 'hydroquinone', 'nitisinone', 'imatinib', 'tranexamic acid', 'glutathione', 'zinc sulfate', 'moxifloxacin'}
PROMOTION_STATUSES = {'advance_only_to_paired_BACE2_vs_BACE1_and_human_melanocyte_gate', 'positive_animal_mechanistic_benchmark_only', 'BACE1_selective_comparator_only', 'BACE1_selective_pigment_sparing_comparator_only', 'experimental_eye_drop_comparator_only', 'reversible_zebrafish_TYR_probe_only', 'comparator_only_not_systemic_candidate', 'melanophagy_tool_only', 'human_TYR_assay_control_only', 'human_TYR_assay_and_withdrawal_control_only', 'exclude_systemic_candidate__topical_skin_comparator_only', 'exclude_systemic_candidate__disposition_and_toxicity_comparator', 'exclude_wrong_direction__human_iris_measurement_comparator', 'exclude_systemic_candidate__KIT_adverse_effect_comparator', 'exclude_systemic_candidate__skin_and_safety_comparator', 'exclude_systemic_candidate__route_and_safety_comparator', 'exclude_not_a_melanin_inhibitor_candidate', 'exclude_iris_injury_comparator_only'}
RESOLVED_IDENTITIES = {'lanabecestat': ('67979346', 'WKDNQONLGXOZRG-BOPKNSRXSA-N'), 'ML233': ('46905036', 'RSMZOLWJZGIWOV-ZZEZOPTASA-N'), 'T1': ('23651847', 'OEISQDWSEZCYNH-UHFFFAOYSA-N'), 'alpha-methyl-DL-tyrosine': ('3125', 'NHTGHBARYWONDQ-UHFFFAOYSA-N'), 'neferine': ('159654', 'MIBATSHDJRIUJK-ROJLCIKYSA-N'), 'liensinine': ('160644', 'XCUCMLUTCAKSOZ-FIRIVFDPSA-N'), 'methimazole': ('1349907', 'PMRYVIKBURPHAH-UHFFFAOYSA-N')}
REQUIRED_SOURCES = {'29199322', '26890753', '28618005', '29319935', '31764959', '26912421', '31589043', '29613789', '31424395', '30224383', '36411889', '9986745', '40155764', '25613357', '39305105', '29497133', '34537056', '30674731', '29166815', '34221222', '21323607', '39122118', '31243189', '27499402', '27088927', '40556995', '16120179', '38921184', '30133125', '41366617', '40976557', '41159291', '41515976', '18027166', '21152798', '21968110', '8975769', 'DOI:10.1016/j.jid.2018.01.019'}
SOURCE_TYPES = {'abstract', 'full text', 'review', 'case', 'title-only'}
FULL_TEXT_SOURCES = {'36411889': 'PMC9674870', '40155764': 'PMC11953452', '25613357': 'PMC4303873'}
CLAIM_BOUNDARY = {'literature_database_only': True, 'wet_lab_work': False, 'biological_validation': False, 'dosing_or_regimen': False, 'design_adoption': False, 'facility_contact': False, 'spend': False, 'clinical_or_iris_efficacy_claim': False, 'clinical_or_iris_safety_claim': False, 'human_use_ready': False, 'anterior_iris_efficacy_established': False, 'owner_approved_thresholds': False, 'included_in_unified_numerical_wave_count': False}
UNIFIED_WAVE_ACCOUNTING = {'additive_research_receipt': True, 'additive_to_unified_numerical_wave_count': False, 'included_in_14_run_numerical_wave_count': False, 'included_in_numerical_wave_count': False, 'existing_unified_counts_expected': {'runs': 14, 'outputs': 85, 'tracked_input_pins': 21}, 'unified_wave_receipt_counts_modified': False}
REPORT_DECISION_CLAIMS = {'existing_molecule_meets_target_profile': False, 'human_use_ready': False, 'anterior_iris_efficacy_established': False, 'analogs_inherit_parent_properties': False, 'next_gate': 'paired_BACE2_vs_BACE1_biochemical_selectivity_plus_human_melanocyte_PMEL_melanin_washout_then_route_specific_PK_tissue_distribution_and_anterior_iris_validation', 'alpha_methyl_DL_tyrosine_safety_attribution': 'PMC9674870_Table2_corneal_haze_Blue2_latanoprost_plus_2pct_inhibitor_not_Green; hyperemia_and_systemic_signs_reported_in_inhibitor_only_Green'}
EXPECTED_FILES = {'SYSTEMIC_CANDIDATE_REPORT.md', 'candidate_matrix.csv', 'source_ledger.csv', 'neighbor_inventory.csv', 'neighbor_summary.json', 'desk-run-index.json', 'desk-artifacts/README.md', 'desk-artifacts/index.json'}
SOURCE_SCRIPTS = {'analysis/verify_systemic_candidate_scout.py', 'analysis/test_systemic_candidate_scout.py'}
HEX64 = re.compile(r'^[0-9a-f]{64}$')
EMAIL = re.compile(r'[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}')


def _pairs(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out = {}
    for key, value in pairs:
        if key in out:
            raise ValueError(f'duplicate JSON key: {key!r}')
        out[key] = value
    return out


def _constant(token: str) -> Any:
    raise ValueError(f'non-finite JSON constant not permitted: {token!r}')


def load_strict(path: Path) -> Any:
    return json.loads(path.read_text(encoding='utf-8'), object_pairs_hook=_pairs, parse_constant=_constant)


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def text_sha(text: str) -> str:
    return hashlib.sha256(text.encode('utf-8')).hexdigest()


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding='utf-8', newline='') as handle:
        rows = list(csv.DictReader(handle))
    if not rows or any(None in row or any(value is None or value == '' for value in row.values()) for row in rows):
        raise ValueError(f'blank or malformed CSV fields: {path.name}')
    return rows


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def valid_hash(value: Any) -> bool:
    return isinstance(value, str) and HEX64.fullmatch(value) is not None


def valid_bytes(value: Any) -> bool:
    return type(value) is int and value >= 0


def split_ids(value: str) -> list[str]:
    require(value and not value.startswith(';') and not value.endswith(';'), 'empty or malformed ID list')
    parts = value.split(';')
    require(all(part and part not in {'0', 'unknown', 'not_reported'} for part in parts), f'zero/unknown ID in {value!r}')
    return parts


def neighbor_pin(row: dict[str, str]) -> dict[str, Any]:
    return {
        'parent_run_id': row['neighbor_run_id'], 'parent_cid': row['parent_cid'], 'cid': row['cid'],
        'full_inchikey': row['inchikey'], 'connectivity_key': row['connectivity_key'],
        'identity_classification': row['identity_classification'],
        'exact_parent_identity': row['exact_parent_identity'],
        'stereo_isotope_or_undefined_stereo_variant': row['stereo_isotope_or_undefined_stereo_variant'],
        'salt_or_multicomponent': row['salt_or_multicomponent'],
        'duplicate_full_inchikey': row['duplicate_full_inchikey'],
        'screening_status': row['screening_status'],
    }


def verify_dossier(dossier: Path = DEFAULT_DOSSIER, repo_root: Path = REPO_ROOT, expected_receipt_sha256: str | None = None) -> dict[str, Any]:
    dossier = dossier.resolve()
    receipt_path = dossier / 'receipt.json'
    actual_receipt_sha = sha256(receipt_path)
    if expected_receipt_sha256 is not None:
        require(valid_hash(expected_receipt_sha256), 'expected receipt SHA-256 must be 64 lowercase hexadecimal characters')
        require(actual_receipt_sha == expected_receipt_sha256, f'receipt SHA-256 mismatch: expected {expected_receipt_sha256}, got {actual_receipt_sha}')
    receipt = load_strict(receipt_path)
    require(receipt.get('schema') == 'reversible-iris-color-change/systemic-candidate-scout-receipt/2', 'receipt schema drift')
    require(receipt.get('date') == '2026-12-15', 'receipt date drift')
    require(receipt.get('campaign_id') == CAMPAIGN and receipt.get('blueprint_id') == BLUEPRINT, 'campaign or blueprint drift')
    require(receipt.get('workbench_source_commit') == WORKBENCH_COMMIT, 'workbench commit drift')
    require(receipt.get('run_summary') == EXPECTED_SUMMARY, 'receipt run-count/status summary drift')
    require(receipt.get('claim_boundary') == CLAIM_BOUNDARY, 'claim boundary drift')
    require(receipt.get('unified_wave_accounting') == UNIFIED_WAVE_ACCOUNTING, 'unified wave accounting drift; expected additive=false and 14/85/21')
    require(receipt.get('report_decision_claims') == REPORT_DECISION_CLAIMS, 'structured report decision claims drift')
    require(receipt.get('candidate_count') == 20 and receipt.get('source_ledger_count') == 38, 'candidate/source receipt count drift')
    require(receipt.get('raw_artifact_count') == 231, 'raw artifact count drift')

    actual_files = {p.relative_to(dossier).as_posix() for p in dossier.rglob('*') if p.is_file() and p.name != 'receipt.json'}
    actual_dirs = {p.relative_to(dossier).as_posix() for p in dossier.rglob('*') if p.is_dir()}
    expected_raw_paths = receipt.get('expected_raw_artifact_paths')
    require(isinstance(expected_raw_paths, list) and len(expected_raw_paths) == 231 and len(set(expected_raw_paths)) == 231, 'fixed raw-artifact path inventory drift')
    require(expected_raw_paths == sorted(expected_raw_paths), 'raw-artifact path inventory is not sorted')
    expected_dirs = {'desk-artifacts'} | {f'desk-artifacts/{run_id}' for run_id in set(SUCCESS_COMPOUNDS) | set(NEIGHBOR_RUNS) | KEY_SEARCH_RUNS}
    require(actual_dirs == expected_dirs, f'unexpected or missing dossier directories: {sorted(actual_dirs ^ expected_dirs)}')
    outputs = receipt.get('outputs')
    require(isinstance(outputs, dict) and set(outputs) == actual_files, 'receipt output paths do not exactly match dossier files')
    require(EXPECTED_FILES <= actual_files, 'required dossier file missing')
    require(set(expected_raw_paths) <= actual_files, 'pinned raw-artifact path is missing')
    for rel, metadata in outputs.items():
        require(isinstance(rel, str) and rel and not rel.startswith('/') and '..' not in Path(rel).parts, f'invalid output path: {rel}')
        target = (dossier / rel).resolve()
        require(target.is_relative_to(dossier), f'output escapes dossier: {rel}')
        require(target.is_file(), f'missing output: {rel}')
        require(isinstance(metadata, dict) and valid_bytes(metadata.get('bytes')) and metadata['bytes'] == target.stat().st_size, f'output byte drift: {rel}')
        require(valid_hash(metadata.get('sha256')) and metadata['sha256'] == sha256(target), f'output hash drift: {rel}')

    sources = receipt.get('analysis_sources')
    require(isinstance(sources, dict) and set(sources) == SOURCE_SCRIPTS, 'analysis source set drift')
    for rel, expected_hash in sources.items():
        source_path = (repo_root / rel).resolve()
        require(source_path.is_file() and valid_hash(expected_hash), f'missing analysis source: {rel}')
        require(expected_hash == sha256(source_path), f'analysis source hash drift: {rel}')
    for path in dossier.rglob('*.json'):
        load_strict(path)

    index = load_strict(dossier / 'desk-run-index.json')
    require(index.get('schema') == 'reversible-iris-color-change/systemic-candidate-desk-run-index/1', 'run-index schema drift')
    require(index.get('campaign_id') == CAMPAIGN and index.get('blueprint_id') == BLUEPRINT, 'run-index campaign drift')
    require(index.get('workbench_source_commit') == WORKBENCH_COMMIT, 'run-index workbench drift')
    require(index.get('summary') == EXPECTED_SUMMARY, 'run-index exact summary drift')
    runs = index.get('runs')
    require(isinstance(runs, list) and len(runs) == 91 and {r.get('run_id') for r in runs} == EXPECTED_RUN_IDS, 'run-index run ID set drift')
    by_id = {r['run_id']: r for r in runs}
    require(len(by_id) == 91, 'duplicate run ID')
    require(all(r.get('campaign_id') == CAMPAIGN and r.get('blueprint_id') == BLUEPRINT for r in runs), 'run campaign metadata drift')
    require(all(r.get('exact_query_or_name') not in {'', 'not_reported'} for r in runs), 'exact query/name missing')
    for run in runs:
        require(valid_hash(run.get('manifest_sha256')) and valid_bytes(run.get('manifest_bytes')), f'invalid run manifest hash/bytes: {run["run_id"]}')
        require(valid_hash(run.get('result_sha256')) and valid_bytes(run.get('result_bytes')), f'invalid run result hash/bytes: {run["run_id"]}')
        output_artifacts = run.get('output_artifacts')
        require(isinstance(output_artifacts, dict) and output_artifacts, f'run output artifacts missing: {run["run_id"]}')
        for name, artifact in output_artifacts.items():
            require(isinstance(name, str) and name and valid_hash(artifact.get('sha256')) and valid_bytes(artifact.get('bytes')), f'invalid run output artifact metadata: {run["run_id"]}/{name}')
        require(output_artifacts['result.json'] == {'sha256': run['result_sha256'], 'bytes': run['result_bytes']}, f'result metadata disagrees with run outputs: {run["run_id"]}')
        for provider in run.get('providers', []):
            require(type(provider.get('returned_record_count')) is int and provider['returned_record_count'] >= 0, f'invalid provider count: {run["run_id"]}')
            if provider.get('artifact_path') == 'not_reported':
                require(provider.get('artifact_sha256') == 'not_reported' and provider.get('artifact_bytes') == 'not_reported', f'missing-provider metadata drift: {run["run_id"]}')
            else:
                require(valid_hash(provider.get('artifact_sha256')) and valid_bytes(provider.get('artifact_bytes')), f'invalid provider hash/bytes: {run["run_id"]}')
    require(sum(r.get('provider_returned_record_count') for r in runs if r.get('kind') == 'search') == 1258, 'provider returned-record sum drift')
    status_counts = Counter((r.get('kind'), r.get('status')) for r in runs)
    require(status_counts[('search', 'complete')] == 64 and status_counts[('search', 'partial')] == 11, 'search status drift')
    require(status_counts[('compound', 'complete')] == 7 and status_counts[('compound', 'failed')] == 6, 'compound status drift')
    require(status_counts[('neighbors', 'complete')] == 3, 'neighbor status drift')
    require({rid for rid, r in by_id.items() if r['kind'] == 'compound' and r['status'] == 'complete'} == set(SUCCESS_COMPOUNDS), 'successful compound set drift')
    require({rid for rid, r in by_id.items() if r['kind'] == 'compound' and r['status'] == 'failed'} == FAILED_COMPOUNDS, 'failed compound set drift')
    require(all(r['error'] != 'not_reported' for r in runs if r['status'] == 'failed'), 'failed runtime error not indexed')

    candidates = read_csv(dossier / 'candidate_matrix.csv')
    ledger = read_csv(dossier / 'source_ledger.csv')
    require(len(candidates) == 20 and {r['candidate'] for r in candidates} == REQUIRED_CANDIDATES, 'candidate required rows drift')
    require(len(ledger) == 38 and {r['source_id'] for r in ledger} == REQUIRED_SOURCES, 'key source IDs drift')
    ledger_by_id = {r['source_id']: r for r in ledger}
    candidate_evidence = {
        row['candidate']: {key: row[key] for key in ('identity_resolution', 'cid', 'inchikey', 'development_role', 'promotion_status', 'blocker')}
        for row in candidates
    }
    require(receipt.get('candidate_evidence') == candidate_evidence, 'receipt-pinned candidate identity/role/promotion/blocker drift')
    for row in candidates:
        name = row['candidate']
        require(row['promotion_status'] in PROMOTION_STATUSES, f'uncontrolled candidate promotion status: {name}')
        require(row['blocker'] not in {'', 'not_reported'}, f'candidate blocker missing: {name}')
        lowered = row['promotion_status'].lower()
        require(not any(term in lowered for term in ('human_use_ready', 'clinical_ready', 'iris_ready', 'approved_for_human_use', 'ready_for_human_use')), f'status implies human/clinical/iris readiness: {name}')
        for source_ref in split_ids(row['source_ids']):
            source_id = source_ref.removeprefix('PMID:')
            require(source_id in ledger_by_id, f'candidate references unknown source ID: {name}/{source_ref}')
        run_ids = split_ids(row['desk_run_ids'])
        require('not_found_in_campaign' not in run_ids, f'candidate has unresolved Desk run ID: {name}')
        for run_id in run_ids:
            require(run_id in by_id, f'candidate references unknown Desk run: {name}/{run_id}')
        if name in SUCCESS_COMPOUNDS.values():
            expected_compound = next(rid for rid, candidate_name in SUCCESS_COMPOUNDS.items() if candidate_name == name)
            require(expected_compound in run_ids and by_id[expected_compound]['status'] == 'complete', f'resolved candidate lacks successful compound run: {name}')
            require((row['cid'], row['inchikey']) == RESOLVED_IDENTITIES[name], f'identity drift: {name}')
        for run_id in run_ids:
            if by_id[run_id]['kind'] == 'compound':
                require(by_id[run_id]['status'] in {'complete', 'failed'}, f'invalid compound run status: {run_id}')
            else:
                require(by_id[run_id]['kind'] in {'search', 'neighbors'} and by_id[run_id]['status'] == 'complete', f'candidate relies on incomplete/non-evidence run: {name}/{run_id}')

    source_claims = {
        row['source_id']: {'source_type': row['source_type'], 'supported_claim_sha256': text_sha(row['exact_supported_claim']), 'limitations_sha256': text_sha(row['limitations'])}
        for row in ledger
    }
    require(receipt.get('source_claims') == source_claims, 'receipt-pinned source claim/limitation digest drift')
    for row in ledger:
        source_id = row['source_id']
        require(row['source_type'] in SOURCE_TYPES, f'source type drift: {source_id}')
        require(row['exact_supported_claim'] and row['limitations'], f'source claim/limitation missing: {source_id}')
        if row['source_type'] == 'title-only':
            require('title-only' in row['limitations'].lower(), f'title-only limitation missing: {source_id}')
        run_ids = split_ids(row['desk_run_ids'])
        if run_ids == ['not_found_in_campaign']:
            require(source_id == 'DOI:10.1016/j.jid.2018.01.019', f'unexpected absent source run: {source_id}')
        else:
            for run_id in run_ids:
                require(run_id in by_id, f'source references unknown Desk run: {source_id}/{run_id}')
                require(by_id[run_id]['kind'] == 'search' and by_id[run_id]['status'] == 'complete', f'source relies on incomplete/non-search run: {source_id}/{run_id}')
    for source_id, pmcid in FULL_TEXT_SOURCES.items():
        row = ledger_by_id[source_id]
        require(row['source_type'] == 'full text' and row['pmcid'] == pmcid and pmcid in row['url'], f'full-text source drift: {source_id}')

    neighbors = read_csv(dossier / 'neighbor_inventory.csv')
    require(len(neighbors) == 38, 'neighbor inventory must contain 38 rows')
    neighbor_pins = [neighbor_pin(row) for row in neighbors]
    require(receipt.get('neighbor_identities') == neighbor_pins, 'receipt-pinned neighbor identity/classification tuples drift')
    require(len({r['inchikey'] for r in neighbors}) == 38 and len({r['connectivity_key'] for r in neighbors}) == 35, 'neighbor identity/connectivity count drift')
    require(all(r['connectivity_key'] == r['inchikey'].split('-')[0] for r in neighbors), 'connectivity key is not first InChIKey block')
    require(sum(r['screening_status'] == 'parent_reference_only' for r in neighbors) == 3, 'parent reference count drift')
    require(sum(r['screening_status'] == 'unreviewed_structural_neighbor' for r in neighbors) == 35, 'nonparent screening status drift')
    require(all(r['sdf_sha256'] == 'not_reported' and r['biological_inheritance'].startswith('none;') for r in neighbors), 'neighbor SDF/biological inheritance drift')
    for run_id, expected_rows in NEIGHBOR_RUNS.items():
        subset = [r for r in neighbors if r['neighbor_run_id'] == run_id]
        require(len(subset) == expected_rows, f'neighbor parent/run row drift: {run_id}')
        raw = load_strict(dossier / 'desk-artifacts' / run_id / 'result.json')['molecules']
        require(len(raw) == expected_rows, f'raw neighbor row drift: {run_id}')
        for inventory_row, raw_row in zip(subset, raw):
            require(inventory_row['cid'] == str(raw_row['cid']) and inventory_row['inchikey'] == raw_row['record']['InChIKey'], f'neighbor raw identity drift: {run_id}')
            require(inventory_row['canonical_smiles'] == raw_row['smiles'] and inventory_row['name'] == raw_row['record']['Title'], f'neighbor raw structure/name drift: {run_id}')
            for field in ('mw', 'logp', 'tpsa', 'hbd', 'hba', 'rotatable', 'unspecified_stereo', 'similarity'):
                require(inventory_row[field] == str(raw_row.get(field, 'not_reported')), f'neighbor descriptor drift: {run_id}/{field}')
    neighbor_summary = load_strict(dossier / 'neighbor_summary.json')
    expected_neighbor_summary = {'returned_rows': 38, 'unique_full_inchikeys': 38, 'unique_connectivity_keys': 35, 'parent_rows': 3, 'nonparent_unreviewed_rows': 35, 'per_run': {rid: {'rows': count, 'unique_connectivity_keys': len({r['connectivity_key'] for r in neighbors if r['neighbor_run_id'] == rid}), 'unique_full_inchikeys': count} for rid, count in NEIGHBOR_RUNS.items()}}
    for key, value in expected_neighbor_summary.items():
        require(neighbor_summary.get(key) == value, 'neighbor summary counts drift')
    require(receipt.get('neighbor_summary') == expected_neighbor_summary, 'receipt neighbor summary drift')

    artifact_index = load_strict(dossier / 'desk-artifacts' / 'index.json')
    artifacts = artifact_index.get('artifacts')
    require(isinstance(artifacts, list) and len(artifacts) == 231, 'selected raw artifact inventory drift')
    artifact_paths = [a['path'] for a in artifacts]
    require(sorted(artifact_paths) == expected_raw_paths and len(set(artifact_paths)) == 231, 'raw-artifact fixed path inventory mismatch')
    raw_metadata = {}
    for artifact in artifacts:
        rel = artifact['path']
        run_id = artifact['run_id']
        name = Path(rel).name
        require(rel.startswith(f'desk-artifacts/{run_id}/') and '..' not in Path(rel).parts and not rel.startswith('/'), f'raw-artifact path escape: {rel}')
        for key in ('source_sha256', 'sha256'):
            require(valid_hash(artifact.get(key)), f'invalid raw original/stored hash: {rel}/{key}')
        for key in ('source_bytes', 'bytes'):
            require(valid_bytes(artifact.get(key)), f'invalid raw original/stored byte count: {rel}/{key}')
        require(isinstance(artifact.get('redaction'), str) and artifact['redaction'], f'raw redaction metadata missing: {rel}')
        stored_path = (dossier / rel).resolve()
        require(stored_path.is_relative_to(dossier) and stored_path.is_file(), f'raw stored artifact missing/escapes: {rel}')
        require(stored_path.stat().st_size == artifact['bytes'] and sha256(stored_path) == artifact['sha256'], f'raw stored bytes/SHA256 mismatch: {rel}')
        if name == 'manifest.json':
            expected = {'sha256': by_id[run_id]['manifest_sha256'], 'bytes': by_id[run_id]['manifest_bytes']}
        else:
            expected = by_id[run_id]['output_artifacts'].get(name)
        require(isinstance(expected, dict), f'no run-index original artifact metadata: {rel}')
        require(artifact['source_sha256'] == expected['sha256'] and artifact['source_bytes'] == expected['bytes'], f'raw original source hash/bytes mismatch: {rel}')
        raw_metadata[rel] = {'run_id': run_id, 'kind': artifact['kind'], 'original_sha256': artifact['source_sha256'], 'original_bytes': artifact['source_bytes'], 'stored_sha256': artifact['sha256'], 'stored_bytes': artifact['bytes'], 'redaction': artifact['redaction']}
        if artifact['kind'] == 'search' and name in {'pubmed.json', 'europepmc.json', 'openalex.json'}:
            provider_matches = [p for p in by_id[run_id]['providers'] if p.get('artifact_path', '').endswith('/' + name)]
            require(len(provider_matches) == 1, f'provider raw metadata not uniquely resolved: {rel}')
            provider = provider_matches[0]
            require(provider['artifact_sha256'] == artifact['source_sha256'] and provider['artifact_bytes'] == artifact['source_bytes'], f'provider original hash/bytes mismatch: {rel}')
    require(receipt.get('raw_artifacts') == raw_metadata, 'receipt-pinned raw original/stored metadata drift')
    for run_id in set(SUCCESS_COMPOUNDS) | set(NEIGHBOR_RUNS):
        manifest = load_strict(dossier / 'desk-artifacts' / run_id / 'manifest.json')
        expected = {f'desk-artifacts/{run_id}/{name}' for name in set(manifest['outputs']) | {'manifest.json'}}
        require(expected <= set(artifact_paths), f'compound/neighbor raw output missing: {run_id}')
    for run_id in KEY_SEARCH_RUNS:
        expected = {f'desk-artifacts/{run_id}/{name}' for name in ('manifest.json', 'result.json', 'pubmed.json', 'europepmc.json', 'openalex.json')}
        require(expected <= set(artifact_paths), f'key search result/manifest/provider artifact missing: {run_id}')

    report = (dossier / 'SYSTEMIC_CANDIDATE_REPORT.md').read_text(encoding='utf-8')
    for phrase in ('not biological validation', 'No existing molecule', 'Next discriminating gate', '1,258 records, not 1,258 unique papers', '35 unique connectivity keys', "Table 2 assigns corneal haze to Blue2's latanoprost+2% inhibitor eye", 'not** to inhibitor-only Green rabbits', 'Hyperemia and systemic signs were reported in the inhibitor-only Green group'):
        require(phrase in report, f'report claim/source-attribution boundary missing: {phrase}')
    for pattern in (r'(?<!no\s)(?:(?:an?\s+)?existing molecule|a molecule)(?:\s+(?:in|for|among|within)\s+(?:this\s+)?(?:campaign|clinical|human|ocular|iris)[^.\n]{0,60})?\s+meets the target profile', r'human[-_ ]use[-_ ]ready\s*[:=]\s*true', r'established anterior[- ]iris efficacy', r'anterior[- ]iris efficacy is established', r'(?<!not\s)ready for human use', r'(?<!no\s)analog inherits', r'(?<!no\s)neighbor inherits', r'\banalogs inherit\b', r'\bneighbors inherit\b'):
        require(re.search(pattern, report, re.IGNORECASE) is None, f'contradictory report claim: {pattern}')
    for path in dossier.rglob('*'):
        if path.is_file() and path.suffix.lower() in {'.json', '.csv', '.md'}:
            text = path.read_text(encoding='utf-8')
            require(re.search(r'human_use_ready["\']?\s*[:=]\s*true', text, re.IGNORECASE) is None, f'accidental human_use_ready=true: {path.name}')
            require(re.search(r'anterior_iris_efficacy_established["\']?\s*[:=]\s*true', text, re.IGNORECASE) is None, f'accidental anterior_iris_efficacy_established=true: {path.name}')
            require(EMAIL.search(text) is None, f'unredacted email address: {path.name}')

    return {
        'ok': True, 'schema': 'reversible-iris-color-change/systemic-candidate-scout-verification/2',
        'receipt_sha256': actual_receipt_sha, 'runs_verified': 91,
        'returned_search_records_not_unique_papers': 1258, 'candidates_verified': 20,
        'sources_verified': 38, 'neighbor_rows_verified': 38, 'unique_connectivity_keys': 35,
        'raw_artifacts_verified': 231, 'outputs_verified': len(outputs), 'analysis_sources_verified': 2,
        'unified_wave_counts': {'runs': 14, 'outputs': 85, 'tracked_input_pins': 21},
        'scientific_validity': 'literature/database only; hashes and tests do not establish biological, clinical, or anterior-iris efficacy or safety',
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dossier', type=Path, default=DEFAULT_DOSSIER)
    parser.add_argument('--repo-root', type=Path, default=REPO_ROOT)
    parser.add_argument('--receipt-sha256', help='Independently recorded expected dossier receipt SHA-256')
    parser.add_argument('--json', action='store_true', dest='as_json')
    args = parser.parse_args(argv)
    try:
        result = verify_dossier(args.dossier, args.repo_root, args.receipt_sha256)
    except (OSError, ValueError, KeyError, IndexError, StopIteration, json.JSONDecodeError, csv.Error) as exc:
        print(f'Systemic candidate scout verification FAILED: {exc}', file=sys.stderr)
        return 1
    if args.as_json:
        print(json.dumps(result, indent=2, allow_nan=False))
    else:
        print('Systemic candidate scout verification OK: 91 runs; 20 candidates; 38 sources; 38 neighbor rows/35 connectivity keys; 231 raw artifacts.')
        print(f"Verified {result['outputs_verified']} outputs and 2 analysis sources; unified waves remain 14/85/21. Literature/database evidence only.")
        print(f"Receipt SHA-256: {result['receipt_sha256']}")
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
