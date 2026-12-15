#!/usr/bin/env python3
"""Offline fail-closed verifier for the zero-docking BACE readiness dossier."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
import shlex
from pathlib import Path
from typing import Any

from rdkit import Chem, RDLogger

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_DOSSIER = REPO_ROOT / 'analysis' / 'bace-pair-readiness-run-2026-12-15'
CAMPAIGN = '347ec4c4709c4541adba587da4e78375'  # SECRETS-GUARD-IGNORE: public campaign ID
BLUEPRINT = 'e76067b152af423186516d038575e59b'  # SECRETS-GUARD-IGNORE: public blueprint ID
NEIGHBOR_CAMPAIGN = 'ae046a7f2eb9422ab26d490e85180624'  # SECRETS-GUARD-IGNORE: public campaign ID
NEIGHBOR_RUN = '274cf70ee7c34f14b141da1304324215'  # SECRETS-GUARD-IGNORE: public run ID
WORKBENCH_COMMIT = '6b53ce26f09ffa2bb0719815104c24ed3e2c95d1'
RDLogger.DisableLog('rdApp.warning')

STRUCTURES = {
    '7D2V': ('BACE1', '66F', 'YHYKUSGACIYRML-KRWDZBQOSA-N', 2.10, 'P56817', 43, 412, 5, 416, False, '33719429', '10.1021/acs.jmedchem.0c01858'),
    '7D5B': ('BACE2', '66F', 'YHYKUSGACIYRML-KRWDZBQOSA-N', 1.31, 'Q9Y5Z0', 75, 386, 1, 386, True, '33719429', '10.1021/acs.jmedchem.0c01858'),
    '6JSN': ('BACE1', 'C7O', 'DZTJZUAOGBUBNK-HXUWFJFHSA-N', 2.60, 'P56817', 43, 412, 5, 416, False, '31021626', '10.1021/acs.jmedchem.9b00309'),
    '6JSZ': ('BACE2', 'C7O', 'DZTJZUAOGBUBNK-HXUWFJFHSA-N', 1.53, 'Q9Y5Z0', 75, 386, 1, 386, True, '31021626', '10.1021/acs.jmedchem.9b00309'),
    '7D5A': ('BACE1', 'GX6', 'GBDJTQDCHCBNSY-HSZRJFAPSA-N', 2.20, 'P56817', 43, 412, 5, 416, False, '33719429', '10.1021/acs.jmedchem.0c01858'),
    '7D5U': ('BACE2', 'GX6', 'GBDJTQDCHCBNSY-HSZRJFAPSA-N', 2.04, 'Q9Y5Z0', 75, 386, 1, 386, True, '33719429', '10.1021/acs.jmedchem.0c01858'),
    '7F1D': ('BACE1', '0QQ', 'LQVIUEMPEFSVOL-CPRIZNHFSA-N', 2.05, 'P56817', 43, 412, 5, 416, False, '34553947', '10.1021/acs.jmedchem.1c00359'),
    '7F1G': ('BACE2', '0QQ', 'LQVIUEMPEFSVOL-CPRIZNHFSA-N', 1.50, 'Q9Y5Z0', 75, 386, 1, 386, True, '34553947', '10.1021/acs.jmedchem.1c00359'),
    '7B1Q': ('BACE1', 'SLK', 'BQFHTVUWPJXLOW-VQTJNVASSA-N', 1.94, 'P56817', 48, 400, 3, 402, False, '33844524', '10.1021/acs.jmedchem.0c02143'),
    '6PZ4': ('BACE1', 'P6J', 'IPUJINDWAGRAHN-KNXBSLHKSA-N', 1.85, 'P56817', 43, 411, 1, 411, False, '31589043', '10.1021/acs.jmedchem.9b01034'),
    '6EQM': ('BACE1', 'BUH', 'PSBBWFNMHDUTRH-DLBZAZTESA-N', 1.35, 'P56817', 48, 400, 3, 402, False, '30224383', '10.15252/emmm.201809316'),
}
PAIRS = {
    'verubecestat_7D2V_7D5B': ('verubecestat', '66F', '7D2V', '7D5B', 'nonselective_native_redocking_reference'),
    'compound22_6JSN_6JSZ': ('compound22', 'C7O', '6JSN', '6JSZ', 'flap'),
    'compound7_7D5A_7D5U': ('compound7', 'GX6', '7D5A', '7D5U', 'S2prime-water'),
    'compound6_7F1D_7F1G': ('compound6', '0QQ', '7F1D', '7F1G', '10s-loop'),
}
EXPECTED_RUNS = {
    '0475f6964ac847598f0aa9c7f49404d6', '1657e10825df4d76b134c40d81a2138e', '422bd821e44b4ac8bec56e6d712a1b0b',
    '4a82ef65f2ed47c9884e87a7a2af69a0', '62738f2dc59e4ecfa8590d7f9e3637ec', 'aa9637f7f6604e67910206a975a04077',
    'b84d86afb849450c9121704ad0cbb16b', 'f265c816de1344999f3729404b8e5a70', 'f9ed4dc766cc459ca0f7ae0b2071112e',
    '131c47df02784a9589613d644d3a9c58', '3d559c995df745279412ac5ad5b6ff71', 'dca885c0b4c240e7b3fecc45ecebec7b',
    '934810e778dc4951ba83f9301028f45f', '967c45e19afe48b9af2032a2b114dedb', '7a15f8e90822450d94530eb47aec7ec9',
    'aad38d93f9e7473dbdea0ebd2f4b090d', '527026f741614254842321a6c0725be2', '363a36ee33e345a79109c8f6d346395f',
    '833532f5e6b841a6908825efe575cada', 'e958243559e44545a8d10fd66be4f12c', 'd685c15189354d8889ca948020ad28fa',
    'eaf6c25f672346e39860105290038541', '0bc205e0e24e4dfbabeebee40e78d713', '0f97ba4299b8464c8b3aad6985f9e915',
    '4675b01e6ea1485cbbf9e88cdae8640f', '4c1805fabf4d420380fd42c86900c1f3', '6f5b5428341c44c795debc29889f791b',
    '76d83045421943248605a4777c7fcc0f', '80b8cae008bf4c93a3403b3404e88b50', '8ebc3017d27d4d6c855c6aaf15947c2d',
    'ff8dfc777e364809afe3a8e03522c6d0',
}
COMPOUND_RUNS = {'0475f6964ac847598f0aa9c7f49404d6', '1657e10825df4d76b134c40d81a2138e', '422bd821e44b4ac8bec56e6d712a1b0b', '4a82ef65f2ed47c9884e87a7a2af69a0', '62738f2dc59e4ecfa8590d7f9e3637ec', 'aa9637f7f6604e67910206a975a04077', 'b84d86afb849450c9121704ad0cbb16b', 'f265c816de1344999f3729404b8e5a70', 'f9ed4dc766cc459ca0f7ae0b2071112e'}
KEY_SEARCH_RUNS = EXPECTED_RUNS - COMPOUND_RUNS - {'d685c15189354d8889ca948020ad28fa', 'eaf6c25f672346e39860105290038541', '0bc205e0e24e4dfbabeebee40e78d713', '0f97ba4299b8464c8b3aad6985f9e915', '4675b01e6ea1485cbbf9e88cdae8640f', '4c1805fabf4d420380fd42c86900c1f3', '6f5b5428341c44c795debc29889f791b', '76d83045421943248605a4777c7fcc0f', '80b8cae008bf4c93a3403b3404e88b50', '8ebc3017d27d4d6c855c6aaf15947c2d', 'ff8dfc777e364809afe3a8e03522c6d0'}
PARTIAL_RUNS = {'131c47df02784a9589613d644d3a9c58', 'aad38d93f9e7473dbdea0ebd2f4b090d', 'd685c15189354d8889ca948020ad28fa'}
SUMMARY = {'total_runs': 31, 'search_runs': 22, 'search_complete': 19, 'search_partial': 3, 'compound_runs': 9, 'compound_complete': 9}
EXPECTED_DESK_RUNS = {
    'lanabecestat': 'aa9637f7f6604e67910206a975a04077',
    'NB-360': '1657e10825df4d76b134c40d81a2138e',
    'AM-6494': '62738f2dc59e4ecfa8590d7f9e3637ec',
    'PF-06751979': '422bd821e44b4ac8bec56e6d712a1b0b',
    'CNP520': '4a82ef65f2ed47c9884e87a7a2af69a0',
    'BACE2 compound36': 'b84d86afb849450c9121704ad0cbb16b',
    'BACE2-IN-1/3l': 'f9ed4dc766cc459ca0f7ae0b2071112e',
    'JNJ-67569762': 'f265c816de1344999f3729404b8e5a70',
    'verubecestat': '0475f6964ac847598f0aa9c7f49404d6',
}
EXPECTED_FILE_SET_SHA256 = '97b6360556b750c7b4da7e63883bb11708a1a006cdaf0eed0cf53181174b34c9'
EXPECTED_DIRECTORY_SET_SHA256 = 'c554e0d5da39ce442f98e9f7209e7338bebd6afd127ca19578035f50c6c1605b'
EXPECTED_LIGANDS = {
    'verubecestat': ('51352361', '66F', 'YHYKUSGACIYRML-KRWDZBQOSA-N'),
    'compound22': ('not_assigned', 'C7O', 'DZTJZUAOGBUBNK-HXUWFJFHSA-N'),
    'compound7': ('not_assigned', 'GX6', 'GBDJTQDCHCBNSY-HSZRJFAPSA-N'),
    'compound6': ('not_assigned', '0QQ', 'LQVIUEMPEFSVOL-CPRIZNHFSA-N'),
    'NB-360': ('66665322', 'SLK', 'BQFHTVUWPJXLOW-VQTJNVASSA-N'),
    'AM-6494': ('118866105', 'P6J', 'IPUJINDWAGRAHN-KNXBSLHKSA-N'),
    'CNP520': ('88602735', 'BUH', 'PSBBWFNMHDUTRH-DLBZAZTESA-N'),
    'lanabecestat': ('67979346', 'not_assigned', 'WKDNQONLGXOZRG-BOPKNSRXSA-N'),
    'PF-06751979': ('118435360', 'not_assigned', 'ZLZUHACSRMOLLV-RAALSFIWSA-N'),
    'BACE2-IN-1/3l': ('117961403', 'not_assigned', 'KQGVKXJLEHXBDS-CBHGIOBQSA-N'),
    'JNJ-67569762': ('156612914', 'not_assigned', 'NDIQAOIHFVWZJQ-NHCUHLMSSA-N'),
    'BACE2 compound36': ('156612913', 'not_assigned', 'XXQXCRMADCRFEB-WOJBJXKFSA-N'),
    'provisional_neighbor_CID57387166': ('57387166', 'not_assigned', 'OYVJXWZSTBCONR-UHFFFAOYSA-N'),
    'provisional_neighbor_CID67979311': ('67979311', 'not_assigned', 'YTYDNLGBBFZDFG-UHFFFAOYSA-N'),
}
INVENTORY_FIELDS = ['target', 'pdb_id', 'ligand_name', 'ccd_id', 'ligand_inchikey', 'ligand_chain', 'ligand_entity_id', 'receptor_entity_id', 'construct', 'uniprot_accession', 'uniprot_ref_start', 'uniprot_aligned_length', 'uniprot_entity_beg_seq_id', 'mutation_count', 'expression_host', 'xaperone_present', 'resolution_angstrom', 'source_pmid', 'source_doi', 'mechanism', 'raw_mmcif_path', 'raw_mmcif_bytes', 'raw_mmcif_sha256', 'reference_pose_path', 'reference_pose_sha256', 'native_coordinate_sha256', 'altloc_selection', 'occupancy_selection', 'reference_atom_count', 'coordinates_not_regenerated', 'coordinate_frame']
PAIR_FIELDS = ['pair_id', 'ligand_name', 'ccd_id', 'mechanism', 'bace1_pdb_id', 'bace1_ligand_chain', 'bace1_construct', 'bace1_mutation_count', 'bace1_xaperone_present', 'bace1_resolution_angstrom', 'bace1_raw_sha256', 'bace1_reference_pose_sha256', 'bace1_ligand_inchikey', 'bace2_pdb_id', 'bace2_ligand_chain', 'bace2_construct', 'bace2_mutation_count', 'bace2_xaperone_present', 'bace2_resolution_angstrom', 'bace2_raw_sha256', 'bace2_reference_pose_sha256', 'bace2_ligand_inchikey', 'exact_same_ligand_pair', 'identity_comparison_method', 'source_pmid', 'source_doi']
IDENTITY_FIELDS = ['ligand_name', 'role', 'status', 'pubchem_cid', 'ccd_id', 'full_inchikey', 'isomeric_smiles', 'source_desk_run_id', 'source_campaign_id', 'structure_linkage', 'stereo_status', 'protonation_status', 'tautomer_status', 'selection_rationale', 'blocker', 'property_or_activity_inheritance']
MECHANISM_FIELDS = ['pair_id', 'ligand_name', 'ccd_id', 'mechanism', 'bace1_pdb_id', 'bace2_pdb_id', 'control_label', 'primary_pmid', 'primary_doi', 'required_preparation_implications', 'explicit_water_variants', 'selectivity_score']
MECHANISM_CONTRACTS = {
    'nonselective_native_redocking_reference': {
        'control_label': 'exact same-ligand nonselective native-redocking reference; separate BACE1 and BACE2 native-pose controls',
        'required_preparation_implications': 'preferred first exact nonselective native-pose control; catalytic-Asp protonation and water variants; no selectivity-score interpretation',
        'explicit_water_variants': 'deposited-water retention variant plus documented target-only displacement sensitivity',
    },
    'flap': {
        'control_label': 'exact same-ligand flap mechanism controls; separate BACE1 and BACE2 native-pose controls',
        'required_preparation_implications': 'retain and compare deposited flap conformations and missing/altloc flap residues; require native flap-contact recovery on both targets',
        'explicit_water_variants': 'deposited-water retention variant plus documented target-only displacement sensitivity',
    },
    'S2prime-water': {
        'control_label': 'exact same-ligand S2prime-water mechanism controls; separate BACE1 and BACE2 native-pose controls',
        'required_preparation_implications': 'explicit deposited S2prime-water retention and defined displacement variants; record water identities/contacts; require equivalent boxes and native water-network recovery',
        'explicit_water_variants': 'deposited-water retention and defined displacement required',
    },
    '10s-loop': {
        'control_label': 'exact same-ligand 10s-loop mechanism controls; separate BACE1 and BACE2 native-pose controls',
        'required_preparation_implications': 'review 10s-loop completeness, altlocs and B-factors; retain loop conformation; require 10s-loop contact recovery and do not infer dynamics from a rigid score',
        'explicit_water_variants': 'deposited-water retention variant plus documented target-only displacement sensitivity',
    },
}
SOURCE_SCRIPTS = {'analysis/audit_bace_pair_structural_readiness.py', 'analysis/verify_bace_pair_structural_readiness.py', 'analysis/test_bace_pair_structural_readiness.py'}
HEX64 = re.compile(r'^[0-9a-f]{64}$')
EMAIL = re.compile(r'[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}')


def _pairs(pairs):
    out = {}
    for key, value in pairs:
        if key in out:
            raise ValueError(f'duplicate JSON key: {key}')
        out[key] = value
    return out


def _constant(token):
    raise ValueError(f'non-finite JSON constant: {token}')


def load_strict(path: Path) -> Any:
    return json.loads(path.read_text(encoding='utf-8'), object_pairs_hook=_pairs, parse_constant=_constant)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def text_sha(text: str) -> str:
    return hashlib.sha256(text.encode('utf-8')).hexdigest()


def meta(path: Path) -> dict[str, Any]:
    return {'bytes': path.stat().st_size, 'sha256': sha(path)}


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def valid_hash(value: Any) -> bool:
    return isinstance(value, str) and HEX64.fullmatch(value) is not None


def read_csv(path: Path, fields: list[str]) -> list[dict[str, str]]:
    with path.open(encoding='utf-8', newline='') as handle:
        reader = csv.DictReader(handle)
        require(reader.fieldnames == fields, f'CSV schema drift: {path.name}')
        rows = list(reader)
    require(rows and all(None not in row and all(value not in {None, ''} for value in row.values()) for row in rows), f'blank/malformed CSV: {path.name}')
    return rows


def loop_rows(text: str, category: str) -> list[dict[str, str]]:
    lines = text.splitlines()
    prefix = '_' + category + '.'
    for index, line in enumerate(lines):
        if line.strip() != 'loop_':
            continue
        cursor = index + 1
        columns = []
        while cursor < len(lines) and lines[cursor].startswith(prefix):
            columns.append(lines[cursor].strip())
            cursor += 1
        if not columns:
            continue
        rows = []
        while cursor < len(lines) and lines[cursor].strip() and not lines[cursor].startswith(('_', '#', 'loop_')):
            values = shlex.split(lines[cursor], posix=True)
            require(len(values) == len(columns), f'malformed mmCIF {category}')
            rows.append({column.split('.', 1)[1]: value for column, value in zip(columns, values)})
            cursor += 1
        return rows
    return []


def scalar(text: str, key: str) -> str:
    match = re.search(r'^' + re.escape(key) + r'\s+(.+)$', text, re.MULTILINE)
    require(match is not None, f'missing mmCIF scalar: {key}')
    return match.group(1).strip().strip('"\'')


def native_atoms(text: str, pdb: str, ccd: str, entity_id: str, chain: str) -> tuple[list[dict[str, Any]], float, str]:
    rows = [row for row in loop_rows(text, 'atom_site') if row.get('group_PDB') == 'HETATM' and row.get('label_comp_id') == ccd and row.get('label_entity_id') == entity_id and row.get('auth_asym_id') == chain and row.get('pdbx_PDB_model_num', '1') == '1']
    require(rows, f'{pdb}: native ligand atoms missing')
    altlocs = sorted({'' if row.get('label_alt_id') in {'.', '?', ''} else row.get('label_alt_id', '') for row in rows})
    groups = []
    for altloc in altlocs:
        selected = [row for row in rows if ('' if row.get('label_alt_id') in {'.', '?', ''} else row.get('label_alt_id', '')) == altloc]
        occupancies = [float(row['occupancy']) for row in selected]
        groups.append((altloc, selected, sum(occupancies) / len(occupancies), len(selected)))
    require(len({group[3] for group in groups}) == 1, f'{pdb}: incomplete altloc atom sets')
    best = sorted(groups, key=lambda item: (-item[2], item[0]))
    if len(best) > 1:
        require(best[0][2] > best[1][2], f'{pdb}: tied altloc occupancy')
    altloc, selected, mean, _ = best[0]
    atoms = [{'atom': row['auth_atom_id'], 'element': row['type_symbol'], 'xyz': [float(row['Cartn_x']), float(row['Cartn_y']), float(row['Cartn_z'])]} for row in selected]
    require(all(math.isfinite(value) for atom in atoms for value in atom['xyz']), f'{pdb}: non-finite native coordinates')
    require(all(0 < float(row['occupancy']) <= 1 for row in selected), f'{pdb}: invalid native occupancy')
    return atoms, mean, altloc or 'blank'


def coordinate_digest(atoms: list[dict[str, Any]]) -> str:
    canonical = sorted(atoms, key=lambda item: item['atom'])
    return text_sha(json.dumps(canonical, separators=(',', ':')))


def verify_dossier(dossier: Path = DEFAULT_DOSSIER, repo_root: Path = REPO_ROOT, expected_receipt_sha256: str | None = None) -> dict[str, Any]:
    dossier = dossier.resolve()
    receipt_path = dossier / 'receipt.json'
    receipt_sha = sha(receipt_path)
    if expected_receipt_sha256 is not None:
        require(valid_hash(expected_receipt_sha256), 'expected receipt SHA-256 must be 64 lowercase hexadecimal characters')
        require(receipt_sha == expected_receipt_sha256, 'receipt SHA-256 mismatch')
    receipt = load_strict(receipt_path)
    require(receipt.get('schema') == 'reversible-iris-color-change/bace-pair-structural-readiness-receipt/1', 'receipt schema drift')
    require(receipt.get('campaign_id') == CAMPAIGN and receipt.get('blueprint_id') == BLUEPRINT, 'campaign/blueprint drift')
    require(receipt.get('workbench_source_commit') == WORKBENCH_COMMIT, 'workbench commit drift')
    require(receipt.get('structure_count') == 11 and receipt.get('exact_pair_count') == 4 and receipt.get('reference_pose_count') == 11 and receipt.get('ligand_identity_count') == 14, 'receipt structure/pose/pair/ligand counts drift')
    require(receipt.get('desk_run_summary') == SUMMARY, 'Desk run summary drift')
    require(receipt.get('docking_executed') is False and receipt.get('docking_ready') is False and receipt.get('candidate_promotion_allowed') is False, 'docking/candidate flags must remain false')
    expected_claim_flags = {'affinity_claim', 'bace_selectivity_claim', 'pmel_claim', 'pigmentation_claim', 'iris_claim', 'safety_claim', 'oral_activity_claim', 'dose_or_regimen_claim', 'human_use_claim', 'docking_score_claim', 'owner_approved_rmsd_threshold'}
    require(set(receipt.get('claim_flags', {})) == expected_claim_flags and all(value is False for value in receipt['claim_flags'].values()), 'claim flags must all be false')
    unified = receipt.get('unified_wave_accounting')
    require(unified == {'additive_structural_readiness_receipt': True, 'included_in_unified_numerical_wave_count': False, 'existing_unified_counts_expected': {'runs': 14, 'outputs': 85, 'tracked_input_pins': 21}, 'unified_wave_receipt_counts_modified': False}, 'unified 14/85/21 accounting drift')

    actual_files = {p.relative_to(dossier).as_posix() for p in dossier.rglob('*') if p.is_file() and p.name != 'receipt.json'}
    actual_dirs = {p.relative_to(dossier).as_posix() for p in dossier.rglob('*') if p.is_dir()}
    file_set_digest = text_sha('\n'.join(sorted(actual_files)))
    directory_set_digest = text_sha('\n'.join(sorted(actual_dirs)))
    require(len(actual_files) == 202 and file_set_digest == EXPECTED_FILE_SET_SHA256, 'verifier-owned exact file-set digest drift')
    require(len(actual_dirs) == 37 and directory_set_digest == EXPECTED_DIRECTORY_SET_SHA256, 'verifier-owned exact directory-set digest drift')
    require(receipt.get('expected_file_inventory') == sorted(actual_files), 'expected file/path inventory drift')
    require(receipt.get('expected_directories') == sorted(actual_dirs), 'unexpected or missing directories')
    outputs = receipt.get('outputs')
    require(isinstance(outputs, dict) and set(outputs) == actual_files, 'receipt outputs do not match exact dossier files')
    for relative, expected in outputs.items():
        require(relative and not relative.startswith('/') and '..' not in Path(relative).parts, f'invalid output path: {relative}')
        path = (dossier / relative).resolve()
        require(path.is_relative_to(dossier) and path.is_file(), f'output path escapes or missing: {relative}')
        require(expected == meta(path), f'output bytes/SHA256 drift: {relative}')
    for path in dossier.rglob('*.json'):
        load_strict(path)
    sources = receipt.get('analysis_sources')
    require(isinstance(sources, dict) and set(sources) == SOURCE_SCRIPTS, 'analysis source set drift')
    for relative, expected_hash in sources.items():
        path = (repo_root / relative).resolve()
        require(path.is_file() and valid_hash(expected_hash) and sha(path) == expected_hash, f'analysis source hash drift: {relative}')

    inventory = read_csv(dossier / 'structure_inventory.csv', INVENTORY_FIELDS)
    require(len(inventory) == 11 and {row['pdb_id'] for row in inventory} == set(STRUCTURES), 'structure inventory count/PDB set drift')
    by_pdb = {row['pdb_id']: row for row in inventory}
    for row in inventory:
        pdb = row['pdb_id']
        target, ccd, key, resolution, uniprot, ref_start, aligned_length, entity_beg, sequence_length, xaperone, pmid, doi = STRUCTURES[pdb]
        require((row['target'], row['ccd_id'], row['ligand_inchikey']) == (target, ccd, key), f'{pdb}: target/CCD/identity drift')
        require(row['ligand_chain'] == 'A' and row['receptor_entity_id'] == '1', f'{pdb}: chain/receptor entity drift')
        require(row['uniprot_accession'] == uniprot and row['uniprot_ref_start'] == str(ref_start) and row['uniprot_aligned_length'] == str(aligned_length) and row['uniprot_entity_beg_seq_id'] == str(entity_beg), f'{pdb}: UniProt mapping drift')
        require(row['mutation_count'] == '0' and row['expression_host'].startswith('Escherichia coli'), f'{pdb}: mutation/expression drift')
        require(row['xaperone_present'] == str(xaperone) and row['resolution_angstrom'] == f'{resolution:.2f}', f'{pdb}: Xaperone/resolution drift')
        require(row['source_pmid'] == pmid and row['source_doi'].lower() == doi.lower(), f'{pdb}: source citation drift')
        require(row['coordinates_not_regenerated'] == 'true' and 'deposited PDB receptor coordinate frame' in row['coordinate_frame'], f'{pdb}: coordinate-generation/frame drift')
        expected_raw_path = f'raw/structures/{pdb}.cif'
        require(row['raw_mmcif_path'] == expected_raw_path, f'{pdb}: canonical raw coordinate path drift')
        raw_path = (dossier / row['raw_mmcif_path']).resolve()
        require(raw_path.is_relative_to(dossier) and raw_path.is_file(), f'{pdb}: raw coordinate path invalid')
        require(raw_path.stat().st_size == int(row['raw_mmcif_bytes']) and sha(raw_path) == row['raw_mmcif_sha256'], f'{pdb}: raw coordinate hash/bytes drift')
        reference_path = (dossier / row['reference_pose_path']).resolve()
        require(reference_path.is_relative_to(dossier) and reference_path.suffix == '.sdf' and reference_path.is_file(), f'{pdb}: reference pose path invalid')
        require(sha(reference_path) == row['reference_pose_sha256'], f'{pdb}: reference pose hash drift')

        metadata_dir = dossier / 'raw' / 'metadata' / pdb
        entry = load_strict(metadata_dir / 'entry.json')
        require(entry['rcsb_entry_info']['resolution_combined'] == [resolution], f'{pdb}: raw entry resolution mismatch')
        citation = entry['rcsb_primary_citation']
        require(str(citation['pdbx_database_id_PubMed']) == pmid and citation['pdbx_database_id_DOI'].lower() == doi.lower(), f'{pdb}: raw primary citation mismatch')
        polymer = load_strict(metadata_dir / 'polymer-1.json')
        require(polymer['rcsb_polymer_entity']['pdbx_description'] == f'Beta-secretase {target[-1]}', f'{pdb}: raw target mismatch')
        require(polymer['entity_poly']['rcsb_sample_sequence_length'] == sequence_length and polymer['entity_poly']['rcsb_mutation_count'] == 0, f'{pdb}: raw construct/mutation mismatch')
        require(polymer['rcsb_entity_source_organism'][0]['scientific_name'] == 'Homo sapiens', f'{pdb}: raw species mismatch')
        require(polymer['rcsb_entity_host_organism'][0]['ncbi_scientific_name'].startswith('Escherichia coli'), f'{pdb}: raw expression host mismatch')
        alignments = polymer['rcsb_polymer_entity_align']
        require(len(alignments) == 1 and alignments[0]['reference_database_accession'] == uniprot, f'{pdb}: raw UniProt accession mismatch')
        regions = alignments[0]['aligned_regions']
        require(len(regions) == 1 and (regions[0]['ref_beg_seq_id'], regions[0]['length'], regions[0]['entity_beg_seq_id']) == (ref_start, aligned_length, entity_beg), f'{pdb}: raw UniProt region mismatch')
        if xaperone:
            require(load_strict(metadata_dir / 'polymer-2.json')['rcsb_polymer_entity']['pdbx_description'].lower() == 'xaperone', f'{pdb}: raw Xaperone mismatch')
        nonpolymer = load_strict(metadata_dir / f'nonpolymer-{row["ligand_entity_id"]}.json')
        require(nonpolymer['pdbx_entity_nonpoly']['comp_id'] == ccd, f'{pdb}: raw nonpolymer CCD mismatch')
        require(nonpolymer['rcsb_nonpolymer_entity_container_identifiers']['auth_asym_ids'] == ['A'], f'{pdb}: raw ligand chain mismatch')
        chemcomp = load_strict(metadata_dir / f'chemcomp-{ccd}.json')
        require(chemcomp['rcsb_chem_comp_descriptor']['InChIKey'] == key, f'{pdb}: raw CCD stereo/InChIKey mismatch')
        template_path = dossier / 'raw' / 'ccd-templates' / f'{ccd}_ideal.sdf'
        template = Chem.MolFromMolFile(str(template_path), removeHs=False, sanitize=True)
        require(template is not None and Chem.MolToInchiKey(Chem.RemoveHs(template)) == key, f'{pdb}: CCD template stereo mismatch')

        raw_text = raw_path.read_text(encoding='utf-8')
        require(abs(float(scalar(raw_text, '_refine.ls_d_res_high')) - resolution) < 1e-8, f'{pdb}: raw mmCIF resolution mismatch')
        atoms, mean_occupancy, altloc = native_atoms(raw_text, pdb, ccd, row['ligand_entity_id'], 'A')
        pose_metadata = load_strict(dossier / 'reference-poses' / f'{pdb}_{ccd}.json')
        require(pose_metadata['chain'] == 'A' and pose_metadata['entity_id'] == row['ligand_entity_id'], f'{pdb}: reference chain/entity mismatch')
        require(pose_metadata['altloc'] == altloc and pose_metadata['mean_occupancy'] == mean_occupancy, f'{pdb}: reference altloc/occupancy mismatch')
        require(pose_metadata['atom_count'] == len(atoms) == int(row['reference_atom_count']), f'{pdb}: reference atom-count mismatch')
        require(pose_metadata['coordinates_not_regenerated'] is True and pose_metadata['coordinate_frame_preserved'] is True and pose_metadata['isomeric_inchikey_roundtrip'] is True, f'{pdb}: reference coordinate/stereo flags drift')
        require(pose_metadata['raw_mmcif_path'] == expected_raw_path, f'{pdb}: pose metadata canonical raw path drift')
        require(pose_metadata['raw_mmcif_sha256'] == sha(raw_path) and pose_metadata['ccd_template_sha256'] == sha(template_path), f'{pdb}: reference raw/template hash mismatch')
        require(pose_metadata['reference_pose_sha256'] == sha(reference_path), f'{pdb}: reference output hash mismatch')
        native_digest = coordinate_digest(atoms)
        require(native_digest == row['native_coordinate_sha256'] == pose_metadata['native_coordinate_sha256'], f'{pdb}: native coordinate digest mismatch')
        pose = Chem.MolFromMolFile(str(reference_path), removeHs=False, sanitize=True)
        require(pose is not None and pose.GetNumAtoms() == len(atoms), f'{pdb}: missing reference atoms')
        require(Chem.MolToInchiKey(pose) == key == pose_metadata['output_isomeric_inchikey'], f'{pdb}: reference isomeric InChIKey mismatch')
        conformer = pose.GetConformer()
        require(conformer.Is3D(), f'{pdb}: reference pose is not 3D')
        output_atoms = []
        for index, atom in enumerate(atoms):
            point = conformer.GetAtomPosition(index)
            require(all(abs(value - expected) < 1e-4 for value, expected in zip([point.x, point.y, point.z], atom['xyz'])), f'{pdb}: coordinate frame loss/drift at {atom["atom"]}')
            output_atoms.append(atom)
        require(coordinate_digest(output_atoms) == native_digest, f'{pdb}: output coordinate frame digest mismatch')

    pair_rows = read_csv(dossier / 'structure_pairs.csv', PAIR_FIELDS)
    require(len(pair_rows) == 4 and {row['pair_id'] for row in pair_rows} == set(PAIRS), 'exact pair count/set drift')
    for pair in pair_rows:
        ligand, ccd, b1, b2, mechanism = PAIRS[pair['pair_id']]
        left, right = by_pdb[b1], by_pdb[b2]
        require((pair['ligand_name'], pair['ccd_id'], pair['mechanism']) == (ligand, ccd, mechanism), f'{pair["pair_id"]}: pair labels drift')
        require(pair['bace1_pdb_id'] == b1 and pair['bace2_pdb_id'] == b2, f'{pair["pair_id"]}: pair PDB assignment drift')
        require(pair['exact_same_ligand_pair'] == 'true', f'{pair["pair_id"]}: exact pair label missing')
        left_pose = Chem.MolFromMolFile(str(dossier / left['reference_pose_path']), removeHs=False)
        right_pose = Chem.MolFromMolFile(str(dossier / right['reference_pose_path']), removeHs=False)
        left_key, right_key = Chem.MolToInchiKey(left_pose), Chem.MolToInchiKey(right_pose)
        require(left_key == right_key == STRUCTURES[b1][2] == pair['bace1_ligand_inchikey'] == pair['bace2_ligand_inchikey'], f'{pair["pair_id"]}: independently compared ligand identities differ')
        pair_field_map = {'ligand_chain': 'ligand_chain', 'construct': 'construct', 'mutation_count': 'mutation_count', 'xaperone_present': 'xaperone_present', 'resolution_angstrom': 'resolution_angstrom', 'raw_mmcif_sha256': 'raw_sha256', 'reference_pose_sha256': 'reference_pose_sha256', 'ligand_inchikey': 'ligand_inchikey'}
        for side, row in [('bace1', left), ('bace2', right)]:
            for inventory_field, pair_field in pair_field_map.items():
                require(pair[f'{side}_{pair_field}'] == row[inventory_field], f'{pair["pair_id"]}: {side} {inventory_field} metadata drift')
            require(pair['source_pmid'] == row['source_pmid'] and pair['source_doi'].lower() == row['source_doi'].lower(), f'{pair["pair_id"]}: {side} source metadata drift')

    ligands = read_csv(dossier / 'ligand_identities.csv', IDENTITY_FIELDS)
    require(len(ligands) == 14 and {row['ligand_name'] for row in ligands} == set(EXPECTED_LIGANDS), 'ligand panel count/set drift')
    for row in ligands:
        name = row['ligand_name']
        cid, ccd, key = EXPECTED_LIGANDS[name]
        require((row['pubchem_cid'], row['ccd_id'], row['full_inchikey']) == (cid, ccd, key), f'{name}: ligand identity drift')
        parsed = Chem.MolFromSmiles(row['isomeric_smiles'])
        require(parsed is not None and Chem.MolToInchiKey(parsed) == key, f'{name}: isomeric SMILES/InChIKey mismatch')
        require('not_docking_ready' in row['status'] and row['blocker'] and row['property_or_activity_inheritance'] == 'none', f'{name}: readiness/blocker/inheritance drift')
        if name in EXPECTED_DESK_RUNS:
            expected_run = EXPECTED_DESK_RUNS[name]
            require(row['source_desk_run_id'] == expected_run and row['source_campaign_id'] == CAMPAIGN, f'{name}: exact Desk run binding drift')
            artifact = load_strict(dossier / 'desk-artifacts' / expected_run / 'result.json')
            require(any(str(molecule.get('cid')) == cid and molecule.get('record', {}).get('InChIKey') == key for molecule in artifact.get('molecules', [])), f'{name}: compound artifact CID/full InChIKey mismatch')
        elif name.startswith('provisional_neighbor_'):
            require(row['source_desk_run_id'] == NEIGHBOR_RUN and row['source_campaign_id'] == NEIGHBOR_CAMPAIGN and 'unspecified_stereo_flags=3' in row['stereo_status'], f'{name}: provisional neighbor provenance/stereo drift')
        else:
            require(row['source_desk_run_id'] == 'not_applicable_ccd_identity' and row['source_campaign_id'] == 'not_applicable', f'{name}: CCD-only source linkage drift')
        if name in {'lanabecestat', 'PF-06751979', 'BACE2-IN-1/3l'}:
            require(row['structure_linkage'].startswith('none'), f'{name}: unexpected native-pose reference')

    mechanisms = read_csv(dossier / 'selectivity_mechanism_matrix.csv', MECHANISM_FIELDS)
    require(len(mechanisms) == 4 and {row['pair_id'] for row in mechanisms} == set(PAIRS), 'mechanism matrix drift')
    pair_by_id = {row['pair_id']: row for row in pair_rows}
    for row in mechanisms:
        pair = pair_by_id[row['pair_id']]
        require(row['mechanism'] == pair['mechanism'] and row['primary_pmid'] == pair['source_pmid'] and row['primary_doi'].lower() == pair['source_doi'].lower(), 'mechanism source/water/score boundary drift')
        contract = MECHANISM_CONTRACTS[row['mechanism']]
        for field in ['control_label', 'required_preparation_implications', 'explicit_water_variants']:
            require(row[field] == contract[field], f'mechanism semantic control contract drift: {row["pair_id"]}/{field}')
        require(row['selectivity_score'] == 'none_not_computed', 'mechanism source/water/score boundary drift')

    receptor = load_strict(dossier / 'receptor_preparation_plan.json')
    ligand_plan = load_strict(dossier / 'ligand_preparation_plan.json')
    redocking = load_strict(dossier / 'redocking_validation_plan.json')
    for plan, schema in [(receptor, 'reversible-iris-color-change/bace-receptor-preparation-plan/1'), (ligand_plan, 'reversible-iris-color-change/bace-ligand-preparation-plan/1'), (redocking, 'reversible-iris-color-change/bace-redocking-validation-plan/1')]:
        require(plan.get('schema') == schema, 'preparation plan schema drift')
        require(plan.get('docking_executed') is False and plan.get('docking_ready') is False and plan.get('candidate_promotion_allowed') is False, 'plan docking/candidate flags drift')
    require(len(receptor['entries']) == 11 and receptor['pdbqt_receptor_tool'] == {'name': 'Meeko', 'version': '0.8.0', 'status': 'proposed_not_installed_or_executed'}, 'receptor plan entries/PDBQT tool drift')
    require(receptor['box_contract']['edge_angstrom'] == 26.0 and 'identical dimensions' in receptor['box_contract']['equivalence'], 'equivalent-box contract drift')
    require(len(ligand_plan['entries']) == 14 and ligand_plan['pdbqt_ligand_tool']['version'] == '0.8.0', 'ligand plan entries/tool drift')
    require(redocking['seeds'] == [20261215, 20261216, 20261217, 20261218] and redocking['all_mode_retention'] is True, 'seed/all-mode contract drift')
    require(redocking['rmsd']['maximum_angstrom'] == 2.0 and redocking['rmsd']['required_on'] == ['BACE1', 'BACE2'] and redocking['synthetic_criterion_owner_approved'] is False, 'paired RMSD criterion drift')
    require('either-side failure stops the wave' in redocking['acceptance'] and 'stop' in redocking['failure_action'], 'fail-closed stop rule drift')
    require(redocking['future_property_matched_decoys']['generated_now'] is False, 'decoys must not be generated in this wave')
    redocking_by_pair = {row['pair_id']: row for row in redocking['pair_controls']}
    receptor_by_pdb = {row['pdb_id']: row for row in receptor['entries']}
    require(set(redocking_by_pair) == set(PAIRS), 'redocking pair-control set drift')
    for row in mechanisms:
        planned = redocking_by_pair[row['pair_id']]
        for field in ['mechanism', 'control_label', 'required_preparation_implications', 'explicit_water_variants']:
            require(planned[field] == row[field], f'matrix/redocking-plan cross-check drift: {row["pair_id"]}/{field}')
        for pdb in [row['bace1_pdb_id'], row['bace2_pdb_id']]:
            receptor_entry = receptor_by_pdb[pdb]
            require(receptor_entry['mechanism'] == row['mechanism'] and receptor_entry['control_label'] == row['control_label'], f'matrix/receptor-plan control cross-check drift: {pdb}')
    for pdb in set(STRUCTURES) - set(receptor_by_pdb):
        raise ValueError(f'receptor plan missing structure: {pdb}')

    index = load_strict(dossier / 'desk-run-index.json')
    require(index.get('summary') == SUMMARY and index.get('campaign_id') == CAMPAIGN and index.get('blueprint_id') == BLUEPRINT and index.get('workbench_source_commit') == WORKBENCH_COMMIT, 'Desk index metadata/count drift')
    runs = index.get('runs')
    require(isinstance(runs, list) and len(runs) == 31 and {row['run_id'] for row in runs} == EXPECTED_RUNS, 'Desk run ID set drift')
    by_run = {row['run_id']: row for row in runs}
    require(len(by_run) == 31, 'duplicate Desk run ID')
    for run in runs:
        require(run['campaign_id'] == CAMPAIGN and run['blueprint_id'] == BLUEPRINT and run['exact_query_or_name'], 'Desk run linkage/query drift')
        source_names = set(run['source_artifacts'])
        require(source_names >= {'run.json', 'parameters.json', 'result.json', 'manifest.json'} and source_names <= {'run.json', 'parameters.json', 'result.json', 'manifest.json', 'pubchem-reference.json'} and ('pubchem-reference.json' not in source_names or run['run_id'] in COMPOUND_RUNS), f'Desk source artifact set drift: {run["run_id"]}')
        for artifact in run['source_artifacts'].values():
            require(type(artifact.get('bytes')) is int and artifact['bytes'] >= 0 and valid_hash(artifact.get('sha256')), f'Desk source hash/bytes invalid: {run["run_id"]}')
        if run['status'] == 'partial':
            require(run['run_id'] in PARTIAL_RUNS and run['error'], 'partial Desk failure not preserved')
        elif run['run_id'] in COMPOUND_RUNS:
            require(run['status'] == 'complete', 'compound run incomplete')
        else:
            require(run['status'] == 'complete', 'unexpected partial/failed search')
    artifact_index = load_strict(dossier / 'desk-artifacts' / 'index.json')
    require(set(artifact_index['selected_compound_runs']) == COMPOUND_RUNS and set(artifact_index['selected_key_search_runs']) == KEY_SEARCH_RUNS, 'selected Desk artifact run set drift')
    artifacts = artifact_index['artifacts']
    require(len(artifacts) == artifact_index['artifact_count'] == 89, 'bounded Desk artifact count drift')
    for artifact in artifacts:
        relative = artifact['path']
        path = (dossier / relative).resolve()
        require(path.is_relative_to(dossier) and path.is_file(), 'Desk stored artifact missing/path escape')
        require(artifact['stored_bytes'] == path.stat().st_size and artifact['stored_sha256'] == sha(path), f'Desk stored bytes/SHA256 mismatch: {relative}')
        source = by_run[artifact['run_id']]['source_artifacts'][artifact['source_name']]
        require(artifact['source_bytes'] == source['bytes'] and artifact['source_sha256'] == source['sha256'], f'Desk original source hash/bytes mismatch: {relative}')
        require(artifact['sanitized_for_commit'] == (artifact['source_sha256'] != artifact['stored_sha256']), f'Desk sanitization flag drift: {relative}')
    for path in [dossier / 'desk-run-index.json', dossier / 'source-audit.md', *dossier.glob('desk-artifacts/**/*.json'), *dossier.glob('desk-artifacts/*.md')]:
        text = path.read_text(encoding='utf-8')
        require('/workspace/' not in text and '/home/' not in text and not EMAIL.search(text), f'host path/email leaked in Desk provenance: {path.name}')

    report = (dossier / 'BACE_PAIR_READINESS.md').read_text(encoding='utf-8')
    for phrase in ['paired verubecestat native redocking first', '<=2.0 A plus required contact recovery on both targets', 'docking_executed=false', 'docking_ready=false', 'candidate_promotion_allowed=false', 'No docking score, affinity, BACE selectivity, PMEL, pigmentation, iris efficacy, safety, oral activity, dose, regimen, or human-use claim']:
        require(phrase in report, f'report readiness/claim boundary missing: {phrase}')
    require(receipt.get('structure_identity_pins') == {row['pdb_id']: {'target': row['target'], 'ccd_id': row['ccd_id'], 'ligand_inchikey': row['ligand_inchikey'], 'ligand_chain': row['ligand_chain'], 'uniprot_accession': row['uniprot_accession'], 'mutation_count': row['mutation_count'], 'resolution_angstrom': row['resolution_angstrom'], 'raw_mmcif_path': row['raw_mmcif_path'], 'raw_mmcif_sha256': row['raw_mmcif_sha256'], 'reference_pose_sha256': row['reference_pose_sha256'], 'native_coordinate_sha256': row['native_coordinate_sha256']} for row in inventory}, 'receipt structure identity pins drift')
    require(receipt.get('ligand_identity_pins') == {row['ligand_name']: {'pubchem_cid': row['pubchem_cid'], 'ccd_id': row['ccd_id'], 'full_inchikey': row['full_inchikey'], 'status': row['status'], 'source_desk_run_id': row['source_desk_run_id']} for row in ligands}, 'receipt ligand identity pins drift')
    return {'ok': True, 'receipt_sha256': receipt_sha, 'structures_verified': 11, 'exact_pairs_verified': 4, 'reference_poses_verified': 11, 'ligand_identities_verified': 14, 'desk_runs_verified': 31, 'desk_artifacts_verified': 89, 'files_verified': len(outputs) + 1, 'docking_executed': False, 'docking_ready': False, 'candidate_promotion_allowed': False, 'unified_wave_counts': {'runs': 14, 'outputs': 85, 'tracked_input_pins': 21}}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dossier', type=Path, default=DEFAULT_DOSSIER)
    parser.add_argument('--receipt-sha256')
    parser.add_argument('--json', action='store_true')
    args = parser.parse_args()
    result = verify_dossier(args.dossier, expected_receipt_sha256=args.receipt_sha256)
    print(json.dumps(result, indent=2) if args.json else json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
