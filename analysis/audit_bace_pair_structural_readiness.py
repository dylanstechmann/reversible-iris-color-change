#!/usr/bin/env python3
"""Build the additive zero-docking BACE pair structural-readiness dossier.

Network is used only to cache public RCSB coordinates/metadata/CCD templates.
Existing cached bytes are reused verbatim. Native ligand coordinates are never
regenerated: CCD templates supply bond orders/stereo and deposited mmCIF atoms
supply the coordinates in the receptor frame.
"""
from __future__ import annotations

import argparse
import csv
import datetime
import hashlib
import json
import math
import os
import platform
import re
import shlex
import sys
import urllib.request
from pathlib import Path
from typing import Any

from rdkit import Chem, RDLogger, rdBase
from rdkit.Geometry import Point3D

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_OUT = REPO_ROOT / 'analysis' / 'bace-pair-readiness-run-2026-12-15'
DEFAULT_WORKBENCH = Path('/workspace/regen-workbench/data/research-desk')
CAMPAIGN = '347ec4c4709c4541adba587da4e78375'  # SECRETS-GUARD-IGNORE: public campaign ID
BLUEPRINT = 'e76067b152af423186516d038575e59b'  # SECRETS-GUARD-IGNORE: public blueprint ID
NEIGHBOR_CAMPAIGN = 'ae046a7f2eb9422ab26d490e85180624'  # SECRETS-GUARD-IGNORE: public campaign ID
NEIGHBOR_RUN = '274cf70ee7c34f14b141da1304324215'  # SECRETS-GUARD-IGNORE: public run ID
WORKBENCH_COMMIT = '6b53ce26f09ffa2bb0719815104c24ed3e2c95d1'
RUN_DIR_NAME = 'bace2-bace1-structural-selectivity-2026-12-15'  # SECRETS-GUARD-IGNORE: public campaign directory label
RDLogger.DisableLog('rdApp.warning')

STRUCTURES = [
    dict(pdb='7D2V', target='BACE1', ccd='66F', ligand='verubecestat', mechanism='nonselective_native_redocking_reference', resolution=2.10, uniprot='P56817', ref_start=43, aligned_length=412, entity_beg=5, sequence_length=416, construct='416-aa deposit; four-residue N-terminal expression sequence followed by UniProt P56817 43-454', xaperone=False, pmid='33719429', doi='10.1021/acs.jmedchem.0c01858', inchikey='YHYKUSGACIYRML-KRWDZBQOSA-N'),
    dict(pdb='7D5B', target='BACE2', ccd='66F', ligand='verubecestat', mechanism='nonselective_native_redocking_reference', resolution=1.31, uniprot='Q9Y5Z0', ref_start=75, aligned_length=386, entity_beg=1, sequence_length=386, construct='386-aa catalytic construct aligned to UniProt Q9Y5Z0 75-460', xaperone=True, pmid='33719429', doi='10.1021/acs.jmedchem.0c01858', inchikey='YHYKUSGACIYRML-KRWDZBQOSA-N'),
    dict(pdb='6JSN', target='BACE1', ccd='C7O', ligand='compound22', mechanism='flap', resolution=2.60, uniprot='P56817', ref_start=43, aligned_length=412, entity_beg=5, sequence_length=416, construct='416-aa deposit; four-residue N-terminal expression sequence followed by UniProt P56817 43-454', xaperone=False, pmid='31021626', doi='10.1021/acs.jmedchem.9b00309', inchikey='DZTJZUAOGBUBNK-HXUWFJFHSA-N'),
    dict(pdb='6JSZ', target='BACE2', ccd='C7O', ligand='compound22', mechanism='flap', resolution=1.53, uniprot='Q9Y5Z0', ref_start=75, aligned_length=386, entity_beg=1, sequence_length=386, construct='386-aa catalytic construct aligned to UniProt Q9Y5Z0 75-460', xaperone=True, pmid='31021626', doi='10.1021/acs.jmedchem.9b00309', inchikey='DZTJZUAOGBUBNK-HXUWFJFHSA-N'),
    dict(pdb='7D5A', target='BACE1', ccd='GX6', ligand='compound7', mechanism='S2prime-water', resolution=2.20, uniprot='P56817', ref_start=43, aligned_length=412, entity_beg=5, sequence_length=416, construct='416-aa deposit; four-residue N-terminal expression sequence followed by UniProt P56817 43-454', xaperone=False, pmid='33719429', doi='10.1021/acs.jmedchem.0c01858', inchikey='GBDJTQDCHCBNSY-HSZRJFAPSA-N'),
    dict(pdb='7D5U', target='BACE2', ccd='GX6', ligand='compound7', mechanism='S2prime-water', resolution=2.04, uniprot='Q9Y5Z0', ref_start=75, aligned_length=386, entity_beg=1, sequence_length=386, construct='386-aa catalytic construct aligned to UniProt Q9Y5Z0 75-460', xaperone=True, pmid='33719429', doi='10.1021/acs.jmedchem.0c01858', inchikey='GBDJTQDCHCBNSY-HSZRJFAPSA-N'),
    dict(pdb='7F1D', target='BACE1', ccd='0QQ', ligand='compound6', mechanism='10s-loop', resolution=2.05, uniprot='P56817', ref_start=43, aligned_length=412, entity_beg=5, sequence_length=416, construct='416-aa deposit; four-residue N-terminal expression sequence followed by UniProt P56817 43-454', xaperone=False, pmid='34553947', doi='10.1021/acs.jmedchem.1c00359', inchikey='LQVIUEMPEFSVOL-CPRIZNHFSA-N'),
    dict(pdb='7F1G', target='BACE2', ccd='0QQ', ligand='compound6', mechanism='10s-loop', resolution=1.50, uniprot='Q9Y5Z0', ref_start=75, aligned_length=386, entity_beg=1, sequence_length=386, construct='386-aa catalytic construct aligned to UniProt Q9Y5Z0 75-460', xaperone=True, pmid='34553947', doi='10.1021/acs.jmedchem.1c00359', inchikey='LQVIUEMPEFSVOL-CPRIZNHFSA-N'),
    dict(pdb='7B1Q', target='BACE1', ccd='SLK', ligand='NB-360', mechanism='singleton_BACE1_pigment_active_control', resolution=1.94, uniprot='P56817', ref_start=48, aligned_length=400, entity_beg=3, sequence_length=402, construct='402-aa deposit; UniProt-aligned P56817 48-447 segment', xaperone=False, pmid='33844524', doi='10.1021/acs.jmedchem.0c02143', inchikey='BQFHTVUWPJXLOW-VQTJNVASSA-N'),
    dict(pdb='6PZ4', target='BACE1', ccd='P6J', ligand='AM-6494', mechanism='singleton_BACE1_pigment_sparing_control', resolution=1.85, uniprot='P56817', ref_start=43, aligned_length=411, entity_beg=1, sequence_length=411, construct='411-aa construct aligned to UniProt P56817 43-453', xaperone=False, pmid='31589043', doi='10.1021/acs.jmedchem.9b01034', inchikey='IPUJINDWAGRAHN-KNXBSLHKSA-N'),
    dict(pdb='6EQM', target='BACE1', ccd='BUH', ligand='CNP520', mechanism='singleton_BACE1_pigment_sparing_control', resolution=1.35, uniprot='P56817', ref_start=48, aligned_length=400, entity_beg=3, sequence_length=402, construct='402-aa deposit; UniProt-aligned P56817 48-447 segment', xaperone=False, pmid='30224383', doi='10.15252/emmm.201809316', inchikey='PSBBWFNMHDUTRH-DLBZAZTESA-N'),
]
PAIRS = [
    ('verubecestat', '7D2V', '7D5B', '66F', 'nonselective_native_redocking_reference'),
    ('compound22', '6JSN', '6JSZ', 'C7O', 'flap'),
    ('compound7', '7D5A', '7D5U', 'GX6', 'S2prime-water'),
    ('compound6', '7F1D', '7F1G', '0QQ', '10s-loop'),
]
COMPOUND_RUNS = {
    '0475f6964ac847598f0aa9c7f49404d6': 'verubecestat',
    '1657e10825df4d76b134c40d81a2138e': 'NB-360',
    '422bd821e44b4ac8bec56e6d712a1b0b': 'PF-06751979',
    '4a82ef65f2ed47c9884e87a7a2af69a0': 'CNP520',
    '62738f2dc59e4ecfa8590d7f9e3637ec': 'AM-6494',
    'aa9637f7f6604e67910206a975a04077': 'lanabecestat',
    'b84d86afb849450c9121704ad0cbb16b': 'BACE2 compound36',
    'f265c816de1344999f3729404b8e5a70': 'JNJ-67569762',
    'f9ed4dc766cc459ca0f7ae0b2071112e': 'BACE2-IN-1/3l',
}
KEY_SEARCH_RUNS = {
    '131c47df02784a9589613d644d3a9c58', '3d559c995df745279412ac5ad5b6ff71',
    'dca885c0b4c240e7b3fecc45ecebec7b', '934810e778dc4951ba83f9301028f45f',
    '967c45e19afe48b9af2032a2b114dedb', '7a15f8e90822450d94530eb47aec7ec9',
    'aad38d93f9e7473dbdea0ebd2f4b090d', '527026f741614254842321a6c0725be2',
    '363a36ee33e345a79109c8f6d346395f', '833532f5e6b841a6908825efe575cada',
    'e958243559e44545a8d10fd66be4f12c',
}
PARTIAL_SEARCH_RUNS = {'131c47df02784a9589613d644d3a9c58', 'aad38d93f9e7473dbdea0ebd2f4b090d', 'd685c15189354d8889ca948020ad28fa'}

INVENTORY_FIELDS = ['target', 'pdb_id', 'ligand_name', 'ccd_id', 'ligand_inchikey', 'ligand_chain', 'ligand_entity_id', 'receptor_entity_id', 'construct', 'uniprot_accession', 'uniprot_ref_start', 'uniprot_aligned_length', 'uniprot_entity_beg_seq_id', 'mutation_count', 'expression_host', 'xaperone_present', 'resolution_angstrom', 'source_pmid', 'source_doi', 'mechanism', 'raw_mmcif_path', 'raw_mmcif_bytes', 'raw_mmcif_sha256', 'reference_pose_path', 'reference_pose_sha256', 'native_coordinate_sha256', 'altloc_selection', 'occupancy_selection', 'reference_atom_count', 'coordinates_not_regenerated', 'coordinate_frame']
PAIR_FIELDS = ['pair_id', 'ligand_name', 'ccd_id', 'mechanism', 'bace1_pdb_id', 'bace1_ligand_chain', 'bace1_construct', 'bace1_mutation_count', 'bace1_xaperone_present', 'bace1_resolution_angstrom', 'bace1_raw_sha256', 'bace1_reference_pose_sha256', 'bace1_ligand_inchikey', 'bace2_pdb_id', 'bace2_ligand_chain', 'bace2_construct', 'bace2_mutation_count', 'bace2_xaperone_present', 'bace2_resolution_angstrom', 'bace2_raw_sha256', 'bace2_reference_pose_sha256', 'bace2_ligand_inchikey', 'exact_same_ligand_pair', 'identity_comparison_method', 'source_pmid', 'source_doi']
IDENTITY_FIELDS = ['ligand_name', 'role', 'status', 'pubchem_cid', 'ccd_id', 'full_inchikey', 'isomeric_smiles', 'source_desk_run_id', 'source_campaign_id', 'structure_linkage', 'stereo_status', 'protonation_status', 'tautomer_status', 'selection_rationale', 'blocker', 'property_or_activity_inheritance']
MECHANISM_FIELDS = ['pair_id', 'ligand_name', 'ccd_id', 'mechanism', 'bace1_pdb_id', 'bace2_pdb_id', 'control_label', 'primary_pmid', 'primary_doi', 'required_preparation_implications', 'explicit_water_variants', 'selectivity_score']


def sha_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha(path: Path) -> str:
    return sha_bytes(path.read_bytes())


def meta(path: Path) -> dict[str, Any]:
    return {'bytes': path.stat().st_size, 'sha256': sha(path)}


def write_bytes(path: Path, data: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)


def write_json(path: Path, payload: Any) -> None:
    write_bytes(path, (json.dumps(payload, indent=2, allow_nan=False) + '\n').encode('utf-8'))


def write_csv(path: Path, fields: list[str], rows: list[dict[str, Any]]) -> None:
    require(all(set(row) == set(fields) for row in rows), f'CSV schema mismatch: {path.name}')
    with path.open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def fetch(url: str, path: Path, timeout: int = 90) -> None:
    if path.exists():
        require(path.stat().st_size > 0, f'empty cached source: {path}')
        return
    request = urllib.request.Request(url, headers={'User-Agent': 'bace-pair-readiness/1 (public RCSB cache)'})
    with urllib.request.urlopen(request, timeout=timeout) as response:
        data = response.read()
    require(data, f'empty source: {url}')
    write_bytes(path, data)


def load_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding='utf-8'))


def loop_rows(text: str, category: str) -> list[dict[str, str]]:
    """Parse one mmCIF loop with single-line atom-style records."""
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
            require(len(values) == len(columns), f'malformed mmCIF row in {category}')
            rows.append({column.split('.', 1)[1]: value for column, value in zip(columns, values)})
            cursor += 1
        return rows
    return []


def scalar(text: str, key: str) -> str:
    match = re.search(r'^' + re.escape(key) + r'\s+(.+)$', text, re.MULTILINE)
    if not match:
        raise ValueError(f'missing mmCIF scalar: {key}')
    return match.group(1).strip().strip('"\'')


def native_atoms(text: str, spec: dict[str, Any], nonpolymer: dict[str, Any]) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    ids = nonpolymer['rcsb_nonpolymer_entity_container_identifiers']
    chains = ids.get('auth_asym_ids', [])
    require(len(chains) == 1, f'{spec["pdb"]}: expected exactly one ligand chain, got {chains}')
    chain = chains[0]
    require(chain == 'A', f'{spec["pdb"]}: unexpected ligand chain {chain}')
    rows = [row for row in loop_rows(text, 'atom_site')
            if row.get('group_PDB') == 'HETATM' and row.get('label_comp_id') == spec['ccd']
            and row.get('auth_asym_id') == chain and row.get('pdbx_PDB_model_num', '1') == '1']
    require(rows, f'{spec["pdb"]}: no native {spec["ccd"]} atoms on chain {chain}')
    require({row.get('label_entity_id') for row in rows} == {ids['entity_id']}, f'{spec["pdb"]}: ligand entity mismatch')
    altlocs = sorted({'' if row.get('label_alt_id') in {'.', '?', ''} else row.get('label_alt_id', '') for row in rows})
    groups = []
    for altloc in altlocs:
        selected = [row for row in rows if ('' if row.get('label_alt_id') in {'.', '?', ''} else row.get('label_alt_id', '')) == altloc]
        occupancies = [float(row['occupancy']) for row in selected]
        groups.append((altloc, selected, sum(occupancies) / len(occupancies), len(selected)))
    complete_counts = {count for _, _, _, count in groups}
    require(len(complete_counts) == 1, f'{spec["pdb"]}: incomplete ligand altloc atom sets')
    best = sorted(groups, key=lambda item: (-item[2], item[0]))
    if len(best) > 1:
        require(best[0][2] > best[1][2], f'{spec["pdb"]}: tied ligand altloc occupancies')
    altloc, selected, mean_occupancy, _ = best[0]
    require(all(0 < float(row['occupancy']) <= 1 for row in selected), f'{spec["pdb"]}: zero/invalid ligand occupancy')
    names = [row['auth_atom_id'] for row in selected]
    require(len(names) == len(set(names)), f'{spec["pdb"]}: duplicate native ligand atom names')
    canonical = [{'atom': row['auth_atom_id'], 'element': row['type_symbol'], 'xyz': [float(row['Cartn_x']), float(row['Cartn_y']), float(row['Cartn_z'])]} for row in selected]
    require(all(math.isfinite(value) for atom in canonical for value in atom['xyz']), f'{spec["pdb"]}: non-finite ligand coordinates')
    selection = {
        'chain': chain, 'entity_id': ids['entity_id'], 'altloc': altloc or 'blank',
        'altloc_policy': 'model 1; unique complete atom set; highest mean occupancy; alphabetical tie-break only after unique completeness',
        'mean_occupancy': mean_occupancy, 'atom_count': len(canonical),
        'native_coordinate_sha256': sha_bytes(json.dumps(sorted(canonical, key=lambda item: item['atom']), separators=(',', ':')).encode('utf-8')),
        'atoms': sorted(canonical, key=lambda item: item['atom']),
    }
    return canonical, selection


def extract_reference_pose(out: Path, spec: dict[str, Any], nonpolymer: dict[str, Any]) -> dict[str, Any]:
    pdb = spec['pdb']
    ccd = spec['ccd']
    raw_path = out / 'raw' / 'structures' / f'{pdb}.cif'
    text = raw_path.read_text(encoding='utf-8')
    require(scalar(text, '_refine.ls_d_res_high') == f'{spec["resolution"]:.2f}' or abs(float(scalar(text, '_refine.ls_d_res_high')) - spec['resolution']) < 1e-8, f'{pdb}: raw mmCIF resolution mismatch')
    atoms, selection = native_atoms(text, spec, nonpolymer)
    template_path = out / 'raw' / 'ccd-templates' / f'{ccd}_ideal.sdf'
    template = Chem.MolFromMolBlock(template_path.read_text(encoding='utf-8'), removeHs=False, sanitize=True)
    require(template is not None, f'{pdb}: CCD template parse failed')
    native_has_hydrogens = any(atom['element'] == 'H' for atom in atoms)
    if not native_has_hydrogens:
        template = Chem.RemoveHs(template)
    require(Chem.MolToInchiKey(template) == spec['inchikey'], f'{pdb}: CCD ideal template InChIKey mismatch')
    require(template.GetNumAtoms() == len(atoms), f'{pdb}: native/template atom count mismatch after deposited-hydrogen accounting')
    native_by_name = {atom['atom']: atom['xyz'] for atom in atoms}
    template_names = []
    for index, atom in enumerate(template.GetAtoms()):
        native = atoms[index]
        require(atom.GetSymbol().upper() == native['element'].upper(), f'{pdb}: native/template element-order mismatch at atom {index + 1}')
        name = native['atom']
        atom.SetProp('_Name', name)
        template_names.append(name)
    require(len(template_names) == len(set(template_names)), f'{pdb}: duplicate CCD atom names')
    conformer = template.GetConformer()
    require(conformer.Is3D(), f'{pdb}: template has no 3D conformer')
    for index, name in enumerate(template_names):
        xyz = native_by_name[name]
        conformer.SetAtomPosition(index, Point3D(*xyz))
    conformer.Set3D(True)
    template.SetProp('_Name', f'{pdb}_{ccd}_native_reference')
    template.SetProp('PDB_ID', pdb)
    template.SetProp('CCD_ID', ccd)
    template.SetProp('coordinates_not_regenerated', 'true')
    template.SetProp('coordinate_frame', 'deposited receptor coordinate frame')
    template.SetProp('altloc_selection', selection['altloc'])
    template.SetProp('mean_occupancy', str(selection['mean_occupancy']))
    pose_path = out / 'reference-poses' / f'{pdb}_{ccd}.sdf'
    pose_path.parent.mkdir(parents=True, exist_ok=True)
    Chem.MolToMolFile(template, str(pose_path), kekulize=True)
    roundtrip = Chem.MolFromMolFile(str(pose_path), removeHs=False, sanitize=True)
    require(roundtrip is not None and Chem.MolToInchiKey(roundtrip) == spec['inchikey'], f'{pdb}: reference-pose isomeric InChIKey round-trip mismatch')
    pose_conf = roundtrip.GetConformer()
    require(pose_conf.Is3D() and roundtrip.GetNumAtoms() == len(atoms), f'{pdb}: missing/non-3D reference pose')
    for index, atom in enumerate(roundtrip.GetAtoms()):
        name = atoms[index]['atom']
        expected = native_by_name[name]
        actual = list(pose_conf.GetAtomPosition(index))
        require(all(abs(a - b) < 1e-4 for a, b in zip(actual, expected)), f'{pdb}: coordinate frame drift for {name}')
    selection.update({
        'pdb_id': pdb, 'ccd_id': ccd, 'reference_pose_path': pose_path.relative_to(out).as_posix(),
        'reference_pose_sha256': sha(pose_path), 'reference_pose_bytes': pose_path.stat().st_size,
        'raw_mmcif_path': raw_path.relative_to(out).as_posix(), 'raw_mmcif_sha256': sha(raw_path),
        'ccd_template_path': template_path.relative_to(out).as_posix(), 'ccd_template_sha256': sha(template_path),
        'template_inchikey': Chem.MolToInchiKey(Chem.RemoveHs(Chem.MolFromMolFile(str(template_path), removeHs=False))),
        'atom_mapping': 'CCD ideal atom order mapped to deposited ligand atom order only after exact count, deposited-hydrogen accounting, and element-sequence verification; deposited atom names preserved in metadata',
        'output_isomeric_inchikey': Chem.MolToInchiKey(roundtrip), 'coordinates_not_regenerated': True,
        'coordinate_frame': 'deposited PDB receptor coordinate frame; ligand coordinates copied without transformation',
        'coordinate_frame_preserved': True, 'isomeric_inchikey_roundtrip': True,
    })
    metadata_path = out / 'reference-poses' / f'{pdb}_{ccd}.json'
    write_json(metadata_path, selection)
    return selection


def cache_structure(out: Path, spec: dict[str, Any]) -> tuple[dict[str, Any], dict[str, Any]]:
    pdb = spec['pdb']
    ccd = spec['ccd']
    raw = out / 'raw' / 'structures' / f'{pdb}.cif'
    metadata_dir = out / 'raw' / 'metadata' / pdb
    fetch(f'https://files.rcsb.org/download/{pdb}.cif', raw)
    fetch(f'https://data.rcsb.org/rest/v1/core/entry/{pdb}', metadata_dir / 'entry.json')
    entry = load_json(metadata_dir / 'entry.json')
    ids = entry['rcsb_entry_container_identifiers']
    polymer_ids = ids['polymer_entity_ids']
    for entity_id in polymer_ids:
        fetch(f'https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb}/{entity_id}', metadata_dir / f'polymer-{entity_id}.json')
    target_entity = None
    xaperone = False
    for entity_id in polymer_ids:
        polymer = load_json(metadata_dir / f'polymer-{entity_id}.json')
        description = polymer['rcsb_polymer_entity']['pdbx_description']
        if description.lower() == 'xaperone':
            xaperone = True
            continue
        if description == f'Beta-secretase {spec["target"][-1]}':
            target_entity = polymer
    require(target_entity is not None, f'{pdb}: target polymer entity not found')
    require(xaperone == spec['xaperone'], f'{pdb}: Xaperone status mismatch')
    poly = target_entity['entity_poly']
    require(poly['rcsb_sample_sequence_length'] == spec['sequence_length'], f'{pdb}: construct sequence length mismatch')
    require(poly['rcsb_mutation_count'] == 0, f'{pdb}: unexpected target mutation')
    require(target_entity['rcsb_entity_source_organism'][0]['scientific_name'] == 'Homo sapiens', f'{pdb}: non-human target')
    expression_host = target_entity['rcsb_entity_host_organism'][0]['ncbi_scientific_name']
    require(expression_host.startswith('Escherichia coli'), f'{pdb}: expression host mismatch: {expression_host}')
    alignments = target_entity['rcsb_polymer_entity_align']
    require(len(alignments) == 1, f'{pdb}: ambiguous UniProt mapping')
    alignment = alignments[0]
    require(alignment['reference_database_name'] == 'UniProt' and alignment['reference_database_accession'] == spec['uniprot'], f'{pdb}: UniProt accession mismatch')
    regions = alignment['aligned_regions']
    require(len(regions) == 1, f'{pdb}: ambiguous UniProt region')
    region = regions[0]
    require((region['ref_beg_seq_id'], region['length'], region['entity_beg_seq_id']) == (spec['ref_start'], spec['aligned_length'], spec['entity_beg']), f'{pdb}: UniProt/construct mapping mismatch')
    require(entry['rcsb_entry_info']['resolution_combined'] == [spec['resolution']], f'{pdb}: entry resolution mismatch')
    citation = entry['rcsb_primary_citation']
    require(str(citation['pdbx_database_id_PubMed']) == spec['pmid'] and citation['pdbx_database_id_DOI'].lower() == spec['doi'].lower(), f'{pdb}: primary citation mismatch')
    nonpolymer = None
    for entity_id in ids.get('non_polymer_entity_ids', []):
        path = metadata_dir / f'nonpolymer-{entity_id}.json'
        fetch(f'https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{pdb}/{entity_id}', path)
        candidate = load_json(path)
        if candidate['pdbx_entity_nonpoly']['comp_id'] == ccd:
            require(nonpolymer is None, f'{pdb}: duplicate target ligand entity')
            nonpolymer = candidate
    require(nonpolymer is not None, f'{pdb}: target ligand entity absent')
    fetch(f'https://data.rcsb.org/rest/v1/core/chemcomp/{ccd}', metadata_dir / f'chemcomp-{ccd}.json')
    chemcomp = load_json(metadata_dir / f'chemcomp-{ccd}.json')
    require(chemcomp['rcsb_chem_comp_descriptor']['InChIKey'] == spec['inchikey'], f'{pdb}: raw CCD InChIKey mismatch')
    require(nonpolymer['pdbx_entity_nonpoly']['comp_id'] == ccd, f'{pdb}: raw nonpolymer CCD mismatch')
    template = out / 'raw' / 'ccd-templates' / f'{ccd}_ideal.sdf'
    fetch(f'https://files.rcsb.org/ligands/download/{ccd}_ideal.sdf', template)
    return nonpolymer, chemcomp, expression_host


def missing_residues(text: str, chain: str = 'A') -> list[str]:
    rows = loop_rows(text, 'pdbx_unobs_or_zero_occ_residues')
    result = []
    for row in rows:
        if row.get('auth_asym_id') == chain or row.get('label_asym_id') == chain:
            result.append(f'{row.get("auth_comp_id", row.get("label_comp_id", "unknown"))}:{row.get("auth_seq_id", row.get("label_seq_id", "unknown"))}')
    return sorted(set(result))


def sanitize(value: Any) -> Any:
    if isinstance(value, dict):
        return {key: sanitize(item) for key, item in value.items()}
    if isinstance(value, list):
        return [sanitize(item) for item in value]
    if isinstance(value, str):
        value = re.sub(r'/workspace/regen-workbench/?', '<workbench>/', value)
        value = re.sub(r'/workspace/reversible-iris-color-change/?', '<iris-repo>/', value)
        value = re.sub(r'/home/[^/\s]+/?', '<home>/', value)
        value = re.sub(r'[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}', '<redacted-email>', value)
        value = re.sub(r'[A-Za-z]:\\[^\s\"]+', '<host-path>', value)
        return value
    return value


def desk_provenance(out: Path, workbench: Path) -> dict[str, Any]:
    runs = []
    artifact_records = []
    for run_dir in sorted((workbench / 'runs').iterdir()):
        run_path = run_dir / 'run.json'
        if not run_path.is_file():
            continue
        run = load_json(run_path)
        if run.get('campaign_id') != CAMPAIGN:
            continue
        run_id = run['id']
        parameters = run.get('parameters', {})
        kind = run['kind']
        record = {
            'run_id': run_id, 'campaign_id': CAMPAIGN, 'blueprint_id': BLUEPRINT,
            'kind': kind, 'status': run['status'], 'created_utc': run['created_utc'],
            'exact_query_or_name': parameters.get('query', parameters.get('name', 'not_applicable')),
            'providers': parameters.get('providers', []), 'provider_outcomes': run.get('result', {}).get('providers', []), 'summary': run.get('summary', ''),
            'error': run.get('error') or '; '.join(provider.get('error', '') for provider in run.get('result', {}).get('providers', []) if provider.get('status') == 'error'), 'source_artifacts': {},
        }
        source_names = ['run.json', 'parameters.json', 'result.json', 'manifest.json']
        if run_id in COMPOUND_RUNS and (run_dir / 'pubchem-reference.json').exists():
            source_names.append('pubchem-reference.json')
        for name in source_names:
            path = run_dir / name
            require(path.is_file(), f'missing Desk source artifact: {run_id}/{name}')
            record['source_artifacts'][name] = meta(path)
        manifest = load_json(run_dir / 'manifest.json')
        record['output_artifacts'] = manifest.get('outputs', {})
        runs.append(record)
        if run_id not in COMPOUND_RUNS and run_id not in KEY_SEARCH_RUNS:
            continue
        destination = out / 'desk-artifacts' / run_id
        names = ['run.json', 'parameters.json', 'result.json', 'manifest.json']
        if run_id in COMPOUND_RUNS and (run_dir / 'pubchem-reference.json').exists():
            names.append('pubchem-reference.json')
        for name in names:
            source = run_dir / name
            original = source.read_bytes()
            if name.endswith('.json'):
                stored_payload = sanitize(json.loads(original.decode('utf-8')))
                stored = (json.dumps(stored_payload, indent=2, allow_nan=False) + '\n').encode('utf-8')
            else:
                stored = original
            relative = f'desk-artifacts/{run_id}/{name}'
            write_bytes(out / relative, stored)
            artifact_records.append({
                'run_id': run_id, 'path': relative, 'source_name': name,
                'source_bytes': len(original), 'source_sha256': sha_bytes(original),
                'stored_bytes': len(stored), 'stored_sha256': sha_bytes(stored),
                'sanitized_for_commit': stored != original,
            })
    require(len(runs) == 31, f'expected 31 campaign runs, got {len(runs)}')
    require(sum(r['kind'] == 'search' and r['status'] == 'complete' for r in runs) == 19, 'search complete count drift')
    require(sum(r['kind'] == 'search' and r['status'] == 'partial' for r in runs) == 3, 'search partial count drift')
    require(sum(r['kind'] == 'compound' and r['status'] == 'complete' for r in runs) == 9, 'compound count drift')
    require({r['run_id'] for r in runs if r['kind'] == 'compound'} == set(COMPOUND_RUNS), 'compound run set drift')
    require({r['run_id'] for r in runs if r['status'] == 'partial'} == PARTIAL_SEARCH_RUNS, 'partial search set drift')
    index = {
        'schema': 'reversible-iris-color-change/bace-pair-desk-run-index/1',
        'campaign_id': CAMPAIGN, 'blueprint_id': BLUEPRINT, 'workbench_source_commit': WORKBENCH_COMMIT,
        'summary': {'total_runs': 31, 'search_runs': 22, 'search_complete': 19, 'search_partial': 3, 'compound_runs': 9, 'compound_complete': 9},
        'runs': runs,
    }
    write_json(out / 'desk-run-index.json', sanitize(index))
    artifact_index = {
        'schema': 'reversible-iris-color-change/bace-pair-desk-artifacts/1',
        'campaign_id': CAMPAIGN, 'blueprint_id': BLUEPRINT, 'workbench_source_commit': WORKBENCH_COMMIT,
        'selected_compound_runs': sorted(COMPOUND_RUNS), 'selected_key_search_runs': sorted(KEY_SEARCH_RUNS),
        'artifact_count': len(artifact_records), 'artifacts': artifact_records,
        'note': 'Commit-safe sanitized copies. source hashes describe original ignored-store bytes; stored hashes describe committed sanitized bytes.',
    }
    write_json(out / 'desk-artifacts' / 'index.json', artifact_index)
    write_bytes(out / 'desk-artifacts' / 'README.md', b'# Desk artifacts\n\nBounded sanitized copies for all nine successful compound runs and eleven key structure-discovery/redocking searches. Original and stored bytes/SHA-256 are separately indexed. No credentials, emails, or host paths are included. Bibliographic hits are not reviewed biological evidence.\n')
    return artifact_index


def ligand_rows(out: Path, workbench: Path) -> list[dict[str, Any]]:
    identity = load_json(workbench / RUN_DIR_NAME / 'compound-identity-ledger.json')
    by_name = {row['input_name']: row for row in identity['compounds']}
    rows = []
    def add(name, role, status, cid, ccd, key, smiles, run_id, campaign, linkage, stereo, rationale, blocker):
        rows.append({
            'ligand_name': name, 'role': role, 'status': status, 'pubchem_cid': cid, 'ccd_id': ccd,
            'full_inchikey': key, 'isomeric_smiles': smiles, 'source_desk_run_id': run_id,
            'source_campaign_id': campaign, 'structure_linkage': linkage,
            'stereo_status': stereo, 'protonation_status': 'deposited/CCD form for native references; assay-pH form unresolved for identity-only entries',
            'tautomer_status': 'CCD/reference form pinned where present; no tautomer enumeration or equivalence claim',
            'selection_rationale': rationale, 'blocker': blocker,
            'property_or_activity_inheritance': 'none',
        })
    seen_reference_ligands = set()
    for spec in STRUCTURES:
        if spec['ligand'] in seen_reference_ligands:
            continue
        seen_reference_ligands.add(spec['ligand'])
        chem = load_json(out / 'raw' / 'metadata' / spec['pdb'] / f'chemcomp-{spec["ccd"]}.json')
        smiles = chem['rcsb_chem_comp_descriptor']['SMILES_stereo']
        if spec['ligand'] == 'verubecestat':
            source = by_name['verubecestat']
            cid, run_id = str(source['cid']), source['run_id']
        elif spec['ligand'] in by_name:
            source = by_name[spec['ligand']]
            cid, run_id = str(source['cid']), source['run_id']
        else:
            cid, run_id = 'not_assigned', 'not_applicable_ccd_identity'
        paired = spec['mechanism'] in {'flap', 'S2prime-water', '10s-loop', 'nonselective_native_redocking_reference'}
        add(spec['ligand'], 'exact_pair_native_reference' if paired else 'singleton_BACE1_native_reference',
            'paired_native_reference__not_docking_ready' if paired else 'singleton_native_reference__not_docking_ready',
            cid, spec['ccd'], spec['inchikey'], smiles, run_id, CAMPAIGN if run_id != 'not_applicable_ccd_identity' else 'not_applicable',
            next((f'{b1};{b2}' for name, b1, b2, _, _ in PAIRS if name == spec['ligand']), spec['pdb']), 'exact CCD isomeric stereo; zero unspecified-stereo flags',
            'native-pose redocking and mechanism control; singleton controls have no exact BACE2 pair',
            'receptor preparation, protonation variants, PDBQT conversion, and paired native redocking not executed')
    for name, input_name, linkage, role, blocker in [
        ('lanabecestat', 'lanabecestat', 'none; no protein-bound native reference', 'pigment_active_identity_only', 'no native-pose reference and two additional unspecified-stereo flags'),
        ('PF-06751979', 'PF-06751979', 'none; CCDC 1829109 is small-molecule only', 'pigment_sparing_identity_only', 'no protein-bound native-pose reference; protonation/tautomer preparation unresolved'),
        ('BACE2-IN-1/3l', 'BACE2-IN-1', 'none; published BACE2 binding mode is computational', 'BACE2_selective_biochemical_control_only', 'no experimental BACE2-3l native pose'),
        ('JNJ-67569762', 'JNJ-67569762', '7N66 BACE1 compound12; not extracted in this wave', 'BACE1_selective_close_analog_control', '7N66/7N4N are different ligands; not an exact pair'),
        ('BACE2 compound36', 'N-{3-[(2S,5R)-6-amino-2-(fluoromethyl)-5-(methanesulfonyl)-5-methyl-2,3,4,5-tetrahydropyridin-2-yl]-4-fluorophenyl}-6-methoxypyrimidine-4-carboxamide', '7N4N BACE2 compound36; not extracted in this wave', 'BACE2_close_analog_control', '7N66/7N4N are different ligands; not an exact pair'),
    ]:
        source = by_name[input_name]
        add(name, role, 'identity_or_close_analog__not_docking_ready', str(source['cid']), 'not_assigned', source['inchikey'], source['isomeric_smiles'], source['run_id'], CAMPAIGN, linkage,
            f'exact Desk stereo preserved; unspecified_stereo_flags={source["unspecified_stereo_flags"]}',
            'bounded control-panel identity from the completed campaign', blocker)
    for cid, key, smiles in [
        ('57387166', 'OYVJXWZSTBCONR-UHFFFAOYSA-N', 'CCC#CC1=CC(=CN=C1)C2=CC3=C(CC4(C35N=C(C(=N5)N)C)CCC(CC4)OC)C=C2'),
        ('67979311', 'YTYDNLGBBFZDFG-UHFFFAOYSA-N', 'CCOC1CCC2(CC1)CC3=C(C24N=C(C(=N4)N)C)C=C(C=C3)C5=CN=CC(=C5)C#CC'),
    ]:
        add(f'provisional_neighbor_CID{cid}', 'provisional_structural_neighbor_only', 'provisional_neighbor__not_docking_ready', cid, 'not_assigned', key, smiles, NEIGHBOR_RUN, NEIGHBOR_CAMPAIGN, 'none',
            'undefined stereo; unspecified_stereo_flags=3', 'provisional neighbor retained only for identity audit',
            'undefined stereo and no native-pose reference; no property or activity inheritance')
    require(len(rows) == 14, f'expected 14 ligand identity rows, got {len(rows)}')
    return rows


def preparation_plans(out: Path, inventory: list[dict[str, Any]], identity_rows: list[dict[str, Any]], mechanism_rows: list[dict[str, Any]]) -> None:
    common_flags = {'docking_executed': False, 'docking_ready': False, 'candidate_promotion_allowed': False}
    mechanism_by_pdb = {pdb: row for row in mechanism_rows for pdb in (row['bace1_pdb_id'], row['bace2_pdb_id'])}
    receptor_entries = []
    for row in inventory:
        pdb = row['pdb_id']
        raw_text = (out / row['raw_mmcif_path']).read_text(encoding='utf-8')
        mechanism_row = mechanism_by_pdb.get(pdb)
        receptor_entries.append({
            'pdb_id': pdb, 'target': row['target'], 'chain': row['ligand_chain'], 'receptor_entity_id': row['receptor_entity_id'],
            'mechanism': mechanism_row['mechanism'] if mechanism_row else 'singleton_BACE1_control',
            'control_label': mechanism_row['control_label'] if mechanism_row else 'singleton BACE1 experimental native-pose control; no exact BACE2 pair',
            'construct': row['construct'], 'uniprot': row['uniprot_accession'], 'mutation_count': int(row['mutation_count']),
            'expression_host': row['expression_host'], 'xaperone_present': row['xaperone_present'] == 'True',
            'native_ligand_altloc': row['altloc_selection'], 'native_ligand_occupancy': row['occupancy_selection'],
            'missing_residues_from_deposit': missing_residues(raw_text),
            'missing_residue_policy': 'review deposited unobserved residues before docking; fail closed if catalytic Asp, flap, 10s loop, or ligand-contact residues are unresolved; no silent homology repair',
            'receptor_altloc_policy': 'model 1; highest-occupancy complete protein altloc; ambiguous or incomplete catalytic/flap/loop altlocs block preparation',
            'catalytic_aspartates': ['Asp32', 'Asp228'] if row['target'] == 'BACE1' else ['Asp48', 'Asp241'],
            'catalytic_protonation_variants': ['deprotonated_reference', 'monoprotonated_OD1', 'monoprotonated_OD2'],
            'xaperone_handling': 'retain in deposited-frame audit and prepare a target-only variant; do not mistake Xaperone for receptor or ligand' if row['xaperone_present'] == 'True' else 'not_applicable',
            'water_policy': 'deposited-water-retention and target-defined water-displacement variants; preserve S2prime waters for 7D5A/7D5U; never globally strip waters without a labeled variant',
        })
    receptor = {
        'schema': 'reversible-iris-color-change/bace-receptor-preparation-plan/1', **common_flags,
        'scope': 'plan only; no PDBQT or docking executed', 'entries': receptor_entries,
        'pdbqt_receptor_tool': {'name': 'Meeko', 'version': '0.8.0', 'status': 'proposed_not_installed_or_executed'},
        'box_contract': {'shape': 'cubic', 'edge_angstrom': 26.0, 'center': 'native-reference-ligand centroid in each deposited receptor frame', 'equivalence': 'identical dimensions and analogous native-ligand-centered rule for BACE1 and BACE2; record realized centers and verify required flap/10s-loop/water residues remain inside'},
        'stop_rule': 'any construct/chain/mutation/altloc/missing-residue/protonation/box mismatch blocks docking and candidate promotion',
    }
    write_json(out / 'receptor_preparation_plan.json', receptor)
    ligand = {
        'schema': 'reversible-iris-color-change/bace-ligand-preparation-plan/1', **common_flags,
        'native_reference_rule': 'use the committed deposited-frame SDF; never replace it with a generated conformer; exact isomeric InChIKey round-trip required',
        'stereo_rule': 'preserve CCD/Desk isomeric stereo; lanabecestat and provisional neighbors remain not_docking_ready while unspecified stereo remains',
        'protonation_tautomer_rule': 'deposited/CCD form is the primary labeled state; any alternative protonation/tautomer is a separate named input and result; no pooled interpretation',
        'conformer_settings': {'native_redocking': 'single deposited conformer as the input pose; flexible sampling only inside the docking run; all modes retained', 'candidate_future': 'ETKDGv3 only after controls pass; exact stereo and state-specific input; no candidate conformers generated in this wave'},
        'pdbqt_ligand_tool': {'name': 'Meeko', 'version': '0.8.0', 'status': 'proposed_not_installed_or_executed'},
        'entries': [{'ligand_name': row['ligand_name'], 'status': row['status'], 'full_inchikey': row['full_inchikey'], 'structure_linkage': row['structure_linkage'], 'blocker': row['blocker']} for row in identity_rows],
    }
    write_json(out / 'ligand_preparation_plan.json', ligand)
    redocking = {
        'schema': 'reversible-iris-color-change/bace-redocking-validation-plan/1', **common_flags,
        'synthetic_criterion_owner_approved': False,
        'order': ['verubecestat_7D2V_7D5B', 'compound22_6JSN_6JSZ', 'compound7_7D5A_7D5U', 'compound6_7F1D_7F1G'],
        'pair_controls': [{'pair_id': row['pair_id'], 'mechanism': row['mechanism'], 'control_label': row['control_label'], 'required_preparation_implications': row['required_preparation_implications'], 'explicit_water_variants': row['explicit_water_variants']} for row in mechanism_rows],
        'execution_rule': 'run verubecestat first; proceed to the three mechanism pairs only if verubecestat passes on BOTH targets',
        'seeds': [20261215, 20261216, 20261217, 20261218], 'exhaustiveness': 32, 'num_modes': 40,
        'all_mode_retention': True, 'pdbqt_tool': {'name': 'Meeko', 'version': '0.8.0', 'status': 'proposed_not_installed_or_executed'},
        'same_frame_pose_identity': 'compare in the deposited receptor frame without aligning the ligand away from the receptor; exact atom mapping and isomeric InChIKey required',
        'rmsd': {'metric': 'symmetry-aware native heavy-atom RMSD', 'maximum_angstrom': 2.0, 'criterion_status': 'predeclared synthetic validation criterion; not owner-approved', 'required_on': ['BACE1', 'BACE2']},
        'required_contact_recovery': ['catalytic-Asp geometry', 'flap contacts for 6JSN/6JSZ', 'S2prime water/displacement contacts for 7D5A/7D5U', '10s-loop contacts for 7F1D/7F1G'],
        'required_variants': ['catalytic-Asp protonation variants', 'deposited-water retention', 'defined water displacement', 'Xaperone-present audit and target-only preparation where applicable'],
        'acceptance': 'every seed must have a passing mode and contact recovery on BOTH targets; retain all modes and failures; either-side failure stops the wave',
        'failure_action': 'stop; do not interpret candidate poses or scores and do not promote candidates',
        'separate_control_labels': {'BACE1': 'BACE1 native-pose control', 'BACE2': 'BACE2 native-pose control', 'paired': 'exact same-ligand paired control'},
        'future_property_matched_decoys': {'generated_now': False, 'requirements': 'match ionization/basicity, MW +/-10%, cLogP +/-0.5, TPSA +/-15 A^2, HBD/HBA +/-1, rotatable bonds +/-2, aromatic-ring count, Fsp3 +/-0.1 and complexity; exclude known BACE ligands, close analogs and pigment-annotated compounds; at least 20 per reference; exact identity/stereo pins'},
        'claim_boundary': 'redocking can validate pose/contact recovery only; not affinity, selectivity, PMEL, pigmentation, iris, safety, oral activity, dosing, or human use',
    }
    write_json(out / 'redocking_validation_plan.json', redocking)


def write_report(out: Path, inventory: list[dict[str, Any]], pairs: list[dict[str, Any]], identities: list[dict[str, Any]]) -> None:
    lines = [
        '# BACE2/BACE1 paired structural readiness', '',
        '**Additive zero-docking wave: 2026-12-15.** This dossier contains experimental coordinate assets, exact identity checks, native reference poses, and a fail-closed plan for a future redocking wave. It is outside the unified 14-run / 85-output / 21-input-pin numerical accounting.', '',
        '## Assets', '',
        '- **11 human experimental mmCIF structures:** four exact same-ligand BACE1/BACE2 pairs (eight entries) plus singleton BACE1 controls NB-360 (7B1Q), AM-6494 (6PZ4), and CNP520 (6EQM).',
        '- **11 deposited-frame native ligand SDF poses:** coordinates were copied from model 1 of each raw mmCIF after altloc/occupancy selection. CCD ideal templates supplied bond orders and stereochemistry. No conformer was generated.',
        '- **Four exact pairs:** verubecestat 7D2V/7D5B (66F), compound22 6JSN/6JSZ (C7O), compound7 7D5A/7D5U (GX6), and compound6 7F1D/7F1G (0QQ). The macrocycle 6NV7/6UJ1 was deliberately not used because its CCD identities and BACE2 mutation differ.',
        '- **14 ligand identity rows:** exact pair ligands, singleton controls, identity-only and close-analog controls, and two provisional neighbors.', '',
        '| Pair | Mechanism | BACE1 | BACE2 | Exact identity check |', '|---|---|---|---|---|',
    ]
    for pair in pairs:
        lines.append(f'| {pair["ligand_name"]} / {pair["ccd_id"]} | {pair["mechanism"]} | {pair["bace1_pdb_id"]} | {pair["bace2_pdb_id"]} | {pair["bace1_ligand_inchikey"]} == {pair["bace2_ligand_inchikey"]} |')
    lines += ['', 'Every raw entry, polymer/nonpolymer entity, UniProt mapping, mutation count, expression host, Xaperone status, resolution, primary citation, CCD InChIKey, native atom set, template identity, and output round-trip was checked. Details and raw/reference hashes are in `structure_inventory.csv` and `reference-poses/`.', '',
        '## Control panel and unresolved blockers', '',
        '- **Pigment-active:** NB-360 and lanabecestat are biological comparators, not evidence that a docking score predicts pigmentation.',
        '- **Pigment-sparing:** AM-6494, PF-06751979, CNP520, and JNJ-67569762 retain their source-specific model and duration limits. BACE2-IN-1/3l is a BACE2-selective biochemical control only.',
        '- **No native-pose reference here:** PF-06751979, lanabecestat, and BACE2-IN-1/3l. PF-06751979 CCDC 1829109 is a small-molecule record, not a BACE complex.',
        '- **Stereo:** lanabecestat and provisional neighbors CID57387166/CID67979311 remain `not_docking_ready` because unspecified stereochemistry remains. No neighbor inherits properties, activity, exposure, safety, reversibility, or iris selectivity.',
        '- **Close analogs:** JNJ-67569762/compound12 (7N66) and BACE2 compound36 (7N4N) are different ligands and are not forced into an exact pair.',
        '- **Preparation:** receptor altlocs/missing residues, catalytic-Asp protonation, Xaperone, explicit waters, ligand protonation/tautomer states, and equivalent boxes remain prospective fail-closed checks.', '',
        '## Next action', '',
        'Run **paired verubecestat native redocking first**. Proceed to compound22/flap, compound7/S2prime-water, and compound6/10s-loop pairs only if verubecestat passes on **both** targets. The proposed synthetic criterion is native heavy-atom symmetry-aware RMSD **<=2.0 A plus required contact recovery on both targets for every seed**; it is not owner-approved. All modes and failures must be retained. Any identity, coordinate, preparation, or either-target validation failure stops the wave.', '',
        '## Claims deliberately not made', '',
        '`docking_executed=false`, `docking_ready=false`, and `candidate_promotion_allowed=false`. No docking score, affinity, BACE selectivity, PMEL, pigmentation, iris efficacy, safety, oral activity, dose, regimen, or human-use claim is made. Native coordinates and hashes establish archived structural identity and software reproducibility, not biological validity.', '',
        '## Provenance', '',
        f'Research Desk campaign `{CAMPAIGN}` under blueprint `{BLUEPRINT}`; workbench source commit `{WORKBENCH_COMMIT}`. The commit-safe Desk index covers all 31 runs: 22 searches (19 complete/3 partial) and nine complete compound runs. Selected sanitized raw artifacts preserve original and stored hashes separately. The source audit is summarized without host paths, credentials, or emails.', '',
    ]
    write_bytes(out / 'BACE_PAIR_READINESS.md', '\n'.join(lines).encode('utf-8'))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=DEFAULT_OUT)
    parser.add_argument('--workbench', type=Path, default=DEFAULT_WORKBENCH)
    args = parser.parse_args()
    out = args.out.resolve()
    require(out.is_relative_to(REPO_ROOT), 'output must remain inside the repository')
    out.mkdir(parents=True, exist_ok=True)
    inventory = []
    for spec in STRUCTURES:
        nonpolymer, _, expression_host = cache_structure(out, spec)
        pose = extract_reference_pose(out, spec, nonpolymer)
        raw = out / 'raw' / 'structures' / f'{spec["pdb"]}.cif'
        reference = out / pose['reference_pose_path']
        row = {
            'target': spec['target'], 'pdb_id': spec['pdb'], 'ligand_name': spec['ligand'], 'ccd_id': spec['ccd'],
            'ligand_inchikey': pose['output_isomeric_inchikey'], 'ligand_chain': pose['chain'],
            'ligand_entity_id': pose['entity_id'], 'receptor_entity_id': '1', 'construct': spec['construct'],
            'uniprot_accession': spec['uniprot'], 'uniprot_ref_start': str(spec['ref_start']),
            'uniprot_aligned_length': str(spec['aligned_length']), 'uniprot_entity_beg_seq_id': str(spec['entity_beg']),
            'mutation_count': '0', 'expression_host': expression_host, 'xaperone_present': str(spec['xaperone']),
            'resolution_angstrom': f'{spec["resolution"]:.2f}', 'source_pmid': spec['pmid'], 'source_doi': spec['doi'],
            'mechanism': spec['mechanism'], 'raw_mmcif_path': raw.relative_to(out).as_posix(),
            'raw_mmcif_bytes': str(raw.stat().st_size), 'raw_mmcif_sha256': sha(raw),
            'reference_pose_path': pose['reference_pose_path'], 'reference_pose_sha256': sha(reference),
            'native_coordinate_sha256': pose['native_coordinate_sha256'], 'altloc_selection': pose['altloc'],
            'occupancy_selection': f'mean={pose["mean_occupancy"]:.6f}; model 1; complete unique highest-occupancy altloc',
            'reference_atom_count': str(pose['atom_count']), 'coordinates_not_regenerated': 'true',
            'coordinate_frame': pose['coordinate_frame'],
        }
        inventory.append(row)
    write_csv(out / 'structure_inventory.csv', INVENTORY_FIELDS, inventory)
    by_pdb = {row['pdb_id']: row for row in inventory}
    pair_rows = []
    for ligand, b1, b2, ccd, mechanism in PAIRS:
        left, right = by_pdb[b1], by_pdb[b2]
        require(left['ligand_inchikey'] != right['ligand_inchikey'] or left['ccd_id'] == right['ccd_id'] == ccd, f'{ligand}: CCD mismatch')
        exact = left['ligand_inchikey'] == right['ligand_inchikey'] == next(s['inchikey'] for s in STRUCTURES if s['pdb'] == b1)
        require(exact, f'{ligand}: independently extracted ligand identities differ')
        pair_rows.append({
            'pair_id': f'{ligand}_{b1}_{b2}', 'ligand_name': ligand, 'ccd_id': ccd, 'mechanism': mechanism,
            'bace1_pdb_id': b1, 'bace1_ligand_chain': left['ligand_chain'], 'bace1_construct': left['construct'],
            'bace1_mutation_count': left['mutation_count'], 'bace1_xaperone_present': left['xaperone_present'],
            'bace1_resolution_angstrom': left['resolution_angstrom'], 'bace1_raw_sha256': left['raw_mmcif_sha256'],
            'bace1_reference_pose_sha256': left['reference_pose_sha256'], 'bace1_ligand_inchikey': left['ligand_inchikey'],
            'bace2_pdb_id': b2, 'bace2_ligand_chain': right['ligand_chain'], 'bace2_construct': right['construct'],
            'bace2_mutation_count': right['mutation_count'], 'bace2_xaperone_present': right['xaperone_present'],
            'bace2_resolution_angstrom': right['resolution_angstrom'], 'bace2_raw_sha256': right['raw_mmcif_sha256'],
            'bace2_reference_pose_sha256': right['reference_pose_sha256'], 'bace2_ligand_inchikey': right['ligand_inchikey'],
            'exact_same_ligand_pair': 'true', 'identity_comparison_method': 'independent raw CCD + native-pose isomeric InChIKey round-trip on both targets',
            'source_pmid': left['source_pmid'], 'source_doi': left['source_doi'],
        })
    require(len(pair_rows) == 4, 'exact pair count drift')
    write_csv(out / 'structure_pairs.csv', PAIR_FIELDS, pair_rows)
    identities = ligand_rows(out, args.workbench)
    write_csv(out / 'ligand_identities.csv', IDENTITY_FIELDS, identities)
    mechanism_rows = []
    control_labels = {
        'nonselective_native_redocking_reference': 'exact same-ligand nonselective native-redocking reference; separate BACE1 and BACE2 native-pose controls',
        'flap': 'exact same-ligand flap mechanism controls; separate BACE1 and BACE2 native-pose controls',
        'S2prime-water': 'exact same-ligand S2prime-water mechanism controls; separate BACE1 and BACE2 native-pose controls',
        '10s-loop': 'exact same-ligand 10s-loop mechanism controls; separate BACE1 and BACE2 native-pose controls',
    }
    implications = {
        'nonselective_native_redocking_reference': 'preferred first exact nonselective native-pose control; catalytic-Asp protonation and water variants; no selectivity-score interpretation',
        'flap': 'retain and compare deposited flap conformations and missing/altloc flap residues; require native flap-contact recovery on both targets',
        'S2prime-water': 'explicit deposited S2prime-water retention and defined displacement variants; record water identities/contacts; require equivalent boxes and native water-network recovery',
        '10s-loop': 'review 10s-loop completeness, altlocs and B-factors; retain loop conformation; require 10s-loop contact recovery and do not infer dynamics from a rigid score',
    }
    for pair in pair_rows:
        mechanism_rows.append({
            'pair_id': pair['pair_id'], 'ligand_name': pair['ligand_name'], 'ccd_id': pair['ccd_id'], 'mechanism': pair['mechanism'],
            'bace1_pdb_id': pair['bace1_pdb_id'], 'bace2_pdb_id': pair['bace2_pdb_id'],
            'control_label': control_labels[pair['mechanism']],
            'primary_pmid': pair['source_pmid'], 'primary_doi': pair['source_doi'],
            'required_preparation_implications': implications[pair['mechanism']],
            'explicit_water_variants': 'deposited-water retention and defined displacement required' if pair['mechanism'] == 'S2prime-water' else 'deposited-water retention variant plus documented target-only displacement sensitivity',
            'selectivity_score': 'none_not_computed',
        })
    write_csv(out / 'selectivity_mechanism_matrix.csv', MECHANISM_FIELDS, mechanism_rows)
    preparation_plans(out, inventory, identities, mechanism_rows)
    write_report(out, inventory, pair_rows, identities)
    desk_provenance(out, args.workbench)
    source_note = f'''# Sanitized source audit note\n\nSource: Research Desk campaign `{CAMPAIGN}`, blueprint `{BLUEPRINT}`, workbench commit `{WORKBENCH_COMMIT}`.\n\nThe completed audit identified four exact same-ligand pairs: verubecestat 7D2V/7D5B (66F), compound22 6JSN/6JSZ (C7O), compound7 7D5A/7D5U (GX6), and compound6 7F1D/7F1G (0QQ). It separated these from singleton BACE1 controls 7B1Q/SLK, 6PZ4/P6J, and 6EQM/BUH. It also warned that 6NV7/6UJ1 must not be treated as exact because L3J/L3M identities and BACE2 E269A differ, and that 7N66/7N4N are close analogs rather than the same ligand.\n\nThe source audit supports a structural/readiness wave only. Exact native-pose redocking on both targets is required before interpreting any paired gate. PF-06751979, lanabecestat, and BACE2-IN-1/3l have no native-pose reference in this dossier. Lanabecestat and provisional neighbors retain unspecified-stereo blockers. No affinity, selectivity, PMEL, pigmentation, iris, safety, oral-activity, dosing, or human-use conclusion follows from names, coordinates, or hashes.\n'''
    write_bytes(out / 'source-audit.md', source_note.encode('utf-8'))

    outputs = {}
    for path in sorted(out.rglob('*')):
        if path.is_file() and path.name != 'receipt.json':
            outputs[path.relative_to(out).as_posix()] = meta(path)
    expected_dirs = sorted({p.relative_to(out).as_posix() for p in out.rglob('*') if p.is_dir()})
    structure_pins = {row['pdb_id']: {'target': row['target'], 'ccd_id': row['ccd_id'], 'ligand_inchikey': row['ligand_inchikey'], 'ligand_chain': row['ligand_chain'], 'uniprot_accession': row['uniprot_accession'], 'mutation_count': row['mutation_count'], 'resolution_angstrom': row['resolution_angstrom'], 'raw_mmcif_path': row['raw_mmcif_path'], 'raw_mmcif_sha256': row['raw_mmcif_sha256'], 'reference_pose_sha256': row['reference_pose_sha256'], 'native_coordinate_sha256': row['native_coordinate_sha256']} for row in inventory}
    ligand_pins = {row['ligand_name']: {'pubchem_cid': row['pubchem_cid'], 'ccd_id': row['ccd_id'], 'full_inchikey': row['full_inchikey'], 'status': row['status'], 'source_desk_run_id': row['source_desk_run_id']} for row in identities}
    receipt = {
        'schema': 'reversible-iris-color-change/bace-pair-structural-readiness-receipt/1',
        'date': '2026-12-15', 'campaign_id': CAMPAIGN, 'blueprint_id': BLUEPRINT,
        'source_campaign_ids': [CAMPAIGN, NEIGHBOR_CAMPAIGN], 'workbench_source_commit': WORKBENCH_COMMIT,
        'software': {'python': platform.python_version(), 'rdkit': rdBase.rdkitVersion, 'generator': 'Python standard library + RDKit', 'proposed_future_pdbqt_tool': {'name': 'Meeko', 'version': '0.8.0', 'executed': False}},
        'structure_count': 11, 'exact_pair_count': 4, 'reference_pose_count': 11, 'ligand_identity_count': 14,
        'desk_run_summary': {'total_runs': 31, 'search_runs': 22, 'search_complete': 19, 'search_partial': 3, 'compound_runs': 9, 'compound_complete': 9},
        'structure_identity_pins': structure_pins, 'ligand_identity_pins': ligand_pins,
        'docking_executed': False, 'docking_ready': False, 'candidate_promotion_allowed': False,
        'claim_flags': {'affinity_claim': False, 'bace_selectivity_claim': False, 'pmel_claim': False, 'pigmentation_claim': False, 'iris_claim': False, 'safety_claim': False, 'oral_activity_claim': False, 'dose_or_regimen_claim': False, 'human_use_claim': False, 'docking_score_claim': False, 'owner_approved_rmsd_threshold': False},
        'unified_wave_accounting': {'additive_structural_readiness_receipt': True, 'included_in_unified_numerical_wave_count': False, 'existing_unified_counts_expected': {'runs': 14, 'outputs': 85, 'tracked_input_pins': 21}, 'unified_wave_receipt_counts_modified': False},
        'expected_file_inventory': sorted(outputs), 'expected_directories': expected_dirs, 'outputs': outputs,
        'analysis_sources': {relative: sha(REPO_ROOT / relative) for relative in ['analysis/audit_bace_pair_structural_readiness.py', 'analysis/verify_bace_pair_structural_readiness.py', 'analysis/test_bace_pair_structural_readiness.py']},
        'limitations': ['raw coordinates and hashes establish source identity only', 'no docking, PDBQT conversion, neighbor generation, affinity or selectivity scoring executed', 'redocking threshold is a proposed synthetic criterion, not owner-approved', 'unspecified stereo and protonation/tautomer preparation remain blockers for named identity-only entries', 'PMEL/pigment literature controls do not establish iris or clinical effects'],
    }
    write_json(out / 'receipt.json', receipt)
    print(json.dumps({'ok': True, 'structures': 11, 'exact_pairs': 4, 'reference_poses': 11, 'ligand_identities': 14, 'desk_runs': 31, 'files_excluding_receipt': len(outputs), 'receipt_sha256': sha(out / 'receipt.json')}, indent=2))


if __name__ == '__main__':
    main()
