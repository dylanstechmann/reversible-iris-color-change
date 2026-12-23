#!/usr/bin/env python3
"""Independent offline verifier for the corrected Wave 12 blocker dossier.

The production CLI requires --receipt-sha256.  Calling verify_dossier without a
pin is reserved for temporary in-process mutation tests, never release trust.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

from rdkit import Chem

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_DOSSIER = REPO_ROOT / "analysis" / "bace-verubecestat-redocking-run-2026-12-15"
SOURCE = REPO_ROOT / "analysis" / "bace-pair-readiness-run-2026-12-15"
BASE_COMMIT = "2bdbf2f3a0036b13d4ad35f5271b355325e8a868"
BRANCH = "wave12-verubecestat-redocking-2026-12-15"  # SECRETS-GUARD-IGNORE: public wave branch label
INCHIKEY = "YHYKUSGACIYRML-KRWDZBQOSA-N"  # SECRETS-GUARD-IGNORE: public CCD isomeric InChIKey
SEEDS = [20261215, 20261216, 20261217, 20261218]
EXPECTED_FILE_SET_SHA256 = "a292e5e9f21592655432ca3a6b1da3117147da8030e0c260b434de1276c662b5"
EXPECTED_DIRECTORY_SET_SHA256 = "b7eeb657e495322b560f4a87347cd1ba2ebe4baa25645be7cf1fea0a09157bbf"
EXPECTED_REPORT_SHA256 = "8cc9ab9902446bcce6a0ae57027caeaf2af98baec6dda832c0625497224da94e"
HEX64 = re.compile(r"^[0-9a-f]{64}$")
TARGETS = {
    "7D2V": {"target": "BACE1", "entity": "4", "ligand_resseq": "506", "asps": [32, 228], "loop": list(range(9, 17)), "flap": list(range(67, 78)), "raw_sha256": "2ae0b06b2f2f787eb5e6e1c1daea7b858e239c47c68c5179e345d6b17ae9735c", "pose_sha256": "ff026450faa07cba75e3541347a2061e70ca757ec009939c1e5ed33dee3dc946", "coordinate_sha256": "ccb76b72647a403120a8f5ed3266d7599ad3588bdbeef8da36557e7848cdbd88"},
    "7D5B": {"target": "BACE2", "entity": "3", "ligand_resseq": "401", "asps": [48, 241], "loop": list(range(25, 33)), "flap": list(range(83, 94)), "raw_sha256": "0e65b557e095a3b19adcee48d97f87897c329ea953090bcba555d30331098f6f", "pose_sha256": "43670fc866441d40e64bc415c68ebfb4837d641dedd8c2b23652b537115dc037", "coordinate_sha256": "448c9e6ab823bd38d022e1440ad9656b7440a7fabc712bb4e00d3c314ef1a4e0"},
}
REQUIRED_NAMES = {
    "7D2V": {
        **{9: "LYS", 10: "SER", 11: "GLY", 12: "GLN", 13: "GLY", 14: "TYR", 15: "TYR", 16: "VAL"},
        **{67: "VAL", 68: "TYR", 69: "VAL", 70: "PRO", 71: "TYR", 72: "THR", 73: "GLN", 74: "GLY", 75: "LYS", 76: "TRP", 77: "GLU"},
        **{30: "LEU", 32: "ASP", 34: "GLY", 35: "SER", 108: "PHE", 115: "TRP", 118: "ILE", 228: "ASP", 229: "SER", 230: "GLY", 231: "THR", 232: "THR", 335: "ALA"},
    },
    "7D5B": {
        **{25: "ASP", 26: "SER", 27: "GLY", 28: "ARG", 29: "GLY", 30: "TYR", 31: "TYR", 32: "LEU"},
        **{83: "VAL", 84: "THR", 85: "VAL", 86: "LYS", 87: "TYR", 88: "THR", 89: "GLN", 90: "GLY", 91: "SER", 92: "TRP", 93: "THR"},
        **{46: "LEU", 48: "ASP", 50: "GLY", 51: "SER", 124: "PHE", 131: "TRP", 134: "ILE", 241: "ASP", 242: "SER", 243: "GLY", 244: "THR", 245: "THR", 347: "ALA"},
    },
}
NATIVE_CONTACT_RESIDUES = {"7D2V": {32, 228, 335, 12, 11, 13, 230, 34, 118, 30, 108, 229, 35, 231, 232, 115, 71}, "7D5B": {347, 28, 241, 25, 48, 243, 27, 29, 50, 134, 46, 124, 242, 26, 51, 244, 245, 131, 87}}
CHAIN_GAPS = {
    "7D2V": [{"start": 157, "end": 168, "residues": ["ALA:157", "GLY:158", "PHE:159", "PRO:160", "LEU:161", "ASN:162", "GLN:163", "SER:164", "GLU:165", "VAL:166", "LEU:167", "ALA:168"]}],
    "7D5B": [{"start": 176, "end": 182, "residues": ["PRO:176", "VAL:177", "ALA:178", "GLY:179", "SER:180", "GLY:181", "THR:182"]}, {"start": 286, "end": 287, "residues": ["SER:286", "GLU:287"]}, {"start": 323, "end": 329, "residues": ["MET:323", "GLY:324", "ALA:325", "GLY:326", "LEU:327", "ASN:328", "TYR:329"]}],
}
HEAVY = {
    "ALA": {"N", "CA", "C", "O", "CB"}, "ARG": {"N", "CA", "C", "O", "CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"}, "ASN": {"N", "CA", "C", "O", "CB", "CG", "OD1", "ND2"}, "ASP": {"N", "CA", "C", "O", "CB", "CG", "OD1", "OD2"}, "CYS": {"N", "CA", "C", "O", "CB", "SG"},
    "GLN": {"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "NE2"}, "GLU": {"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "OE2"}, "GLY": {"N", "CA", "C", "O"}, "HIS": {"N", "CA", "C", "O", "CB", "CG", "ND1", "CD2", "CE1", "NE2"},
    "ILE": {"N", "CA", "C", "O", "CB", "CG1", "CG2", "CD1"}, "LEU": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2"}, "LYS": {"N", "CA", "C", "O", "CB", "CG", "CD", "CE", "NZ"}, "MET": {"N", "CA", "C", "O", "CB", "CG", "SD", "CE"},
    "PHE": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"}, "PRO": {"N", "CA", "C", "O", "CB", "CG", "CD"}, "SER": {"N", "CA", "C", "O", "CB", "OG"}, "THR": {"N", "CA", "C", "O", "CB", "OG1", "CG2"},
    "TRP": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"}, "TYR": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"}, "VAL": {"N", "CA", "C", "O", "CB", "CG1", "CG2"},
}
SOURCE_SCRIPTS = {"analysis/run_bace_verubecestat_redocking.py", "analysis/verify_bace_verubecestat_redocking.py", "analysis/test_bace_verubecestat_redocking.py"}
SCHEMAS = {
    "native_contacts.json": ("reversible-iris-color-change/bace-verubecestat-native-contacts/2", {"schema", "targets"}),
    "box_definitions.json": ("reversible-iris-color-change/bace-verubecestat-boxes/2", {"schema", "equivalent_rule", "targets"}),
    "ligand_preparation.json": ("reversible-iris-color-change/bace-verubecestat-ligand-preparation/2", {"schema", "native_single_conformer", "targets"}),
    "receptor_preparation.json": ("reversible-iris-color-change/bace-verubecestat-receptor-preparation/2", {"schema", "targets"}),
    "blockers.json": ("reversible-iris-color-change/bace-verubecestat-blockers/2", {"schema", "acceptance_passed", "blockers"}),
    "raw_outputs/no_docking_runs.json": ("reversible-iris-color-change/bace-verubecestat-no-runs/2", {"schema", "docking_executed", "run_count", "modes", "scores", "rmsd_values", "reason", "blocker_codes"}),
    "provenance/environment.json": ("reversible-iris-color-change/bace-verubecestat-environment/2", {"schema", "python", "rdkit", "platform", "tool_location", "installed_packages", "frozen_requirements", "primary_tools", "docking_engine_executed", "network_credentials_used", "global_services_installed"}),
    "provenance/packages.json": ("reversible-iris-color-change/bace-verubecestat-packages/2", {"schema", "packages"}),
    "provenance/commands.json": ("reversible-iris-color-change/bace-verubecestat-command-provenance/2", {"schema", "scientific_driver", "receipt_regeneration", "standalone_verifier", "standalone_verifier_pinned", "raw_logs", "vina_interface_probe", "meeko_interface_probes", "mutation_test_pin_policy", "external_ci_trust_root"}),
    "provenance/tool-wheel-hashes.json": ("reversible-iris-color-change/bace-verubecestat-wheel-hashes/1", {"schema", "wheels"}),
    "run_manifest.json": ("reversible-iris-color-change/bace-verubecestat-redocking-manifest/2", {"schema", "date", "wave", "base_commit", "branch", "scope", "status", "docking_executed", "docking_engine", "run_count", "completed_run_count", "failed_run_count", "retained_mode_count", "planned_run_count", "planned_runs", "settings", "acceptance", "rmsd", "results", "blockers", "next_scope_permitted"}),
    "receipt.json": ("reversible-iris-color-change/bace-verubecestat-redocking-receipt/2", {"schema", "date", "wave", "base_commit", "branch", "status", "docking_executed", "run_count", "planned_run_count", "native_ligand", "structure_identity_pins", "acceptance_passed", "candidate_promotion_allowed", "mechanism_pair_docking_allowed", "claim_flags", "unified_wave_accounting", "analysis_sources", "expected_file_inventory", "outputs"}),
}
for _pdb in TARGETS:
    SCHEMAS[f"native-contact-reports/{_pdb}-native-contact-report.json"] = ("reversible-iris-color-change/bace-verubecestat-native-contact-report/2", {"schema", "pdb_id", "target", "native_contact_sets", "required_catalytic_contacts"})


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def require_keys(value: Any, keys: set[str], label: str) -> None:
    require(isinstance(value, dict) and set(value) == keys, f"nested keys drift: {label}")


def _pairs(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key: {key}")
        result[key] = value
    return result


def _constant(token):
    raise ValueError(f"non-finite JSON constant: {token}")


def load_strict(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=_pairs, parse_constant=_constant)


def load_schema(path: Path, relative: str) -> Any:
    value = load_strict(path)
    schema, keys = SCHEMAS[relative]
    require(isinstance(value, dict) and value.get("schema") == schema and set(value) == keys, f"top-level keys/schema drift: {relative}")
    return value


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def text_sha(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


def meta(path: Path) -> dict[str, Any]:
    return {"bytes": path.stat().st_size, "sha256": sha(path)}


def valid_hash(value: Any) -> bool:
    return isinstance(value, str) and HEX64.fullmatch(value) is not None


def loop_rows(text: str, category: str) -> list[dict[str, str]]:
    lines = text.splitlines()
    prefix = "_" + category + "."
    for index, line in enumerate(lines):
        if line.strip() != "loop_":
            continue
        cursor = index + 1
        columns = []
        while cursor < len(lines) and lines[cursor].startswith(prefix):
            columns.append(lines[cursor].strip())
            cursor += 1
        if not columns:
            continue
        rows = []
        while cursor < len(lines) and lines[cursor].strip() and not lines[cursor].startswith(("_", "#", "loop_")):
            values = shlex.split(lines[cursor], posix=True)
            require(len(values) == len(columns), f"malformed mmCIF {category}")
            rows.append({column.split(".", 1)[1]: value for column, value in zip(columns, values)})
            cursor += 1
        return rows
    return []


def altloc(value: str | None) -> str:
    return "" if value in {None, "", ".", "?"} else value


def atoms_for(pdb: str) -> tuple[list[dict[str, Any]], list[str]]:
    text = (SOURCE / "raw" / "structures" / f"{pdb}.cif").read_text(encoding="utf-8")
    atoms = [{"chain": row["auth_asym_id"], "resname": row["auth_comp_id"], "resseq": row["auth_seq_id"], "atom": row["auth_atom_id"], "element": row["type_symbol"].upper(), "altloc": altloc(row.get("label_alt_id")), "occupancy": float(row["occupancy"]), "xyz": [float(row["Cartn_x"]), float(row["Cartn_y"]), float(row["Cartn_z"])], "entity_id": row.get("label_entity_id", ""), "group": row.get("group_PDB", "")} for row in loop_rows(text, "atom_site") if row.get("pdbx_PDB_model_num", "1") == "1"]
    missing = sorted({f"{row.get('auth_comp_id', row.get('label_comp_id'))}:{row.get('auth_seq_id', row.get('label_seq_id'))}" for row in loop_rows(text, "pdbx_unobs_or_zero_occ_residues") if row.get("auth_asym_id") == "A" or row.get("label_asym_id") == "A"})
    return atoms, missing


def distance(a: list[float], b: list[float]) -> float:
    return math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))


def full_key(atom: dict[str, Any]) -> dict[str, Any]:
    return {key: atom[key] for key in ["chain", "resname", "resseq", "atom", "altloc"]}


def water_key(atom: dict[str, Any]) -> str:
    return f"{atom['chain']}:HOH:{atom['resseq']}:{atom['atom']}:{atom['altloc'] or 'blank'}"


def native_ligand(atoms: list[dict[str, Any]], pdb: str) -> list[dict[str, Any]]:
    spec = TARGETS[pdb]
    ligand = [a for a in atoms if a["chain"] == "A" and a["resname"] == "66F" and a["resseq"] == spec["ligand_resseq"] and a["entity_id"] == spec["entity"] and a["group"] == "HETATM"]
    require(len(ligand) == 28 and not any(a["altloc"] for a in ligand) and all(a["occupancy"] == 1.0 for a in ligand), f"{pdb}: native ligand selection/occupancy drift")
    return ligand


def coordinate_digest(atoms: list[dict[str, Any]]) -> str:
    canonical = [{"atom": a["atom"], "element": a["element"], "xyz": a["xyz"]} for a in atoms]
    return text_sha(json.dumps(sorted(canonical, key=lambda item: item["atom"]), separators=(",", ":")))


def contact_pairs(atoms: list[dict[str, Any]], pdb: str, state: str | None) -> tuple[list[dict[str, Any]], set[tuple[str, str]]]:
    ligand = native_ligand(atoms, pdb)
    selected = [a for a in atoms if a["chain"] == "A" and a["resname"] in HEAVY and a["occupancy"] > 0 and (state is None and not a["altloc"] or state is not None and a["altloc"] in {"", state})]
    pairs, keys = [], set()
    for key in sorted({(a["resname"], a["resseq"]) for a in selected}):
        residue_pairs = []
        for receptor in [a for a in selected if (a["resname"], a["resseq"]) == key and a["element"] != "H"]:
            for ligand_atom in ligand:
                d = distance(receptor["xyz"], ligand_atom["xyz"])
                if d <= 4.5:
                    residue_pairs.append({"receptor": full_key(receptor), "ligand_atom": ligand_atom["atom"], "distance_angstrom": d})
        if residue_pairs:
            keys.add(key)
            pairs.extend(sorted(residue_pairs, key=lambda pair: (pair["receptor"]["resseq"], pair["receptor"]["atom"], pair["receptor"]["altloc"], pair["ligand_atom"])))
    return pairs, keys


def catalytic_pairs(atoms: list[dict[str, Any]], pdb: str) -> list[dict[str, Any]]:
    ligand = native_ligand(atoms, pdb)
    result = []
    for asp in TARGETS[pdb]["asps"]:
        for receptor in [a for a in atoms if a["chain"] == "A" and a["resname"] == "ASP" and a["resseq"] == str(asp) and not a["altloc"] and a["occupancy"] > 0 and a["atom"] in {"OD1", "OD2"}]:
            for ligand_atom in ligand:
                d = distance(receptor["xyz"], ligand_atom["xyz"])
                if ligand_atom["atom"] in {"N8", "N9"} and d <= 4.0:
                    result.append({"receptor": full_key(receptor), "ligand_atom": ligand_atom["atom"], "native_distance_angstrom": d, "recovery_cutoff_angstrom": 4.0})
    result.sort(key=lambda pair: (pair["receptor"]["resseq"], pair["receptor"]["atom"], pair["ligand_atom"]))
    require(len(result) >= 4 and len({(p["receptor"]["resseq"], p["receptor"]["atom"]) for p in result}) == 4, f"{pdb}: catalytic reference coverage drift")
    return result


def expected_altloc_audit(atoms: list[dict[str, Any]], contact_keys: set[tuple[str, str]]) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    audit, blockers = [], []
    target = [a for a in atoms if a["chain"] == "A" and a["resname"] in HEAVY]
    for resname, resseq in sorted({(a["resname"], a["resseq"]) for a in target}):
        residue = [a for a in target if a["resname"] == resname and a["resseq"] == resseq]
        alternatives = sorted({a["altloc"] for a in residue if a["altloc"]})
        if not alternatives:
            continue
        states = {}
        for state in alternatives:
            state_atoms = [a for a in residue if a["altloc"] == state]
            states[state] = {"atom_keys": sorted([full_key(a) for a in state_atoms], key=lambda key: key["atom"]), "occupancies": sorted({a["occupancy"] for a in state_atoms}), "complete_expected_heavy_atom_keys": {a["atom"] for a in state_atoms if a["element"] != "H"} == HEAVY[resname], "all_occupancies_positive": all(a["occupancy"] > 0 for a in state_atoms)}
        contact = (resname, resseq) in contact_keys
        equal = len({tuple(states[state]["occupancies"]) for state in alternatives}) == 1 and len(alternatives) > 1
        unresolved = contact and equal
        audit.append({"chain": "A", "resname": resname, "resseq": resseq, "shared_blank_altloc_atom_keys": sorted([full_key(a) for a in residue if not a["altloc"]], key=lambda key: key["atom"]), "altloc_states": states, "complete_positive_state_inventories": all(states[s]["complete_expected_heavy_atom_keys"] and states[s]["all_occupancies_positive"] for s in alternatives), "contact_defining": contact, "equal_occupancy_altlocs": equal, "equal_occupancy_native_contact_altlocs_unresolved": unresolved, "preparation_reference": "unresolved_equal_occupancy_A_and_B_separate_no_alphabetical_promotion" if unresolved else "state_specific_selection_required"})
        if unresolved:
            blockers.append({"code": "EQUAL_OCCUPANCY_NATIVE_CONTACT_ALTLOCS_UNRESOLVED", "pdb_id": "7D5B", "target": "BACE2", "chain": "A", "residue": f"{resname} A {resseq}", "role": "native_contact_altloc", "altlocs": alternatives, "occupancies": sorted({occupancy for state in alternatives for occupancy in states[state]["occupancies"]}), "effect": "A and B are complete separate native-contact inventories; no averaging or alphabetical promotion; preparation reference unresolved", "evidence": "analysis/bace-pair-readiness-run-2026-12-15/raw/structures/7D5B.cif; native_contacts.json; receptor_preparation.json"})
    return audit, blockers


def expected_unresolved(atoms: list[dict[str, Any]], pdb: str) -> list[dict[str, Any]]:
    unresolved = []
    for resseq, resname in sorted(REQUIRED_NAMES[pdb].items()):
        observed = {a["atom"] for a in atoms if a["chain"] == "A" and a["resname"] == resname and a["resseq"] == str(resseq) and a["element"] != "H" and a["occupancy"] > 0}
        missing = sorted(HEAVY[resname] - observed)
        if missing:
            role = "catalytic" if resseq in TARGETS[pdb]["asps"] else "loop_and_native_contact" if resseq in TARGETS[pdb]["loop"] and resseq in NATIVE_CONTACT_RESIDUES[pdb] else "loop" if resseq in TARGETS[pdb]["loop"] else "flap_and_native_contact" if resseq in TARGETS[pdb]["flap"] and resseq in NATIVE_CONTACT_RESIDUES[pdb] else "flap" if resseq in TARGETS[pdb]["flap"] else "native_contact"
            unresolved.append({"chain": "A", "resname": resname, "resseq": str(resseq), "missing_heavy_atoms": missing, "role": role})
    return unresolved


def expected_waters(atoms: list[dict[str, Any]], pdb: str) -> list[dict[str, Any]]:
    ligand = native_ligand(atoms, pdb)
    waters = [a for a in atoms if a["chain"] == "A" and a["resname"] == "HOH" and a["atom"] == "O"]
    keys = [water_key(a) for a in waters]
    require(len(keys) == len(set(keys)), f"{pdb}: duplicate oxygen/residue/altloc water records")
    rows = []
    for water in waters:
        if water["occupancy"] <= 0:
            continue
        d = min(distance(water["xyz"], ligand_atom["xyz"]) for ligand_atom in ligand)
        rows.append({"water_id": water_key(water), "water_key": full_key(water), "occupancy": water["occupancy"], "native_ligand_min_distance_angstrom": d, "retention_variant": "retained", "displacement_variant": "displaced" if d <= 5.0 else "retained"})
    return sorted(rows, key=lambda row: row["water_id"])


def expected_protonation(pdb: str) -> list[dict[str, Any]]:
    first, second = TARGETS[pdb]["asps"]
    rows = [{"variant": "deprotonated_reference", "protonated": [], "deprotonated": [f"ASP A {first}", f"ASP A {second}"]}]
    for residue in [first, second]:
        other = second if residue == first else first
        for oxygen in ["OD1", "OD2"]:
            rows.append({"variant": f"ASP_{residue}_{oxygen}_monoprotonated", "protonated": [f"ASP A {residue} {oxygen}"], "deprotonated": [f"ASP A {other}"]})
    return rows


def expected_blockers(atoms_by_target: dict[str, list[dict[str, Any]]], missing_by_target: dict[str, list[str]], altloc_blockers: dict[str, list[dict[str, Any]]], unresolved: dict[str, list[dict[str, Any]]], diagnostic: dict[str, Any]) -> list[dict[str, Any]]:
    blockers = []
    for pdb in TARGETS:
        for gap in CHAIN_GAPS[pdb]:
            require(all(residue in missing_by_target[pdb] for residue in gap["residues"]), f"{pdb}: chain-gap raw missing-residue evidence drift")
            observed = [a for a in atoms_by_target[pdb] if a["chain"] == "A" and a["resseq"].isdigit() and gap["start"] <= int(a["resseq"]) <= gap["end"] and a["resname"] in HEAVY and a["occupancy"] > 0]
            require(not observed, f"{pdb}: declared wholly unmodelled chain gap has observed atoms")
            blockers.append({"code": "UNRESOLVED_DEPOSITED_CHAIN_GAP", "pdb_id": pdb, "target": TARGETS[pdb]["target"], "chain": "A", "range": f"A{gap['start']}-{gap['end']}", "residues": gap["residues"], "role": "internal_chain_gap", "effect": "wholly unmodelled internal chain segment blocks target receptor preparation; no homology repair permitted", "evidence": f"analysis/bace-pair-readiness-run-2026-12-15/raw/structures/{pdb}.cif; receptor_preparation.json"})
        blockers.extend(altloc_blockers[pdb])
        for residue in unresolved[pdb]:
            blockers.append({"code": "UNRESOLVED_REQUIRED_DEPOSITED_HEAVY_ATOMS", "pdb_id": pdb, "target": TARGETS[pdb]["target"], "chain": "A", "residue": f"{residue['resname']} A {residue['resseq']}", "role": residue["role"], "missing_heavy_atoms": residue["missing_heavy_atoms"], "effect": "target receptor is not docking eligible; paired acceptance fails closed", "forbidden_workaround": "homology/modelled heavy-atom repair", "evidence": f"analysis/bace-pair-readiness-run-2026-12-15/raw/structures/{pdb}.cif; receptor_preparation.json"})
    blockers.append({"code": "DIAGNOSTIC_TOOL_REPAIRED_DEPOSITED_FRAME", "pdb_id": "7D2V", "target": "BACE1", "tool_added_heavy_atom_count": diagnostic["tool_added_heavy_atom_count"], "flap_GLN73_rebuilt_atoms": [r["atom"] for r in diagnostic["tool_added_heavy_atoms"] if r["resname"] == "GLN" and r["resseq"] == "73"], "effect": "diagnostic PQR/PDB is not an accepted docking receptor; no Vina run was launched", "evidence": diagnostic["log"]})
    return blockers


def parse_pdbqt(path: Path) -> dict[str, Any]:
    lines = path.read_text(encoding="utf-8").splitlines()
    require(lines and all(lines), "PDBQT empty/truncated record")
    atoms, branches, root_serials = [], [], []
    stack, seen_atoms = [], set()
    root_active = root_seen = endroot_seen = torsdof_seen = False
    smiles, smiles_idx, h_parent, index_values = [], [], [], []
    for line_index, line in enumerate(lines):
        if line.startswith("REMARK SMILES IDX "):
            smiles_idx.extend(int(value) for value in line.split()[3:]); continue
        if line.startswith("REMARK SMILES "):
            smiles.append(line[len("REMARK SMILES "):]); continue
        if line.startswith("REMARK INDEX MAP "):
            index_values.extend(int(value) for value in line.split()[3:]); continue
        if line.startswith("REMARK H PARENT "):
            h_parent.extend(int(value) for value in line.split()[3:]); continue
        if line == "ROOT":
            require(not root_seen and not root_active and not stack, "PDBQT ROOT ordering invalid"); root_active = root_seen = True; continue
        if line == "ENDROOT":
            require(root_active and not stack, "PDBQT ENDROOT ordering invalid"); root_active, endroot_seen = False, True; continue
        if line.startswith("BRANCH "):
            require(endroot_seen and not root_active and len(line.split()) == 3, "PDBQT BRANCH ordering invalid")
            pair = [int(line.split()[1]), int(line.split()[2])]
            require(pair[0] in seen_atoms and pair[1] not in seen_atoms, "PDBQT BRANCH atom linkage invalid")
            branches.append(pair); stack.append(pair); continue
        if line.startswith("ENDBRANCH "):
            require(stack and [int(line.split()[1]), int(line.split()[2])] == stack[-1], "PDBQT ENDBRANCH ordering/linkage invalid"); stack.pop(); continue
        if line.startswith("TORSDOF "):
            require(line_index == len(lines) - 1 and line == "TORSDOF 3" and not stack and not root_active and endroot_seen and not torsdof_seen, "PDBQT TORSDOF/count invalid"); torsdof_seen = True; continue
        if line.startswith(("ATOM", "HETATM")):
            require((root_active or stack) and len(line) >= 54, "PDBQT bare ATOM or atom outside ROOT/BRANCH")
            serial = int(line[6:11]); require(serial == len(atoms) + 1 and serial not in seen_atoms, "PDBQT serial/reorder/duplicate invalid")
            atoms.append(line); seen_atoms.add(serial)
            if root_active:
                root_serials.append(serial)
            continue
        raise ValueError(f"PDBQT unsupported/truncated line: {line!r}")
    require(root_seen and endroot_seen and torsdof_seen and not root_active and not stack, "PDBQT incomplete topology")
    require(len(atoms) == 31 and root_serials == list(range(1, 8)) and branches == [[1, 8], [3, 21], [22, 25]], "PDBQT atom/ROOT/BRANCH topology invalid")
    require(len(smiles) == 1 and Chem.MolToInchiKey(Chem.MolFromSmiles(smiles[0])) == INCHIKEY, "embedded SMILES identity invalid")
    require(len(smiles_idx) == 56, "SMILES IDX count/truncation invalid")
    smiles_map = {smiles_idx[i]: smiles_idx[i + 1] for i in range(0, len(smiles_idx), 2)}
    require(len(smiles_map) == 28 and set(smiles_map) == set(range(1, 29)) and len(set(smiles_map.values())) == 28 and min(smiles_map.values()) >= 1 and max(smiles_map.values()) <= 31, "SMILES IDX duplicate/heavy-atom mapping invalid")
    require(len(index_values) == 62, "INDEX MAP count/truncation invalid")
    index_map = {index_values[i]: index_values[i + 1] for i in range(0, len(index_values), 2)}
    require(len(index_map) == 31 and set(index_map) == set(range(1, 29)) | {34, 35, 42} and set(index_map.values()) == set(range(1, 32)), "INDEX MAP duplicate/identity invalid")
    require(len(h_parent) == 6, "H PARENT count/truncation invalid")
    return {"atoms": atoms, "index_map": index_map, "smiles_map": smiles_map, "smiles": smiles[0], "h_parent": h_parent}


def default_mk_export() -> Path | None:
    sibling = Path(sys.executable).with_name("mk_export.py")
    if sibling.is_file():
        return sibling
    discovered = shutil.which("mk_export.py")
    return Path(discovered) if discovered else None


def compare_export_to_native(parsed: dict[str, Any], native: Chem.Mol, exported: Chem.Mol, label: str) -> None:
    """Validate SMILES/PDBQT/native graph and heavy/H coordinates by exact indices."""
    require(exported is not None and exported.GetNumConformers() == 1 and exported.GetNumAtoms() == 45 and exported.GetNumHeavyAtoms() == 28 and Chem.MolToInchiKey(Chem.RemoveHs(exported)) == INCHIKEY, f"{label} export atom count/identity invalid")
    embedded = Chem.MolFromSmiles(parsed["smiles"])
    require(embedded is not None and embedded.GetNumAtoms() == 28, f"{label} embedded SMILES heavy count invalid")
    native_heavy = Chem.RemoveHs(native)
    inverse_index = {pdbqt: input_index for input_index, pdbqt in parsed["index_map"].items()}
    smiles_to_native = {smiles: inverse_index[pdbqt] for smiles, pdbqt in parsed["smiles_map"].items()}
    require(set(smiles_to_native) == set(range(1, 29)), f"{label} SMILES-to-native map incomplete")
    for smiles_index, native_index in smiles_to_native.items():
        smiles_atom = embedded.GetAtomWithIdx(smiles_index - 1)
        native_atom = native_heavy.GetAtomWithIdx(native_index - 1)
        require(smiles_atom.GetAtomicNum() == native_atom.GetAtomicNum() and smiles_atom.GetIsAromatic() == native_atom.GetIsAromatic() and smiles_atom.GetFormalCharge() == native_atom.GetFormalCharge(), f"{label} SMILES/native atom chemical mismatch at {smiles_index}")
        exported_atom = exported.GetAtomWithIdx(smiles_index - 1)
        require(exported_atom.GetAtomicNum() == native_atom.GetAtomicNum(), f"{label} export/native element mismatch at {smiles_index}")
        expected = list(native_heavy.GetConformer().GetAtomPosition(native_index - 1))
        actual = list(exported.GetConformer().GetAtomPosition(smiles_index - 1))
        require(distance(expected, actual) < 1e-4, f"{label} export native heavy-coordinate mismatch at {smiles_index}")
    require(embedded.GetNumBonds() == native_heavy.GetNumBonds(), f"{label} SMILES/native bond count mismatch")
    for bond in embedded.GetBonds():
        begin = smiles_to_native[bond.GetBeginAtomIdx() + 1]
        end = smiles_to_native[bond.GetEndAtomIdx() + 1]
        native_bond = native_heavy.GetBondBetweenAtoms(begin - 1, end - 1)
        require(native_bond is not None and native_bond.GetBondTypeAsDouble() == bond.GetBondTypeAsDouble(), f"{label} SMILES/native bond mapping mismatch at {bond.GetBeginAtomIdx() + 1}/{bond.GetEndAtomIdx() + 1}")
    used_export_h = set()
    for parent_smiles, pdbqt_hydrogen in zip(parsed["h_parent"][0::2], parsed["h_parent"][1::2]):
        native_h_index = inverse_index[pdbqt_hydrogen]
        native_h = native.GetAtomWithIdx(native_h_index - 1)
        require(native_h.GetAtomicNum() == 1, f"{label} H PARENT does not map to native H at {native_h_index}")
        native_parents = [neighbor.GetIdx() + 1 for neighbor in native_h.GetNeighbors() if neighbor.GetAtomicNum() > 1]
        require(len(native_parents) == 1 and parsed["smiles_map"][parent_smiles] == parsed["index_map"][native_parents[0]], f"{label} H PARENT chemical parent mismatch at {parent_smiles}/{pdbqt_hydrogen}")
        parent_atom = exported.GetAtomWithIdx(parent_smiles - 1)
        candidates = [neighbor.GetIdx() for neighbor in parent_atom.GetNeighbors() if neighbor.GetAtomicNum() == 1 and neighbor.GetIdx() not in used_export_h]
        require(candidates, f"{label} exported H missing for parent {parent_smiles}")
        exported_h_index = candidates[0]
        used_export_h.add(exported_h_index)
        expected = list(native.GetConformer().GetAtomPosition(native_h_index - 1))
        actual = list(exported.GetConformer().GetAtomPosition(exported_h_index))
        require(max(abs(a - b) for a, b in zip(expected, actual)) < 5.1e-4, f"{label} export native polar-H coordinate mismatch at {native_h_index}")


def compare_fresh_to_retained(fresh: Chem.Mol, retained: Chem.Mol) -> None:
    require(fresh.GetNumAtoms() == retained.GetNumAtoms() == 45 and fresh.GetNumBonds() == retained.GetNumBonds(), "fresh/retained export atom or bond count mismatch")
    for index in range(45):
        left, right = fresh.GetAtomWithIdx(index), retained.GetAtomWithIdx(index)
        require(left.GetAtomicNum() == right.GetAtomicNum() and left.GetIsAromatic() == right.GetIsAromatic() and left.GetFormalCharge() == right.GetFormalCharge() and left.GetIsotope() == right.GetIsotope() and left.GetChiralTag() == right.GetChiralTag(), f"fresh/retained atom order/element/stereo mismatch at {index + 1}")
        require(distance(list(fresh.GetConformer().GetAtomPosition(index)), list(retained.GetConformer().GetAtomPosition(index))) < 1e-6, f"fresh/retained coordinate mismatch at {index + 1}")
    for index in range(fresh.GetNumBonds()):
        left, right = fresh.GetBondWithIdx(index), retained.GetBondWithIdx(index)
        require((left.GetBeginAtomIdx(), left.GetEndAtomIdx(), left.GetBondType(), left.GetStereo()) == (right.GetBeginAtomIdx(), right.GetEndAtomIdx(), right.GetBondType(), right.GetStereo()), f"fresh/retained bond order/stereo mismatch at {index + 1}")
    require(Chem.MolToSmiles(fresh, isomericSmiles=True) == Chem.MolToSmiles(retained, isomericSmiles=True), "fresh/retained isomeric SMILES mismatch")


def fresh_export_and_validate(pdbqt: Path, parsed: dict[str, Any], native: Chem.Mol, retained: Chem.Mol, mk_export: Path) -> None:
    require(mk_export.is_file(), f"fresh Meeko exporter not found: {mk_export}")
    with tempfile.TemporaryDirectory(prefix="bace-wave12-fresh-export-") as temporary:
        fresh_path = Path(temporary) / "fresh_roundtrip.sdf"
        completed = subprocess.run([str(mk_export), str(pdbqt), "-s", str(fresh_path)], capture_output=True, text=True, timeout=60, check=False)
        require(completed.returncode == 0 and fresh_path.is_file(), f"fresh mk_export failed: {completed.stdout}{completed.stderr}")
        fresh = Chem.MolFromMolFile(str(fresh_path), removeHs=False, sanitize=True)
        require(fresh is not None, "fresh exported SDF parse failed")
        compare_export_to_native(parsed, native, fresh, "fresh")
        compare_fresh_to_retained(fresh, retained)


def validate_ligand(dossier: Path, record: dict[str, Any], mk_export: Path) -> dict[str, Any]:
    hydrogenated = Chem.MolFromMolFile(str(dossier / record["hydrogenated_sdf"]), removeHs=False, sanitize=True)
    exported = Chem.MolFromMolFile(str(dossier / record["roundtrip_sdf"]), removeHs=False, sanitize=True)
    require(hydrogenated is not None and hydrogenated.GetNumAtoms() == 45 and hydrogenated.GetNumHeavyAtoms() == 28 and Chem.MolToInchiKey(Chem.RemoveHs(hydrogenated)) == INCHIKEY, "hydrogenated identity/count invalid")
    parsed = parse_pdbqt(dossier / record["pdbqt"])
    atom_lines, index_map = parsed["atoms"], parsed["index_map"]
    fresh_export_and_validate(dossier / record["pdbqt"], parsed, hydrogenated, exported, mk_export)
    for input_index, pdbqt_index in index_map.items():
        input_atom = hydrogenated.GetAtomWithIdx(input_index - 1)
        line = atom_lines[pdbqt_index - 1]
        symbol = input_atom.GetSymbol()
        aromatic_nitrogen = symbol == "N" and (input_atom.GetIsAromatic() or (input_atom.IsInRing() and any(bond.GetBondTypeAsDouble() == 2.0 and bond.IsInRing() for bond in input_atom.GetBonds())))
        expected_type = {"O": "OA", "F": "F", "S": "S", "H": "HD"}.get(symbol, "A" if symbol == "C" and input_atom.GetIsAromatic() else "C" if symbol == "C" else "NA" if aromatic_nitrogen else "N")
        require(line.split()[-1] == expected_type and line[12:16].strip()[0].upper() == symbol.upper(), f"PDBQT input-index atom type mismatch at {input_index}")
        expected = list(hydrogenated.GetConformer().GetAtomPosition(input_index - 1)); actual = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
        valid = distance(expected, actual) < 1e-4 if input_atom.GetSymbol() != "H" else max(abs(a - b) for a, b in zip(expected, actual)) < 5.1e-4
        require(valid, f"PDBQT input-index coordinate mismatch at {input_index}")
    require(sum(line[12:16].strip()[0].upper() != "H" for line in atom_lines) == 28 and sum(line[12:16].strip()[0].upper() == "H" for line in atom_lines) == 3, "PDBQT heavy/hydrogen counts invalid")
    compare_export_to_native(parsed, hydrogenated, exported, "retained")
    return {"input_index_map_count": 31, "pdbqt_atom_count": 31, "native_heavy_atom_count": 28, "polar_hydrogen_atom_count": 3, "branch_count": 3, "torsdof": 3, "embedded_smiles_valid": True, "embedded_smiles_index_map_valid": True, "embedded_smiles_chemical_mapping_valid": True, "h_parent_chemical_mapping_valid": True, "input_index_atom_types_valid": True, "input_index_coordinates_valid": True, "export_atom_count": 45, "export_inchikey_valid": True, "export_atom_order_elements_stereo_valid": True, "export_heavy_coordinate_mapping_valid": True, "export_polar_h_coordinate_mapping_valid": True, "fresh_export_invoked": True, "fresh_export_matches_retained": True}


def parse_pdb_or_pqr(path: Path, pqr: bool = False) -> list[dict[str, Any]]:
    atoms = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        parts = line.split()
        require(len(parts) >= 11, f"truncated diagnostic atom record: {path.name}")
        atom = {"serial": int(parts[1]), "chain": parts[4], "resname": parts[3], "resseq": parts[5], "atom": parts[2], "xyz": [float(parts[6]), float(parts[7]), float(parts[8])], "charge": float(parts[9]) if pqr else float(parts[9])}
        require(math.isfinite(atom["charge"]), f"nonfinite diagnostic occupancy/charge: {path.name}")
        atoms.append(atom)
    require(atoms and len({a["serial"] for a in atoms}) == len(atoms), f"diagnostic structure empty/duplicate serial: {path.name}")
    keys = [(a["chain"], a["resname"], a["resseq"], a["atom"]) for a in atoms]
    require(len(keys) == len(set(keys)), f"diagnostic structure duplicate atom keys: {path.name}")
    return atoms


def verify_diagnostic_structure(dossier: Path, diagnostic: dict[str, Any], raw_atoms: list[dict[str, Any]]) -> None:
    input_atoms = parse_pdb_or_pqr(dossier / diagnostic["input_pdb"])
    output_atoms = parse_pdb_or_pqr(dossier / diagnostic["pdb_output"])
    pqr_atoms = parse_pdb_or_pqr(dossier / diagnostic["pqr"], pqr=True)
    input_map = {(a["chain"], a["resname"], a["resseq"], a["atom"]): a for a in input_atoms}
    output_map = {(a["chain"], a["resname"], a["resseq"], a["atom"]): a for a in output_atoms}
    pqr_map = {(a["chain"], a["resname"], a["resseq"], a["atom"]): a for a in pqr_atoms}
    expected_input = {(a["chain"], a["resname"], a["resseq"], a["atom"]) for a in raw_atoms if a["chain"] == "A" and (a["resname"] in HEAVY or a["resname"] == "HOH") and a["altloc"] in {"", "A"} and a["occupancy"] > 0}
    require(set(input_map) == expected_input, "diagnostic input deposited atom selection/occupancy drift")
    require(set(output_map) == set(pqr_map), "diagnostic PDB/PQR atom inventory drift")
    for key in output_map:
        require(max(abs(a - b) for a, b in zip(output_map[key]["xyz"], pqr_map[key]["xyz"])) < 1e-6, f"diagnostic PDB/PQR coordinate drift: {key}")
    require(set(input_map).issubset(output_map), "diagnostic output lost deposited atoms")
    for key in input_map:
        require(max(abs(a - b) for a, b in zip(input_map[key]["xyz"], output_map[key]["xyz"])) < 1e-6, f"diagnostic output moved deposited atom: {key}")
    expected_added = set()
    for resname, resseq in {(a["resname"], a["resseq"]) for a in raw_atoms if a["chain"] == "A" and a["resname"] in HEAVY}:
        observed = {a["atom"] for a in raw_atoms if a["chain"] == "A" and a["resname"] == resname and a["resseq"] == resseq and a["altloc"] in {"", "A"} and a["occupancy"] > 0 and a["element"] != "H"}
        expected_added.update(("A", resname, resseq, atom) for atom in HEAVY[resname] - observed)
    expected_added.add(("A", "ASN", "385", "OXT"))
    unexpected_heavy = {key for key in output_map if key not in input_map and not key[3].startswith("H")}
    require(unexpected_heavy == expected_added and len(expected_added) == 53, "diagnostic structural added-heavy-atom inventory drift")
    require(sum(key[1] == "HOH" and key[3] == "O" for key in output_map) == 231, "diagnostic water atom inventory drift")
    log_text = (dossier / diagnostic["log"]).read_text(encoding="utf-8")
    log_added = [{"atom": match.group(1), "resname": match.group(2), "resseq": match.group(3)} for match in re.finditer(r"Added atom (\S+) to residue (\S+) A (\S+) at coordinates", log_text)]
    require(log_added == diagnostic["tool_added_heavy_atoms"] and len(log_added) == 53, "diagnostic repair log/record drift")


def verify_dossier(dossier: Path = DEFAULT_DOSSIER, repo_root: Path = REPO_ROOT, expected_receipt_sha256: str | None = None, mk_export: Path | None = None) -> dict[str, Any]:
    resolved_mk_export = mk_export or default_mk_export()
    require(resolved_mk_export is not None and resolved_mk_export.is_file(), "fresh Meeko mk_export.py is required for verification")
    dossier = dossier.resolve()
    receipt_path = dossier / "receipt.json"
    receipt_sha = sha(receipt_path)
    if expected_receipt_sha256 is not None:
        require(valid_hash(expected_receipt_sha256), "expected receipt SHA-256 must be 64 lowercase hexadecimal characters")
        require(receipt_sha == expected_receipt_sha256, "receipt SHA-256 mismatch")
    receipt = load_schema(receipt_path, "receipt.json")
    require(receipt["base_commit"] == BASE_COMMIT and receipt["branch"] == BRANCH and receipt["status"] == "blocked_before_docking" and receipt["docking_executed"] is False and receipt["run_count"] == 0 and receipt["planned_run_count"] == 80, "receipt execution/count drift")
    require(receipt["native_ligand"] == {"name": "verubecestat", "ccd_id": "66F", "isomeric_inchikey": INCHIKEY}, "receipt native ligand drift")
    require(receipt["acceptance_passed"] is False and receipt["candidate_promotion_allowed"] is False and receipt["mechanism_pair_docking_allowed"] is False, "unsupported acceptance/promotion claim")
    require(receipt["unified_wave_accounting"] == {"additive_structural_redocking_receipt": True, "included_in_unified_numerical_wave_count": False, "existing_unified_counts_expected": {"runs": 14, "outputs": 85, "tracked_input_pins": 21}, "unified_wave_receipt_counts_modified": False}, "unified additive accounting drift")
    require(set(receipt["claim_flags"]) == {"docking_score_claim", "rmsd_claim", "affinity_claim", "bace_selectivity_claim", "pmel_claim", "pigmentation_claim", "iris_claim", "safety_claim", "oral_activity_claim", "dose_or_regimen_claim", "human_or_animal_use_claim", "clinical_claim", "owner_approved_rmsd_threshold"} and not any(receipt["claim_flags"].values()), "claim flags drift")
    actual_files = {p.relative_to(dossier).as_posix() for p in dossier.rglob("*") if p.is_file() and p.name != "receipt.json"}
    actual_dirs = {p.relative_to(dossier).as_posix() for p in dossier.rglob("*") if p.is_dir()}
    require(text_sha("\n".join(sorted(actual_files))) == EXPECTED_FILE_SET_SHA256 and text_sha("\n".join(sorted(actual_dirs))) == EXPECTED_DIRECTORY_SET_SHA256, "verifier-owned file/directory pins drift")
    require(receipt["expected_file_inventory"] == sorted(actual_files) and set(receipt["outputs"]) == actual_files, "receipt file inventory drift")
    for relative, expected in receipt["outputs"].items():
        path = (dossier / relative).resolve()
        require(relative and not relative.startswith("/") and ".." not in Path(relative).parts and path.is_relative_to(dossier) and path.is_file() and path.stat().st_size > 0 and expected == meta(path), f"missing/empty/hash-drift output: {relative}")
    for relative in SCHEMAS:
        if relative != "receipt.json":
            load_schema(dossier / relative, relative)
    require(set(receipt["analysis_sources"]) == SOURCE_SCRIPTS, "analysis source set drift")
    for relative, digest in receipt["analysis_sources"].items():
        path = (repo_root / relative).resolve()
        require(path.is_file() and valid_hash(digest) and sha(path) == digest, f"analysis source hash drift: {relative}")
    require(sha(dossier / "VERUBECESTAT_REDOCKING.md") == EXPECTED_REPORT_SHA256, "verifier-owned exact report hash drift")
    commands = load_schema(dossier / "provenance" / "commands.json", "provenance/commands.json")
    require(commands["mutation_test_pin_policy"] == "in-process no-pin verification is only for temporary mutation tests; production CLI requires --receipt-sha256" and commands["external_ci_trust_root"] == "external workflow + commit, not a receipt hash embedded in receipt-hashed test source" and commands["standalone_verifier_pinned"] == ".github/workflows/bace-verubecestat-redocking.yml contains the final literal release receipt SHA-256" and "--receipt-sha256 <release-receipt-sha256>" in commands["standalone_verifier"], "command/pin policy drift")
    execution = load_strict(dossier / "provenance" / "scientific-driver-execution.log")
    require(execution == {"actual_runs": 0, "docking_executed": False, "native_ligand_pdbqt_validated": ["7D2V", "7D5B"], "planned_runs": 80, "status": "blocked_before_docking"}, "scientific-driver execution semantics drift")

    environment = load_schema(dossier / "provenance" / "environment.json", "provenance/environment.json")
    require(environment["primary_tools"] == {"AutoDock Vina": "1.2.7", "Meeko": "0.8.0", "RDKit": "2026.09.3", "PDB2PQR": "3.8.0", "Gemmi": "0.7.5", "ProDy": "2.6.1", "SciPy": "1.18.1"} and environment["docking_engine_executed"] is False and environment["network_credentials_used"] is False and environment["global_services_installed"] is False, "environment tool/service claims drift")
    require(all(set(row) == {"name", "version"} for row in environment["installed_packages"]), "installed package row keys drift")
    require(load_schema(dossier / "provenance" / "packages.json", "provenance/packages.json")["packages"] == environment["installed_packages"], "package/environment provenance mismatch")
    package_versions = {row["name"].lower(): row["version"] for row in environment["installed_packages"]}
    for name, version in {"vina": "1.2.7", "meeko": "0.8.0", "rdkit": "2026.9.3", "pdb2pqr": "3.8.0", "gemmi": "0.7.5", "prody": "2.6.1", "scipy": "1.18.1"}.items():
        require(package_versions.get(name) == version, f"installed package pin drift: {name}")
    wheels = load_schema(dossier / "provenance" / "tool-wheel-hashes.json", "provenance/tool-wheel-hashes.json")["wheels"]
    require(len(wheels) == 7 and {row["filename"].split("-")[0] for row in wheels} == {"vina", "meeko", "rdkit", "gemmi", "pdb2pqr", "prody", "scipy"} and all(set(row) == {"filename", "bytes", "sha256"} and type(row["bytes"]) is int and row["bytes"] > 0 and valid_hash(row["sha256"]) for row in wheels), "wheel hash records drift")
    for required_log in ["tool-install-unpinned.log", "rdkit-install-unpinned.log", "receptor-dependencies-install-unpinned.log", "pdb2pqr-install-unpinned.log", "pinned-wheel-download.log", "vina-python-api.txt", "mk_prepare_receptor-help.txt", "mk_prepare_ligand-help.txt", "mk_export-help.txt"]:
        require(len((dossier / "provenance" / required_log).read_text(encoding="utf-8")) > 20, f"truncated tool provenance: {required_log}")
    require("(sf_name='vina', cpu=0, seed=0" in (dossier / "provenance" / "vina-python-api.txt").read_text(), "Vina interface evidence missing")

    manifest = load_schema(dossier / "run_manifest.json", "run_manifest.json")
    require(manifest["base_commit"] == BASE_COMMIT and manifest["branch"] == BRANCH and manifest["scope"] == {"ligand_name": "verubecestat", "ccd_id": "66F", "isomeric_inchikey": INCHIKEY, "targets": {"BACE1": "7D2V", "BACE2": "7D5B"}, "other_ligands_docked": False, "candidate_promotion_allowed": False}, "manifest identity/scope drift")
    require(manifest["status"] == "blocked_before_docking" and manifest["docking_executed"] is False and [manifest[k] for k in ["run_count", "completed_run_count", "failed_run_count", "retained_mode_count"]] == [0, 0, 0, 0], "unsupported execution/counts")
    require(manifest["planned_run_count"] == 80 and len(manifest["planned_runs"]) == 80, "planned run matrix count drift")
    require(manifest["settings"] == {"seeds": SEEDS, "exhaustiveness": 32, "num_modes": 40, "cpu_per_run": 1, "min_rmsd": 1.0, "energy_range_angstrom_note": "Vina energy_range is kcal/mol, not an RMSD setting; default 3.0 would be used only if execution were eligible", "all_modes_retained_required": True}, "seeds/settings drift")
    expected_runs = []
    for pdb in TARGETS:
        for protonation in expected_protonation(pdb):
            for water in ["deposited_water_retention", "target_defined_displacement_sensitivity"]:
                for seed in SEEDS:
                    expected_runs.append({"pdb_id": pdb, "target": TARGETS[pdb]["target"], "protonation_variant": protonation["variant"], "water_variant": water, "seed": seed, "status": "not_run_preparation_gate_failed"})
    require(manifest["planned_runs"] == expected_runs, "planned run matrix drift")
    require(manifest["rmsd"] == {"computed": False, "values": [], "reference_substitution_allowed": False, "alignment_allowed": False} and manifest["results"] == {"scores": [], "contacts_recovered": [], "passing_modes": []} and manifest["acceptance"]["owner_approved"] is False and manifest["acceptance"]["passed"] is False and manifest["next_scope_permitted"] is False, "RMSD/results/acceptance drift")
    no_runs = load_schema(dossier / "raw_outputs" / "no_docking_runs.json", "raw_outputs/no_docking_runs.json")
    require(no_runs["docking_executed"] is False and no_runs["run_count"] == 0 and no_runs["modes"] == no_runs["scores"] == no_runs["rmsd_values"] == [] and no_runs["reason"] == "7D2V A157-168 internal chain gap; 7D5B A176-182/A286-287/A323-329 internal chain gaps; 7D5B ILE134/THR245 equal-occupancy native-contact A/B altlocs unresolved; 7D2V LYS9/GLN73 and 7D5B ARG28/LYS86/GLN89 missing heavy atoms; diagnostic repair not accepted; wave stops before paired docking", "raw no-run declaration/reason drift")
    native = load_schema(dossier / "native_contacts.json", "native_contacts.json")
    boxes = load_schema(dossier / "box_definitions.json", "box_definitions.json")
    receptor = load_schema(dossier / "receptor_preparation.json", "receptor_preparation.json")
    ligand_records = load_schema(dossier / "ligand_preparation.json", "ligand_preparation.json")
    blockers_document = load_schema(dossier / "blockers.json", "blockers.json")
    require(blockers_document["acceptance_passed"] is False and manifest["blockers"] == blockers_document["blockers"] and no_runs["blocker_codes"] == [b["code"] for b in blockers_document["blockers"]], "manifest/no-run blocker lists differ")

    atoms_by_target, missing_by_target, altloc_blockers, unresolved_by_target = {}, {}, {}, {}
    for pdb, spec in TARGETS.items():
        atoms, missing = atoms_for(pdb)
        atoms_by_target[pdb], missing_by_target[pdb] = atoms, missing
        ligand = native_ligand(atoms, pdb)
        require(sha(SOURCE / "raw" / "structures" / f"{pdb}.cif") == spec["raw_sha256"] and sha(SOURCE / "reference-poses" / f"{pdb}_66F.sdf") == spec["pose_sha256"] and coordinate_digest(ligand) == spec["coordinate_sha256"], f"{pdb}: source identity/coordinates drift")
        pose = Chem.MolFromMolFile(str(SOURCE / "reference-poses" / f"{pdb}_66F.sdf"), removeHs=False, sanitize=True)
        require(pose is not None and pose.GetNumConformers() == 1 and pose.GetNumAtoms() == 28 and Chem.MolToInchiKey(pose) == INCHIKEY, f"{pdb}: reference identity/conformer drift")
        for index, atom in enumerate(ligand):
            require(max(abs(a - b) for a, b in zip(list(pose.GetConformer().GetAtomPosition(index)), atom["xyz"])) < 1e-9, f"{pdb}: reference frame substitution")
        require(receipt["structure_identity_pins"][pdb] == {"raw_mmcif_sha256": spec["raw_sha256"], "reference_pose_sha256": spec["pose_sha256"], "native_coordinate_sha256": spec["coordinate_sha256"]}, f"{pdb}: receipt identity pins drift")
        states = sorted({a["altloc"] for a in atoms if a["chain"] == "A" and a["resname"] in HEAVY and a["altloc"]})
        contact_sets = {state: contact_pairs(atoms, pdb, state)[0] for state in states} if states else {"blank": contact_pairs(atoms, pdb, None)[0]}
        contact_keys = set().union(*(contact_pairs(atoms, pdb, state)[1] for state in states)) if states else contact_pairs(atoms, pdb, None)[1]
        expected_catalytic = catalytic_pairs(atoms, pdb)
        target_native = native["targets"][pdb]
        require_keys(target_native, {"target", "coordinate_frame", "native_coordinate_sha256", "contact_definition_cutoff_angstrom", "native_contact_sets", "shared_blank_altloc_atoms_included_in_each_state", "required_catalytic_contacts", "rmsd_contract"}, f"native target {pdb}")
        require(target_native["native_contact_sets"] == contact_sets and target_native["required_catalytic_contacts"] == expected_catalytic and target_native["shared_blank_altloc_atoms_included_in_each_state"] is True, f"{pdb}: complete A/B native-contact inventory drift")
        contact_report = load_schema(dossier / "native-contact-reports" / f"{pdb}-native-contact-report.json", f"native-contact-reports/{pdb}-native-contact-report.json")
        require(contact_report["pdb_id"] == pdb and contact_report["target"] == spec["target"] and contact_report["native_contact_sets"] == contact_sets and contact_report["required_catalytic_contacts"] == expected_catalytic, f"{pdb}: native-contact report drift")
        if pdb == "7D5B":
            require(set(contact_sets) == {"A", "B"} and contact_sets["A"] != contact_sets["B"], "7D5B separate A/B contact inventories missing")
        altloc_audit, alt_blockers = expected_altloc_audit(atoms, contact_keys)
        altloc_blockers[pdb] = alt_blockers
        unresolved = expected_unresolved(atoms, pdb)
        unresolved_by_target[pdb] = unresolved
        record = receptor["targets"][pdb]
        require_keys(record, {"target", "chain", "construct", "raw_mmcif", "raw_mmcif_sha256", "missing_residues_from_deposit", "chain_gap_audit", "altloc_audit", "required_residue_audit", "xaperone_audit", "water_summary", "waters", "protonation_variants", "water_variants", "diagnostic_attempt", "status", "accepted_receptor_pdbqt", "docking_run_count"}, f"receptor target {pdb}")
        require(record["target"] == spec["target"] and record["chain"] == "A" and record["raw_mmcif_sha256"] == spec["raw_sha256"] and record["missing_residues_from_deposit"] == missing and record["chain_gap_audit"] == CHAIN_GAPS[pdb] and record["altloc_audit"] == altloc_audit and record["required_residue_audit"]["unresolved"] == unresolved and unresolved, f"{pdb}: receptor gap/altloc/completeness audit drift")
        require(record["required_residue_audit"]["declared_required_residue_names"] == {str(k): v for k, v in sorted(REQUIRED_NAMES[pdb].items())} and record["required_residue_audit"]["loop_residue_numbers"] == spec["loop"] and record["required_residue_audit"]["flap_residue_numbers"] == spec["flap"], f"{pdb}: declared required sequence ranges drift")
        require(record["protonation_variants"] == expected_protonation(pdb), f"{pdb}: protonation variants drift")
        waters = expected_waters(atoms, pdb)
        require(record["waters"] == waters and record["water_summary"] == {"chain_A_total": len(waters), "retention_variant_retained": len(waters), "displacement_variant_displaced": sum(w["displacement_variant"] == "displaced" for w in waters), "displacement_cutoff_angstrom": 5.0}, f"{pdb}: unique water inventory drift")
        retention, displacement = record["water_variants"]
        require(retention["retained_water_ids"] == [w["water_id"] for w in waters] and retention["displaced_water_ids"] == [] and displacement["displaced_water_ids"] == [w["water_id"] for w in waters if w["displacement_variant"] == "displaced"] and displacement["retained_water_ids"] == [w["water_id"] for w in waters if w["displacement_variant"] == "retained"], f"{pdb}: water variant IDs drift")
        require(record["accepted_receptor_pdbqt"] is None and record["docking_run_count"] == 0, f"{pdb}: unsupported receptor readiness")
        xaperone = record["xaperone_audit"]
        raw_xaperone_residues = {f"D:{a['resname']}:{a['resseq']}" for a in atoms if a["chain"] == "D" and a["resname"] in HEAVY}
        raw_xaperone_water_keys = [water_key(a) for a in atoms if a["chain"] == "D" and a["resname"] == "HOH" and a["atom"] == "O"]
        require(len(raw_xaperone_water_keys) == len(set(raw_xaperone_water_keys)), f"{pdb}: duplicate Xaperone-chain water records")
        require(xaperone["polymer_residue_count"] == len(raw_xaperone_residues) and xaperone["chain_D_water_count"] == len(raw_xaperone_water_keys), f"{pdb}: independent Xaperone raw-count drift")
        if pdb == "7D5B":
            require(xaperone["present"] is True and xaperone["chain"] == "D" and len(raw_xaperone_residues) == 112 and len(raw_xaperone_water_keys) == 180, "Xaperone counts drift")
        else:
            require(xaperone["present"] is False and not raw_xaperone_residues and not raw_xaperone_water_keys, "7D2V unexpected Xaperone")
        center = [sum(a["xyz"][axis] for a in ligand) / 28 for axis in range(3)]
        require_keys(boxes["targets"][pdb], {"target", "center_angstrom", "size_angstrom", "rule", "native_coordinate_sha256"}, f"box target {pdb}")
        require(boxes["targets"][pdb]["size_angstrom"] == [26.0, 26.0, 26.0] and max(abs(a - b) for a, b in zip(boxes["targets"][pdb]["center_angstrom"], center)) < 1e-9, f"{pdb}: box center/size drift")
        ligand_record = ligand_records["targets"][pdb]
        require_keys(ligand_record, {"pdb_id", "ligand_name", "ccd_id", "isomeric_inchikey", "source_sdf", "source_sdf_sha256", "native_coordinate_sha256", "input_conformer_count", "heavy_atom_coordinates_preserved", "coordinate_frame_preserved", "hydrogenated_sdf", "hydrogenated_sdf_sha256", "pdbqt", "pdbqt_sha256", "roundtrip_sdf", "roundtrip_sdf_sha256", "pdbqt_validation", "flexible_sampling", "log", "status"}, f"ligand target {pdb}")
        require(ligand_record["status"] == "diagnostic_roundtrip_validated_not_docked" and ligand_record["isomeric_inchikey"] == INCHIKEY and ligand_record["native_coordinate_sha256"] == spec["coordinate_sha256"] and ligand_record["input_conformer_count"] == 1, f"{pdb}: ligand identity/status drift")
        require(ligand_record["pdbqt_validation"] == validate_ligand(dossier, ligand_record, resolved_mk_export), f"{pdb}: PDBQT validation record drift")
        preparation_log = (dossier / ligand_record["log"]).read_text(encoding="utf-8")
        require("RETURN_CODE: 0" in preparation_log and "EXPORT_RETURN_CODE: 0" in preparation_log, f"{pdb}: ligand preparation/export log missing")

    diagnostic = receptor["targets"]["7D2V"]["diagnostic_attempt"]
    require_keys(diagnostic, {"input_pdb", "input_sha256", "altloc_selection", "zero_occupancy_input_atoms", "zero_occupancy_rewritten_docking_eligible", "xaperone_included", "nonwater_heteroatoms_included", "variant", "tool", "return_code", "pqr", "pqr_sha256", "pdb_output", "log", "tool_added_heavy_atoms", "tool_added_heavy_atom_count", "accepted_for_docking", "acceptance_blocker", "receptor_pdbqt_created", "docking_attempted_with_this_receptor"}, "diagnostic attempt")
    require(diagnostic["accepted_for_docking"] is False and diagnostic["receptor_pdbqt_created"] is False and diagnostic["docking_attempted_with_this_receptor"] is False and diagnostic["tool_added_heavy_atom_count"] == 53 and diagnostic["zero_occupancy_input_atoms"] == [] and diagnostic["zero_occupancy_rewritten_docking_eligible"] is False, "diagnostic receptor eligibility drift")
    require([r["atom"] for r in diagnostic["tool_added_heavy_atoms"] if r["resname"] == "GLN" and r["resseq"] == "73"] == ["CB", "CG", "CD", "OE1", "NE2"], "GLN73 repair evidence drift")
    verify_diagnostic_structure(dossier, diagnostic, atoms_by_target["7D2V"])
    require(receptor["targets"]["7D5B"]["diagnostic_attempt"] is None, "BACE2 diagnostic unexpectedly advanced")
    expected = expected_blockers(atoms_by_target, missing_by_target, altloc_blockers, unresolved_by_target, diagnostic)
    require(blockers_document["blockers"] == expected and manifest["blockers"] == expected, "independently derived exact blocker list/order drift")
    return {"ok": True, "receipt_sha256": receipt_sha, "status": "blocked_before_docking", "docking_executed": False, "planned_runs": 80, "actual_runs": 0, "native_targets_verified": 2, "blockers_verified": len(expected), "files_verified": len(receipt["outputs"]) + 1, "candidate_promotion_allowed": False}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dossier", type=Path, default=DEFAULT_DOSSIER)
    parser.add_argument("--receipt-sha256", required=True)
    parser.add_argument("--mk-export", type=Path, help="Meeko 0.8.0 exporter; defaults to the active Python environment")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()
    print(json.dumps(verify_dossier(args.dossier, expected_receipt_sha256=args.receipt_sha256, mk_export=args.mk_export), indent=2))


if __name__ == "__main__":
    main()
