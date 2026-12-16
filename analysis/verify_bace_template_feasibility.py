#!/usr/bin/env python3
"""Independent offline verifier for the Wave 14 template-feasibility dossier.

This module does not import the generator. It reparses all 11 raw mmCIF files,
recomputes full-construct mappings, per-altloc heavy-atom completeness, quality
and context records, checks historical state references and exact zero-run
semantics, and requires an external receipt SHA-256 on the production CLI.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import shlex
import subprocess
import sys
from functools import lru_cache
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_DOSSIER = REPO_ROOT / "analysis" / "bace-template-feasibility-run-2026-12-16"
SOURCE = REPO_ROOT / "analysis" / "bace-pair-readiness-run-2026-12-15"
WAVE12 = REPO_ROOT / "analysis" / "bace-verubecestat-redocking-run-2026-12-15"
WAVE13 = REPO_ROOT / "analysis" / "bace-receptor-state-policy-run-2026-12-16"
BASE_COMMIT = "f68014fdb2caa2c36f64ee506a319239859e3f7f"
BRANCH = "wave14-template-feasibility-2026-12-16"  # SECRETS-GUARD-IGNORE: public wave branch label
WAVE13_MANIFEST_SHA256 = "ebee50c05ae8a4a3cc28970372daf2d0d46e07bf8754aa19270b857937c0a43c"
WAVE13_RECEIPT_SHA256 = "c6c8476d725a6a58759f976311bcb72aec8d847411cc7889e7eb656ad9cad2fe"
EXPECTED_REPORT_SHA256 = "688d3e0ba153e21338dc4de742fbaef7ccf7e2385433aca3cd0228404f71d394"
EXPECTED_FILE_SET_SHA256 = "ad0a60052daffa330f0bbc2cd63224a52ac0ddc5e06d265fe2ce63d787a9e685"
EXPECTED_DIRECTORY_SET_SHA256 = "d0febbfbd8fde0ee05735a6fda5407d08adb8e805d1b27a4a8b41c396125cd1e"
EXPECTED_ROOT_WAVE14_SECTION_SHA256 = "83ceff7878811923f17b88b71778b3975fd36f7d1247dd2772052def12671c82"
EXPECTED_ANALYSIS_WAVE14_SECTION_SHA256 = "691b9091f63c371bf4746e27c3b3da5db76d74cdad0b9f293e510cb7e35d7c41"
SEEDS = [20261215, 20261216, 20261217, 20261218]
MODELING_SEEDS = [20261219, 20261220, 20261221]
HIGH_B = 80.0
HEX64 = re.compile(r"^[0-9a-f]{64}$")
PDBS = ["7D2V", "7D5A", "7F1D", "7B1Q", "6JSN", "6PZ4", "6EQM", "7D5B", "6JSZ", "7D5U", "7F1G"]
BACE1 = PDBS[:7]
BACE2 = PDBS[7:]
TARGET_OF = {pdb: "BACE1" for pdb in BACE1} | {pdb: "BACE2" for pdb in BACE2}
UNIPROT = {"BACE1": "P56817", "BACE2": "Q9Y5Z0"}
RAW_SHA256 = {
    "7D2V": "2ae0b06b2f2f787eb5e6e1c1daea7b858e239c47c68c5179e345d6b17ae9735c", "7D5A": "44dc5b3c991c71b96056eef2083df145a608bd14b1a3c96734ae37bcdd4cb8ce",
    "7F1D": "1f7fa29e943b88208e07cb007adfddbacf720ce8c6b060f92b99be6e06be719a", "7B1Q": "59d823c56b7e021ced8fed2f9ad6161fb5dd96158b1f28770ea17d385439ff2b",
    "6JSN": "a341a3df30aa3448b5b2ecc377d70a2e25c042e9a58c959e996bdd2d2813b6c6", "6PZ4": "a3f5eb8bfa258cac6eec36282d50bd358066ec4785102f6fe80a62815055fca1",
    "6EQM": "672c5d326c99a32d2efcf51673f4e7f93443b54bd157b19420134b258c875313", "7D5B": "0e65b557e095a3b19adcee48d97f87897c329ea953090bcba555d30331098f6f",
    "6JSZ": "902758c08ba46b74202fe3ee7970dfb86ff0dd03204539254313ebbb1bd83983", "7D5U": "98a72ac5d8e055bae5754ed6afae1b78e04a97bce7f502206d444eb7f9f4a3a7",
    "7F1G": "36ddc6fd6dd7a2d9adb6246159d19dc2524ad45260af9422863dc87c0639c622",
}
HEAVY = {
    "ALA": {"N", "CA", "C", "O", "CB"}, "ARG": {"N", "CA", "C", "O", "CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"}, "ASN": {"N", "CA", "C", "O", "CB", "CG", "OD1", "ND2"}, "ASP": {"N", "CA", "C", "O", "CB", "CG", "OD1", "OD2"}, "CYS": {"N", "CA", "C", "O", "CB", "SG"},
    "GLN": {"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "NE2"}, "GLU": {"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "OE2"}, "GLY": {"N", "CA", "C", "O"}, "HIS": {"N", "CA", "C", "O", "CB", "CG", "ND1", "CD2", "CE1", "NE2"},
    "ILE": {"N", "CA", "C", "O", "CB", "CG1", "CG2", "CD1"}, "LEU": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2"}, "LYS": {"N", "CA", "C", "O", "CB", "CG", "CD", "CE", "NZ"}, "MET": {"N", "CA", "C", "O", "CB", "CG", "SD", "CE"},
    "PHE": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"}, "PRO": {"N", "CA", "C", "O", "CB", "CG", "CD"}, "SER": {"N", "CA", "C", "O", "CB", "OG"}, "THR": {"N", "CA", "C", "O", "CB", "OG1", "CG2"},
    "TRP": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"}, "TYR": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"}, "VAL": {"N", "CA", "C", "O", "CB", "CG1", "CG2"},
}
REGIONS = {
    "7D2V_A157-168": {"target_pdb_id": "7D2V", "target": "BACE1", "start": 157, "end": 168, "donors": BACE1},
    "7D5B_A176-182": {"target_pdb_id": "7D5B", "target": "BACE2", "start": 176, "end": 182, "donors": BACE2},
    "7D5B_A286-287": {"target_pdb_id": "7D5B", "target": "BACE2", "start": 286, "end": 287, "donors": BACE2},
    "7D5B_A323-329": {"target_pdb_id": "7D5B", "target": "BACE2", "start": 323, "end": 329, "donors": BACE2},
}
BACE1_ATOMS = {9: "LYS", 73: "GLN", 310: "GLU"}
BACE2_ATOMS = {28: "ARG", 63: "TYR", 86: "LYS", 89: "GLN", 122: "GLU", 126: "LEU", 130: "LYS", 340: "THR"}
PARTIAL_WATER_IDS = ["501", "636", "684", "702", "756", "779", "798", "800", "801", "807", "821", "850", "854"]
OTHER_ALTLOCS = ["A:GLU:33", "A:ILE:36", "A:GLN:44", "A:VAL:101", "A:SER:110", "A:THR:141", "A:SER:148", "A:THR:158", "A:MET:168", "A:SER:265", "A:ARG:307", "A:GLN:320", "A:GLU:373"]
STATE_IDS = {"AA": "7D5B__ILE134-A__THR245-A", "AB": "7D5B__ILE134-A__THR245-B", "BA": "7D5B__ILE134-B__THR245-A", "BB": "7D5B__ILE134-B__THR245-B"}
SOURCE_SCRIPTS = {"analysis/run_bace_template_feasibility.py", "analysis/verify_bace_template_feasibility.py", "analysis/test_bace_template_feasibility.py"}
SCHEMAS = {
    "target_template_mappings.json": ("reversible-iris-color-change/bace-target-template-mappings/1", {"schema", "mapping_policy", "structures", "mappings"}),
    "template_coverage_inventory.json": ("reversible-iris-color-change/bace-template-coverage/1", {"schema", "completeness_policy", "B_factor_policy", "regions"}),
    "atom_donation_inventory.json": ("reversible-iris-color-change/bace-atom-donation-inventory/1", {"schema", "completeness_policy", "residues"}),
    "model_uncertainty_policy.json": ("reversible-iris-color-change/bace-model-uncertainty-policy/1", {"schema", "status", "executed", "atom_origin_vocabulary", "atom_level_origin_ledger_required", "observed_atoms_fixed_unless_separately_labeled", "missing_native_distances", "template_coordinates_target_native_by_default", "modeled_contacts_native_contact_recovery", "conditional_future_model_contract", "serious_loop_and_sidechain_modeling_required", "independent_geometry_validation_required", "independent_MolProbity_or_PHENIX_class_validator_required", "package_installation_alone_activates_modeling", "activation_requirements", "generated_models", "generated_model_count", "eligible_state_count", "candidate_promotion_allowed"}),
    "toolchain_inventory.json": ("reversible-iris-color-change/bace-template-toolchain/1", {"schema", "inspection_scope", "deterministic_capabilities", "role_boundaries", "validated_modeling_and_independent_validation_toolchain_provisioned", "modeling_activation_allowed", "software_installed_by_wave14"}),
    "state_reference_policy.json": ("reversible-iris-color-change/bace-template-state-references/1", {"schema", "deposited_ligand", "deposited_reference_frames", "wave13_pinned_verification", "state_specific_AA_AB_BA_BB_inventories", "other_13_altloc_residues_unresolved", "partial_water_ids_excluded_by_identity", "partial_water_occupancy_promotion_allowed", "template_waters_target_native", "unchanged_redocking_gates"}),
    "historical-preservation.json": ("reversible-iris-color-change/bace-template-historical-preservation/1", {"schema", "wave11", "wave12", "wave13", "wave11_wave13_artifacts_modified", "wave13_independent_blocker_count", "wave13_blockers", "all_19_blockers_independently_unresolved"}),
    "blockers.json": ("reversible-iris-color-change/bace-template-feasibility-blockers/1", {"schema", "status", "acceptance_passed", "wave13_independent_structural_blocker_count", "all_19_blockers_independently_unresolved", "wave13_blockers", "template_feasibility_findings", "generated_model_count", "eligible_state_count", "candidate_promotion_allowed"}),
    "run_manifest.json": ("reversible-iris-color-change/bace-template-feasibility-run-manifest/1", {"schema", "wave", "date", "base_commit", "branch", "status", "generated_model_count", "generated_models", "eligible_state_count", "conditional_future_model_cap", "conditional_future_model_counts", "executable_planned_docking_run_count", "planned_docking_runs", "actual_docking_run_count", "completed_docking_run_count", "failed_docking_run_count", "docking_executed", "docking_engine_invoked", "scores", "rmsd_values", "candidate_promotion_allowed", "acceptance", "historical_wave13", "next_scope_permitted"}),
    "raw_outputs/no_models_or_docking.json": ("reversible-iris-color-change/bace-template-no-models-or-docking/1", {"schema", "status", "generated_model_count", "eligible_state_count", "executable_planned_docking_run_count", "actual_docking_run_count", "docking_executed", "models", "scores", "rmsd_values", "reason"}),
    "source_provenance.json": ("reversible-iris-color-change/bace-template-source-provenance/1", {"schema", "structures", "wave13_manifest_sha256", "wave13_receipt_sha256", "wave11_wave13_artifacts_modified", "raw_structure_modifications", "network_access", "software_installed", "new_structure_downloads", "coordinate_modeling_invoked", "receptor_repair_or_conversion_invoked", "docking_engine_invoked"}),
    "provenance/environment.json": ("reversible-iris-color-change/bace-template-environment/1", {"schema", "runtime_contract", "third_party_packages_required", "network_access", "software_installed", "coordinate_modeling_invoked", "receptor_repair_or_conversion_invoked", "docking_engine_invoked", "other_repositories_modified"}),
    "provenance/commands.json": ("reversible-iris-color-change/bace-template-commands/1", {"schema", "scientific_driver", "receipt_regeneration", "standalone_verifier", "focused_tests", "historical_wave13_verifier", "historical_wave13_tests", "unified_receipt_verifier", "unified_receipt_tests", "external_pin", "mutation_test_pin_policy"}),
    "receipt.json": ("reversible-iris-color-change/bace-template-feasibility-receipt/1", {"schema", "wave", "date", "base_commit", "branch", "status", "generated_model_count", "eligible_state_count", "executable_planned_docking_run_count", "actual_docking_run_count", "docking_executed", "candidate_promotion_allowed", "acceptance_passed", "conditional_future_model_cap", "historical_wave13", "structure_identity_pins", "historical_preservation", "claim_flags", "unified_wave_accounting", "wave13_independent_structural_blocker_count", "analysis_sources", "expected_file_inventory", "outputs"}),
}


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def pairs_no_duplicates(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key: {key}")
        result[key] = value
    return result


def no_constant(token):
    raise ValueError(f"non-finite JSON constant: {token}")


def load_strict(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=pairs_no_duplicates, parse_constant=no_constant)


def load_schema(dossier: Path, relative: str) -> Any:
    value = load_strict(dossier / relative)
    schema, keys = SCHEMAS[relative]
    require(isinstance(value, dict) and value.get("schema") == schema and set(value) == keys, f"top-level keys/schema drift: {relative}")
    return value


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sha_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def meta(path: Path) -> dict[str, Any]:
    return {"bytes": path.stat().st_size, "sha256": sha(path)}


def valid_hash(value: Any) -> bool:
    return isinstance(value, str) and HEX64.fullmatch(value) is not None


def cif_rows(text: str, category: str) -> list[dict[str, str]]:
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


def cif_scalars(text: str, category: str) -> list[dict[str, str]]:
    values = {}
    for line in text.splitlines():
        if line.startswith("_" + category + "."):
            fields = shlex.split(line, posix=True)
            require(len(fields) == 2, f"malformed scalar mmCIF {category}")
            values[fields[0].split(".", 1)[1]] = fields[1]
    return [values] if values else []


def blank(value: str | None) -> str:
    return "" if value in {None, "", ".", "?"} else value


def parse_atom(row: dict[str, str]) -> dict[str, Any]:
    return {"chain": row["auth_asym_id"], "label_chain": row["label_asym_id"], "resname": row["auth_comp_id"], "resseq": row["auth_seq_id"], "label_seq": blank(row.get("label_seq_id")), "atom": row["auth_atom_id"], "element": row["type_symbol"].upper(), "altloc": blank(row.get("label_alt_id")), "occupancy": float(row["occupancy"]), "b_factor": float(row["B_iso_or_equiv"]), "xyz": [float(row["Cartn_x"]), float(row["Cartn_y"]), float(row["Cartn_z"])], "entity_id": row.get("label_entity_id", ""), "group": row.get("group_PDB", "")}


def dist(a: list[float], b: list[float]) -> float:
    return math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))


def tree_record(root: Path) -> dict[str, Any]:
    files = sorted(path for path in root.rglob("*") if path.is_file())
    return {"file_count": len(files), "tree_sha256": sha_bytes("".join(f"{path.relative_to(root).as_posix()}\0{sha(path)}\n" for path in files).encode())}


@lru_cache(maxsize=None)
def read_raw(pdb: str) -> dict[str, Any]:
    path = SOURCE / "raw" / "structures" / f"{pdb}.cif"
    require(sha(path) == RAW_SHA256[pdb], f"{pdb}: raw mmCIF hash drift")
    text = path.read_text(encoding="utf-8")
    atoms = [parse_atom(row) for row in cif_rows(text, "atom_site") if row.get("pdbx_PDB_model_num", "1") == "1"]
    sequence = [row["mon_id"] for row in cif_rows(text, "entity_poly_seq") if row.get("entity_id") == "1" and row.get("hetero", "n").lower() == "n"]
    expected_length = 402 if pdb in {"7B1Q", "6EQM"} else 411 if pdb == "6PZ4" else 416 if pdb in BACE1 else 386
    require(len(sequence) == expected_length and all(name in HEAVY for name in sequence), f"{pdb}: entity-1 sequence identity/length drift")
    refs = [row for row in (cif_rows(text, "struct_ref_seq") or cif_scalars(text, "struct_ref_seq")) if row.get("pdbx_strand_id") == "A"]
    require(len(refs) == 1 and refs[0].get("pdbx_db_accession") == UNIPROT[TARGET_OF[pdb]] and refs[0].get("pdbx_PDB_id_code", pdb).upper() == pdb, f"{pdb}: chain-A UniProt/entity mapping drift")
    return {"pdb_id": pdb, "atoms": atoms, "sequence": sequence, "sequence_sha256": sha_bytes(",".join(sequence).encode()), "struct_ref": refs[0]}


@lru_cache(maxsize=None)
def label_auth(pdb: str) -> dict[int, set[int]]:
    result = {}
    for atom in read_raw(pdb)["atoms"]:
        if atom["label_chain"] == "A" and atom["entity_id"] == "1" and atom["group"] == "ATOM" and atom["label_seq"]:
            result.setdefault(int(atom["label_seq"]), set()).add(int(atom["resseq"]))
    return result


def full_alignment(target: list[str], donor: list[str]) -> dict[int, int | None]:
    n, m = len(target), len(donor)
    score = [[0] * (m + 1) for _ in range(n + 1)]
    move = [[""] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1): score[i][0], move[i][0] = -2 * i, "U"
    for j in range(1, m + 1): score[0][j], move[0][j] = -2 * j, "L"
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            options = [(score[i - 1][j - 1] + (2 if target[i - 1] == donor[j - 1] else -1), "D"), (score[i - 1][j] - 2, "U"), (score[i][j - 1] - 2, "L")]
            score[i][j], move[i][j] = max(options, key=lambda item: (item[0], {"D": 0, "U": 1, "L": 2}[item[1]]))
    result = {}
    i, j = n, m
    while i or j:
        action = move[i][j]
        if action == "D": result[i], i, j = j, i - 1, j - 1
        elif action == "U": result[i], i = None, i - 1
        else: j -= 1
    return result


@lru_cache(maxsize=None)
def alignment(target_pdb: str, pdb: str) -> dict[int, int | None]:
    return full_alignment(read_raw(target_pdb)["sequence"], read_raw(pdb)["sequence"])


def target_label(target_pdb: str, number: int) -> int:
    if target_pdb == "7D2V":
        if number in BACE1_ATOMS: return {9: 32, 73: 96, 310: 333}[number]
        require(157 <= number <= 168, f"unmapped 7D2V residue {number}")
        return 180 + number - 157
    if number in BACE2_ATOMS: return {28: 16, 63: 51, 86: 74, 89: 77, 122: 110, 126: 114, 130: 118, 340: 328}[number]
    if 176 <= number <= 182: return 164 + number - 176
    if 286 <= number <= 287: return 274 + number - 286
    require(323 <= number <= 329, f"unmapped 7D5B residue {number}")
    return 311 + number - 323


def mapped_label(target_pdb: str, pdb: str, number: int) -> int:
    label = target_label(target_pdb, number)
    donor_label = alignment(target_pdb, pdb).get(label)
    require(donor_label is not None and read_raw(target_pdb)["sequence"][label - 1] == read_raw(pdb)["sequence"][donor_label - 1], f"{target_pdb}->{pdb} {number}: full-sequence mapping failure")
    return donor_label


def donor_auth(pdb: str, number: int, kind: str) -> int:
    if pdb in {"7D2V", "7D5A", "7F1D", "7B1Q", "6EQM", "7D5B", "6JSZ", "7D5U", "7F1G"}: return number
    if pdb == "6JSN": return number + 24
    if pdb == "6PZ4": return number + 61 if kind == "loop" else {9: 70, 73: 134, 310: 371}[number]
    raise AssertionError(pdb)


def residue_atoms(data: dict[str, Any], number: int) -> list[dict[str, Any]]:
    return [a for a in data["atoms"] if a["chain"] == "A" and a["entity_id"] == "1" and a["group"] == "ATOM" and a["resname"] in HEAVY and a["element"] != "H" and int(a["resseq"]) == number]


def completeness(atoms: list[dict[str, Any]], resname: str) -> dict[str, Any]:
    result = {}
    for state in sorted({a["altloc"] for a in atoms}):
        selected = [a for a in atoms if a["altloc"] == state]
        positive = {a["atom"] for a in selected if a["occupancy"] > 0}
        result[state or "blank"] = {"deposited_atom_names": sorted({a["atom"] for a in selected}), "positive_occupancy_atom_names": sorted(positive), "zero_occupancy_atom_names": sorted({a["atom"] for a in selected if a["occupancy"] <= 0}), "missing_standard_heavy_atoms": sorted(HEAVY[resname] - positive), "occupancies": sorted({a["occupancy"] for a in selected}), "complete_standard_heavy_atoms": positive == HEAVY[resname] and len(selected) == len(HEAVY[resname])}
    return result


def quality(atoms: list[dict[str, Any]]) -> dict[str, Any]:
    positive = [a for a in atoms if a["occupancy"] > 0]
    factors = [a["b_factor"] for a in positive]
    return {"deposited_heavy_atom_record_count": len(atoms), "positive_occupancy_heavy_atom_count": len(positive), "zero_occupancy_heavy_atom_count": len(atoms) - len(positive), "altlocs": sorted({a["altloc"] for a in atoms if a["altloc"]}), "B_factor_min": min(factors) if factors else None, "B_factor_max": max(factors) if factors else None, "B_factor_mean": sum(factors) / len(factors) if factors else None, "atoms_with_B_ge_80": sum(value >= HIGH_B for value in factors), "very_high_B_factor_flag": any(value >= HIGH_B for value in factors), "B_factor_flag_is_not_a_validation_cutoff": True}


def segment_context(data: dict[str, Any], segment: list[dict[str, Any]], start: int, end: int) -> dict[str, Any]:
    ligand_name = "GX6" if data["pdb_id"] == "7D5U" else "66F"
    ligand_resseq = "401" if data["pdb_id"] == "7D5U" else "506"
    ligand = [a for a in data["atoms"] if a["chain"] == "A" and a["resname"] == ligand_name and a["resseq"] == ligand_resseq and a["element"] != "H"]
    waters = [a for a in data["atoms"] if a["chain"] == "A" and a["resname"] == "HOH" and a["atom"] == "O" and a["occupancy"] > 0]
    flanks = {}
    for label, number in [("before", start - 1), ("after", end + 1)]:
        atoms = residue_atoms(data, number)
        distances = [dist(a["xyz"], b["xyz"]) for a in segment for b in atoms]
        flanks[label] = {"resseq": number, "deposited": bool(atoms), "minimum_segment_distance_angstrom": min(distances) if distances else None, "segment_contacts_4_5A": sum(value <= 4.5 for value in distances)}
    ligand_distances = [dist(a["xyz"], b["xyz"]) for a in segment for b in ligand]
    water_distances = [(dist(a["xyz"], b["xyz"]), b["resseq"]) for a in segment for b in waters]
    return {"ligand": {"ccd_id": ligand_name, "resseq": ligand_resseq, "minimum_segment_distance_angstrom": min(ligand_distances) if ligand_distances else None, "segment_contacts_4_5A": sum(value <= 4.5 for value in ligand_distances)}, "waters": {"minimum_segment_distance_angstrom": min((value for value, _ in water_distances), default=None), "contact_water_ids_4_5A": sorted({number for value, number in water_distances if value <= 4.5}, key=int)}, "immediate_flanks": flanks, "context_does_not_validate_donor_geometry": True}


def expected_coverage_row(raw: dict[str, Any], region_id: str, region: dict[str, Any], pdb: str) -> dict[str, Any]:
    data = raw[pdb]
    numbers = list(range(region["start"], region["end"] + 1))
    target_sequence = raw[region["target_pdb_id"]]["sequence"]
    maps, states, qualities, all_atoms = {}, {}, {}, []
    for number in numbers:
        target_label_seq = target_label(region["target_pdb_id"], number)
        donor_label = mapped_label(region["target_pdb_id"], pdb, number)
        auth = donor_auth(pdb, number, "loop")
        atoms = residue_atoms(data, auth)
        resname = target_sequence[target_label_seq - 1]
        require(data["sequence"][donor_label - 1] == resname and (not atoms or all(a["resname"] == resname for a in atoms)), f"{pdb} {number}: donor identity drift")
        observed = label_auth(pdb).get(donor_label, set())
        require(not observed or observed == {auth}, f"{pdb} {number}: author/label mapping drift")
        maps[str(number)] = {"target_label_seq": target_label_seq, "donor_label_seq": donor_label, "donor_auth_seq": auth, "resname": resname}
        states[str(number)], qualities[str(number)] = completeness(atoms, resname), quality(atoms)
        all_atoms.extend(atoms)
    deposited = [n for n in numbers if states[str(n)]]
    positive = [n for n in numbers if any(s["positive_occupancy_atom_names"] for s in states[str(n)].values())]
    complete = [n for n in numbers if any(s["complete_standard_heavy_atoms"] for s in states[str(n)].values())]
    row = {"pdb_id": pdb, "target": region["target"], "target_pdb_id": region["target_pdb_id"], "target_range": f"A{region['start']}-{region['end']}", "target_residue_count": len(numbers), "target_entity_id": "1", "donor_entity_id": "1", "chain": "A", "target_template_residue_map": maps, "per_residue_altloc_completeness": states, "per_residue_quality": qualities, "deposited_fragment_residues": deposited, "positive_occupancy_fragment_residues": positive, "atom_complete_fragment_residues": complete, "deposited_fragment_count": len(deposited), "positive_occupancy_fragment_count": len(positive), "atom_complete_fragment_count": len(complete), "complete_local_donor_for_full_segment": len(complete) == len(numbers), "native_loop_or_target_segment_claim_allowed": False, "template_coordinates_are_target_native": False, "validation_status": "atom_complete_segment_candidate_requires_modeling_and_independent_validation" if len(complete) == len(numbers) else "fragment_only_not_a_native_segment", **quality(all_atoms)}
    if pdb == "7D5U" and region_id == "7D5B_A286-287":
        row["ligand_water_flank_context"] = segment_context(data, [a for a in all_atoms if a["occupancy"] > 0], region["start"], region["end"])
    return row


def expected_atom_row(data: dict[str, Any], pdb: str, target_pdb: str, number: int, resname: str) -> dict[str, Any]:
    target_label_seq = target_label(target_pdb, number)
    donor_label = mapped_label(target_pdb, pdb, number)
    auth = donor_auth(pdb, number, "atom")
    atoms = residue_atoms(data, auth)
    require(data["sequence"][donor_label - 1] == resname and (not atoms or all(a["resname"] == resname for a in atoms)), f"{pdb} {number}: atom donor identity drift")
    observed = label_auth(pdb).get(donor_label, set())
    require(not observed or observed == {auth}, f"{pdb} {number}: atom-donor author mapping drift")
    states = completeness(atoms, resname)
    complete_states = [state for state, row in states.items() if row["complete_standard_heavy_atoms"]]
    return {"pdb_id": pdb, "target": TARGET_OF[pdb], "target_pdb_id": target_pdb, "target_residue": f"A:{resname}:{number}", "target_label_seq": target_label_seq, "donor_label_seq": donor_label, "donor_auth_seq": auth, "donor_entity_id": "1", "chain": "A", "altloc_states": states, "complete_altloc_states": complete_states, "atom_donation_candidate": bool(complete_states), "explicit_altloc_handling_required": any(state != "blank" for state in complete_states), "validated_rotamer_or_native_coordinate_claim": False, "donor_to_target_native_relabeling_allowed": False, "local_fitting_multiple_states_geometry_clash_contact_water_review_required": True, **quality(atoms)}


def expected_mappings(raw: dict[str, Any]) -> dict[str, Any]:
    structures = {pdb: {"target": TARGET_OF[pdb], "chain": "A", "entity_id": "1", "uniprot": UNIPROT[TARGET_OF[pdb]], "entity_sequence_length": len(raw[pdb]["sequence"]), "entity_sequence_sha256": raw[pdb]["sequence_sha256"], "raw_mmcif_sha256": RAW_SHA256[pdb], "struct_ref_seq": raw[pdb]["struct_ref"]} for pdb in PDBS}
    mappings = []
    for target_pdb, donors, atom_spec in [("7D2V", BACE1, BACE1_ATOMS), ("7D5B", BACE2, BACE2_ATOMS)]:
        for pdb in donors:
            aligned = alignment(target_pdb, pdb)
            pairs = sum(value is not None for value in aligned.values())
            identical = sum(value is not None and raw[target_pdb]["sequence"][label - 1] == raw[pdb]["sequence"][value - 1] for label, value in aligned.items())
            maps = {}
            numbers = range(157, 169) if target_pdb == "7D2V" else list(range(176, 183)) + list(range(286, 288)) + list(range(323, 330))
            for number, kind in [(n, "loop") for n in numbers] + [(n, "atom") for n in atom_spec]:
                target_label_seq = target_label(target_pdb, number)
                maps[f"{kind}:{number}"] = {"target_label_seq": target_label_seq, "donor_label_seq": mapped_label(target_pdb, pdb, number), "donor_auth_seq": donor_auth(pdb, number, kind), "resname": raw[target_pdb]["sequence"][target_label_seq - 1]}
            mappings.append({"target_pdb_id": target_pdb, "donor_pdb_id": pdb, "target": TARGET_OF[pdb], "full_construct_alignment": "Needleman-Wunsch; match=2 mismatch=-1 gap=-2; deterministic diagonal/up/left tie order; label and author identifiers separately checked", "aligned_label_pair_count": pairs, "identical_label_pair_count": identical, "full_label_map_sha256": sha_bytes(json.dumps(aligned, sort_keys=True, separators=(",", ":")).encode()), "explicit_residue_mappings": maps, "author_number_or_short_motif_alone_sufficient": False})
    return {"schema": "reversible-iris-color-change/bace-target-template-mappings/1", "mapping_policy": "full entity-1 construct sequence alignment plus explicit target-label/donor-label/donor-author residue maps; never author number or short motif alone", "structures": structures, "mappings": mappings}


def assert_findings(coverage: dict[str, Any], atoms: dict[str, Any]) -> None:
    rows = {(region["target_range"], row["pdb_id"]): row for region in coverage["regions"] for row in region["donors"]}
    expected = {("A157-168", "7D2V"): (0, 0), ("A157-168", "7D5A"): (0, 0), ("A157-168", "7F1D"): (1, 1), ("A157-168", "7B1Q"): (4, 4), ("A157-168", "6JSN"): (3, 3), ("A157-168", "6PZ4"): (4, 4), ("A157-168", "6EQM"): (2, 2), ("A176-182", "7D5B"): (0, 0), ("A176-182", "6JSZ"): (0, 0), ("A176-182", "7D5U"): (0, 0), ("A176-182", "7F1G"): (0, 0), ("A286-287", "7D5U"): (2, 2), ("A323-329", "6JSZ"): (1, 1), ("A323-329", "7D5U"): (3, 1), ("A323-329", "7F1G"): (0, 0)}
    for key, counts in expected.items(): require((rows[key]["deposited_fragment_count"], rows[key]["atom_complete_fragment_count"]) == counts, f"coverage finding drift: {key}")
    require(all(not row["native_loop_or_target_segment_claim_allowed"] and not row["template_coordinates_are_target_native"] for row in rows.values()), "native-coordinate boundary drift")
    require(all(not row["complete_local_donor_for_full_segment"] for key, row in rows.items() if key[0] != "A286-287"), "unexpected full-segment donor")
    require(rows[("A323-329", "6JSZ")]["deposited_fragment_residues"] == [329] and rows[("A323-329", "7D5U")]["deposited_fragment_residues"] == [327, 328, 329] and rows[("A323-329", "7D5U")]["atom_complete_fragment_residues"] == [329], "A323-329 partition drift")
    require(all(not any(n in rows[("A323-329", pdb)]["deposited_fragment_residues"] for pdb in BACE2) for n in range(323, 327)), "A323-326 coverage drift")
    require(rows[("A286-287", "7D5U")]["complete_local_donor_for_full_segment"] and rows[("A286-287", "7D5U")]["B_factor_max"] == 177.44 and "ligand_water_flank_context" in rows[("A286-287", "7D5U")], "high-B/context drift")
    atom_rows = {(row["target_residue"], row["pdb_id"]): row for row in atoms["residues"]}
    for residue in ["A:LYS:9", "A:GLN:73", "A:GLU:310"]: require({pdb for pdb in BACE1 if atom_rows[(residue, pdb)]["atom_donation_candidate"]} == {"6EQM", "6PZ4", "7B1Q"}, f"BACE1 donor partition drift: {residue}")
    require(atom_rows[("A:LYS:9", "7B1Q")]["complete_altloc_states"] == ["A", "B"], "7B1Q alternate states drift")
    for residue, donors in {"A:ARG:28": set(), "A:TYR:63": set(), "A:LYS:86": set(), "A:GLN:89": set(), "A:GLU:122": set(), "A:LEU:126": {"6JSZ", "7F1G"}, "A:LYS:130": {"6JSZ"}, "A:THR:340": {"6JSZ", "7D5U", "7F1G"}}.items(): require({pdb for pdb in BACE2 if atom_rows[(residue, pdb)]["atom_donation_candidate"]} == donors, f"BACE2 donor partition drift: {residue}")


def expected_model_policy() -> dict[str, Any]:
    return {"schema": "reversible-iris-color-change/bace-model-uncertainty-policy/1", "status": "TEMPLATE_FEASIBILITY_BLOCKED", "executed": False, "atom_origin_vocabulary": ["observed_deposited", "observed_deposited_altloc", "unobserved_not_modeled", "modeled_loop", "modeled_sidechain", "template_derived", "relaxed", "synthetic", "H"], "atom_level_origin_ledger_required": True, "observed_atoms_fixed_unless_separately_labeled": True, "missing_native_distances": None, "template_coordinates_target_native_by_default": False, "modeled_contacts_native_contact_recovery": False, "conditional_future_model_contract": {"maximum_template_lineages": 2, "modeling_seeds_per_lineage": 3, "modeling_seeds": MODELING_SEEDS, "model_counts": {"7D2V": 6, "7D5B_AA": 6, "7D5B_AB": 6, "7D5B_BA": 6, "7D5B_BB": 6}, "absolute_model_cap": 30, "docking_cartesian_expansion_allowed": False, "all_failures_retained": True, "model_spread_retained": True}, "serious_loop_and_sidechain_modeling_required": True, "independent_geometry_validation_required": ["topology", "continuity", "closure", "anchors", "bonds", "angles", "chirality", "cis-trans", "Ramachandran", "rotamer", "Cbeta", "all-atom clashes", "ligand", "water", "observed-displacement"], "independent_MolProbity_or_PHENIX_class_validator_required": True, "package_installation_alone_activates_modeling": False, "activation_requirements": ["validated serious loop/sidechain modeler", "independent MolProbity/PHENIX-class geometry validator", "explicit template and atom-origin ledgers", "multiple states and failure/spread retention", "separate modeling authorization and validation review"], "generated_models": [], "generated_model_count": 0, "eligible_state_count": 0, "candidate_promotion_allowed": False}


def expected_toolchain() -> dict[str, Any]:
    roles = {"PDB2PQR": "diagnostic repair/debump only; not internal-loop modeling or independent geometry validation", "RDKit": "molecular graph/chemistry toolkit; not a receptor loop/sidechain modeler or independent protein-geometry validator", "Gemmi": "structure parsing/manipulation; not loop/sidechain modeling or independent validation", "ProDy": "structure analysis; not loop/sidechain modeling or independent validation", "scipy": "numerical algorithms; not loop/sidechain modeling or independent validation", "Vina": "docking engine; not a receptor modeler or independent validator", "Meeko": "ligand/receptor preparation; not a receptor modeler or independent validator", "MODELLER_or_equivalent": "required serious modeling role; installation alone would not validate or activate it", "MolProbity_or_PHENIX_class": "required independent geometry-validation role"}
    return {"schema": "reversible-iris-color-change/bace-template-toolchain/1", "inspection_scope": "deterministic Wave 14 capability contract; no host package or executable presence is recorded and no claim is made about uninspected external systems", "deterministic_capabilities": {"offline_raw_mmcif_recomputation": "Python standard library", "full_construct_sequence_mapping": "Python standard library", "receipt_and_hash_verification": "Python standard library", "third_party_packages_required": False}, "role_boundaries": roles, "validated_modeling_and_independent_validation_toolchain_provisioned": False, "modeling_activation_allowed": False, "software_installed_by_wave14": False}


def expected_gates() -> dict[str, Any]:
    return {"same_frame_symmetry_aware_exact_mapped_native_heavy_atom_RMSD_max_angstrom": 2.0, "alignment_allowed": False, "reference_substitution_allowed": False, "seed_relaxation_allowed": False, "all_required_native_catalytic_contacts_both_targets": True, "every_seed": SEEDS, "affinity_score_is_pose_validation": False}


def verify_wave13_semantics() -> dict[str, Any]:
    require(sha(WAVE13 / "receipt.json") == WAVE13_RECEIPT_SHA256 and sha(WAVE13 / "run_manifest.json") == WAVE13_MANIFEST_SHA256, "Wave 13 pins drift")
    command = [sys.executable, "-B", "-S", str(REPO_ROOT / "analysis" / "verify_bace_receptor_state_policy.py"), "--dossier", str(WAVE13), "--receipt-sha256", WAVE13_RECEIPT_SHA256, "--json"]
    completed = subprocess.run(command, capture_output=True, text=True, check=False)
    require(completed.returncode == 0, f"pinned Wave 13 semantic verification failed: {completed.stderr.strip()}")
    result = json.loads(completed.stdout)
    require(result.get("ok") is True and result.get("status") == "PREPARATION_BLOCKED" and [result.get(key) for key in ["candidate_states", "eligible_states", "executable_planned_runs", "actual_runs", "blockers_verified"]] == [4, 0, 0, 0, 19], "Wave 13 verifier result semantics drift")
    return {"command": "python -B -S analysis/verify_bace_receptor_state_policy.py --receipt-sha256 c6c8476d725a6a58759f976311bcb72aec8d847411cc7889e7eb656ad9cad2fe --json", "receipt_sha256": WAVE13_RECEIPT_SHA256, "status": "PREPARATION_BLOCKED", "candidate_states": 4, "eligible_states": 0, "actual_runs": 0, "blockers_verified": 19}


def expected_states() -> dict[str, Any]:
    native = load_strict(WAVE13 / "native_contact_inventory.json")
    wave13_verification = verify_wave13_semantics()
    states = {}
    for state, state_id in STATE_IDS.items():
        relative = f"candidate-states/{state_id}.json"
        path = WAVE13 / relative
        document = load_strict(path)
        require(document["candidate_state_id"] == state_id and not document["eligible"] and document["docking_run_count"] == 0, f"Wave 13 {state} semantics drift")
        states[state] = {"reference_path": f"analysis/bace-receptor-state-policy-run-2026-12-16/{relative}", "reference_sha256": sha(path), "native_contact_inventory_path": "analysis/bace-receptor-state-policy-run-2026-12-16/native_contact_inventory.json", "native_contact_inventory_sha256": sha(WAVE13 / "native_contact_inventory.json"), "native_coordinate_sha256": native["targets"]["7D5B"]["native_coordinate_sha256"], "modeled_contacts_are_native_recovery": False, "template_waters_target_native": False, "eligible": False}
    require(len({row["reference_sha256"] for row in states.values()}) == 4, "state-reference substitution")
    return {"schema": "reversible-iris-color-change/bace-template-state-references/1", "deposited_ligand": "66F", "deposited_reference_frames": "Wave 11/13 deposited frames only", "wave13_pinned_verification": wave13_verification, "state_specific_AA_AB_BA_BB_inventories": states, "other_13_altloc_residues_unresolved": OTHER_ALTLOCS, "partial_water_ids_excluded_by_identity": PARTIAL_WATER_IDS, "partial_water_occupancy_promotion_allowed": False, "template_waters_target_native": False, "unchanged_redocking_gates": expected_gates()}


def expected_historical() -> dict[str, Any]:
    blockers = load_strict(WAVE13 / "blockers.json")
    manifest = load_strict(WAVE13 / "run_manifest.json")
    require(blockers["independent_structural_blocker_count"] == len(blockers["blockers"]) == 19 and manifest["status"] == "PREPARATION_BLOCKED" and manifest["actual_run_count"] == 0, "Wave 13 historical semantics drift")
    return {"schema": "reversible-iris-color-change/bace-template-historical-preservation/1", "wave11": tree_record(SOURCE), "wave12": tree_record(WAVE12), "wave13": tree_record(WAVE13), "wave11_wave13_artifacts_modified": False, "wave13_independent_blocker_count": 19, "wave13_blockers": blockers["blockers"], "all_19_blockers_independently_unresolved": True}


def expected_commands() -> dict[str, Any]:
    return {"schema": "reversible-iris-color-change/bace-template-commands/1", "scientific_driver": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/run_bace_template_feasibility.py --execute", "receipt_regeneration": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/run_bace_template_feasibility.py --finalize", "standalone_verifier": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_bace_template_feasibility.py --receipt-sha256 <release-receipt-sha256> --json", "focused_tests": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -m unittest analysis.test_bace_template_feasibility -v", "historical_wave13_verifier": "python -B -S analysis/verify_bace_receptor_state_policy.py --receipt-sha256 c6c8476d725a6a58759f976311bcb72aec8d847411cc7889e7eb656ad9cad2fe --json", "historical_wave13_tests": "python -B -m unittest analysis.test_bace_receptor_state_policy -v", "unified_receipt_verifier": "python -B analysis/verify_wave_receipts.py --check-explorer --json", "unified_receipt_tests": "python -B -m unittest analysis.test_verify_wave_receipts -v", "external_pin": ".github/workflows/bace-template-feasibility.yml contains the final literal receipt SHA-256", "mutation_test_pin_policy": "in-process no-pin calls are temporary mutation tests only; production CLI always requires --receipt-sha256"}


def expected_provenance(raw: dict[str, Any]) -> dict[str, Any]:
    return {"schema": "reversible-iris-color-change/bace-template-source-provenance/1", "structures": {pdb: {"raw_mmcif": f"analysis/bace-pair-readiness-run-2026-12-15/raw/structures/{pdb}.cif", "raw_mmcif_sha256": RAW_SHA256[pdb], "entity_id": "1", "chain": "A", "entity_sequence_sha256": raw[pdb]["sequence_sha256"], "coordinates_modeled": False} for pdb in PDBS}, "wave13_manifest_sha256": WAVE13_MANIFEST_SHA256, "wave13_receipt_sha256": WAVE13_RECEIPT_SHA256, "wave11_wave13_artifacts_modified": False, "raw_structure_modifications": False, "network_access": False, "software_installed": False, "new_structure_downloads": False, "coordinate_modeling_invoked": False, "receptor_repair_or_conversion_invoked": False, "docking_engine_invoked": False}


def expected_environment() -> dict[str, Any]:
    return {"schema": "reversible-iris-color-change/bace-template-environment/1", "runtime_contract": "Python standard library with site-packages disabled; no host package presence or Python patch version is semantic", "third_party_packages_required": False, "network_access": False, "software_installed": False, "coordinate_modeling_invoked": False, "receptor_repair_or_conversion_invoked": False, "docking_engine_invoked": False, "other_repositories_modified": False}


def expected_claim_flags() -> dict[str, Any]:
    return {"template_feasibility_inventory_defined": True, "models": False, "generated_models": False, "eligible_states": False, "candidate_promotion": False, "model_geometry_validation": False, "docking": False, "executable_planned_docking_runs": False, "actual_docking_runs": False, "pose_recovery": False, "native_contact_recovery": False, "affinity": False, "selectivity": False, "iris_efficacy": False, "safety": False, "reversibility": False, "pharmacokinetics": False, "clinical_readiness": False, "dose_or_regimen": False, "human_or_animal_use_recommendation": False}


def derive_documents() -> dict[str, Any]:
    raw = {pdb: read_raw(pdb) for pdb in PDBS}
    coverage = {"schema": "reversible-iris-color-change/bace-template-coverage/1", "completeness_policy": "standard deposited amino-acid heavy atoms; zero occupancy unobserved; each altloc separate; no altloc union, averaging or promotion", "B_factor_policy": f"record exact values and flag any B >= {HIGH_B:.1f}; flag is contextual and not a validation cutoff", "regions": []}
    for region_id, region in REGIONS.items():
        coverage["regions"].append({"region_id": region_id, "target_range": f"A{region['start']}-{region['end']}", "target_pdb_id": region["target_pdb_id"], "target": region["target"], "donors": [expected_coverage_row(raw, region_id, region, pdb) for pdb in region["donors"]]})
    atom_rows = []
    for target_pdb, donors, spec in [("7D2V", BACE1, BACE1_ATOMS), ("7D5B", BACE2, BACE2_ATOMS)]:
        for number, resname in spec.items():
            for pdb in donors: atom_rows.append(expected_atom_row(raw[pdb], pdb, target_pdb, number, resname))
    atoms = {"schema": "reversible-iris-color-change/bace-atom-donation-inventory/1", "completeness_policy": "complete means one explicitly retained altloc state contains every standard heavy atom at positive occupancy; no cross-altloc union", "residues": atom_rows}
    assert_findings(coverage, atoms)
    historical = expected_historical()
    model = expected_model_policy()
    documents = {"target_template_mappings.json": expected_mappings(raw), "template_coverage_inventory.json": coverage, "atom_donation_inventory.json": atoms, "model_uncertainty_policy.json": model, "toolchain_inventory.json": expected_toolchain(), "state_reference_policy.json": expected_states(), "historical-preservation.json": historical, "source_provenance.json": expected_provenance(raw), "provenance/environment.json": expected_environment(), "provenance/commands.json": expected_commands()}
    documents["blockers.json"] = {"schema": "reversible-iris-color-change/bace-template-feasibility-blockers/1", "status": "TEMPLATE_FEASIBILITY_BLOCKED", "acceptance_passed": False, "wave13_independent_structural_blocker_count": 19, "all_19_blockers_independently_unresolved": True, "wave13_blockers": historical["wave13_blockers"], "template_feasibility_findings": ["7D2V_A157-168_NO_COMPLETE_LOCAL_DONOR", "7D5B_A176-182_NO_SAME_TARGET_COVERAGE", "7D5B_A286-287_HIGH_B_UNVALIDATED_SINGLE_CANDIDATE", "7D5B_A323-329_INCOMPLETE_NO_A323-326_COVERAGE", "NO_VALIDATED_MODELING_AND_INDEPENDENT_VALIDATION_TOOLCHAIN"], "generated_model_count": 0, "eligible_state_count": 0, "candidate_promotion_allowed": False}
    documents["run_manifest.json"] = {"schema": "reversible-iris-color-change/bace-template-feasibility-run-manifest/1", "wave": 14, "date": "2026-12-16", "base_commit": BASE_COMMIT, "branch": BRANCH, "status": "TEMPLATE_FEASIBILITY_BLOCKED", "generated_model_count": 0, "generated_models": [], "eligible_state_count": 0, "conditional_future_model_cap": 30, "conditional_future_model_counts": model["conditional_future_model_contract"]["model_counts"], "executable_planned_docking_run_count": 0, "planned_docking_runs": [], "actual_docking_run_count": 0, "completed_docking_run_count": 0, "failed_docking_run_count": 0, "docking_executed": False, "docking_engine_invoked": False, "scores": [], "rmsd_values": [], "candidate_promotion_allowed": False, "acceptance": expected_gates() | {"passed": False}, "historical_wave13": {"manifest_sha256": WAVE13_MANIFEST_SHA256, "receipt_sha256": WAVE13_RECEIPT_SHA256, "independent_structural_blocker_count": 19, "candidate_state_count": 4, "eligible_state_count": 0, "actual_run_count": 0, "manifest_unchanged": True}, "next_scope_permitted": False}
    documents["raw_outputs/no_models_or_docking.json"] = {"schema": "reversible-iris-color-change/bace-template-no-models-or-docking/1", "status": "TEMPLATE_FEASIBILITY_BLOCKED", "generated_model_count": 0, "eligible_state_count": 0, "executable_planned_docking_run_count": 0, "actual_docking_run_count": 0, "docking_executed": False, "models": [], "scores": [], "rmsd_values": [], "reason": "template coverage is fragmentary or unvalidated, all 19 Wave 13 blockers remain unresolved, and no validated modeling plus independent-validation toolchain is provisioned"}
    return documents


def expected_report(coverage: dict[str, Any], historical: dict[str, Any]) -> str:
    rows = {(region["target_range"], row["pdb_id"]): row for region in coverage["regions"] for row in region["donors"]}
    high = rows[("A286-287", "7D5U")]
    return f"""# Wave 14 — BACE template/model feasibility

## Status: TEMPLATE_FEASIBILITY_BLOCKED

This offline additive AI-assisted hobby-research dossier inventories template feasibility only. **Generated models: 0; eligible states: 0; executable planned docking runs: 0; actual docking runs: 0; candidate promotions: 0.** No coordinate modeling, receptor repair, docking, network access, package installation, or new structure download occurred.

All **{historical['wave13_independent_blocker_count']} Wave 13 blockers remain independently unresolved**. Wave 11-13 artifacts and receipts are preserved byte-for-byte; unified `14/85/21` receipt accounting is unchanged.

## Raw-mmCIF template coverage (7D2V A157-168)

No complete local donor covers all 12 residues, and A161-165 LNQSE are unobserved in every same-target deposit. Target-numbered fragment coverage is: **7D5A 0/12; 7F1D A157 only; 7B1Q A157-160; 6JSN A157-158/A168 via A181-182/A192; 6PZ4 A157/A166-168 via A218/A227-229; 6EQM A167-168**. These fragments cannot be called a native loop. Complete-loop donor count: **0**.

## Raw-mmCIF template coverage (7D5B)

- **A176-182:** zero same-target residue coverage in 6JSZ, 7D5U and 7F1G; complete-segment donors: **0**.
- **A286-287:** one atom-complete candidate, 7D5U S286-E287. Its maximum B factor is **{high['B_factor_max']:.2f} A^2** with {high['atoms_with_B_ge_80']} positive-occupancy atoms at B >= 80. The exact GX6/water/immediate-flank context is recorded, not omitted; this candidate is **unvalidated**, not native target geometry.
- **A323-329:** 6JSZ only Y329; 7D5U partial L327/N328 plus complete Y329; 7F1G none. A323-326 are absent everywhere local. Complete-segment donors: **0**.

## Atom-donation candidates

- **BACE1:** LYS9, GLN73 and GLU310 have complete standard heavy-atom sets in 6EQM and 6PZ4. 7B1Q also has complete sets, with LYS9 complete alternate A/B states requiring explicit altloc handling; GLN73 and GLU310 are blank-altloc complete. Other same-target structures are partial as independently derived, not assumed. These are atom-donation candidates only, never validated rotamers or target-native coordinates.
- **BACE2:** no complete same-target donor exists for ARG28, TYR63, LYS86, GLN89 or GLU122. LEU126 CD1/CD2 donors are 6JSZ and 7F1G; LYS130 NZ donor is 6JSZ; THR340 donors are 6JSZ, 7F1G and 7D5U. Every candidate still requires local fitting, multiple states, geometry/clash/contact/water review. Author residue numbers and short motifs alone are never mapping evidence.

## Conditional future modeling contract — not executed

Atom-level origins must distinguish `observed_deposited`, `observed_deposited_altloc`, `unobserved_not_modeled`, `modeled_loop`, `modeled_sidechain`, `template_derived`, `relaxed`, `synthetic` and `H`. Observed atoms remain fixed unless separately labeled; missing native distances are null. The conditional cap is two template lineages x three modeling seeds: **6 7D2V models plus 6 per 7D5B AA/AB/BA/BB state = absolute cap 30**, with no docking Cartesian expansion. All failures and model spread must be retained.

Serious loop/sidechain modeling and independent MolProbity/PHENIX-class geometry validation are required: topology, continuity, closure, anchors, bonds, angles, chirality, cis-trans, Ramachandran, rotamer, Cbeta, all-atom clashes, ligand, water and observed-displacement checks. Package installation alone cannot activate modeling. No validated modeling+independent-validation toolchain is provisioned for Wave 14. PDB2PQR repair/debump is not internal-loop modeling or independent validation; RDKit/Gemmi/ProDy/scipy are not substitutes; Vina/Meeko are not modelers. This is not an exhaustive claim about tools outside the inspected/provisioned environment.

## Deposited state references and unchanged gates

State-specific deposited 66F ligand/contact/water references remain separate for AA, AB, BA and BB. The pinned Wave 13 verifier independently revalidates all four native-contact and water semantics before these references are accepted. Modeled contacts are never native-contact recovery. The other 13 altlocs remain unresolved; partial waters are excluded by identity; template waters are never target-native. The unchanged future redocking gates are same-frame symmetry-aware exact-mapped heavy-atom RMSD <=2.0 A for every seed {SEEDS}, all required native catalytic contacts on both targets, and no alignment/reference substitution/seed relaxation/affinity-as-pose-validation.

## Dossier and verification

- `template_coverage_inventory.json`, `atom_donation_inventory.json`: exact per-residue, per-altloc, occupancy/B-factor and context inventories recomputed from all 11 pinned raw mmCIF files.
- `target_template_mappings.json`, `source_provenance.json`, `historical-preservation.json`: full-construct/entity mappings, hashes and unchanged Wave 11-13 evidence.
- `model_uncertainty_policy.json`, `toolchain_inventory.json`, `state_reference_policy.json`, `blockers.json`, `run_manifest.json`: conditional contract, inspected-tool boundary, state-specific references, 19 unresolved blockers and exact zero counts.
- `receipt.json`: complete output and analysis-source hashes. The standalone verifier independently reparses raw structures and requires an external receipt SHA-256. Generation is standard-library/no-site-packages deterministic, validates disjoint output paths, stages in a sibling directory, and atomically replaces only a validated Wave 14 dossier. Adversarial tests cover mapping, occupancy, altloc, high-B/context, native-relabeling, coordinated Wave 13 state substitution, stale success, gate drift, safe output and clean regeneration.

**Claim boundary:** template feasibility is blocked. No models, eligible states, docking, pose recovery, affinity, selectivity, iris efficacy, safety, reversibility, PK, clinical readiness, dose/regimen or human/animal-use recommendation is established.
"""


def assert_no_unsupported_claims(text: str, label: str) -> None:
    normalized = re.sub(r"\s+", " ", text.lower())
    clauses = re.split(r"[.!?;\n]+|\b(?:but|however|nevertheless|nonetheless|yet)\b", normalized)
    micro = [piece for clause in clauses for piece in clause.split(",")]
    item = r"(?:pose\s+recovery|affinity|selectivity|iris\s+efficacy|safety|reversibility|pharmacokinetics|pk|tissue\s+distribution)"
    combined = item + r"(?:\s*,\s*" + item + r")*(?:\s*,?\s*(?:and|or)\s*" + item + r")?\s+(?:established|validated|achieved|confirmed|demonstrated|passed|successful)\b"
    count = r"(?:\d+|zero|one|two|three|four|five|six|seven|eight|nine|ten|eleven|twelve|thirteen|fourteen|fifteen|sixteen|seventeen|eighteen|nineteen|twenty|thirty|forty|fifty|hundred)"
    patterns = [
        r"\b(?:docking|redocking|modeling|modelling)(?:\s+\w+){0,2}\s+(?:has|have)\s+(?:succeeded|completed|validated|passed|generated)\b",
        r"\b(?:docking|redocking|modeling|modelling)\s+(?:succeeded|successful|completed|validated|passed)\b",
        r"\b(?:docking|redocking|modeling|modelling)\s+(?:was|is|were|are)\s+(?:succeeded|successful|completed|validated|passed)\b",
        r"\b" + count + r"\s+(?:\w+\s+){0,2}models?\s+(?:were|was|are|is|has|have)?\s*(?:generated|completed|produced|built)\b",
        r"\bmodels?\s+(?:(?:were|was|are|is)\s+)?(?:generated|completed|produced|built)\b",
        r"\b(?:a|an|" + count + r")\s+(?:\w+\s+){0,2}candidates?\s+(?:were|was|are|is|has|have)?\s*(?:promoted|advanced|selected)\b",
        r"\bcandidates?\s+(?:(?:were|was|are|is)\s+)?(?:promoted|advanced|selected)\b",
        combined, r"\b(?:safe|harmless)\s+(?:for|in)\s+(?:humans?|animals?)\b",
        r"\brecommended\s+(?:dose|doses|dosing|regimen|regimens)\b", r"\bclinically\s+ready\b",
    ]
    def check(clause: str, pattern: str) -> None:
        for match in re.finditer(pattern, clause):
            if re.search(r"(?:^|\s)(?:no|not|never|without)$", clause[:match.start()].strip()):
                continue
            raise ValueError(f"unsupported affirmative claim in {label}: {match.group(0)}")
    for clause in clauses: check(clause, combined)
    for clause in micro:
        for pattern in patterns: check(clause, pattern)


def validate_public_documentation(repo_root: Path, expected_receipt_sha256: str | None = None) -> None:
    root = repo_root.resolve()
    root_readme, analysis_readme = root / "README.md", root / "analysis" / "README.md"
    workflow = root / ".github" / "workflows" / "bace-template-feasibility.yml"
    report = root / "analysis" / "bace-template-feasibility-run-2026-12-16" / "BACE_TEMPLATE_FEASIBILITY.md"
    for path in [root_readme, analysis_readme, workflow, report]: require(path.is_file() and path.stat().st_size > 0, f"required public documentation/link target missing: {path}")
    root_text, analysis_text, workflow_text = root_readme.read_text(), analysis_readme.read_text(), workflow.read_text()
    root_section = "- **Wave 14" + root_text.split("- **Wave 14", 1)[1].split("- **Wave 13", 1)[0] if "- **Wave 14" in root_text and "- **Wave 13" in root_text else ""
    analysis_output = "- [Wave 14" + analysis_text.split("- [Wave 14", 1)[1].split("\n", 1)[0] + "\n\n" if "- [Wave 14" in analysis_text else ""
    analysis_verification = "## Verify the Wave 14" + analysis_text.split("## Verify the Wave 14", 1)[1].split("## Verify the Wave 13", 1)[0] if "## Verify the Wave 14" in analysis_text and "## Verify the Wave 13" in analysis_text else ""
    normalized_analysis_section = re.sub(r"--receipt-sha256 [0-9a-f]{64}", "--receipt-sha256 <release-receipt-sha256>", analysis_output + analysis_verification)
    require(sha_bytes(root_section.encode()) == EXPECTED_ROOT_WAVE14_SECTION_SHA256, "root README exact Wave 14 section hash drift")
    require(sha_bytes(normalized_analysis_section.encode()) == EXPECTED_ANALYSIS_WAVE14_SECTION_SHA256, "analysis README exact Wave 14 section hash drift")
    require("(analysis/bace-template-feasibility-run-2026-12-16/BACE_TEMPLATE_FEASIBILITY.md)" in root_text, "root README Wave 14 report link drift")
    require("(bace-template-feasibility-run-2026-12-16/BACE_TEMPLATE_FEASIBILITY.md)" in analysis_text, "analysis README Wave 14 report link drift")
    require(all(text in root_text for text in ["Wave 14", "TEMPLATE_FEASIBILITY_BLOCKED", "0 generated models", "0 eligible states", "0 executable planned docking runs", "0 actual docking runs", "19 Wave 13 blockers", "14/85/21"]), "root README Wave 14 claim boundaries drift")
    require(all(text in analysis_text for text in ["Wave 14", "TEMPLATE_FEASIBILITY_BLOCKED", "`0` generated models", "`0` eligible states", "`0` executable planned docking runs", "`0` actual docking runs", "`19` Wave 13 blockers", "14/85/21"]), "analysis README Wave 14 claim boundaries drift")
    analysis_pins = re.findall(r"analysis/verify_bace_template_feasibility\.py\s*\\?\s*--receipt-sha256 ([0-9a-f]{64})", analysis_text)
    commands = re.findall(r"(?m)^[ \t]*run:[ \t]*(python -B analysis/verify_bace_template_feasibility\.py --receipt-sha256 ([0-9a-f]{64}) --json)[ \t]*$", workflow_text)
    tests = re.findall(r"(?m)^[ \t]*run:[ \t]*(python -B -m unittest analysis\.test_bace_template_feasibility -v)[ \t]*$", workflow_text)
    historical_dependencies = "python -m pip install --only-binary=:all: numpy scipy matplotlib rdkit pypdf==7.3.1"
    require(workflow_text.count("name: Install offline scientific dependencies") == 1 and workflow_text.count(historical_dependencies) == 1, "CI historical unified/explorer dependency provisioning drift")
    wave13_commands = re.findall(r"(?m)^[ \t]*run:[ \t]*python -B analysis/verify_bace_receptor_state_policy\.py --receipt-sha256 c6c8476d725a6a58759f976311bcb72aec8d847411cc7889e7eb656ad9cad2fe --json[ \t]*$", workflow_text)
    wave13_tests = re.findall(r"(?m)^[ \t]*run:[ \t]*python -B -m unittest analysis\.test_bace_receptor_state_policy -v[ \t]*$", workflow_text)
    unified_commands = re.findall(r"(?m)^[ \t]*run:[ \t]*python -B analysis/verify_wave_receipts\.py --check-explorer --json[ \t]*$", workflow_text)
    unified_tests = re.findall(r"(?m)^[ \t]*run:[ \t]*python -B -m unittest analysis\.test_verify_wave_receipts -v[ \t]*$", workflow_text)
    require(len(commands) == len(tests) == len(wave13_commands) == len(wave13_tests) == len(unified_commands) == len(unified_tests) == 1, "CI must contain unique Wave 14, pinned Wave 13 and unified verification/test lanes")
    require(len(analysis_pins) == 1 and analysis_pins[0] == commands[0][1], "analysis README/CI receipt pin agreement drift")
    if expected_receipt_sha256 is not None: require(analysis_pins[0] == expected_receipt_sha256, "external receipt SHA does not match analysis README/CI pin")
    require("analysis.test_bace_template_feasibility" in analysis_text and "branches: [main, wave14-template-feasibility-2026-12-16]" in workflow_text and "PENDING" not in workflow_text, "public test/CI branch/pin drift")
    assert_no_unsupported_claims(root_text, "root README")
    assert_no_unsupported_claims(analysis_text, "analysis README")


def verify_native_66F_reference() -> None:
    data = read_raw("7D5B")
    ligand = [a for a in data["atoms"] if a["chain"] == "A" and a["resname"] == "66F" and a["resseq"] == "401" and a["entity_id"] == "3" and a["group"] == "HETATM"]
    canonical = [{"atom": a["atom"], "element": a["element"], "xyz": a["xyz"]} for a in ligand]
    coordinate_hash = sha_bytes(json.dumps(sorted(canonical, key=lambda row: row["atom"]), separators=(",", ":")).encode())
    require(len(ligand) == 28 and not any(a["altloc"] for a in ligand) and all(a["occupancy"] == 1.0 for a in ligand) and coordinate_hash == "448c9e6ab823bd38d022e1440ad9656b7440a7fabc712bb4e00d3c314ef1a4e0", "7D5B native 66F identity/coordinate drift")
    pose = SOURCE / "reference-poses" / "7D5B_66F.sdf"
    require(sha(pose) == "43670fc866441d40e64bc415c68ebfb4837d641dedd8c2b23652b537115dc037", "7D5B reference-pose hash drift")
    lines = pose.read_text().splitlines()
    require(int(lines[3][0:3]) == 28, "7D5B reference atom count drift")
    for index, atom in enumerate(ligand):
        xyz = [float(lines[4 + index][0:10]), float(lines[4 + index][10:20]), float(lines[4 + index][20:30])]
        require(dist(xyz, atom["xyz"]) < 1e-9, "7D5B reference frame substitution")


def verify_dossier(dossier: Path = DEFAULT_DOSSIER, repo_root: Path = REPO_ROOT, expected_receipt_sha256: str | None = None) -> dict[str, Any]:
    dossier = dossier.resolve()
    receipt_path = dossier / "receipt.json"
    receipt_sha = sha(receipt_path)
    if expected_receipt_sha256 is not None:
        require(valid_hash(expected_receipt_sha256), "expected receipt SHA-256 must be 64 lowercase hexadecimal characters")
        require(receipt_sha == expected_receipt_sha256, "receipt SHA-256 mismatch")
    receipt = load_schema(dossier, "receipt.json")
    require(receipt["wave"] == 14 and receipt["date"] == "2026-12-16" and receipt["base_commit"] == BASE_COMMIT and receipt["branch"] == BRANCH and receipt["status"] == "TEMPLATE_FEASIBILITY_BLOCKED", "receipt wave/date/identity/status drift")
    require(receipt["acceptance_passed"] is False and receipt["claim_flags"] == expected_claim_flags(), "receipt acceptance/complete claim-flag mapping drift")
    require([receipt[key] for key in ["generated_model_count", "eligible_state_count", "executable_planned_docking_run_count", "actual_docking_run_count"]] == [0, 0, 0, 0] and not receipt["docking_executed"] and not receipt["candidate_promotion_allowed"] and receipt["conditional_future_model_cap"] == 30, "receipt model/state/run accounting drift")
    require(receipt["historical_wave13"] == {"manifest_sha256": WAVE13_MANIFEST_SHA256, "receipt_sha256": WAVE13_RECEIPT_SHA256, "independent_structural_blocker_count": 19, "manifest_unchanged": True} and receipt["wave13_independent_structural_blocker_count"] == 19, "Wave 13 receipt accounting drift")
    require(receipt["unified_wave_accounting"] == {"additive_template_feasibility_receipt": True, "included_in_unified_numerical_wave_count": False, "existing_unified_counts_expected": {"runs": 14, "outputs": 85, "tracked_input_pins": 21}, "unified_wave_receipt_counts_modified": False}, "unified accounting drift")
    actual_files = {p.relative_to(dossier).as_posix() for p in dossier.rglob("*") if p.is_file() and p != receipt_path}
    actual_dirs = {p.relative_to(dossier).as_posix() for p in dossier.rglob("*") if p.is_dir()}
    require(sha_bytes("\n".join(sorted(actual_files)).encode()) == EXPECTED_FILE_SET_SHA256 and sha_bytes("\n".join(sorted(actual_dirs)).encode()) == EXPECTED_DIRECTORY_SET_SHA256, "verifier-owned file/directory inventory pins drift")
    require(receipt["expected_file_inventory"] == sorted(actual_files) and set(receipt["outputs"]) == actual_files, "receipt inventory drift")
    for relative, expected in receipt["outputs"].items():
        path = (dossier / relative).resolve()
        require(relative and not relative.startswith("/") and ".." not in Path(relative).parts and path.is_relative_to(dossier) and path.is_file() and path.stat().st_size > 0 and expected == meta(path), f"missing/empty/hash-drift output: {relative}")
    require(set(receipt["analysis_sources"]) == SOURCE_SCRIPTS, "analysis source inventory drift")
    for relative, digest in receipt["analysis_sources"].items():
        path = (repo_root / relative).resolve()
        require(path.is_file() and valid_hash(digest) and sha(path) == digest, f"analysis source hash drift: {relative}")
    validate_public_documentation(repo_root, expected_receipt_sha256)
    for relative in SCHEMAS:
        if relative != "receipt.json": load_schema(dossier, relative)
    require(sha(dossier / "BACE_TEMPLATE_FEASIBILITY.md") == EXPECTED_REPORT_SHA256, "verifier-owned report hash drift")
    require(load_strict(dossier / "provenance" / "scientific-driver-execution.log") == {"actual_docking_runs": 0, "coordinate_modeling_invoked": False, "docking_executed": False, "eligible_states": 0, "executable_planned_docking_runs": 0, "generated_models": 0, "network_access": False, "receptor_repair_or_conversion_invoked": False, "software_installed": False, "status": "TEMPLATE_FEASIBILITY_BLOCKED", "wave13_blockers_retained": 19}, "scientific-driver execution semantics drift")
    verify_native_66F_reference()
    derived = derive_documents()
    for relative, expected in derived.items(): require(load_schema(dossier, relative) == expected, f"independently rederived document drift: {relative}")
    require(receipt["historical_preservation"] == {wave: derived["historical-preservation.json"][wave] for wave in ["wave11", "wave12", "wave13"]}, "historical tree preservation drift")
    require(receipt["structure_identity_pins"] == {pdb: {"raw_mmcif_sha256": RAW_SHA256[pdb]} for pdb in PDBS}, "receipt raw structure pins drift")
    report = (dossier / "BACE_TEMPLATE_FEASIBILITY.md").read_text()
    require(report == expected_report(derived["template_coverage_inventory.json"], derived["historical-preservation.json"]), "independently rendered canonical report drift")
    require("Status: TEMPLATE_FEASIBILITY_BLOCKED" in report and "Generated models: 0" in report and "actual docking runs: 0" in report and "19 Wave 13 blockers" in report, "report required-boundary text drift")
    assert_no_unsupported_claims(report, "generated report")
    return {"ok": True, "receipt_sha256": receipt_sha, "status": "TEMPLATE_FEASIBILITY_BLOCKED", "generated_models": 0, "eligible_states": 0, "executable_planned_docking_runs": 0, "actual_docking_runs": 0, "candidate_promotion_allowed": False, "wave13_blockers_verified": 19, "raw_structures_reparsed": 11, "files_verified": len(receipt["outputs"]) + 1}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dossier", type=Path, default=DEFAULT_DOSSIER)
    parser.add_argument("--receipt-sha256", required=True)
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()
    print(json.dumps(verify_dossier(args.dossier, expected_receipt_sha256=args.receipt_sha256), indent=2))


if __name__ == "__main__":
    main()
