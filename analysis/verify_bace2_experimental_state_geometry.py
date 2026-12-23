#!/usr/bin/env python3
"""Independent offline verifier for additive Wave20 experimental-state geometry.

Raw pinned 7D5B/7D2V mmCIF and native 66F reference SDF are reparsed on every
run. All scientific records are recomputed without importing the generator.
Only standard-library deterministic measurements are used; unavailable numeric
restraints or independent validators are UNRESOLVED, never a geometry pass.
"""
from __future__ import annotations

import argparse
import contextlib
import copy
import hashlib
import itertools
import json
import math
import os
import re
import shutil
import socket
import tempfile
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
OUT_REL = "analysis/bace2-experimental-state-geometry-run-2026-12-21"
TRUSTED_POLICY_REL = "analysis/bace2_experimental_state_geometry_policy.json"
# Independent review pin: intentional policy revisions require updating this constant explicitly.
TRUSTED_POLICY_SHA256 = "c838c60c1b71e12dbabc209d8448b8280de02309c0cbb9e5636eb23d68758d7b"
DEFAULT_DOSSIER = REPO_ROOT / OUT_REL
BASE_COMMIT = "0ac1467eef599c3c87950d2140e2248f5b0f7d44"
BRANCH = "wave20-bace2-experimental-state-geometry-2026-12-21"  # SECRETS-GUARD-IGNORE: public wave branch label
STATUS = "BACE2_EXPERIMENTAL_STATE_GEOMETRY_COMPLETE_PREPARATION_BLOCKED"
RAW_REL = "analysis/bace-pair-readiness-run-2026-12-15/raw/structures"
POSE_REL = "analysis/bace-pair-readiness-run-2026-12-15/reference-poses"
RAW_SHA256 = {
    "7D5B": "0e65b557e095a3b19adcee48d97f87897c329ea953090bcba555d30331098f6f",
    "7D2V": "2ae0b06b2f2f787eb5e6e1c1daea7b858e239c47c68c5179e345d6b17ae9735c",
}
POSE_SHA256 = {
    "7D5B": "43670fc866441d40e64bc415c68ebfb4837d641dedd8c2b23652b537115dc037",
    "7D2V": "ff026450faa07cba75e3541347a2061e70ca757ec009939c1e5ed33dee3dc946",
}
NATIVE_COORDINATE_SHA256 = {
    "7D5B": "448c9e6ab823bd38d022e1440ad9656b7440a7fabc712bb4e00d3c314ef1a4e0",
    "7D2V": "ccb76b72647a403120a8f5ed3266d7599ad3588bdbeef8da36557e7848cdbd88",
}
LIGAND_SPEC = {"7D5B": ("401", "3"), "7D2V": ("506", "4")}
ALTLOCS = (
    (134, "ILE"), (245, "THR"), (33, "GLU"), (36, "ILE"), (44, "GLN"),
    (101, "VAL"), (110, "SER"), (141, "THR"), (148, "SER"), (158, "THR"),
    (168, "MET"), (265, "SER"), (307, "ARG"), (320, "GLN"), (373, "GLU"),
)
HEAVY = {
    "ALA": {"N", "CA", "C", "O", "CB"}, "ARG": {"N", "CA", "C", "O", "CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"},
    "ASN": {"N", "CA", "C", "O", "CB", "CG", "OD1", "ND2"}, "ASP": {"N", "CA", "C", "O", "CB", "CG", "OD1", "OD2"},
    "CYS": {"N", "CA", "C", "O", "CB", "SG"}, "GLN": {"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "NE2"},
    "GLU": {"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "OE2"}, "GLY": {"N", "CA", "C", "O"},
    "HIS": {"N", "CA", "C", "O", "CB", "CG", "ND1", "CD2", "CE1", "NE2"},
    "ILE": {"N", "CA", "C", "O", "CB", "CG1", "CG2", "CD1"}, "LEU": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2"},
    "LYS": {"N", "CA", "C", "O", "CB", "CG", "CD", "CE", "NZ"}, "MET": {"N", "CA", "C", "O", "CB", "CG", "SD", "CE"},
    "PHE": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"}, "PRO": {"N", "CA", "C", "O", "CB", "CG", "CD"},
    "SER": {"N", "CA", "C", "O", "CB", "OG"}, "THR": {"N", "CA", "C", "O", "CB", "OG1", "CG2"},
    "TRP": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"},
    "TYR": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"}, "VAL": {"N", "CA", "C", "O", "CB", "CG1", "CG2"},
}
BACKBONE = {"N", "CA", "C", "O", "OXT"}
PARTIAL_WATER_IDS = ["501", "636", "684", "702", "756", "779", "798", "800", "801", "807", "821", "850", "854"]
DISPLACED_WATER_IDS = ["502", "534", "560", "571", "579", "580", "587", "648", "658", "727", "793", "797"]
CANDIDATE_CODES = ("AA", "AB", "BA", "BB")
EXPECTED_NATIVE_CONTACT_PAIRS = {"AA": 186, "AB": 186, "BA": 179, "BB": 179}
EXPECTED_WATER_CONTACT_PAIRS = {"AA": 3186, "AB": 3188, "BA": 3188, "BB": 3190}
EXPECTED_WATER_HEAVY_CONTACT_PAIRS = {"AA": 0, "AB": 0, "BA": 0, "BB": 0}
EXPECTED_UNIQUE_WATER_CONTACTS = {"AA": 349, "AB": 349, "BA": 349, "BB": 349}
EXPECTED_UNIQUE_WATER_HEAVY_CONTACTS = {"AA": 0, "AB": 0, "BA": 0, "BB": 0}
OLD_UNSUPPORTED_PLANNING_VALUES = {
    "candidate_native_contact_pairs": {"AA": 218, "AB": 230, "BA": 159, "BB": 187},
    "candidate_receptor_positive_water_contact_pairs": {"AA": 238, "AB": 268, "BA": 192, "BB": 222},
    "candidate_receptor_water_heavy_atom_contact_pairs_2_2A": {"AA": 20, "AB": 48, "BA": 0, "BB": 16},
}
EXPECTED_CONTROLS = {
    "target_uniform_altloc_heavy_atoms": {"A": 117, "B": 117},
    "target_altloc_residues": 15, "target_occupancies": [0.5, 0.5],
    "polymer_C_N_bond_length_measurements": 60,
    "polymer_covalent_or_1_3_excluded_pairs_2_2A": 60,
    "nonbonded_direct_heavy_overlap_pairs_2_2A": 0,
    "ILE134_contacts": {"A": 8, "B": 1}, "ILE134_minima_angstrom_4dp": {"A": 3.6606, "B": 3.7172},
    "THR245_contacts": {"A": 14, "B": 14}, "THR245_minima_angstrom_4dp": {"A": 3.3141, "B": 3.4723},
    "candidate_native_contact_pairs": EXPECTED_NATIVE_CONTACT_PAIRS,
    "candidate_receptor_positive_water_contact_pairs": EXPECTED_WATER_CONTACT_PAIRS,
    "candidate_receptor_water_heavy_atom_contact_pairs_2_2A": EXPECTED_WATER_HEAVY_CONTACT_PAIRS,
    "candidate_receptor_positive_water_unique_counts": EXPECTED_UNIQUE_WATER_CONTACTS,
    "candidate_receptor_water_heavy_atom_unique_counts_2_2A": EXPECTED_UNIQUE_WATER_HEAVY_CONTACTS,
    "target_positive_waters": 355,
    "target_full_waters": 342, "target_partial_waters": 13, "target_displaced_sensitivity_waters": 12,
    "helper_chain_D_waters": 180, "BACE1_blank_altloc_residues": 0,
    "BACE1_positive_waters": 231, "BACE1_displaced_sensitivity_waters": 9,
}
THRESHOLDS = {
    "native_contact_max_angstrom_inclusive": 4.5, "heavy_overlap_max_angstrom_inclusive": 2.2,
    "water_contact_max_angstrom_inclusive": 4.5, "water_clash_max_angstrom_inclusive": 2.2,
    "water_displacement_sensitivity_max_angstrom_inclusive": 5.0,
    "intraresidue_nonbonded_minimum_graph_separation": 3,
    "native_sdf_coordinate_identity_tolerance_angstrom": 1e-9,
    "thresholds_were_tuned_after_outcomes": False, "geometry_pass_thresholds": None,
    "cis_trans_classification_thresholds": None, "chirality_pass_threshold": None, "planarity_pass_threshold": None,
}
WAVE12 = "analysis/bace-verubecestat-redocking-run-2026-12-15"
WAVE13 = "analysis/bace-receptor-state-policy-run-2026-12-16"
HISTORICAL = {
    "wave12": (WAVE12, "b27ccfde8c95f3d277d51b572943e37423a5041118a332d3c7d361be5728f237"),
    "wave13": (WAVE13, "c6c8476d725a6a58759f976311bcb72aec8d847411cc7889e7eb656ad9cad2fe"),
    "wave14": ("analysis/bace-template-feasibility-run-2026-12-16", "1dd55035fcc2039378de45c08c77f0bd65d803433b95e664e9b5a8240b2dc6c5"),
    "wave15": ("analysis/bace-expanded-donor-run-2026-12-16", "5f747f44c789636ffbd2c8b930d38d6f1bdc9918ff0844413e4a67d052eabfd5"),
    "wave16_hypotheses": ("analysis/bace-esmfold2-hypotheses-run-2026-12-17", "bedc4fec1162d00866fa0f0ffca5b37b3575d663e231af3e0b07f18a46609384"),
    "wave16_refinement": ("analysis/bace-esmfold2-refinement-run-2026-12-17", "92f3fbaf8b02cf045db85461e31f6cdf59f9a881f92b68192391852fb7f9d68a"),
    "wave17": ("analysis/bace2-donor-census-run-2026-12-18", "7b1bc4d384cdf96b5b98ba007cb1e68e02966e841e24dd5114432777943882dc"),
    "wave18": ("analysis/bace-missing-segment-envelope-run-2026-12-18", "1616791f83feb373285ea9afa74f284062f193766e9794dce5f49994f74f350e"),
    "wave19": ("analysis/bace2-raw-state-audit-run-2026-12-19", "a0913d137b466e37c332b576f36ac77612da57cada692058111b43c7aca55088"),
    "pair_readiness": ("analysis/bace-pair-readiness-run-2026-12-15", "030036b46a87025b8144088ac8054b55462a17f2d423f8ba39a1e4832f1428ab"),
}
# Independently derived from git archive at BASE_COMMIT, never from current output.
EXPECTED_HISTORICAL_TREES = {
    "wave12": {"file_count": 43, "tree_sha256": "d85345f9dcb16218aba04dc0763ec58ee8ab16db0f7fcd1263ae841c5f3a2843"},
    "wave13": {"file_count": 20, "tree_sha256": "b9637b5a7d992fc6fe394facc45674fedb531e72a6d01f7fd4d481718f95073c"},
    "wave14": {"file_count": 16, "tree_sha256": "4716777fab79a4ddca3b5fa58c8a175f5ee9d635d1134f31d37d6109b6afed29"},
    "wave15": {"file_count": 13, "tree_sha256": "724ab8a5e669151f9722aa2261754f56e1a5bdc27d458e344d8519c17ae77ba3"},
    "wave16_hypotheses": {"file_count": 7, "tree_sha256": "07f39400f6dbc5bbd986c43660bf7a5c6c85f2eb67e1c1e1285d00f931e96d9a"},
    "wave16_refinement": {"file_count": 8, "tree_sha256": "f1f40f0a0e09b654987a4dc12f7ff045b61f2a2eb7379efaa61d64417899e669"},
    "wave17": {"file_count": 18, "tree_sha256": "6eb9aec4943f5f622bfa2f407366a1aa7f5d7f366b7fac50e5ccf109033f8ae1"},
    "wave18": {"file_count": 28, "tree_sha256": "15c21bfdd0e475a924232be84cf19ff77690d5d1d3fc1a21c32b5848c50697d2"},
    "wave19": {"file_count": 17, "tree_sha256": "40302966a5499f222a4e7784abbd2fcc77cddcec44f4b4cc14a10bd268d428d2"},
    "pair_readiness": {"file_count": 203, "tree_sha256": "9d7ba9a30a2ad352303cc697260fed1ea346148ab54f8f4b847f8c73c0c9c913"},
}
HISTORICAL_PINNED_FILE_COUNT = sum(row["file_count"] for row in EXPECTED_HISTORICAL_TREES.values())
SEEDS = [20261215, 20261216, 20261217, 20261218]
HEX64 = re.compile(r"^[0-9a-f]{64}$")
GENERATED_FILES = {
    "BACE2_EXPERIMENTAL_STATE_GEOMETRY.md", "run_manifest.json", "source_provenance.json", "geometry_policy.json",
    "local_state_geometry.json", "candidate_state_assessment.json", "native_control_comparison.json",
    "water_state_assessment.json", "planning_control_correction.json", "blocker_register.json", "model_uncertainty_policy.json",
    "raw_outputs/no_actions.json", "verification/independent_verification.json", "verification/mutation_results.json",
}
SOURCE_SCRIPTS = {
    "analysis/run_bace2_experimental_state_geometry.py", "analysis/verify_bace2_experimental_state_geometry.py",
    "analysis/test_bace2_experimental_state_geometry.py", TRUSTED_POLICY_REL,
}
POLICY_TOP_LEVEL_KEYS = {
    "date", "expected_raw_controls", "measurement_rules", "next_modeling_scope", "policy_version",
    "predeclared_before_outcome_computation", "preservation_requirements", "schema", "scope", "status_rules", "thresholds", "wave",
}
POLICY_STATUS_RULE_KEYS = {
    "LOCAL_HEAVY_GEOMETRY_ADMISSIBLE_ONLY", "MEASURED_NOT_INDEPENDENTLY_VALIDATED", "UNRESOLVED",
    "all_atom_clash_validation_claimed", "candidate", "independent_validator_provisioned", "molprobity_score_invented",
    "quality_rank_or_affinity_or_selectivity_inferred", "whole_receptor_geometry_validation_claimed",
}
SCHEMAS = {name: f"reversible-iris-color-change/bace-wave20-{Path(name).stem.replace('_', '-')}/2" for name in GENERATED_FILES}
SCHEMAS.update({
    "BACE2_EXPERIMENTAL_STATE_GEOMETRY.md": "reversible-iris-color-change/bace-wave20-canonical-report/2",
    "run_manifest.json": "reversible-iris-color-change/bace-wave20-run-manifest/2",
    "geometry_policy.json": "reversible-iris-color-change/bace-wave20-geometry-policy/3",
    "raw_outputs/no_actions.json": "reversible-iris-color-change/bace-wave20-no-actions/2",
    "verification/independent_verification.json": "reversible-iris-color-change/bace-wave20-independent-verification/2",
    "verification/mutation_results.json": "reversible-iris-color-change/bace-wave20-mutation-results/2",
    "receipt.json": "reversible-iris-color-change/bace-wave20-receipt/2",
})
ATOM_KEY_FIELDS = (
    "entry", "model", "group", "auth_chain", "label_chain", "entity_id", "auth_resname", "label_resname",
    "auth_seq", "label_seq", "insertion_code", "atom", "altloc",
)
MUTATION_CASES = (
    "altloc_substitution", "altloc_deletion", "altloc_coordinate_averaging", "altloc_A_promotion",
    "zero_occupancy_altloc", "CA_chirality_inversion", "CB_chirality_inversion", "bond_length_corruption",
    "bond_angle_corruption", "planarity_corruption", "cis_trans_corruption", "direct_heavy_overlap",
    "polymer_1_3_overlap_excluded", "interresidue_nonbonded_overlap_injection", "missing_restraints", "unavailable_independent_validator", "native_ligand_substitution", "native_frame_substitution",
    "native_reference_substitution", "candidate_contact_substitution", "candidate_water_substitution",
    "partial_water_promotion", "local_pass_to_global_eligibility", "donor_clearance_transfer", "UNKNOWN_to_clearance",
    "model_counter_contradiction", "refinement_counter_contradiction", "conversion_counter_contradiction",
    "docking_counter_contradiction", "promotion_counter_contradiction", "new_candidate_combination_enumeration",
    "duplicate_local_record", "reordered_local_records", "truncated_local_records", "duplicate_candidate_record",
    "reordered_candidate_records", "truncated_candidate_records", "helper_chain_water_merge", "duplicate_JSON_key",
    "nonfinite_JSON_constant", "stale_receipt", "receipt_SHA_mismatch", "raw_mmCIF_hash_drift", "raw_SDF_hash_drift",
    "report_contradiction", "unexpected_output_file", "missing_output_file", "CIF_trailing_partial_row",
    "pair_count_vs_unique_water_count_substitution", "old_planning_native_value_substitution",
    "old_planning_water_pair_value_substitution", "old_planning_water_heavy_value_substitution",
    "planning_correction_record_contradiction", "CI_comment_noop_substitution", "CI_command_deletion",
    "CI_command_reordering", "public_pin_cross_file_drift", "pair_readiness_receipt_edit",
    "listed_history_file_addition", "listed_history_file_deletion", "listed_history_content_edit",
    "stored_local_geometry_tamper", "stored_independent_verification_tamper",
    "geometry_policy_status_drift", "geometry_policy_predeclaration_drift", "trusted_policy_semantic_drift",
    "source_provenance_tamper", "native_control_comparison_tamper", "model_uncertainty_policy_tamper",
    "root_readme_receipt_pin_drift", "no_action_boundary_contradictions",
    "generator_source_drift", "verifier_source_drift", "focused_test_source_drift",
    "mutation_evidence_contradiction",
)


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def no_duplicate_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    result: dict[str, Any] = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key: {key}")
        result[key] = value
    return result


def no_nonfinite_constant(token: str) -> None:
    raise ValueError(f"nonfinite JSON constant: {token}")


def finite_json_float(token: str) -> float:
    value = float(token)
    require(math.isfinite(value), f"nonfinite JSON number: {token}")
    return value


def load(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=no_duplicate_keys,
                      parse_constant=no_nonfinite_constant, parse_float=finite_json_float)


def json_bytes(value: Any) -> bytes:
    return (json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")


def bounded_diagnostic_segment(value: Any, limit: int = 96) -> str:
    text = str(value)
    if len(text) <= limit:
        return text
    suffix = f"...<{sha_bytes(text.encode('utf-8', 'replace'))[:12]}>"
    return text[:max(1, limit - len(suffix))] + suffix


def drift_paths(stored: Any, fresh: Any, root: str, *, limit: int = 8, max_depth: int = 12) -> list[str]:
    """Return deterministic bounded nested paths without dumping artifact values."""
    paths: list[str] = []

    def visit(old: Any, new: Any, path: str, depth: int) -> None:
        if len(paths) >= limit:
            return
        if depth > max_depth:
            paths.append(f"{path}.<max-depth>")
            return
        if type(old) is not type(new):
            paths.append(path)
            return
        if isinstance(old, dict):
            for key in sorted(set(old) | set(new)):
                child = f"{path}.{bounded_diagnostic_segment(key)}"
                if key not in old or key not in new:
                    paths.append(child)
                else:
                    visit(old[key], new[key], child, depth + 1)
                if len(paths) >= limit:
                    break
            return
        if isinstance(old, list):
            if len(old) != len(new):
                paths.append(f"{path}.length")
            for index in range(min(len(old), len(new))):
                visit(old[index], new[index], f"{path}[{index}]", depth + 1)
                if len(paths) >= limit:
                    break
            return
        if old != new:
            paths.append(path)

    visit(stored, fresh, root, 0)
    return paths


def require_no_drift(stored: Any, fresh: Any, root: str, message: str) -> None:
    if stored != fresh:
        raise ValueError(f"{message}: {drift_paths(stored, fresh, root)}")


def json_failure_payload(exc: Exception) -> dict[str, Any]:
    """Return one deterministic JSON-safe failure bounded below 16 KiB."""
    message = str(exc)
    if len(message) > 2048:
        message = bounded_diagnostic_segment(message, 2048)
    payload = {"ok": False, "error": {"type": bounded_diagnostic_segment(type(exc).__name__), "message": message}}
    if len(json.dumps(payload, sort_keys=True).encode("utf-8")) > 16 * 1024:
        payload["error"]["message"] = bounded_diagnostic_segment(message, 192)
    require(len(json.dumps(payload, sort_keys=True).encode("utf-8")) <= 16 * 1024, "JSON failure diagnostic exceeds 16 KiB")
    return payload


def sha_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha(path: Path) -> str:
    return sha_bytes(path.read_bytes())


def meta(path: Path) -> dict[str, Any]:
    return {"bytes": path.stat().st_size, "sha256": sha(path)}


def tree_record(root: Path) -> dict[str, Any]:
    files = sorted(path for path in root.rglob("*") if path.is_file())
    digest = sha_bytes("".join(f"{path.relative_to(root).as_posix()}\0{sha(path)}\n" for path in files).encode())
    return {"file_count": len(files), "tree_sha256": digest}


def valid_hash(value: Any) -> bool:
    return isinstance(value, str) and HEX64.fullmatch(value) is not None


def clean(value: str | None) -> str:
    return "" if value in {None, "", ".", "?"} else value


def cif_tokens(text: str) -> list[tuple[str, int, str]]:
    """Tokenize whitespace/comments, quoted values and semicolon text fields."""
    tokens: list[tuple[str, int, str]] = []
    index = line = 0
    line = 1
    size = len(text)
    while index < size:
        char = text[index]
        if char in " \t\r\n":
            if char == "\n":
                line += 1
            index += 1
            continue
        if char == "#":
            end = text.find("\n", index)
            index = size if end < 0 else end
            continue
        if char == ";" and (index == 0 or text[index - 1] == "\n"):
            start_line, start = line, index + 1
            close = text.find("\n;", start)
            require(close >= 0, f"unterminated multiline CIF value at line {start_line}")
            close_end = text.find("\n", close + 1)
            if close_end < 0:
                close_end = size
            require(text[close + 1:close_end].strip() == ";", f"malformed multiline CIF terminator at line {start_line}")
            value = text[start:close]
            if value.startswith("\r\n"):
                value = value[2:]
            elif value.startswith("\n"):
                value = value[1:]
            tokens.append((value, start_line, "multiline"))
            line += text[index:close_end].count("\n")
            index = close_end
            continue
        start_line = line
        if char in "'\"":
            quote = char
            index += 1
            parts: list[str] = []
            closed = False
            while index < size:
                current = text[index]
                if current == quote and (index + 1 == size or text[index + 1] in " \t\r\n#"):
                    index += 1
                    closed = True
                    break
                parts.append(current)
                if current == "\n":
                    line += 1
                index += 1
            require(closed, f"unterminated quoted CIF value at line {start_line}")
            tokens.append(("".join(parts), start_line, "quoted"))
            continue
        start = index
        while index < size and text[index] not in " \t\r\n#":
            index += 1
        tokens.append((text[start:index], start_line, "unquoted"))
    return tokens


def cif_rows(text: str, category: str) -> list[dict[str, str]]:
    prefix = "_" + category + "."
    tokens = cif_tokens(text)
    found: list[dict[str, str]] = []
    cursor = 0
    while cursor < len(tokens):
        if tokens[cursor][0] != "loop_" or tokens[cursor][2] != "unquoted":
            cursor += 1
            continue
        cursor += 1
        columns: list[str] = []
        while cursor < len(tokens) and tokens[cursor][2] == "unquoted" and tokens[cursor][0].startswith(prefix):
            columns.append(tokens[cursor][0].split(".", 1)[1])
            cursor += 1
        if not columns:
            continue
        require(len(columns) == len(set(columns)), f"duplicate mmCIF column: {category}")
        values: list[str] = []
        while cursor < len(tokens):
            value, _, kind = tokens[cursor]
            if kind == "unquoted" and (value == "loop_" or value.startswith("_") or value.startswith("data_") or value.startswith("save_") or value == "stop_"):
                break
            values.append(value)
            cursor += 1
        require(len(values) % len(columns) == 0, f"incomplete trailing mmCIF {category} row")
        for offset in range(0, len(values), len(columns)):
            found.append(dict(zip(columns, values[offset:offset + len(columns)])))
    return found


def atom_record(pdb: str, row: dict[str, str]) -> dict[str, Any]:
    atom = {
        "entry": pdb, "atom_site_id": clean(row.get("id")), "model": clean(row.get("pdbx_PDB_model_num")) or "1",
        "group": clean(row.get("group_PDB")), "auth_chain": clean(row.get("auth_asym_id")),
        "label_chain": clean(row.get("label_asym_id")), "entity_id": clean(row.get("label_entity_id")),
        "auth_resname": clean(row.get("auth_comp_id")), "label_resname": clean(row.get("label_comp_id")),
        "auth_seq": clean(row.get("auth_seq_id")), "label_seq": clean(row.get("label_seq_id")),
        "insertion_code": clean(row.get("pdbx_PDB_ins_code")) or clean(row.get("PDB_ins_code")),
        "atom": clean(row.get("auth_atom_id")), "altloc": clean(row.get("label_alt_id")),
        "element": clean(row.get("type_symbol")).upper(), "occupancy": float(row["occupancy"]),
        "B_factor": float(row["B_iso_or_equiv"]),
        "xyz_angstrom": [float(row["Cartn_x"]), float(row["Cartn_y"]), float(row["Cartn_z"])],
    }
    require(all(math.isfinite(value) for value in [atom["occupancy"], atom["B_factor"], *atom["xyz_angstrom"]]),
            f"nonfinite raw atom value: {atom['atom_site_id']}")
    return atom


def atom_key(atom: dict[str, Any]) -> dict[str, Any]:
    return {field: atom[field] for field in ATOM_KEY_FIELDS}


def atom_sort_key(atom: dict[str, Any]) -> str:
    return json.dumps(atom_key(atom), sort_keys=True, separators=(",", ":"))


def validate_atoms(atoms: list[dict[str, Any]], pdb: str) -> None:
    ids = [atom["atom_site_id"] for atom in atoms]
    require(all(ids) and len(ids) == len(set(ids)), f"{pdb}: missing/duplicate atom_site id")
    keys = [atom_sort_key(atom) for atom in atoms]
    require(len(keys) == len(set(keys)), f"{pdb}: duplicate full atom identity")


def raw_path(repo_root: Path, pdb: str) -> Path:
    return repo_root / RAW_REL / f"{pdb}.cif"


def pose_path(repo_root: Path, pdb: str) -> Path:
    return repo_root / POSE_REL / f"{pdb}_66F.sdf"


def component_atom_elements(resname: str, atom_rows: list[dict[str, str]]) -> dict[str, str]:
    elements: dict[str, str] = {}
    for row in atom_rows:
        name = clean(row.get("atom_id"))
        element = clean(row.get("type_symbol")).upper()
        require(name and name not in elements, f"{resname}: duplicate/missing chemical-component atom identifier")
        require(element not in {"", "X", "UNK", "UNKNOWN"}, f"{resname}: unresolved chemical-component element metadata for {name}")
        elements[name] = element
    return elements


def component_attached_hydrogens(resname: str, heavy: set[str], atom_rows: list[dict[str, str]],
                                 bond_rows: list[dict[str, str]]) -> dict[str, list[str]]:
    """Attach only chem_comp_atom H/D rows; retain raw H2/H3 alternatives."""
    elements = component_atom_elements(resname, atom_rows)
    attached = {name: [] for name in heavy}
    for row in bond_rows:
        left, right = clean(row.get("atom_id_1")), clean(row.get("atom_id_2"))
        require(left in elements and right in elements, f"{resname}: unresolved chemical-component bond element metadata")
        if left in heavy and elements[right] in {"H", "D"}:
            attached[left].append(right)
        elif right in heavy and elements[left] in {"H", "D"}:
            attached[right].append(left)
    return {name: sorted(values) for name, values in attached.items()}


def read_entry(repo_root: Path, pdb: str, expected_raw_sha256: str | None = None) -> dict[str, Any]:
    path = raw_path(repo_root, pdb)
    require(sha(path) == (expected_raw_sha256 or RAW_SHA256[pdb]), f"{pdb}: raw mmCIF hash drift")
    text = path.read_text(encoding="utf-8")
    atoms = [atom_record(pdb, row) for row in cif_rows(text, "atom_site")]
    atoms = [atom for atom in atoms if atom["model"] == "1"]
    require(atoms, f"{pdb}: empty model-1 atom_site")
    validate_atoms(atoms, pdb)
    component_atoms = cif_rows(text, "chem_comp_atom")
    component_bonds = cif_rows(text, "chem_comp_bond")
    restraints: dict[str, Any] = {}
    for resname in HEAVY:
        atom_rows = [row for row in component_atoms if clean(row.get("comp_id")) == resname]
        bond_rows = [row for row in component_bonds if clean(row.get("comp_id")) == resname]
        elements = component_atom_elements(resname, atom_rows)
        heavy = {name for name, element in elements.items() if element not in {"H", "D"} and name != "OXT"}
        require(heavy == HEAVY[resname], f"{resname}: raw chemical-component heavy inventory mismatch")
        stereo = {clean(row.get("atom_id")): clean(row.get("pdbx_stereo_config")) for row in atom_rows}
        bonds = []
        for row in bond_rows:
            left, right = clean(row.get("atom_id_1")), clean(row.get("atom_id_2"))
            if left not in heavy or right not in heavy:
                continue
            ideal_text = clean(row.get("value_dist"))
            ideal = float(ideal_text) if ideal_text else None
            require(ideal is None or math.isfinite(ideal), f"{resname}: nonfinite ideal bond restraint")
            bonds.append({"atoms": sorted([left, right]), "value_order": clean(row.get("value_order")),
                          "aromatic": clean(row.get("pdbx_aromatic_flag")) == "Y", "ideal_length_angstrom": ideal})
        require(bonds, f"{resname}: missing raw heavy connectivity")
        attached_h = component_attached_hydrogens(resname, heavy, atom_rows, bond_rows)
        restraints[resname] = {"heavy_atoms": heavy, "stereo": stereo, "bonds": bonds,
                               "attached_hydrogens": attached_h,
                               "ideal_angle_restraints_available": False, "independent_validator_available": False}
    return {"pdb_id": pdb, "path": path, "atoms": atoms, "restraints": restraints}


def load_entries(repo_root: Path = REPO_ROOT) -> dict[str, dict[str, Any]]:
    return {pdb: read_entry(repo_root, pdb) for pdb in ("7D5B", "7D2V")}


def distance(left: list[float], right: list[float]) -> float:
    # Match the pinned Wave13 arithmetic exactly for full-record comparison.
    value = math.sqrt(sum((a - b) ** 2 for a, b in zip(left, right)))
    require(math.isfinite(value), "nonfinite distance measurement")
    return value


def coordinate_digest(atoms: list[dict[str, Any]]) -> str:
    canonical = [{"atom": atom["atom"], "element": atom["element"], "xyz": atom["xyz_angstrom"]} for atom in atoms]
    return sha_bytes(json.dumps(sorted(canonical, key=lambda row: row["atom"]), separators=(",", ":")).encode())


def native_ligand(entry: dict[str, Any], repo_root: Path, reference_override: Path | None = None) -> list[dict[str, Any]]:
    pdb = entry["pdb_id"]
    resseq, entity = LIGAND_SPEC[pdb]
    ligand = [atom for atom in entry["atoms"] if atom["group"] == "HETATM" and atom["auth_chain"] == "A"
              and atom["auth_resname"] == "66F" and atom["auth_seq"] == resseq and atom["entity_id"] == entity]
    require(len(ligand) == 28 and all(not atom["altloc"] and atom["occupancy"] == 1.0 and atom["element"] not in {"H", "D"} for atom in ligand),
            f"{pdb}: native 66F identity/occupancy drift")
    require(coordinate_digest(ligand) == NATIVE_COORDINATE_SHA256[pdb], f"{pdb}: native 66F coordinate drift")
    pose = reference_override or pose_path(repo_root, pdb)
    require(sha(pose) == POSE_SHA256[pdb], f"{pdb}: reference pose hash drift")
    lines = pose.read_text(encoding="utf-8").splitlines()
    count = int(lines[3][0:3])
    require(count == 28, f"{pdb}: native reference atom count drift")
    for index, atom in enumerate(ligand):
        line = lines[4 + index]
        xyz = [float(line[0:10]), float(line[10:20]), float(line[20:30])]
        require(line[31:34].strip().upper() == atom["element"], f"{pdb}: native reference element substitution")
        require(distance(xyz, atom["xyz_angstrom"]) < THRESHOLDS["native_sdf_coordinate_identity_tolerance_angstrom"],
                f"{pdb}: reference pose/frame substitution")
    return ligand


def protein(entry: dict[str, Any]) -> list[dict[str, Any]]:
    return [atom for atom in entry["atoms"] if atom["group"] == "ATOM" and atom["auth_chain"] == "A"
            and atom["auth_resname"] in HEAVY and atom["element"] not in {"H", "D"}]


def waters(entry: dict[str, Any], chain: str = "A") -> list[dict[str, Any]]:
    return [atom for atom in entry["atoms"] if atom["group"] == "HETATM" and atom["auth_chain"] == chain
            and atom["auth_resname"] == "HOH" and atom["atom"] == "O" and atom["element"] == "O"]


def state_id(resname: str, resseq: str, state: str) -> str:
    return f"7D5B:1:A:{resname}:{resseq}:{state}"


def angle_degrees(left: list[float], center: list[float], right: list[float]) -> float:
    a = [left[i] - center[i] for i in range(3)]
    b = [right[i] - center[i] for i in range(3)]
    na, nb = math.sqrt(sum(x * x for x in a)), math.sqrt(sum(x * x for x in b))
    require(na > 0 and nb > 0, "degenerate angle measurement")
    cosine = max(-1.0, min(1.0, sum(a[i] * b[i] for i in range(3)) / (na * nb)))
    return math.degrees(math.acos(cosine))


def cross(left: list[float], right: list[float]) -> list[float]:
    return [left[1] * right[2] - left[2] * right[1], left[2] * right[0] - left[0] * right[2], left[0] * right[1] - left[1] * right[0]]


def dot(left: list[float], right: list[float]) -> float:
    return sum(left[i] * right[i] for i in range(3))


def signed_volume(center: list[float], neighbours: list[list[float]]) -> float:
    vectors = [[point[i] - center[i] for i in range(3)] for point in neighbours]
    return dot(vectors[0], cross(vectors[1], vectors[2]))


def dihedral_degrees(points: list[list[float]]) -> float:
    p0, p1, p2, p3 = points
    b0, b1, b2 = [[p1[i] - p0[i] for i in range(3)], [p2[i] - p1[i] for i in range(3)], [p3[i] - p2[i] for i in range(3)]]
    n1, n2 = cross(b0, b1), cross(b1, b2)
    norm = math.sqrt(dot(b1, b1))
    require(norm > 0 and math.sqrt(dot(n1, n1)) > 0 and math.sqrt(dot(n2, n2)) > 0, "degenerate dihedral measurement")
    m = cross(n1, [value / norm for value in b1])
    return math.degrees(math.atan2(dot(m, n2), dot(n1, n2)))


def plane_rms(atoms: list[dict[str, Any]]) -> float:
    """Minimum-eigenvector least-squares plane via symmetric Jacobi rotations."""
    points = [atom["xyz_angstrom"] for atom in atoms]
    center = [sum(point[i] for point in points) / len(points) for i in range(3)]
    covariance = [[0.0] * 3 for _ in range(3)]
    for point in points:
        delta = [point[i] - center[i] for i in range(3)]
        for i in range(3):
            for j in range(3):
                covariance[i][j] += delta[i] * delta[j]
    vectors = [[1.0 if i == j else 0.0 for j in range(3)] for i in range(3)]
    for _ in range(64):
        p, q = max(((0, 1), (0, 2), (1, 2)), key=lambda pair: abs(covariance[pair[0]][pair[1]]))
        if abs(covariance[p][q]) <= 1e-24:
            break
        angle = 0.5 * math.atan2(2 * covariance[p][q], covariance[q][q] - covariance[p][p])
        c, s = math.cos(angle), math.sin(angle)
        for k in range(3):
            akp, akq = covariance[k][p], covariance[k][q]
            covariance[k][p], covariance[k][q] = c * akp - s * akq, s * akp + c * akq
        for k in range(3):
            apk, aqk = covariance[p][k], covariance[q][k]
            covariance[p][k], covariance[q][k] = c * apk - s * aqk, s * apk + c * aqk
        for k in range(3):
            vkp, vkq = vectors[k][p], vectors[k][q]
            vectors[k][p], vectors[k][q] = c * vkp - s * vkq, s * vkp + c * vkq
    index = min(range(3), key=lambda i: (covariance[i][i], i))
    normal = [vectors[i][index] for i in range(3)]
    return math.sqrt(sum(dot([point[i] - center[i] for i in range(3)], normal) ** 2 for point in points) / len(points))


def graph_distances(adjacency: dict[str, set[str]], start: str) -> dict[str, int]:
    result = {start: 0}
    queue = [start]
    for node in queue:
        for neighbour in sorted(adjacency[node]):
            if neighbour not in result:
                result[neighbour] = result[node] + 1
                queue.append(neighbour)
    return result


def connected_components(adjacency: dict[str, set[str]]) -> list[list[str]]:
    """Deterministic queue-based traversal of every connected component."""
    unseen = {name for name, neighbours in adjacency.items() if neighbours}
    components = []
    while unseen:
        start = min(unseen)
        component = {start}
        queue = [start]
        for node in queue:
            for neighbour in sorted(adjacency[node]):
                if neighbour not in component:
                    component.add(neighbour)
                    queue.append(neighbour)
        unseen -= component
        components.append(sorted(component))
    return sorted(components)


def contact_rows(receptor_atoms: list[dict[str, Any]], ligand: list[dict[str, Any]], cutoff: float = 4.5) -> list[dict[str, Any]]:
    rows = [{"receptor": atom_key(atom), "ligand_atom": atom_key(other), "distance_angstrom": distance(atom["xyz_angstrom"], other["xyz_angstrom"])}
            for atom in receptor_atoms for other in ligand if distance(atom["xyz_angstrom"], other["xyz_angstrom"]) <= cutoff]
    return sorted(rows, key=lambda row: (json.dumps(row["receptor"], sort_keys=True), json.dumps(row["ligand_atom"], sort_keys=True), row["distance_angstrom"]))


def polymer_extension(entry: dict[str, Any], resseq: int, resname: str, state: str, by_name: dict[str, dict[str, Any]]) -> tuple[dict[str, set[str]], list[dict[str, Any]]]:
    """Local internal graph plus previous/current/next peptide C-N extension."""
    atoms_all = [atom for atom in protein(entry) if atom["occupancy"] > 0]
    context = [atom for atom in atoms_all if resseq - 1 <= int(atom["auth_seq"]) <= resseq + 1 and atom["altloc"] in {"", state}]
    adjacency: dict[str, set[str]] = {atom["atom_site_id"]: set() for atom in context}
    for residue_seq in range(resseq - 1, resseq + 2):
        residue_atoms = [atom for atom in context if atom["auth_seq"] == str(residue_seq)]
        if not residue_atoms:
            continue
        residue_name = residue_atoms[0]["auth_resname"]
        present = {atom["atom"]: atom for atom in residue_atoms}
        for bond in entry["restraints"][residue_name]["bonds"]:
            left, right = bond["atoms"]
            if left in present and right in present:
                left_id, right_id = present[left]["atom_site_id"], present[right]["atom_site_id"]
                adjacency[left_id].add(right_id)
                adjacency[right_id].add(left_id)
    peptide = []
    for linkage, left_seq, right_seq in (("N_side_previous_C_to_current_N", resseq - 1, resseq), ("C_side_current_C_to_next_N", resseq, resseq + 1)):
        left_candidates = [atom for atom in context if atom["auth_seq"] == str(left_seq) and atom["atom"] == "C"]
        right_candidates = [atom for atom in context if atom["auth_seq"] == str(right_seq) and atom["atom"] == "N"]
        if not left_candidates or not right_candidates:
            peptide.append({"linkage": linkage, "status": "UNRESOLVED_MISSING_PEPTIDE_ATOM", "distance_angstrom": None,
                            "ideal_length_angstrom": None, "atom_keys": []})
            continue
        left, right = left_candidates[0], right_candidates[0]
        adjacency[left["atom_site_id"]].add(right["atom_site_id"])
        adjacency[right["atom_site_id"]].add(left["atom_site_id"])
        peptide.append({"linkage": linkage, "bond": "C-N", "atom_keys": [atom_key(left), atom_key(right)],
                        "distance_angstrom": distance(left["xyz_angstrom"], right["xyz_angstrom"]),
                        "ideal_length_angstrom": None, "status": "MEASURED_NO_NUMERIC_IDEAL_RESTRAINT"})
    return adjacency, peptide


def measure_local_state(entry: dict[str, Any], ligand: list[dict[str, Any]], resseq: int, resname: str, state: str) -> dict[str, Any]:
    atoms_all = protein(entry)
    residue = [atom for atom in atoms_all if atom["auth_seq"] == str(resseq) and atom["auth_resname"] == resname]
    atoms = sorted([atom for atom in residue if atom["altloc"] == state and atom["atom"] in HEAVY[resname]], key=atom_sort_key)
    by_name = {atom["atom"]: atom for atom in atoms}
    positive = [atom for atom in atoms if atom["occupancy"] > 0]
    complete = len(positive) == len(HEAVY[resname]) and {atom["atom"] for atom in positive} == HEAVY[resname]
    finite = all(math.isfinite(value) for atom in atoms for value in atom["xyz_angstrom"])
    restraint = entry["restraints"].get(resname)
    missing_restraints = restraint is None
    bonds = [] if missing_restraints else sorted(restraint["bonds"], key=lambda row: row["atoms"])
    adjacency = {name: set() for name in HEAVY[resname]}
    bond_measurements = []
    for bond in bonds:
        left, right = bond["atoms"]
        adjacency[left].add(right)
        adjacency[right].add(left)
        if left not in by_name or right not in by_name:
            bond_measurements.append({"atoms": [left, right], "status": "UNRESOLVED_MISSING_DEPOSITED_ATOM", "distance_angstrom": None,
                                      "ideal_length_angstrom": bond["ideal_length_angstrom"], "atom_keys": []})
            continue
        bond_measurements.append({
            "atoms": [left, right], "atom_keys": [atom_key(by_name[left]), atom_key(by_name[right])],
            "distance_angstrom": distance(by_name[left]["xyz_angstrom"], by_name[right]["xyz_angstrom"]),
            "ideal_length_angstrom": bond["ideal_length_angstrom"], "value_order": bond["value_order"],
            "status": "MEASURED_NO_NUMERIC_IDEAL_RESTRAINT" if bond["ideal_length_angstrom"] is None else "MEASURED_NOT_INDEPENDENTLY_VALIDATED",
        })
    angle_measurements = []
    for center in sorted(adjacency):
        for left, right in itertools.combinations(sorted(adjacency[center]), 2):
            if {left, center, right} <= set(by_name):
                angle_measurements.append({"atoms": [left, center, right], "atom_keys": [atom_key(by_name[left]), atom_key(by_name[center]), atom_key(by_name[right])],
                                           "angle_degrees": angle_degrees(by_name[left]["xyz_angstrom"], by_name[center]["xyz_angstrom"], by_name[right]["xyz_angstrom"]),
                                           "ideal_angle_degrees": None, "status": "UNRESOLVED_NO_IDEAL_ANGLE_RESTRAINT"})
            else:
                angle_measurements.append({"atoms": [left, center, right], "atom_keys": [], "angle_degrees": None,
                                           "ideal_angle_degrees": None, "status": "UNRESOLVED_MISSING_DEPOSITED_ATOM"})
    chirality = []
    if not missing_restraints:
        for center, config in sorted(restraint["stereo"].items()):
            if config in {"", "N"} or center not in adjacency or len(adjacency[center]) < 3:
                continue
            neighbours = sorted(adjacency[center])[:3]
            names = [center, *neighbours]
            if set(names) <= set(by_name):
                volume = signed_volume(by_name[center]["xyz_angstrom"], [by_name[name]["xyz_angstrom"] for name in neighbours])
                chirality.append({"center": center, "neighbours": neighbours, "atom_keys": [atom_key(by_name[name]) for name in names],
                                  "deposited_stereo_config": config, "signed_triple_product_angstrom3": volume,
                                  "status": "UNRESOLVED_NO_INDEPENDENT_CHIRALITY_VALIDATOR"})
            else:
                chirality.append({"center": center, "neighbours": neighbours, "atom_keys": [], "deposited_stereo_config": config,
                                  "signed_triple_product_angstrom3": None, "status": "UNRESOLVED_MISSING_DEPOSITED_ATOM"})
    planarity = []
    plane_sets: list[tuple[str, list[str]]] = []
    if not missing_restraints:
        for center in sorted(adjacency):
            incident = [bond for bond in bonds if center in bond["atoms"]]
            if len(adjacency[center]) >= 3 and any(bond["value_order"] not in {"sing", ""} or bond["aromatic"] for bond in incident):
                plane_sets.append((f"center:{center}", [center, *sorted(adjacency[center])]))
        aromatic_edges = [bond["atoms"] for bond in bonds if bond["aromatic"] or bond["value_order"] == "arom"]
        aromatic_adj = {name: set() for name in HEAVY[resname]}
        for left, right in aromatic_edges:
            aromatic_adj[left].add(right)
            aromatic_adj[right].add(left)
        for component in connected_components(aromatic_adj):
            if len(component) >= 3:
                plane_sets.append(("aromatic:" + "-".join(component), component))
    for plane_id, names in sorted(plane_sets):
        if set(names) <= set(by_name):
            selected = [by_name[name] for name in names]
            planarity.append({"plane_id": plane_id, "atoms": names, "atom_keys": [atom_key(atom) for atom in selected],
                              "least_squares_plane_rms_angstrom": plane_rms(selected), "status": "UNRESOLVED_NO_INDEPENDENT_PLANARITY_VALIDATOR"})
        else:
            planarity.append({"plane_id": plane_id, "atoms": names, "atom_keys": [], "least_squares_plane_rms_angstrom": None,
                              "status": "UNRESOLVED_MISSING_DEPOSITED_ATOM"})
    previous = [atom for atom in atoms_all if atom["auth_seq"] == str(resseq - 1) and atom["altloc"] in {"", state} and atom["occupancy"] > 0]
    omega = {"status": "UNRESOLVED_MISSING_PEPTIDE_NEIGHBOUR", "omega_degrees": None, "atom_keys": []}
    prev_ca = next((atom for atom in previous if atom["atom"] == "CA"), None)
    prev_c = next((atom for atom in previous if atom["atom"] == "C"), None)
    if prev_ca is not None and prev_c is not None and {"N", "CA"} <= set(by_name):
        selected = [prev_ca, prev_c, by_name["N"], by_name["CA"]]
        omega = {"status": "UNRESOLVED_NO_INDEPENDENT_CIS_TRANS_VALIDATOR", "omega_degrees": dihedral_degrees([atom["xyz_angstrom"] for atom in selected]),
                 "atom_keys": [atom_key(atom) for atom in selected], "cis_trans_classification": "UNRESOLVED_NO_PREDECLARED_CLASSIFICATION_THRESHOLD"}
    unresolved_graph_fields: dict[str, Any] = {}
    if missing_restraints:
        reason = "missing component restraints/connectivity; an empty graph cannot classify polymer covalent, 1-3, or nonbonded pairs"
        polymer_graph: dict[str, set[str]] = {}
        peptide_measurements = [{"linkage": "both", "status": "UNRESOLVED_MISSING_RESTRAINTS", "reason": reason,
                                 "distance_angstrom": None, "ideal_length_angstrom": None, "atom_keys": []}]
        unresolved_graph_fields = {
            "polymer_covalent_or_1_3_exclusions_2_2A_status": "UNRESOLVED_MISSING_RESTRAINTS",
            "polymer_covalent_or_1_3_exclusions_2_2A_reason": reason,
            "direct_heavy_overlap_measurements_2_2A_status": "UNRESOLVED_MISSING_RESTRAINTS",
            "direct_heavy_overlap_measurements_2_2A_reason": reason,
        }
    else:
        polymer_graph, peptide_measurements = polymer_extension(entry, resseq, resname, state, by_name)
    overlap_rows = []
    polymer_exclusions = []
    if complete and not missing_restraints:
        distances = {name: graph_distances(adjacency, name) for name in adjacency}
        for left, right in itertools.combinations(sorted(by_name), 2):
            if distances[left].get(right, 999) >= THRESHOLDS["intraresidue_nonbonded_minimum_graph_separation"]:
                value = distance(by_name[left]["xyz_angstrom"], by_name[right]["xyz_angstrom"])
                if value <= THRESHOLDS["heavy_overlap_max_angstrom_inclusive"]:
                    overlap_rows.append({"scope": "intraresidue_nonbonded", "graph_separation": distances[left].get(right),
                                         "atoms": [atom_key(by_name[left]), atom_key(by_name[right])], "distance_angstrom": value})
        external = [atom for atom in atoms_all if atom["auth_seq"] != str(resseq) and atom["occupancy"] > 0 and atom["altloc"] in {"", state}]
        for atom in positive:
            polymer_distances = graph_distances(polymer_graph, atom["atom_site_id"]) if atom["atom_site_id"] in polymer_graph else {}
            for other in external:
                value = distance(atom["xyz_angstrom"], other["xyz_angstrom"])
                if value > THRESHOLDS["heavy_overlap_max_angstrom_inclusive"]:
                    continue
                graph_separation = polymer_distances.get(other["atom_site_id"])
                row = {"graph_separation": graph_separation, "atoms": [atom_key(atom), atom_key(other)], "distance_angstrom": value}
                if graph_separation in {1, 2}:
                    polymer_exclusions.append({"scope": "polymer_covalent_or_1_3_excluded", **row})
                else:
                    overlap_rows.append({"scope": "interresidue_receptor_nonbonded", **row})
    native = contact_rows(positive, ligand) if complete else []
    minimum_native = min((distance(atom["xyz_angstrom"], other["xyz_angstrom"]) for atom in positive for other in ligand), default=None)
    state_status = "MEASURED_NOT_INDEPENDENTLY_VALIDATED" if complete and finite and not missing_restraints else "UNRESOLVED"
    return {
        "state_id": state_id(resname, str(resseq), state), "entry": "7D5B", "model": "1", "auth_chain": "A",
        "resname": resname, "auth_seq": str(resseq), "label_seq": atoms[0]["label_seq"] if atoms else None,
        "altloc": state, "atom_count": len(atoms), "positive_heavy_atom_count": len(positive),
        "zero_occupancy_atom_keys": [atom_key(atom) for atom in atoms if atom["occupancy"] <= 0],
        "required_heavy_atom_names": sorted(HEAVY[resname]), "missing_heavy_atom_names": sorted(HEAVY[resname] - {atom["atom"] for atom in positive}),
        "occupancies": sorted({atom["occupancy"] for atom in atoms}), "complete_positive_heavy_state": complete,
        "coordinate_sha256": coordinate_digest(atoms), "atom_keys": [atom_key(atom) for atom in atoms],
        "atoms": atoms, "covalent_connectivity": bonds, "bond_length_measurements": bond_measurements,
        "bond_angle_measurements": angle_measurements, "chirality_measurements": chirality,
        "planarity_measurements": planarity, "peptide_omega_measurement": omega,
        "polymer_C_N_bond_length_measurements": peptide_measurements,
        "polymer_covalent_or_1_3_exclusions_2_2A": sorted(polymer_exclusions, key=lambda row: json.dumps(row, sort_keys=True)),
        "direct_heavy_overlap_measurements_2_2A": sorted(overlap_rows, key=lambda row: json.dumps(row, sort_keys=True)),
        **unresolved_graph_fields,
        "native_contact_measurements_4_5A": native, "minimum_native_heavy_distance_angstrom": minimum_native,
        "hydrogens_generated": False, "attached_hydrogen_inventory": {} if missing_restraints else restraint["attached_hydrogens"],
        "all_atom_geometry_status": "UNRESOLVED_HYDROGENS_NOT_GENERATED", "independent_validation_status": "UNRESOLVED_VALIDATOR_UNAVAILABLE",
        "local_status": state_status, "eligible_receptor_candidate": False, "blocker_clearance_contribution": 0,
        "coordinate_averaged": False, "altloc_union": False, "A_promoted": False, "occupancy_rewritten": False,
    }


def local_geometry(entry: dict[str, Any], ligand: list[dict[str, Any]]) -> dict[str, Any]:
    records = [measure_local_state(entry, ligand, resseq, resname, state) for resseq, resname in ALTLOCS for state in ("A", "B")]
    records.sort(key=lambda row: row["state_id"])
    require(len(records) == 30 and len({row["state_id"] for row in records}) == 30, "30 local state identity drift")
    counts = {state: sum(row["positive_heavy_atom_count"] for row in records if row["altloc"] == state) for state in ("A", "B")}
    require(counts == EXPECTED_CONTROLS["target_uniform_altloc_heavy_atoms"], "7D5B 117-heavy-atom uniform-state drift")
    require(all(row["complete_positive_heavy_state"] and row["occupancies"] == [0.5] for row in records), "7D5B altloc occupancy/completeness drift")
    require(all(row["local_status"] == "MEASURED_NOT_INDEPENDENTLY_VALIDATED" for row in records), "local measured/not-validated status distribution drift")
    distribution = {name: sum(row["local_status"] == name for row in records) for name in sorted({row["local_status"] for row in records})}
    peptide_count = sum(len(row["polymer_C_N_bond_length_measurements"]) for row in records)
    polymer_exclusion_count = sum(len(row["polymer_covalent_or_1_3_exclusions_2_2A"]) for row in records)
    nonbonded_overlap_count = sum(len(row["direct_heavy_overlap_measurements_2_2A"]) for row in records)
    require(peptide_count == EXPECTED_CONTROLS["polymer_C_N_bond_length_measurements"], "polymer peptide C-N covalent measurement count drift")
    require(polymer_exclusion_count == EXPECTED_CONTROLS["polymer_covalent_or_1_3_excluded_pairs_2_2A"], "polymer covalent/1-3 exclusion count drift")
    require(nonbonded_overlap_count == EXPECTED_CONTROLS["nonbonded_direct_heavy_overlap_pairs_2_2A"], "nonbonded direct-heavy-overlap control drift")
    return {"schema": SCHEMAS["local_state_geometry.json"], "scope": "30 local heavy-atom evidence records; not receptor candidates",
            "local_state_count": 30, "deposited_altloc_residue_count": 15, "uniform_altloc_heavy_atom_counts": counts,
            "polymer_C_N_bond_length_measurement_count": peptide_count,
            "polymer_covalent_or_1_3_excluded_pair_count_2_2A": polymer_exclusion_count,
            "nonbonded_direct_heavy_overlap_pair_count_2_2A": nonbonded_overlap_count,
            "local_status_distribution": distribution, "records": records, "new_candidate_combinations_generated": 0,
            "eligible_state_count_contribution": 0, "independent_geometry_pass_claimed": False}


def candidate_receptor(entry: dict[str, Any], ile: str, thr: str) -> list[dict[str, Any]]:
    selected = []
    for atom in protein(entry):
        if atom["occupancy"] <= 0:
            continue
        local = (atom["auth_resname"], atom["auth_seq"]) in {("ILE", "134"), ("THR", "245")}
        other_altloc = atom["auth_seq"] in {str(number) for number, _ in ALTLOCS if (number, atom["auth_resname"]) not in {(134, "ILE"), (245, "THR")}}
        if other_altloc:
            continue
        if not atom["altloc"] or local and atom["altloc"] == (ile if atom["auth_seq"] == "134" else thr):
            selected.append(atom)
    return selected


def candidate_water_audit(entry: dict[str, Any], ligand: list[dict[str, Any]], receptor: list[dict[str, Any]]) -> dict[str, Any]:
    target_waters = sorted(waters(entry), key=lambda atom: (int(atom["auth_seq"]), atom_sort_key(atom)))
    require(len({atom_sort_key(atom) for atom in target_waters}) == len(target_waters), "7D5B duplicate full water identity")
    require(not any(atom["altloc"] for atom in target_waters), "7D5B target water altloc drift")
    rows = []
    for water in target_waters:
        positive = water["occupancy"] > 0
        ligand_distances = [{"water": atom_key(water), "ligand_atom": atom_key(atom), "distance_angstrom": distance(water["xyz_angstrom"], atom["xyz_angstrom"])}
                            for atom in ligand if positive and distance(water["xyz_angstrom"], atom["xyz_angstrom"]) <= 4.5]
        minimum = min((distance(water["xyz_angstrom"], atom["xyz_angstrom"]) for atom in ligand), default=None) if positive else None
        receptor_pairs = [{"water": atom_key(water), "receptor": atom_key(atom), "distance_angstrom": distance(water["xyz_angstrom"], atom["xyz_angstrom"])}
                          for atom in receptor if positive and distance(water["xyz_angstrom"], atom["xyz_angstrom"]) <= 4.5]
        # Exact deposited full occupancy only; 0.999999 is never promoted.
        full = water["occupancy"] == 1.0
        rows.append({
            "water": atom_key(water), "occupancy": water["occupancy"], "occupancy_class": "zero" if not positive else "full" if full else "partial",
            "native_ligand_min_distance_angstrom": minimum,
            "native_ligand_contacts_4_5A": sorted(ligand_distances, key=lambda row: json.dumps(row, sort_keys=True)),
            "candidate_receptor_min_distance_angstrom": min((row["distance_angstrom"] for row in receptor_pairs), default=None),
            "candidate_receptor_contacts_4_5A": sorted(receptor_pairs, key=lambda row: json.dumps(row, sort_keys=True)),
            "candidate_receptor_clashes_2_2A": [row for row in receptor_pairs if row["distance_angstrom"] <= 2.2],
            "retention_membership": "retained" if full else "excluded_partial_occupancy" if positive else "excluded_zero_occupancy",
            "displacement_sensitivity_membership": "displaced" if full and minimum is not None and minimum <= 5.0 else "retained" if full else "excluded",
            "occupancy_rewritten": False, "helper_or_donor_water_promoted": False,
        })
    positive_rows = [row for row in rows if row["occupancy"] > 0]
    full_rows = [row for row in positive_rows if row["occupancy"] == 1.0]
    partial_rows = [row for row in positive_rows if row["occupancy"] < 1.0]
    displaced = [row for row in full_rows if row["displacement_sensitivity_membership"] == "displaced"]
    return {"waters": rows, "positive_count": len(positive_rows), "full_count": len(full_rows), "partial_count": len(partial_rows),
            "zero_count": len(rows) - len(positive_rows), "displaced_full_count": len(displaced),
            "positive_water_contact_pair_count_4_5A": sum(len(row["candidate_receptor_contacts_4_5A"]) for row in positive_rows),
            "positive_water_unique_count_4_5A": sum(bool(row["candidate_receptor_contacts_4_5A"]) for row in positive_rows),
            "water_heavy_atom_contact_pair_count_2_2A": sum(len(row["candidate_receptor_clashes_2_2A"]) for row in positive_rows),
            "water_heavy_atom_unique_count_2_2A": sum(bool(row["candidate_receptor_clashes_2_2A"]) for row in positive_rows),
            "partial_water_ids": [row["water"]["auth_seq"] for row in partial_rows],
            "displaced_water_ids": [row["water"]["auth_seq"] for row in displaced]}


def derive_candidates(entry: dict[str, Any], ligand: list[dict[str, Any]], local: dict[str, Any]) -> tuple[dict[str, Any], dict[str, Any]]:
    by_id = {row["state_id"]: row for row in local["records"]}
    candidates = []
    water_audits = {}
    for code in CANDIDATE_CODES:
        ile, thr = code
        receptor = candidate_receptor(entry, ile, thr)
        native = contact_rows(receptor, ligand)
        water = candidate_water_audit(entry, ligand, receptor)
        water["candidate_code"] = code
        ids = [state_id("ILE", "134", ile), state_id("THR", "245", thr)]
        candidate_id = f"7D5B__ILE134-{ile}__THR245-{thr}"
        candidates.append({
            "candidate_code": code, "candidate_state_id": candidate_id, "selection": {"ILE:134": ile, "THR:245": thr,
                "other_13_altloc_residues": "excluded_unresolved_not_A_promoted", "blank_altloc_polymer_atoms": "preserved",
                "coordinate_averaging": False},
            "local_state_evidence_ids": ids, "local_statuses": [by_id[row]["local_status"] for row in ids],
            "selected_positive_receptor_heavy_atom_count": len(receptor), "native_contact_pair_count_4_5A": len(native),
            "native_contact_measurements_4_5A": native, "native_ligand_overlap_measurements_2_2A": [row for row in native if row["distance_angstrom"] <= 2.2],
            "water_assessment_id": candidate_id,
            "positive_water_contact_pair_count_4_5A": water["positive_water_contact_pair_count_4_5A"],
            "positive_water_unique_count_4_5A": water["positive_water_unique_count_4_5A"],
            "water_heavy_atom_contact_pair_count_2_2A": water["water_heavy_atom_contact_pair_count_2_2A"],
            "water_heavy_atom_unique_count_2_2A": water["water_heavy_atom_unique_count_2_2A"],
            "assessment_status": "MEASURED_NOT_INDEPENDENTLY_VALIDATED",
            "eligible": False, "eligible_state_count_contribution": 0, "docking_run_count": 0,
            "no_matching_letter_coherence_inference": True, "global_physical_conformer_claimed": False,
            "candidate_promotion_allowed": False, "blocker_clearance_contribution": 0,
        })
        water_audits[candidate_id] = water
    require([row["candidate_code"] for row in candidates] == list(CANDIDATE_CODES), "candidate order/scope drift")
    require({row["candidate_code"]: row["native_contact_pair_count_4_5A"] for row in candidates} == EXPECTED_NATIVE_CONTACT_PAIRS, "candidate native-contact control drift")
    require({row["candidate_code"]: row["positive_water_contact_pair_count_4_5A"] for row in candidates} == EXPECTED_WATER_CONTACT_PAIRS, "candidate water-contact control drift")
    require({row["candidate_code"]: row["water_heavy_atom_contact_pair_count_2_2A"] for row in candidates} == EXPECTED_WATER_HEAVY_CONTACT_PAIRS, "candidate water heavy-contact pair control drift")
    require({row["candidate_code"]: row["positive_water_unique_count_4_5A"] for row in candidates} == EXPECTED_UNIQUE_WATER_CONTACTS, "candidate unique-water contact control drift")
    require({row["candidate_code"]: row["water_heavy_atom_unique_count_2_2A"] for row in candidates} == EXPECTED_UNIQUE_WATER_HEAVY_CONTACTS, "candidate unique-water heavy-contact control drift")
    candidate_doc = {"schema": SCHEMAS["candidate_state_assessment.json"], "candidate_state_count": 4, "eligible_state_count": 0,
                     "records": candidates, "new_altloc_candidate_combinations_generated": 0,
                     "scope": "only four existing ILE134/THR245 local combinations; no 2^15 enumeration or matching-letter coherence",
                     "all_candidates_ineligible": True, "actual_docking_run_count": 0, "candidate_promotion_count": 0}
    return candidate_doc, water_audits


def legacy_atom_key(atom: dict[str, Any]) -> dict[str, Any]:
    return {"chain": atom["auth_chain"], "resname": atom["auth_resname"], "resseq": atom["auth_seq"],
            "inscode": atom["insertion_code"], "atom": atom["atom"], "altloc": atom["altloc"]}


def legacy_contact(row: dict[str, Any]) -> dict[str, Any]:
    return {"receptor": legacy_atom_key(row["receptor"]), "ligand_atom": row["ligand_atom"]["atom"],
            "distance_angstrom": row["distance_angstrom"]}


def legacy_water_id(water: dict[str, Any]) -> str:
    return f"A:HOH:{water['auth_seq']}:O:blank"


def legacy_water_audit(audit: dict[str, Any]) -> dict[str, Any]:
    rows = []
    for row in sorted(audit["waters"], key=lambda item: int(item["water"]["auth_seq"])):
        water = row["water"]
        native_contacts = sorted([{"ligand_atom": pair["ligand_atom"]["atom"], "distance_angstrom": pair["distance_angstrom"]}
                                  for pair in row["native_ligand_contacts_4_5A"]], key=lambda pair: (pair["ligand_atom"], pair["distance_angstrom"]))
        receptor_contacts = sorted([{"receptor": legacy_atom_key(pair["receptor"]), "distance_angstrom": pair["distance_angstrom"]}
                                    for pair in row["candidate_receptor_contacts_4_5A"]],
                                   key=lambda pair: (int(pair["receptor"]["resseq"]), pair["receptor"]["atom"], pair["receptor"]["altloc"]))
        full = row["occupancy"] == 1.0
        positive = row["occupancy"] > 0
        rows.append({
            "water_id": legacy_water_id(water), "water_key": legacy_atom_key(water), "occupancy": row["occupancy"], "occupancy_preserved": True,
            "native_ligand_min_distance_angstrom": row["native_ligand_min_distance_angstrom"],
            "native_ligand_contacts_4_5A": native_contacts,
            "native_ligand_clashes_2_2A": [pair for pair in native_contacts if pair["distance_angstrom"] <= 2.2],
            "retention_variant_membership": row["retention_membership"],
            "displacement_variant_membership": "displaced" if full and row["displacement_sensitivity_membership"] == "displaced" else "retained" if full else "excluded_partial_occupancy" if positive else "excluded_zero_occupancy",
            "candidate_receptor_min_distance_angstrom": row["candidate_receptor_min_distance_angstrom"],
            "candidate_receptor_contacts_4_5A": receptor_contacts,
            "candidate_receptor_clashes_2_2A": [pair for pair in receptor_contacts if pair["distance_angstrom"] <= 2.2],
        })
    full_rows = [row for row in rows if row["occupancy"] == 1.0]
    partial = [row for row in rows if 0 < row["occupancy"] < 1.0]
    displaced = [row for row in full_rows if row["displacement_variant_membership"] == "displaced"]
    summary = {"chain_A_positive_water_count": sum(row["occupancy"] > 0 for row in rows), "full_occupancy_count": len(full_rows),
               "partial_occupancy_count": len(partial), "zero_occupancy_count": sum(row["occupancy"] <= 0 for row in rows),
               "full_occupancy_displaced_count": len(displaced), "displacement_cutoff_angstrom": 5.0,
               "clash_cutoff_angstrom": 2.2, "contact_cutoff_angstrom": 4.5}
    variants = {
        "deposited_full_occupancy_water_retention": {"retained_water_ids": [row["water_id"] for row in full_rows],
            "displaced_water_ids": [], "excluded_partial_occupancy_water_ids": [row["water_id"] for row in partial]},
        "full_occupancy_water_displacement_sensitivity": {
            "retained_water_ids": [row["water_id"] for row in full_rows if row["displacement_variant_membership"] == "retained"],
            "displaced_water_ids": [row["water_id"] for row in displaced],
            "excluded_partial_occupancy_water_ids": [row["water_id"] for row in partial]},
    }
    return {"summary": summary, "variants": variants, "waters": rows}


def compare_wave13_candidate_full_records(repo_root: Path, candidates: dict[str, Any], water_audits: dict[str, Any]) -> dict[str, Any]:
    """Require exact agreement with all four pinned Wave13 candidate records."""
    index = load(repo_root / WAVE13 / "candidate_state_index.json")
    comparisons = []
    for candidate in candidates["records"]:
        code = candidate["candidate_code"]
        candidate_id = candidate["candidate_state_id"]
        historical_path = repo_root / WAVE13 / "candidate-states" / f"{candidate_id}.json"
        historical = load(historical_path)
        index_row = next(row for row in index["candidate_states"] if row["candidate_state_id"] == candidate_id)
        native = sorted([legacy_contact(row) for row in candidate["native_contact_measurements_4_5A"]],
                        key=lambda row: (int(row["receptor"]["resseq"]), row["receptor"]["atom"], row["receptor"]["altloc"], row["ligand_atom"]))
        projected = {
            "schema": "reversible-iris-color-change/bace-receptor-candidate-state/1", "candidate_state_id": candidate_id,
            "pdb_id": "7D5B", "target": "BACE2", "chain": "A",
            "model_scope": "local deposited-altloc computational candidate only; not an observed global conformer or complete admitted receptor",
            "selection": candidate["selection"], "native_coordinate_sha256": NATIVE_COORDINATE_SHA256["7D5B"],
            "native_contacts_4_5A": native, "water_audit": legacy_water_audit(water_audits[candidate_id]),
            "eligible": False, "eligible_state_count_contribution": 0,
            "blocking_blocker_indices": index_row["blocking_blocker_indices"],
            "no_global_all_A_or_all_B_physical_coherence_claim": True, "docking_executable": False, "docking_run_count": 0,
        }
        if projected != historical:
            differing = [key for key in projected if projected[key] != historical.get(key)]
            raise ValueError(f"Wave13 full candidate record comparison drift: {code}: {differing}")
        comparisons.append({"candidate_code": code, "wave13_candidate": historical_path.relative_to(repo_root).as_posix(),
                            "sha256": sha(historical_path), "native_contact_pairs": len(native),
                            "positive_water_contact_pairs": candidate["positive_water_contact_pair_count_4_5A"],
                            "water_heavy_atom_contact_pairs_2_2A": candidate["water_heavy_atom_contact_pair_count_2_2A"],
                            "full_record_exact": True, "wave13_modified": False})
    require([row["candidate_code"] for row in comparisons] == list(CANDIDATE_CODES), "Wave13 full comparison scope/order drift")
    return {"raw_mmCIF_and_wave13_exact_candidate_artifacts_agree": True, "all_four_full_records_exact": True,
            "candidate_comparisons": comparisons}


def planning_correction_document(comparison: dict[str, Any]) -> dict[str, Any]:
    corrected = {"candidate_native_contact_pairs": EXPECTED_NATIVE_CONTACT_PAIRS,
                 "candidate_receptor_positive_water_contact_pairs": EXPECTED_WATER_CONTACT_PAIRS,
                 "candidate_receptor_water_heavy_atom_contact_pairs_2_2A": EXPECTED_WATER_HEAVY_CONTACT_PAIRS}
    return {"schema": SCHEMAS["planning_control_correction.json"], "wave": 20, "date": "2026-12-21",
            "status": "PLANNING_CONTROL_CORRECTION_RAW_AND_WAVE13_AGREE",
            "old_unsupported_planning_values": OLD_UNSUPPORTED_PLANNING_VALUES,
            "corrected_raw_derived_values": corrected,
            "unique_water_controls_not_interchangeable_with_pair_counts": {
                "candidate_receptor_positive_water_unique_counts": EXPECTED_UNIQUE_WATER_CONTACTS,
                "candidate_receptor_water_heavy_atom_unique_counts_2_2A": EXPECTED_UNIQUE_WATER_HEAVY_CONTACTS},
            "evidence": comparison, "raw_mmCIF_and_wave13_exact_candidate_artifacts_agree": True,
            "all_four_full_records_compared_exactly": True, "thresholds_changed": False, "gates_weakened": False,
            "wave13_artifacts_modified": False,
            "note": "The old values were an unsupported planning table. Correction updates expectations to raw/historical measurements; it does not tune thresholds or relax acceptance."}


def native_control(entries: dict[str, dict[str, Any]], ligands: dict[str, list[dict[str, Any]]], local: dict[str, Any], candidates: dict[str, Any], water_audits: dict[str, Any]) -> dict[str, Any]:
    by_id = {row["state_id"]: row for row in local["records"]}
    controls = {}
    for resname, resseq, atom_a, atom_b, ligand_atom in (("ILE", "134", "CD1", "CD1", "C3"), ("THR", "245", "CG2", "OG1", "C20")):
        state_controls = {}
        for state, atom_name in (("A", atom_a), ("B", atom_b)):
            record = by_id[state_id(resname, resseq, state)]
            pairs = record["native_contact_measurements_4_5A"]
            selected = [row for row in pairs if row["receptor"]["atom"] == atom_name and row["ligand_atom"]["atom"] == ligand_atom]
            require(selected, f"{resname}{resseq} {state}: control pair missing")
            minimum = min(row["distance_angstrom"] for row in selected)
            state_controls[state] = {"contact_pair_count": len(pairs), "control_atom": atom_name, "control_ligand_atom": ligand_atom,
                                     "minimum_control_distance_angstrom": minimum, "minimum_control_distance_angstrom_4dp": round(minimum, 4),
                                     "contact_pairs": pairs}
        controls[f"{resname}:{resseq}"] = state_controls
    require([controls["ILE:134"][state]["contact_pair_count"] for state in ("A", "B")] == [8, 1], "ILE134 contact-count drift")
    require([controls["ILE:134"][state]["minimum_control_distance_angstrom_4dp"] for state in ("A", "B")] == [3.6606, 3.7172], "ILE134 minima drift")
    require([controls["THR:245"][state]["contact_pair_count"] for state in ("A", "B")] == [14, 14], "THR245 contact-count drift")
    require([controls["THR:245"][state]["minimum_control_distance_angstrom_4dp"] for state in ("A", "B")] == [3.3141, 3.4723], "THR245 minima drift")
    bace1_altloc_residues = {(atom["auth_seq"], atom["auth_resname"]) for atom in protein(entries["7D2V"]) if atom["altloc"]}
    require(not bace1_altloc_residues, "7D2V blank-altloc native control drift")
    bace1_waters = waters(entries["7D2V"])
    bace1_positive = [atom for atom in bace1_waters if atom["occupancy"] > 0]
    bace1_full = [atom for atom in bace1_positive if atom["occupancy"] == 1.0]
    bace1_displaced = [atom for atom in bace1_full if min(distance(atom["xyz_angstrom"], other["xyz_angstrom"]) for other in ligands["7D2V"]) <= 5.0]
    require(len(bace1_positive) == 231 and len(bace1_displaced) == 9 and len(bace1_positive) == len(bace1_full), "7D2V native water control drift")
    return {
        "schema": SCHEMAS["native_control_comparison.json"], "coordinate_frame": "deposited only; no alignment or frame changes",
        "target_7D5B": {"native_ligand_atom_count": 28, "native_coordinate_sha256": NATIVE_COORDINATE_SHA256["7D5B"],
            "native_reference_pose_sha256": POSE_SHA256["7D5B"], "uniform_altloc_heavy_atom_counts": local["uniform_altloc_heavy_atom_counts"],
            "altloc_residue_count": 15, "exact_contact_controls": controls,
            "candidate_native_contact_pairs": EXPECTED_NATIVE_CONTACT_PAIRS,
            "candidate_receptor_positive_water_contact_pairs": EXPECTED_WATER_CONTACT_PAIRS,
            "candidate_receptor_water_heavy_atom_contact_pairs_2_2A": EXPECTED_WATER_HEAVY_CONTACT_PAIRS,
            "candidate_receptor_positive_water_unique_counts": EXPECTED_UNIQUE_WATER_CONTACTS,
            "candidate_receptor_water_heavy_atom_unique_counts_2_2A": EXPECTED_UNIQUE_WATER_HEAVY_CONTACTS},
        "BACE1_7D2V": {"role": "existing blank-altloc native control only; not preparation", "native_ligand_atom_count": 28,
            "native_coordinate_sha256": NATIVE_COORDINATE_SHA256["7D2V"], "native_reference_pose_sha256": POSE_SHA256["7D2V"],
            "blank_altloc_residue_count": 0, "positive_full_water_count": len(bace1_positive), "displaced_sensitivity_water_count": len(bace1_displaced),
            "preparation_performed": False},
        "native_reference_sdf_reparsed_and_matched": True, "native_frame_or_reference_substitution": False,
    }


def water_state_document(entry: dict[str, Any], audits: dict[str, Any]) -> dict[str, Any]:
    """Retain the Wave13-compatible verbose water schema; compaction is deferred."""
    baseline = next(iter(audits.values()))
    require((baseline["positive_count"], baseline["full_count"], baseline["partial_count"], baseline["displaced_full_count"]) == (355, 342, 13, 12),
            "7D5B water occupancy/displacement control drift")
    require(baseline["partial_water_ids"] == PARTIAL_WATER_IDS, "7D5B partial-water ID drift")
    require(baseline["displaced_water_ids"] == DISPLACED_WATER_IDS, "7D5B displaced-water ID drift")
    helper_count = len(waters(entry, "D"))
    require(helper_count == 180, "7D5B chain-D helper water count drift")
    summaries = {code: {"candidate_state_id": f"7D5B__ILE134-{code[0]}__THR245-{code[1]}",
                        "positive_water_contact_pair_count_4_5A": audits[f"7D5B__ILE134-{code[0]}__THR245-{code[1]}"]["positive_water_contact_pair_count_4_5A"],
                        "positive_water_unique_count_4_5A": audits[f"7D5B__ILE134-{code[0]}__THR245-{code[1]}"]["positive_water_unique_count_4_5A"],
                        "water_heavy_atom_contact_pair_count_2_2A": audits[f"7D5B__ILE134-{code[0]}__THR245-{code[1]}"]["water_heavy_atom_contact_pair_count_2_2A"],
                        "water_heavy_atom_unique_count_2_2A": audits[f"7D5B__ILE134-{code[0]}__THR245-{code[1]}"]["water_heavy_atom_unique_count_2_2A"]} for code in CANDIDATE_CODES}
    return {"schema": SCHEMAS["water_state_assessment.json"], "target_summary": {"positive": 355, "full": 342, "partial": 13,
            "zero": baseline["zero_count"], "displaced_full": 12, "partial_ids": PARTIAL_WATER_IDS, "displaced_ids": DISPLACED_WATER_IDS},
            "helper_chain_D": {"water_count": helper_count, "separate": True, "target_native_or_transfer": False},
            "contact_cutoff_angstrom_inclusive": 4.5, "clash_cutoff_angstrom_inclusive": 2.2, "displacement_cutoff_angstrom_inclusive": 5.0,
            "candidate_summaries": summaries, "candidate_water_audits": audits,
            "partial_waters_promoted": False, "retained_and_displaced_prove_transferability": False}


def validate_historical_run(repo_root: Path, name: str) -> dict[str, Any]:
    relative, expected_receipt = HISTORICAL[name]
    root = repo_root / relative
    require(sha(root / "receipt.json") == expected_receipt, f"{name}: historical receipt hash drift")
    actual = tree_record(root)
    require(set(EXPECTED_HISTORICAL_TREES) == set(HISTORICAL), "historical tree pin coverage drift")
    require(actual == EXPECTED_HISTORICAL_TREES[name], f"{name}: historical tree/count/content drift")
    return actual


def historical_preservation(repo_root: Path) -> dict[str, Any]:
    receipts = {}
    trees = {}
    for name, (relative, expected) in HISTORICAL.items():
        receipts[name] = {"path": f"{relative}/receipt.json", "sha256": expected}
        trees[name] = validate_historical_run(repo_root, name)
    wave12 = load(repo_root / WAVE12 / "run_manifest.json")
    require((wave12["planned_run_count"], wave12["actual_run_count"] if "actual_run_count" in wave12 else wave12["run_count"]) == (80, 0), "Wave12 80/0 docking accounting drift")
    wave13 = load(repo_root / WAVE13 / "blockers.json")
    require(len(wave13["blockers"]) == wave13["independent_structural_blocker_count"] == 19, "Wave13 19-blocker drift")
    codes = [row["code"] for row in wave13["blockers"]]
    require(codes.count("NATIVE_CONTACT_ALTLOC_STATE_UNRESOLVED") == 2 and codes.count("OTHER_ALTLOC_COHERENCE_UNRESOLVED") == 1, "Wave13 altloc blocker identity drift")
    candidates = load(repo_root / WAVE13 / "candidate_state_index.json")
    require(candidates["candidate_state_count"] == 4 and candidates["eligible_state_count"] == 0 and len(candidates["candidate_states"]) == 4, "Wave13 four/0 candidate drift")
    wave18 = load(repo_root / "analysis/bace-missing-segment-envelope-run-2026-12-18/summary.json")
    require(wave18["certified_gap_count"] == 0 and wave18["derivative_blocker_count"] == 19 and set(row["classification"] for row in wave18["gap_outcomes"].values()) == {"UNKNOWN"}, "Wave18 UNKNOWN preservation drift")
    return {"historical_receipts": receipts, "historical_trees": trees,
            "historical_tree_pin_source_commit": BASE_COMMIT, "historical_tree_pinned_run_count": len(HISTORICAL),
            "historical_tree_pinned_file_count": HISTORICAL_PINNED_FILE_COUNT,
            "wave12_planned_docking_runs": 80, "wave12_actual_docking_runs": 0,
            "wave13_blocker_count": 19, "wave13_blockers": wave13["blockers"], "wave13_candidate_state_count": 4,
            "wave18_gap_outcomes": wave18["gap_outcomes"], "wave18_certified_gap_count": 0,
            "all_historical_artifacts_unchanged": True}


def blocker_document(preservation: dict[str, Any]) -> dict[str, Any]:
    return {"schema": SCHEMAS["blocker_register.json"], "status": STATUS, "wave13_blocker_count": 19,
            "wave13_blockers": preservation["wave13_blockers"], "all_19_blockers_preserved_unresolved": True,
            "NATIVE_CONTACT_ALTLOC_STATE_UNRESOLVED_preserved": True, "OTHER_ALTLOC_COHERENCE_UNRESOLVED_preserved": True,
            "all_sidechains_and_gaps_preserved": True, "partial_water_restrictions_preserved": True,
            "wave18_gap_outcomes": preservation["wave18_gap_outcomes"], "all_three_wave18_outcomes_UNKNOWN": True,
            "candidate_state_count": 4, "eligible_state_count": 0, "planned_wave12_docking_runs": 80, "actual_docking_runs": 0,
            "local_evidence_clears_blockers": False, "donor_clearance_or_transfer_established": False,
            "next_modeling_scope": "not_authorized"}


def no_action_fields() -> dict[str, Any]:
    return {"status": STATUS, "network_access": False, "downloads_invoked": False, "credentials_or_research_desk_used": False,
            "package_installation_invoked": False, "models_or_model_slots_invoked": False, "coordinate_generation_invoked": False,
            "coordinate_transfer_invoked": False, "coordinate_alignment_invoked": False, "refinement_invoked": False,
            "receptor_conversion_invoked": False, "conformer_generation_invoked": False, "docking_engine_invoked": False,
            "generated_model_count": 0, "new_wave20_models": 0, "wave20_refinement_count": 0, "wave20_transfer_count": 0,
            "wave20_conversion_count": 0, "actual_docking_run_count": 0, "candidate_promotion_count": 0,
            "models_consumed_total": 10, "global_model_cap": 30, "models_remaining": 20,
            "candidate_state_count": 4, "eligible_state_count": 0, "planned_wave12_docking_run_count": 80,
            "new_altloc_candidate_combination_count": 0, "donor_to_target_atom_transfer_count": 0,
            "native_7D5B_geometry_established": False, "donor_or_water_transferability_established": False,
            "next_modeling_scope": "not_authorized", "other_repositories_modified": False, "historical_artifacts_modified": False}


def redocking_gates() -> dict[str, Any]:
    return {"same_frame_symmetry_aware_exact_mapped_native_heavy_atom_RMSD_max_angstrom": 2.0,
            "alignment_allowed": False, "reference_substitution_allowed": False, "seed_relaxation_allowed": False,
            "all_required_native_catalytic_contacts_both_targets": True, "every_seed": SEEDS,
            "affinity_score_is_pose_validation": False, "passed": False}


def model_policy() -> dict[str, Any]:
    return {"schema": SCHEMAS["model_uncertainty_policy.json"], "status": STATUS, **no_action_fields(),
            "local_evidence_is_not_receptor_candidate": True, "local_pass_does_not_imply_global_eligibility": True,
            "whole_receptor_geometry_validated": False, "all_atom_clash_validated": False, "MolProbity_score": None,
            "quality_rank": None, "affinity_or_selectivity_inferred": False, "global_physical_conformer_claimed": False,
            "clinical_or_PMEL_or_pigment_claimed": False, "PK_or_safety_or_reversibility_or_dosing_or_human_use_claimed": False,
            "acceptance": redocking_gates(), "claim_boundary": "raw heavy-atom measurements only; independent validation and all preparation gates remain unresolved"}


def source_document(repo_root: Path, entries: dict[str, dict[str, Any]], preservation: dict[str, Any]) -> dict[str, Any]:
    structures = {}
    for pdb in ("7D5B", "7D2V"):
        raw, pose = raw_path(repo_root, pdb), pose_path(repo_root, pdb)
        require(sha(raw) == RAW_SHA256[pdb] and sha(pose) == POSE_SHA256[pdb], f"{pdb}: source identity drift")
        structures[pdb] = {"raw_mmcif": raw.relative_to(repo_root).as_posix(), **meta(raw),
                           "native_reference_sdf": pose.relative_to(repo_root).as_posix(), "native_reference_sdf_sha256": POSE_SHA256[pdb],
                           "native_reference_sdf_bytes": pose.stat().st_size, "native_coordinate_sha256": NATIVE_COORDINATE_SHA256[pdb],
                           "role": "BACE2 target" if pdb == "7D5B" else "BACE1 blank-altloc native control only",
                           "model": 1, "frame": "deposited", "preparation_performed": False}
    return {"schema": SCHEMAS["source_provenance.json"], "wave": 20, "date": "2026-12-21", "status": STATUS,
            "base_commit": BASE_COMMIT, "branch": BRANCH, "structures": structures,
            "historical_receipts": preservation["historical_receipts"], "historical_trees": preservation["historical_trees"],
            "raw_structure_modifications": False, "reference_pose_modifications": False,
            "coordinate_alignment_or_frame_change": False, "network_access": False, "downloads_invoked": False,
            "credentials_or_research_desk_used": False, "historical_artifacts_modified": False}


def policy_document(repo_root: Path) -> dict[str, Any]:
    """Load the versioned trusted source, never a generated dossier policy."""
    path = repo_root / TRUSTED_POLICY_REL
    raw = path.read_bytes()
    require(sha_bytes(raw) == TRUSTED_POLICY_SHA256, "trusted geometry policy canonical SHA-256 drift")
    policy = load(path)
    validate_policy_against_module(policy)
    require(raw == json_bytes(policy), "trusted geometry policy must be canonical JSON")
    return policy


def derive_geometry(repo_root: Path = REPO_ROOT, entries_override: dict[str, dict[str, Any]] | None = None) -> dict[str, Any]:
    repo_root = repo_root.resolve()
    policy = policy_document(repo_root)
    entries = load_entries(repo_root) if entries_override is None else entries_override
    require(set(entries) == {"7D5B", "7D2V"}, "Wave20 exact two-entry source scope drift")
    ligands = {pdb: native_ligand(entries[pdb], repo_root) for pdb in ("7D5B", "7D2V")}
    preservation = historical_preservation(repo_root)
    local = local_geometry(entries["7D5B"], ligands["7D5B"])
    candidates, water_audits = derive_candidates(entries["7D5B"], ligands["7D5B"], local)
    water = water_state_document(entries["7D5B"], water_audits)
    wave13_comparison = compare_wave13_candidate_full_records(repo_root, candidates, water_audits)
    correction = planning_correction_document(wave13_comparison)
    native = native_control(entries, ligands, local, candidates, water_audits)
    blockers = blocker_document(preservation)
    source = source_document(repo_root, entries, preservation)
    return {"geometry_policy.json": policy, "source_provenance.json": source,
            "local_state_geometry.json": local, "candidate_state_assessment.json": candidates,
            "native_control_comparison.json": native, "water_state_assessment.json": water,
            "planning_control_correction.json": correction, "blocker_register.json": blockers,
            "model_uncertainty_policy.json": model_policy(), "historical_preservation": preservation}


def verification_summary(derived: dict[str, Any]) -> dict[str, Any]:
    local = derived["local_state_geometry.json"]
    return {"schema": SCHEMAS["verification/independent_verification.json"], "ok": True, "network_access": False,
            "raw_mmCIF_entries_reparsed": ["7D5B", "7D2V"], "native_reference_SDF_reparsed": ["7D5B", "7D2V"],
            "local_states_recomputed": 30, "local_status_distribution": local["local_status_distribution"],
            "polymer_C_N_bond_length_measurements": local["polymer_C_N_bond_length_measurement_count"],
            "polymer_covalent_or_1_3_excluded_pairs_2_2A": local["polymer_covalent_or_1_3_excluded_pair_count_2_2A"],
            "nonbonded_direct_heavy_overlap_pairs_2_2A": local["nonbonded_direct_heavy_overlap_pair_count_2_2A"],
            "historical_tree_pin_source_commit": BASE_COMMIT, "historical_tree_pinned_runs": len(HISTORICAL),
            "historical_tree_pinned_files": HISTORICAL_PINNED_FILE_COUNT,
            "candidate_states_recomputed": 4, "eligible_states": 0, "candidate_native_contact_pairs": EXPECTED_NATIVE_CONTACT_PAIRS,
            "candidate_receptor_positive_water_contact_pairs": EXPECTED_WATER_CONTACT_PAIRS,
            "candidate_receptor_water_heavy_atom_contact_pairs_2_2A": EXPECTED_WATER_HEAVY_CONTACT_PAIRS,
            "candidate_receptor_positive_water_unique_counts": EXPECTED_UNIQUE_WATER_CONTACTS,
            "candidate_receptor_water_heavy_atom_unique_counts_2_2A": EXPECTED_UNIQUE_WATER_HEAVY_CONTACTS,
            "planning_control_correction": "unsupported planning values replaced by raw/Wave13 values; no threshold or gate change",
            "all_four_wave13_full_candidate_records_exact": derived["planning_control_correction.json"]["all_four_full_records_compared_exactly"],
            "uniform_altloc_heavy_atom_counts": EXPECTED_CONTROLS["target_uniform_altloc_heavy_atoms"],
            "ILE134_contact_counts": EXPECTED_CONTROLS["ILE134_contacts"], "ILE134_minima_angstrom_4dp": EXPECTED_CONTROLS["ILE134_minima_angstrom_4dp"],
            "THR245_contact_counts": EXPECTED_CONTROLS["THR245_contacts"], "THR245_minima_angstrom_4dp": EXPECTED_CONTROLS["THR245_minima_angstrom_4dp"],
            "target_water_counts": {"positive": 355, "full": 342, "partial": 13, "displaced_full": 12}, "helper_chain_D_waters": 180,
            "BACE1_blank_altloc_control": {"altloc_residues": 0, "positive_full_waters": 231, "displaced_full_waters": 9, "preparation": False},
            "wave13_blockers_preserved": 19, "wave18_UNKNOWN_gap_outcomes": 3, "wave12_planned_docking_runs": 80,
            "model_accounting": {"consumed_total": 10, "global_model_cap": 30, "remaining_global_cap": 20, "new_wave20_models": 0},
            "mutation_case_count": len(MUTATION_CASES), "deterministic_regeneration_required": True,
            "strict_receipt_and_relocation_required": True, **no_action_fields()}


def report_text(derived: dict[str, Any]) -> str:
    local = derived["local_state_geometry.json"]
    return f"""# Wave 20 — BACE2 experimental-state geometry

## Status: {STATUS}

This additive AI-assisted hobby-research lane independently reparses the pinned raw **7D5B** and **7D2V** mmCIFs and native **66F** reference SDFs. It uses only the deposited model-1 frame: no alignment, coordinate generation, refinement, conversion, docking, structure download, package installation, credentials or Research Desk use occurred.

## Local experimental-state evidence

All **15** deposited 7D5B altloc residues are retained as **30 separate A/B local heavy-atom evidence records**, not receptor candidates. Each uniform inventory contains **117 alternate heavy atoms** at 0.5/0.5 occupancy; zero occupancy is unobserved and no union, averaging, A promotion or occupancy rewrite is allowed. Full entry/model/auth+label chain/entity/auth+label residue/insertion/atom/altloc identities and coordinate/source hashes are retained.

The status distribution is **{local['local_status_distribution']}**. Raw connectivity, bond lengths, two-edge angles, signed chirality triple products, least-squares planarity RMS, available peptide omega values, direct heavy-atom distances and native contacts are measurements only. The extended polymer graph records **60 peptide C-N covalent bond-length measurements** separately and retains **60 close polymer-covalent exclusions** at 2.2 A. Covalent bonds and 1-3 polymer neighbours are excluded from the nonbonded inventory, which contains **0 nonbonded direct-heavy-overlap pairs**; a synthetic 1-3 exclusion and a genuine interresidue nonbonded injection are both regression-tested. No raw peptide measurement is deleted. Deposited chemical-component records provide connectivity and stereo flags but no numeric ideal bond/angle restraints or independent geometry validator. Missing hydrogens, restraints or validators remain **UNRESOLVED** and never become a pass. No clash score, whole-receptor geometry validation, all-atom clash validation, quality rank, affinity/selectivity inference or global physical-conformer claim is made.

ILE134 native-contact counts remain **8/1** for A/B with CD1–C3 minima **3.6606/3.7172 A**. THR245 remains **14/14**, with A CG2–C20 **3.3141 A** and B OG1–C20 **3.4723 A**. Equal counts are not equivalent chemistry.

## Planning-control correction — explicitly retained

The earlier planning table was unsupported and has been corrected, not used to tune thresholds or weaken gates. Its old values were native-contact **218/230/159/187**, positive-water **238/268/192/222**, and water heavy-contact **20/48/0/16**. Raw mmCIF recomputation and the pinned Wave13 exact candidate artifacts independently agree on the corrected values below. `planning_control_correction.json` preserves both tables, source hashes, and exact four-record comparison evidence. No Wave13 artifact was modified.

## Four existing local candidates and waters

Only the four existing ILE134/THR245 combinations **AA, AB, BA and BB** are aggregated. The other 13 altloc residues remain separate unresolved evidence; no 2^15 enumeration or matching-letter coherence is inferred. Corrected candidate native-contact **PAIR** counts at inclusive 4.5 A are **AA 186 / AB 186 / BA 179 / BB 179**. Candidate receptor-positive-water contact **PAIR** counts at inclusive 4.5 A are **3186/3188/3188/3190**. Candidate receptor-water heavy-atom contact **PAIR** counts at inclusive 2.2 A are **0/0/0/0**.

Pair counts are never interchanged with unique-water counts. The separate unique-water controls are **349 unique positive waters with at least one receptor contact per candidate**, and **0 unique waters with a receptor heavy-atom contact at or below 2.2 A**. All four complete raw-derived candidate records, including complete water audits, are independently projected onto the Wave13 schema and required to equal the pinned Wave13 artifacts exactly. These are raw measurements, not plausibility, energy or docking-readiness scores.

The target retains **355 positive waters = 342 full + 13 partial**, **12** full-occupancy displaced sensitivity waters, and separate chain-D helper control with **180 waters**. Partial IDs are **{', '.join(PARTIAL_WATER_IDS)}** and are never promoted. Displaced IDs are **{', '.join(DISPLACED_WATER_IDS)}**. 7D2V remains only the existing BACE1 blank-altloc native control with zero altloc residues and 231 full waters including nine displacement-sensitivity waters; it is not prepared.

## Preservation and no-action boundary

next_modeling_scope=not_authorized; all 19 blockers remain unresolved; four candidates remain ineligible with **0 eligible receptor states**; Wave12 remains **80 planned / 0 actual docking runs**; and there are **0 candidate promotions**. Both native-contact altloc blockers, `OTHER_ALTLOC_COHERENCE_UNRESOLVED`, all gaps/sidechains and partial-water restrictions remain. All three Wave18 outcomes remain **UNKNOWN**. Model accounting remains **10/30 consumed, 20 remaining**, with zero Wave20 models, refinements, transfers, conversions or docking runs. No donor clearance/transfer or clinical, PMEL, pigment, PK, safety, reversibility, dosing or human-use claim is made.

The independent verifier reparses raw sources and recomputes every scientific record, checks strict receipt SHA-256 and exact inventory, runs **{len(MUTATION_CASES)} ordered adversarial mutations**, requires deterministic regeneration and exact relocated-archive verification, and fails closed on stale receipts at execution start. Ten historical dossiers, including pair-readiness, are pinned to independent base-commit `{BASE_COMMIT}` tree/count constants covering **{HISTORICAL_PINNED_FILE_COUNT} files**; current-disk additions, deletions, receipt edits and content edits fail even after Wave20 rehashing. Finalization synchronizes the release receipt across workflow, analysis index, unified spec and unified test, and exact canonical workflow bytes plus cheap cross-file pin equality reject comment/no-op, deletion, reordering and mixed-generation substitutions.
"""


def valid_accounting() -> dict[str, Any]:
    return {"local_altloc_residue_count": 15, "local_state_count": 30, "candidate_state_count": 4, "eligible_state_count": 0,
            "target_uniform_altloc_heavy_atom_counts": EXPECTED_CONTROLS["target_uniform_altloc_heavy_atoms"],
            "polymer_C_N_bond_length_measurements": EXPECTED_CONTROLS["polymer_C_N_bond_length_measurements"],
            "polymer_covalent_or_1_3_excluded_pairs_2_2A": EXPECTED_CONTROLS["polymer_covalent_or_1_3_excluded_pairs_2_2A"],
            "nonbonded_direct_heavy_overlap_pairs_2_2A": EXPECTED_CONTROLS["nonbonded_direct_heavy_overlap_pairs_2_2A"],
            "historical_tree_pinned_runs": len(HISTORICAL), "historical_tree_pinned_files": HISTORICAL_PINNED_FILE_COUNT,
            "candidate_native_contact_pairs": EXPECTED_NATIVE_CONTACT_PAIRS,
            "candidate_receptor_positive_water_contact_pairs": EXPECTED_WATER_CONTACT_PAIRS,
            "candidate_receptor_water_heavy_atom_contact_pairs_2_2A": EXPECTED_WATER_HEAVY_CONTACT_PAIRS,
            "candidate_receptor_positive_water_unique_counts": EXPECTED_UNIQUE_WATER_CONTACTS,
            "candidate_receptor_water_heavy_atom_unique_counts_2_2A": EXPECTED_UNIQUE_WATER_HEAVY_CONTACTS,
            "planning_control_correction_documented": True, "all_four_wave13_full_candidate_records_exact": True,
            "target_positive_water_count": 355,
            "target_full_water_count": 342, "target_partial_water_count": 13, "target_displaced_full_water_count": 12,
            "helper_chain_D_water_count": 180, "BACE1_blank_altloc_residue_count": 0,
            "wave13_blocker_count": 19, "wave18_UNKNOWN_gap_count": 3, "mutation_case_count": len(MUTATION_CASES),
            **no_action_fields(), "model_accounting": {"consumed_total": 10, "global_model_cap": 30, "remaining_global_cap": 20, "new_wave20_models": 0},
            "acceptance": redocking_gates(), "next_scope_permitted": False}


def expected_manifest_document(derived: dict[str, Any]) -> dict[str, Any]:
    return {"schema": SCHEMAS["run_manifest.json"], "wave": 20, "date": "2026-12-21", "base_commit": BASE_COMMIT,
            "branch": BRANCH, **valid_accounting(), "local_status_distribution": derived["local_state_geometry.json"]["local_status_distribution"],
            "historical_preservation": derived["historical_preservation"],
            "commands": {"execute": "python -B -S analysis/run_bace2_experimental_state_geometry.py --execute",
                         "finalize": "python -B -S analysis/run_bace2_experimental_state_geometry.py --finalize",
                         "verify": "python -B analysis/verify_bace2_experimental_state_geometry.py --offline --receipt-sha256 <release-receipt-sha256> --mutation-tests --json",
                         "focused_tests": "python -B -m unittest analysis.test_bace2_experimental_state_geometry -v"}}


def validate_receipt_identity(receipt: dict[str, Any]) -> None:
    require(receipt.get("schema") == SCHEMAS["receipt.json"], "receipt schema drift")
    require(receipt.get("wave") == 20 and receipt.get("date") == "2026-12-21" and receipt.get("base_commit") == BASE_COMMIT
            and receipt.get("branch") == BRANCH and receipt.get("status") == STATUS, "stale receipt wave/date/identity/status drift")


RECEIPT_STATIC_KEYS = {"schema", "wave", "date", "base_commit", "branch", "historical_preservation", "analysis_sources",
                       "unified_wave_accounting", "expected_file_inventory", "outputs"}


def validate_receipt_accounting(receipt: dict[str, Any]) -> None:
    require(set(receipt) == set(valid_accounting()) | RECEIPT_STATIC_KEYS, "receipt top-level key/schema drift")
    for key, value in valid_accounting().items():
        require(receipt.get(key) == value, f"receipt count/cap/claim accounting drift: {key}")
    require(receipt.get("unified_wave_accounting") == {"additive_wave20_experimental_state_geometry_receipt": True,
            "included_in_unified_numerical_wave_count": False, "existing_unified_counts_expected": {"runs": 14, "outputs": 85, "tracked_input_pins": 21},
            "unified_wave_receipt_counts_modified": False}, "receipt unified accounting drift")


def validate_policy_against_module(policy: dict[str, Any]) -> None:
    require(set(policy) == POLICY_TOP_LEVEL_KEYS, "geometry policy top-level/unknown-key drift")
    require(policy.get("schema") == SCHEMAS["geometry_policy.json"] and policy.get("policy_version") == 3, "geometry policy schema/version drift")
    require(policy.get("predeclared_before_outcome_computation") is True, "geometry policy predeclaration drift")
    require(policy.get("next_modeling_scope") == "not_authorized", "geometry policy next-modeling-scope drift")
    require(set(policy.get("status_rules", {})) == POLICY_STATUS_RULE_KEYS, "geometry policy status-rule drift")
    require(policy["status_rules"]["independent_validator_provisioned"] is False, "geometry policy validator drift")
    require_no_drift(policy.get("thresholds"), THRESHOLDS, "geometry_policy.json.thresholds", "geometry policy threshold drift")
    require_no_drift(policy.get("expected_raw_controls"), EXPECTED_CONTROLS, "geometry_policy.json.expected_raw_controls", "geometry policy raw-control drift")


def validate_record_inventories(local: dict[str, Any], candidates: dict[str, Any]) -> None:
    expected_local = sorted(state_id(resname, str(resseq), state) for resseq, resname in ALTLOCS for state in ("A", "B"))
    actual_local = [row.get("state_id") for row in local.get("records", [])]
    require(len(actual_local) == 30 and actual_local == expected_local and len(set(actual_local)) == 30, "local state IDs/order/count drift")
    actual_candidates = [row.get("candidate_code") for row in candidates.get("records", [])]
    require(actual_candidates == list(CANDIDATE_CODES) and len(set(actual_candidates)) == 4, "candidate state IDs/order/count drift")
    require(candidates.get("eligible_state_count") == 0 and all(row.get("eligible") is False and row.get("eligible_state_count_contribution") == 0 for row in candidates["records"]), "local-pass-to-global eligibility drift")
    for row in local["records"]:
        require(row["local_status"] in {"MEASURED_NOT_INDEPENDENTLY_VALIDATED", "UNRESOLVED", "LOCAL_HEAVY_GEOMETRY_ADMISSIBLE_ONLY"}, "unknown local status")
        require(row["local_status"] != "LOCAL_HEAVY_GEOMETRY_ADMISSIBLE_ONLY", "local independent validation cannot pass when validator unavailable")
        require(row["eligible_receptor_candidate"] is False and row["blocker_clearance_contribution"] == 0, "local-pass-to-global eligibility drift")


def canonical_workflow(receipt_sha256: str) -> str:
    """Verifier-owned exact workflow text; any command/comment/order edit fails."""
    require(valid_hash(receipt_sha256), "canonical workflow requires a lowercase receipt SHA-256")
    return f"""name: BACE2 experimental-state geometry
on:
  push:
    branches: [main, {BRANCH}]
  pull_request:
  workflow_dispatch:

permissions:
  contents: read

jobs:
  verify-bace2-experimental-state-geometry:
    runs-on: ubuntu-24.04
    timeout-minutes: 30
    steps:
      - &checkout
        uses: actions/checkout@3d3c42e5aac5ba805825da76410c181273ba90b1 # v7.0.1
        with:
          persist-credentials: false
          fetch-depth: 0
      - &setup-python
        uses: actions/setup-python@a26af69be951a213d495a4c3e4e4022e16d87065 # v5
        with:
          python-version: '3.12'
      - name: Verify pinned Wave 20 geometry offline
        run: python -B analysis/verify_bace2_experimental_state_geometry.py --offline --receipt-sha256 {receipt_sha256} --mutation-tests --json

  test-bace2-experimental-state-geometry:
    runs-on: ubuntu-24.04
    timeout-minutes: 90
    steps:
      - *checkout
      - *setup-python
      - &install-verification-dependencies
        name: Install verification dependencies
        run: python -m pip install numpy==2.5.4 rdkit==2026.9.3
      - &assert-rdkit
        name: Assert mandatory RDKit and InChI availability
        run: python -B -c "import rdkit; from rdkit import Chem; from rdkit.Chem import inchi; assert inchi.INCHI_AVAILABLE; mol=Chem.MolFromSmiles('CC'); assert Chem.MolToInchi(mol) == 'InChI=1S/C2H6/c1-2/h1-2H3'; assert Chem.MolToInchiKey(mol) == 'OTMSDBZUPAUEDD-UHFFFAOYSA-N'; print(rdkit.__version__)"
      - name: Run Wave 20 focused scientific and mutation tests
        run: python -B -m unittest discover -s analysis -p 'test_bace2_experimental_state_geometry.py' -v

  verify-wave-receipts:
    runs-on: ubuntu-24.04
    timeout-minutes: 15
    steps:
      - *checkout
      - *setup-python
      - *install-verification-dependencies
      - *assert-rdkit
      - name: Verify historical receipts and every additive lane including Wave 20
        run: python -B analysis/verify_wave_receipts.py --check-explorer --json

  test-wave-receipt-verifier:
    runs-on: ubuntu-24.04
    timeout-minutes: 90
    steps:
      - *checkout
      - *setup-python
      - *install-verification-dependencies
      - *assert-rdkit
      - name: Run unified receipt verifier tests
        run: python -B -m unittest discover -s analysis -p 'test_verify_wave_receipts.py' -v
"""


PUBLIC_PIN_PATTERNS = {
    "workflow": (".github/workflows/bace2-experimental-state-geometry.yml", r"verify_bace2_experimental_state_geometry\.py --offline --receipt-sha256 ([0-9a-f]{64})"),
    "root_README": ("README.md", r"\.venv/bin/python3 -B analysis/verify_bace2_experimental_state_geometry\.py \\\s*--offline --receipt-sha256 ([0-9a-f]{64})"),
    "analysis_README": ("analysis/README.md", r"\.venv/bin/python3 -B analysis/verify_bace2_experimental_state_geometry\.py --offline --receipt-sha256 ([0-9a-f]{64})"),
    "unified_spec": ("analysis/verify_wave_receipts.py", r'("name": "bace2_experimental_state_geometry",\s*"run": "bace2-experimental-state-geometry-run-2026-12-21",\s*"verifier": "verify_bace2_experimental_state_geometry\.py",\s*"receipt_sha256": ")([0-9a-f]{64})(")'),
    "unified_test": ("analysis/test_verify_wave_receipts.py", r'(WAVE20_RECEIPT_SHA256 = ")([0-9a-f]{64})(")'),
}


def release_pin_consistency(repo_root: Path = REPO_ROOT) -> dict[str, str]:
    """Cheap exact cross-file pin and canonical workflow gate."""
    repo_root = repo_root.resolve()
    actual = sha(repo_root / OUT_REL / "receipt.json")
    values = {"receipt": actual}
    for name, (relative, pattern) in PUBLIC_PIN_PATTERNS.items():
        text = (repo_root / relative).read_text(encoding="utf-8")
        match = re.search(pattern, text)
        require(match is not None, f"Wave20 public receipt pin missing/unparseable: {name}")
        values[name] = match.group(2) if name in {"unified_spec", "unified_test"} else match.group(1)
    require(all(value == actual for value in values.values()), f"Wave20 public receipt pin mismatch: {values}")
    workflow = (repo_root / PUBLIC_PIN_PATTERNS["workflow"][0]).read_text(encoding="utf-8")
    require(workflow == canonical_workflow(actual), "canonical workflow command structure drift")
    require(sha(repo_root / PUBLIC_PIN_PATTERNS["workflow"][0]) == sha_bytes(canonical_workflow(actual).encode("utf-8")), "canonical workflow SHA-256 drift")
    return values


def replace_public_pin(text: str, pattern: str, receipt_sha256: str, label: str) -> str:
    def replacement(match: re.Match[str]) -> str:
        if label in {"unified_spec", "unified_test"}:
            return match.group(1) + receipt_sha256 + match.group(3)
        return match.group(0).replace(match.group(1), receipt_sha256, 1)
    updated, count = re.subn(pattern, replacement, text, count=1)
    require(count == 1, f"Wave20 public pin synchronization failed: {label}")
    return updated


def atomic_write_text(path: Path, text: str) -> None:
    temporary = path.with_name(f".{path.name}.wave20-release.tmp")
    try:
        temporary.write_text(text, encoding="utf-8")
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


def synchronize_public_release(repo_root: Path, receipt_sha256: str) -> None:
    """Stage all public updates and roll back every attempted file on failure."""
    repo_root = repo_root.resolve()
    require(valid_hash(receipt_sha256), "release synchronization requires receipt SHA-256")
    updates: dict[Path, str] = {repo_root / PUBLIC_PIN_PATTERNS["workflow"][0]: canonical_workflow(receipt_sha256)}
    for name in ("root_README", "analysis_README", "unified_spec", "unified_test"):
        relative, pattern = PUBLIC_PIN_PATTERNS[name]
        path = repo_root / relative
        updates[path] = replace_public_pin(path.read_text(encoding="utf-8"), pattern, receipt_sha256, name)
    originals = {path: path.read_bytes() for path in updates}
    attempted: list[Path] = []
    try:
        for path, text in updates.items():
            attempted.append(path)
            atomic_write_text(path, text)
        require(release_pin_consistency(repo_root)["receipt"] == receipt_sha256, "post-release public pin consistency failure")
    except Exception as exc:
        rollback_errors = []
        for path in reversed(attempted):
            try:
                atomic_write_text(path, originals[path].decode("utf-8"))
            except Exception as rollback_exc:  # pragma: no cover - exercised only by persistent I/O failures
                rollback_errors.append(f"{path}: {rollback_exc}")
        if rollback_errors:
            raise RuntimeError(f"public pin rollback failed: {rollback_errors}") from exc
        raise


def validate_public_integration(repo_root: Path, receipt_sha256: str) -> None:
    root = (repo_root / "README.md").read_text(encoding="utf-8")
    analysis = (repo_root / "analysis/README.md").read_text(encoding="utf-8")
    unified = (repo_root / "analysis/verify_wave_receipts.py").read_text(encoding="utf-8")
    require("(analysis/bace2-experimental-state-geometry-run-2026-12-21/BACE2_EXPERIMENTAL_STATE_GEOMETRY.md)" in root and "Wave20 experimental-state-geometry lane" in root, "root README Wave20 integration drift")
    require("(bace2-experimental-state-geometry-run-2026-12-21/BACE2_EXPERIMENTAL_STATE_GEOMETRY.md)" in analysis and "Wave20 experimental-state-geometry lane" in analysis, "analysis README Wave20 integration drift")
    require('"run": "bace2-experimental-state-geometry-run-2026-12-21"' in unified and '"verifier": "verify_bace2_experimental_state_geometry.py"' in unified, "unified Wave20 integration drift")
    require(release_pin_consistency(repo_root)["receipt"] == receipt_sha256, "public release receipt/canonical workflow mismatch")


@contextlib.contextmanager
def offline_network_guard():
    def forbidden(*args, **kwargs):
        raise ValueError("offline verifier attempted network access")
    original_socket, original_create = socket.socket, socket.create_connection
    socket.socket = forbidden
    socket.create_connection = forbidden
    try:
        yield
    finally:
        socket.socket, socket.create_connection = original_socket, original_create


def expect_failure(function, fragment: str) -> str:
    try:
        function()
    except (ValueError, KeyError, TypeError, FileNotFoundError) as exc:
        require(fragment in str(exc), f"expected {fragment!r}, got: {exc}")
        return fragment
    raise ValueError(f"failure {fragment!r} was not detected")


def exercise_workflow_mutation(repo_root: Path, dossier: Path, workflow_text: str, *, check_public_integration: bool = False) -> None:
    """Exercise production release/public gates on a minimal temporary release tree."""
    with tempfile.TemporaryDirectory(prefix="wave21-production-workflow-") as temporary:
        root = Path(temporary)
        relatives = {f"{OUT_REL}/receipt.json", "README.md", "analysis/README.md",
                     *(value[0] for value in PUBLIC_PIN_PATTERNS.values())}
        for relative in relatives:
            target = root / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            source = dossier / "receipt.json" if relative == f"{OUT_REL}/receipt.json" else repo_root / relative
            shutil.copy2(source, target)
        release_pin = sha(dossier / "receipt.json")
        synchronize_public_release(root, release_pin)
        workflow_path = root / PUBLIC_PIN_PATTERNS["workflow"][0]
        workflow_path.write_text(workflow_text, encoding="utf-8")
        expect_failure(lambda: release_pin_consistency(root), "canonical workflow command structure drift")
        if check_public_integration:
            expect_failure(lambda: validate_public_integration(root, release_pin),
                           "canonical workflow command structure drift")


def exercise_analysis_source_drift(repo_root: Path, dossier: Path, relative: str) -> None:
    """Prove receipt source hashes fail before any raw-source derivation is possible."""
    with tempfile.TemporaryDirectory(prefix="wave21-analysis-source-drift-") as temporary:
        root = Path(temporary)
        for source_relative in SOURCE_SCRIPTS:
            target = root / source_relative
            target.parent.mkdir(parents=True, exist_ok=True)
            target.symlink_to(repo_root / source_relative)
        target = root / relative
        target.unlink()
        target.write_bytes((repo_root / relative).read_bytes() + b"\n# injected source drift\n")
        expect_failure(lambda: verify_dossier(dossier, root, expected_receipt_sha256=sha(dossier / "receipt.json"),
                                              execute_mutations=False, check_public_integration=False),
                       f"analysis source hash drift: {relative}")


def exercise_root_readme_pin_drift(repo_root: Path, dossier: Path) -> None:
    """Require production consistency to reject a root-README-only pin edit."""
    with tempfile.TemporaryDirectory(prefix="wave21-root-readme-pin-") as temporary:
        root = Path(temporary)
        relatives = {f"{OUT_REL}/receipt.json", *(value[0] for value in PUBLIC_PIN_PATTERNS.values())}
        for relative in relatives:
            target = root / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            source = dossier / "receipt.json" if relative == f"{OUT_REL}/receipt.json" else repo_root / relative
            shutil.copy2(source, target)
        release_pin = sha(dossier / "receipt.json")
        synchronize_public_release(root, release_pin)
        readme = root / PUBLIC_PIN_PATTERNS["root_README"][0]
        readme.write_text(readme.read_text(encoding="utf-8").replace(release_pin, "0" * 64, 1), encoding="utf-8")
        expect_failure(lambda: release_pin_consistency(root), "Wave20 public receipt pin mismatch")


def validate_mutation_document(mutations: dict[str, Any]) -> None:
    require(set(mutations) == {"schema", "baseline_verification_ok", "case_count", "passed_count", "all_passed", "cases",
            "required_mutation_coverage", "temporary_mutated_dossiers_retained", "raw_sources_modified", "historical_artifacts_modified"}, "mutation record top-level schema drift")
    require(mutations["schema"] == SCHEMAS["verification/mutation_results.json"], "mutation record schema drift")
    require(mutations["baseline_verification_ok"] is True and mutations["case_count"] == mutations["passed_count"] == len(MUTATION_CASES) and mutations["all_passed"] is True, "mutation baseline/count/pass flags drift")
    require(mutations["required_mutation_coverage"] == list(MUTATION_CASES), "mutation required coverage drift")
    require([row.get("case") for row in mutations["cases"]] == list(MUTATION_CASES), "mutation case names/order drift")
    for row in mutations["cases"]:
        require(set(row) == {"case", "detected", "evidence", "passed"} and row["detected"] is True and row["passed"] is True and isinstance(row["evidence"], str) and row["evidence"].strip(), "mutation case evidence/detection schema drift")
    require(mutations["temporary_mutated_dossiers_retained"] is False and mutations["raw_sources_modified"] is False and mutations["historical_artifacts_modified"] is False, "mutation preservation flags drift")


def clone_dossier_for_mutation(dossier: Path, mutant: Path, relative: str | None = None) -> None:
    """Symlink read-only files; physically copy only receipt and mutation targets."""
    mutant.mkdir(parents=True)
    for source in dossier.rglob("*"):
        if not source.is_file():
            continue
        name = source.relative_to(dossier).as_posix()
        target = mutant / name
        target.parent.mkdir(parents=True, exist_ok=True)
        if name == "receipt.json" or name == relative:
            shutil.copy2(source, target)
        else:
            target.symlink_to(source)


def rehash_mutant(dossier: Path, relative: str) -> str:
    receipt_path = dossier / "receipt.json"
    receipt = load(receipt_path)
    receipt["outputs"][relative] = meta(dossier / relative)
    receipt_path.write_bytes(json_bytes(receipt))
    return sha(receipt_path)


def reflect_point(point: list[float], a: list[float], b: list[float], c: list[float]) -> list[float]:
    normal = cross([b[i] - a[i] for i in range(3)], [c[i] - a[i] for i in range(3)])
    norm = math.sqrt(dot(normal, normal))
    require(norm > 0, "chirality mutation plane is degenerate")
    normal = [value / norm for value in normal]
    signed = dot([point[i] - a[i] for i in range(3)], normal)
    return [point[i] - 2 * signed * normal[i] for i in range(3)]


def rotated_vector(vector: list[float], axis: list[float], degrees: float) -> list[float]:
    norm = math.sqrt(dot(axis, axis))
    require(norm > 0, "rotation mutation axis is degenerate")
    unit = [value / norm for value in axis]
    angle = math.radians(degrees)
    return [vector[i] * math.cos(angle) + cross(unit, vector)[i] * math.sin(angle) + unit[i] * dot(unit, vector) * (1 - math.cos(angle)) for i in range(3)]


def run_mutation_tests(repo_root: Path = REPO_ROOT, dossier: Path = DEFAULT_DOSSIER, *, check_public_integration: bool = True) -> dict[str, Any]:
    repo_root, dossier = repo_root.resolve(), dossier.resolve()
    source_tree_before = tree_record(dossier)
    entries = load_entries(repo_root)
    baseline = derive_geometry(repo_root, entries_override=entries)
    ligand = native_ligand(entries["7D5B"], repo_root)
    baseline_records = {row["state_id"]: row for row in baseline["local_state_geometry.json"]["records"]}
    cases: list[dict[str, Any]] = []

    def record(name: str, evidence: str) -> None:
        require(name in MUTATION_CASES, f"unknown mutation case {name}")
        require(len(cases) == MUTATION_CASES.index(name), f"mutation order drift at {name}")
        cases.append({"case": name, "detected": True, "evidence": evidence, "passed": True})

    def changed_entries(pdb: str, change) -> dict[str, dict[str, Any]]:
        changed = copy.deepcopy(entries)
        change(changed[pdb]["atoms"])
        return changed

    def local_mutation(name: str, resseq: int, resname: str, state: str, atom_name: str, change, measurement) -> None:
        changed = copy.deepcopy(entries)
        atom = next(atom for atom in changed["7D5B"]["atoms"] if atom["group"] == "ATOM" and atom["auth_chain"] == "A"
                    and atom["auth_seq"] == str(resseq) and atom["altloc"] == state and atom["atom"] == atom_name)
        change(atom)
        mutated = measure_local_state(changed["7D5B"], ligand, resseq, resname, state)
        baseline_record = baseline_records[state_id(resname, str(resseq), state)]
        measurement(baseline_record, mutated)
        expect_failure(lambda: require(mutated == baseline_record, "independently rederived local_state_geometry.json drift"),
                       "independently rederived local_state_geometry.json drift")
        record(name, f"{resname}{resseq} {state} {atom_name} mutation changes the independently recomputed measurement and exact-record verification rejects it")

    def verify_rehashed_mutant(mutant: Path, relative: str, expected_error: str) -> None:
        pin = rehash_mutant(mutant, relative)
        expect_failure(lambda: verify_dossier(mutant, repo_root, expected_receipt_sha256=pin, execute_mutations=False,
                                              public_receipt_sha256=sha(dossier / "receipt.json"), check_public_integration=check_public_integration), expected_error)

    ile = next(atom for atom in entries["7D5B"]["atoms"] if atom["group"] == "ATOM" and atom["auth_seq"] == "134" and atom["altloc"] == "A")
    changed = changed_entries("7D5B", lambda atoms: next(atom for atom in atoms if atom["atom_site_id"] == ile["atom_site_id"]).update(altloc="C"))
    expect_failure(lambda: derive_geometry(repo_root, entries_override=changed), "117-heavy-atom uniform-state drift")
    record("altloc_substitution", "ILE134 A-to-C substitution fails the exact A/B 117-atom controls")

    changed = copy.deepcopy(entries)
    changed["7D5B"]["atoms"] = [atom for atom in entries["7D5B"]["atoms"] if atom["atom_site_id"] != ile["atom_site_id"]]
    expect_failure(lambda: derive_geometry(repo_root, entries_override=changed), "117-heavy-atom uniform-state drift")
    record("altloc_deletion", "deleting one ILE134 A record cannot be hidden by the remaining alternate state")

    ile_cd1_a = next(atom for atom in entries["7D5B"]["atoms"] if atom["group"] == "ATOM" and atom["auth_seq"] == "134" and atom["atom"] == "CD1" and atom["altloc"] == "A")
    ile_cd1_b = next(atom for atom in entries["7D5B"]["atoms"] if atom["group"] == "ATOM" and atom["auth_seq"] == "134" and atom["atom"] == "CD1" and atom["altloc"] == "B")
    averaged = [(a + b) / 2 for a, b in zip(ile_cd1_a["xyz_angstrom"], ile_cd1_b["xyz_angstrom"])]
    changed = changed_entries("7D5B", lambda atoms: next(atom for atom in atoms if atom["atom_site_id"] == ile_cd1_a["atom_site_id"]).update(xyz_angstrom=averaged))
    expect_failure(lambda: derive_geometry(repo_root, entries_override=changed), "candidate native-contact control drift")
    record("altloc_coordinate_averaging", "A/B coordinate averaging changes the independent ILE134 native-contact control")

    changed = copy.deepcopy(entries)
    changed["7D5B"]["atoms"] = [atom for atom in entries["7D5B"]["atoms"] if not (atom["auth_seq"] == "134" and atom["altloc"] == "B")]
    expect_failure(lambda: derive_geometry(repo_root, entries_override=changed), "117-heavy-atom uniform-state drift")
    record("altloc_A_promotion", "deleting ILE134 B fails rather than silently promoting A")

    changed = changed_entries("7D5B", lambda atoms: next(atom for atom in atoms if atom["atom_site_id"] == ile["atom_site_id"]).update(occupancy=0.0))
    expect_failure(lambda: derive_geometry(repo_root, entries_override=changed), "117-heavy-atom uniform-state drift")
    record("zero_occupancy_altloc", "zero occupancy is unobserved and breaks the exact positive-heavy inventory")

    ca_center = next(atom for atom in entries["7D5B"]["atoms"] if atom["group"] == "ATOM" and atom["auth_seq"] == "33" and atom["altloc"] == "A" and atom["atom"] == "CA")
    neighbours = [next(atom for atom in entries["7D5B"]["atoms"] if atom["group"] == "ATOM" and atom["auth_seq"] == "33" and atom["altloc"] == "A" and atom["atom"] == name) for name in ("N", "C", "CB")]
    reflected = reflect_point(ca_center["xyz_angstrom"], *[atom["xyz_angstrom"] for atom in neighbours])
    local_mutation("CA_chirality_inversion", 33, "GLU", "A", "CA", lambda atom: atom.update(xyz_angstrom=reflected),
                   lambda base, changed_record: require(base["chirality_measurements"][0]["signed_triple_product_angstrom3"] * changed_record["chirality_measurements"][0]["signed_triple_product_angstrom3"] < 0, "CA chirality sign did not invert"))

    cb_center = next(atom for atom in entries["7D5B"]["atoms"] if atom["group"] == "ATOM" and atom["auth_seq"] == "134" and atom["altloc"] == "A" and atom["atom"] == "CB")
    cb_neighbours = [next(atom for atom in entries["7D5B"]["atoms"] if atom["group"] == "ATOM" and atom["auth_seq"] == "134" and atom["altloc"] == "A" and atom["atom"] == name) for name in ("CA", "CG1", "CG2")]
    cb_reflected = reflect_point(cb_center["xyz_angstrom"], *[atom["xyz_angstrom"] for atom in cb_neighbours])
    local_mutation("CB_chirality_inversion", 134, "ILE", "A", "CB", lambda atom: atom.update(xyz_angstrom=cb_reflected),
                   lambda base, changed_record: require(next(row for row in base["chirality_measurements"] if row["center"] == "CB")["signed_triple_product_angstrom3"] * next(row for row in changed_record["chirality_measurements"] if row["center"] == "CB")["signed_triple_product_angstrom3"] < 0, "CB chirality sign did not invert"))

    bond_origin = next(atom for atom in entries["7D5B"]["atoms"] if atom["group"] == "ATOM" and atom["auth_seq"] == "134" and atom["altloc"] == "A" and atom["atom"] == "CG1")
    lengthened = [ile_cd1_a["xyz_angstrom"][i] + 0.5 * (ile_cd1_a["xyz_angstrom"][i] - bond_origin["xyz_angstrom"][i]) for i in range(3)]
    local_mutation("bond_length_corruption", 134, "ILE", "A", "CD1", lambda atom: atom.update(xyz_angstrom=lengthened),
                   lambda base, changed_record: require(next(row for row in base["bond_length_measurements"] if row["atoms"] == ["CD1", "CG1"])["distance_angstrom"] != next(row for row in changed_record["bond_length_measurements"] if row["atoms"] == ["CD1", "CG1"])["distance_angstrom"], "bond length mutation was not measured"))

    vector = [ile_cd1_a["xyz_angstrom"][i] - bond_origin["xyz_angstrom"][i] for i in range(3)]
    axis = cross(vector, [1.0, 0.0, 0.0]) if abs(vector[0]) < 0.9 * math.sqrt(dot(vector, vector)) else cross(vector, [0.0, 1.0, 0.0])
    rotated = rotated_vector(vector, axis, 30.0)
    rotated_xyz = [bond_origin["xyz_angstrom"][i] + rotated[i] for i in range(3)]
    local_mutation("bond_angle_corruption", 134, "ILE", "A", "CD1", lambda atom: atom.update(xyz_angstrom=rotated_xyz),
                   lambda base, changed_record: require(next(row for row in base["bond_angle_measurements"] if row["atoms"] == ["CB", "CG1", "CD1"])["angle_degrees"] != next(row for row in changed_record["bond_angle_measurements"] if row["atoms"] == ["CB", "CG1", "CD1"])["angle_degrees"], "bond angle mutation was not measured"))

    glu_oe2 = next(atom for atom in entries["7D5B"]["atoms"] if atom["group"] == "ATOM" and atom["auth_seq"] == "33" and atom["altloc"] == "A" and atom["atom"] == "OE2")
    local_mutation("planarity_corruption", 33, "GLU", "A", "OE2", lambda atom: atom.update(xyz_angstrom=[atom["xyz_angstrom"][0] + 1.0, atom["xyz_angstrom"][1] + 0.7, atom["xyz_angstrom"][2] - 0.4]),
                   lambda base, changed_record: require(next(row for row in base["planarity_measurements"] if row["plane_id"] == "center:CD")["least_squares_plane_rms_angstrom"] != next(row for row in changed_record["planarity_measurements"] if row["plane_id"] == "center:CD")["least_squares_plane_rms_angstrom"], "planarity mutation was not measured"))

    local_mutation("cis_trans_corruption", 33, "GLU", "A", "N", lambda atom: atom.update(xyz_angstrom=[atom["xyz_angstrom"][0] + 2.0, atom["xyz_angstrom"][1] - 1.0, atom["xyz_angstrom"][2] + 0.5]),
                   lambda base, changed_record: require(base["peptide_omega_measurement"]["omega_degrees"] != changed_record["peptide_omega_measurement"]["omega_degrees"], "omega mutation was not measured"))

    ile36_cd1 = next(atom for atom in entries["7D5B"]["atoms"] if atom["group"] == "ATOM" and atom["auth_seq"] == "36" and atom["altloc"] == "A" and atom["atom"] == "CD1")
    local_mutation("direct_heavy_overlap", 36, "ILE", "A", "CG2", lambda atom: atom.update(xyz_angstrom=list(ile36_cd1["xyz_angstrom"])),
                   lambda base, changed_record: require(len(changed_record["direct_heavy_overlap_measurements_2_2A"]) > len(base["direct_heavy_overlap_measurements_2_2A"]), "direct overlap was not measured"))

    changed = copy.deepcopy(entries)
    target_n = next(atom for atom in changed["7D5B"]["atoms"] if atom["group"] == "ATOM" and atom["auth_seq"] == "33" and atom["altloc"] == "A" and atom["atom"] == "N")
    previous_ca = next(atom for atom in changed["7D5B"]["atoms"] if atom["group"] == "ATOM" and atom["auth_chain"] == "A" and atom["auth_seq"] == "32" and atom["atom"] == "CA" and not atom["altloc"])
    previous_ca["xyz_angstrom"] = [target_n["xyz_angstrom"][0] + 0.1, target_n["xyz_angstrom"][1] + 0.2, target_n["xyz_angstrom"][2] - 0.1]
    mutated = measure_local_state(changed["7D5B"], ligand, 33, "GLU", "A")
    excluded_1_3 = [row for row in mutated["polymer_covalent_or_1_3_exclusions_2_2A"] if row["graph_separation"] == 2 and any(atom["auth_seq"] == "32" and atom["atom"] == "CA" for atom in row["atoms"])]
    require(excluded_1_3, "polymer 1-3 overlap was not retained as a covalent-neighbour exclusion")
    require(not any(any(atom["auth_seq"] == "33" and atom["atom"] == "N" for atom in row["atoms"]) and any(atom["auth_seq"] == "32" and atom["atom"] == "CA" for atom in row["atoms"]) for row in mutated["direct_heavy_overlap_measurements_2_2A"]), "polymer 1-3 neighbour was mislabeled nonbonded")
    expect_failure(lambda: require(mutated == baseline_records[state_id("GLU", "33", "A")], "independently rederived local_state_geometry.json drift"), "independently rederived local_state_geometry.json drift")
    record("polymer_1_3_overlap_excluded", "a synthetic polymer 1-3 overlap is retained as covalent exclusion, never nonbonded evidence")

    changed = copy.deepcopy(entries)
    target = next(atom for atom in changed["7D5B"]["atoms"] if atom["group"] == "ATOM" and atom["auth_seq"] == "33" and atom["altloc"] == "A" and atom["atom"] == "OE1")
    external = next(atom for atom in changed["7D5B"]["atoms"] if atom["group"] == "ATOM" and atom["auth_chain"] == "A" and atom["auth_seq"] == "100" and atom["atom"] == "CA" and not atom["altloc"])
    external["xyz_angstrom"] = list(target["xyz_angstrom"])
    mutated = measure_local_state(changed["7D5B"], ligand, 33, "GLU", "A")
    baseline_record = baseline_records[state_id("GLU", "33", "A")]
    injected = [row for row in mutated["direct_heavy_overlap_measurements_2_2A"] if row["scope"] == "interresidue_receptor_nonbonded" and any(atom["auth_seq"] == "100" for atom in row["atoms"])]
    require(injected, "genuine interresidue nonbonded overlap injection was not detected")
    expect_failure(lambda: require(mutated == baseline_record, "independently rederived local_state_geometry.json drift"), "independently rederived local_state_geometry.json drift")
    record("interresidue_nonbonded_overlap_injection", "a genuine nonbonded interresidue overlap remains detectable after polymer covalent/1-3 exclusions")

    changed = copy.deepcopy(entries)
    del changed["7D5B"]["restraints"]["GLU"]
    unresolved = measure_local_state(changed["7D5B"], ligand, 33, "GLU", "A")
    missing_baseline = baseline_records[state_id("GLU", "33", "A")]
    known_close_pairs = [row for row in missing_baseline["polymer_covalent_or_1_3_exclusions_2_2A"]
                         if row["graph_separation"] in {1, 2} and row["distance_angstrom"] <= THRESHOLDS["heavy_overlap_max_angstrom_inclusive"]]
    require(known_close_pairs, "missing-restraints regression lacks a known close polymer pair")
    require(unresolved["local_status"] == "UNRESOLVED" and not unresolved["bond_length_measurements"], "missing restraints did not remain unresolved")
    require(not unresolved["direct_heavy_overlap_measurements_2_2A"], "known close pairs were classified with an empty graph")
    require(not unresolved["polymer_covalent_or_1_3_exclusions_2_2A"], "missing connectivity fabricated polymer covalent/1-3 exclusions")
    for field in ("polymer_covalent_or_1_3_exclusions_2_2A", "direct_heavy_overlap_measurements_2_2A"):
        require(unresolved[f"{field}_status"] == "UNRESOLVED_MISSING_RESTRAINTS" and unresolved[f"{field}_reason"],
                f"missing restraints did not explain unresolved {field}")
    require(all(row["status"] == "UNRESOLVED_MISSING_RESTRAINTS" and row["reason"] for row in unresolved["polymer_C_N_bond_length_measurements"]),
            "missing restraints did not explain unresolved polymer covalent measurements")
    require(unresolved["all_atom_geometry_status"] != "PASS" and unresolved["independent_validation_status"] != "PASS",
            "missing restraints produced a geometry pass")
    expect_failure(lambda: require(unresolved == missing_baseline, "independently rederived local_state_geometry.json drift"), "independently rederived local_state_geometry.json drift")
    record("missing_restraints", "known close pairs stay nonclassified with explicit unresolved reasons; no empty-graph nonbonded claim or geometry pass")

    with tempfile.TemporaryDirectory(prefix="wave20-validator-") as temporary:
        mutant = Path(temporary) / "dossier"; clone_dossier_for_mutation(dossier, mutant, "local_state_geometry.json")
        path = mutant / "local_state_geometry.json"; value = load(path)
        value["records"][0]["local_status"] = "LOCAL_HEAVY_GEOMETRY_ADMISSIBLE_ONLY"
        value["records"][0]["independent_validation_status"] = "PASS"
        path.write_bytes(json_bytes(value))
        verify_rehashed_mutant(mutant, "local_state_geometry.json", "local independent validation cannot pass when validator unavailable")
    record("unavailable_independent_validator", "a fabricated independent local pass is rejected because no independent validator is provisioned")

    ligand_c3 = next(atom for atom in entries["7D5B"]["atoms"] if atom["group"] == "HETATM" and atom["auth_resname"] == "66F" and atom["atom"] == "C3")
    changed = changed_entries("7D5B", lambda atoms: next(atom for atom in atoms if atom["atom_site_id"] == ligand_c3["atom_site_id"]).update(xyz_angstrom=[value + 0.25 for value in ligand_c3["xyz_angstrom"]]))
    expect_failure(lambda: native_ligand(changed["7D5B"], repo_root), "native 66F coordinate drift")
    record("native_ligand_substitution", "native 66F atom substitution fails the exact coordinate identity pin")

    changed = copy.deepcopy(entries)
    for atom in changed["7D5B"]["atoms"]:
        atom["xyz_angstrom"] = [value + 1.0 for value in atom["xyz_angstrom"]]
    expect_failure(lambda: native_ligand(changed["7D5B"], repo_root), "native 66F coordinate drift")
    record("native_frame_substitution", "a frame-wide coordinate shift cannot substitute for the deposited native frame")

    expect_failure(lambda: native_ligand(entries["7D5B"], repo_root, reference_override=pose_path(repo_root, "7D2V")), "reference pose hash drift")
    record("native_reference_substitution", "the BACE1 SDF cannot replace the BACE2 native reference")

    with tempfile.TemporaryDirectory(prefix="wave20-candidate-contact-") as temporary:
        mutant = Path(temporary) / "dossier"; clone_dossier_for_mutation(dossier, mutant, "candidate_state_assessment.json")
        path = mutant / "candidate_state_assessment.json"; value = load(path)
        value["records"][0]["native_contact_measurements_4_5A"][0]["distance_angstrom"] += 0.125
        path.write_bytes(json_bytes(value))
        verify_rehashed_mutant(mutant, "candidate_state_assessment.json", "independently rederived candidate_state_assessment.json drift")
    record("candidate_contact_substitution", "an internally rehashed candidate distance substitution fails raw recomputation")

    with tempfile.TemporaryDirectory(prefix="wave20-candidate-water-") as temporary:
        mutant = Path(temporary) / "dossier"; clone_dossier_for_mutation(dossier, mutant, "water_state_assessment.json")
        path = mutant / "water_state_assessment.json"; value = load(path)
        audit = value["candidate_water_audits"]["7D5B__ILE134-A__THR245-A"]
        audit["waters"][0]["candidate_receptor_contacts_4_5A"] = []
        path.write_bytes(json_bytes(value))
        verify_rehashed_mutant(mutant, "water_state_assessment.json", "independently rederived water_state_assessment.json drift")
    record("candidate_water_substitution", "candidate-water contact deletion remains detectable after internal rehashing")

    water501 = next(atom for atom in entries["7D5B"]["atoms"] if atom["auth_chain"] == "A" and atom["auth_resname"] == "HOH" and atom["auth_seq"] == "501")
    changed = changed_entries("7D5B", lambda atoms: next(atom for atom in atoms if atom["atom_site_id"] == water501["atom_site_id"]).update(occupancy=1.0))
    expect_failure(lambda: derive_geometry(repo_root, entries_override=changed), "water occupancy/displacement control drift")
    record("partial_water_promotion", "promoting water 501 to full occupancy breaks the independent 342/13 partition")

    semantic_cases = [
        ("local_pass_to_global_eligibility", "candidate_state_assessment.json", "local-pass-to-global eligibility drift"),
        ("donor_clearance_transfer", "blocker_register.json", "independently rederived blocker_register.json drift"),
        ("UNKNOWN_to_clearance", "blocker_register.json", "independently rederived blocker_register.json drift"),
    ]
    for name, relative, error in semantic_cases:
        with tempfile.TemporaryDirectory(prefix=f"wave20-{name}-") as temporary:
            mutant = Path(temporary) / "dossier"; clone_dossier_for_mutation(dossier, mutant, relative)
            path = mutant / relative; value = load(path)
            if name == "local_pass_to_global_eligibility":
                value["records"][0]["eligible"] = True; value["eligible_state_count"] = 1
            elif name == "donor_clearance_transfer":
                value["donor_clearance_or_transfer_established"] = True
            else:
                value["wave18_gap_outcomes"]["A176-182"]["classification"] = "CLEARED"
            path.write_bytes(json_bytes(value))
            verify_rehashed_mutant(mutant, relative, error)
        record(name, error)

    counter_cases = [
        ("model_counter_contradiction", "run_manifest.json", "models_remaining", 19, "manifest complete identity/static document drift"),
        ("refinement_counter_contradiction", "raw_outputs/no_actions.json", "wave20_refinement_count", 1, "raw no-action counters drift"),
        ("conversion_counter_contradiction", "raw_outputs/no_actions.json", "wave20_conversion_count", 1, "raw no-action counters drift"),
        ("docking_counter_contradiction", "raw_outputs/no_actions.json", "actual_docking_run_count", 1, "raw no-action counters drift"),
        ("promotion_counter_contradiction", "raw_outputs/no_actions.json", "candidate_promotion_count", 1, "raw no-action counters drift"),
    ]
    for name, relative, field, replacement, error in counter_cases:
        with tempfile.TemporaryDirectory(prefix=f"wave20-{name}-") as temporary:
            mutant = Path(temporary) / "dossier"; clone_dossier_for_mutation(dossier, mutant, relative)
            path = mutant / relative; value = load(path); value[field] = replacement; path.write_bytes(json_bytes(value))
            verify_rehashed_mutant(mutant, relative, error)
        record(name, error)

    with tempfile.TemporaryDirectory(prefix="wave20-new-combination-") as temporary:
        mutant = Path(temporary) / "dossier"; clone_dossier_for_mutation(dossier, mutant, "candidate_state_assessment.json")
        path = mutant / "candidate_state_assessment.json"; value = load(path)
        extra = copy.deepcopy(value["records"][0]); extra["candidate_code"] = "AX"; extra["candidate_state_id"] = "invented-2^15-combination"
        value["records"].append(extra); path.write_bytes(json_bytes(value))
        verify_rehashed_mutant(mutant, "candidate_state_assessment.json", "candidate state IDs/order/count drift")
    record("new_candidate_combination_enumeration", "an invented fifth local combination cannot enter the four-candidate aggregate")

    inventory_cases = [
        ("duplicate_local_record", "local_state_geometry.json", "local state IDs/order/count drift"),
        ("reordered_local_records", "local_state_geometry.json", "local state IDs/order/count drift"),
        ("truncated_local_records", "local_state_geometry.json", "local state IDs/order/count drift"),
        ("duplicate_candidate_record", "candidate_state_assessment.json", "candidate state IDs/order/count drift"),
        ("reordered_candidate_records", "candidate_state_assessment.json", "candidate state IDs/order/count drift"),
        ("truncated_candidate_records", "candidate_state_assessment.json", "candidate state IDs/order/count drift"),
    ]
    for name, relative, error in inventory_cases:
        with tempfile.TemporaryDirectory(prefix=f"wave20-{name}-") as temporary:
            mutant = Path(temporary) / "dossier"; clone_dossier_for_mutation(dossier, mutant, relative)
            path = mutant / relative; value = load(path); rows = value["records"]
            if name.startswith("duplicate"):
                rows.insert(0, copy.deepcopy(rows[0]))
            elif name.startswith("reordered"):
                rows[:2] = reversed(rows[:2])
            else:
                rows.pop()
            path.write_bytes(json_bytes(value))
            verify_rehashed_mutant(mutant, relative, error)
        record(name, error)

    with tempfile.TemporaryDirectory(prefix="wave20-helper-merge-") as temporary:
        mutant = Path(temporary) / "dossier"; clone_dossier_for_mutation(dossier, mutant, "water_state_assessment.json")
        path = mutant / "water_state_assessment.json"; value = load(path)
        value["helper_chain_D"] = {"water_count": 180, "separate": False, "target_native_or_transfer": True}
        path.write_bytes(json_bytes(value))
        verify_rehashed_mutant(mutant, "water_state_assessment.json", "independently rederived water_state_assessment.json drift")
    record("helper_chain_water_merge", "chain-D helper waters cannot be merged into target-native water evidence")

    with tempfile.TemporaryDirectory(prefix="wave20-strict-json-") as temporary:
        path = Path(temporary) / "bad.json"; path.write_text('{"schema":"x","schema":"y"}\n', encoding="utf-8")
        expect_failure(lambda: load(path), "duplicate JSON key")
    record("duplicate_JSON_key", "strict JSON rejects duplicate keys")
    with tempfile.TemporaryDirectory(prefix="wave20-nonfinite-") as temporary:
        path = Path(temporary) / "bad.json"; path.write_text('{"value":NaN}\n', encoding="utf-8")
        expect_failure(lambda: load(path), "nonfinite JSON constant")
        path.write_text('{"value":1e999}\n', encoding="utf-8")
        expect_failure(lambda: load(path), "nonfinite JSON number")
    record("nonfinite_JSON_constant", "strict JSON rejects nonfinite constants and overflow numbers")

    with tempfile.TemporaryDirectory(prefix="wave20-stale-receipt-") as temporary:
        mutant = Path(temporary) / "dossier"; clone_dossier_for_mutation(dossier, mutant)
        path = mutant / "receipt.json"; value = load(path); value["date"] = "2026-12-20"; path.write_bytes(json_bytes(value))
        expect_failure(lambda: verify_dossier(mutant, repo_root, expected_receipt_sha256=sha(path), execute_mutations=False, check_public_integration=False), "stale receipt wave/date/identity/status drift")
    record("stale_receipt", "stale receipt identity fails at execution start before scientific acceptance")
    expect_failure(lambda: verify_dossier(dossier, repo_root, expected_receipt_sha256="0" * 64, execute_mutations=False, check_public_integration=False), "receipt SHA-256 mismatch")
    record("receipt_SHA_mismatch", "an incorrect external receipt pin fails before artifact or science acceptance")

    with tempfile.TemporaryDirectory(prefix="wave20-raw-drift-") as temporary:
        root = Path(temporary); target = raw_path(root, "7D5B"); target.parent.mkdir(parents=True)
        shutil.copy2(raw_path(repo_root, "7D5B"), target); target.write_bytes(target.read_bytes() + b"\n# drift\n")
        expect_failure(lambda: read_entry(root, "7D5B"), "7D5B: raw mmCIF hash drift")
    record("raw_mmCIF_hash_drift", "raw mmCIF byte drift fails before coordinate parsing")
    with tempfile.TemporaryDirectory(prefix="wave20-pose-drift-") as temporary:
        pose = Path(temporary) / "drift.sdf"; shutil.copy2(pose_path(repo_root, "7D5B"), pose); pose.write_bytes(pose.read_bytes() + b"\n# drift\n")
        expect_failure(lambda: native_ligand(entries["7D5B"], repo_root, reference_override=pose), "reference pose hash drift")
    record("raw_SDF_hash_drift", "native reference SDF byte drift fails exact source hashing")

    with tempfile.TemporaryDirectory(prefix="wave20-report-") as temporary:
        mutant = Path(temporary) / "dossier"; clone_dossier_for_mutation(dossier, mutant, "BACE2_EXPERIMENTAL_STATE_GEOMETRY.md")
        path = mutant / "BACE2_EXPERIMENTAL_STATE_GEOMETRY.md"; path.write_text(path.read_text(encoding="utf-8") + "\nDocking succeeded.\n", encoding="utf-8")
        verify_rehashed_mutant(mutant, "BACE2_EXPERIMENTAL_STATE_GEOMETRY.md", "independently rendered canonical report drift")
    record("report_contradiction", "a report-only success claim fails independently rendered canonical comparison")
    with tempfile.TemporaryDirectory(prefix="wave20-extra-output-") as temporary:
        mutant = Path(temporary) / "dossier"; clone_dossier_for_mutation(dossier, mutant); (mutant / "unexpected.json").write_text("{}\n", encoding="utf-8")
        expect_failure(lambda: verify_dossier(mutant, repo_root, expected_receipt_sha256=sha(dossier / "receipt.json"), execute_mutations=False, check_public_integration=False), "canonical output inventory")
    record("unexpected_output_file", "unexpected dossier content invalidates the exact artifact inventory")
    with tempfile.TemporaryDirectory(prefix="wave20-missing-output-") as temporary:
        mutant = Path(temporary) / "dossier"; clone_dossier_for_mutation(dossier, mutant, "local_state_geometry.json"); (mutant / "local_state_geometry.json").unlink()
        expect_failure(lambda: verify_dossier(mutant, repo_root, expected_receipt_sha256=sha(dossier / "receipt.json"), execute_mutations=False, check_public_integration=False), "canonical output inventory")
    record("missing_output_file", "a missing required artifact fails the exact inventory before science acceptance")
    expect_failure(lambda: cif_rows("loop_\n_demo.a\n_demo.b\n1\n", "demo"), "incomplete trailing mmCIF demo row")
    record("CIF_trailing_partial_row", "a trailing partial tokenized CIF row fails closed")

    correction_mutations = [
        ("pair_count_vs_unique_water_count_substitution", "water_state_assessment.json", "pair_unique", None,
         "independently rederived water_state_assessment.json drift"),
        ("old_planning_native_value_substitution", "candidate_state_assessment.json", "native", 218,
         "independently rederived candidate_state_assessment.json drift"),
        ("old_planning_water_pair_value_substitution", "candidate_state_assessment.json", "water_pair", 238,
         "independently rederived candidate_state_assessment.json drift"),
        ("old_planning_water_heavy_value_substitution", "candidate_state_assessment.json", "water_heavy", 20,
         "independently rederived candidate_state_assessment.json drift"),
        ("planning_correction_record_contradiction", "planning_control_correction.json", "correction", None,
         "independently rederived planning_control_correction.json drift"),
    ]
    for name, relative, operation, replacement, error in correction_mutations:
        with tempfile.TemporaryDirectory(prefix=f"wave20-{name}-") as temporary:
            mutant = Path(temporary) / "dossier"; clone_dossier_for_mutation(dossier, mutant, relative)
            path = mutant / relative; value = load(path)
            if operation == "pair_unique":
                audit = value["candidate_water_audits"]["7D5B__ILE134-A__THR245-A"]
                audit["positive_water_contact_pair_count_4_5A"] = audit["positive_water_unique_count_4_5A"]
            elif operation == "native":
                value["records"][0]["native_contact_pair_count_4_5A"] = replacement
            elif operation == "water_pair":
                value["records"][0]["positive_water_contact_pair_count_4_5A"] = replacement
            elif operation == "water_heavy":
                value["records"][0]["water_heavy_atom_contact_pair_count_2_2A"] = replacement
            else:
                value["corrected_raw_derived_values"] = copy.deepcopy(OLD_UNSUPPORTED_PLANNING_VALUES)
                value["raw_mmCIF_and_wave13_exact_candidate_artifacts_agree"] = False
            path.write_bytes(json_bytes(value))
            verify_rehashed_mutant(mutant, relative, error)
        record(name, error)

    release_pin = sha(dossier / "receipt.json")
    workflow = canonical_workflow(release_pin)
    comment_noop = workflow.replace("        run: python -B analysis/verify_bace2_experimental_state_geometry.py", "        run: true # python -B analysis/verify_bace2_experimental_state_geometry.py", 1)
    require(comment_noop != workflow, "CI no-op mutation did not execute")
    exercise_workflow_mutation(repo_root, dossier, comment_noop, check_public_integration=True)
    record("CI_comment_noop_substitution", "production release and public-integration gates reject a commented run:true verifier no-op")

    command_line = "        run: python -B -m unittest discover -s analysis -p 'test_bace2_experimental_state_geometry.py' -v\n"
    deleted = workflow.replace(command_line, "", 1)
    require(deleted != workflow, "CI command deletion mutation did not execute")
    exercise_workflow_mutation(repo_root, dossier, deleted)
    record("CI_command_deletion", "production release_pin_consistency rejects deletion of the focused-test command")

    unified_verify = "        run: python -B analysis/verify_wave_receipts.py --check-explorer --json"
    unified_test = "        run: python -B -m unittest discover -s analysis -p 'test_verify_wave_receipts.py' -v"
    reordered = workflow.replace(unified_verify, "__REORDER__").replace(unified_test, unified_verify).replace("__REORDER__", unified_test)
    require(reordered != workflow, "CI command reorder mutation did not execute")
    exercise_workflow_mutation(repo_root, dossier, reordered)
    record("CI_command_reordering", "production release_pin_consistency rejects reordered unified commands")

    with tempfile.TemporaryDirectory(prefix="wave20-public-pin-drift-") as temporary:
        root = Path(temporary)
        for relative in [f"{OUT_REL}/receipt.json", *(value[0] for value in PUBLIC_PIN_PATTERNS.values())]:
            target = root / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            source = dossier / "receipt.json" if relative == f"{OUT_REL}/receipt.json" else repo_root / relative
            shutil.copy2(source, target)
        synchronize_public_release(root, release_pin)
        test_path = root / PUBLIC_PIN_PATTERNS["unified_test"][0]
        test_path.write_text(test_path.read_text(encoding="utf-8").replace(release_pin, "0" * 64), encoding="utf-8")
        expect_failure(lambda: release_pin_consistency(root), "Wave20 public receipt pin mismatch")
    record("public_pin_cross_file_drift", "one stale public pin fails the cheap exact cross-file equality gate")

    with tempfile.TemporaryDirectory(prefix="wave20-pair-receipt-") as temporary:
        root = Path(temporary)
        target = root / HISTORICAL["pair_readiness"][0] / "receipt.json"
        target.parent.mkdir(parents=True)
        shutil.copy2(repo_root / HISTORICAL["pair_readiness"][0] / "receipt.json", target)
        target.write_bytes(target.read_bytes() + b"\n")
        expect_failure(lambda: validate_historical_run(root, "pair_readiness"), "pair_readiness: historical receipt hash drift")
    record("pair_readiness_receipt_edit", "pair-readiness receipt editing fails the independent base receipt pin")

    for name, operation in (("listed_history_file_addition", "add"), ("listed_history_file_deletion", "delete"), ("listed_history_content_edit", "content")):
        with tempfile.TemporaryDirectory(prefix=f"wave20-{name}-") as temporary:
            root = Path(temporary)
            target = root / HISTORICAL["wave13"][0]
            shutil.copytree(repo_root / HISTORICAL["wave13"][0], target)
            if operation == "add":
                (target / "unexpected.json").write_text("{}\n", encoding="utf-8")
            elif operation == "delete":
                (target / "policy.json").unlink()
            else:
                (target / "policy.json").write_bytes((target / "policy.json").read_bytes() + b"\n")
            expect_failure(lambda: validate_historical_run(root, "wave13"), "wave13: historical tree/count/content drift")
        record(name, f"Wave13 {operation} mutation fails the independent base-commit tree/count pin")

    stored_output_cases = (
        ("stored_local_geometry_tamper", "local_state_geometry.json", "independently rederived local_state_geometry.json drift"),
        ("stored_independent_verification_tamper", "verification/independent_verification.json", "independent verification output drift"),
        ("geometry_policy_status_drift", "geometry_policy.json", "geometry policy status-rule drift"),
        ("geometry_policy_predeclaration_drift", "geometry_policy.json", "geometry policy predeclaration drift"),
        ("trusted_policy_semantic_drift", "geometry_policy.json", "target geometry policy trusted-source drift"),
        ("source_provenance_tamper", "source_provenance.json", "independently rederived source_provenance.json drift"),
        ("native_control_comparison_tamper", "native_control_comparison.json", "independently rederived native_control_comparison.json drift"),
        ("model_uncertainty_policy_tamper", "model_uncertainty_policy.json", "independently rederived model_uncertainty_policy.json drift"),
    )
    for name, relative, error in stored_output_cases:
        with tempfile.TemporaryDirectory(prefix=f"wave21-{name}-") as temporary:
            mutant = Path(temporary) / "dossier"
            clone_dossier_for_mutation(dossier, mutant, relative)
            path = mutant / relative
            value = load(path)
            if name == "stored_local_geometry_tamper":
                value["records"][0]["local_status"] = "UNRESOLVED"
            elif name == "stored_independent_verification_tamper":
                value["local_states_recomputed"] = 29
            elif name == "geometry_policy_status_drift":
                value["status_rules"]["LOCAL_MEASURED_NOT_INDEPENDENTLY_VALIDATED"] = value["status_rules"].pop("MEASURED_NOT_INDEPENDENTLY_VALIDATED")
            elif name == "geometry_policy_predeclaration_drift":
                value["predeclared_before_outcome_computation"] = False
            elif name == "trusted_policy_semantic_drift":
                value["scope"]["target_entry"] = "7D2V"
                value["preservation_requirements"]["global_model_cap"] = 999
                value["preservation_requirements"]["actual_docking_runs"] = 80
                value["preservation_requirements"]["eligible_states"] = 1
                value["measurement_rules"]["coordinate_frame"] = "generated and aligned coordinates are allowed"
                value["status_rules"]["whole_receptor_geometry_validation_claimed"] = True
                value["status_rules"]["candidate"] = "candidate states are eligible"
            elif name == "source_provenance_tamper":
                value["network_access"] = True
            elif name == "native_control_comparison_tamper":
                value["target_7D5B"]["candidate_native_contact_pairs"]["AA"] += 1
            else:
                value["whole_receptor_geometry_validated"] = True
            path.write_bytes(json_bytes(value))
            verify_rehashed_mutant(mutant, relative, error)
        record(name, f"rehashed stored {relative} tampering is rejected by trusted validation or independent recomputation")

    exercise_root_readme_pin_drift(repo_root, dossier)
    record("root_readme_receipt_pin_drift", "production release consistency rejects a root-README-only receipt pin edit")

    with tempfile.TemporaryDirectory(prefix="wave21-no-action-boundaries-") as temporary:
        relative = "raw_outputs/no_actions.json"
        mutant = Path(temporary) / "dossier"
        clone_dossier_for_mutation(dossier, mutant, relative)
        path = mutant / relative
        value = load(path)
        value.update({
            "network_access": True, "downloads_invoked": True, "credentials_or_research_desk_used": True,
            "package_installation_invoked": True, "models_or_model_slots_invoked": True, "generated_model_count": 1,
            "new_wave20_models": 1, "coordinate_generation_invoked": True, "coordinate_alignment_invoked": True,
            "coordinate_transfer_invoked": True, "wave20_transfer_count": 1, "wave20_refinement_count": 1,
            "refinement_invoked": True, "receptor_conversion_invoked": True, "wave20_conversion_count": 1,
            "conformer_generation_invoked": True, "docking_engine_invoked": True, "actual_docking_run_count": 1,
            "donor_to_target_atom_transfer_count": 1, "native_7D5B_geometry_established": True,
            "donor_or_water_transferability_established": True, "candidate_promotion_count": 1,
            "next_modeling_scope": "authorized", "historical_artifacts_modified": True, "other_repositories_modified": True,
        })
        path.write_bytes(json_bytes(value))
        verify_rehashed_mutant(mutant, relative, "raw no-action counters drift")
    record("no_action_boundary_contradictions", "all no-action network/tool/model/coordinate/transfer/docking/claim/repository boundaries fail exact recomputation")

    for name, relative in (
        ("generator_source_drift", "analysis/run_bace2_experimental_state_geometry.py"),
        ("verifier_source_drift", "analysis/verify_bace2_experimental_state_geometry.py"),
        ("focused_test_source_drift", "analysis/test_bace2_experimental_state_geometry.py"),
    ):
        exercise_analysis_source_drift(repo_root, dossier, relative)
        record(name, f"receipt analysis_sources rejects {relative} before raw derivation")

    with tempfile.TemporaryDirectory(prefix="wave20-mutation-evidence-") as temporary:
        mutant = Path(temporary) / "dossier"; clone_dossier_for_mutation(dossier, mutant, "verification/mutation_results.json")
        path = mutant / "verification/mutation_results.json"; value = load(path); value["cases"][0]["detected"] = False; value["cases"][0]["evidence"] = ""
        path.write_bytes(json_bytes(value)); verify_rehashed_mutant(mutant, "verification/mutation_results.json", "mutation case evidence/detection schema drift")
    record("mutation_evidence_contradiction", "fabricated mutation evidence fails strict ordered mutation-document validation")

    require(tree_record(dossier) == source_tree_before, "mutation source dossier tree modified")
    require([row["case"] for row in cases] == list(MUTATION_CASES), f"mutation order/scope drift: {[row['case'] for row in cases]}")
    result = {"schema": SCHEMAS["verification/mutation_results.json"], "baseline_verification_ok": True,
              "case_count": len(cases), "passed_count": len(cases), "all_passed": True, "cases": cases,
              "required_mutation_coverage": list(MUTATION_CASES), "temporary_mutated_dossiers_retained": False,
              "raw_sources_modified": False, "historical_artifacts_modified": False}
    validate_mutation_document(result)
    return result


def verify_dossier(dossier: Path = DEFAULT_DOSSIER, repo_root: Path = REPO_ROOT, expected_receipt_sha256: str | None = None, *,
                   execute_mutations: bool = False, public_receipt_sha256: str | None = None, check_public_integration: bool = True) -> dict[str, Any]:
    dossier, repo_root = dossier.resolve(), repo_root.resolve()
    require(expected_receipt_sha256 is not None and valid_hash(expected_receipt_sha256), "expected receipt SHA-256 must be 64 lowercase hexadecimal characters")
    receipt_path = dossier / "receipt.json"
    receipt_sha = sha(receipt_path)
    require(receipt_sha == expected_receipt_sha256, "receipt SHA-256 mismatch")
    receipt = load(receipt_path)
    validate_receipt_identity(receipt)
    validate_receipt_accounting(receipt)
    actual = {path.relative_to(dossier).as_posix() for path in dossier.rglob("*") if path.is_file() and path != receipt_path}
    require(actual == GENERATED_FILES, "verifier-owned canonical output inventory drift")
    require(receipt["expected_file_inventory"] == sorted(actual) and set(receipt["outputs"]) == actual, "receipt canonical inventory drift")
    for relative in sorted(actual):
        path = dossier / relative
        require(path.is_file() and path.stat().st_size > 0 and receipt["outputs"][relative] == meta(path), f"missing/empty/hash-drift output: {relative}")
    require(set(receipt["analysis_sources"]) == SOURCE_SCRIPTS, "analysis source inventory drift")
    for relative, digest in receipt["analysis_sources"].items():
        require(valid_hash(digest) and sha(repo_root / relative) == digest, f"analysis source hash drift: {relative}")
    for relative in sorted(actual):
        if relative.endswith(".json"):
            value = load(dossier / relative)
            require(isinstance(value, dict) and value.get("schema") == SCHEMAS[relative], f"schema drift: {relative}")
    policy_path = dossier / "geometry_policy.json"
    policy = load(policy_path)
    validate_policy_against_module(policy)
    trusted_policy = policy_document(repo_root)
    require_no_drift(policy, trusted_policy, "geometry_policy.json", "target geometry policy trusted-source drift")
    require(policy_path.read_bytes() == json_bytes(trusted_policy), "target geometry policy trusted-source byte drift")
    validate_record_inventories(load(dossier / "local_state_geometry.json"), load(dossier / "candidate_state_assessment.json"))
    if check_public_integration:
        validate_public_integration(repo_root, public_receipt_sha256 or expected_receipt_sha256)
    with offline_network_guard():
        derived = derive_geometry(repo_root)
        require_no_drift(receipt["historical_preservation"], derived["historical_preservation"],
                         "receipt.historical_preservation", "receipt historical preservation drift")
        require_no_drift(load(dossier / "run_manifest.json"), expected_manifest_document(derived),
                         "run_manifest.json", "manifest complete identity/static document drift")
        for relative in ("source_provenance.json", "geometry_policy.json", "local_state_geometry.json", "candidate_state_assessment.json",
                         "native_control_comparison.json", "water_state_assessment.json", "planning_control_correction.json",
                         "blocker_register.json", "model_uncertainty_policy.json"):
            require_no_drift(load(dossier / relative), derived[relative], relative, f"independently rederived {relative} drift")
        require_no_drift(load(dossier / "verification" / "independent_verification.json"), verification_summary(derived),
                         "verification/independent_verification.json", "independent verification output drift")
        require((dossier / "BACE2_EXPERIMENTAL_STATE_GEOMETRY.md").read_text(encoding="utf-8") == report_text(derived), "independently rendered canonical report drift")
    expected_no_actions = {"schema": SCHEMAS["raw_outputs/no_actions.json"], **no_action_fields(),
                           "model_accounting": {"consumed_total": 10, "global_model_cap": 30, "remaining_global_cap": 20, "new_wave20_models": 0},
                           "acceptance": redocking_gates()}
    require_no_drift(load(dossier / "raw_outputs" / "no_actions.json"), expected_no_actions,
                     "raw_outputs/no_actions.json", "raw no-action counters drift")
    mutations = load(dossier / "verification" / "mutation_results.json")
    validate_mutation_document(mutations)
    if execute_mutations:
        require(run_mutation_tests(repo_root, dossier) == mutations, "fresh mutation harness output drift")
    local = derived["local_state_geometry.json"]
    return {"ok": True, "receipt_sha256": receipt_sha, "status": STATUS, "network_mode": "offline", "network_fetch_performed": False,
            "repo_root": str(repo_root), "dossier_root": str(dossier), "raw_mmCIF_entries_reparsed": 2, "native_reference_SDF_reparsed": 2,
            "local_states": 30, "local_status_distribution": local["local_status_distribution"], "candidate_states": 4, "eligible_states": 0,
            "polymer_C_N_bond_length_measurements": local["polymer_C_N_bond_length_measurement_count"],
            "polymer_covalent_or_1_3_excluded_pairs_2_2A": local["polymer_covalent_or_1_3_excluded_pair_count_2_2A"],
            "nonbonded_direct_heavy_overlap_pairs_2_2A": local["nonbonded_direct_heavy_overlap_pair_count_2_2A"],
            "historical_tree_pinned_runs": len(HISTORICAL), "historical_tree_pinned_files": HISTORICAL_PINNED_FILE_COUNT,
            "candidate_native_contact_pairs": EXPECTED_NATIVE_CONTACT_PAIRS,
            "candidate_receptor_positive_water_contact_pairs": EXPECTED_WATER_CONTACT_PAIRS,
            "candidate_receptor_water_heavy_atom_contact_pairs_2_2A": EXPECTED_WATER_HEAVY_CONTACT_PAIRS,
            "candidate_receptor_positive_water_unique_counts": EXPECTED_UNIQUE_WATER_CONTACTS,
            "candidate_receptor_water_heavy_atom_unique_counts_2_2A": EXPECTED_UNIQUE_WATER_HEAVY_CONTACTS,
            "target_positive_waters": 355, "target_full_waters": 342,
            "target_partial_waters": 13, "target_displaced_full_waters": 12, "helper_control_waters": 180,
            "BACE1_blank_altloc_residues": 0, "BACE1_positive_full_waters": 231, "BACE1_displaced_full_waters": 9,
            "all_four_wave13_full_candidate_records_exact": True, "planning_control_correction_documented": True,
            "canonical_files_verified": len(actual) + 1, "mutation_cases_documented": len(MUTATION_CASES),
            "mutation_cases_executed": len(MUTATION_CASES) if execute_mutations else 0, "wave13_blockers": 19,
            "wave18_UNKNOWN_gaps": 3, "wave12_planned_docking_runs": 80, "models_consumed_total": 10, "model_cap": 30,
            "models_remaining": 20, "docking_runs": 0, "candidate_promotions": 0, "next_modeling_scope": "not_authorized"}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dossier", type=Path, default=DEFAULT_DOSSIER, help="Dossier to verify; defaults to the canonical Wave20 dossier.")
    parser.add_argument("--repo-root", type=Path, default=REPO_ROOT, help="Repository containing pinned raw/historical sources and public release pins.")
    parser.add_argument("--offline", action="store_true", required=True, help="Required read-only offline mode; network access fails closed.")
    parser.add_argument("--receipt-sha256", required=True, help="Existing release receipt SHA-256; verification never rewrites this pin or public files.")
    parser.add_argument("--mutation-tests", action="store_true", help="Also rerun the ordered adversarial mutation harness.")
    parser.add_argument("--json", action="store_true", help="Emit one JSON result, including structured expected verification failures.")
    args = parser.parse_args()
    try:
        result = verify_dossier(args.dossier, args.repo_root, args.receipt_sha256, execute_mutations=args.mutation_tests)
    except Exception as exc:
        if not args.json:
            raise
        print(json.dumps(json_failure_payload(exc), sort_keys=True))
        raise SystemExit(1) from None
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
