#!/usr/bin/env python3
"""Independent standard-library verifier for the additive Wave 19 raw-state audit.

The generator is never imported. Every canonical scientific record is freshly
rederived from the 19 committed raw mmCIF files, including full entity/sequence
and author/label/insertion mappings, separate deposited altloc states and every
model-1 water oxygen. Offline mode forbids socket creation. The production CLI
requires the external release receipt SHA-256.
"""
from __future__ import annotations

import argparse
import contextlib
import copy
import hashlib
import json
import math
import re
import shlex
import shutil
import socket
import tempfile
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_DOSSIER = REPO_ROOT / "analysis" / "bace2-raw-state-audit-run-2026-12-19"
OUT_REL = "analysis/bace2-raw-state-audit-run-2026-12-19"
BASE_COMMIT = "f46f3f619708392a74a057fcdbed74db445ddec7"
BRANCH = "wave19-bace-raw-state-audit-2026-12-19"  # SECRETS-GUARD-IGNORE: public wave branch label
STATUS = "BACE2_RAW_STATE_AUDIT_COMPLETE_PREPARATION_BLOCKED"
WAVE12 = REPO_ROOT / "analysis" / "bace-verubecestat-redocking-run-2026-12-15"
WAVE13 = REPO_ROOT / "analysis" / "bace-receptor-state-policy-run-2026-12-16"
WAVE17 = REPO_ROOT / "analysis" / "bace2-donor-census-run-2026-12-18"
WAVE18 = REPO_ROOT / "analysis" / "bace-missing-segment-envelope-run-2026-12-18"
WAVE12_RECEIPT_SHA256 = "b27ccfde8c95f3d277d51b572943e37423a5041118a332d3c7d361be5728f237"
WAVE13_RECEIPT_SHA256 = "c6c8476d725a6a58759f976311bcb72aec8d847411cc7889e7eb656ad9cad2fe"
WAVE17_RECEIPT_SHA256 = "7b1bc4d384cdf96b5b98ba007cb1e68e02966e841e24dd5114432777943882dc"
WAVE18_RECEIPT_SHA256 = "1616791f83feb373285ea9afa74f284062f193766e9794dce5f49994f74f350e"
NATIVE_COORDINATE_SHA256 = "448c9e6ab823bd38d022e1440ad9656b7440a7fabc712bb4e00d3c314ef1a4e0"
ORIGINAL = ("7D5B", "6JSZ", "7D5U", "7F1G")
EXPANDED = ("4BFB", "3ZKM", "3ZKN", "7N4N")
WAVE17_PDBS = ("2EWY", "3ZKG", "3ZKI", "3ZKQ", "3ZKS", "3ZKX", "3ZL7", "3ZLQ", "4BEL", "6UJ0", "6UJ1")
PDBS = ORIGINAL + EXPANDED + WAVE17_PDBS
RAW_DIRS = {
    "original": "analysis/bace-pair-readiness-run-2026-12-15/raw/structures",
    "expanded": "analysis/bace-expanded-donor-raw-2026-12-16",
    "wave17": "analysis/bace2-donor-census-raw-2026-12-18/sources",
}
RAW_SHA256 = {
    "7D5B": "0e65b557e095a3b19adcee48d97f87897c329ea953090bcba555d30331098f6f",
    "6JSZ": "902758c08ba46b74202fe3ee7970dfb86ff0dd03204539254313ebbb1bd83983",
    "7D5U": "98a72ac5d8e055bae5754ed6afae1b78e04a97bce7f502206d444eb7f9f4a3a7",
    "7F1G": "36ddc6fd6dd7a2d9adb6246159d19dc2524ad45260af9422863dc87c0639c622",
    "4BFB": "435c6199c5e5a1c2fa402bc4a94d7cb14f317ef6686356793bcda543189bea54",
    "3ZKM": "378f41516db31b995d8b9d89563e66bac2fa31978fea93215b5b0a10ee97cccf",
    "3ZKN": "10d1825da22428d61e4c42f7e167afdc62c80a7fd7722ff68d638636db57e24c",
    "7N4N": "3e2a93e4bb5c621a720aa403630547a46b5c2d27b96b2cd2bf55d42e18ea1be0",
    "2EWY": "3974990f732acdcdb9f3af36eb604f249f00201d7604edda5f5fde5eef11417a",
    "3ZKG": "1638ff0acf50f536014aa7235a4994f2967ff045bde1693b85847bf093a66c43",
    "3ZKI": "0713fde42d23b2b9610aecfd34e838ed25e31336b77147f41f30bf72534500dd",
    "3ZKQ": "173592bd96890144653dc043b6073c3af23cd5c1348777a3fd470855767889c0",
    "3ZKS": "c7ed1216ede8eba4de5a7324e42772ebda6e29c42117248724bcba2084c15846",
    "3ZKX": "adf9bb85f69275e6b5ca679af6638209274df55702d98802c906efe8dd0699bc",
    "3ZL7": "a4554060f997ecdfb41f696690e7cd8c76f45db96f4520b821b1098dba7b2121",
    "3ZLQ": "0081da62db66f8142b75c965b5d845ffe73f86c0617e8b2c1f25d408fdb263a9",
    "4BEL": "a2f41f8021363abd43d104af171e723af60bb3d3230f980593bfaf2e64af1837",
    "6UJ0": "a4fa898ff198a0db62961371aef2e6bc2f439fde92968f801eeb91466d158ff7",
    "6UJ1": "f48707c8bf1458f0d56d7b7a97b6490f1a45e3cea0dc35ee436d3fb1813b9672",
}
RECEPTOR_CHAINS = {
    "7D5B": ("A",), "6JSZ": ("A",), "7D5U": ("A",), "7F1G": ("A",),
    "4BFB": ("A", "B"), "3ZKM": ("A", "B"), "3ZKN": ("A", "B"), "7N4N": ("A",),
    "2EWY": ("A", "B", "C", "D"), "3ZKG": ("A", "B"), "3ZKI": ("A", "B"),
    "3ZKQ": ("A",), "3ZKS": ("A",), "3ZKX": ("A",), "3ZL7": ("A",),
    "3ZLQ": ("A", "B"), "4BEL": ("A", "B"), "6UJ0": ("A", "B"), "6UJ1": ("A", "B"),
}
# The 32nd scope is deliberately a helper control, not a fabricated 32nd BACE2
# receptor: 31 deposited BACE2 receptor chains plus target 7D5B chain D.
SCOPE_CHAINS = tuple((pdb, chain) for pdb in PDBS for chain in RECEPTOR_CHAINS[pdb])
WATER_SCOPE_CHAINS = SCOPE_CHAINS + (("7D5B", "D"),)
SIDECHAINS = ((28, "ARG"), (63, "TYR"), (86, "LYS"), (89, "GLN"), (122, "GLU"), (126, "LEU"), (130, "LYS"), (340, "THR"))
ALTLOCS = ((134, "ILE"), (245, "THR"), (33, "GLU"), (36, "ILE"), (44, "GLN"), (101, "VAL"), (110, "SER"), (141, "THR"), (148, "SER"), (158, "THR"), (168, "MET"), (265, "SER"), (307, "ARG"), (320, "GLN"), (373, "GLU"))
PARTIAL_WATER_IDS = ["501", "636", "684", "702", "756", "779", "798", "800", "801", "807", "821", "850", "854"]
DISPLACED_WATER_IDS = ["502", "534", "560", "571", "579", "580", "587", "648", "658", "727", "793", "797"]
EXPECTED_WATER_IDENTITY_SHA256 = "a70644ccc3b595aa75f4e3590254bc9abf0b2fd76273c53a5351ecbc0fb73284"
WATER_IDENTITY_FIELDS = (
    "atom_site_id", "model", "group", "auth_chain", "label_chain", "auth_seq", "label_seq",
    "entity_id", "auth_resname", "label_resname", "insertion_code", "atom", "altloc", "element",
)
EXPECTED_WATER_CHAIN_COUNTS = {"2EWY:A": 34, "2EWY:B": 32, "2EWY:C": 34, "2EWY:D": 34, "3ZKG:A": 199, "3ZKG:B": 103, "3ZKI:A": 173, "3ZKI:B": 75, "3ZKM:A": 177, "3ZKM:B": 174, "3ZKM:C": 153, "3ZKM:D": 141, "3ZKM:H": 157, "3ZKM:L": 151, "3ZKN:A": 159, "3ZKN:B": 161, "3ZKN:C": 138, "3ZKN:D": 126, "3ZKN:H": 135, "3ZKN:L": 123, "3ZKQ:A": 296, "3ZKQ:D": 123, "3ZKS:A": 108, "3ZKS:D": 42, "3ZKX:A": 202, "3ZKX:B": 53, "3ZKX:C": 56, "3ZL7:A": 18, "3ZL7:C": 4, "3ZLQ:A": 74, "3ZLQ:B": 51, "3ZLQ:C": 16, "3ZLQ:D": 18, "4BEL:A": 210, "4BEL:B": 212, "4BEL:D": 96, "4BEL:E": 100, "4BFB:A": 125, "4BFB:B": 140, "4BFB:D": 49, "4BFB:E": 41, "6JSZ:A": 188, "6JSZ:D": 111, "6UJ0:A": 99, "6UJ0:B": 71, "6UJ0:C": 1, "6UJ0:D": 1, "7D5B:A": 355, "7D5B:D": 180, "7D5U:A": 85, "7D5U:D": 47, "7F1G:A": 197, "7F1G:D": 108, "7N4N:A": 294, "7N4N:D": 176}
BACKBONE = {"N", "CA", "C", "O", "OXT"}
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
AA1 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}
SEEDS = [20261215, 20261216, 20261217, 20261218]
HEX64 = re.compile(r"^[0-9a-f]{64}$")
GENERATED_FILES = {
    "BACE2_RAW_STATE_AUDIT.md", "source_provenance.json", "blocker_register.json",
    "sidechain_state_census.json", "altloc_state_census.json", "water_state_inventory.json",
    "target_state_coherence.json", "gap_noninterference.json", "clearance_assessment.json",
    "run_manifest.json", "raw_outputs/no_actions.json", "provenance/commands.json",
    "provenance/environment.json", "provenance/scientific-driver-execution.log",
    "verification/independent_verification.json", "verification/mutation_results.json",
}
SOURCE_SCRIPTS = {"analysis/run_bace2_raw_state_audit.py", "analysis/verify_bace2_raw_state_audit.py", "analysis/test_bace2_raw_state_audit.py"}
SCHEMAS = {
    "source_provenance.json": "reversible-iris-color-change/bace-wave19-source-provenance/1",
    "blocker_register.json": "reversible-iris-color-change/bace-wave19-blocker-register/1",
    "sidechain_state_census.json": "reversible-iris-color-change/bace-wave19-sidechain-state-census/1",
    "altloc_state_census.json": "reversible-iris-color-change/bace-wave19-altloc-state-census/1",
    "water_state_inventory.json": "reversible-iris-color-change/bace-wave19-water-state-inventory/1",
    "target_state_coherence.json": "reversible-iris-color-change/bace-wave19-target-state-coherence/1",
    "gap_noninterference.json": "reversible-iris-color-change/bace-wave19-gap-noninterference/1",
    "clearance_assessment.json": "reversible-iris-color-change/bace-wave19-clearance-assessment/1",
    "run_manifest.json": "reversible-iris-color-change/bace-wave19-run-manifest/1",
    "raw_outputs/no_actions.json": "reversible-iris-color-change/bace-wave19-no-actions/1",
    "provenance/commands.json": "reversible-iris-color-change/bace-wave19-commands/1",
    "provenance/environment.json": "reversible-iris-color-change/bace-wave19-environment/1",
    "provenance/scientific-driver-execution.log": "reversible-iris-color-change/bace-wave19-scientific-log/1",
    "verification/independent_verification.json": "reversible-iris-color-change/bace-wave19-independent-verification/1",
    "verification/mutation_results.json": "reversible-iris-color-change/bace-wave19-mutation-results/1",
    "receipt.json": "reversible-iris-color-change/bace-wave19-receipt/1",
}
OUTPUT_SHA256: dict[str, str] = {
    "BACE2_RAW_STATE_AUDIT.md": "3b353bd44721ce961f046582aff8f1d971b7d287630222a5bf53d610c0ecc882",
    "altloc_state_census.json": "ec3a340630f7c87da509541c3a9bae42bb0a4b41d6cd618d0cee98485a886c90",
    "blocker_register.json": "f3fb3323e790c2517e624733457b0bcceabc5fdb061f6b388cdd8cd19e7041f2",
    "clearance_assessment.json": "b19b977a207b91f87160052ccd3c8ddbab4145df49085dfbcdb23b15037f8cab",
    "gap_noninterference.json": "c9de0f814dfcb013a2caf4e946599ab2a520f35d2deb6fcb08a392ec47cb8ac3",
    "provenance/commands.json": "16b6b6cafb4979fae22a883cda19f98779bc7e3aad59a87316478b86f8e7376a",
    "provenance/environment.json": "6a5f1f0fdc47bb7662395fb48cc9a21df07b507a85740c9f43ec6ccc01df5373",
    "provenance/scientific-driver-execution.log": "7d688d63e5893238c69971cd81876f0225a4e7dec7dab13233fa70cfab35b104",
    "raw_outputs/no_actions.json": "69e0eeabfe9412ccb07a325d35b5de121493672f73a154a6a531e69423a85fe3",
    "run_manifest.json": "ed2913dfe6b31e0d450e75e461b1673478365f7746822079875e5d683f21ccef",
    "sidechain_state_census.json": "fb44a8189e900070d40564fded6e341439c0ab902eb654917d289558ee9afc60",
    "source_provenance.json": "3e86330c727f97d2d6cc14127ffaa308a22ae0b1e685c604f6403932e6213b02",
    "target_state_coherence.json": "b8ecaa142e7ae5a3015327b8e167729c6ee66767e122864ae2b8653a9f46994b",
    "verification/independent_verification.json": "b58f0516b5fe765c6f54dc145a02eb96a6fa0671450b873fc42fa12a3ff813fb",
    "verification/mutation_results.json": "c3aa12662481992ca4a3b1d29a8b7c5e2dbfe0f5e1ec19ce070a78c88bdb1956",
    "water_state_inventory.json": "773bd5b6835beb797d8ac183bd9d22ed8c3a63d01886dad3b53adff127faba79",
}
MUTATION_CASES = (
    "missing_sidechain_atom", "zero_occupancy_sidechain_atom", "duplicate_atom_identity",
    "altloc_label_substitution", "altloc_coordinate_averaging", "altloc_A_promotion",
    "altloc_occupancy_rewrite", "water_occupancy_substitution", "partial_water_identity_substitution",
    "target_water_omission", "duplicate_water_identity", "duplicate_emitted_water_id", "helper_water_omission",
    "water_identity_atom_site_id", "water_identity_model", "water_identity_group",
    "water_identity_label_chain", "water_identity_label_seq", "water_identity_entity_id",
    "water_identity_auth_resname", "water_identity_label_resname", "water_identity_insertion_code",
    "water_identity_element", "target_control_state_substitution", "sequence_map_substitution", "donor_coordinate_substitution",
    "sidechain_row_omission", "altloc_row_omission", "water_row_omission", "report_contradiction",
    "no_action_counter_contradiction", "gap_noninterference_contradiction", "donor_clearance_contradiction",
    "raw_source_omission", "raw_source_drift", "stale_receipt", "receipt_model_cap_contradiction",
    "duplicate_JSON_key", "nonfinite_JSON_constant", "truncated_output", "unexpected_output_file",
    "raw_text_separator_and_multiline", "raw_text_trailing_partial", "raw_byte_water_deletion",
    "receipt_wave_identity_contradiction", "receipt_base_commit_contradiction", "receipt_branch_contradiction",
    "receipt_raw_tree_contradiction", "receipt_historical_preservation_contradiction", "receipt_native_coordinate_contradiction",
    "manifest_wave_identity_contradiction", "manifest_date_identity_contradiction", "manifest_base_commit_contradiction",
    "manifest_branch_contradiction", "manifest_raw_tree_contradiction", "manifest_historical_preservation_contradiction",
    "manifest_noninterference_contradiction", "mutation_evidence_contradiction",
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
    return json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=no_duplicate_keys, parse_constant=no_nonfinite_constant, parse_float=finite_json_float)


def json_bytes(value: Any) -> bytes:
    return (json.dumps(value, indent=2, allow_nan=False) + "\n").encode()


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
    """Tokenize CIF whitespace, comments, quotes and semicolon text fields.

    Whitespace and comments are separators, never loop terminators. Quoted
    values may wrap lines; semicolon-delimited values are one token even when
    they contain loop-like text or category-like lines.
    """
    tokens: list[tuple[str, int, str]] = []
    index = 0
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
            start_line = line
            start = index + 1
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
            value_parts: list[str] = []
            closed = False
            while index < size:
                current = text[index]
                if current == quote and (index + 1 == size or text[index + 1] in " \t\r\n#"):
                    index += 1
                    closed = True
                    break
                value_parts.append(current)
                if current == "\n":
                    line += 1
                index += 1
            require(closed, f"unterminated quoted CIF value at line {start_line}")
            tokens.append(("".join(value_parts), start_line, "quoted"))
            continue
        start = index
        while index < size and text[index] not in " \t\r\n#":
            index += 1
        tokens.append((text[start:index], start_line, "unquoted"))
    return tokens


def cif_rows(text: str, category: str) -> list[dict[str, str]]:
    """Parse every same-category loop using CIF tokens and exact row widths."""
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
            value, value_line, kind = tokens[cursor]
            if kind == "unquoted" and (value == "loop_" or value.startswith("_") or value.startswith("data_") or value.startswith("save_") or value == "stop_"):
                break
            values.append(value)
            cursor += 1
        require(len(values) % len(columns) == 0, f"incomplete trailing mmCIF {category} row")
        for offset in range(0, len(values), len(columns)):
            found.append(dict(zip(columns, values[offset:offset + len(columns)])))
    return found


def atom_record(row: dict[str, str]) -> dict[str, Any]:
    atom = {
        "atom_site_id": clean(row.get("id")), "model": clean(row.get("pdbx_PDB_model_num")) or "1",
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
    numeric = [atom["occupancy"], atom["B_factor"], *atom["xyz_angstrom"]]
    require(all(math.isfinite(value) for value in numeric), f"nonfinite raw atom value: {atom['atom_site_id']}")
    return atom


def atom_key(atom: dict[str, Any]) -> dict[str, Any]:
    return {key: atom[key] for key in ("model", "group", "auth_chain", "label_chain", "entity_id", "auth_resname", "auth_seq", "label_seq", "insertion_code", "atom", "altloc")}


def validate_atoms(atoms: list[dict[str, Any]], pdb: str) -> None:
    ids = [atom["atom_site_id"] for atom in atoms]
    require(all(ids) and len(ids) == len(set(ids)), f"{pdb}: missing/duplicate atom_site id")
    keys = [json.dumps(atom_key(atom), sort_keys=True, separators=(",", ":")) for atom in atoms]
    require(len(keys) == len(set(keys)), f"{pdb}: duplicate full atom identity")


def raw_path(repo_root: Path, pdb: str) -> Path:
    group = "original" if pdb in ORIGINAL else "expanded" if pdb in EXPANDED else "wave17"
    return repo_root / RAW_DIRS[group] / f"{pdb}.cif"


def nw(target: list[str], donor: list[str]) -> dict[int, int | None]:
    """Deterministic global sequence mapping only; never a coordinate alignment."""
    n, m = len(target), len(donor)
    score = [[0] * (m + 1) for _ in range(n + 1)]
    move = [[""] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        score[i][0], move[i][0] = -2 * i, "U"
    for j in range(1, m + 1):
        score[0][j], move[0][j] = -2 * j, "L"
    priority = {"D": 0, "U": 1, "L": 2}
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            options = [(score[i - 1][j - 1] + (2 if target[i - 1] == donor[j - 1] else -1), "D"), (score[i - 1][j] - 2, "U"), (score[i][j - 1] - 2, "L")]
            score[i][j], move[i][j] = max(options, key=lambda item: (item[0], -priority[item[1]]))
    result: dict[int, int | None] = {}
    i, j = n, m
    while i or j:
        action = move[i][j]
        if action == "D":
            result[i], i, j = j, i - 1, j - 1
        elif action == "U":
            result[i], i = None, i - 1
        else:
            j -= 1
    return result


def read_entry(repo_root: Path, pdb: str, expected_raw_sha256: str | None = None) -> dict[str, Any]:
    path = raw_path(repo_root, pdb)
    require(sha(path) == (expected_raw_sha256 or RAW_SHA256[pdb]), f"{pdb}: raw mmCIF hash drift")
    text = path.read_text(encoding="utf-8")
    sequences: dict[str, list[str]] = {}
    for row in cif_rows(text, "entity_poly_seq"):
        entity = clean(row.get("entity_id"))
        sequences.setdefault(entity, []).append((int(row["num"]), clean(row.get("mon_id"))))
    sequences = {entity: [name for _, name in sorted(rows)] for entity, rows in sequences.items()}
    require(sequences.get("1"), f"{pdb}: missing BACE2 entity-1 sequence")
    schemes: dict[str, list[dict[str, Any]]] = {}
    for row in cif_rows(text, "pdbx_poly_seq_scheme"):
        chain = clean(row.get("pdb_strand_id"))
        schemes.setdefault(chain, []).append({
            "entity_id": clean(row.get("entity_id")), "label_chain": clean(row.get("asym_id")),
            "auth_chain": chain, "label_seq": int(row["seq_id"]), "mon_id": clean(row.get("mon_id")),
            "pdb_seq_num": clean(row.get("pdb_seq_num")) or None, "auth_seq": clean(row.get("auth_seq_num")) or None,
            "insertion_code": clean(row.get("pdb_ins_code")), "auth_mon_id": clean(row.get("auth_mon_id")),
        })
    for rows in schemes.values():
        rows.sort(key=lambda row: row["label_seq"])
        require(len({row["label_seq"] for row in rows}) == len(rows), f"{pdb}: duplicate label sequence mapping")
    atoms = [atom_record(row) for row in cif_rows(text, "atom_site")]
    atoms = [atom for atom in atoms if atom["model"] == "1"]
    require(atoms, f"{pdb}: empty model-1 atom_site")
    validate_atoms(atoms, pdb)
    receptor = {(atom["auth_chain"], atom["label_chain"]) for atom in atoms if atom["group"] == "ATOM" and atom["entity_id"] == "1"}
    expected = {(chain, chain) for chain in RECEPTOR_CHAINS[pdb]}
    require(receptor == expected, f"{pdb}: deposited BACE2 receptor chain scope drift")
    return {"pdb_id": pdb, "path": path, "sequences": sequences, "schemes": schemes, "atoms": atoms}


def load_entries(repo_root: Path = REPO_ROOT) -> dict[str, dict[str, Any]]:
    return {pdb: read_entry(repo_root, pdb) for pdb in PDBS}


def full_source_provenance(entries: dict[str, dict[str, Any]], repo_root: Path) -> dict[str, Any]:
    structures = {}
    for pdb, entry in entries.items():
        entity_maps = {}
        for entity, sequence in sorted(entry["sequences"].items()):
            three = "".join(sequence).encode()
            one = "".join(AA1.get(name, "X") for name in sequence).encode()
            entity_maps[entity] = {
                "entity_id": entity, "length": len(sequence), "three_letter_sequence": sequence,
                "one_letter_sequence": one.decode(), "three_letter_sha256": sha_bytes(three), "one_letter_sha256": sha_bytes(one),
                "target_to_entity_label_map": {str(key): value for key, value in nw(entries["7D5B"]["sequences"]["1"], sequence).items()} if entity == "1" else None,
            }
        chain_maps = {}
        for chain, rows in sorted(entry["schemes"].items()):
            chain_maps[chain] = rows
        structures[pdb] = {
            "pdb_id": pdb, "raw_mmcif": entry["path"].relative_to(repo_root).as_posix(), **meta(entry["path"]),
            "source_group": "original" if pdb in ORIGINAL else "expanded" if pdb in EXPANDED else "wave17",
            "receptor_entity_id": "1", "uniprot": "Q9Y5Z0", "receptor_auth_chains": list(RECEPTOR_CHAINS[pdb]),
            "coordinate_model_reviewed": 1, "entity_mappings": entity_maps, "full_author_label_insertion_chain_mappings": chain_maps,
            "coordinates_modeled_or_transferred": False,
        }
    return {
        "schema": SCHEMAS["source_provenance.json"], "wave": 19, "date": "2026-12-19", "status": STATUS,
        "experimental_entry_count": 19, "bace2_receptor_chain_count": 31, "declared_scope_chain_count": 32, "residue_census_chain_count": 31,
        "scope_interpretation": "31 deposited BACE2 receptor chains supply all residue matrices; 7D5B chain-D is exclusively a separate water/helper control",
        "scope_chains": [{"pdb_id": pdb, "auth_chain": chain, "role": "target_receptor" if (pdb, chain) == ("7D5B", "A") else "target_helper_separate" if (pdb, chain) == ("7D5B", "D") else "donor_receptor"} for pdb, chain in WATER_SCOPE_CHAINS],
        "residue_census_chains": [{"pdb_id": pdb, "auth_chain": chain} for pdb, chain in SCOPE_CHAINS],
        "structures": structures, "raw_trees": {name: tree_record(repo_root / relative) for name, relative in RAW_DIRS.items()},
        "raw_structure_modifications": False, "historical_artifacts_modified": False, "other_repositories_modified": False,
        "sequence_alignment_for_residue_mapping_only": True, "coordinate_alignment_invoked": False,
        "donor_coordinate_transfer_invoked": False, "network_access": False, "credentials_or_research_desk_used": False,
    }


def scheme_for_residue(entry: dict[str, Any], chain: str, label_seq: int | None) -> dict[str, Any] | None:
    if label_seq is None:
        return None
    return next((row for row in entry["schemes"].get(chain, []) if row["label_seq"] == label_seq), None)


def residue_atoms(entry: dict[str, Any], chain: str, auth_seq: str | None, insertion: str, label_seq: int | None = None) -> list[dict[str, Any]]:
    if auth_seq is not None:
        return [atom for atom in entry["atoms"] if atom["group"] == "ATOM" and atom["auth_chain"] == chain and atom["auth_seq"] == auth_seq and atom["insertion_code"] == insertion]
    # A missing author number is not an author observation. Label coordinates,
    # if any, are selected only by the explicit label sequence mapping.
    if label_seq is None:
        return []
    return [atom for atom in entry["atoms"] if atom["group"] == "ATOM" and atom["auth_chain"] == chain and atom["label_seq"] == str(label_seq) and atom["insertion_code"] == insertion]


def selected_state(atoms: list[dict[str, Any]], state: str) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    specific = [atom for atom in atoms if atom["altloc"] == state]
    if not state:
        return specific, []
    names = {atom["atom"] for atom in specific}
    inherited = [atom for atom in atoms if not atom["altloc"] and atom["atom"] not in names]
    return specific + inherited, inherited


def state_census(atoms: list[dict[str, Any]], resname: str, whole_residue_unobserved: bool = False) -> dict[str, Any]:
    states: dict[str, Any] = {}
    required = HEAVY.get(resname, set())
    if whole_residue_unobserved:
        side_required = required - BACKBONE
        return {"whole_residue_unobserved": {
            "state": "whole_residue_unobserved", "selection": "whole_residue_unobserved", "atoms": [], "inherited_blank_atom_keys": [],
            "required_standard_heavy_atom_count": len(required), "deposited_standard_heavy_record_count": 0,
            "positive_occupancy_standard_heavy_record_count": 0, "zero_occupancy_standard_heavy_record_count": 0,
            "observed_standard_heavy_atom_names": [], "missing_standard_heavy_atom_names": sorted(required),
            "required_sidechain_heavy_atom_names": sorted(side_required), "observed_sidechain_heavy_atom_names": [],
            "missing_sidechain_heavy_atom_names": sorted(side_required),
            "complete_positive_occupancy_standard_heavy_state": False, "complete_positive_occupancy_sidechain_state": False,
            "occupancies_exact_all_records": [], "B_factors_exact_all_records": [],
            "coordinate_averaged": False, "occupancy_rewritten": False, "A_promoted": False,
        }}
    for state in sorted({atom["altloc"] for atom in atoms}):
        selected, inherited = selected_state(atoms, state)
        heavy = [atom for atom in selected if atom["element"] not in {"H", "D"} and atom["atom"] in required]
        positive = [atom for atom in heavy if atom["occupancy"] > 0]
        names = {atom["atom"] for atom in positive}
        counts = {name: sum(atom["atom"] == name for atom in positive) for name in names}
        side_required = required - BACKBONE
        side_positive = {atom["atom"] for atom in positive if atom["atom"] not in BACKBONE}
        complete = bool(required) and names == required and len(positive) == len(required) and all(value == 1 for value in counts.values())
        states[state or "blank"] = {
            "state": state or "blank", "selection": "deposited_blank_state" if not state else "separate_deposited_altloc_with_individually_inherited_unshared_blank_atoms",
            "atoms": heavy, "inherited_blank_atom_keys": [atom_key(atom) for atom in inherited],
            "required_standard_heavy_atom_count": len(required), "deposited_standard_heavy_record_count": len(heavy),
            "positive_occupancy_standard_heavy_record_count": len(positive), "zero_occupancy_standard_heavy_record_count": len(heavy) - len(positive),
            "observed_standard_heavy_atom_names": sorted(names), "missing_standard_heavy_atom_names": sorted(required - names),
            "required_sidechain_heavy_atom_names": sorted(side_required), "observed_sidechain_heavy_atom_names": sorted(side_positive),
            "missing_sidechain_heavy_atom_names": sorted(side_required - side_positive),
            "complete_positive_occupancy_standard_heavy_state": complete,
            "complete_positive_occupancy_sidechain_state": bool(side_required) and side_positive == side_required and all(sum(atom["atom"] == name and atom["occupancy"] > 0 for atom in heavy) == 1 for name in side_required),
            "occupancies_exact_all_records": [atom["occupancy"] for atom in heavy], "B_factors_exact_all_records": [atom["B_factor"] for atom in heavy],
            "coordinate_averaged": False, "occupancy_rewritten": False, "A_promoted": False,
        }
    return states


def census_rows(entries: dict[str, dict[str, Any]], specs: tuple[tuple[int, str], ...], kind: str) -> list[dict[str, Any]]:
    target_entry = entries["7D5B"]
    target_scheme = {row["auth_seq"]: row["label_seq"] for row in target_entry["schemes"]["A"]}
    rows: list[dict[str, Any]] = []
    for pdb, chain in SCOPE_CHAINS:
        entry = entries[pdb]
        role = "target_receptor" if (pdb, chain) == ("7D5B", "A") else "donor_receptor"
        target_map = nw(target_entry["sequences"]["1"], entry["sequences"]["1"])
        for auth_number, expected_resname in specs:
            target_label = target_scheme[str(auth_number)]
            donor_label = None if target_map is None else target_map[target_label]
            scheme = scheme_for_residue(entry, chain, donor_label)
            auth_seq = None if scheme is None else scheme["auth_seq"]
            pdb_seq_num = None if scheme is None else scheme["pdb_seq_num"]
            insertion = "" if scheme is None else scheme["insertion_code"]
            deposited_resname = "" if scheme is None else scheme["mon_id"]
            atoms = [] if scheme is None else residue_atoms(entry, chain, auth_seq, insertion, donor_label)
            whole_unobserved = bool(scheme is not None and deposited_resname in HEAVY and not atoms)
            states = state_census(atoms, deposited_resname or expected_resname, whole_residue_unobserved=whole_unobserved)
            mapping_status = "UNMAPPED_TARGET_POSITION" if scheme is None else "SEQUENCE_MAP_WHOLE_RESIDUE_UNOBSERVED" if whole_unobserved else "SEQUENCE_MAP_LABEL_OBSERVED_AUTHOR_NULLABLE" if auth_seq is None else "FULL_SEQUENCE_ENTITY_AUTHOR_LABEL_INSERTION_MAP"
            clearance = "TARGET_RAW_STATE_CONFIRMED_PREPARATION_BLOCKED" if role == "target_receptor" else "DONOR_COVERAGE_ONLY_NO_CLEARANCE"
            rows.append({
                "row_id": f"{pdb}:{chain}:{expected_resname}{auth_number}", "pdb_id": pdb, "auth_chain": chain,
                "label_chain": chain, "entity_id": "1", "chain_role": role, "census": kind,
                "target_auth_seq": auth_number, "target_resname": expected_resname, "target_label_seq": target_label,
                "donor_label_seq": donor_label, "donor_auth_seq": auth_seq, "donor_pdb_seq_num": pdb_seq_num, "donor_insertion_code": insertion,
                "donor_resname": deposited_resname or None, "mapping_status": mapping_status,
                "deposited_states": states, "deposited_state_count": 0 if whole_unobserved else len(states), "clearance": clearance,
                "union_of_altlocs": False, "coordinate_averaging": False, "occupancy_rewrite": False,
                "alphabetical_A_promotion": False, "donor_to_target_coordinate_transfer": False,
            })
    return rows


def water_key(atom: dict[str, Any]) -> str:
    return f"{atom['auth_chain']}:HOH:{atom['auth_seq']}:{atom['atom']}:{atom['altloc'] or 'blank'}"


def water_identity_record(pdb: str, atom: dict[str, Any]) -> dict[str, str]:
    """Return the complete raw identity of one model-1 water oxygen."""
    return {"pdb_id": pdb, **{field: atom[field] for field in WATER_IDENTITY_FIELDS}}


def water_identity_digest(waters: list[dict[str, Any]]) -> str:
    """Hash a canonical JSON array of complete, canonically ordered identities."""
    encoded = sorted(
        json.dumps(water_identity_record(row["pdb_id"], row["atom"]), sort_keys=True, separators=(",", ":"), ensure_ascii=False)
        for row in waters
    )
    require(len(encoded) == len(set(encoded)), "duplicate full water oxygen identity")
    return sha_bytes(("[" + ",".join(encoded) + "]").encode("utf-8"))


def distance(left: list[float], right: list[float]) -> float:
    return math.sqrt(sum((a - b) ** 2 for a, b in zip(left, right)))


def coordinate_digest(atoms: list[dict[str, Any]]) -> str:
    canonical = [{"atom": atom["atom"], "element": atom["element"], "xyz": atom["xyz_angstrom"]} for atom in atoms]
    return sha_bytes(json.dumps(sorted(canonical, key=lambda row: row["atom"]), separators=(",", ":")).encode())


def native_ligand(atoms: list[dict[str, Any]]) -> list[dict[str, Any]]:
    ligand = [atom for atom in atoms if atom["group"] == "HETATM" and atom["auth_chain"] == "A" and atom["auth_resname"] == "66F" and atom["auth_seq"] == "401" and atom["entity_id"] == "3"]
    require(len(ligand) == 28 and all(not atom["altloc"] and atom["occupancy"] == 1.0 for atom in ligand), "7D5B native 66F identity/occupancy drift")
    require(coordinate_digest(ligand) == NATIVE_COORDINATE_SHA256, "7D5B native 66F coordinate drift")
    return ligand


def water_inventory(entries: dict[str, dict[str, Any]]) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    ligand = native_ligand(entries["7D5B"]["atoms"])
    waters: list[dict[str, Any]] = []
    for pdb in PDBS:
        for atom in entries[pdb]["atoms"]:
            if atom["group"] != "HETATM" or atom["auth_resname"] != "HOH" or atom["atom"] != "O":
                continue
            require(atom["element"] == "O", f"{pdb}: non-oxygen water oxygen record")
            role = "target_receptor" if (pdb, atom["auth_chain"]) == ("7D5B", "A") else "target_helper_separate" if (pdb, atom["auth_chain"]) == ("7D5B", "D") else "donor_receptor" if atom["auth_chain"] in RECEPTOR_CHAINS[pdb] else "other_helper_separate"
            in_scope = (pdb, atom["auth_chain"]) in WATER_SCOPE_CHAINS
            minimum = min((distance(atom["xyz_angstrom"], other["xyz_angstrom"]) for other in ligand), default=None) if role == "target_receptor" and atom["occupancy"] > 0 else None
            waters.append({
                "water_id": f"{pdb}:{water_key(atom)}", "pdb_id": pdb, "chain_role": role, "in_declared_32_chain_scope": in_scope,
                "atom": atom, "occupancy_class": "zero" if atom["occupancy"] <= 0 else "full" if atom["occupancy"] == 1.0 else "partial",
                "native_ligand_min_distance_angstrom": minimum,
                "target_displacement_sensitivity": "DISPLACED_FULL_OCCUPANCY" if role == "target_receptor" and atom["occupancy"] == 1.0 and minimum is not None and minimum <= 5.0 else "RETAINED_FULL_OCCUPANCY" if role == "target_receptor" and atom["occupancy"] == 1.0 else "PARTIAL_NOT_ADMITTED" if role == "target_receptor" and atom["occupancy"] > 0 else "ZERO_OCCUPANCY_NOT_ADMITTED" if role == "target_receptor" else "NOT_TARGET_NATIVE_NO_DONOR_OR_HELPER_TRANSFER",
                "occupancy_preserved": True, "donor_or_helper_water_is_target_native": False,
            })
    identity_digest = water_identity_digest(waters)
    require(len({row["water_id"] for row in waters}) == len(waters), "duplicate emitted water_id")
    actual_chain_counts: dict[str, int] = {}
    for row in waters:
        key = f"{row['pdb_id']}:{row['atom']['auth_chain']}"
        actual_chain_counts[key] = actual_chain_counts.get(key, 0) + 1
    require(actual_chain_counts == EXPECTED_WATER_CHAIN_COUNTS, "per-chain water count drift")
    require(len(waters) == 6426, "overall water oxygen count drift")
    require(identity_digest == EXPECTED_WATER_IDENTITY_SHA256, "water identity digest drift")
    target_helper_waters = [row for row in waters if row["chain_role"] == "target_helper_separate"]
    require(len(target_helper_waters) == 180, "7D5B chain-D helper water count drift")
    target = [row for row in waters if row["chain_role"] == "target_receptor"]
    positive = [row for row in target if row["atom"]["occupancy"] > 0]
    full = [row for row in positive if row["atom"]["occupancy"] == 1.0]
    partial = [row for row in positive if row["atom"]["occupancy"] < 1.0]
    displaced = [row for row in full if row["target_displacement_sensitivity"] == "DISPLACED_FULL_OCCUPANCY"]
    require(len(positive) == 355 and len(full) == 342 and len(partial) == 13 and not any(row["atom"]["occupancy"] <= 0 for row in target), "7D5B 355/342/13 water partition drift")
    require([row["atom"]["auth_seq"] for row in sorted(partial, key=lambda row: int(row["atom"]["auth_seq"]))] == PARTIAL_WATER_IDS, "7D5B partial-water ID drift")
    require([row["atom"]["auth_seq"] for row in sorted(displaced, key=lambda row: int(row["atom"]["auth_seq"]))] == DISPLACED_WATER_IDS, "7D5B displaced-water ID drift")
    require(not any(row["atom"]["altloc"] for row in target), "7D5B target-water altloc drift")
    scoped = [row for row in waters if row["in_declared_32_chain_scope"]]
    require(len(scoped) == 4260, "scoped water oxygen count drift")
    require(len({(row["pdb_id"], row["atom"]["auth_chain"]) for row in scoped} - set(WATER_SCOPE_CHAINS)) == 0, "out-of-scope water leakage")
    summaries = []
    for pdb in PDBS:
        chains = sorted({atom["auth_chain"] for atom in entries[pdb]["atoms"]})
        for chain in chains:
            selected = [row for row in waters if row["pdb_id"] == pdb and row["atom"]["auth_chain"] == chain]
            roles = sorted({row["chain_role"] for row in selected})
            role = roles[0] if roles else "target_helper_separate" if (pdb, chain) == ("7D5B", "D") else "donor_receptor" if chain in RECEPTOR_CHAINS[pdb] else "other_helper_separate"
            summaries.append({
                "pdb_id": pdb, "auth_chain": chain, "chain_role": role, "in_declared_32_chain_scope": (pdb, chain) in WATER_SCOPE_CHAINS,
                "model_1_water_oxygen_count": len(selected), "positive_count": sum(row["atom"]["occupancy"] > 0 for row in selected),
                "full_occupancy_count": sum(row["atom"]["occupancy"] == 1.0 for row in selected),
                "partial_occupancy_count": sum(0 < row["atom"]["occupancy"] < 1.0 for row in selected),
                "zero_occupancy_count": sum(row["atom"]["occupancy"] <= 0 for row in selected),
            })
    document = {
        "schema": SCHEMAS["water_state_inventory.json"], "model": 1, "water_oxygen_record_count": len(waters),
        "declared_scope_water_oxygen_count": len(scoped), "helper_waters_separate": True,
        "water_identity_sha256": identity_digest, "expected_water_chain_counts": EXPECTED_WATER_CHAIN_COUNTS,
        "target_7D5B_A": {"positive_count": 355, "full_occupancy_count": 342, "partial_occupancy_count": 13, "zero_occupancy_count": 0, "full_displaced_sensitivity_count": 12, "partial_water_ids": PARTIAL_WATER_IDS, "displaced_water_ids": DISPLACED_WATER_IDS},
        "chain_summaries": summaries, "waters": waters, "occupancy_rewrite": False, "donor_or_helper_to_target_transfer": False,
    }
    return document, waters


def protein(atoms: list[dict[str, Any]]) -> list[dict[str, Any]]:
    return [atom for atom in atoms if atom["group"] == "ATOM" and atom["auth_chain"] == "A" and atom["auth_resname"] in HEAVY and atom["element"] not in {"H", "D"}]


def contacts(receptor: list[dict[str, Any]], ligand: list[dict[str, Any]]) -> list[dict[str, Any]]:
    rows = []
    for atom in receptor:
        for other in ligand:
            value = distance(atom["xyz_angstrom"], other["xyz_angstrom"])
            if value <= 4.5:
                rows.append({"receptor": atom_key(atom), "ligand_atom": other["atom"], "distance_angstrom": value})
    return sorted(rows, key=lambda row: (int(row["receptor"]["auth_seq"]), row["receptor"]["atom"], row["receptor"]["altloc"], row["ligand_atom"]))


def blocker_register(repo_root: Path) -> dict[str, Any]:
    scoped_path = repo_root / "analysis" / "bace-verubecestat-redocking-run-2026-12-15" / "blockers.json"
    full_path = repo_root / "analysis" / "bace-receptor-state-policy-run-2026-12-16" / "blockers.json"
    scoped, full = load(scoped_path), load(full_path)
    require(sha(repo_root / "analysis" / "bace-verubecestat-redocking-run-2026-12-15" / "receipt.json") == WAVE12_RECEIPT_SHA256, "Wave12 receipt hash drift")
    require(sha(repo_root / "analysis" / "bace-receptor-state-policy-run-2026-12-16" / "receipt.json") == WAVE13_RECEIPT_SHA256, "Wave13 receipt hash drift")
    require(len(scoped["blockers"]) == 12 and len(full["blockers"]) == full["independent_structural_blocker_count"] == 19, "12/19 historical blocker drift")
    candidates = load(repo_root / "analysis" / "bace-receptor-state-policy-run-2026-12-16" / "candidate_state_index.json")
    require(candidates["candidate_state_count"] == 4 and candidates["eligible_state_count"] == 0, "four-candidate accounting drift")
    require(len(candidates["candidate_states"]) == 4 and all(not row["eligible"] and row["docking_run_count"] == 0 for row in candidates["candidate_states"]), "four ineligible candidate drift")
    return {
        "schema": SCHEMAS["blocker_register.json"], "status": STATUS,
        "scoped_wave12_blocker_count": 12, "full_wave13_blocker_count": 19,
        "scoped_wave12_blockers": scoped["blockers"], "full_wave13_blockers": full["blockers"],
        "scoped_wave12_blockers_sha256": sha(scoped_path), "full_wave13_blockers_sha256": sha(full_path),
        "all_19_blockers_preserved_unresolved": True, "candidate_state_count": 4, "eligible_state_count": 0,
        "four_ineligible_candidates": candidates["candidate_states"], "new_altloc_candidate_combinations_generated": 0,
    }


def gap_noninterference(repo_root: Path) -> dict[str, Any]:
    root = repo_root / "analysis" / "bace-missing-segment-envelope-run-2026-12-18"
    require(sha(root / "receipt.json") == WAVE18_RECEIPT_SHA256, "Wave18 receipt hash drift")
    require(sha(repo_root / "analysis" / "bace2-donor-census-run-2026-12-18" / "receipt.json") == WAVE17_RECEIPT_SHA256, "Wave17 receipt hash drift")
    require(sha(repo_root / "analysis" / "bace-receptor-state-policy-run-2026-12-16" / "receipt.json") == WAVE13_RECEIPT_SHA256, "Wave13 receipt hash drift")
    analysis = load(root / "analysis_results.json")
    summary = load(root / "summary.json")
    require(analysis["totals"] == {"gap_count": 3, "residue_count": 16, "heavy_atom_count": 104, "attached_hydrogen_count": 97, "atom_anchor_bound_count": 208}, "Wave18 3/16/104/97/208 drift")
    require(all(gap["classification"] == "UNKNOWN" for gap in analysis["gaps"]) and summary["certified_gap_count"] == 0 and summary["derivative_blocker_count"] == 19, "Wave18 UNKNOWN/0-certified/19-blocker drift")
    wave12_tree = tree_record(repo_root / "analysis" / "bace-verubecestat-redocking-run-2026-12-15")
    wave17_tree = tree_record(repo_root / "analysis" / "bace2-donor-census-run-2026-12-18")
    wave18_tree = tree_record(root)
    wave13_tree = tree_record(repo_root / "analysis" / "bace-receptor-state-policy-run-2026-12-16")
    return {
        "schema": SCHEMAS["gap_noninterference.json"], "wave18_receipt_sha256": WAVE18_RECEIPT_SHA256,
        "wave17_receipt_sha256": WAVE17_RECEIPT_SHA256, "wave13_receipt_sha256": WAVE13_RECEIPT_SHA256,
        "gap_count": 3, "residue_count": 16, "heavy_atom_count": 104, "attached_hydrogen_count": 97, "atom_anchor_bound_count": 208,
        "certified_gap_count": 0, "gap_classifications": {gap["gap_range"]: "UNKNOWN" for gap in analysis["gaps"]},
        "gap_outcomes": summary["gap_outcomes"], "all_three_gaps_remain_UNKNOWN": True,
        "wave18_derivative_blocker_count": 19, "wave13_blockers_remaining": 19,
        "wave12_tree": wave12_tree, "wave13_tree": wave13_tree, "wave17_tree": wave17_tree, "wave18_tree": wave18_tree,
        "wave18_analysis_results_sha256": sha(root / "analysis_results.json"), "wave18_summary_sha256": sha(root / "summary.json"),
        "noninterference": True, "historical_artifacts_modified": False,
    }


def no_action_fields() -> dict[str, Any]:
    return {
        "status": STATUS, "network_access": False, "downloads_invoked": False, "models_or_model_slots_invoked": False,
        "coordinate_generation_invoked": False, "coordinate_transfer_invoked": False, "coordinate_alignment_invoked": False,
        "sequence_alignment_for_residue_mapping_only": True, "fitting_invoked": False, "refinement_invoked": False,
        "receptor_conversion_invoked": False, "docking_engine_invoked": False, "candidate_promotion_allowed": False,
        "credentials_or_research_desk_used": False, "other_repositories_modified": False,
        "generated_model_count": 0, "new_wave19_models": 0, "models_consumed_total": 10, "global_model_cap": 30, "models_remaining": 20,
        "candidate_state_count": 4, "eligible_state_count": 0, "actual_docking_run_count": 0,
        "candidate_promotion_count": 0, "donor_to_target_atom_transfer_count": 0,
        "new_altloc_candidate_combination_count": 0, "native_7D5B_geometry_established": False,
        "water_or_donor_state_transferability_established": False, "binding_or_biological_claim": False,
        "redocking_gates_unchanged": True, "next_modeling_scope": "not_authorized",
    }


def redocking_gates() -> dict[str, Any]:
    return {"same_frame_symmetry_aware_exact_mapped_native_heavy_atom_RMSD_max_angstrom": 2.0, "alignment_allowed": False, "reference_substitution_allowed": False, "seed_relaxation_allowed": False, "all_required_native_catalytic_contacts_both_targets": True, "every_seed": SEEDS, "affinity_score_is_pose_validation": False, "passed": False}


def target_coherence(entries: dict[str, dict[str, Any]], sidechain_rows: list[dict[str, Any]], altloc_rows: list[dict[str, Any]], waters: list[dict[str, Any]], repo_root: Path) -> dict[str, Any]:
    atoms = entries["7D5B"]["atoms"]
    ligand = native_ligand(atoms)
    poly = protein(atoms)
    inventories = {state: contacts([atom for atom in poly if atom["occupancy"] > 0 and atom["altloc"] in {"", state}], ligand) for state in ("A", "B")}
    controls: dict[str, Any] = {}
    for resname, resseq, atom_a, atom_b, ligand_atom in (("ILE", "134", "CD1", "CD1", "C3"), ("THR", "245", "CG2", "OG1", "C20")):
        state_control = {}
        for state, atom_name in (("A", atom_a), ("B", atom_b)):
            local = [row for row in inventories[state] if row["receptor"]["auth_resname"] == resname and row["receptor"]["auth_seq"] == resseq]
            selected = [row for row in local if row["receptor"]["atom"] == atom_name and row["ligand_atom"] == ligand_atom]
            require(selected, f"{resname}{resseq} {state}: control state missing")
            minimum = min(row["distance_angstrom"] for row in selected)
            state_control[state] = {"contact_pair_count": len(local), "control_atom": atom_name, "control_ligand_atom": ligand_atom, "minimum_control_distance_angstrom": minimum, "minimum_control_distance_angstrom_4dp": round(minimum, 4), "contact_pairs": local}
        controls[f"{resname}:{resseq}"] = state_control
    require(controls["ILE:134"]["A"]["contact_pair_count"] == 8 and controls["ILE:134"]["B"]["contact_pair_count"] == 1, "ILE134 8/1 contact drift")
    require(controls["ILE:134"]["A"]["minimum_control_distance_angstrom_4dp"] == 3.6606 and controls["ILE:134"]["B"]["minimum_control_distance_angstrom_4dp"] == 3.7172, "ILE134 minima drift")
    require(controls["THR:245"]["A"]["contact_pair_count"] == controls["THR:245"]["B"]["contact_pair_count"] == 14, "THR245 14/14 contact drift")
    require(controls["THR:245"]["A"]["minimum_control_distance_angstrom_4dp"] == 3.3141 and controls["THR:245"]["B"]["minimum_control_distance_angstrom_4dp"] == 3.4723, "THR245 minima drift")
    target_altloc = [row for row in altloc_rows if row["pdb_id"] == "7D5B" and row["auth_chain"] == "A"]
    require(len(target_altloc) == 15, "7D5B 15-altloc census drift")
    for row in target_altloc:
        require(set(row["deposited_states"]) == {"A", "B"}, f"7D5B {row['row_id']}: A/B state drift")
        for state in ("A", "B"):
            record = row["deposited_states"][state]
            require(record["complete_positive_occupancy_standard_heavy_state"] and record["occupancies_exact_all_records"] == [0.5] * len(record["atoms"]) and not record["inherited_blank_atom_keys"], f"7D5B {row['row_id']} {state}: occupancy/completeness/shared-blank drift")
    counts = {state: sum(len(row["deposited_states"][state]["atoms"]) for row in target_altloc) for state in ("A", "B")}
    require(counts == {"A": 117, "B": 117}, "7D5B 117-heavy-atom uniform-state drift")
    target_sidechain = [row for row in sidechain_rows if row["pdb_id"] == "7D5B" and row["auth_chain"] == "A"]
    require(len(target_sidechain) == 8, "7D5B eight-sidechain census drift")
    full = load(repo_root / "analysis" / "bace-receptor-state-policy-run-2026-12-16" / "blockers.json")["blockers"]
    expected_missing = {row["residue_id"]: row["missing_heavy_atoms"] for row in full if row["code"] == "CONTROL_REGION_PARTIAL_HEAVY_ATOMS" and row["pdb_id"] == "7D5B"}
    for row in target_sidechain:
        identity = f"A:{row['target_resname']}:{row['target_auth_seq']}"
        require(set(row["deposited_states"]) == {"blank"} and row["deposited_states"]["blank"]["missing_sidechain_heavy_atom_names"] == expected_missing[identity], f"7D5B sidechain defect mismatch: {identity}")
    target_waters = [row for row in waters if row["pdb_id"] == "7D5B" and row["atom"]["auth_chain"] == "A"]
    partial = sorted([row for row in target_waters if 0 < row["atom"]["occupancy"] < 1.0], key=lambda row: int(row["atom"]["auth_seq"]))
    displaced = sorted([row for row in target_waters if row["target_displacement_sensitivity"] == "DISPLACED_FULL_OCCUPANCY"], key=lambda row: int(row["atom"]["auth_seq"]))
    helper = [row for row in waters if row["pdb_id"] == "7D5B" and row["atom"]["auth_chain"] == "D"]
    require(len(helper) == 180, "7D5B chain-D helper water count drift")
    candidates = load(repo_root / "analysis" / "bace-receptor-state-policy-run-2026-12-16" / "candidate_state_index.json")
    return {
        "schema": SCHEMAS["target_state_coherence.json"], "pdb_id": "7D5B", "chain": "A", "model": 1,
        "native_coordinate_sha256": NATIVE_COORDINATE_SHA256, "native_ligand_atom_count": 28,
        "coordinate_frame": "deposited only; no coordinate alignment, averaging or donor transfer",
        "state_contact_inventories_4_5A": inventories, "exact_contact_controls": controls,
        "uniform_altloc_heavy_atom_counts": counts, "altloc_residue_count": 15,
        "sidechain_rows": target_sidechain, "partial_waters": partial, "displaced_sensitivity_waters": displaced,
        "water_summary": {"positive": 355, "full": 342, "partial": 13, "displaced_full": 12, "partial_ids": PARTIAL_WATER_IDS, "displaced_ids": DISPLACED_WATER_IDS},
        "chain_D_helper_water_count": len(helper), "chain_D_and_other_helper_waters_separate": True,
        "four_historical_local_candidates": candidates["candidate_states"], "candidate_state_count": 4, "eligible_state_count": 0,
        "new_altloc_candidate_combinations_generated": 0, "donor_or_helper_state_transferability_established": False,
    }


def clearance_assessment(sidechain_rows: list[dict[str, Any]], altloc_rows: list[dict[str, Any]], blockers: dict[str, Any], helper_water_count: int) -> dict[str, Any]:
    require(helper_water_count == 180, "helper-control water ledger count drift")
    chains = []
    for pdb, chain in SCOPE_CHAINS:
        role = "target_receptor" if (pdb, chain) == ("7D5B", "A") else "donor_receptor"
        side = [row for row in sidechain_rows if row["pdb_id"] == pdb and row["auth_chain"] == chain]
        alt = [row for row in altloc_rows if row["pdb_id"] == pdb and row["auth_chain"] == chain]
        complete_side = sum(any(state["complete_positive_occupancy_sidechain_state"] for state in row["deposited_states"].values()) for row in side)
        complete_alt = sum(any(state["complete_positive_occupancy_standard_heavy_state"] for state in row["deposited_states"].values()) for row in alt)
        chains.append({
            "pdb_id": pdb, "auth_chain": chain, "chain_role": role, "sidechain_row_count": len(side), "altloc_row_count": len(alt),
            "sidechain_rows_with_a_complete_deposited_state": complete_side, "altloc_rows_with_a_complete_deposited_state": complete_alt,
            "clearance": "TARGET_RAW_STATE_CONFIRMED_PREPARATION_BLOCKED" if role == "target_receptor" else "DONOR_COVERAGE_ONLY_NO_CLEARANCE",
            "complete_deposited_donor_coordinates_are_target_clearance": False, "eligible_state_count_contribution": 0,
        })
    return {
        "schema": SCHEMAS["clearance_assessment.json"], "status": STATUS, "chain_assessments": chains,
        "residue_census_chain_count": 31,
        "helper_control_ledger": {"pdb_id": "7D5B", "auth_chain": "D", "sidechain_row_count": 0, "altloc_row_count": 0, "water_oxygen_count": helper_water_count, "clearance": "HELPER_SEPARATE_NO_CLEARANCE"},
        "donor_coverage_only_chain_count": sum(row["chain_role"] == "donor_receptor" for row in chains),
        "all_complete_donors_are_coverage_only": True, "all_19_blockers_remaining": True,
        "scoped_wave12_blocker_count": 12, "full_wave13_blocker_count": 19,
        "candidate_state_count": 4, "eligible_state_count": 0, "actual_docking_run_count": 0, "candidate_promotion_count": 0,
        "model_accounting": {"consumed_total": 10, "global_model_cap": 30, "remaining_global_cap": 20, "new_wave19_models": 0},
        "acceptance": redocking_gates(), "next_modeling_scope": "not_authorized",
    }


def derive_audit(repo_root: Path = REPO_ROOT, entries_override: dict[str, dict[str, Any]] | None = None) -> dict[str, Any]:
    repo_root = repo_root.resolve()
    entries = load_entries(repo_root) if entries_override is None else entries_override
    require(set(entries) == set(PDBS), "19-entry source scope drift")
    source = full_source_provenance(entries, repo_root)
    sidechain = census_rows(entries, SIDECHAINS, "sidechain")
    altloc = census_rows(entries, ALTLOCS, "altloc")
    require(len(sidechain) == 248 and len(altloc) == 465, "248/465 receptor census row drift")
    require(len({row["row_id"] for row in sidechain}) == 248 and len({row["row_id"] for row in altloc}) == 465, "duplicate census row identity")
    require(all(row["pdb_id"] != "7D5B" or row["auth_chain"] != "D" for row in sidechain + altloc), "helper N/A residue matrix slots present")
    for row_id, required_count in (("3ZKS:A:ARG28", 11), ("4BEL:B:SER265", 6)):
        row = next(row for row in sidechain + altloc if row["row_id"] == row_id)
        state = row["deposited_states"]["whole_residue_unobserved"]
        require(row["mapping_status"] == "SEQUENCE_MAP_WHOLE_RESIDUE_UNOBSERVED" and row["donor_auth_seq"] is None and row["donor_pdb_seq_num"] is not None, f"{row_id}: nullable author/whole-residue mapping drift")
        require(state["required_standard_heavy_atom_count"] == required_count and state["deposited_standard_heavy_record_count"] == 0 and state["positive_occupancy_standard_heavy_record_count"] == 0 and len(state["missing_standard_heavy_atom_names"]) == required_count, f"{row_id}: whole-residue missing inventory drift")
    water, waters = water_inventory(entries)
    blockers = blocker_register(repo_root)
    gap = gap_noninterference(repo_root)
    target = target_coherence(entries, sidechain, altloc, waters, repo_root)
    clearance = clearance_assessment(sidechain, altloc, blockers, sum(row["pdb_id"] == "7D5B" and row["atom"]["auth_chain"] == "D" for row in waters))
    sidechain_doc = {"schema": SCHEMAS["sidechain_state_census.json"], "row_count": 248, "residue_count_per_chain": 8, "scope_chain_count": 31, "rows": sidechain, "whole_residue_unobserved_row_count": sum(row["mapping_status"] == "SEQUENCE_MAP_WHOLE_RESIDUE_UNOBSERVED" for row in sidechain), "separate_deposited_states_no_union_or_averaging": True, "donor_clearance_policy": "DONOR_COVERAGE_ONLY_NO_CLEARANCE"}
    altloc_doc = {"schema": SCHEMAS["altloc_state_census.json"], "row_count": 465, "residue_count_per_chain": 15, "scope_chain_count": 31, "rows": altloc, "whole_residue_unobserved_row_count": sum(row["mapping_status"] == "SEQUENCE_MAP_WHOLE_RESIDUE_UNOBSERVED" for row in altloc), "target_7D5B_heavy_atoms_per_uniform_A_B_inventory": {"A": 117, "B": 117}, "new_candidate_combinations_generated": 0}
    return {"source_provenance.json": source, "blocker_register.json": blockers, "sidechain_state_census.json": sidechain_doc, "altloc_state_census.json": altloc_doc, "water_state_inventory.json": water, "target_state_coherence.json": target, "gap_noninterference.json": gap, "clearance_assessment.json": clearance}


def verification_summary(derived: dict[str, Any]) -> dict[str, Any]:
    water = derived["water_state_inventory.json"]
    target = derived["target_state_coherence.json"]
    controls = target["exact_contact_controls"]
    return {
        "schema": SCHEMAS["verification/independent_verification.json"], "ok": True, "network_access": False,
        "raw_mmcif_entries_reparsed": 19, "bace2_receptor_chains_rederived": 31, "declared_scope_chains_rederived": 32, "residue_census_chains_rederived": 31,
        "scope_note": "31 BACE2 receptor chains supply residue matrices; 7D5B chain-D is exclusively a separate water/helper control",
        "full_entity_sequence_auth_label_insertion_mappings_rederived": True,
        "nullable_auth_seq_num_preserved": True, "whole_residue_unobserved_states_explicit": True,
        "whole_residue_unobserved_sidechain_rows": derived["sidechain_state_census.json"]["whole_residue_unobserved_row_count"],
        "whole_residue_unobserved_altloc_rows": derived["altloc_state_census.json"]["whole_residue_unobserved_row_count"],
        "sidechain_rows_rederived": 248, "altloc_rows_rederived": 465,
        "model_1_water_oxygens_rederived": water["water_oxygen_record_count"], "declared_scope_water_oxygens": water["declared_scope_water_oxygen_count"],
        "water_identity_sha256": water["water_identity_sha256"], "expected_water_chain_counts": water["expected_water_chain_counts"],
        "target_water_counts": {"positive": 355, "full": 342, "partial": 13, "displaced_full": 12},
        "partial_water_ids": PARTIAL_WATER_IDS, "displaced_water_ids": DISPLACED_WATER_IDS,
        "uniform_altloc_heavy_atom_counts": {"A": 117, "B": 117},
        "ILE134_contact_counts": {"A": 8, "B": 1}, "ILE134_minima_angstrom_4dp": {"A": 3.6606, "B": 3.7172},
        "THR245_contact_counts": {"A": 14, "B": 14}, "THR245_minima_angstrom_4dp": {"A": 3.3141, "B": 3.4723},
        "raw_contact_controls": {"ILE:134": {state: {key: controls["ILE:134"][state][key] for key in ("contact_pair_count", "minimum_control_distance_angstrom")} for state in ("A", "B")}, "THR:245": {state: {key: controls["THR:245"][state][key] for key in ("contact_pair_count", "minimum_control_distance_angstrom")} for state in ("A", "B")}},
        "chain_D_helper_water_count": target["chain_D_helper_water_count"], "helper_waters_separate": True,
        "wave18": {"gaps": 3, "residues": 16, "heavy_atoms": 104, "attached_H": 97, "bounds": 208, "certified": 0, "classification": "UNKNOWN", "blockers": 19},
        "scoped_wave12_blockers": 12, "full_wave13_blockers": 19, "four_ineligible_candidates_preserved": True,
        "model_accounting": {"consumed_total": 10, "global_model_cap": 30, "remaining_global_cap": 20, "new_wave19_models": 0},
        "eligible_states": 0, "docking_runs": 0, "candidate_promotions": 0, "new_altloc_candidate_combinations": 0,
        "raw_mmcif_sha256": RAW_SHA256, "raw_trees": derived["source_provenance.json"]["raw_trees"],
        "mutation_case_count": len(MUTATION_CASES), "next_modeling_scope": "not_authorized", **no_action_fields(),
    }


def report_text(derived: dict[str, Any]) -> str:
    water = derived["water_state_inventory.json"]
    target = derived["target_state_coherence.json"]
    controls = target["exact_contact_controls"]
    return f"""# Wave 19 — BACE2 offline raw-state audit

## Status: {STATUS}

This additive AI-assisted hobby-research audit reparses **19 experimental BACE2 entries** and records **248 sidechain rows (8 × 31)** and **465 altloc rows (15 × 31)** from the **31 deposited BACE2 receptor chains only**. 7D5B chain-D is exclusively a separate water/helper control, with no residue-matrix N/A slots. Full entity sequences, target-to-entity sequence maps, and complete author/label/insertion mappings are retained with nullable `auth_seq_num` and separate `pdb_seq_num`. Scheme-mapped standard residues with no coordinates emit explicit `whole_residue_unobserved` states and full required/missing atom inventories. Sequence alignment is mapping only; no coordinate alignment, fitting, generation, transfer, refinement, receptor conversion, docking, download, model call, credential or Research Desk use occurred.

## Raw-state findings

Every model-1 water oxygen is preserved with its full atom identity, occupancy, B factor and coordinates: **{water['water_oxygen_record_count']} across the 19 entries**, including **{water['declared_scope_water_oxygen_count']} on the 31 receptor scopes plus separate 7D5B chain-D water/helper scope**. The independent inventory also pins the sorted water-identity digest and every per-chain count. The target independently reproduces **355 positive chain-A waters = 342 full + 13 partial**, with zero target zero-occupancy waters. Partial IDs are exactly **{', '.join(PARTIAL_WATER_IDS)}**. The separate full-occupancy displacement sensitivity set contains **12** waters: **{', '.join(DISPLACED_WATER_IDS)}**. Partial occupancy is never rewritten and donor/helper water is never target-native.

The 15 target altloc residues retain separate A/B states and **117 heavy atoms per uniform A/B inventory**, with 0.5 occupancy throughout and no shared blank heavy atoms or new altloc combinations. ILE134 contact counts are **8/1** for A/B, with CD1–C3 minima **{controls['ILE:134']['A']['minimum_control_distance_angstrom']:.4f}/{controls['ILE:134']['B']['minimum_control_distance_angstrom']:.4f} A**. THR245 contact counts are **14/14**; A uses CG2 and B OG1, with respective C20 minima **{controls['THR:245']['A']['minimum_control_distance_angstrom']:.4f}/{controls['THR:245']['B']['minimum_control_distance_angstrom']:.4f} A**. Equal THR counts are not equivalent chemistry. No union, averaging, A promotion or occupancy rewrite is used.

Wholly unobserved residues are not promoted to observed author mappings: **3ZKS:A:ARG28** and **4BEL:B:SER265** retain nullable author numbers, separate PDB sequence numbers, zero observed counts and complete required/missing standard and sidechain heavy-atom lists under `SEQUENCE_MAP_WHOLE_RESIDUE_UNOBSERVED`. Every donor row—including atom-complete donor rows—is labelled **`DONOR_COVERAGE_ONLY_NO_CLEARANCE`**. The 7D5B chain-D scope is **`HELPER_SEPARATE_NO_CLEARANCE`**. The four historical ILE134/THR245 AA/AB/BA/BB local candidates remain ineligible; no new combinations were generated. All **12 scoped Wave12 records and all 19 Wave13 blockers** are preserved. Wave18 remains **3 gaps / 16 residues / 104 heavy atoms / 97 attached H / 208 bounds / 0 certified / all UNKNOWN**, with all 19 derivative blockers unchanged.

## Claim and accounting boundary

Model accounting remains **10/30 consumed and 20 remaining**; Wave19 consumes zero slots. Eligible states, actual docking runs and candidate promotions remain zero. Native 7D5B geometry, water/donor-state transferability and modeling/docking readiness are not established. Next modeling remains **`not_authorized`** and all redocking gates are unchanged. No pose recovery, affinity, selectivity, iris efficacy, safety, reversibility, pharmacokinetics, clinical readiness, dose/regimen or human/animal-use recommendation is made.

The independent standard-library verifier reparses the raw mmCIFs rather than trusting producer records. Strict schemas, exact raw/output/tree hashes, an external receipt SHA pin, duplicate-key/nonfinite JSON rejection, deterministic regeneration, exact-archive relocation, an offline socket guard, stale-receipt checks and **{len(MUTATION_CASES)} focused mutation cases** cover missing/zero-occupancy/duplicate atoms, altloc/water/state/map substitutions, omitted rows/sources, raw drift, receipt/report contradictions, no-action counters and Wave18 noninterference.
"""


def expected_provenance_documents() -> dict[str, Any]:
    commands = {
        "schema": SCHEMAS["provenance/commands.json"],
        "scientific_driver": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -S analysis/run_bace2_raw_state_audit.py --execute",
        "receipt_regeneration": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -S analysis/run_bace2_raw_state_audit.py --finalize",
        "offline_verifier": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_bace2_raw_state_audit.py --offline --receipt-sha256 <release-receipt-sha256> --mutation-tests --json",
        "focused_tests": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -m unittest analysis.test_bace2_raw_state_audit -v",
        "mutation_tests": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_bace2_raw_state_audit.py --offline --receipt-sha256 <release-receipt-sha256> --mutation-tests --json",
        "unified_receipt_verifier": "python -B analysis/verify_wave_receipts.py --check-explorer --json",
        "external_pin": ".github/workflows/bace2-raw-state-audit.yml contains the final literal receipt SHA-256",
        "online_policy": "offline-only; committed raw sources are sufficient and no network is necessary",
    }
    environment = {"schema": SCHEMAS["provenance/environment.json"], "runtime": "Python standard library only", "third_party_packages_required_for_generation_or_verification": False, **no_action_fields()}
    scientific = {key: value for key, value in no_action_fields().items()}
    scientific.update({"schema": SCHEMAS["provenance/scientific-driver-execution.log"], "experimental_entry_count": 19, "scope_chain_count": 32, "residue_census_chain_count": 31, "sidechain_row_count": 248, "altloc_row_count": 465, "overall_water_oxygen_count": 6426, "scoped_water_oxygen_count": 4260, "helper_control_water_count": 180, "mutation_case_count": len(MUTATION_CASES), "scoped_wave12_blocker_count": 12, "full_wave13_blocker_count": 19})
    return {"provenance/commands.json": commands, "provenance/environment.json": environment, "provenance/scientific-driver-execution.log": scientific}


def valid_accounting() -> dict[str, Any]:
    return {
        "experimental_entry_count": 19, "bace2_receptor_chain_count": 31, "scope_chain_count": 32, "residue_census_chain_count": 31,
        "sidechain_row_count": 248, "altloc_row_count": 465,
        "overall_water_oxygen_count": 6426, "scoped_water_oxygen_count": 4260, "helper_control_water_count": 180,
        "water_identity_sha256": EXPECTED_WATER_IDENTITY_SHA256, "expected_water_chain_counts": EXPECTED_WATER_CHAIN_COUNTS,
        "target_positive_water_count": 355, "target_full_water_count": 342, "target_partial_water_count": 13, "target_displaced_full_water_count": 12,
        "target_uniform_altloc_heavy_atom_counts": {"A": 117, "B": 117},
        "scoped_wave12_blocker_count": 12, "full_wave13_blocker_count": 19,
        "wave18_gap_count": 3, "wave18_residue_count": 16, "wave18_heavy_atom_count": 104,
        "wave18_attached_hydrogen_count": 97, "wave18_atom_anchor_bound_count": 208, "wave18_certified_gap_count": 0,
        "mutation_case_count": len(MUTATION_CASES), **no_action_fields(),
        "model_accounting": {"consumed_total": 10, "global_model_cap": 30, "remaining_global_cap": 20, "new_wave19_models": 0},
        "acceptance": redocking_gates(), "next_scope_permitted": False,
    }


def expected_manifest_document(derived: dict[str, Any]) -> dict[str, Any]:
    return {
        "schema": SCHEMAS["run_manifest.json"], "wave": 19, "date": "2026-12-19",
        "base_commit": BASE_COMMIT, "branch": BRANCH, **valid_accounting(),
        "historical_preservation": derived["gap_noninterference.json"],
        "raw_trees": derived["source_provenance.json"]["raw_trees"],
    }


def validate_receipt_identity(receipt: dict[str, Any]) -> None:
    require(receipt.get("schema") == SCHEMAS["receipt.json"], "receipt schema drift")
    require(receipt.get("wave") == 19 and receipt.get("date") == "2026-12-19" and receipt.get("base_commit") == BASE_COMMIT and receipt.get("branch") == BRANCH and receipt.get("status") == STATUS, "stale receipt wave/date/identity/status drift")


RECEIPT_STATIC_KEYS = {"schema", "wave", "date", "base_commit", "branch", "historical_preservation", "raw_trees", "native_coordinate_sha256", "analysis_sources", "unified_wave_accounting", "expected_file_inventory", "outputs"}
MANIFEST_STATIC_KEYS = {"schema", "wave", "date", "base_commit", "branch", "historical_preservation", "raw_trees"}


def validate_receipt_accounting(receipt: dict[str, Any]) -> None:
    require(set(receipt) == set(valid_accounting()) | RECEIPT_STATIC_KEYS, "receipt top-level key/schema drift")
    for key, value in valid_accounting().items():
        require(receipt.get(key) == value, f"receipt count/cap/claim accounting drift: {key}")
    require(receipt.get("unified_wave_accounting") == {"additive_wave19_raw_state_audit_receipt": True, "included_in_unified_numerical_wave_count": False, "existing_unified_counts_expected": {"runs": 14, "outputs": 85, "tracked_input_pins": 21}, "unified_wave_receipt_counts_modified": False}, "receipt unified accounting drift")


def validate_public_integration(repo_root: Path, receipt_sha256: str) -> None:
    root = (repo_root / "README.md").read_text(encoding="utf-8")
    analysis = (repo_root / "analysis" / "README.md").read_text(encoding="utf-8")
    workflow = (repo_root / ".github" / "workflows" / "bace2-raw-state-audit.yml").read_text(encoding="utf-8")
    unified = (repo_root / "analysis" / "verify_wave_receipts.py").read_text(encoding="utf-8")
    require("(analysis/bace2-raw-state-audit-run-2026-12-19/BACE2_RAW_STATE_AUDIT.md)" in root and "Wave19 raw-state-audit lane" in root, "root README Wave19 integration drift")
    require("(bace2-raw-state-audit-run-2026-12-19/BACE2_RAW_STATE_AUDIT.md)" in analysis and "Wave19 raw-state-audit lane" in analysis and "analysis.test_bace2_raw_state_audit" in analysis and receipt_sha256 in analysis, "analysis README Wave19 integration/pin drift")
    require(workflow.count("run: python -m pip install numpy rdkit") == 1 and workflow.count('run: python -B -c "import rdkit; from rdkit import Chem; from rdkit.Chem import inchi; print(rdkit.__version__)"') == 1, "CI dependency declarations drift")
    require(workflow.count(f"run: python -B analysis/verify_bace2_raw_state_audit.py --offline --receipt-sha256 {receipt_sha256} --mutation-tests --json") == 1, "CI offline verifier/receipt pin drift")
    require(workflow.count("run: python -B -m unittest discover -s analysis -p 'test_bace2_raw_state_audit.py' -v") == 1, "CI focused test lane drift")
    require(workflow.count("run: python -B analysis/verify_wave_receipts.py --check-explorer --json") == 1 and workflow.count("run: python -B -m unittest discover -s analysis -p 'test_verify_wave_receipts.py' -v") == 1, "CI unified lanes drift")
    require(f"branches: [main, {BRANCH}]" in workflow and "PENDING" not in workflow, "CI branch/pending drift")
    require('"run": "bace2-raw-state-audit-run-2026-12-19"' in unified and '"verifier": "verify_bace2_raw_state_audit.py"' in unified and receipt_sha256 in unified, "unified Wave19 integration/pin drift")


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


def rehash_mutant(dossier: Path, relative: str) -> str:
    receipt_path = dossier / "receipt.json"
    receipt = load(receipt_path)
    receipt["outputs"][relative] = meta(dossier / relative)
    receipt_path.write_bytes(json_bytes(receipt))
    return sha(receipt_path)


def run_mutation_tests(repo_root: Path = REPO_ROOT, dossier: Path = DEFAULT_DOSSIER, *, check_public_integration: bool = True) -> dict[str, Any]:
    repo_root, dossier = repo_root.resolve(), dossier.resolve()
    entries = load_entries(repo_root)
    baseline = derive_audit(repo_root, entries_override=entries)
    cases: list[dict[str, Any]] = []

    def record(name: str, evidence: str) -> None:
        require(name in MUTATION_CASES, f"unknown mutation case {name}")
        cases.append({"case": name, "detected": True, "evidence": evidence, "passed": True})

    def changed_entries(pdb: str, atom_change) -> dict[str, dict[str, Any]]:
        changed = copy.deepcopy(entries)
        atom_change(changed[pdb]["atoms"])
        return changed

    def verify_rehashed_mutant(mutant: Path, relative: str, expected_error: str, *, receipt_only: bool = False) -> None:
        pin = sha(mutant / "receipt.json") if receipt_only else rehash_mutant(mutant, relative)
        previous = OUTPUT_SHA256.get(relative)
        if not receipt_only:
            OUTPUT_SHA256[relative] = sha(mutant / relative)
        try:
            verify_dossier(mutant, repo_root, expected_receipt_sha256=pin, execute_mutations=False, public_receipt_sha256=sha(dossier / "receipt.json"), check_public_integration=check_public_integration)
        except ValueError as exc:
            require(expected_error in str(exc), f"rehashed mutation: expected {expected_error!r}, got: {exc}")
        else:
            raise ValueError(f"rehashed mutation {relative} was not detected")
        finally:
            if not receipt_only:
                OUTPUT_SHA256[relative] = previous

    target_atom = next(atom for atom in entries["2EWY"]["atoms"] if atom["group"] == "ATOM" and atom["auth_chain"] == "A" and atom["auth_seq"] == "28" and atom["atom"] == "NH1" and not atom["altloc"])
    changed = changed_entries("2EWY", lambda atoms: atoms.remove(next(atom for atom in atoms if atom["atom_site_id"] == target_atom["atom_site_id"])))
    mutated = derive_audit(repo_root, entries_override=changed)
    row = next(row for row in mutated["sidechain_state_census.json"]["rows"] if row["row_id"] == "2EWY:A:ARG28")
    require("NH1" in row["deposited_states"]["blank"]["missing_sidechain_heavy_atom_names"] and not row["deposited_states"]["blank"]["complete_positive_occupancy_sidechain_state"], "missing sidechain atom not reflected")
    record("missing_sidechain_atom", "2EWY A ARG28 NH1 deletion becomes an explicit incomplete sidechain state")

    changed = changed_entries("2EWY", lambda atoms: next(atom for atom in atoms if atom["atom_site_id"] == target_atom["atom_site_id"]).update(occupancy=0.0))
    mutated = derive_audit(repo_root, entries_override=changed)
    row = next(row for row in mutated["sidechain_state_census.json"]["rows"] if row["row_id"] == "2EWY:A:ARG28")
    require(row["deposited_states"]["blank"]["zero_occupancy_standard_heavy_record_count"] == 1 and "NH1" in row["deposited_states"]["blank"]["missing_sidechain_heavy_atom_names"], "zero occupancy not reflected")
    record("zero_occupancy_sidechain_atom", "zero occupancy is unobserved and is never promoted")
    duplicate_atom = copy.deepcopy(target_atom); duplicate_atom["atom_site_id"] = "WAVE19_DUPLICATE"
    expect_failure(lambda: validate_atoms(entries["2EWY"]["atoms"] + [duplicate_atom], "2EWY"), "duplicate full atom identity")
    record("duplicate_atom_identity", "duplicate full atom key fails closed")

    ile = next(atom for atom in entries["7D5B"]["atoms"] if atom["group"] == "ATOM" and atom["auth_chain"] == "A" and atom["auth_seq"] == "134" and atom["altloc"] == "A")
    changed = changed_entries("7D5B", lambda atoms: next(atom for atom in atoms if atom["atom_site_id"] == ile["atom_site_id"]).update(altloc="C"))
    expect_failure(lambda: derive_audit(repo_root, entries_override=changed), "A/B state drift")
    record("altloc_label_substitution", "target ILE134 A-to-C substitution breaks exact A/B controls")

    ile_cd1 = next(atom for atom in entries["7D5B"]["atoms"] if atom["group"] == "ATOM" and atom["auth_chain"] == "A" and atom["auth_seq"] == "134" and atom["atom"] == "CD1" and atom["altloc"] == "A")
    changed = changed_entries("7D5B", lambda atoms: next(atom for atom in atoms if atom["atom_site_id"] == ile_cd1["atom_site_id"]).update(xyz_angstrom=[value + 0.25 for value in ile_cd1["xyz_angstrom"]]))
    expect_failure(lambda: derive_audit(repo_root, entries_override=changed), "ILE134")
    record("altloc_coordinate_averaging", "coordinate substitution/averaging changes independently checked native contacts/minima")

    changed = copy.deepcopy(entries)
    changed["7D5B"]["atoms"] = [atom for atom in entries["7D5B"]["atoms"] if not (atom["auth_chain"] == "A" and atom["auth_seq"] == "134" and atom["altloc"] == "B")]
    expect_failure(lambda: derive_audit(repo_root, entries_override=changed), "control state missing")
    record("altloc_A_promotion", "deleting ILE134 B cannot be hidden by A promotion")

    changed = changed_entries("7D5B", lambda atoms: next(atom for atom in atoms if atom["atom_site_id"] == ile["atom_site_id"]).update(occupancy=1.0))
    expect_failure(lambda: derive_audit(repo_root, entries_override=changed), "occupancy/completeness/shared-blank drift")
    record("altloc_occupancy_rewrite", "0.5-to-1.0 target altloc occupancy rewrite is rejected")

    water501 = next(atom for atom in entries["7D5B"]["atoms"] if atom["auth_chain"] == "A" and atom["auth_resname"] == "HOH" and atom["auth_seq"] == "501" and atom["atom"] == "O")
    changed = changed_entries("7D5B", lambda atoms: next(atom for atom in atoms if atom["atom_site_id"] == water501["atom_site_id"]).update(occupancy=1.0))
    expect_failure(lambda: derive_audit(repo_root, entries_override=changed), "water partition drift")
    record("water_occupancy_substitution", "partial water occupancy promotion changes 342/13 partition")
    changed = changed_entries("7D5B", lambda atoms: next(atom for atom in atoms if atom["atom_site_id"] == water501["atom_site_id"]).update(auth_seq="999", label_seq="999"))
    expect_failure(lambda: derive_audit(repo_root, entries_override=changed), "water identity digest drift")
    record("partial_water_identity_substitution", "partial-water identity cannot be renamed away")

    changed = copy.deepcopy(entries)
    changed["7D5B"]["atoms"] = [atom for atom in entries["7D5B"]["atoms"] if atom["atom_site_id"] != water501["atom_site_id"]]
    expect_failure(lambda: derive_audit(repo_root, entries_override=changed), "per-chain water count drift")
    record("target_water_omission", "omitting one target water changes the exact target inventory")
    duplicate_water = copy.deepcopy(water501); duplicate_water["atom_site_id"] = "WAVE19_DUPLICATE_WATER"
    expect_failure(lambda: validate_atoms(entries["7D5B"]["atoms"] + [duplicate_water], "7D5B"), "duplicate full atom identity")
    record("duplicate_water_identity", "duplicate water atom identity fails closed")

    helper_water = next(atom for atom in entries["7D5B"]["atoms"] if atom["auth_chain"] == "D" and atom["auth_resname"] == "HOH" and atom["atom"] == "O")
    collision_target = next(atom for atom in entries["7D5B"]["atoms"] if atom["auth_chain"] == "D" and atom["auth_resname"] == "HOH" and atom["auth_seq"] == "402" and atom["atom"] == "O")
    changed = changed_entries("7D5B", lambda atoms: next(atom for atom in atoms if atom["atom_site_id"] == helper_water["atom_site_id"]).update(auth_seq="402", label_chain="WAVE19_DISTINCT_LABEL"))
    collision = next(atom for atom in changed["7D5B"]["atoms"] if atom["atom_site_id"] == helper_water["atom_site_id"])
    require(water_key(collision) == water_key(collision_target), "water_id collision fixture did not collide")
    require(collision["atom_site_id"] != collision_target["atom_site_id"] and collision["label_chain"] != collision_target["label_chain"], "water_id collision fixture lacks distinct full-identity fields")
    water_identity_digest([{"pdb_id": "7D5B", "atom": collision}, {"pdb_id": "7D5B", "atom": collision_target}])
    expect_failure(lambda: derive_audit(repo_root, entries_override=changed), "duplicate emitted water_id")
    record("duplicate_emitted_water_id", "distinct full water identities sharing 7D5B:D:HOH:402:O:blank fail standalone emitted-water_id uniqueness verification")

    changed = copy.deepcopy(entries)
    changed["7D5B"]["atoms"] = [atom for atom in entries["7D5B"]["atoms"] if atom["atom_site_id"] != helper_water["atom_site_id"]]
    expect_failure(lambda: derive_audit(repo_root, entries_override=changed), "per-chain water count drift")
    with tempfile.TemporaryDirectory(prefix="wave19-helper-water-rehashed-") as temporary:
        mutant = Path(temporary) / "dossier"; shutil.copytree(dossier, mutant)
        path = mutant / "water_state_inventory.json"; value = load(path)
        value["waters"] = [row for row in value["waters"] if not (row["pdb_id"] == "7D5B" and row["atom"]["auth_chain"] == "D" and row["atom"]["atom_site_id"] == helper_water["atom_site_id"])]
        value["water_oxygen_record_count"] -= 1; value["declared_scope_water_oxygen_count"] -= 1
        for summary in value["chain_summaries"]:
            if summary["pdb_id"] == "7D5B" and summary["auth_chain"] == "D":
                summary["model_1_water_oxygen_count"] -= 1; summary["positive_count"] -= 1; summary["full_occupancy_count"] -= 1
        path.write_bytes(json_bytes(value))
        verify_rehashed_mutant(mutant, "water_state_inventory.json", "independently rederived water_state_inventory.json drift")
    record("helper_water_omission", "raw chain-D deletion and internally rehashed standalone water deletion both fail independent count/identity verification")

    identity_waters = [{"pdb_id": "7D5B", "atom": copy.deepcopy(water501)}]
    identity_digest = water_identity_digest(identity_waters)
    for field in (
        "atom_site_id", "model", "group", "label_chain", "label_seq", "entity_id",
        "auth_resname", "label_resname", "insertion_code", "element",
    ):
        changed_identity = copy.deepcopy(identity_waters)
        changed_identity[0]["atom"][field] = f"WAVE19_MUTATED_{field}"
        require(water_identity_digest(changed_identity) != identity_digest, f"water identity digest omitted field: {field}")
        record(f"water_identity_{field}", f"canonical water identity digest binds {field}")

    thr = next(atom for atom in entries["7D5B"]["atoms"] if atom["group"] == "ATOM" and atom["auth_chain"] == "A" and atom["auth_seq"] == "245" and atom["atom"] == "CG2" and atom["altloc"] == "A")
    changed = changed_entries("7D5B", lambda atoms: next(atom for atom in atoms if atom["atom_site_id"] == thr["atom_site_id"]).update(xyz_angstrom=[value + 1.0 for value in thr["xyz_angstrom"]]))
    expect_failure(lambda: derive_audit(repo_root, entries_override=changed), "THR245")
    record("target_control_state_substitution", "THR245 A-state coordinate substitution changes its exact control")

    changed = copy.deepcopy(entries)
    donor_label_28 = next(row["donor_label_seq"] for row in baseline["sidechain_state_census.json"]["rows"] if row["row_id"] == "2EWY:A:ARG28")
    map_row = next(row for row in changed["2EWY"]["schemes"]["A"] if row["label_seq"] == donor_label_28)
    map_row["auth_seq"] = "999"
    mutated = derive_audit(repo_root, entries_override=changed)
    row = next(row for row in mutated["sidechain_state_census.json"]["rows"] if row["row_id"] == "2EWY:A:ARG28")
    require(row["donor_auth_seq"] == "999" and row["mapping_status"] == "SEQUENCE_MAP_WHOLE_RESIDUE_UNOBSERVED" and row["deposited_states"]["whole_residue_unobserved"]["deposited_standard_heavy_record_count"] == 0, "sequence-map substitution not propagated")
    record("sequence_map_substitution", "author-map substitution propagates to an explicit whole-residue-unobserved, non-transferred state")

    changed = changed_entries("2EWY", lambda atoms: next(atom for atom in atoms if atom["atom_site_id"] == target_atom["atom_site_id"]).update(xyz_angstrom=[value + 2.0 for value in target_atom["xyz_angstrom"]]))
    mutated = derive_audit(repo_root, entries_override=changed)
    require(next(row for row in mutated["sidechain_state_census.json"]["rows"] if row["row_id"] == "2EWY:A:ARG28")["clearance"] == "DONOR_COVERAGE_ONLY_NO_CLEARANCE", "donor substitution promoted clearance")
    donor_cb = next(atom for atom in entries["2EWY"]["atoms"] if atom["group"] == "ATOM" and atom["auth_chain"] == "A" and atom["auth_seq"] == "28" and atom["atom"] == "CB" and not atom["altloc"])
    target_cb = next(atom for atom in entries["7D5B"]["atoms"] if atom["group"] == "ATOM" and atom["auth_chain"] == "A" and atom["auth_seq"] == "28" and atom["atom"] == "CB" and not atom["altloc"])
    transferred = copy.deepcopy(entries)
    next(atom for atom in transferred["7D5B"]["atoms"] if atom["atom_site_id"] == target_cb["atom_site_id"])["xyz_angstrom"] = list(donor_cb["xyz_angstrom"])
    transferred_derived = derive_audit(repo_root, entries_override=transferred)
    transferred_row = next(row for row in transferred_derived["sidechain_state_census.json"]["rows"] if row["row_id"] == "7D5B:A:ARG28")
    transferred_cb = next(atom for atom in transferred_row["deposited_states"]["blank"]["atoms"] if atom["atom"] == "CB")
    require(transferred_cb["xyz_angstrom"] == donor_cb["xyz_angstrom"] and transferred_cb["xyz_angstrom"] != target_cb["xyz_angstrom"] and not transferred_row["donor_to_target_coordinate_transfer"], "donor-to-target substitution was hidden or promoted")
    record("donor_coordinate_substitution", "donor and donor-to-target coordinate substitutions remain raw-state changes, never clearance or transfer authorization")

    semantic_cases = {
        "sidechain_row_omission": ("sidechain_state_census.json", "independently rederived sidechain_state_census.json drift"),
        "altloc_row_omission": ("altloc_state_census.json", "independently rederived altloc_state_census.json drift"),
        "water_row_omission": ("water_state_inventory.json", "independently rederived water_state_inventory.json drift"),
        "report_contradiction": ("BACE2_RAW_STATE_AUDIT.md", "independently rendered canonical report drift"),
        "no_action_counter_contradiction": ("run_manifest.json", "manifest complete identity/static document drift"),
        "gap_noninterference_contradiction": ("gap_noninterference.json", "independently rederived gap_noninterference.json drift"),
        "donor_clearance_contradiction": ("clearance_assessment.json", "independently rederived clearance_assessment.json drift"),
    }
    for name, (relative, expected_error) in semantic_cases.items():
        with tempfile.TemporaryDirectory(prefix=f"wave19-{name}-") as temporary:
            mutant = Path(temporary) / "dossier"
            shutil.copytree(dossier, mutant)
            path = mutant / relative
            if relative == "BACE2_RAW_STATE_AUDIT.md":
                path.write_text(path.read_text(encoding="utf-8") + "\nDocking succeeded and a donor was promoted.\n", encoding="utf-8")
            else:
                value = load(path)
                if name == "sidechain_row_omission":
                    value["rows"].pop(0); value["row_count"] = 247
                elif name == "altloc_row_omission":
                    value["rows"].pop(0); value["row_count"] = 464
                elif name == "water_row_omission":
                    value["waters"].pop(0); value["water_oxygen_record_count"] -= 1
                elif name == "no_action_counter_contradiction":
                    value["eligible_state_count"] = 1
                elif name == "gap_noninterference_contradiction":
                    value["certified_gap_count"] = 1
                elif name == "donor_clearance_contradiction":
                    value["chain_assessments"][1]["clearance"] = "ELIGIBLE"
                path.write_bytes(json_bytes(value))
            pin = rehash_mutant(mutant, relative)
            previous = OUTPUT_SHA256[relative]
            OUTPUT_SHA256[relative] = sha(path)
            try:
                verify_dossier(mutant, repo_root, expected_receipt_sha256=pin, execute_mutations=False, public_receipt_sha256=sha(dossier / "receipt.json"), check_public_integration=check_public_integration)
            except ValueError as exc:
                require(expected_error in str(exc), f"{name}: targeted error not detected: {exc}")
            else:
                raise ValueError(f"{name}: semantic mutation was not detected")
            finally:
                OUTPUT_SHA256[relative] = previous
        record(name, expected_error)

    with tempfile.TemporaryDirectory(prefix="wave19-raw-omission-") as temporary:
        missing_root = Path(temporary) / "checkout"
        expect_failure(lambda: read_entry(missing_root, "2EWY"), "2EWY.cif")
    record("raw_source_omission", "an actually missing required raw source fails closed")
    with tempfile.TemporaryDirectory(prefix="wave19-raw-drift-") as temporary:
        drift_root = Path(temporary) / "checkout"
        drift_path = raw_path(drift_root, "2EWY")
        drift_path.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(raw_path(repo_root, "2EWY"), drift_path)
        drift_path.write_bytes(drift_path.read_bytes() + b"\n# raw drift\n")
        expect_failure(lambda: read_entry(drift_root, "2EWY"), "2EWY: raw mmCIF hash drift")
    record("raw_source_drift", "raw source bytes are pinned independently of output receipts")

    with tempfile.TemporaryDirectory(prefix="wave19-stale-receipt-") as temporary:
        mutant = Path(temporary) / "dossier"; shutil.copytree(dossier, mutant)
        path = mutant / "receipt.json"; value = load(path); value["date"] = "2026-12-18"; path.write_bytes(json_bytes(value))
        expect_failure(lambda: verify_dossier(mutant, repo_root, expected_receipt_sha256=sha(path), execute_mutations=False), "stale receipt wave/date/identity/status drift")
    record("stale_receipt", "stale receipt identity is rejected before scientific acceptance")
    with tempfile.TemporaryDirectory(prefix="wave19-cap-receipt-") as temporary:
        mutant = Path(temporary) / "dossier"; shutil.copytree(dossier, mutant)
        path = mutant / "receipt.json"; value = load(path); value["model_accounting"]["remaining_global_cap"] = 0; path.write_bytes(json_bytes(value))
        expect_failure(lambda: verify_dossier(mutant, repo_root, expected_receipt_sha256=sha(path), execute_mutations=False), "receipt count/cap/claim accounting drift")
    record("receipt_model_cap_contradiction", "receipt cannot claim zero remaining model slots")

    with tempfile.TemporaryDirectory(prefix="wave19-duplicate-json-") as temporary:
        path = Path(temporary) / "duplicate.json"; path.write_text('{"schema":"x","schema":"y"}\n', encoding="utf-8")
        expect_failure(lambda: load(path), "duplicate JSON key")
    record("duplicate_JSON_key", "strict JSON rejects duplicate keys")
    with tempfile.TemporaryDirectory(prefix="wave19-nonfinite-json-") as temporary:
        path = Path(temporary) / "nonfinite.json"; path.write_text('{"value":NaN}\n', encoding="utf-8")
        expect_failure(lambda: load(path), "nonfinite JSON constant")
        path.write_text('{"value":1e999}\n', encoding="utf-8")
        expect_failure(lambda: load(path), "nonfinite JSON number")
    record("nonfinite_JSON_constant", "strict JSON rejects NaN/Infinity constants and overflow numbers")
    with tempfile.TemporaryDirectory(prefix="wave19-truncated-") as temporary:
        mutant = Path(temporary) / "dossier"; shutil.copytree(dossier, mutant)
        path = mutant / "sidechain_state_census.json"; path.write_bytes(path.read_bytes()[:100])
        expect_failure(lambda: verify_dossier(mutant, repo_root, expected_receipt_sha256=sha(dossier / "receipt.json"), execute_mutations=False), "hash-drift output")
    record("truncated_output", "truncation is caught by receipt byte/hash pins")
    with tempfile.TemporaryDirectory(prefix="wave19-unexpected-") as temporary:
        mutant = Path(temporary) / "dossier"; shutil.copytree(dossier, mutant)
        (mutant / "unexpected.json").write_text("{}\n", encoding="utf-8")
        expect_failure(lambda: verify_dossier(mutant, repo_root, expected_receipt_sha256=sha(dossier / "receipt.json"), execute_mutations=False), "canonical output inventory")
    record("unexpected_output_file", "unexpected files invalidate exact dossier inventory")

    parser_text = """data_demo
loop_
_demo.a
_demo.b
1 'two words'

# legal separator, not loop termination
2
wrapped
3 \"wrapped
quoted\"
loop_
_demo.a
_demo.b
;multi
line
;
\"quoted value\"
"""
    parser_rows = cif_rows(parser_text, "demo")
    require(parser_rows == [{"a": "1", "b": "two words"}, {"a": "2", "b": "wrapped"}, {"a": "3", "b": "wrapped\nquoted"}, {"a": "multi\nline", "b": "quoted value"}], "CIF blank/comment/wrapped/quoted/multiple-loop parsing drift")
    with tempfile.TemporaryDirectory(prefix="wave19-raw-text-separators-") as temporary:
        raw_root = Path(temporary) / "checkout"
        raw_file = raw_path(raw_root, "7D5B"); raw_file.parent.mkdir(parents=True, exist_ok=True)
        original_text = raw_path(repo_root, "7D5B").read_text(encoding="utf-8")
        atom_line = next(line for line in original_text.splitlines() if line.startswith("HETATM " + helper_water["atom_site_id"] + " "))
        modified_text = original_text.replace(atom_line, "# embedded comment\n\n" + atom_line, 1)
        require(modified_text != original_text and "# embedded comment\n\n" + atom_line in modified_text, "raw separator mutation did not change source text")
        raw_file.write_text(modified_text, encoding="utf-8")
        parsed = read_entry(raw_root, "7D5B", expected_raw_sha256=sha(raw_file))
        require(parsed["atoms"] == entries["7D5B"]["atoms"], "raw-byte separators changed parsed atom semantics")
    record("raw_text_separator_and_multiline", "blank/comment-separated wrapped, quoted, multiline and repeated loops parse exactly; raw-byte separators preserve atoms")
    expect_failure(lambda: cif_rows("loop_\n_demo.a\n_demo.b\n1\n", "demo"), "incomplete trailing mmCIF demo row")
    record("raw_text_trailing_partial", "a trailing partial CIF row is rejected at loop termination")

    with tempfile.TemporaryDirectory(prefix="wave19-raw-byte-water-deletion-") as temporary:
        raw_root = Path(temporary) / "checkout"
        raw_file = raw_path(raw_root, "7D5B"); raw_file.parent.mkdir(parents=True, exist_ok=True)
        original_text = raw_path(repo_root, "7D5B").read_text(encoding="utf-8")
        atom_line = next(line for line in original_text.splitlines() if line.startswith("HETATM " + helper_water["atom_site_id"] + " "))
        raw_file.write_text(original_text.replace(atom_line + "\n", "", 1), encoding="utf-8")
        parsed = read_entry(raw_root, "7D5B", expected_raw_sha256=sha(raw_file))
        parsed["path"] = entries["7D5B"]["path"]
        changed = copy.deepcopy(entries); changed["7D5B"] = parsed
        expect_failure(lambda: derive_audit(repo_root, entries_override=changed), "per-chain water count drift")
    record("raw_byte_water_deletion", "raw-byte water deletion reaches CIF parsing and fails independent per-chain count verification")

    receipt_cases = [
        ("receipt_wave_identity_contradiction", "wave", 18, "stale receipt wave/date/identity/status drift"),
        ("receipt_base_commit_contradiction", "base_commit", "0" * 40, "stale receipt wave/date/identity/status drift"),
        ("receipt_branch_contradiction", "branch", "wrong-branch", "stale receipt wave/date/identity/status drift"),
        ("receipt_raw_tree_contradiction", "raw_trees", {}, "receipt raw tree drift"),
        ("receipt_historical_preservation_contradiction", "historical_preservation", {}, "receipt historical preservation drift"),
        ("receipt_native_coordinate_contradiction", "native_coordinate_sha256", "0" * 64, "receipt native-coordinate digest drift"),
    ]
    for name, field, replacement, error in receipt_cases:
        with tempfile.TemporaryDirectory(prefix=f"wave19-{name}-") as temporary:
            mutant = Path(temporary) / "dossier"; shutil.copytree(dossier, mutant)
            path = mutant / "receipt.json"; value = load(path); value[field] = replacement; path.write_bytes(json_bytes(value))
            verify_rehashed_mutant(mutant, "receipt.json", error, receipt_only=True)
        record(name, error)

    manifest_cases = [
        ("manifest_wave_identity_contradiction", "wave", 18),
        ("manifest_date_identity_contradiction", "date", "2026-12-18"),
        ("manifest_base_commit_contradiction", "base_commit", "0" * 40),
        ("manifest_branch_contradiction", "branch", "wrong-branch"),
        ("manifest_raw_tree_contradiction", "raw_trees", {}),
        ("manifest_historical_preservation_contradiction", "historical_preservation", {}),
        ("manifest_noninterference_contradiction", "noninterference", False),
    ]
    for name, field, replacement in manifest_cases:
        with tempfile.TemporaryDirectory(prefix=f"wave19-{name}-") as temporary:
            mutant = Path(temporary) / "dossier"; shutil.copytree(dossier, mutant)
            path = mutant / "run_manifest.json"; value = load(path)
            if field == "noninterference":
                value["historical_preservation"]["noninterference"] = replacement
            else:
                value[field] = replacement
            path.write_bytes(json_bytes(value))
            verify_rehashed_mutant(mutant, "run_manifest.json", "manifest complete identity/static document drift")
        record(name, "manifest complete identity/static document drift")

    evidence_mutations = [
        (lambda value: value["cases"][0].update(detected=False, evidence=""), "mutation case evidence/detection schema drift"),
        (lambda value: value.update(required_mutation_coverage=[]), "mutation required coverage drift"),
        (lambda value: value.update(raw_sources_modified=True, historical_artifacts_modified=True), "mutation preservation flags drift"),
        (lambda value: value.update(baseline_verification_ok=False), "mutation baseline/count/pass flags drift"),
    ]
    for change, error in evidence_mutations:
        with tempfile.TemporaryDirectory(prefix="wave19-mutation-evidence-") as temporary:
            mutant = Path(temporary) / "dossier"; shutil.copytree(dossier, mutant)
            path = mutant / "verification" / "mutation_results.json"; value = load(path); change(value); path.write_bytes(json_bytes(value))
            verify_rehashed_mutant(mutant, "verification/mutation_results.json", error)
    record("mutation_evidence_contradiction", "default strict validation rejects fabricated evidence, coverage, baseline and preservation flags after rehashing")

    require([row["case"] for row in cases] == list(MUTATION_CASES), f"mutation order/scope drift ({len(cases)} cases): {[row['case'] for row in cases]}")
    result = {"schema": SCHEMAS["verification/mutation_results.json"], "baseline_verification_ok": True, "case_count": len(MUTATION_CASES), "passed_count": len(MUTATION_CASES), "all_passed": True, "cases": cases, "required_mutation_coverage": list(MUTATION_CASES), "temporary_mutated_dossiers_retained": False, "raw_sources_modified": False, "historical_artifacts_modified": False}
    validate_mutation_document(result)
    return result


MUTATION_RECORD_KEYS = {"schema", "baseline_verification_ok", "case_count", "passed_count", "all_passed", "cases", "required_mutation_coverage", "temporary_mutated_dossiers_retained", "raw_sources_modified", "historical_artifacts_modified"}
MUTATION_CASE_KEYS = {"case", "detected", "evidence", "passed"}


def validate_mutation_document(mutations: dict[str, Any]) -> None:
    require(set(mutations) == MUTATION_RECORD_KEYS, "mutation record top-level schema drift")
    count = len(MUTATION_CASES)
    require(mutations["schema"] == SCHEMAS["verification/mutation_results.json"], "mutation record schema drift")
    require(mutations["baseline_verification_ok"] is True and mutations["case_count"] == mutations["passed_count"] == count and mutations["all_passed"] is True, "mutation baseline/count/pass flags drift")
    require(mutations["required_mutation_coverage"] == list(MUTATION_CASES), "mutation required coverage drift")
    require(mutations["temporary_mutated_dossiers_retained"] is False and mutations["raw_sources_modified"] is False and mutations["historical_artifacts_modified"] is False, "mutation preservation flags drift")
    require([row["case"] for row in mutations["cases"]] == list(MUTATION_CASES), "mutation case names/order drift")
    for row in mutations["cases"]:
        require(set(row) == MUTATION_CASE_KEYS and row["detected"] is True and row["passed"] is True and isinstance(row["evidence"], str) and bool(row["evidence"].strip()), "mutation case evidence/detection schema drift")


def verify_dossier(dossier: Path = DEFAULT_DOSSIER, repo_root: Path = REPO_ROOT, expected_receipt_sha256: str | None = None, *, execute_mutations: bool = False, public_receipt_sha256: str | None = None, check_public_integration: bool = True) -> dict[str, Any]:
    dossier, repo_root = dossier.resolve(), repo_root.resolve()
    require(expected_receipt_sha256 is not None and valid_hash(expected_receipt_sha256), "expected receipt SHA-256 must be 64 lowercase hexadecimal characters")
    receipt_path = dossier / "receipt.json"
    receipt_sha = sha(receipt_path)
    require(receipt_sha == expected_receipt_sha256, "receipt SHA-256 mismatch")
    receipt = load(receipt_path)
    validate_receipt_identity(receipt)
    validate_receipt_accounting(receipt)
    actual = {path.relative_to(dossier).as_posix() for path in dossier.rglob("*") if path.is_file() and path != receipt_path}
    require(actual == GENERATED_FILES == set(OUTPUT_SHA256), "verifier-owned canonical output inventory/pin drift")
    require(receipt["expected_file_inventory"] == sorted(actual) and set(receipt["outputs"]) == actual, "receipt canonical inventory drift")
    for relative in sorted(actual):
        path = dossier / relative
        require(path.is_file() and path.stat().st_size > 0 and receipt["outputs"][relative] == meta(path), f"missing/empty/hash-drift output: {relative}")
        require(sha(path) == OUTPUT_SHA256[relative], f"independent canonical output pin mismatch: {relative}")
    require(set(receipt["analysis_sources"]) == SOURCE_SCRIPTS, "analysis source inventory drift")
    for relative, digest in receipt["analysis_sources"].items():
        require(valid_hash(digest) and sha(repo_root / relative) == digest, f"analysis source hash drift: {relative}")
    for relative in sorted(actual):
        if relative.endswith(".json") or relative.endswith(".log"):
            value = load(dossier / relative)
            require(isinstance(value, dict) and value.get("schema") == SCHEMAS[relative], f"schema drift: {relative}")
    if check_public_integration:
        validate_public_integration(repo_root, public_receipt_sha256 or expected_receipt_sha256)
    with offline_network_guard():
        derived = derive_audit(repo_root)
        require(receipt["historical_preservation"] == derived["gap_noninterference.json"], "receipt historical preservation drift")
        require(receipt["raw_trees"] == derived["source_provenance.json"]["raw_trees"], "receipt raw tree drift")
        require(receipt["native_coordinate_sha256"] == NATIVE_COORDINATE_SHA256, "receipt native-coordinate digest drift")
        require(load(dossier / "run_manifest.json") == expected_manifest_document(derived), "manifest complete identity/static document drift")
        for relative in ("source_provenance.json", "blocker_register.json", "sidechain_state_census.json", "altloc_state_census.json", "water_state_inventory.json", "target_state_coherence.json", "gap_noninterference.json", "clearance_assessment.json"):
            stored_derived = load(dossier / relative)
            if stored_derived != derived[relative]:
                differing = [key for key in stored_derived if stored_derived[key] != derived[relative].get(key)]
                detail = differing[:3]
                if relative == "source_provenance.json" and "structures" in differing:
                    detail = [pdb for pdb in stored_derived["structures"] if stored_derived["structures"][pdb] != derived[relative]["structures"].get(pdb)]
                    if detail:
                        pdb = detail[0]
                        detail = [f"{pdb}:{key}" for key in stored_derived["structures"][pdb] if stored_derived["structures"][pdb][key] != derived[relative]["structures"][pdb].get(key)]
                        if detail and detail[0].endswith(":entity_mappings"):
                            detail = [f"{pdb}:entity_mappings:{key}" for key in stored_derived["structures"][pdb]["entity_mappings"] if stored_derived["structures"][pdb]["entity_mappings"][key] != derived[relative]["structures"][pdb]["entity_mappings"].get(key)]
                            if detail and detail[0].endswith(":1"):
                                left = stored_derived["structures"][pdb]["entity_mappings"]["1"]
                                right = derived[relative]["structures"][pdb]["entity_mappings"]["1"]
                                detail = [f"{pdb}:entity_mappings:1:{key}" for key in left if left[key] != right.get(key)]
                raise ValueError(f"independently rederived {relative} drift: {detail[:3]}")
        fresh_verification = verification_summary(derived)
        require(load(dossier / "verification" / "independent_verification.json") == fresh_verification, "independent verification output drift")
        require((dossier / "BACE2_RAW_STATE_AUDIT.md").read_text(encoding="utf-8") == report_text(derived), "independently rendered canonical report drift")
        require(load(dossier / "provenance" / "commands.json") == expected_provenance_documents()["provenance/commands.json"], "commands provenance drift")
        require(load(dossier / "provenance" / "environment.json") == expected_provenance_documents()["provenance/environment.json"], "environment provenance drift")
        require(load(dossier / "provenance" / "scientific-driver-execution.log") == expected_provenance_documents()["provenance/scientific-driver-execution.log"], "scientific log drift")
    no_actions = load(dossier / "raw_outputs" / "no_actions.json")
    require(no_actions == {"schema": SCHEMAS["raw_outputs/no_actions.json"], **no_action_fields(), "model_accounting": {"consumed_total": 10, "global_model_cap": 30, "remaining_global_cap": 20, "new_wave19_models": 0}, "acceptance": redocking_gates()}, "raw no-action counters drift")
    mutations = load(dossier / "verification" / "mutation_results.json")
    validate_mutation_document(mutations)
    if execute_mutations:
        fresh_mutations = run_mutation_tests(repo_root, dossier)
        require(fresh_mutations == mutations, "fresh mutation harness output drift")
    water = derived["water_state_inventory.json"]
    return {
        "ok": True, "receipt_sha256": receipt_sha, "status": STATUS, "network_mode": "offline", "network_fetch_performed": False,
        "repo_root": str(repo_root), "dossier_root": str(dossier), "experimental_entries_reparsed": 19,
        "bace2_receptor_chains": 31, "scope_chains": 32, "residue_census_chains": 31, "sidechain_rows": 248, "altloc_rows": 465,
        "water_oxygens": water["water_oxygen_record_count"], "scope_water_oxygens": water["declared_scope_water_oxygen_count"],
        "helper_control_waters": 180, "water_identity_sha256": water["water_identity_sha256"], "per_chain_water_counts": water["expected_water_chain_counts"],
        "target_positive_waters": 355, "target_full_waters": 342, "target_partial_waters": 13, "target_displaced_full_waters": 12,
        "uniform_altloc_heavy_atoms": {"A": 117, "B": 117}, "canonical_files_verified": len(actual) + 1,
        "mutation_cases_documented": len(MUTATION_CASES), "mutation_cases_executed": len(MUTATION_CASES) if execute_mutations else 0,
        "scoped_wave12_blockers": 12, "full_wave13_blockers": 19, "wave18_certified_gaps": 0,
        "models_consumed_total": 10, "model_cap": 30, "models_remaining": 20, "eligible_states": 0,
        "docking_runs": 0, "candidate_promotions": 0, "next_modeling_scope": "not_authorized",
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dossier", type=Path, default=DEFAULT_DOSSIER)
    parser.add_argument("--repo-root", type=Path, default=REPO_ROOT)
    parser.add_argument("--offline", action="store_true", required=True)
    parser.add_argument("--receipt-sha256", required=True)
    parser.add_argument("--mutation-tests", action="store_true")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()
    result = verify_dossier(args.dossier, args.repo_root, args.receipt_sha256, execute_mutations=args.mutation_tests)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
