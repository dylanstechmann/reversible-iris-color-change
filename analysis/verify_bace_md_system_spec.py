#!/usr/bin/env python3
"""Standalone stdlib-only verifier for the Wave 31 BACE MD system specification dossier.

Does not import the generator. Requires an external --manifest-sha256 pin except
when running --self-test.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import shutil
import sys
import tempfile
from pathlib import Path
from typing import Any

if __package__:
    from .wave_common import offline_guard, safe_relative_path
else:
    from wave_common import offline_guard, safe_relative_path


SPEC_SCHEMA_ID = "reversible-iris-color-change/bace-md-system-spec/1"
MAPS_SCHEMA_ID = "reversible-iris-color-change/bace-md-residue-maps/1"
PROTONATION_SCHEMA_ID = "reversible-iris-color-change/bace-md-protonation-audit/1"
MANIFEST_SCHEMA_ID = "reversible-iris-color-change/bace-md-system-spec-manifest/1"

default_dossier_rel = "analysis/bace-wave31-md-system-spec-run-2026-12-28"
expected_manifest_sha256 = "14963a4174703686d0731654268fdaa1368e9ad5d7518709d3d739df7179468a"
wave29_receipt_sha256 = "f55eab20d4a4b15e71e9671fc2d59acf5d5ea086c44291a04f2a26bae6d823ae"
wave30_preflight_sha256 = "17d7b85d38436f687bce5a9245ac3df8eb707df17b9b95c92645b405c74fba26"

HEX64_RE = re.compile(r"^[0-9a-f]{64}$")
ABS_PATH_RE = re.compile(r"(?:^|[\s\"'])(?:/(?:workspace|home|tmp|Users|var|etc|content)/|[A-Za-z]:\\)")
FORBIDDEN_EXTS = frozenset({".pdb", ".cif", ".sdf", ".pdbqt", ".pqr", ".dcd", ".xtc", ".zip"})
FORBIDDEN_COORD_KEYS = frozenset({"xyz", "coords", "coordinates", "atom_coords", "atom_coordinates", "pdb2pqr_xyz"})
REQUIRED_FILES = frozenset({
    "system_spec.json",
    "residue_maps.json",
    "protonation_audit.json",
    "report.md",
    "spec_manifest.json",
})
REQUIRED_REPORT_PHRASES = (
    "Distance contacts are not H-bond validation.",
    "gpu_launch_allowed=false",
    "owner_reviewed=false",
    "native_gate_cleared=false",
    "candidate_promotion_allowed=false",
    "https://www.rcsb.org/structure/7D2V",
    "https://www.rcsb.org/structure/7D5B",
    "https://www.uniprot.org/uniprotkb/P56817",
    "https://www.uniprot.org/uniprotkb/Q9Y5Z0",
)
MAX_FILE_BYTES = 2 * 1024 * 1024
EXPECTED_INPUT_ROLES = frozenset({
    "wave29_receipt",
    "wave30_preflight",
    "bace1_deposit",
    "bace2_deposit",
    "bace1_native_ligand_sdf",
    "bace2_native_ligand_sdf",
    "wave28_aa_pdb2pqr_log",
})
EXPECTED_GAP_OPTION_IDS = frozenset({
    "option_a_neutral_capped_deposited_segments",
    "option_b_segregated_loop_modeled_full_construct",
})
EXPECTED_HETEROATOM_POLICIES = {
    "7D2V": {
        ("IOD", 501): "strip_replace_with_bulk_0_15M_NaCl",
        ("IOD", 502): "strip_replace_with_bulk_0_15M_NaCl",
        ("IOD", 503): "strip_replace_with_bulk_0_15M_NaCl",
        ("GOL", 504): "strip_replace_with_bulk_0_15M_NaCl",
        ("GOL", 505): "strip_replace_with_bulk_0_15M_NaCl",
    },
    "7D5B": {
        ("EDO", 403): "strip_and_verify_pocket_hydration",
        ("CL", 402): "strip_replace_with_bulk_0_15M_NaCl",
        ("NA", 404): "strip_default_with_retention_sensitivity_option",
    },
}
EXPECTED_PROPKA_CONDITIONS = {
    "waters": "stripped_all",
    "non_66f_heteroatoms": "stripped_all",
    "chains": "chain_A_only_except_AA_apo_and_holo_controls_include_chain_D",
    "altlocs": "background_altlocs_forced_to_A_7D5B_varied_ILE134_THR245",
    "interpretation": "static_structure_propka_diagnostic_not_experimental_pka_or_free_energy",
}
EXPECTED_PROPKA_DYAD = {"7D2V": [32, 228], "7D5B": [48, 241]}
EXPECTED_PROPKA_BBN = {
    "7D2V": ["A:SER169"],
    "7D5B": ["A:ASN183", "A:GLU330", "A:THR288"],
}
EXPECTED_PROPKA_CONDITIONS_SET = (
    {("7D2V", "A", holo, False) for holo in (False, True)}
    | {("7D5B", state, holo, False) for state in ("AA", "AB", "BA", "BB") for holo in (False, True)}
    | {("7D5B", "AA", holo, True) for holo in (False, True)}
)
EXPECTED_PRIORITY_MICROSTATES = {
    "D1_ASH__D2_ASP__66F_0",
    "D1_ASP__D2_ASH__66F_0",
    "D1_ASP__D2_ASP__66F_plus1",
}
EXPECTED_ARCHIVAL_MICROSTATE = "D1_ASP__D2_ASP__66F_0"
DEFAULT_FLAG_FALSE = (
    "owner_reviewed",
    "gpu_launch_allowed",
    "native_gate_cleared",
    "candidate_promotion_allowed",
    "clinical_claim",
    "animal_ready",
    "wet_lab_ready",
)


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def canonical_json_bytes(obj: Any) -> bytes:
    return (json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=True, allow_nan=False) + "\n").encode("ascii")


def _unique_pairs(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for key, val in pairs:
        if key in out:
            raise ValueError(f"duplicate JSON key: {key!r}")
        out[key] = val
    return out


def parse_strict_json(data: bytes) -> Any:
    def _bad_const(tok: str) -> Any:
        raise ValueError(f"non-finite JSON constant rejected: {tok!r}")

    return json.loads(
        data.decode("ascii"),
        object_pairs_hook=_unique_pairs,
        parse_constant=_bad_const,
    )


def _dict_list(value: Any) -> list[dict[str, Any]] | None:
    if isinstance(value, list) and all(isinstance(item, dict) for item in value):
        return value
    return None


def _is_int(value: Any) -> bool:
    return isinstance(value, int) and not isinstance(value, bool)


def _is_number(value: Any) -> bool:
    return (
        isinstance(value, (int, float))
        and not isinstance(value, bool)
        and math.isfinite(float(value))
    )


def _is_hex_sha256(value: Any) -> bool:
    return isinstance(value, str) and HEX64_RE.fullmatch(value) is not None


def _archive_path(root: Path, rel: str) -> Path:
    resolved = safe_relative_path(root, rel, label="wave31 verified path")
    if resolved != root.resolve() / rel:
        raise ValueError(f"{rel}: symlinked path rejected")
    return resolved


def _read_bounded(root: Path, rel: str, limit: int = MAX_FILE_BYTES) -> bytes:
    path = _archive_path(root, rel)
    if not path.is_file():
        raise ValueError(f"{rel}: expected regular file")
    with path.open("rb") as handle:
        data = handle.read(limit + 1)
    if len(data) > limit:
        raise ValueError(f"{rel}: exceeds byte limit {limit}")
    return data


def _scan_forbidden_content(node: Any, path_label: str, errors: list[str]) -> None:
    if isinstance(node, dict):
        for key, val in node.items():
            if str(key).lower() in FORBIDDEN_COORD_KEYS:
                errors.append(f"COORDINATE_KEY_FORBIDDEN:{path_label}/{key}")
            _scan_forbidden_content(val, f"{path_label}/{key}", errors)
    elif isinstance(node, list):
        for idx, item in enumerate(node):
            _scan_forbidden_content(item, f"{path_label}/{idx}", errors)
    elif isinstance(node, str):
        if ABS_PATH_RE.search(node):
            errors.append(f"ABSOLUTE_PATH_FORBIDDEN:{path_label}")


def verify_dossier(
    repo_root: Path,
    dossier_dir: Path,
    manifest_sha256: str,
) -> dict[str, Any]:
    errors: list[str] = []
    if not isinstance(manifest_sha256, str) or not HEX64_RE.fullmatch(manifest_sha256):
        return {"ok": False, "error_codes": ["INVALID_MANIFEST_PIN_FORMAT"]}

    if dossier_dir.is_symlink():
        return {"ok": False, "error_codes": ["DOSSIER_SYMLINK_FORBIDDEN"]}
    repo = repo_root.resolve()
    dossier = dossier_dir.resolve()
    if not dossier.is_dir():
        return {"ok": False, "error_codes": ["DOSSIER_MISSING"]}

    # Inventory and forbidden-extension check
    entries = list(dossier.iterdir())
    names = {e.name for e in entries}
    for entry in entries:
        if entry.is_symlink():
            errors.append(f"SYMLINK_IN_DOSSIER:{entry.name}")
        if entry.suffix.lower() in FORBIDDEN_EXTS:
            errors.append(f"FORBIDDEN_EXTENSION:{entry.name}")
    if names != REQUIRED_FILES:
        errors.append("DOSSIER_INVENTORY_MISMATCH")

    # Read and verify manifest pin
    try:
        manifest_bytes = _read_bounded(dossier, "spec_manifest.json", 64 * 1024)
    except ValueError as exc:
        return {"ok": False, "error_codes": [f"MANIFEST_READ_ERROR:{exc}"]}

    actual_manifest_sha = sha256_bytes(manifest_bytes)
    if actual_manifest_sha != manifest_sha256:
        errors.append("MANIFEST_SHA256_MISMATCH")
        return {"ok": False, "manifest_sha256": actual_manifest_sha, "error_codes": sorted(set(errors))}
    if not manifest_bytes.endswith(b"\n"):
        errors.append("MANIFEST_NO_TRAILING_NEWLINE")

    try:
        manifest = parse_strict_json(manifest_bytes)
    except (UnicodeDecodeError, ValueError) as exc:
        errors.append(f"MANIFEST_PARSE_ERROR:{exc}")
        return {"ok": False, "manifest_sha256": actual_manifest_sha, "error_codes": sorted(set(errors))}

    if not isinstance(manifest, dict):
        errors.append("MANIFEST_PARSE_ERROR:expected_object")
        return {"ok": False, "manifest_sha256": actual_manifest_sha, "error_codes": sorted(set(errors))}

    if manifest.get("schema") != MANIFEST_SCHEMA_ID or manifest.get("wave") != 31:
        errors.append("MANIFEST_SCHEMA_MISMATCH")
    required_paths = manifest.get("required_paths")
    if not (
        isinstance(required_paths, list)
        and all(isinstance(p, str) for p in required_paths)
        and len(required_paths) == len(REQUIRED_FILES)
        and set(required_paths) == REQUIRED_FILES
    ):
        errors.append("MANIFEST_REQUIRED_PATHS_MISMATCH")

    for flag in DEFAULT_FLAG_FALSE:
        if manifest.get(flag) is not False:
            errors.append(f"MANIFEST_FLAG_NOT_FALSE:{flag}")
    if manifest.get("in_silico_only") is not True:
        errors.append("MANIFEST_IN_SILICO_NOT_TRUE")

    # Verify generator and pinned inputs in repo
    gen = manifest.get("generator")
    if not (
        isinstance(gen, dict)
        and isinstance(gen.get("path"), str)
        and _is_int(gen.get("bytes"))
        and gen["bytes"] >= 0
        and _is_hex_sha256(gen.get("sha256"))
    ):
        errors.append("GENERATOR_READ_OR_PIN_ERROR")
    else:
        try:
            gen_bytes = _read_bounded(repo, gen["path"], gen["bytes"])
            if len(gen_bytes) != gen["bytes"] or sha256_bytes(gen_bytes) != gen["sha256"]:
                errors.append("GENERATOR_HASH_MISMATCH")
        except (TypeError, ValueError):
            errors.append("GENERATOR_READ_OR_PIN_ERROR")

    inputs = _dict_list(manifest.get("inputs"))
    if inputs is None or len(inputs) != 7:
        errors.append("INPUT_PIN_COUNT_MISMATCH")
    input_by_role: dict[str, dict[str, Any]] = {}
    for pin in inputs or ():
        role = pin.get("role")
        if not (
            isinstance(role, str)
            and isinstance(pin.get("path"), str)
            and _is_int(pin.get("bytes"))
            and pin["bytes"] >= 0
            and _is_hex_sha256(pin.get("sha256"))
        ):
            errors.append(f"INPUT_READ_ERROR:{role}")
            continue
        if role in input_by_role:
            errors.append(f"INPUT_DUPLICATE_ROLE:{role}")
            continue
        input_by_role[role] = pin
        try:
            raw = _read_bounded(repo, pin["path"], pin["bytes"])
            if len(raw) != pin["bytes"] or sha256_bytes(raw) != pin["sha256"]:
                errors.append(f"INPUT_HASH_MISMATCH:{role}")
        except (TypeError, ValueError):
            errors.append(f"INPUT_READ_ERROR:{role}")

    if set(input_by_role) != EXPECTED_INPUT_ROLES:
        errors.append("INPUT_ROLE_SET_MISMATCH")
    if input_by_role.get("wave29_receipt", {}).get("sha256") != wave29_receipt_sha256:
        errors.append("WAVE29_RECEIPT_PIN_MISMATCH")
    if input_by_role.get("wave30_preflight", {}).get("sha256") != wave30_preflight_sha256:
        errors.append("WAVE30_PREFLIGHT_PIN_MISMATCH")

    # Verify all 4 output hashes and parse them strictly
    outputs_raw: dict[str, bytes] = {}
    output_pins = _dict_list(manifest.get("outputs"))
    if output_pins is None:
        errors.append("OUTPUT_PIN_SET_MISMATCH")
        output_pins = []
    else:
        output_paths = [p.get("path") for p in output_pins]
        if (
            not all(isinstance(p, str) for p in output_paths)
            or len(output_paths) != len(set(output_paths))
            or set(output_paths) != (REQUIRED_FILES - {"spec_manifest.json"})
        ):
            errors.append("OUTPUT_PIN_SET_MISMATCH")
    for pin in output_pins:
        name = pin.get("path")
        if not (
            isinstance(name, str)
            and _is_int(pin.get("bytes"))
            and pin["bytes"] >= 0
            and _is_hex_sha256(pin.get("sha256"))
        ):
            errors.append(f"OUTPUT_READ_ERROR:{name}")
            continue
        try:
            blob = _read_bounded(dossier, name, pin["bytes"])
            if len(blob) != pin["bytes"] or sha256_bytes(blob) != pin["sha256"]:
                errors.append(f"OUTPUT_HASH_MISMATCH:{name}")
            if not blob.endswith(b"\n"):
                errors.append(f"OUTPUT_NO_TRAILING_NEWLINE:{name}")
            outputs_raw[name] = blob
        except (TypeError, ValueError):
            errors.append(f"OUTPUT_READ_ERROR:{name}")

    parsed: dict[str, Any] = {}
    for name in ("system_spec.json", "residue_maps.json", "protonation_audit.json"):
        blob = outputs_raw.get(name)
        if blob is None:
            continue
        try:
            parsed[name] = parse_strict_json(blob)
            _scan_forbidden_content(parsed[name], name, errors)
        except (UnicodeDecodeError, ValueError) as exc:
            errors.append(f"JSON_PARSE_ERROR:{name}:{exc}")

    # Report check
    report_blob = outputs_raw.get("report.md")
    if report_blob is not None:
        try:
            report_text = report_blob.decode("ascii")
            for phrase in REQUIRED_REPORT_PHRASES:
                if phrase not in report_text:
                    errors.append(f"REPORT_MISSING_PHRASE:{phrase[:32]}")
            if ABS_PATH_RE.search(report_text):
                errors.append("REPORT_ABSOLUTE_PATH_FORBIDDEN")
        except UnicodeDecodeError:
            errors.append("REPORT_NOT_ASCII")

    spec = parsed.get("system_spec.json")
    rmaps = parsed.get("residue_maps.json")
    prot = parsed.get("protonation_audit.json")
    if not (isinstance(spec, dict) and isinstance(rmaps, dict) and isinstance(prot, dict)):
        return {"ok": False, "manifest_sha256": actual_manifest_sha, "error_codes": sorted(set(errors))}

    # Semantic verification: system_spec.json
    if spec.get("schema") != SPEC_SCHEMA_ID or spec.get("wave") != 31:
        errors.append("SPEC_SCHEMA_MISMATCH")
    if spec.get("review_status") != "draft_pending_owner_review":
        errors.append("SPEC_REVIEW_STATUS_MISMATCH")
    for flag in DEFAULT_FLAG_FALSE:
        if spec.get(flag) is not False:
            errors.append(f"SPEC_FLAG_NOT_FALSE:{flag}")
    if spec.get("in_silico_only") is not True:
        errors.append("SPEC_IN_SILICO_NOT_TRUE")
    if spec.get("execution") != {
        "colab_jobs_launched": 0,
        "compute_units_consumed": 0,
        "trajectories_generated": 0,
        "coordinates_written": 0,
    }:
        errors.append("SPEC_EXECUTION_COUNTS_NONZERO")
    seg_pol = spec.get("coordinate_segregation_policy")
    if not isinstance(seg_pol, dict):
        seg_pol = {}
    if (
        seg_pol.get("deposited_coordinates_immutable") is not True
        or seg_pol.get("new_coordinates_written_in_wave31") is not False
        or seg_pol.get("new_structures_written_in_wave31") is not False
    ):
        errors.append("COORDINATE_SEGREGATION_POLICY_VIOLATION")
    upstream = spec.get("upstream_pins")
    if not isinstance(upstream, dict):
        upstream = {}
    if (
        upstream.get("wave29_receipt_sha256") != wave29_receipt_sha256
        or upstream.get("wave30_preflight_sha256") != wave30_preflight_sha256
        or upstream.get("structural_blocker_count") != 19
        or upstream.get("receptor_state_status") != "PREPARATION_BLOCKED"
    ):
        errors.append("UPSTREAM_CONTROL_DRIFT")
    blocking_reasons = spec.get("blocking_reasons")
    if not (
        isinstance(blocking_reasons, list)
        and all(isinstance(reason, str) for reason in blocking_reasons)
        and "OWNER_REVIEW_PENDING" in blocking_reasons
    ):
        errors.append("MISSING_OWNER_REVIEW_BLOCKER")
    gap_options = _dict_list(spec.get("gap_and_termini_policy_options"))
    gap_option_ids_valid = gap_options is not None and all(
        isinstance(opt.get("option_id"), str) for opt in gap_options
    )
    if (
        not gap_option_ids_valid
        or len(gap_options) != 2
        or {opt["option_id"] for opt in gap_options} != EXPECTED_GAP_OPTION_IDS
        or any(opt.get("requires_owner_selection") is not True for opt in gap_options)
    ):
        errors.append("GAP_OPTIONS_INCOMPLETE")
    if gap_options is None or any(opt.get("selected") is not False for opt in gap_options):
        errors.append("GAP_OPTION_PREMATURELY_SELECTED")

    # Cross-check targets between system_spec.json and residue_maps.json
    if rmaps.get("schema") != MAPS_SCHEMA_ID or rmaps.get("wave") != 31:
        errors.append("RESIDUE_MAPS_SCHEMA_MISMATCH")

    spec_targets: dict[str, dict[str, Any]] = {}
    raw_spec_targets = _dict_list(spec.get("targets"))
    if raw_spec_targets is None:
        errors.append("TARGET_SET_MISMATCH")
    else:
        for tgt in raw_spec_targets:
            pid = tgt.get("pdb_id")
            if isinstance(pid, str):
                if pid in spec_targets:
                    errors.append("TARGET_ENTRY_DUPLICATE")
                spec_targets[pid] = tgt
            else:
                errors.append("TARGET_ENTRY_MALFORMED")
    map_targets: dict[str, dict[str, Any]] = {}
    raw_map_targets = _dict_list(rmaps.get("targets"))
    if raw_map_targets is None:
        errors.append("TARGET_SET_MISMATCH")
    else:
        for tgt in raw_map_targets:
            pid = tgt.get("pdb_id")
            if isinstance(pid, str):
                if pid in map_targets:
                    errors.append("TARGET_ENTRY_DUPLICATE")
                map_targets[pid] = tgt
            else:
                errors.append("TARGET_ENTRY_MALFORMED")

    if (
        set(spec_targets) != {"7D2V", "7D5B"}
        or set(map_targets) != {"7D2V", "7D5B"}
        or len(spec_targets) != 2
        or len(map_targets) != 2
    ):
        errors.append("TARGET_SET_MISMATCH")
    else:
        expected_targets = {
            "7D2V": {
                "construct": 416, "observed": 379, "segments": 2,
                "internal_gap_res": 12, "partial_res": 15, "missing_heavy": 52,
                "disulfides": 3, "altlocs": 0, "partners": 0, "full_waters": 231, "partial_waters": 0,
                "dyad": [(32, 55, 93), (228, 251, 289)],
            },
            "7D5B": {
                "construct": 386, "observed": 369, "segments": 4,
                "internal_gap_res": 16, "partial_res": 18, "missing_heavy": 55,
                "disulfides": 3, "altlocs": 15, "partners": 1, "full_waters": 342, "partial_waters": 13,
                "dyad": [(48, 36, 110), (241, 229, 303)],
            },
        }
        for pdb_id, exp in expected_targets.items():
            ts = spec_targets[pdb_id]
            tm = map_targets[pdb_id]
            rows = _dict_list(tm.get("residues"))
            if rows is None or not all(
                isinstance(r.get("status"), str)
                and isinstance(r.get("missing_heavy_atoms"), list)
                for r in rows
            ):
                errors.append(f"RESIDUE_MAP_MALFORMED:{pdb_id}")
                continue
            obs_rows = [r for r in rows if r["status"].startswith("observed_")]
            part_rows = [r for r in rows if r["status"] == "observed_partial_heavy"]
            int_rows = [r for r in rows if r["status"] == "unobserved_internal"]
            miss_sum = sum(len(r["missing_heavy_atoms"]) for r in part_rows)
            dyad_raw = _dict_list(ts.get("catalytic_aspartates"))
            if dyad_raw is None or not all(
                all(_is_int(d.get(k)) for k in ("author_seq_id", "label_seq_id", "uniprot_position"))
                for d in dyad_raw
            ):
                dyad_actual = None
            else:
                dyad_actual = [
                    (d["author_seq_id"], d["label_seq_id"], d["uniprot_position"])
                    for d in dyad_raw
                ]
            segments = ts.get("contiguous_observed_segments_option_a")
            internal_gaps = _dict_list(ts.get("internal_gaps"))
            disulfides = _dict_list(ts.get("disulfide_bonds"))
            partners = _dict_list(ts.get("crystallographic_partners"))
            alt_policy = ts.get("altloc_policy")
            if not isinstance(alt_policy, dict):
                alt_policy = {}
            alt_res = _dict_list(alt_policy.get("residues"))
            waters = ts.get("chain_a_waters")
            if not isinstance(waters, dict):
                waters = {}
            water_counts_ok = (
                all(
                    _is_int(waters.get(k))
                    for k in ("total_deposited", "full_occupancy_count", "partial_occupancy_excluded_count")
                )
                and waters.get("total_deposited") == (
                    waters.get("full_occupancy_count", -1) + waters.get("partial_occupancy_excluded_count", -1)
                )
            )
            gaps_sum = (
                sum(g.get("residue_count", 0) for g in internal_gaps)
                if internal_gaps is not None
                and all(_is_int(g.get("residue_count")) for g in internal_gaps)
                else None
            )
            binding_ok = alt_policy.get("binding_site_states") == (
                ["AA", "AB", "BA", "BB"] if pdb_id == "7D5B" else ["A"]
            )
            if (
                len(rows) != exp["construct"]
                or ts.get("construct_residue_count") != exp["construct"]
                or len(obs_rows) != exp["observed"]
                or ts.get("observed_residue_count") != exp["observed"]
                or not isinstance(segments, list)
                or len(segments) != exp["segments"]
                or len(int_rows) != exp["internal_gap_res"]
                or gaps_sum != exp["internal_gap_res"]
                or len(part_rows) != exp["partial_res"]
                or ts.get("partial_heavy_residue_count") != exp["partial_res"]
                or miss_sum != exp["missing_heavy"]
                or ts.get("missing_heavy_atom_total") != exp["missing_heavy"]
                or disulfides is None
                or len(disulfides) != exp["disulfides"]
                or alt_policy.get("polymer_altloc_residue_count") != exp["altlocs"]
                or alt_res is None
                or len(alt_res) != exp["altlocs"]
                or not binding_ok
                or partners is None
                or len(partners) != exp["partners"]
                or not water_counts_ok
                or waters.get("full_occupancy_count") != exp["full_waters"]
                or waters.get("partial_occupancy_excluded_count") != exp["partial_waters"]
                or dyad_actual != exp["dyad"]
            ):
                errors.append(f"TARGET_INVARIANT_MISMATCH:{pdb_id}")
            if alt_res is not None:
                alt_ids = {
                    r["author_seq_id"] for r in alt_res
                    if _is_int(r.get("author_seq_id"))
                }
                part_ids = {
                    r["author_seq_id"] for r in part_rows
                    if _is_int(r.get("author_seq_id"))
                }
                if alt_ids & part_ids:
                    errors.append(f"PARTIAL_ALTLOC_OVERLAP:{pdb_id}")

        # Verify 7D5B-specific partner, heteroatom policy, and NA404 coordination checks
        if "7D5B" in spec_targets:
            t2 = spec_targets["7D5B"]
            partners2 = _dict_list(t2.get("crystallographic_partners")) or []
            chain_d = partners2[0] if len(partners2) == 1 else {}
            if not (
                chain_d.get("chain_id") == "D"
                and chain_d.get("chain_a_interface_residue_count_within_4a") == 17
                and chain_d.get("min_distance_to_66f_angstrom") == 19.5816
                and chain_d.get("min_distance_to_dyad_angstrom") == 16.0392
                and chain_d.get("closest_chain_a_contact_pair") == ["D:SER212:OG", "A:GLU98:OE2"]
            ):
                errors.append("CHAIN_D_INTERFACE_COUNT_MISMATCH")
            hets2 = _dict_list(t2.get("non_66f_chain_a_heteroatoms")) or []
            edos = [
                h for h in hets2
                if h.get("comp_id") == "EDO" and h.get("author_seq_id") == 403
            ]
            if not (
                len(edos) == 1
                and edos[0].get("recommended_policy") == "strip_and_verify_pocket_hydration"
                and edos[0].get("min_distance_to_66f_angstrom") == 3.2877
                and edos[0].get("min_distance_to_dyad_angstrom") == 6.0628
            ):
                errors.append("EDO403_POLICY_MISMATCH")
            mcs = _dict_list(t2.get("metal_coordinations")) or []
            na404_partners = {
                frozenset((mc.get("partner1"), mc.get("partner2")))
                for mc in mcs
                if isinstance(mc.get("partner1"), str) and isinstance(mc.get("partner2"), str)
            }
            if (
                frozenset(("A:PRO39:O", "A:NA404:NA")) not in na404_partners
                or frozenset(("A:ARG72:O", "A:NA404:NA")) not in na404_partners
            ):
                errors.append("NA404_METAL_COORDINATION_MISMATCH")
        for pdb_id in sorted(spec_targets):
            ts = spec_targets[pdb_id]
            hets = _dict_list(ts.get("non_66f_chain_a_heteroatoms"))
            if hets is None:
                errors.append(f"HETEROATOM_POLICY_MISMATCH:{pdb_id}:malformed")
                continue
            actual_policies: dict[tuple[str, int], Any] = {}
            for h in hets:
                cid, seq = h.get("comp_id"), h.get("author_seq_id")
                if not isinstance(cid, str) or not _is_int(seq):
                    errors.append(f"HETEROATOM_POLICY_MISMATCH:{pdb_id}:malformed")
                    continue
                key = (cid, seq)
                if key in actual_policies:
                    errors.append(f"HETEROATOM_POLICY_MISMATCH:{pdb_id}:{cid}{seq}:duplicate")
                actual_policies[key] = h.get("recommended_policy")
            expected_policies = EXPECTED_HETEROATOM_POLICIES.get(pdb_id, {})
            for key in sorted(set(expected_policies) | set(actual_policies)):
                if actual_policies.get(key) != expected_policies.get(key):
                    errors.append(f"HETEROATOM_POLICY_MISMATCH:{pdb_id}:{key[0]}{key[1]}")

    # Semantic verification: protonation_audit.json
    if prot.get("schema") != PROTONATION_SCHEMA_ID or prot.get("wave") != 31:
        errors.append("PROTONATION_SCHEMA_MISMATCH")
    pflags = prot.get("flags")
    if not isinstance(pflags, dict):
        pflags = {}
    for flag in DEFAULT_FLAG_FALSE:
        if pflags.get(flag) is not False:
            errors.append(f"PROTONATION_FLAG_NOT_FALSE:{flag}")
    if prot.get("propka_diagnostic_conditions") != EXPECTED_PROPKA_CONDITIONS:
        errors.append("PROPKA_CONDITIONS_MISMATCH")

    pk_rows = _dict_list(prot.get("propka_diagnostics"))
    pk_rows_list = pk_rows or []
    if pk_rows is None or len(pk_rows) != 12:
        errors.append("PROPKA_CASE_COUNT_MISMATCH")

    seen_conditions: set[tuple[str, str, bool, bool]] = set()
    computed_rows: list[dict[str, Any]] = []
    for row in pk_rows_list:
        pdb_id = row.get("pdb_id")
        state = row.get("altloc_state")
        holo = row.get("ligand_66f_present")
        with_d = row.get("chain_d_present")
        if not (
            isinstance(pdb_id, str)
            and isinstance(state, str)
            and isinstance(holo, bool)
            and isinstance(with_d, bool)
            and _is_number(row.get("dyad_pka_delta"))
        ):
            errors.append("PROPKA_ROW_INCONSISTENT")
            continue
        cond = (pdb_id, state, holo, with_d)
        if cond in seen_conditions:
            errors.append("PROPKA_ROW_INCONSISTENT")
            continue
        seen_conditions.add(cond)
        if pdb_id not in EXPECTED_PROPKA_DYAD:
            errors.append("PROPKA_ROW_INCONSISTENT")
            continue
        dyad = _dict_list(row.get("catalytic_dyad"))
        if dyad is None or len(dyad) != 2:
            errors.append("PROPKA_ROW_INCONSISTENT")
            continue
        auths: list[int] = []
        row_ok = True
        for d in dyad:
            auth = d.get("author_seq_id")
            pka = d.get("predicted_pka")
            if (
                not _is_int(auth)
                or not _is_number(pka)
                or d.get("resname") != "ASP"
                or not _is_number(d.get("model_pka"))
                or not _is_number(d.get("buried_fraction"))
            ):
                row_ok = False
                break
            auths.append(auth)
            for field, threshold in (
                ("protonated_at_ph_4_5", 4.5),
                ("protonated_at_ph_6_5", 6.5),
                ("protonated_at_ph_7_0", 7.0),
                ("protonated_at_ph_7_4", 7.4),
            ):
                if d.get(field) is not (float(pka) > threshold):
                    row_ok = False
        if not row_ok or auths != EXPECTED_PROPKA_DYAD[pdb_id]:
            errors.append("PROPKA_ROW_INCONSISTENT")
            continue
        p1 = float(dyad[0]["predicted_pka"])
        p2 = float(dyad[1]["predicted_pka"])
        expected_higher = None if p1 == p2 else (
            dyad[0]["author_seq_id"] if p1 > p2 else dyad[1]["author_seq_id"]
        )
        expected_delta = round(abs(p1 - p2), 2)
        if (
            expected_higher is None
            or row.get("higher_pka_aspartate_author") != expected_higher
            or row.get("dyad_pka_delta") != expected_delta
            or row.get("exposed_break_bbn_warnings") != EXPECTED_PROPKA_BBN[pdb_id]
        ):
            errors.append("PROPKA_ROW_INCONSISTENT")
            continue
        computed_rows.append({
            "pdb_id": pdb_id,
            "state": state,
            "holo": holo,
            "with_d": with_d,
            "higher": expected_higher,
        })
    if seen_conditions != EXPECTED_PROPKA_CONDITIONS_SET:
        errors.append("PROPKA_CASE_COUNT_MISMATCH")

    apo_higher = {
        r["state"]: r["higher"] for r in computed_rows
        if r["pdb_id"] == "7D5B" and not r["holo"] and not r["with_d"]
    }
    holo_higher = {
        r["state"]: r["higher"] for r in computed_rows
        if r["pdb_id"] == "7D5B" and r["holo"] and not r["with_d"]
    }
    expected_inversion = (
        set(apo_higher) == {"AA", "AB", "BA", "BB"}
        and apo_higher["AA"] == 48
        and apo_higher["AB"] == 48
        and apo_higher["BA"] == 241
        and apo_higher["BB"] == 241
    )
    expected_holo_converge = (
        set(holo_higher) == {"AA", "AB", "BA", "BB"}
        and all(value == 48 for value in holo_higher.values())
    )
    kf = prot.get("key_findings")
    if not isinstance(kf, dict):
        kf = {}
    stored_inversion = kf.get("bace2_apo_ile134_dyad_inversion_observed")
    stored_holo_converge = kf.get("bace2_holo_all_four_states_converge_to_asp48_elevated")
    stored_wave28 = kf.get("wave28_ran_without_propka_titration")
    if (
        stored_inversion is not True
        or stored_holo_converge is not True
        or stored_wave28 is not True
    ):
        errors.append("PROTONATION_KEY_FINDINGS_MISMATCH")
    w28 = prot.get("wave28_preparation_attribution")
    if not isinstance(w28, dict):
        w28 = {}
    if (
        w28.get("titration_state_method_propka_passed") is not False
        or w28.get("propka_executed_in_log") is not False
        or w28.get("rebuilt_non_oxt_heavy_atom_count") != 55
        or w28.get("added_oxt_count") != 1
    ):
        errors.append("WAVE28_LOG_ATTRIBUTION_MISMATCH")
    expected_wave28_flag = (
        w28.get("propka_executed_in_log") is False
        and w28.get("titration_state_method_propka_passed") is False
    )
    if (
        stored_inversion is not expected_inversion
        or stored_holo_converge is not expected_holo_converge
        or stored_wave28 is not expected_wave28_flag
        or not expected_inversion
        or not expected_holo_converge
        or not expected_wave28_flag
    ):
        errors.append("PROTONATION_KEY_FINDINGS_INCONSISTENT")

    lig = prot.get("native_ligand_66f_states")
    if not isinstance(lig, dict):
        lig = {}
    states_list = _dict_list(lig.get("states"))
    states: dict[str, dict[str, Any]] = {}
    states_ok = states_list is not None and len(states_list) == 2
    if states_ok:
        for s in states_list:
            sid = s.get("state_id")
            if not isinstance(sid, str) or sid in states:
                states_ok = False
                continue
            states[sid] = s
    if not states_ok:
        errors.append("LIGAND_66F_STATE_MISMATCH")
    state0 = states.get("66F_0", {})
    state1 = states.get("66F_plus1", {})
    if (
        set(states) != {"66F_0", "66F_plus1"}
        or state0.get("inchikey") != "YHYKUSGACIYRML-KRWDZBQOSA-N"
        or state0.get("formal_charge") != 0
        or state0.get("chiral_centers_1based") != [[2, "R"]]
        or state0.get("heavy_atom_count") != 28
        or state1.get("inchikey") != "YHYKUSGACIYRML-KRWDZBQOSA-O"
        or state1.get("formal_charge") != 1
        or state1.get("chiral_centers_1based") != [[2, "R"]]
        or state1.get("heavy_atom_count") != 28
    ):
        errors.append("LIGAND_66F_STATE_MISMATCH")

    matrix = _dict_list(prot.get("protonation_hypothesis_matrix"))
    matrix_list = matrix or []
    if matrix is None:
        errors.append("PROTONATION_MATRIX_INVARIANT_MISMATCH")
    else:
        ids = [m.get("microstate_id") for m in matrix_list]
        ids_ok = all(isinstance(i, str) and i for i in ids) and len(set(ids)) == len(ids)
        priority_rows = [m for m in matrix_list if m.get("tier") == "priority_charge_balanced"]
        archival_rows = [m for m in matrix_list if m.get("tier") == "archival_wave27_28_baseline_control"]
        secondary_rows = [m for m in matrix_list if m.get("tier") == "secondary_completeness"]

        def _matrix_row_ok(m: dict[str, Any]) -> bool:
            d1 = m.get("bace1_7d2v_dyad")
            d2 = m.get("bace2_7d5b_dyad")
            if not (isinstance(d1, dict) and isinstance(d2, dict)):
                return False
            if set(d1) != {"ASP32", "ASP228"} or set(d2) != {"ASP48", "ASP241"}:
                return False
            vals1 = (d1["ASP32"], d1["ASP228"])
            vals2 = (d2["ASP48"], d2["ASP241"])
            if vals1 != vals2 or any(v not in {"ASH", "ASP"} for v in vals1):
                return False
            lig_id = m.get("ligand_state_id")
            if lig_id not in {"66F_0", "66F_plus1"}:
                return False
            expected_net = -sum(1 for v in vals1 if v == "ASP") + (1 if lig_id == "66F_plus1" else 0)
            return m.get("dyad_plus_ligand_net_charge") == expected_net

        if (
            len(matrix_list) != 8
            or not ids_ok
            or not all(_matrix_row_ok(m) for m in matrix_list)
            or len(priority_rows) != 3
            or any(m.get("dyad_plus_ligand_net_charge") != -1 for m in priority_rows)
            or {m.get("microstate_id") for m in priority_rows} != EXPECTED_PRIORITY_MICROSTATES
            or len(archival_rows) != 1
            or archival_rows[0].get("dyad_plus_ligand_net_charge") != -2
            or archival_rows[0].get("microstate_id") != EXPECTED_ARCHIVAL_MICROSTATE
            or len(secondary_rows) != 4
        ):
            errors.append("PROTONATION_MATRIX_INVARIANT_MISMATCH")

    return {
        "ok": len(errors) == 0,
        "manifest_sha256": actual_manifest_sha,
        "targets_verified": sorted(spec_targets.keys()),
        "propka_cases_verified": len(pk_rows_list),
        "protonation_microstates_verified": len(matrix_list),
        "error_codes": sorted(set(errors)),
    }


def _rehash_dossier(dossier: Path) -> str:
    manifest_path = dossier / "spec_manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="ascii"))
    for pin in manifest["outputs"]:
        blob = (dossier / pin["path"]).read_bytes()
        pin["bytes"] = len(blob)
        pin["sha256"] = sha256_bytes(blob)
    new_bytes = canonical_json_bytes(manifest)
    manifest_path.write_bytes(new_bytes)
    return sha256_bytes(new_bytes)


def run_self_test(repo_root: Path, dossier_dir: Path) -> dict[str, Any]:
    # Mutation tests may copy and edit files only after the canonical source is verified.
    if not verify_dossier(repo_root, dossier_dir, expected_manifest_sha256)["ok"]:
        return {"ok": False, "cases_passed": 0, "total_cases": 0, "cases": [], "skipped_reason": "baseline_verification_failed"}
    cases: list[dict[str, Any]] = []

    def _run_case(name: str, mutate_fn: Any, expected_substr: str, rehash: bool = True) -> None:
        with tempfile.TemporaryDirectory(prefix="wave31-selftest-") as tmp:
            tmp_dossier = Path(tmp) / "dossier"
            shutil.copytree(dossier_dir, tmp_dossier)
            mutate_fn(tmp_dossier)
            pin = _rehash_dossier(tmp_dossier) if rehash else expected_manifest_sha256
            res = verify_dossier(repo_root, tmp_dossier, pin)
            caught = (not res["ok"]) and any(expected_substr in code for code in res["error_codes"])
            cases.append({
                "case": name,
                "caught": caught,
                "expected": expected_substr,
                "error_codes": res["error_codes"],
            })

    def mut_gpu_true(d: Path) -> None:
        p = d / "system_spec.json"
        obj = json.loads(p.read_text(encoding="ascii"))
        obj["gpu_launch_allowed"] = True
        p.write_bytes(canonical_json_bytes(obj))

    def mut_owner_true(d: Path) -> None:
        p = d / "system_spec.json"
        obj = json.loads(p.read_text(encoding="ascii"))
        obj["owner_reviewed"] = True
        p.write_bytes(canonical_json_bytes(obj))

    def mut_native_gate_true(d: Path) -> None:
        p = d / "system_spec.json"
        obj = json.loads(p.read_text(encoding="ascii"))
        obj["native_gate_cleared"] = True
        p.write_bytes(canonical_json_bytes(obj))

    def mut_drop_disulfide(d: Path) -> None:
        p = d / "system_spec.json"
        obj = json.loads(p.read_text(encoding="ascii"))
        obj["targets"][1]["disulfide_bonds"].pop()
        p.write_bytes(canonical_json_bytes(obj))

    def mut_missing_heavy_drift(d: Path) -> None:
        p = d / "system_spec.json"
        obj = json.loads(p.read_text(encoding="ascii"))
        obj["targets"][1]["missing_heavy_atom_total"] = 54
        p.write_bytes(canonical_json_bytes(obj))

    def mut_66f_inchikey(d: Path) -> None:
        p = d / "protonation_audit.json"
        obj = json.loads(p.read_text(encoding="ascii"))
        obj["native_ligand_66f_states"]["states"][1]["inchikey"] = "AAAAAAAAAAAAAAAAAAAAAAAAAA-O"
        p.write_bytes(canonical_json_bytes(obj))

    def mut_extra_pdb(d: Path) -> None:
        (d / "leaked.pdb").write_text("ATOM\n", encoding="ascii")

    def mut_coord_key(d: Path) -> None:
        p = d / "system_spec.json"
        obj = json.loads(p.read_text(encoding="ascii"))
        obj["coordinates"] = [[0.0, 0.0, 0.0]]
        p.write_bytes(canonical_json_bytes(obj))

    def mut_abs_path(d: Path) -> None:
        p = d / "system_spec.json"
        obj = json.loads(p.read_text(encoding="ascii"))
        obj["note"] = "/workspace/secret/path"
        p.write_bytes(canonical_json_bytes(obj))

    def mut_dup_key(d: Path) -> None:
        p = d / "system_spec.json"
        raw = p.read_text(encoding="ascii")
        raw = raw.replace('"wave": 31,', '"wave": 31,\n  "wave": 31,', 1)
        p.write_text(raw, encoding="ascii")

    def mut_report_phrase(d: Path) -> None:
        p = d / "report.md"
        p.write_text(p.read_text(encoding="ascii").replace("Distance contacts are not H-bond validation.", ""), encoding="ascii")

    def mut_na404_policy(d: Path) -> None:
        p = d / "system_spec.json"
        obj = json.loads(p.read_text(encoding="ascii"))
        for h in obj["targets"][1]["non_66f_chain_a_heteroatoms"]:
            if h["comp_id"] == "NA" and h["author_seq_id"] == 404:
                h["recommended_policy"] = "strip_replace_with_bulk_0_15M_NaCl"
        p.write_bytes(canonical_json_bytes(obj))

    def mut_propka_row_inconsistent(d: Path) -> None:
        p = d / "protonation_audit.json"
        obj = json.loads(p.read_text(encoding="ascii"))
        for row in obj["propka_diagnostics"]:
            if (
                row["pdb_id"] == "7D5B"
                and row["altloc_state"] == "AA"
                and not row["ligand_66f_present"]
                and not row["chain_d_present"]
            ):
                row["catalytic_dyad"][0]["predicted_pka"] = 3.00
        p.write_bytes(canonical_json_bytes(obj))

    def mut_key_findings_inconsistent(d: Path) -> None:
        p = d / "protonation_audit.json"
        obj = json.loads(p.read_text(encoding="ascii"))
        obj["key_findings"]["bace2_apo_ile134_dyad_inversion_observed"] = False
        p.write_bytes(canonical_json_bytes(obj))

    def mut_gap_options_null(d: Path) -> None:
        p = d / "system_spec.json"
        obj = json.loads(p.read_text(encoding="ascii"))
        obj["gap_and_termini_policy_options"] = None
        p.write_bytes(canonical_json_bytes(obj))

    def mut_duplicate_microstate(d: Path) -> None:
        p = d / "protonation_audit.json"
        obj = json.loads(p.read_text(encoding="ascii"))
        obj["protonation_hypothesis_matrix"][1]["microstate_id"] = obj["protonation_hypothesis_matrix"][0]["microstate_id"]
        p.write_bytes(canonical_json_bytes(obj))

    def mut_manifest_required_paths_null(d: Path) -> None:
        p = d / "spec_manifest.json"
        obj = json.loads(p.read_text(encoding="ascii"))
        obj["required_paths"] = None
        p.write_bytes(canonical_json_bytes(obj))

    def mut_propka_diagnostics_null(d: Path) -> None:
        p = d / "protonation_audit.json"
        obj = json.loads(p.read_text(encoding="ascii"))
        obj["propka_diagnostics"] = None
        p.write_bytes(canonical_json_bytes(obj))

    def mut_propka_conditions_null(d: Path) -> None:
        p = d / "protonation_audit.json"
        obj = json.loads(p.read_text(encoding="ascii"))
        obj["propka_diagnostic_conditions"] = None
        p.write_bytes(canonical_json_bytes(obj))

    # Case 1: un-rehashed tampered byte triggers MANIFEST_SHA256_MISMATCH
    with tempfile.TemporaryDirectory(prefix="wave31-selftest-") as tmp:
        tmp_dossier = Path(tmp) / "dossier"
        shutil.copytree(dossier_dir, tmp_dossier)
        res = verify_dossier(repo_root, tmp_dossier, "0" * 64)
        cases.append({
            "case": "wrong_manifest_sha256",
            "caught": (not res["ok"]) and "MANIFEST_SHA256_MISMATCH" in res["error_codes"],
            "expected": "MANIFEST_SHA256_MISMATCH",
            "error_codes": res["error_codes"],
        })

    _run_case("gpu_launch_true", mut_gpu_true, "SPEC_FLAG_NOT_FALSE:gpu_launch_allowed")
    _run_case("owner_reviewed_true", mut_owner_true, "SPEC_FLAG_NOT_FALSE:owner_reviewed")
    _run_case("native_gate_true", mut_native_gate_true, "SPEC_FLAG_NOT_FALSE:native_gate_cleared")
    _run_case("dropped_disulfide", mut_drop_disulfide, "TARGET_INVARIANT_MISMATCH:7D5B")
    _run_case("missing_heavy_drift", mut_missing_heavy_drift, "TARGET_INVARIANT_MISMATCH:7D5B")
    _run_case("ligand_66f_inchikey_drift", mut_66f_inchikey, "LIGAND_66F_STATE_MISMATCH")
    _run_case("extra_pdb_file", mut_extra_pdb, "FORBIDDEN_EXTENSION:leaked.pdb")
    _run_case("forbidden_coord_key", mut_coord_key, "COORDINATE_KEY_FORBIDDEN")
    _run_case("forbidden_abs_path", mut_abs_path, "ABSOLUTE_PATH_FORBIDDEN")
    _run_case("duplicate_json_key", mut_dup_key, "JSON_PARSE_ERROR:system_spec.json")
    _run_case("missing_report_phrase", mut_report_phrase, "REPORT_MISSING_PHRASE")
    _run_case("na404_policy_drift", mut_na404_policy, "HETEROATOM_POLICY_MISMATCH:7D5B:NA404")
    _run_case("propka_row_inconsistent", mut_propka_row_inconsistent, "PROPKA_ROW_INCONSISTENT")
    _run_case("key_findings_inconsistent", mut_key_findings_inconsistent, "PROTONATION_KEY_FINDINGS_INCONSISTENT")
    _run_case("gap_options_null", mut_gap_options_null, "GAP_OPTIONS_INCOMPLETE")
    _run_case("duplicate_microstate_id", mut_duplicate_microstate, "PROTONATION_MATRIX_INVARIANT_MISMATCH")
    _run_case("manifest_required_paths_null", mut_manifest_required_paths_null, "MANIFEST_REQUIRED_PATHS_MISMATCH")
    _run_case("propka_diagnostics_null", mut_propka_diagnostics_null, "PROPKA_CASE_COUNT_MISMATCH")
    _run_case("propka_diagnostic_conditions_null", mut_propka_conditions_null, "PROPKA_CONDITIONS_MISMATCH")

    all_ok = all(c["caught"] for c in cases)
    return {"ok": all_ok, "cases_passed": sum(1 for c in cases if c["caught"]), "total_cases": len(cases), "cases": cases}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--dossier", type=Path, default=None)
    parser.add_argument("--offline", action="store_true", help="enforce offline execution guard")
    parser.add_argument("--manifest-sha256", default=None, help="required external SHA-256 of spec_manifest.json")
    parser.add_argument("--self-test", action="store_true", help="run negative mutation self-test suite")
    parser.add_argument("--json", action="store_true", dest="as_json")
    try:
        args = parser.parse_args(argv)
        requested_dossier = args.dossier if args.dossier is not None else args.repo_root / default_dossier_rel
        if requested_dossier.is_symlink():
            parser.error("DOSSIER_SYMLINK_FORBIDDEN")
    except SystemExit as exc:
        return 0 if exc.code == 0 else 1

    repo = args.repo_root.resolve()
    dossier = args.dossier.resolve() if args.dossier else (repo / default_dossier_rel).resolve()

    with offline_guard():
        if args.self_test:
            baseline = verify_dossier(repo, dossier, expected_manifest_sha256)
            st_res = run_self_test(repo, dossier)
            result = {"ok": baseline["ok"] and st_res["ok"], "baseline": baseline, "self_test": st_res}
        else:
            if not args.manifest_sha256:
                print("verify_bace_md_system_spec: --manifest-sha256 is required outside --self-test", file=sys.stderr)
                return 1
            result = verify_dossier(repo, dossier, args.manifest_sha256)

    if args.as_json:
        print(json.dumps(result, indent=2, sort_keys=True))
    else:
        status = "OK" if result["ok"] else "FAILED"
        print(f"Wave 31 MD system-spec verification {status}")
        if not result["ok"]:
            print(json.dumps(result, indent=2, sort_keys=True), file=sys.stderr)
    return 0 if result["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
