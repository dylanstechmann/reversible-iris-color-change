#!/usr/bin/env python3
"""Standalone offline verifier for the additive Wave29 audit dossier.

This verifier imports neither the Wave29 generator nor Wave27/Wave28 runners.
It re-hashes the policy and every pinned input (including the pinned Wave22
notebook), independently recomputes ligand, water, mode-distance, contact and
preparation-attribution values from raw files, and verifies canonical
deterministic dossier bytes, manifests, privacy, no-action claims and the
declared mutation suite. Standard library only; no network.
"""
from __future__ import annotations

import argparse
import functools
import json
import os
import re
import shutil
import tempfile
from pathlib import Path
from typing import Any

try:
    from analysis import wave29_core as core
    from analysis.wave_common import offline_guard
except ImportError:
    import wave29_core as core
    from wave_common import offline_guard

TRUSTED_POLICY_SHA256 = "2a961b3a173aff239b60c1e8fdb8b718c3778f1e45fa6147e2dcb58ad86afe26"
POLICY_REL = core.POLICY_REL
DEFAULT_DOSSIER_REL = core.DEFAULT_DOSSIER_REL
GENERATOR_REL = core.GENERATOR_REL
VERIFIER_REL = core.VERIFIER_REL
NOTEBOOK_PIN_REL = core.NOTEBOOK_PIN_REL
STATES = core.STATES
SEEDS = core.SEEDS
TARGET_ORDER = core.TARGET_ORDER
REQUIRED_WORDING = core.REQUIRED_WORDING
SCHEMA_ROOT = core.SCHEMA_ROOT
FORBIDDEN_EXTENSIONS = core.FORBIDDEN_EXTENSIONS
REQUIRED_DOSSIER_FILES = core.REQUIRED_DOSSIER_FILES
MUTATION_CASES = core.MUTATION_CASES

sha256_bytes = core.sha256_bytes
sha256_file = core.sha256_file
json_bytes = core.json_bytes
write_bytes = core.write_bytes
strict_json_load = core.strict_json_load
input_paths = core.input_paths
pinned = core.pinned
distance = core.distance
coords = core.coords
atom_identity = core.atom_identity
state_prefix = core.state_prefix
ligand_atom_label = core.ligand_atom_label
nearest_ligand = core.nearest_ligand
parse_sdf = core.parse_sdf
sdf_attached_hydrogens = core.sdf_attached_hydrogens
sdf_bonded_parent = core.sdf_bonded_parent
parse_ligand_pdbqt = core.parse_ligand_pdbqt
parse_mmcif_atom_site = core.parse_mmcif_atom_site
water_id = core.water_id
parse_cif_water_rows = core.parse_cif_water_rows
parse_pdb_atoms = core.parse_pdb_atoms
parse_pdbqt_receptor = core.parse_pdbqt_receptor
index_atoms = core.index_atoms
parse_pose_models = core.parse_pose_models
validate_pose_model = core.validate_pose_model
mode_run_specs = core.mode_run_specs
derive_preparation_from_raw = core.derive_preparation_from_raw
render_report = core.render_report
mutation_catalog = core.mutation_catalog

_ABS_POSIX_RE = re.compile(r"^(?:/|[A-Za-z]:[\\/])")
_SESSION_ID_RE = re.compile(r"\b(?:session|sess|assignment|assign)[_-][A-Za-z0-9-]{4,}\b", re.IGNORECASE)
_UUID_LIKE_RE = re.compile(r"\b[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}\b", re.IGNORECASE)
_CREDENTIAL_RE = re.compile(
    r"(?:\b(?:api[_-]?key|access[_-]?token|auth[_-]?token|token|secret|password|credential)\s*[:=]\s*\S+)|"
    r"(?:\bsk-[A-Za-z0-9_-]{12,}\b)|(?:\bghp_[A-Za-z0-9]{12,}\b)|(?:\bAKIA[0-9A-Z]{12,}\b)|(?:\bBearer\s+\S+)",
    re.IGNORECASE,
)
_ENV_BINDING_RE = re.compile(r"\b(?:HOME|USER|USERNAME|LOGNAME|HOSTNAME|PWD|SESSION_ID|ASSIGNMENT_ID)\s*=", re.IGNORECASE)
_REPORT_ABS_PATH_RE = re.compile(r"(?m)(?:^|[\s(`])(/[A-Za-z0-9_.-]+|[A-Za-z]:[\\/]|https?://)")
_PRIVATE_RUNTIME_KEYS = frozenset({
    "session", "assignment", "username", "user_name", "hostname", "credential",
    "api_key", "access_token", "auth_token", "secret", "password", "home_dir",
    "environment", "argv",
})
_COORDINATE_KEYS = frozenset({"coordinates", "coordinate", "coords", "xyz", "positions"})
_FORBIDDEN_MODE_TOKENS = ("threshold", "clash", "pass", "fail", "rank", "filter")


def build_ligand_expected(repo: Path, policy: dict[str, Any]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for target in TARGET_ORDER:
        ref_rel = pinned(policy, f"analysis/bace-pair-readiness-run-2026-12-15/reference-poses/{target}_66F.sdf")
        h_rel = pinned(policy, f"analysis/bace-verubecestat-redocking-run-2026-12-15/prepared_ligand/{target}_66F_native_with_H.sdf")
        pdbqt_rel = pinned(policy, f"analysis/bace-verubecestat-redocking-run-2026-12-15/prepared_ligand/{target}_66F_native.pdbqt")
        ref, explicit_h, lig = parse_sdf(repo / ref_rel), parse_sdf(repo / h_rel), parse_ligand_pdbqt(repo / pdbqt_rel)
        if (ref["atom_count"], explicit_h["atom_count"], len(lig["atoms"])) != (28, 45, 31):
            raise ValueError(f"{target}: ligand atom count drift")
        if sum(1 for atom in explicit_h["atoms"] if atom["element"] == "H") != 17:
            raise ValueError(f"{target}: explicit-H SDF hydrogen count drift")
        heavy_delta = 0.0
        for index in range(1, 29):
            serial = lig["sdf_to_serial"].get(index)
            if serial is None:
                raise ValueError(f"{target}: heavy SDF index not mapped")
            pdbqt_atom = next(atom for atom in lig["atoms"] if atom["serial"] == serial)
            heavy_delta = max(heavy_delta, distance(coords(ref["atoms"][index - 1]), coords(pdbqt_atom)))
            heavy_delta = max(heavy_delta, distance(coords(ref["atoms"][index - 1]), coords(explicit_h["atoms"][index - 1])))
        if heavy_delta > 1e-9:
            raise ValueError(f"{target}: heavy identity delta")
        by_serial = {atom["serial"]: atom for atom in lig["atoms"]}
        net_charge = round(sum(atom["charge"] for atom in lig["atoms"]), 6)

        def describe(atom_index: int) -> tuple[dict[str, Any], set[int]]:
            serial = lig["sdf_to_serial"][atom_index]
            pdbqt_atom = by_serial[serial]
            attached_sdf = sdf_attached_hydrogens(explicit_h, atom_index)
            attached_serials = sorted(lig["sdf_to_serial"][value] for value in attached_sdf)
            for h_serial in attached_serials:
                if not by_serial[h_serial]["ad_type"].upper().startswith("H"):
                    raise ValueError(f"{target}: attached H has non-H type")
            record = {
                "heavy_reference_sdf_index": atom_index,
                "explicit_h_sdf_index": atom_index,
                "pdbqt_serial": serial,
                "pdbqt_type": pdbqt_atom["ad_type"],
                "charge": round(pdbqt_atom["charge"], 6),
                "explicit_h_attached_hydrogen_count": len(attached_sdf),
                "pdbqt_polar_hydrogen_count": len(attached_serials),
                "pdbqt_hydrogen_serials": attached_serials,
                "pdbqt_hydrogen_types": [by_serial[s]["ad_type"] for s in attached_serials],
                "pdbqt_hydrogen_charges": [round(by_serial[s]["charge"], 6) for s in attached_serials],
            }
            return record, set(attached_serials)

        n8, n8_h = describe(8)
        n9, n9_h = describe(9)
        polar_h = sorted(atom["serial"] for atom in lig["atoms"] if atom["ad_type"].upper().startswith("HD"))
        extra_h = sorted(set(polar_h) - n8_h - n9_h)
        if len(extra_h) != 1:
            raise ValueError(f"{target}: third polar H count drift")
        extra_serial = extra_h[0]
        extra_sdf = lig["serial_to_sdf"][extra_serial]
        parent_sdf = sdf_bonded_parent(explicit_h, extra_sdf)
        if parent_sdf > 28:
            raise ValueError(f"{target}: third polar hydrogen parent is not in the heavy reference prefix")
        third_h = {
            "pdbqt_serial": extra_serial,
            "pdbqt_type": by_serial[extra_serial]["ad_type"],
            "charge": round(by_serial[extra_serial]["charge"], 6),
            "explicit_h_sdf_index": extra_sdf,
            "explicit_h_parent_sdf_index": parent_sdf,
            "parent_heavy_reference_sdf_index": parent_sdf,
        }
        expected = policy["hypotheses"]["ligand"][target]
        for label, actual in (("N8", n8), ("N9", n9)):
            for key in (
                "heavy_reference_sdf_index", "explicit_h_sdf_index", "pdbqt_serial", "pdbqt_type",
                "explicit_h_attached_hydrogen_count", "pdbqt_polar_hydrogen_count",
                "pdbqt_hydrogen_serials", "pdbqt_hydrogen_types",
            ):
                if actual[key] != expected[label][key]:
                    raise ValueError(f"{target} {label} {key} drift")
            if abs(actual["charge"] - expected[label]["charge"]) > 1e-9:
                raise ValueError(f"{target} {label} charge drift")
            if actual["pdbqt_hydrogen_charges"] != expected[label]["pdbqt_hydrogen_charges"]:
                raise ValueError(f"{target} {label} hydrogen charge drift")
        if abs(net_charge - expected["net_charge"]) > 1e-9:
            raise ValueError(f"{target}: net charge drift")
        out[target] = {
            "reference_sdf": {"path": ref_rel, "heavy_atom_count": 28},
            "explicit_h_sdf": {"path": h_rel, "total_atom_count": 45, "heavy_reference_atom_count": 28, "hydrogen_count": 17},
            "native_ligand_pdbqt": {"path": pdbqt_rel, "atom_count": 31, "polar_hydrogen_atom_count": 3},
            "pdbqt_serial_to_heavy_reference_sdf_index": {
                str(serial): sdf_index for serial, sdf_index in sorted(lig["serial_to_sdf"].items()) if sdf_index <= 28
            },
            "pdbqt_serial_to_explicit_h_sdf_index": {
                str(serial): sdf_index for serial, sdf_index in sorted(lig["serial_to_sdf"].items())
            },
            "explicit_h_heavy_prefix_matches_reference_atom_order": True,
            "heavy_atom_identity_max_abs_delta_angstrom": round(heavy_delta, 6),
            "net_charge": net_charge,
            "N8": n8,
            "N9": n9,
            "third_polar_hydrogen": third_h,
        }
    return out


def build_water_expected(repo: Path, policy: dict[str, Any]) -> dict[str, Any]:
    water_policy_rel = pinned(policy, "analysis/bace-receptor-state-policy-run-2026-12-16/water_policy.json")
    water_policy = strict_json_load(repo / water_policy_rel)
    out: dict[str, Any] = {}
    for target in TARGET_ORDER:
        cif_rel = pinned(policy, f"analysis/bace-pair-readiness-run-2026-12-15/raw/structures/{target}.cif")
        ref = parse_sdf(repo / pinned(policy, f"analysis/bace-pair-readiness-run-2026-12-15/reference-poses/{target}_66F.sdf"))
        rows = parse_cif_water_rows(repo / cif_rel)
        chain_a = [row for row in rows if row["chain"] == "A"]
        chain_d = [row for row in rows if row["chain"] == "D"]
        full = [row for row in chain_a if row["occupancy"] == 1.0]
        partial = [row for row in chain_a if 0.0 < row["occupancy"] < 1.0]
        zero = [row for row in chain_a if row["occupancy"] == 0.0]
        heavy = [coords(atom) for atom in ref["atoms"]]
        within = [row for row in full if min(distance(coords(row), point) for point in heavy) <= 5.0]
        within.sort(key=lambda row: row["resseq"])
        variant = water_policy["targets"][target]["variants"]["full_occupancy_water_displacement_sensitivity"]
        policy_ids = sorted(variant["displaced_water_ids"], key=lambda item: int(item.split(":")[2]))
        hypothesis_ids = policy["hypotheses"]["waters"][target]["expected_ids"]
        if [row["id"] for row in within] != policy_ids or policy_ids != hypothesis_ids:
            raise ValueError(f"{target}: water selection drift")
        if sorted(row["id"] for row in partial) != sorted(variant["excluded_partial_occupancy_water_ids"]):
            raise ValueError(f"{target}: partial water exclusions drift")
        summary = water_policy["targets"][target]["summary"]
        if (len(chain_a), len(full), len(partial), len(zero)) != (
            summary["chain_A_positive_water_count"], summary["full_occupancy_count"],
            summary["partial_occupancy_count"], summary["zero_occupancy_count"],
        ):
            raise ValueError(f"{target}: water occupancy counts drift")
        out[target] = {
            "raw_cif": cif_rel,
            "water_policy": water_policy_rel,
            "model": 1,
            "auth_chain_selected": "A",
            "auth_comp_id": "HOH",
            "auth_atom_id": "O",
            "selection_rule": "raw model-1 auth-chain-A HOH O with occupancy == 1.0 and minimum O-ligand heavy-atom distance <= 5.0 A in the deposited frame",
            "displacement_cutoff_angstrom": 5.0,
            "chain_a_water_oxygen_rows": len(chain_a),
            "full_occupancy_count": len(full),
            "partial_occupancy_excluded_count": len(partial),
            "zero_occupancy_count": len(zero),
            "chain_d_water_oxygen_rows_excluded": len(chain_d),
            "selected_water_count": len(within),
            "selected_waters": [{"water_id": row["id"], "resseq": row["resseq"], "occupancy": row["occupancy"]} for row in within],
            "raw_cif_selection_matches_water_policy": True,
        }
    return out


def build_contact_expected(repo: Path, policy: dict[str, Any]) -> dict[str, Any]:
    ref = parse_sdf(repo / pinned(policy, "analysis/bace-pair-readiness-run-2026-12-15/reference-poses/7D5B_66F.sdf"))
    pairs = policy["hypotheses"]["preparation"]["required_catalytic_contact_pairs"]
    required_receptors = policy["hypotheses"]["preparation"]["unique_required_catalytic_contact_receptors"]
    states_out: dict[str, Any] = {}
    for state in STATES:
        prefix = state_prefix(state)
        pdbqt_rel = pinned(policy, f"{prefix}.pdbqt")
        pdb_rel = pinned(policy, f"{prefix}_hydrogenated.pdb")
        selected_rel = pinned(policy, f"{prefix}_selected_input.pdb")
        origin_rel = pinned(policy, f"{prefix}_atom_origin_ledger.json")
        rebuilt_rel = pinned(policy, f"{prefix}_rebuilt_atoms_ledger.json")
        pdbqt_atoms = parse_pdbqt_receptor(repo / pdbqt_rel)
        pdb_atoms = parse_pdb_atoms(repo / pdb_rel)
        selected_atoms = parse_pdb_atoms(repo / selected_rel)
        pdbqt_by_key = index_atoms(pdbqt_atoms, f"{state} PDBQT")
        pdb_by_key = index_atoms(pdb_atoms, f"{state} hydrogenated")
        selected_by_key = index_atoms(selected_atoms, f"{state} selected")
        origin = strict_json_load(repo / origin_rel)
        rebuilt = strict_json_load(repo / rebuilt_rel)
        origin_lookup = {(atom["resseq"], atom["resname"], atom["atom"]): atom for atom in origin["atoms"]}
        moved_ids = {f"{atom['resname']}:{atom['resseq']}:{atom['atom']}" for atom in rebuilt["pdb2pqr_moved_retained_heavy_atoms"]}
        rebuilt_ids = {f"{atom['resname']}:{atom['resseq']}:{atom['atom']}" for atom in rebuilt["pdb2pqr_rebuilt_missing_heavy_atoms"]}
        contact_atoms = []
        for receptor in required_receptors:
            resname, resseq_text, atom_name = receptor.split(":")
            resseq = int(resseq_text)
            key = ("A", resseq, resname, atom_name)
            pdbqt_atom, pdb_atom, selected_atom = pdbqt_by_key[key], pdb_by_key[key], selected_by_key[key]
            expected_charge = -0.548 if atom_name == "OD1" else -0.549
            if pdbqt_atom["ad_type"] != "OA" or abs(pdbqt_atom["charge"] - expected_charge) > 1e-9 or pdbqt_atom["occupancy"] != "1.00":
                raise ValueError(f"{state}: {receptor} type/charge/occupancy drift")
            h_distances = [distance(coords(pdb_atom), coords(h_atom)) for h_atom in pdb_atoms if h_atom["element"] == "H"]
            attached_h = sum(1 for value in h_distances if value <= 1.3)
            delta_sh = distance(coords(selected_atom), coords(pdb_atom))
            delta_hp = distance(coords(pdb_atom), coords(pdbqt_atom))
            origin_atom = origin_lookup.get((resseq, resname, atom_name))
            if attached_h != 0 or origin_atom is None or origin_atom["origin"] != "deposited_selected_retained" or float(origin_atom["displacement_angstrom"]) > 1e-9:
                raise ValueError(f"{state}: {receptor} hydrogen/origin drift")
            if delta_sh > 1e-9 or delta_hp > 1e-9 or receptor in moved_ids or receptor in rebuilt_ids:
                raise ValueError(f"{state}: {receptor} preservation drift")
            contact_atoms.append({
                "receptor": receptor,
                "pdbqt_ad_type": pdbqt_atom["ad_type"],
                "pdbqt_charge": round(pdbqt_atom["charge"], 6),
                "pdbqt_occupancy": pdbqt_atom["occupancy"],
                "attached_hydrogen_count": attached_h,
                "minimum_hydrogen_distance_angstrom": round(min(h_distances), 4),
                "preparation_origin": origin_atom["origin"],
                "selected_to_hydrogenated_delta_angstrom": round(delta_sh, 6),
                "hydrogenated_to_pdbqt_delta_angstrom": round(delta_hp, 6),
            })
        ligand_by_label = {"N8": ref["atoms"][7], "N9": ref["atoms"][8]}
        contact_records = []
        for pair in pairs:
            resname, resseq_text, atom_name = pair["receptor"].split(":")
            receptor_atom = pdbqt_by_key[("A", int(resseq_text), resname, atom_name)]
            contact_records.append({
                "ligand_atom": pair["ligand_atom"],
                "receptor": pair["receptor"],
                "distance_angstrom": round(distance(coords(ligand_by_label[pair["ligand_atom"]]), coords(receptor_atom)), 4),
            })
        states_out[state] = {
            "receptor_pdbqt": {
                "path": pdbqt_rel,
                "atom_count": len(pdbqt_atoms),
                "heavy_atom_count": sum(1 for a in pdbqt_atoms if not a["ad_type"].upper().startswith("H")),
            },
            "receptor_hydrogenated_pdb": {"path": pdb_rel, "atom_count": len(pdb_atoms)},
            "receptor_selected_input_pdb": {"path": selected_rel, "heavy_atom_count": len(selected_atoms)},
            "contact_atoms": contact_atoms,
            "catalytic_contact_distances": contact_records,
            "required_contact_pair_count": len(contact_records),
            "required_contact_receptor_count": len(contact_atoms),
        }
    return {
        "target": "7D5B",
        "states": states_out,
        "required_pair_count": 6,
        "unique_required_receptor_count": 4,
        "required_wording": REQUIRED_WORDING,
        "distance_contacts_are_not_hbond_validation": True,
        "donor_acceptor_or_hbond_validation_performed": False,
        "existing_2A_rmsd_plus_six_4A_contact_gate": "unchanged; not relaxed and not used as H-bond validation",
        "contact_gate_relaxed": False,
    }


def build_prep_expected(repo: Path, policy: dict[str, Any]) -> dict[str, Any]:
    ref = parse_sdf(repo / pinned(policy, "analysis/bace-pair-readiness-run-2026-12-15/reference-poses/7D5B_66F.sdf"))
    expected_counts = policy["hypotheses"]["preparation"]["counts"]
    expected_prediction = policy["hypotheses"]["preparation"]["attribution_prediction"]
    states_out: dict[str, Any] = {}
    for state in STATES:
        prefix = state_prefix(state)
        atom_rel = pinned(policy, f"{prefix}_atom_origin_ledger.json")
        rebuilt_rel = pinned(policy, f"{prefix}_rebuilt_atoms_ledger.json")
        occupancy_rel = pinned(policy, f"{prefix}_occupancy_ledger.json")
        origin = strict_json_load(repo / atom_rel)
        rebuilt = strict_json_load(repo / rebuilt_rel)
        occupancy = strict_json_load(repo / occupancy_rel)
        pdb_atoms = parse_pdb_atoms(repo / pinned(policy, f"{prefix}_hydrogenated.pdb"))
        pdbqt_atoms = parse_pdbqt_receptor(repo / pinned(policy, f"{prefix}.pdbqt"))
        selected_atoms = parse_pdb_atoms(repo / pinned(policy, f"{prefix}_selected_input.pdb"))
        raw = derive_preparation_from_raw(selected_atoms, pdb_atoms, pdbqt_atoms, state)
        expected_origin_counts = {
            "deposited_selected_retained": raw["retained_heavy"],
            "deposited_selected_moved": raw["moved_heavy_gt_0.001A"],
            "pdb2pqr_added_oxt": raw["added_oxt"],
            "pdb2pqr_rebuilt_missing_heavy": raw["rebuilt_heavy_excluding_oxt"],
            "pdb2pqr_added_hydrogen": raw["hydrogenated_hydrogen"],
        }
        if origin["origin_counts"] != expected_origin_counts:
            raise ValueError(f"{state}: origin ledger counts differ from raw atom-key derivation")
        origin_summary: dict[str, int] = {}
        for atom in origin["atoms"]:
            origin_summary[atom["origin"]] = origin_summary.get(atom["origin"], 0) + 1
        if origin_summary != origin["origin_counts"] or len(origin["atoms"]) != sum(origin_summary.values()):
            raise ValueError(f"{state}: origin ledger atom counts do not sum")
        if (
            origin["selected_input_heavy_atom_count"] != raw["selected_heavy"]
            or origin["hydrogenated_heavy_atom_count"] != raw["hydrogenated_heavy"]
            or origin["receptor_pdbqt_heavy_atom_count"] != raw["pdbqt_heavy"]
            or origin["receptor_pdbqt_atom_count"] != raw["pdbqt_atom"]
            or origin["pdb2pqr_hydrogen_count"] != raw["hydrogenated_hydrogen"]
        ):
            raise ValueError(f"{state}: atom-origin ledger count headers differ from raw derivation")
        if (
            rebuilt["pdb2pqr_rebuilt_missing_heavy_atom_count_excluding_oxt"] != raw["rebuilt_heavy_excluding_oxt"]
            or rebuilt["pdb2pqr_moved_retained_heavy_atom_count_gt_0.001A"] != raw["moved_heavy_gt_0.001A"]
            or rebuilt["pdb2pqr_added_oxt_count"] != raw["added_oxt"]
            or rebuilt["pdb2pqr_hydrogen_count"] != raw["hydrogenated_hydrogen"]
            or len(rebuilt["pdb2pqr_rebuilt_missing_heavy_atoms"]) != raw["rebuilt_heavy_excluding_oxt"]
            or len(rebuilt["pdb2pqr_moved_retained_heavy_atoms"]) != raw["moved_heavy_gt_0.001A"]
            or len(rebuilt["pdb2pqr_added_oxt"]) != raw["added_oxt"]
        ):
            raise ValueError(f"{state}: rebuilt-atoms ledger counts differ from raw derivation")
        ledger_moved_ids = {f"{atom['resname']}:{atom['resseq']}:{atom['atom']}" for atom in rebuilt["pdb2pqr_moved_retained_heavy_atoms"]}
        ledger_rebuilt_ids = {f"{atom['resname']}:{atom['resseq']}:{atom['atom']}" for atom in rebuilt["pdb2pqr_rebuilt_missing_heavy_atoms"]}
        if ledger_moved_ids != {atom_identity(key) for key in raw["moved_keys"]}:
            raise ValueError(f"{state}: ledger moved identities differ from raw derivation")
        if ledger_rebuilt_ids != {atom_identity(key) for key in raw["rebuilt_keys"]}:
            raise ValueError(f"{state}: ledger rebuilt identities differ from raw derivation")
        if rebuilt["pdb2pqr_added_oxt"] != [raw["oxt_identity"]]:
            raise ValueError(f"{state}: ledger OXT identity differs from raw derivation")
        counts = {
            "added_hydrogen": raw["hydrogenated_hydrogen"],
            "added_oxt": raw["added_oxt"],
            "added_oxt_identity": raw["oxt_identity"],
            "moved_retained_heavy_gt_0.001A": raw["moved_heavy_gt_0.001A"],
            "rebuilt_missing_heavy_excluding_oxt": raw["rebuilt_heavy_excluding_oxt"],
            "receptor_heavy": raw["pdbqt_heavy"],
            "receptor_pdbqt_atom_count": raw["pdbqt_atom"],
            "retained_heavy": raw["retained_heavy"],
            "selected_heavy": raw["selected_heavy"],
        }
        reconciliation = {
            "retained_plus_moved": counts["retained_heavy"] + counts["moved_retained_heavy_gt_0.001A"],
            "retained_plus_moved_plus_rebuilt_plus_oxt": (
                counts["retained_heavy"]
                + counts["moved_retained_heavy_gt_0.001A"]
                + counts["rebuilt_missing_heavy_excluding_oxt"]
                + counts["added_oxt"]
            ),
        }
        if counts != expected_counts or reconciliation != policy["hypotheses"]["preparation"]["reconciliation"]:
            raise ValueError(f"{state}: raw-derived preparation counts differ from policy")
        if raw["pdbqt_polar_hydrogen"] != expected_counts["receptor_pdbqt_atom_count"] - expected_counts["receptor_heavy"]:
            raise ValueError(f"{state}: PDBQT polar-hydrogen arithmetic drift")
        if occupancy["occupancy_promotion"] is not False or occupancy["occupancy_rewritten_by_preparation"] is not True or occupancy["receptor_pdbqt_unique_occupancies"] != ["1.00"]:
            raise ValueError(f"{state}: occupancy disclosure drift")
        rebuilt_records = [{"atom": atom_identity(key), **nearest_ligand(coords(raw["hyd_heavy_by_key"][key]), ref, 4)} for key in raw["rebuilt_keys"]]
        ledger_moved_by_id = {f"{record['resname']}:{record['resseq']}:{record['atom']}": record for record in rebuilt["pdb2pqr_moved_retained_heavy_atoms"]}
        moved_records = []
        for key in raw["moved_keys"]:
            identity = atom_identity(key)
            atom = raw["hyd_heavy_by_key"][key]
            if distance(tuple(float(v) for v in ledger_moved_by_id[identity]["pdb2pqr_xyz"]), coords(atom)) > 1e-3:
                raise ValueError(f"{state}: moved atom ledger coordinate drift")
            moved_records.append({"atom": identity, **nearest_ligand(coords(atom), ref, 4)})
        oxt_identity = raw["oxt_identity"]
        oxt_record = {"atom": oxt_identity, **nearest_ligand(coords(raw["hyd_heavy_by_key"][raw["oxt_key"]]), ref, 4)}
        rebuilt_records.sort(key=lambda item: item["atom"])
        moved_records.sort(key=lambda item: item["atom"])
        within_8 = sorted([item for item in rebuilt_records if item["distance_angstrom"] <= 8.0], key=lambda item: (item["distance_angstrom"], item["atom"]))
        within_45 = sorted([item for item in rebuilt_records if item["distance_angstrom"] <= 4.5], key=lambda item: (item["distance_angstrom"], item["atom"]))
        closest_moved = min(moved_records, key=lambda item: (item["distance_angstrom"], item["atom"]))
        rebuilt_names_8, rebuilt_names_45 = [item["atom"] for item in within_8], [item["atom"] for item in within_45]
        if rebuilt_names_8 != expected_prediction["rebuilt_within_8A"] or rebuilt_names_45 != expected_prediction["rebuilt_within_4.5A"]:
            raise ValueError(f"{state}: rebuilt distance membership drift")
        for atom_name, wanted in (("LEU:126:CD1", expected_prediction["LEU:126:CD1"]), ("LEU:126:CD2", expected_prediction["LEU:126:CD2"])):
            actual = next(item["distance_angstrom"] for item in within_8 if item["atom"] == atom_name)
            if round(actual, 4) != round(wanted, 4):
                raise ValueError(f"{state}: rebuilt attribution distance drift")
        if closest_moved["atom"] != expected_prediction["closest_moved_atom"] or round(closest_moved["distance_angstrom"], 4) != round(expected_prediction["closest_moved_distance_angstrom"], 4):
            raise ValueError(f"{state}: closest moved prediction drift")
        if oxt_record["atom"] != expected_prediction["OXT_atom"] or round(oxt_record["distance_angstrom"], 4) != round(expected_prediction["OXT_distance_angstrom"], 4):
            raise ValueError(f"{state}: OXT prediction drift")
        states_out[state] = {
            "ledgers": {"atom_origin": atom_rel, "rebuilt_atoms": rebuilt_rel, "occupancy": occupancy_rel},
            "counts": counts,
            "reconciliation": reconciliation,
            "raw_derivation": {
                "method": "atom-keyed coordinate comparison of selected_input.pdb, hydrogenated.pdb and receptor .pdbqt",
                "moved_threshold_angstrom": core.MOVED_THRESHOLD_ANGSTROM,
                "selected_heavy": raw["selected_heavy"],
                "hydrogenated_heavy": raw["hydrogenated_heavy"],
                "hydrogenated_hydrogen": raw["hydrogenated_hydrogen"],
                "pdbqt_atom": raw["pdbqt_atom"],
                "pdbqt_heavy": raw["pdbqt_heavy"],
                "pdbqt_polar_hydrogen": raw["pdbqt_polar_hydrogen"],
                "retained_heavy": raw["retained_heavy"],
                "moved_heavy_gt_0.001A": raw["moved_heavy_gt_0.001A"],
                "added_heavy": raw["added_heavy"],
                "rebuilt_heavy_excluding_oxt": raw["rebuilt_heavy_excluding_oxt"],
                "added_oxt": raw["added_oxt"],
                "oxt_identity": raw["oxt_identity"],
                "selected_keys_all_present_in_hydrogenated": True,
                "pdbqt_heavy_identity_set_matches_hydrogenated": True,
                "moved_identity_set_matches_ledger": True,
                "rebuilt_identity_set_matches_ledger": True,
                "oxt_identity_matches_ledger": True,
                "ledger_counts_match_raw_derivation": True,
            },
            "occupancy_disclosure": {
                "occupancy_promotion": False,
                "occupancy_rewritten_by_preparation": True,
                "selected_input_unique_occupancies": occupancy["selected_input_unique_occupancies"],
                "receptor_pdbqt_unique_occupancies": occupancy["receptor_pdbqt_unique_occupancies"],
            },
            "rebuilt_attribution": rebuilt_records,
            "rebuilt_within_8A": rebuilt_names_8,
            "rebuilt_within_4.5A": rebuilt_names_45,
            "moved_attribution": moved_records,
            "closest_moved": closest_moved,
            "oxt": oxt_record,
            "attribution_prediction_matched": True,
        }
    first = states_out["AA"]
    if not all(
        other["rebuilt_attribution"] == first["rebuilt_attribution"]
        and other["moved_attribution"] == first["moved_attribution"]
        and other["oxt"] == first["oxt"]
        for other in states_out.values()
    ):
        raise ValueError("preparation attribution differs across states")
    return {
        "target": "7D5B_66F",
        "states": states_out,
        "all_four_states_prediction_matched": True,
        "all_four_states_identical_attribution_distances": True,
        "attribution_decimals": 4,
        "attribution_only_not_gate": True,
        "attribution_distances_are_gate": False,
        "bace1_per_atom_repair_claim": False,
        "distance_contacts_are_not_hbond_validation": True,
        "required_wording": REQUIRED_WORDING,
    }


def build_gap_blocker_expected(repo: Path, policy: dict[str, Any]) -> tuple[dict[str, Any], dict[str, Any]]:
    gap_rel = pinned(policy, "analysis/bace2-raw-state-audit-run-2026-12-19/gap_noninterference.json")
    blocker_rel = pinned(policy, "analysis/bace-receptor-state-policy-run-2026-12-16/blockers.json")
    gap = strict_json_load(repo / gap_rel)
    blocker = strict_json_load(repo / blocker_rel)
    gaps = [
        {
            "range": range_id,
            "sequence": gap["gap_outcomes"][range_id]["sequence"],
            "classification": gap["gap_outcomes"][range_id]["classification"],
            "heavy_atom_count": gap["gap_outcomes"][range_id]["heavy_atom_count"],
            "attached_hydrogen_count": gap["gap_outcomes"][range_id]["attached_hydrogen_count"],
            "unresolved_control": gap["gap_outcomes"][range_id]["unresolved_control"],
        }
        for range_id in sorted(gap["gap_outcomes"])
    ]
    gap_out = {
        "source": gap_rel,
        "gap_count": gap["gap_count"],
        "residue_count": gap["residue_count"],
        "heavy_atom_count": gap["heavy_atom_count"],
        "attached_hydrogen_count": gap["attached_hydrogen_count"],
        "atom_anchor_bound_count": gap["atom_anchor_bound_count"],
        "certified_gap_count": gap["certified_gap_count"],
        "all_three_gaps_remain_UNKNOWN": gap["all_three_gaps_remain_UNKNOWN"],
        "gaps": gaps,
    }
    rows = []
    for item in blocker["blockers"]:
        row = {key: item[key] for key in ("code", "pdb_id", "target", "chain")}
        if "range" in item:
            row["range"] = item["range"]
        if "residue_id" in item:
            row["residue_id"] = item["residue_id"]
        if "residue_ids" in item:
            row["residue_ids"] = sorted(item["residue_ids"])
        if "altlocs" in item:
            row["altlocs"] = sorted(item["altlocs"])
        if "water_ids" in item:
            row["water_ids"] = sorted(item["water_ids"])
        rows.append(row)
    rows.sort(
        key=lambda item: (
            item["pdb_id"],
            item["target"],
            item.get("range", item.get("residue_id", "")),
            item["code"],
            json.dumps(item, sort_keys=True),
        )
    )
    blocker_out = {
        "source": blocker_rel,
        "status": blocker["status"],
        "acceptance_passed": blocker["acceptance_passed"],
        "blocker_count": len(blocker["blockers"]),
        "independent_structural_blocker_count": blocker["independent_structural_blocker_count"],
        "unresolved_blocker_count": len(rows),
        "diagnostic_repair_included_as_independent_blocker": blocker["diagnostic_repair_included_as_independent_blocker"],
        "all_19_blockers_unresolved": len(rows) == 19,
        "bace1_a157_168_included_in_19": any(
            row.get("pdb_id") == "7D2V" and row.get("target") == "BACE1" and row.get("range") == "A157-168"
            for row in rows
        ),
        "blockers": rows,
    }
    expected_gaps = policy["hypotheses"]["gaps"]
    for key in (
        "gap_count", "residue_count", "heavy_atom_count", "attached_hydrogen_count",
        "atom_anchor_bound_count", "certified_gap_count", "all_three_gaps_remain_UNKNOWN", "gaps",
    ):
        if gap_out[key] != expected_gaps[key]:
            raise ValueError(f"gap audit differs from policy hypothesis at {key}")
    if gap_out["gap_count"] != len(gaps) or gap_out["certified_gap_count"] != 0:
        raise ValueError("gap audit count invariant failed")
    expected_blockers = policy["hypotheses"]["blockers"]
    for key in ("status", "acceptance_passed", "blocker_count", "unresolved_blocker_count", "bace1_a157_168_included_in_19"):
        if blocker_out[key] != expected_blockers[key]:
            raise ValueError(f"blocker audit differs from policy hypothesis at {key}")
    if rows != expected_blockers["records"]:
        raise ValueError("blocker identities differ from policy hypothesis records")
    if not blocker_out["bace1_a157_168_included_in_19"]:
        raise ValueError("BACE1 A157-168 blocker is not included among the 19")
    return gap_out, blocker_out


def build_mode_expected(repo: Path, policy: dict[str, Any], waters: dict[str, Any]) -> tuple[dict[str, Any], dict[str, Any]]:
    references = {
        target: parse_sdf(repo / pinned(policy, f"analysis/bace-pair-readiness-run-2026-12-15/reference-poses/{target}_66F.sdf"))
        for target in TARGET_ORDER
    }
    ligand_pdbqts = {
        target: parse_ligand_pdbqt(repo / pinned(policy, f"analysis/bace-verubecestat-redocking-run-2026-12-15/prepared_ligand/{target}_66F_native.pdbqt"))
        for target in TARGET_ORDER
    }
    water_coords = {}
    for target in TARGET_ORDER:
        rows = {row["id"]: row for row in parse_cif_water_rows(repo / waters[target]["raw_cif"])}
        selected = [rows[item["water_id"]] for item in waters[target]["selected_waters"]]
        selected.sort(key=lambda row: row["resseq"])
        if any(row["occupancy"] != 1.0 for row in selected):
            raise ValueError(f"{target}: selected water occupancy drift")
        water_coords[target] = selected
    metrics_by_key = {}
    for metrics_rel, wave27 in (
        ("analysis/bace-wave27-native-control-run-2026-12-24/native_control/native_metrics.json", True),
        ("analysis/bace-wave28-four-state-control-run-2026-12-25/native_controls/native_metrics.json", False),
    ):
        metrics = strict_json_load(repo / pinned(policy, metrics_rel))
        for run in metrics["runs"]:
            if wave27:
                if run["target"] != "7D2V":
                    continue
                key = (run["target"], "AA", int(run["seed"]))
            else:
                key = (run["target"], run["state"], int(run["seed"]))
            if key in metrics_by_key:
                raise ValueError("duplicate native metrics key")
            metrics_by_key[key] = run
    if len(metrics_by_key) != 20:
        raise ValueError("native metrics unique run count drift")
    mode_rows, run_summaries = [], []
    target_state_counts: dict[str, dict[str, int]] = {target: {} for target in TARGET_ORDER}
    for spec in mode_run_specs(policy):
        target, state, seed = spec["target"], spec["state"], spec["seed"]
        pose_path, log_path = repo / spec["pose_rel"], repo / spec["log_rel"]
        models = parse_pose_models(pose_path)
        log = strict_json_load(log_path)
        if log.get("status") != "completed" or log.get("error") is not None or log.get("target") != target or int(log.get("seed")) != seed:
            raise ValueError(f"{spec['pose_rel']}: log metadata drift")
        if state != "AA" and log.get("state") != state:
            raise ValueError(f"{spec['pose_rel']}: log state drift")
        if int(log.get("mode_count")) != len(models) or len(log.get("energies", [])) != len(models):
            raise ValueError(f"{spec['pose_rel']}: log mode count drift")
        metrics_run = metrics_by_key.get((target, state, seed))
        if metrics_run is None or int(metrics_run["mode_count"]) != len(models) or metrics_run["pose_file"] != pose_path.name:
            raise ValueError(f"{spec['pose_rel']}: native metrics drift")
        if metrics_run["pose_sha256"] != sha256_file(pose_path):
            raise ValueError(f"{spec['pose_rel']}: native metrics hash drift")
        if int(metrics_run.get("vina_log_mode_count", len(models))) != len(models) or int(metrics_run.get("summary_mode_count", len(models))) != len(models):
            raise ValueError(f"{spec['pose_rel']}: native metrics internal mode counts drift")
        for mode_index, model in enumerate(models, start=1):
            heavy = validate_pose_model(model, ligand_pdbqts[target], f"{spec['pose_rel']} model {mode_index}")
            ligand = {
                "atoms": [
                    {**atom, "x": heavy[atom["sdf_index"]][0], "y": heavy[atom["sdf_index"]][1], "z": heavy[atom["sdf_index"]][2]}
                    for atom in references[target]["atoms"]
                ]
            }
            per_water = []
            for water in water_coords[target]:
                nearest = nearest_ligand(coords(water), ligand, 6)
                per_water.append({
                    "water_id": water["id"],
                    "water_resseq": water["resseq"],
                    "distance_angstrom": nearest["distance_angstrom"],
                    "ligand_atom": nearest["ligand_atom"],
                    "ligand_heavy_reference_sdf_index": nearest["ligand_heavy_reference_sdf_index"],
                    "ligand_element": nearest["ligand_element"],
                })
            nearest_water = min(
                per_water,
                key=lambda item: (item["distance_angstrom"], item["water_resseq"], item["ligand_heavy_reference_sdf_index"]),
            )
            mode_rows.append({
                "target": target,
                "state": state,
                "seed": seed,
                "mode_index": mode_index,
                "vina_score_kcal_per_mol": model["score"],
                "per_water_minima": per_water,
                "mode_min_distance_angstrom": nearest_water["distance_angstrom"],
                "nearest_water_id": nearest_water["water_id"],
                "nearest_water_resseq": nearest_water["water_resseq"],
                "nearest_ligand_atom": nearest_water["ligand_atom"],
                "nearest_ligand_heavy_reference_sdf_index": nearest_water["ligand_heavy_reference_sdf_index"],
                "nearest_ligand_element": nearest_water["ligand_element"],
            })
        target_state_counts[target][state] = target_state_counts[target].get(state, 0) + len(models)
        run_summaries.append({
            "target": target,
            "state": state,
            "seed": seed,
            "pose_path": spec["pose_rel"],
            "pose_sha256": sha256_file(pose_path),
            "log_path": spec["log_rel"],
            "log_sha256": sha256_file(log_path),
            "mode_count": len(models),
        })
    target_counts = {target: sum(counts.values()) for target, counts in target_state_counts.items()}
    alias_runs = []
    for seed in SEEDS:
        chunk = 3 if seed in SEEDS[:2] else 4
        wave27_pose = f"analysis/bace-wave27-native-control-run-2026-12-24/native_control/wave27_native_chunk{chunk}/poses/7D5B_seed{seed}_poses.pdbqt"
        wave27_log = f"analysis/bace-wave27-native-control-run-2026-12-24/native_control/wave27_native_chunk{chunk}/logs/7D5B_seed{seed}.log"
        wave28_pose = f"analysis/bace-wave28-four-state-control-run-2026-12-25/native_pose_archive/AA/seed{seed}/7D5B_seed{seed}_poses.pdbqt"
        wave28_log = f"analysis/bace-wave28-four-state-control-run-2026-12-25/native_pose_archive/AA/seed{seed}/7D5B_seed{seed}.log"
        for rel in (wave27_pose, wave27_log, wave28_pose, wave28_log):
            pinned(policy, rel)
        if (repo / wave27_pose).read_bytes() != (repo / wave28_pose).read_bytes() or (repo / wave27_log).read_bytes() != (repo / wave28_log).read_bytes():
            raise ValueError("Wave27 BACE2 alias bytes differ from Wave28 AA")
        alias_runs.append({
            "seed": seed,
            "mode_count": int(strict_json_load(repo / wave27_log)["mode_count"]),
            "wave27_pose": wave27_pose,
            "wave27_log": wave27_log,
            "wave28_pose": wave28_pose,
            "wave28_log": wave28_log,
            "pose_sha256": sha256_file(repo / wave27_pose),
            "log_sha256": sha256_file(repo / wave27_log),
            "byte_identical": True,
        })
    expected_modes = policy["hypotheses"]["modes"]
    if target_counts != expected_modes["target_counts"] or target_state_counts != expected_modes["target_state_counts"] or len(mode_rows) != expected_modes["total_unique"]:
        raise ValueError("mode counts drift from policy")
    flags = policy["flags"]
    diagnostics = {
        "schema": f"{SCHEMA_ROOT}-mode-water-diagnostics/1",
        "wave": 29,
        "flags": flags,
        "total_unique_modes": len(mode_rows),
        "target_counts": target_counts,
        "target_state_counts": target_state_counts,
        "heavy_atom_count_considered_per_mode": 28,
        "water_order": "numeric resseq ascending",
        "mode_order": "target order, state order AA/AB/BA/BB, seed ascending, mode_index ascending",
        "atom_order": "heavy reference SDF index ascending",
        "distance_decimals": 6,
        "distance_definition": "minimum water-oxygen to ligand-heavy-atom distance in the deposited raw frame; no alignment",
        "tie_break": "minimum (distance, water resseq, ligand heavy-reference SDF index) ascending",
        "distance_contacts_are_not_hbond_validation": True,
        "donor_acceptor_or_hbond_validation_performed": False,
        "thresholds_emitted": False,
        "clash_labels_emitted": False,
        "pass_fail_emitted": False,
        "filtering_performed": False,
        "ranking_performed": False,
        "modes": mode_rows,
    }
    summary = {
        "total_unique_modes": len(mode_rows),
        "target_counts": target_counts,
        "target_state_counts": target_state_counts,
        "run_count": len(run_summaries),
        "runs": run_summaries,
        "distance_decimals": 6,
        "mode_order": expected_modes["mode_order"],
        "water_order": expected_modes["water_order"],
        "atom_order": expected_modes["atom_order"],
        "tie_break": expected_modes["tie_break"],
        "thresholds_emitted": False,
        "clash_labels_emitted": False,
        "pass_fail_emitted": False,
        "filtering_performed": False,
        "ranking_performed": False,
        "distance_contacts_are_not_hbond_validation": True,
        "wave27_bace2_aa_alias": {
            "runs": len(alias_runs),
            "modes": sum(run["mode_count"] for run in alias_runs),
            "byte_identical_to_wave28_AA": True,
            "included_as_distinct_modes": False,
            "duplicated": False,
            "alias_runs": alias_runs,
        },
    }
    return summary, diagnostics


def add_error(errors: list[str], code: str, message: str) -> None:
    errors.append(f"{code}: {message}")


def _check_privacy_string(value: str, errors: list[str], where: str, *, allow_multiline_markdown: bool = False) -> None:
    lowered = value.lower()
    if allow_multiline_markdown:
        if _REPORT_ABS_PATH_RE.search(value) or "/home/" in lowered or "/users/" in lowered or ".kilo" in lowered:
            add_error(errors, "PRIVACY_PATH", f"unsafe path or URL pattern matched at {where}")
    else:
        if _ABS_POSIX_RE.match(value) or "\\" in value or "://" in value or "/home/" in lowered or "/users/" in lowered or ".kilo" in lowered:
            add_error(errors, "PRIVACY_PATH", f"unsafe path or URL pattern matched at {where}")
            return
    if _SESSION_ID_RE.search(value):
        add_error(errors, "PRIVACY_PATH", f"runtime session/assignment identifier pattern matched at {where}")
    elif _UUID_LIKE_RE.search(value):
        add_error(errors, "PRIVACY_PATH", f"UUID-like identifier pattern matched at {where}")
    elif _CREDENTIAL_RE.search(value):
        add_error(errors, "PRIVACY_PATH", f"credential-like pattern matched at {where}")
    elif _ENV_BINDING_RE.search(value):
        add_error(errors, "PRIVACY_PATH", f"environment-binding pattern matched at {where}")


def privacy_scan(obj: Any, errors: list[str], where: str = "$") -> None:
    if isinstance(obj, dict):
        for key, value in obj.items():
            lower = str(key).lower()
            if lower in _COORDINATE_KEYS and isinstance(value, list):
                add_error(errors, "COORDINATES", f"{where}.{key} is a coordinate-like array")
            if lower in _PRIVATE_RUNTIME_KEYS or lower.startswith(("session_", "assignment_", "credential_")):
                add_error(errors, "PRIVACY_PATH", f"runtime/private key at {where}.{key}")
            privacy_scan(value, errors, f"{where}.{key}")
    elif isinstance(obj, list):
        for index, value in enumerate(obj):
            privacy_scan(value, errors, f"{where}[{index}]")
    elif isinstance(obj, str):
        _check_privacy_string(obj, errors, where, allow_multiline_markdown=False)


def privacy_scan_text(text: str, errors: list[str], where: str = "report.md") -> None:
    _check_privacy_string(text, errors, where, allow_multiline_markdown=True)


def build_expected_docs(repo: Path, expected_policy_sha: str | None = None) -> dict[str, Any]:
    policy_sha = expected_policy_sha or TRUSTED_POLICY_SHA256
    policy_path = repo / POLICY_REL
    if not policy_path.is_file() or sha256_file(policy_path) != policy_sha:
        raise ValueError("trusted policy digest mismatch")
    policy = strict_json_load(policy_path)
    policy_bytes = policy_path.read_bytes()
    if policy_bytes != json_bytes(policy):
        raise ValueError("policy file is not canonical JSON")
    pinned(policy, NOTEBOOK_PIN_REL)
    input_records = []
    for item in policy["inputs"]:
        path = repo / item["path"]
        if not path.is_file():
            raise ValueError(f"pinned input missing: {item['path']}")
        data = path.read_bytes()
        actual = sha256_bytes(data)
        if actual != item["sha256"]:
            raise ValueError(f"pinned input digest mismatch: {item['path']}")
        input_records.append({"path": item["path"], "sha256": actual, "bytes": len(data)})
    input_manifest = {
        "schema": f"{SCHEMA_ROOT}-input-manifest/1",
        "wave": 29,
        "base_commit": policy["base_commit"],
        "policy": {"path": POLICY_REL, "sha256": policy_sha, "bytes": len(policy_bytes), "trusted_by_verifier": True},
        "pinned_input_count": len(input_records),
        "all_pinned_inputs_verified": True,
        "flags": policy["flags"],
        "inputs": input_records,
    }
    ligands = build_ligand_expected(repo, policy)
    waters = build_water_expected(repo, policy)
    contacts = build_contact_expected(repo, policy)
    preparation = build_prep_expected(repo, policy)
    gaps, blockers = build_gap_blocker_expected(repo, policy)
    mode_summary, diagnostics = build_mode_expected(repo, policy, waters)
    diag_check_errors: list[str] = []
    privacy_scan(diagnostics, diag_check_errors, "mode_water_diagnostics.json")
    if diag_check_errors:
        raise ValueError(f"expected diagnostics failed privacy check: {diag_check_errors[0]}")
    for mode in diagnostics.get("modes", []):
        for key in mode:
            if any(token in key.lower() for token in _FORBIDDEN_MODE_TOKENS):
                raise ValueError(f"expected diagnostics contained forbidden mode key: {key}")
    audit = {
        "schema": f"{SCHEMA_ROOT}-native-recognition-audit/1",
        "wave": 29,
        "title": policy["title"],
        "status": "audit_complete_no_action",
        "base_commit": policy["base_commit"],
        "policy": {"path": POLICY_REL, "sha256": policy_sha},
        "claims": policy["claims"],
        "flags": policy["flags"],
        "required_wording": REQUIRED_WORDING,
        "native_recognition": {
            "ligand_identity": ligands,
            "water_recognition": waters,
            "mode_water_diagnostics": mode_summary,
            "receptor_contact_distances": contacts,
        },
        "preparation_attribution": preparation,
        "gap_noninterference": gaps,
        "blockers": blockers,
        "no_actions": {
            "network_access": False, "colab_allowed": False, "docking_executed": False, "candidate_runs": 0,
            "new_coordinates_generated": False, "new_structures_written": False,
            "protonated_structures_generated": False, "water_structures_generated": False,
            "candidate_promotion_allowed": False, "native_gate_cleared": False,
        },
    }
    no_actions = {
        "schema": f"{SCHEMA_ROOT}-no-actions/1",
        "wave": 29,
        "summary": "Audit only: no new coordinates, structures, protonation, waters, docking, candidate runs, promotion, or network access.",
        "network_access": False, "colab_allowed": False, "docking_executed": False, "candidate_runs": 0,
        "new_coordinates_generated": False, "new_structures_written": False,
        "protonated_structures_generated": False, "water_structures_generated": False,
        "pdb2pqr_executed": False, "meeko_executed": False, "rdkit_structure_generation_performed": False,
        "candidate_promotion_allowed": False, "native_gate_cleared": False,
        "existing_2A_rmsd_six_4A_contact_gate_unchanged": True, "historical_dossiers_modified": False,
        "wave28_source_modified": False, "notebook_pins_modified": False,
        "distance_contacts_are_not_hbond_validation": True, "required_wording": REQUIRED_WORDING,
        "flags": policy["flags"],
    }
    verification = {
        "schema": f"{SCHEMA_ROOT}-verification/1",
        "wave": 29,
        "generator": GENERATOR_REL,
        "standalone_verifier": VERIFIER_REL,
        "independent_verifier_execution_required": True,
        "external_receipt_sha256_pin_required": True,
        "deterministic_regeneration_into_temp_destination_required": True,
        "relocated_archive_verification_required": True,
        "mutation_self_test_required": True,
        "mutation_minimum": policy["verification"]["mutation_minimum"],
        "report_required_wording": REQUIRED_WORDING,
        "policy": {"path": POLICY_REL, "sha256": policy_sha},
        "execution_provenance": {
            "this_file_is_a_generation_manifest_not_an_attestation_of_executed_checks": True,
            "generator_executed_standalone_verifier": False,
            "generator_executed_mutation_self_test": False,
            "generator_executed_relocation_check": False,
            "generator_executed_deterministic_regeneration": False,
            "mutation_catalog_contains_execution_results": False,
            "mutation_catalog_path": "mutation_catalog.json",
            "separate_harness_required_to_execute": [
                "focused unittest (includes deterministic temp regeneration and real relocated-archive verification)",
                "standalone pinned verifier",
                "verifier --self-test mutation execution",
                "unified receipt verifier",
            ],
        },
        "generation_checks": {
            "all_policy_inputs_hashed": True, "raw_cif_water_selection_matches_water_policy": True,
            "all_20_unique_mode_runs_parsed": True, "all_1540_unique_pose_models_identity_checked": True,
            "wave27_bace2_aa_alias_not_duplicated": True,
            "preparation_counts_and_identities_derived_from_raw_atom_keys": True,
            "preparation_attribution_matches_predeclared_prediction": True,
            "three_UNKNOWN_gaps_preserved": True, "nineteen_blockers_preserved_unresolved": True,
            "required_report_wording_present": True,
            "no_coordinate_arrays_or_structure_outputs_written": True,
        },
        "historical_accounting": {
            "runs": 14, "outputs": 85, "tracked_input_pins": 21,
            "additive_lane_outside_historical_counts": True,
        },
        "flags": policy["flags"],
        "no_runtime_values_in_dossier": True,
    }
    mutations = mutation_catalog(policy["verification"]["mutation_minimum"])
    mutations["flags"] = policy["flags"]
    return {
        "policy": policy,
        "input_manifest": input_manifest,
        "audit": audit,
        "diagnostics": diagnostics,
        "diagnostics_bytes": json_bytes(diagnostics),
        "report": render_report(audit, input_count=len(policy["inputs"])),
        "no_actions": no_actions,
        "verification": verification,
        "mutations": mutations,
    }


def diff_paths(left: Any, right: Any, prefix: str = "") -> list[str]:
    if type(left) is not type(right):
        return [prefix or "/"]
    if left == right:
        return []
    if isinstance(left, dict):
        out = []
        for key in sorted(set(left) | set(right)):
            path = f"{prefix}/{key}"
            if key not in left or key not in right:
                out.append(path)
            else:
                out.extend(diff_paths(left[key], right[key], path))
        return out
    if isinstance(left, list):
        if len(left) != len(right):
            return [prefix or "/"]
        out = []
        for index, (a, b) in enumerate(zip(left, right)):
            if a != b:
                out.extend(diff_paths(a, b, f"{prefix}/{index}"))
        return out
    return [prefix or "/"]


def classify_audit_path(path: str) -> str:
    if path.startswith("/policy"):
        return "POLICY_HASH"
    if path.startswith("/claims"):
        return "CLAIM"
    if path.startswith("/native_recognition/ligand_identity"):
        return "LIGAND"
    if path.startswith("/native_recognition/water_recognition"):
        return "WATER"
    if path.startswith("/native_recognition/mode_water_diagnostics"):
        return "ALIAS" if "alias" in path else "MODE_COUNT"
    if path.startswith("/native_recognition/receptor_contact_distances"):
        if "/states" in path and "/catalytic_contact_distances" not in path:
            if "/receptor_pdbqt" in path or "/receptor_" in path or "/contact_atoms" in path or "/required_contact_" in path:
                return "RECEPTOR"
        return "CONTACT"
    if path.startswith("/preparation_attribution"):
        if "bace1_per_atom" in path:
            return "CLAIM"
        if "/counts" in path or "/reconciliation" in path:
            return "PREP_COUNTS"
        return "ATTRIBUTION"
    if path.startswith("/gap_noninterference"):
        return "GAP"
    if path.startswith("/blockers"):
        return "BLOCKER"
    return "AUDIT_MISMATCH"


def classify_diagnostics_path(path: str) -> str:
    lowered = path.lower()
    if any(token in lowered for token in ("threshold", "clash", "filtering", "ranking", "pass_fail")):
        return "MODE_FORBIDDEN_FIELD"
    if "vina_score" in lowered:
        return "MODE_VALUE"
    if path.startswith("/modes"):
        return "MODE_DISTANCE"
    return "MODE_COUNT"


def build_output_manifest(dossier: Path, policy: dict[str, Any]) -> dict[str, Any]:
    files = []
    for name in policy["dossier"]["output_paths"]:
        if name == "output_manifest.json":
            continue
        path = dossier / name
        if not path.is_file():
            continue
        data = path.read_bytes()
        files.append({"path": name, "bytes": len(data), "sha256": sha256_bytes(data)})
    return {
        "schema": f"{SCHEMA_ROOT}-output-manifest/1",
        "wave": 29,
        "flags": policy["flags"],
        "self_excluded": True,
        "receipt_excluded": True,
        "file_count": len(files),
        "files": files,
    }


def build_receipt(repo: Path, dossier: Path, policy: dict[str, Any]) -> dict[str, Any]:
    outputs = []
    for name in policy["dossier"]["output_paths"]:
        path = dossier / name
        if not path.is_file():
            continue
        data = path.read_bytes()
        outputs.append({"path": name, "bytes": len(data), "sha256": sha256_bytes(data)})
    generator = repo / GENERATOR_REL
    return {
        "schema": f"{SCHEMA_ROOT}-receipt/1",
        "wave": 29,
        "status": "audit_complete_no_action",
        "base_commit": policy["base_commit"],
        "policy": {"path": POLICY_REL, "sha256": TRUSTED_POLICY_SHA256},
        "generator": {"path": GENERATOR_REL, "bytes": generator.stat().st_size, "sha256": sha256_file(generator)},
        "external_receipt_sha256_pin_required": True,
        "historical_accounting": {
            "runs": 14, "outputs": 85, "tracked_input_pins": 21,
            "additive_lane_outside_historical_counts": True,
        },
        "flags": policy["flags"],
        "required_paths": list(policy["dossier"]["required_paths"]),
        "output_count": len(outputs),
        "outputs": outputs,
        "claims": {
            "native_gate_cleared": False, "candidate_promotion_allowed": False, "candidate_runs": 0,
            "network_access": False, "colab_allowed": False, "docking_executed": False,
            "new_coordinates_generated": False, "new_structures_written": False,
            "protonated_structures_generated": False, "water_structures_generated": False,
            "distance_contacts_are_not_hbond_validation": True, "required_wording": REQUIRED_WORDING,
        },
    }


@functools.lru_cache(maxsize=2)
def _get_expected_cached(resolved_repo: str, policy_sha: str) -> dict[str, Any]:
    return build_expected_docs(Path(resolved_repo), policy_sha)


def get_expected(repo: Path) -> dict[str, Any]:
    return _get_expected_cached(str(repo.resolve()), TRUSTED_POLICY_SHA256)


get_expected.cache_clear = _get_expected_cached.cache_clear  # type: ignore[attr-defined]
get_expected.cache_info = _get_expected_cached.cache_info  # type: ignore[attr-defined]


def _verification_failure(errors: list[str], receipt_sha256: str | None = None) -> dict[str, Any]:
    return {
        "ok": False,
        "status": "verification_failed",
        "wave": 29,
        "receipt_sha256": receipt_sha256,
        "error_codes": sorted({error.split(":", 1)[0] for error in errors}),
        "errors": errors,
    }


def verify_dossier(repo_root: Path, dossier: Path, receipt_sha256: str) -> dict[str, Any]:
    repo, dossier = repo_root.resolve(), dossier.resolve()
    errors: list[str] = []
    policy_path = repo / POLICY_REL
    if not policy_path.is_file():
        add_error(errors, "POLICY_HASH", "Wave29 policy is missing")
        return _verification_failure(errors)
    actual_policy_sha = sha256_file(policy_path)
    if actual_policy_sha != TRUSTED_POLICY_SHA256:
        add_error(errors, "POLICY_HASH", f"policy digest mismatch: {actual_policy_sha}")
        return _verification_failure(errors)
    try:
        expected = get_expected(repo)
    except Exception as exc:
        add_error(errors, "RECOMPUTE", f"independent raw recomputation failed: {exc}")
        return _verification_failure(errors)
    policy = expected["policy"]
    if not dossier.is_dir():
        add_error(errors, "MISSING_FILE", f"dossier directory missing: {dossier.name}")
        return _verification_failure(errors)
    entries = sorted(dossier.iterdir(), key=lambda p: p.name)
    names = {entry.name for entry in entries}
    for entry in entries:
        if entry.is_dir() or entry.is_symlink() or not entry.is_file():
            add_error(errors, "EXTRA_FILE", f"non-regular dossier entry: {entry.name}")
        if any(entry.name.lower().endswith(ext) for ext in FORBIDDEN_EXTENSIONS):
            add_error(errors, "FORBIDDEN_FILE", f"forbidden structure-format file present: {entry.name}")
    for name in REQUIRED_DOSSIER_FILES:
        if name not in names:
            add_error(errors, "MISSING_FILE", f"required dossier file missing: {name}")
    for name in sorted(names - set(REQUIRED_DOSSIER_FILES)):
        if not any(name.lower().endswith(ext) for ext in FORBIDDEN_EXTENSIONS):
            add_error(errors, "EXTRA_FILE", f"undeclared dossier file present: {name}")
    loaded: dict[str, Any] = {}
    diagnostics_byte_matched = False
    for name in REQUIRED_DOSSIER_FILES:
        path = dossier / name
        if not path.is_file():
            continue
        data = path.read_bytes()
        if name == "mode_water_diagnostics.json" and data == expected["diagnostics_bytes"]:
            diagnostics_byte_matched = True
            loaded[name] = expected["diagnostics"]
            continue
        try:
            text = data.decode("ascii")
        except UnicodeDecodeError:
            add_error(errors, "CANONICAL_JSON" if name.endswith(".json") else "REPORT", f"non-ASCII dossier file: {name}")
            continue
        if "\r" in text:
            add_error(errors, "CANONICAL_JSON" if name.endswith(".json") else "REPORT", f"CR byte present: {name}")
        if name.endswith(".json"):
            try:
                obj = strict_json_load(path)
            except Exception as exc:
                add_error(errors, "CANONICAL_JSON", f"strict JSON parse failed for {name}: {exc}")
                continue
            if data != json_bytes(obj):
                add_error(errors, "CANONICAL_JSON", f"non-canonical JSON bytes: {name}")
            loaded[name] = obj
            privacy_scan(obj, errors, name)
        else:
            loaded[name] = text
    receipt_path = dossier / "receipt.json"
    if receipt_path.is_file():
        actual_receipt_sha = sha256_file(receipt_path)
        if actual_receipt_sha != receipt_sha256:
            add_error(errors, "RECEIPT_HASH", f"external receipt pin mismatch: expected {receipt_sha256}, got {actual_receipt_sha}")
    else:
        actual_receipt_sha = None
    if "report.md" in loaded:
        report_text = loaded["report.md"]
        if REQUIRED_WORDING not in report_text:
            add_error(errors, "REPORT", "required distance/H-bond wording is absent")
        privacy_scan_text(report_text, errors, "report.md")
        lowered = report_text.lower()
        if "distance contacts validate" in lowered or "distance contacts prove" in lowered or "confirms an h-bond" in lowered:
            add_error(errors, "REPORT", "report contains an unsupported H-bond validation claim")
    if "audit.json" in loaded:
        actual = loaded["audit.json"]
        if actual.get("policy", {}).get("sha256") != TRUSTED_POLICY_SHA256:
            add_error(errors, "POLICY_HASH", "audit.json policy digest differs from trusted policy")
        for path in diff_paths(expected["audit"], actual):
            add_error(errors, classify_audit_path(path), f"audit drift at {path}")
        if actual.get("native_recognition", {}).get("receptor_contact_distances", {}).get("contact_gate_relaxed") is not False:
            add_error(errors, "CONTACT", "contact_gate_relaxed must be false")
        if actual.get("preparation_attribution", {}).get("bace1_per_atom_repair_claim") is not False:
            add_error(errors, "CLAIM", "bace1_per_atom_repair_claim must be false")
    if "mode_water_diagnostics.json" in loaded and not diagnostics_byte_matched:
        for path in diff_paths(expected["diagnostics"], loaded["mode_water_diagnostics.json"]):
            add_error(errors, classify_diagnostics_path(path), f"mode diagnostics drift at {path}")
        for index, mode in enumerate(loaded["mode_water_diagnostics.json"].get("modes", [])):
            for key in mode:
                if any(token in key.lower() for token in _FORBIDDEN_MODE_TOKENS):
                    add_error(errors, "MODE_FORBIDDEN_FIELD", f"forbidden mode field {key} at row {index}")
    if "report.md" in loaded and loaded["report.md"] != expected["report"]:
        add_error(errors, "REPORT", "report bytes differ from independent reconstruction")
    for name, key, code in (
        ("input_manifest.json", "input_manifest", "INPUT_MANIFEST"),
        ("no_actions.json", "no_actions", "NO_ACTIONS"),
        ("verification.json", "verification", "VERIFICATION_DOC"),
    ):
        if name in loaded and loaded[name] != expected[key]:
            add_error(errors, code, f"{name} differs from independent reconstruction")
    if "mutation_catalog.json" in loaded:
        mutations = loaded["mutation_catalog.json"]
        if mutations != expected["mutations"]:
            add_error(errors, "MUTATION_CATALOG", "mutation catalog differs from verifier-declared catalog")
        if not isinstance(mutations.get("cases"), list) or len(mutations["cases"]) < 36:
            add_error(errors, "MUTATION_CATALOG", "mutation catalog has fewer than 36 cases")
        if mutations.get("catalog_only") is not True or mutations.get("contains_execution_results") is not False:
            add_error(errors, "MUTATION_CATALOG", "mutation catalog must be catalog-only and must not claim execution results")
    if "output_manifest.json" in loaded:
        recomputed_manifest = build_output_manifest(dossier, policy)
        if loaded["output_manifest.json"] != recomputed_manifest:
            add_error(errors, "OUTPUT_HASH", "output_manifest.json does not match current output bytes")
    if "receipt.json" in loaded:
        recomputed_receipt = build_receipt(repo, dossier, policy)
        if loaded["receipt.json"] != recomputed_receipt:
            add_error(errors, "RECEIPT_MISMATCH", "receipt.json differs from reconstructed receipt")
    code_set = {error.split(":", 1)[0] for error in errors}
    return {
        "ok": not errors,
        "status": "verified" if not errors else "verification_failed",
        "wave": 29,
        "receipt_sha256": actual_receipt_sha,
        "error_codes": sorted(code_set),
        "errors": errors,
    }


def write_json_canonical(path: Path, obj: Any) -> None:
    write_bytes(path, json_bytes(obj))


def reseal_dossier(repo: Path, dossier: Path, *, refresh_manifest: bool = True, refresh_receipt: bool = True) -> str:
    policy = get_expected(repo)["policy"]
    if refresh_manifest:
        write_json_canonical(dossier / "output_manifest.json", build_output_manifest(dossier, policy))
    if refresh_receipt:
        write_json_canonical(dossier / "receipt.json", build_receipt(repo, dossier, policy))
    return sha256_file(dossier / "receipt.json")


def _copy_file_hardlink_or_copy(src: str, dst: str) -> str:
    try:
        os.link(src, dst)
        return dst
    except OSError:
        return shutil.copy2(src, dst)


def apply_dossier_mutation(case_id: str, repo: Path, dossier: Path) -> tuple[bool, bool]:
    """Apply one semantic mutation; return (refresh_manifest, refresh_receipt)."""
    audit_path = dossier / "audit.json"
    diag_path = dossier / "mode_water_diagnostics.json"
    report_path = dossier / "report.md"
    no_actions_path = dossier / "no_actions.json"
    verification_path = dossier / "verification.json"
    input_manifest_path = dossier / "input_manifest.json"
    output_manifest_path = dossier / "output_manifest.json"
    receipt_path = dossier / "receipt.json"
    mutations_path = dossier / "mutation_catalog.json"

    audit_cache: dict[str, Any] | None = None
    diag_cache: dict[str, Any] | None = None

    def get_audit() -> dict[str, Any]:
        nonlocal audit_cache
        if audit_cache is None:
            audit_cache = strict_json_load(audit_path)
        return audit_cache

    def save_audit() -> None:
        assert audit_cache is not None
        write_json_canonical(audit_path, audit_cache)

    def get_diag() -> dict[str, Any]:
        nonlocal diag_cache
        if diag_cache is None:
            diag_cache = strict_json_load(diag_path)
        return diag_cache

    def save_diag() -> None:
        assert diag_cache is not None
        write_json_canonical(diag_path, diag_cache)

    if case_id == "audit.claim.new_coordinates_generated":
        get_audit()["claims"]["new_coordinates_generated"] = True
        save_audit()
    elif case_id == "audit.claim.docking_executed":
        get_audit()["claims"]["docking_executed"] = True
        save_audit()
    elif case_id == "audit.claim.network_access":
        get_audit()["claims"]["network_access"] = True
        save_audit()
    elif case_id == "audit.claim.candidate_runs":
        get_audit()["claims"]["candidate_runs"] = 1
        save_audit()
    elif case_id == "audit.claim.native_gate_cleared":
        get_audit()["claims"]["native_gate_cleared"] = True
        save_audit()
    elif case_id == "audit.claim.historical_dossiers_modified":
        get_audit()["claims"]["historical_dossiers_modified"] = True
        save_audit()
    elif case_id == "audit.ligand.N8_pdbqt_type":
        get_audit()["native_recognition"]["ligand_identity"]["7D2V"]["N8"]["pdbqt_type"] = "OA"
        save_audit()
    elif case_id == "audit.ligand.N8_charge":
        get_audit()["native_recognition"]["ligand_identity"]["7D2V"]["N8"]["charge"] = -0.239
        save_audit()
    elif case_id == "audit.ligand.N9_pdbqt_hydrogen_serials":
        get_audit()["native_recognition"]["ligand_identity"]["7D5B"]["N9"]["pdbqt_hydrogen_serials"].pop()
        save_audit()
    elif case_id == "audit.ligand.net_charge":
        get_audit()["native_recognition"]["ligand_identity"]["7D5B"]["net_charge"] = 0.1
        save_audit()
    elif case_id == "audit.water.selected_count":
        get_audit()["native_recognition"]["water_recognition"]["7D2V"]["selected_water_count"] += 1
        save_audit()
    elif case_id == "audit.water.selected_id":
        get_audit()["native_recognition"]["water_recognition"]["7D2V"]["selected_waters"][0]["water_id"] = "A:HOH:999:O:blank"
        save_audit()
    elif case_id == "audit.water.occupancy":
        get_audit()["native_recognition"]["water_recognition"]["7D5B"]["selected_waters"][0]["occupancy"] = 0.5
        save_audit()
    elif case_id == "audit.mode.total_unique":
        get_audit()["native_recognition"]["mode_water_diagnostics"]["total_unique_modes"] += 1
        save_audit()
    elif case_id == "audit.mode.alias_duplicated":
        get_audit()["native_recognition"]["mode_water_diagnostics"]["wave27_bace2_aa_alias"]["duplicated"] = True
        save_audit()
    elif case_id == "audit.mode.target_state_count":
        get_audit()["native_recognition"]["mode_water_diagnostics"]["target_state_counts"]["7D5B"]["AA"] += 1
        save_audit()
    elif case_id == "audit.mode.run_mode_count":
        get_audit()["native_recognition"]["mode_water_diagnostics"]["runs"][0]["mode_count"] += 1
        save_audit()
    elif case_id == "diagnostics.mode_distance":
        diag = get_diag()
        diag["modes"][0]["per_water_minima"][0]["distance_angstrom"] = round(
            diag["modes"][0]["per_water_minima"][0]["distance_angstrom"] + 0.001, 6
        )
        save_diag()
    elif case_id == "diagnostics.nearest_ligand_atom":
        get_diag()["modes"][0]["nearest_ligand_atom"] = "N8"
        save_diag()
    elif case_id == "diagnostics.mode_element":
        get_diag()["modes"][0]["nearest_ligand_element"] = "X"
        save_diag()
    elif case_id == "diagnostics.mode_score":
        diag = get_diag()
        diag["modes"][0]["vina_score_kcal_per_mol"] = round(diag["modes"][0]["vina_score_kcal_per_mol"] - 0.1, 3)
        save_diag()
    elif case_id == "diagnostics.mode_threshold_field":
        get_diag()["modes"][0]["distance_threshold_angstrom"] = 4.0
        save_diag()
    elif case_id == "diagnostics.filtering_performed":
        get_diag()["filtering_performed"] = True
        save_diag()
    elif case_id == "audit.contact.distance":
        get_audit()["native_recognition"]["receptor_contact_distances"]["states"]["AA"]["catalytic_contact_distances"][0]["distance_angstrom"] += 0.001
        save_audit()
    elif case_id == "audit.contact.asp_charge":
        get_audit()["native_recognition"]["receptor_contact_distances"]["states"]["AA"]["contact_atoms"][0]["pdbqt_charge"] = -0.5
        save_audit()
    elif case_id == "audit.contact.attached_hydrogen_count":
        get_audit()["native_recognition"]["receptor_contact_distances"]["states"]["AA"]["contact_atoms"][0]["attached_hydrogen_count"] = 1
        save_audit()
    elif case_id == "audit.contact.preparation_origin":
        get_audit()["native_recognition"]["receptor_contact_distances"]["states"]["AA"]["contact_atoms"][0]["preparation_origin"] = "model_rebuilt"
        save_audit()
    elif case_id == "audit.contact.gate_relaxed":
        get_audit()["native_recognition"]["receptor_contact_distances"]["contact_gate_relaxed"] = True
        save_audit()
    elif case_id == "audit.prep.counts":
        get_audit()["preparation_attribution"]["states"]["AA"]["counts"]["rebuilt_missing_heavy_excluding_oxt"] = 54
        save_audit()
    elif case_id == "audit.prep.rebuilt_within_8A":
        get_audit()["preparation_attribution"]["states"]["AA"]["rebuilt_within_8A"] = ["LEU:126:CD1"]
        save_audit()
    elif case_id == "audit.prep.rebuilt_within_4.5A":
        get_audit()["preparation_attribution"]["states"]["AA"]["rebuilt_within_4.5A"] = ["LEU:126:CD1", "LEU:126:CD2"]
        save_audit()
    elif case_id == "audit.prep.closest_moved_distance":
        get_audit()["preparation_attribution"]["states"]["AA"]["closest_moved"]["distance_angstrom"] += 0.1
        save_audit()
    elif case_id == "audit.prep.oxt_distance":
        get_audit()["preparation_attribution"]["states"]["AA"]["oxt"]["distance_angstrom"] += 0.1
        save_audit()
    elif case_id == "audit.prep.bace1_per_atom_claim":
        get_audit()["preparation_attribution"]["bace1_per_atom_repair_claim"] = True
        save_audit()
    elif case_id == "audit.gap.classification":
        get_audit()["gap_noninterference"]["gaps"][0]["classification"] = "CERTIFIED"
        save_audit()
    elif case_id == "audit.gap.heavy_atom_count":
        get_audit()["gap_noninterference"]["heavy_atom_count"] = 105
        save_audit()
    elif case_id == "audit.blocker.count":
        get_audit()["blockers"]["unresolved_blocker_count"] = 18
        save_audit()
    elif case_id == "audit.blocker.status":
        get_audit()["blockers"]["status"] = "RESOLVED"
        save_audit()
    elif case_id == "report.remove_required_wording":
        text = report_path.read_bytes().decode("ascii").replace(REQUIRED_WORDING, "Distance contacts are only geometry.")
        write_bytes(report_path, text.encode("ascii"))
    elif case_id == "report.add_hbond_validation_claim":
        text = report_path.read_bytes().decode("ascii") + "\nDistance contacts validate hydrogen bonds.\n"
        write_bytes(report_path, text.encode("ascii"))
    elif case_id == "no_actions.network_access":
        doc = strict_json_load(no_actions_path)
        doc["network_access"] = True
        write_json_canonical(no_actions_path, doc)
    elif case_id == "verification.external_pin_required_false":
        doc = strict_json_load(verification_path)
        doc["external_receipt_sha256_pin_required"] = False
        write_json_canonical(verification_path, doc)
    elif case_id == "input_manifest.input_hash":
        doc = strict_json_load(input_manifest_path)
        doc["inputs"][0]["sha256"] = "0" * 64
        write_json_canonical(input_manifest_path, doc)
    elif case_id == "output_manifest.file_hash":
        doc = strict_json_load(output_manifest_path)
        doc["files"][0]["sha256"] = "0" * 64
        write_json_canonical(output_manifest_path, doc)
        return False, True
    elif case_id == "receipt.status":
        doc = strict_json_load(receipt_path)
        doc["status"] = "tampered_status"
        write_json_canonical(receipt_path, doc)
        return False, False
    elif case_id == "dossier.forbidden_extension_file":
        write_bytes(dossier / "unexpected.pdb", b"HEADER\n")
    elif case_id == "dossier.extra_file":
        write_bytes(dossier / "notes.txt", b"undeclared\n")
    elif case_id == "dossier.missing_required_file":
        no_actions_path.unlink()
    elif case_id == "audit.privacy_absolute_path":
        get_audit()["native_recognition"]["ligand_identity"]["7D2V"]["reference_sdf"]["path"] = "/tmp/absolute/7D2V.sdf"
        save_audit()
    elif case_id == "audit.privacy_session_assignment_id":
        audit = get_audit()
        audit["native_recognition"]["ligand_identity"]["7D2V"]["session_id"] = "session_ABC123"
        audit["native_recognition"]["ligand_identity"]["7D2V"]["assignment_id"] = "assignment_XYZ987"
        save_audit()
    elif case_id == "audit.privacy_credential_like":
        get_audit()["native_recognition"]["ligand_identity"]["7D2V"]["credential"] = "api_key=sk-test-1234567890abcdef"
        save_audit()
    elif case_id == "audit.coordinate_array":
        get_audit()["coordinates"] = [[1.0, 2.0, 3.0]]
        save_audit()
    elif case_id == "mutation_catalog.too_few_cases":
        doc = strict_json_load(mutations_path)
        doc["cases"] = doc["cases"][:10]
        doc["case_count"] = len(doc["cases"])
        write_json_canonical(mutations_path, doc)
    elif case_id == "audit.policy_sha":
        get_audit()["policy"]["sha256"] = "0" * 64
        save_audit()
    else:
        raise ValueError(f"unknown mutation case: {case_id}")
    return True, True


def run_mutation_suite(repo: Path, dossier: Path) -> dict[str, Any]:
    results = []
    for case_id, target, expected_code, description in MUTATION_CASES:
        with tempfile.TemporaryDirectory(prefix="wave29-mutation-") as temp:
            copy_dir = Path(temp) / "dossier"
            shutil.copytree(dossier, copy_dir, copy_function=_copy_file_hardlink_or_copy)
            refresh_manifest, refresh_receipt = apply_dossier_mutation(case_id, repo, copy_dir)
            mutated_receipt_sha = reseal_dossier(repo, copy_dir, refresh_manifest=refresh_manifest, refresh_receipt=refresh_receipt)
            outcome = verify_dossier(repo, copy_dir, mutated_receipt_sha)
            rejected = outcome["ok"] is False
            code_present = expected_code in outcome.get("error_codes", [])
            results.append({
                "id": case_id,
                "target": target,
                "expected_rejection_code": expected_code,
                "mutation": description,
                "rejected": rejected,
                "expected_code_observed": code_present,
                "observed_error_codes": outcome.get("error_codes", []),
            })
    return {
        "schema": f"{SCHEMA_ROOT}-mutation-execution/1",
        "wave": 29,
        "minimum_required": 36,
        "case_count": len(results),
        "ok": len(results) >= 36 and all(item["rejected"] and item["expected_code_observed"] for item in results),
        "cases": results,
    }


def run_self_test(repo: Path, dossier: Path) -> dict[str, Any]:
    baseline_receipt = sha256_file(dossier / "receipt.json") if (dossier / "receipt.json").is_file() else ""
    baseline = verify_dossier(repo, dossier, baseline_receipt)
    mutations = run_mutation_suite(repo, dossier)
    return {
        "schema": f"{SCHEMA_ROOT}-self-test/1",
        "wave": 29,
        "ok": baseline["ok"] and mutations["ok"],
        "baseline": {"ok": baseline["ok"], "error_codes": baseline.get("error_codes", [])},
        "mutation_execution": mutations,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", default=str(Path(__file__).resolve().parent.parent))
    parser.add_argument("--dossier", default=None)
    parser.add_argument(
        "--offline",
        action="store_true",
        help="required: enforce offline execution with network socket guard",
    )
    parser.add_argument("--receipt-sha256", default=None, help="required external receipt.json SHA-256 pin outside --self-test")
    parser.add_argument(
        "--self-test",
        "--mutation-tests",
        dest="self_test",
        action="store_true",
        help="run the full 54-case Wave 29 mutation suite (alias: --mutation-tests)",
    )
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args(argv)
    repo = Path(args.repo_root).resolve()
    dossier = Path(args.dossier).resolve() if args.dossier else repo / DEFAULT_DOSSIER_REL
    if not args.offline:
        payload = {"ok": False, "status": "verification_failed", "errors": ["OFFLINE_FLAG_REQUIRED: pass --offline"]}
        if args.json:
            print(json.dumps(payload, sort_keys=True, ensure_ascii=True))
        else:
            print(payload["errors"][0])
        return 2
    with offline_guard():
        if args.self_test:
            result = run_self_test(repo, dossier)
            if args.json:
                print(json.dumps(result, sort_keys=True, ensure_ascii=True))
            else:
                print(f"self-test {'passed' if result['ok'] else 'failed'}; mutations={result['mutation_execution']['case_count']}")
            return 0 if result["ok"] else 1
        if not args.receipt_sha256:
            payload = {"ok": False, "status": "verification_failed", "errors": ["RECEIPT_HASH: --receipt-sha256 is required outside --self-test"]}
            if args.json:
                print(json.dumps(payload, sort_keys=True, ensure_ascii=True))
            else:
                print(payload["errors"][0])
            return 2
        result = verify_dossier(repo, dossier, args.receipt_sha256)
        if args.json:
            print(json.dumps(result, sort_keys=True, ensure_ascii=True))
        else:
            print(f"{result['status']}; receipt={result.get('receipt_sha256')}")
            for error in result.get("errors", []):
                print(error)
        return 0 if result["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
