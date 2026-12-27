#!/usr/bin/env python3
"""Local-only Wave29 native-recognition and preparation-attribution audit.

Reads committed Wave27/Wave28 artifacts and policy inputs, writes deterministic
JSON/Markdown dossier outputs, and performs no docking, protonation, structure
generation, candidate promotion, network access, or mutation of source lanes.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

try:
    from analysis import wave29_core as core
except ImportError:
    import wave29_core as core

REPO_ROOT = Path(__file__).resolve().parent.parent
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
MUTATION_CASES = core.MUTATION_CASES

sha256_bytes = core.sha256_bytes
sha256_file = core.sha256_file
json_bytes = core.json_bytes
write_json = core.write_json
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


def abs_input(repo: Path, policy: dict[str, Any], rel: str) -> Path:
    pinned(policy, rel)
    path = repo / rel
    if not path.is_file():
        raise ValueError(f"pinned input is missing: {rel}")
    return path


def build_ligand_audit(repo: Path, policy: dict[str, Any]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for target in TARGET_ORDER:
        ref_rel = pinned(policy, f"analysis/bace-pair-readiness-run-2026-12-15/reference-poses/{target}_66F.sdf")
        h_rel = pinned(policy, f"analysis/bace-verubecestat-redocking-run-2026-12-15/prepared_ligand/{target}_66F_native_with_H.sdf")
        pdbqt_rel = pinned(policy, f"analysis/bace-verubecestat-redocking-run-2026-12-15/prepared_ligand/{target}_66F_native.pdbqt")
        ref = parse_sdf(repo / ref_rel)
        explicit_h = parse_sdf(repo / h_rel)
        lig = parse_ligand_pdbqt(repo / pdbqt_rel)
        if ref["atom_count"] != 28 or explicit_h["atom_count"] != 45 or len(lig["atoms"]) != 31:
            raise ValueError(f"{target}: unexpected ligand atom counts")
        if sum(1 for atom in explicit_h["atoms"] if atom["element"] == "H") != 17:
            raise ValueError(f"{target}: explicit-H SDF must contain exactly 17 hydrogens and 28 heavy atoms")
        if len(set(lig["serial_to_sdf"].values())) != 31:
            raise ValueError(f"{target}: INDEX MAP must cover 31 distinct reference/SDF-H atoms")
        if set(range(1, 29)) - set(lig["serial_to_sdf"].values()):
            raise ValueError(f"{target}: INDEX MAP does not cover all 28 reference heavy atoms")
        heavy_delta = 0.0
        for index in range(1, 29):
            serial = lig["sdf_to_serial"].get(index)
            if serial is None:
                raise ValueError(f"{target}: no PDBQT serial for reference SDF index {index}")
            pdbqt_atom = next(atom for atom in lig["atoms"] if atom["serial"] == serial)
            heavy_delta = max(heavy_delta, distance(coords(ref["atoms"][index - 1]), coords(pdbqt_atom)))
            heavy_delta = max(heavy_delta, distance(coords(ref["atoms"][index - 1]), coords(explicit_h["atoms"][index - 1])))
        if heavy_delta > 1e-9:
            raise ValueError(f"{target}: heavy-atom coordinate identity drift {heavy_delta}")
        by_serial = {atom["serial"]: atom for atom in lig["atoms"]}
        net_charge = round(sum(atom["charge"] for atom in lig["atoms"]), 6)
        if abs(net_charge) > 1e-6:
            raise ValueError(f"{target}: net ligand charge {net_charge} is not zero")

        def describe(atom_index: int, label: str) -> tuple[dict[str, Any], set[int]]:
            if ref["atoms"][atom_index - 1]["element"] != "N":
                raise ValueError(f"{target}: {label} is not nitrogen")
            serial = lig["sdf_to_serial"].get(atom_index)
            if serial is None:
                raise ValueError(f"{target}: {label} missing from PDBQT INDEX MAP")
            pdbqt_atom = by_serial[serial]
            attached_sdf = sdf_attached_hydrogens(explicit_h, atom_index)
            attached_serials = []
            for sdf_index in attached_sdf:
                h_serial = lig["sdf_to_serial"].get(sdf_index)
                if h_serial is None:
                    raise ValueError(f"{target}: attached H SDF {sdf_index} missing from INDEX MAP")
                if not by_serial[h_serial]["ad_type"].upper().startswith("H"):
                    raise ValueError(f"{target}: attached H serial {h_serial} has non-H type")
                attached_serials.append(h_serial)
            attached_serials.sort()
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

        n8, n8_h = describe(8, "N8")
        n9, n9_h = describe(9, "N9")
        polar_h_serials = sorted(
            atom["serial"] for atom in lig["atoms"] if atom["ad_type"].upper().startswith("HD")
        )
        extra_h = sorted(set(polar_h_serials) - n8_h - n9_h)
        if len(extra_h) != 1:
            raise ValueError(f"{target}: expected one non-N8/N9 polar hydrogen, got {extra_h}")
        extra_serial = extra_h[0]
        extra_atom = by_serial[extra_serial]
        extra_sdf = lig["serial_to_sdf"][extra_serial]
        parent_sdf = sdf_bonded_parent(explicit_h, extra_sdf)
        if explicit_h["atoms"][extra_sdf - 1]["element"] != "H":
            raise ValueError(f"{target}: third polar PDBQT H does not map to explicit SDF H")
        if parent_sdf > 28:
            raise ValueError(f"{target}: third polar hydrogen parent is not in the heavy reference prefix")
        third_h = {
            "pdbqt_serial": extra_serial,
            "pdbqt_type": extra_atom["ad_type"],
            "charge": round(extra_atom["charge"], 6),
            "explicit_h_sdf_index": extra_sdf,
            "explicit_h_parent_sdf_index": parent_sdf,
            "parent_heavy_reference_sdf_index": parent_sdf,
        }
        expected = policy["hypotheses"]["ligand"][target]
        for label, actual in (("N8", n8), ("N9", n9)):
            expected_atom = expected[label]
            for key in (
                "heavy_reference_sdf_index", "explicit_h_sdf_index", "pdbqt_serial", "pdbqt_type",
                "explicit_h_attached_hydrogen_count", "pdbqt_polar_hydrogen_count",
                "pdbqt_hydrogen_serials", "pdbqt_hydrogen_types",
            ):
                if actual[key] != expected_atom[key]:
                    raise ValueError(f"{target} {label} {key} drift: {actual[key]} != {expected_atom[key]}")
            if abs(actual["charge"] - expected_atom["charge"]) > 1e-9:
                raise ValueError(f"{target} {label} charge drift")
            if len(actual["pdbqt_hydrogen_charges"]) != len(expected_atom["pdbqt_hydrogen_charges"]):
                raise ValueError(f"{target} {label} hydrogen charge count drift")
            for got, want in zip(actual["pdbqt_hydrogen_charges"], expected_atom["pdbqt_hydrogen_charges"]):
                if abs(got - want) > 1e-9:
                    raise ValueError(f"{target} {label} hydrogen charge drift")
        if abs(net_charge - expected["net_charge"]) > 1e-9:
            raise ValueError(f"{target}: net charge hypothesis drift")
        out[target] = {
            "reference_sdf": {"path": ref_rel, "heavy_atom_count": 28},
            "explicit_h_sdf": {
                "path": h_rel,
                "total_atom_count": 45,
                "heavy_reference_atom_count": 28,
                "hydrogen_count": 17,
            },
            "native_ligand_pdbqt": {"path": pdbqt_rel, "atom_count": 31, "polar_hydrogen_atom_count": 3},
            "pdbqt_serial_to_heavy_reference_sdf_index": {
                str(serial): sdf_index
                for serial, sdf_index in sorted(lig["serial_to_sdf"].items())
                if sdf_index <= 28
            },
            "pdbqt_serial_to_explicit_h_sdf_index": {
                str(serial): sdf_index
                for serial, sdf_index in sorted(lig["serial_to_sdf"].items())
            },
            "explicit_h_heavy_prefix_matches_reference_atom_order": True,
            "heavy_atom_identity_max_abs_delta_angstrom": round(heavy_delta, 6),
            "net_charge": net_charge,
            "N8": n8,
            "N9": n9,
            "third_polar_hydrogen": third_h,
        }
    return out


def build_water_audit(repo: Path, policy: dict[str, Any], ligands: dict[str, Any]) -> dict[str, Any]:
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
        heavy_coords = [coords(atom) for atom in ref["atoms"]]
        within_cutoff = [
            row for row in full
            if min(distance(coords(row), ligand_atom) for ligand_atom in heavy_coords) <= 5.0
        ]
        within_cutoff.sort(key=lambda row: row["resseq"])
        variant = water_policy["targets"][target]["variants"]["full_occupancy_water_displacement_sensitivity"]
        policy_ids = sorted(variant["displaced_water_ids"], key=lambda item: int(item.split(":")[2]))
        hypothesis_ids = policy["hypotheses"]["waters"][target]["expected_ids"]
        computed_ids = [row["id"] for row in within_cutoff]
        if computed_ids != policy_ids or computed_ids != hypothesis_ids:
            raise ValueError(f"{target}: raw-CIF water recognition does not reproduce policy/hypothesis IDs")
        if sorted(row["id"] for row in partial) != sorted(variant["excluded_partial_occupancy_water_ids"]):
            raise ValueError(f"{target}: partial-occupancy water exclusions drift")
        summary = water_policy["targets"][target]["summary"]
        if len(chain_a) != summary["chain_A_positive_water_count"]:
            raise ValueError(f"{target}: chain A water count drift")
        if len(full) != summary["full_occupancy_count"] or len(partial) != summary["partial_occupancy_count"]:
            raise ValueError(f"{target}: occupancy counts drift")
        if len(zero) != summary["zero_occupancy_count"]:
            raise ValueError(f"{target}: zero occupancy count drift")
        if summary["displacement_cutoff_angstrom"] != 5.0:
            raise ValueError(f"{target}: water displacement cutoff drift")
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
            "selected_water_count": len(within_cutoff),
            "selected_waters": [
                {"water_id": row["id"], "resseq": row["resseq"], "occupancy": row["occupancy"]}
                for row in within_cutoff
            ],
            "raw_cif_selection_matches_water_policy": True,
        }
    return out


def build_receptor_contact_audit(repo: Path, policy: dict[str, Any], ligands: dict[str, Any]) -> dict[str, Any]:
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
        pdb_by_key = index_atoms(pdb_atoms, f"{state} hydrogenated PDB")
        selected_by_key = index_atoms(selected_atoms, f"{state} selected PDB")
        origin = strict_json_load(repo / origin_rel)
        rebuilt = strict_json_load(repo / rebuilt_rel)
        origin_lookup = {(atom["resseq"], atom["resname"], atom["atom"]): atom for atom in origin["atoms"]}
        moved_ids = {f"{atom['resname']}:{atom['resseq']}:{atom['atom']}" for atom in rebuilt["pdb2pqr_moved_retained_heavy_atoms"]}
        rebuilt_ids = {f"{atom['resname']}:{atom['resseq']}:{atom['atom']}" for atom in rebuilt["pdb2pqr_rebuilt_missing_heavy_atoms"]}
        oxt_ids = set(rebuilt["pdb2pqr_added_oxt"])
        contact_atoms = []
        for receptor in required_receptors:
            resname, resseq_text, atom_name = receptor.split(":")
            resseq = int(resseq_text)
            key = ("A", resseq, resname, atom_name)
            if key not in pdbqt_by_key or key not in pdb_by_key or key not in selected_by_key:
                raise ValueError(f"{state}: missing required receptor atom {receptor}")
            pdbqt_atom = pdbqt_by_key[key]
            pdb_atom = pdb_by_key[key]
            selected_atom = selected_by_key[key]
            expected_charge = -0.548 if atom_name == "OD1" else -0.549
            if pdbqt_atom["ad_type"] != "OA" or abs(pdbqt_atom["charge"] - expected_charge) > 1e-9:
                raise ValueError(f"{state}: {receptor} type/charge drift")
            if pdbqt_atom["occupancy"] != "1.00":
                raise ValueError(f"{state}: {receptor} PDBQT occupancy drift")
            h_distances = [
                distance(coords(pdb_atom), coords(h_atom))
                for h_atom in pdb_atoms if h_atom["element"] == "H"
            ]
            attached_h = sum(1 for value in h_distances if value <= 1.3)
            if attached_h != 0:
                raise ValueError(f"{state}: {receptor} unexpectedly has attached hydrogens")
            delta_sh = distance(coords(selected_atom), coords(pdb_atom))
            delta_hp = distance(coords(pdb_atom), coords(pdbqt_atom))
            if delta_sh > 1e-9 or delta_hp > 1e-9:
                raise ValueError(f"{state}: {receptor} coordinate preservation drift")
            origin_atom = origin_lookup.get((resseq, resname, atom_name))
            if origin_atom is None or origin_atom["origin"] != "deposited_selected_retained":
                raise ValueError(f"{state}: {receptor} origin is not deposited_selected_retained")
            if float(origin_atom["displacement_angstrom"]) > 1e-9:
                raise ValueError(f"{state}: {receptor} origin displacement drift")
            if receptor in moved_ids or receptor in rebuilt_ids or receptor in oxt_ids:
                raise ValueError(f"{state}: {receptor} appears in rebuilt/moved/OXT ledgers")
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
            ligand_label = pair["ligand_atom"]
            receptor = pair["receptor"]
            resname, resseq_text, atom_name = receptor.split(":")
            receptor_atom = pdbqt_by_key[("A", int(resseq_text), resname, atom_name)]
            contact_records.append({
                "ligand_atom": ligand_label,
                "receptor": receptor,
                "distance_angstrom": round(distance(coords(ligand_by_label[ligand_label]), coords(receptor_atom)), 4),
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


def build_preparation_audit(repo: Path, policy: dict[str, Any], ligands: dict[str, Any]) -> dict[str, Any]:
    ref = parse_sdf(repo / pinned(policy, "analysis/bace-pair-readiness-run-2026-12-15/reference-poses/7D5B_66F.sdf"))
    expected_counts = policy["hypotheses"]["preparation"]["counts"]
    expected_prediction = policy["hypotheses"]["preparation"]["attribution_prediction"]
    states_out: dict[str, Any] = {}
    for state in STATES:
        prefix = state_prefix(state)
        atom_rel = pinned(policy, f"{prefix}_atom_origin_ledger.json")
        rebuilt_rel = pinned(policy, f"{prefix}_rebuilt_atoms_ledger.json")
        occupancy_rel = pinned(policy, f"{prefix}_occupancy_ledger.json")
        pdbqt_rel = pinned(policy, f"{prefix}.pdbqt")
        pdb_rel = pinned(policy, f"{prefix}_hydrogenated.pdb")
        selected_rel = pinned(policy, f"{prefix}_selected_input.pdb")
        origin = strict_json_load(repo / atom_rel)
        rebuilt = strict_json_load(repo / rebuilt_rel)
        occupancy = strict_json_load(repo / occupancy_rel)
        pdb_atoms = parse_pdb_atoms(repo / pdb_rel)
        pdbqt_atoms = parse_pdbqt_receptor(repo / pdbqt_rel)
        selected_atoms = parse_pdb_atoms(repo / selected_rel)
        index_atoms(pdb_atoms, f"{state} hydrogenated PDB")
        index_atoms(pdbqt_atoms, f"{state} PDBQT")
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
        if counts != expected_counts:
            raise ValueError(f"{state}: preparation counts differ from policy")
        if reconciliation != policy["hypotheses"]["preparation"]["reconciliation"]:
            raise ValueError(f"{state}: preparation reconciliation differs from policy")
        if occupancy["occupancy_promotion"] is not False or occupancy["occupancy_rewritten_by_preparation"] is not True:
            raise ValueError(f"{state}: occupancy disclosure drift")
        if occupancy["receptor_pdbqt_unique_occupancies"] != ["1.00"]:
            raise ValueError(f"{state}: receptor PDBQT occupancy drift")

        rebuilt_records = [
            {"atom": atom_identity(key), **nearest_ligand(coords(raw["hyd_heavy_by_key"][key]), ref, 4)}
            for key in raw["rebuilt_keys"]
        ]
        ledger_moved_by_id = {
            f"{record['resname']}:{record['resseq']}:{record['atom']}": record
            for record in rebuilt["pdb2pqr_moved_retained_heavy_atoms"]
        }
        moved_records = []
        for key in raw["moved_keys"]:
            identity = atom_identity(key)
            atom = raw["hyd_heavy_by_key"][key]
            ledger_xyz = tuple(float(v) for v in ledger_moved_by_id[identity]["pdb2pqr_xyz"])
            if distance(ledger_xyz, coords(atom)) > 1e-3:
                raise ValueError(f"{state}: moved atom {identity} hydrogenated coordinates differ from ledger")
            moved_records.append({"atom": identity, **nearest_ligand(coords(atom), ref, 4)})
        oxt_identity = raw["oxt_identity"]
        oxt_record = {"atom": oxt_identity, **nearest_ligand(coords(raw["hyd_heavy_by_key"][raw["oxt_key"]]), ref, 4)}
        rebuilt_records.sort(key=lambda item: item["atom"])
        moved_records.sort(key=lambda item: item["atom"])
        within_8 = sorted(
            [item for item in rebuilt_records if item["distance_angstrom"] <= 8.0],
            key=lambda item: (item["distance_angstrom"], item["atom"]),
        )
        within_45 = sorted(
            [item for item in rebuilt_records if item["distance_angstrom"] <= 4.5],
            key=lambda item: (item["distance_angstrom"], item["atom"]),
        )
        closest_moved = min(moved_records, key=lambda item: (item["distance_angstrom"], item["atom"]))
        rebuilt_names_8 = [item["atom"] for item in within_8]
        rebuilt_names_45 = [item["atom"] for item in within_45]
        if rebuilt_names_8 != expected_prediction["rebuilt_within_8A"]:
            raise ValueError(f"{state}: rebuilt <=8A attribution drift: {rebuilt_names_8}")
        if rebuilt_names_45 != expected_prediction["rebuilt_within_4.5A"]:
            raise ValueError(f"{state}: rebuilt <=4.5A attribution drift: {rebuilt_names_45}")
        for atom_name, wanted in (
            ("LEU:126:CD1", expected_prediction["LEU:126:CD1"]),
            ("LEU:126:CD2", expected_prediction["LEU:126:CD2"]),
        ):
            actual = next(item["distance_angstrom"] for item in within_8 if item["atom"] == atom_name)
            if round(actual, 4) != round(wanted, 4):
                raise ValueError(f"{state}: {atom_name} attribution drift: {actual} != {wanted}")
        if closest_moved["atom"] != expected_prediction["closest_moved_atom"]:
            raise ValueError(f"{state}: closest moved atom drift")
        if round(closest_moved["distance_angstrom"], 4) != round(expected_prediction["closest_moved_distance_angstrom"], 4):
            raise ValueError(f"{state}: closest moved distance drift")
        if oxt_record["atom"] != expected_prediction["OXT_atom"]:
            raise ValueError(f"{state}: OXT identity drift")
        if round(oxt_record["distance_angstrom"], 4) != round(expected_prediction["OXT_distance_angstrom"], 4):
            raise ValueError(f"{state}: OXT distance drift")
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
    identical = all(
        other["rebuilt_attribution"] == first["rebuilt_attribution"]
        and other["moved_attribution"] == first["moved_attribution"]
        and other["oxt"] == first["oxt"]
        for other in states_out.values()
    )
    if not identical:
        raise ValueError("preparation attribution distances differ across states")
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


def build_gap_and_blocker_audit(repo: Path, policy: dict[str, Any]) -> tuple[dict[str, Any], dict[str, Any]]:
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
    expected_gaps = policy["hypotheses"]["gaps"]
    for key in (
        "gap_count", "residue_count", "heavy_atom_count", "attached_hydrogen_count",
        "atom_anchor_bound_count", "certified_gap_count", "all_three_gaps_remain_UNKNOWN", "gaps",
    ):
        if gap_out[key] != expected_gaps[key]:
            raise ValueError(f"gap audit differs from policy hypothesis at {key}")
    if gap_out["gap_count"] != len(gap_out["gaps"]) or gap_out["certified_gap_count"] != 0:
        raise ValueError("gap audit count invariant failed")
    blocker_rows = []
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
        blocker_rows.append(row)
    blocker_rows.sort(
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
        "unresolved_blocker_count": len(blocker_rows),
        "diagnostic_repair_included_as_independent_blocker": blocker["diagnostic_repair_included_as_independent_blocker"],
        "all_19_blockers_unresolved": len(blocker_rows) == 19,
        "bace1_a157_168_included_in_19": any(
            row.get("pdb_id") == "7D2V" and row.get("target") == "BACE1" and row.get("range") == "A157-168"
            for row in blocker_rows
        ),
        "blockers": blocker_rows,
    }
    expected_blockers = policy["hypotheses"]["blockers"]
    for key in ("status", "acceptance_passed", "blocker_count", "unresolved_blocker_count", "bace1_a157_168_included_in_19"):
        if blocker_out[key] != expected_blockers[key]:
            raise ValueError(f"blocker audit differs from policy hypothesis at {key}")
    if blocker_rows != expected_blockers["records"]:
        raise ValueError("blocker identities differ from policy hypothesis records")
    if not blocker_out["bace1_a157_168_included_in_19"]:
        raise ValueError("BACE1 A157-168 blocker is not included among the 19")
    return gap_out, blocker_out


def build_mode_diagnostics(
    repo: Path, policy: dict[str, Any], ligands: dict[str, Any], waters: dict[str, Any]
) -> tuple[dict[str, Any], dict[str, Any]]:
    references = {
        target: parse_sdf(repo / pinned(policy, f"analysis/bace-pair-readiness-run-2026-12-15/reference-poses/{target}_66F.sdf"))
        for target in TARGET_ORDER
    }
    ligand_pdbqts = {
        target: parse_ligand_pdbqt(repo / pinned(policy, f"analysis/bace-verubecestat-redocking-run-2026-12-15/prepared_ligand/{target}_66F_native.pdbqt"))
        for target in TARGET_ORDER
    }
    water_coords: dict[str, list[dict[str, Any]]] = {}
    for target in TARGET_ORDER:
        cif_rel = waters[target]["raw_cif"]
        rows = {row["id"]: row for row in parse_cif_water_rows(repo / cif_rel)}
        selected = []
        for item in waters[target]["selected_waters"]:
            row = rows[item["water_id"]]
            if row["occupancy"] != 1.0:
                raise ValueError(f"{target}: selected water occupancy drift")
            selected.append(row)
        selected.sort(key=lambda row: row["resseq"])
        water_coords[target] = selected
    metrics_by_key: dict[tuple[str, str, int], dict[str, Any]] = {}
    for metrics_rel, is_wave27 in (
        ("analysis/bace-wave27-native-control-run-2026-12-24/native_control/native_metrics.json", True),
        ("analysis/bace-wave28-four-state-control-run-2026-12-25/native_controls/native_metrics.json", False),
    ):
        metrics = strict_json_load(repo / pinned(policy, metrics_rel))
        for run in metrics["runs"]:
            if is_wave27:
                if run["target"] != "7D2V":
                    continue
                key = (run["target"], "AA", int(run["seed"]))
            else:
                key = (run["target"], run["state"], int(run["seed"]))
            if key in metrics_by_key:
                raise ValueError(f"duplicate native-metrics run key {key}")
            metrics_by_key[key] = run
    if len(metrics_by_key) != 20:
        raise ValueError("native metrics do not cover exactly 20 unique run keys")
    mode_rows = []
    run_summaries = []
    target_state_counts: dict[str, dict[str, int]] = {target: {} for target in TARGET_ORDER}
    for spec in mode_run_specs(policy):
        target, state, seed = spec["target"], spec["state"], spec["seed"]
        pose_path = repo / spec["pose_rel"]
        log_path = repo / spec["log_rel"]
        models = parse_pose_models(pose_path)
        log = strict_json_load(log_path)
        if log.get("status") != "completed" or log.get("error") is not None:
            raise ValueError(f"{spec['pose_rel']}: log status is not completed")
        if int(log.get("seed")) != seed or log.get("target") != target:
            raise ValueError(f"{spec['pose_rel']}: log target/seed drift")
        if state != "AA" and log.get("state") != state:
            raise ValueError(f"{spec['pose_rel']}: log state drift")
        if int(log.get("mode_count")) != len(models) or len(log.get("energies", [])) != len(models):
            raise ValueError(f"{spec['pose_rel']}: log mode_count/energies differs from pose models")
        metrics_run = metrics_by_key.get((target, state, seed))
        if metrics_run is None:
            raise ValueError(f"missing native-metrics run {target}/{state}/{seed}")
        if int(metrics_run["mode_count"]) != len(models) or metrics_run["pose_file"] != pose_path.name:
            raise ValueError(f"native-metrics mode/file drift for {target}/{state}/{seed}")
        if metrics_run["pose_sha256"] != sha256_file(pose_path):
            raise ValueError(f"native-metrics pose hash drift for {target}/{state}/{seed}")
        if int(metrics_run.get("vina_log_mode_count", len(models))) != len(models) or int(metrics_run.get("summary_mode_count", len(models))) != len(models):
            raise ValueError(f"native-metrics internal mode counts drift for {target}/{state}/{seed}")
        for mode_index, model in enumerate(models, start=1):
            heavy = validate_pose_model(model, ligand_pdbqts[target], f"{spec['pose_rel']} model {mode_index}")
            ligand_pose = {
                "atoms": [
                    {**atom, "x": heavy[atom["sdf_index"]][0], "y": heavy[atom["sdf_index"]][1], "z": heavy[atom["sdf_index"]][2]}
                    for atom in references[target]["atoms"]
                ]
            }
            per_water = []
            for water in water_coords[target]:
                nearest = nearest_ligand(coords(water), ligand_pose, 6)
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
        if (repo / wave27_pose).read_bytes() != (repo / wave28_pose).read_bytes():
            raise ValueError(f"Wave27 BACE2 alias pose bytes differ for seed {seed}")
        if (repo / wave27_log).read_bytes() != (repo / wave28_log).read_bytes():
            raise ValueError(f"Wave27 BACE2 alias log bytes differ for seed {seed}")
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
    if target_counts != expected_modes["target_counts"] or target_state_counts != expected_modes["target_state_counts"]:
        raise ValueError("mode counts differ from policy hypotheses")
    if len(mode_rows) != expected_modes["total_unique"]:
        raise ValueError("unique mode row count differs from policy")
    if sum(run["mode_count"] for run in alias_runs) != 311:
        raise ValueError("Wave27 BACE2 alias mode subtotal drift")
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


def build_no_actions(policy: dict[str, Any]) -> dict[str, Any]:
    return {
        "schema": f"{SCHEMA_ROOT}-no-actions/1",
        "wave": 29,
        "summary": "Audit only: no new coordinates, structures, protonation, waters, docking, candidate runs, promotion, or network access.",
        "network_access": False,
        "colab_allowed": False,
        "docking_executed": False,
        "candidate_runs": 0,
        "new_coordinates_generated": False,
        "new_structures_written": False,
        "protonated_structures_generated": False,
        "water_structures_generated": False,
        "pdb2pqr_executed": False,
        "meeko_executed": False,
        "rdkit_structure_generation_performed": False,
        "candidate_promotion_allowed": False,
        "native_gate_cleared": False,
        "existing_2A_rmsd_six_4A_contact_gate_unchanged": True,
        "historical_dossiers_modified": False,
        "wave28_source_modified": False,
        "notebook_pins_modified": False,
        "distance_contacts_are_not_hbond_validation": True,
        "required_wording": REQUIRED_WORDING,
        "flags": policy["flags"],
    }


def build_input_manifest(repo: Path, policy: dict[str, Any], policy_sha: str) -> dict[str, Any]:
    pinned(policy, NOTEBOOK_PIN_REL)
    records = []
    for item in policy["inputs"]:
        path = repo / item["path"]
        if not path.is_file():
            raise ValueError(f"policy input missing: {item['path']}")
        data = path.read_bytes()
        actual = sha256_bytes(data)
        if actual != item["sha256"]:
            raise ValueError(f"policy input hash mismatch: {item['path']}")
        records.append({"path": item["path"], "sha256": actual, "bytes": len(data)})
    policy_bytes = (repo / POLICY_REL).read_bytes()
    return {
        "schema": f"{SCHEMA_ROOT}-input-manifest/1",
        "wave": 29,
        "base_commit": policy["base_commit"],
        "policy": {
            "path": POLICY_REL,
            "sha256": policy_sha,
            "bytes": len(policy_bytes),
            "trusted_by_verifier": True,
        },
        "pinned_input_count": len(records),
        "all_pinned_inputs_verified": True,
        "flags": policy["flags"],
        "inputs": records,
    }


def build_verification_doc(policy: dict[str, Any], policy_sha: str) -> dict[str, Any]:
    return {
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
            "all_policy_inputs_hashed": True,
            "raw_cif_water_selection_matches_water_policy": True,
            "all_20_unique_mode_runs_parsed": True,
            "all_1540_unique_pose_models_identity_checked": True,
            "wave27_bace2_aa_alias_not_duplicated": True,
            "preparation_counts_and_identities_derived_from_raw_atom_keys": True,
            "preparation_attribution_matches_predeclared_prediction": True,
            "three_UNKNOWN_gaps_preserved": True,
            "nineteen_blockers_preserved_unresolved": True,
            "required_report_wording_present": True,
            "no_coordinate_arrays_or_structure_outputs_written": True,
        },
        "historical_accounting": {
            "runs": 14,
            "outputs": 85,
            "tracked_input_pins": 21,
            "additive_lane_outside_historical_counts": True,
        },
        "flags": policy["flags"],
        "no_runtime_values_in_dossier": True,
    }


def build_audit(
    policy: dict[str, Any],
    policy_sha: str,
    ligands: dict[str, Any],
    waters: dict[str, Any],
    contacts: dict[str, Any],
    preparation: dict[str, Any],
    gaps: dict[str, Any],
    blockers: dict[str, Any],
    modes: dict[str, Any],
) -> dict[str, Any]:
    return {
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
            "mode_water_diagnostics": modes,
            "receptor_contact_distances": contacts,
        },
        "preparation_attribution": preparation,
        "gap_noninterference": gaps,
        "blockers": blockers,
        "no_actions": {
            "network_access": False,
            "colab_allowed": False,
            "docking_executed": False,
            "candidate_runs": 0,
            "new_coordinates_generated": False,
            "new_structures_written": False,
            "protonated_structures_generated": False,
            "water_structures_generated": False,
            "candidate_promotion_allowed": False,
            "native_gate_cleared": False,
        },
    }


def build_manifest_and_receipt(repo: Path, out: Path, policy: dict[str, Any], policy_sha: str) -> dict[str, Any]:
    output_order = [name for name in policy["dossier"]["output_paths"] if name != "output_manifest.json"]
    manifest_files = []
    for name in output_order:
        data = (out / name).read_bytes()
        manifest_files.append({"path": name, "bytes": len(data), "sha256": sha256_bytes(data)})
    output_manifest = {
        "schema": f"{SCHEMA_ROOT}-output-manifest/1",
        "wave": 29,
        "flags": policy["flags"],
        "self_excluded": True,
        "receipt_excluded": True,
        "file_count": len(manifest_files),
        "files": manifest_files,
    }
    write_json(out / "output_manifest.json", output_manifest)
    receipt_outputs = []
    for name in policy["dossier"]["output_paths"]:
        data = (out / name).read_bytes()
        receipt_outputs.append({"path": name, "bytes": len(data), "sha256": sha256_bytes(data)})
    generator_path = repo / GENERATOR_REL
    receipt = {
        "schema": f"{SCHEMA_ROOT}-receipt/1",
        "wave": 29,
        "status": "audit_complete_no_action",
        "base_commit": policy["base_commit"],
        "policy": {"path": POLICY_REL, "sha256": policy_sha},
        "generator": {"path": GENERATOR_REL, "bytes": generator_path.stat().st_size, "sha256": sha256_file(generator_path)},
        "external_receipt_sha256_pin_required": True,
        "historical_accounting": {
            "runs": 14,
            "outputs": 85,
            "tracked_input_pins": 21,
            "additive_lane_outside_historical_counts": True,
        },
        "flags": policy["flags"],
        "required_paths": list(policy["dossier"]["required_paths"]),
        "output_count": len(receipt_outputs),
        "outputs": receipt_outputs,
        "claims": {
            "native_gate_cleared": False,
            "candidate_promotion_allowed": False,
            "candidate_runs": 0,
            "network_access": False,
            "colab_allowed": False,
            "docking_executed": False,
            "new_coordinates_generated": False,
            "new_structures_written": False,
            "protonated_structures_generated": False,
            "water_structures_generated": False,
            "distance_contacts_are_not_hbond_validation": True,
            "required_wording": REQUIRED_WORDING,
        },
    }
    write_json(out / "receipt.json", receipt)
    return receipt


def generate(repo: Path, policy: dict[str, Any], out: Path) -> dict[str, Any]:
    policy_path = repo / POLICY_REL
    policy_bytes = policy_path.read_bytes()
    if policy_bytes != json_bytes(policy):
        raise ValueError("Wave29 policy file is not canonical JSON")
    policy_sha = sha256_bytes(policy_bytes)
    input_manifest = build_input_manifest(repo, policy, policy_sha)
    ligands = build_ligand_audit(repo, policy)
    waters = build_water_audit(repo, policy, ligands)
    contacts = build_receptor_contact_audit(repo, policy, ligands)
    preparation = build_preparation_audit(repo, policy, ligands)
    gaps, blockers = build_gap_and_blocker_audit(repo, policy)
    mode_summary, diagnostics = build_mode_diagnostics(repo, policy, ligands, waters)
    audit = build_audit(policy, policy_sha, ligands, waters, contacts, preparation, gaps, blockers, mode_summary)
    verification = build_verification_doc(policy, policy_sha)
    no_actions = build_no_actions(policy)
    mutations = mutation_catalog(policy["verification"]["mutation_minimum"])
    mutations["flags"] = policy["flags"]
    out.mkdir(parents=True, exist_ok=True)
    write_json(out / "audit.json", audit)
    write_json(out / "mode_water_diagnostics.json", diagnostics)
    write_json(out / "no_actions.json", no_actions)
    write_json(out / "input_manifest.json", input_manifest)
    write_json(out / "verification.json", verification)
    write_json(out / "mutation_catalog.json", mutations)
    report = render_report(audit, input_count=len(policy["inputs"]))
    write_bytes(out / "report.md", report.encode("ascii"))
    receipt = build_manifest_and_receipt(repo, out, policy, policy_sha)
    return {
        "ok": True,
        "status": receipt["status"],
        "dossier": str(out),
        "mode_count": len(diagnostics["modes"]),
        "receipt_sha256": sha256_file(out / "receipt.json"),
        "output_count": receipt["output_count"],
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", default=str(REPO_ROOT))
    parser.add_argument("--out", default=None, help="destination dossier directory (defaults to the committed Wave29 dossier path)")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args(argv)
    repo = Path(args.repo_root).resolve()
    policy = strict_json_load(repo / POLICY_REL)
    out = Path(args.out).resolve() if args.out else repo / DEFAULT_DOSSIER_REL
    result = generate(repo, policy, out)
    if args.json:
        print(json.dumps(result, sort_keys=True, ensure_ascii=True))
    else:
        print(f"wrote {result['mode_count']} mode rows; receipt SHA-256 {result['receipt_sha256']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
