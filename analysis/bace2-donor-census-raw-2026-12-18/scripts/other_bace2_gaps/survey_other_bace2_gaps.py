#!/usr/bin/env python3
"""Additive model-1 raw-mmCIF review of two separate BACE2 target-gap regions."""
from __future__ import annotations

import csv
import importlib.util
import json
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "other_bace2_gaps"
LOGS = ROOT / "logs" / "other_bace2_gaps"
BASE_PATH = ROOT / "scripts" / "survey_bace2_donors.py"
SPEC = importlib.util.spec_from_file_location("bace2_base_survey", BASE_PATH)
base = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(base)

PDBS = base.PDBS
CHAINS = base.CHAINS
REGIONS = {
    "A285_A288_NSET": {
        "target_range": "A285-A288", "target_labels": "273-276", "full_sequence": "NSET",
        "full_auth": (285, 286, 287, 288), "core_auth": (286, 287), "core_sequence": "SE",
        "flanks": (285, 288), "expected_core_required": 15, "expected_full_required": 30,
        "expected_donor_labels": {
            "short383": (270, 271, 272, 273), "construct386": (273, 274, 275, 276), "long460": (347, 348, 349, 350),
        },
    },
    "A322_A330_MMGAGLNYE": {
        "target_range": "A322-A330", "target_labels": "310-318", "full_sequence": "MMGAGLNYE",
        "full_auth": (322, 323, 324, 325, 326, 327, 328, 329, 330), "core_auth": (323, 324, 325, 326, 327, 328, 329),
        "core_sequence": "MGAGLNY", "flanks": (322, 330), "expected_core_required": 49, "expected_full_required": 66,
        "expected_donor_labels": {
            "short383": (307, 308, 309, 310, 311, 312, 313, 314, 315),
            "construct386": (310, 311, 312, 313, 314, 315, 316, 317, 318),
            "long460": (384, 385, 386, 387, 388, 389, 390, 391, 392),
        },
    },
}


def utc() -> str:
    return datetime.now(timezone.utc).isoformat().replace("+00:00", "Z")


def sha(path: Path) -> str:
    return base.sha(path)


def write_json(path: Path, value: Any) -> None:
    base.write_json(path, value)


def construct_class(pdb: str) -> str:
    if pdb == "2EWY":
        return "short383"
    if pdb in ("6UJ0", "6UJ1"):
        return "long460"
    return "construct386"


def target_label_map(region: dict[str, Any]) -> dict[int, int]:
    start_label = int(region["target_labels"].split("-")[0])
    return {auth: start_label + index for index, auth in enumerate(region["full_auth"])}


def selected_receptor_atoms(receptor_atoms: list[dict[str, Any]], auth: str, ins: str) -> list[dict[str, Any]]:
    return [
        atom for atom in receptor_atoms
        if atom["auth_seq"] == auth and atom["ins_code"] == ins
        and atom["resname"] in base.HEAVY and atom["atom"] in base.HEAVY[atom["resname"]]
        and atom["element"] not in ("H", "D")
    ]


def review_region_chain(pdb: str, chain: str, region_id: str, region: dict[str, Any], parsed: dict[str, Any]) -> dict[str, Any]:
    label_map = target_label_map(region)
    expected_labels = region["expected_donor_labels"][construct_class(pdb)]
    expected_label_by_auth = dict(zip(region["full_auth"], expected_labels))
    scheme = parsed["scheme"][chain]
    sequence = parsed["sequence"]
    alignment = parsed["alignment"]
    receptor_atoms = [
        atom for atom in parsed["atoms"]
        if atom["group"] == "ATOM" and atom["auth_chain"] == chain and atom["entity_id"] == "1"
    ]
    # Chain-wide label/author scheme validation before selecting any target residue.
    for atom in receptor_atoms:
        if atom["label_seq"]:
            label = int(atom["label_seq"])
            base.require(label in scheme, f"{pdb} {chain} {region_id}: observed label absent from scheme {label}")
            expected_auth = base.clean(scheme[label].get("auth_seq_num")) or base.clean(scheme[label].get("pdb_seq_num"))
            base.require(atom["auth_seq"] == expected_auth, f"{pdb} {chain} {region_id}: atom/scheme author mismatch at label {label}")
    target_mapping = {}
    target_residues = {}
    core_atoms = []
    for auth in region["full_auth"]:
        target_label = label_map[auth]
        donor_label = alignment["full_label_map"].get(str(target_label))
        base.require(donor_label is not None, f"{pdb} {chain} {region_id} A{auth}: donor alignment gap")
        base.require(donor_label == expected_label_by_auth[auth], f"{pdb} {chain} {region_id} A{auth}: donor-label sanity mismatch {donor_label} != {expected_label_by_auth[auth]}")
        scheme_row = scheme[donor_label]
        donor_auth = base.clean(scheme_row.get("auth_seq_num")) or base.clean(scheme_row.get("pdb_seq_num"))
        ins = base.clean(scheme_row.get("pdb_ins_code"))
        target_resname = base.TARGET_SEQ3[target_label - 1]
        donor_resname = sequence[donor_label - 1]
        base.require(base.clean(scheme_row.get("mon_id")) == donor_resname == target_resname, f"{pdb} {chain} {region_id} A{auth}: target/scheme/entity identity mismatch")
        atoms = selected_receptor_atoms(receptor_atoms, donor_auth, ins)
        base.require(all(atom["resname"] == donor_resname for atom in atoms), f"{pdb} {chain} {region_id} A{auth}: coordinate identity mismatch")
        mapping = {
            "target_pdb_id": "7D5B", "target_auth_chain": "A", "target_auth_seq": str(auth),
            "target_label_seq": target_label, "target_residue_identity": target_resname,
            "donor_pdb_id": pdb, "donor_auth_chain": chain, "donor_entity_id": "1",
            "donor_label_seq": donor_label, "donor_auth_seq": donor_auth, "donor_auth_ins_code": ins,
            "donor_residue_identity_from_entity_and_scheme": donor_resname,
            "residue_identity_match": True, "mapping_failure": None,
            "expected_donor_label_sanity_check": expected_label_by_auth[auth],
        }
        target_mapping[str(auth)] = mapping
        record = base.residue_record(atoms, donor_resname) if atoms else base.empty_residue_record(donor_resname)
        record.update({
            "target_auth_seq": str(auth), "target_label_seq": target_label,
            "target_residue_identity": target_resname, "donor_label_seq": donor_label,
            "donor_auth_seq": donor_auth, "donor_residue_identity": donor_resname,
            "residue_identity_match": True,
            "role": "core" if auth in region["core_auth"] else "immediate_flank",
        })
        target_residues[str(auth)] = record
        if auth in region["core_auth"]:
            core_atoms.extend(atoms)
    flanks = {}
    for auth in region["flanks"]:
        mapping = target_mapping[str(auth)]
        flank_atoms = selected_receptor_atoms(receptor_atoms, mapping["donor_auth_seq"], mapping["donor_auth_ins_code"])
        flanks[str(auth)] = {
            "mapping": mapping, "coverage": target_residues[str(auth)],
            "segment_distances_and_contacts": base.flank_distances(core_atoms, flank_atoms),
        }
    core_complete = [auth for auth in region["core_auth"] if target_residues[str(auth)]["complete_positive_occupancy_states"]]
    full_complete = [auth for auth in region["full_auth"] if target_residues[str(auth)]["complete_positive_occupancy_states"]]
    core_positive = [auth for auth in region["core_auth"] if target_residues[str(auth)]["positive_occupancy_standard_heavy_record_count"] > 0]
    core_complete_flag = len(core_complete) == len(region["core_auth"])
    full_complete_flag = len(full_complete) == len(region["full_auth"])
    if core_complete_flag:
        classification = "atom_complete_local_candidate_requires_modeling_and_independent_validation"
    elif core_positive:
        classification = "fragment_only"
    else:
        classification = "no_mapped_coverage"
    core_required = sum(target_residues[str(auth)]["required_standard_heavy_atom_count"] for auth in region["core_auth"])
    full_required = sum(target_residues[str(auth)]["required_standard_heavy_atom_count"] for auth in region["full_auth"])
    base.require(core_required == region["expected_core_required"], f"{region_id}: core heavy checksum {core_required}")
    base.require(full_required == region["expected_full_required"], f"{region_id}: full heavy checksum {full_required}")
    core_state_positive = {}
    for auth in region["core_auth"]:
        for state, stats in target_residues[str(auth)]["per_separate_state_completeness"].items():
            core_state_positive[state] = core_state_positive.get(state, 0) + stats["positive_occupancy_standard_heavy_record_count"]
    core_b = [atom["b_factor"] for auth in region["core_auth"] for atom in target_residues[str(auth)]["atoms"]]
    return {
        "pdb_id": pdb, "chain": chain, "region_id": region_id,
        "classification": classification,
        "core_range": f"A{region['core_auth'][0]}-A{region['core_auth'][-1]}",
        "core_sequence": region["core_sequence"], "full_sequence_with_flanks": region["full_sequence"],
        "core_complete": core_complete_flag, "full_including_flanks_complete": full_complete_flag,
        "core_complete_residues": core_complete, "full_complete_residues": full_complete,
        "core_positive_occupancy_residues": core_positive,
        "core_required_standard_heavy_total": core_required, "full_required_standard_heavy_total": full_required,
        "core_positive_standard_heavy_record_count_all_altlocs": sum(target_residues[str(auth)]["positive_occupancy_standard_heavy_record_count"] for auth in region["core_auth"]),
        "core_zero_occupancy_standard_heavy_record_count": sum(target_residues[str(auth)]["zero_occupancy_standard_heavy_record_count"] for auth in region["core_auth"]),
        "core_positive_standard_heavy_record_count_by_separate_state": core_state_positive,
        "core_B_factor_max": max(core_b, default=None), "core_atoms_B_ge_80": sum(value >= 80 for value in core_b),
        "target_residue_mapping": target_mapping, "target_residues": target_residues, "flanks": flanks,
        "mapping_failures": [], "raw_mmcif_sha256": sha(ROOT / "sources" / f"{pdb}.cif"),
        "atom_complete_coordinates_are_observed_7D5B_coordinates": False,
        "validated_native_like_target_geometry": False,
        "INTERNAL_CHAIN_GAP_NO_CONSERVATIVE_ENVELOPE_cleared": False,
        "docking_eligible": False,
    }


def write_region_csv(region_doc: dict[str, Any]) -> None:
    region_id = region_doc["region_id"]
    rows = region_doc["chains"]
    with (OUT / f"coverage_{region_id}.csv").open("w", newline="", encoding="utf-8") as handle:
        fields = ["pdb_id", "chain", "classification", "core_complete", "full_including_flanks_complete", "core_complete_residues", "core_positive_occupancy_residues", "core_required_standard_heavy_total", "core_positive_standard_heavy_record_count_all_altlocs", "core_zero_occupancy_standard_heavy_record_count", "core_positive_by_state", "core_B_factor_max", "core_atoms_B_ge_80", "flank_summaries", "raw_mmcif_sha256"]
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            flank_summaries = {}
            for auth, flank in row["flanks"].items():
                measurements = flank["segment_distances_and_contacts"]["state_pair_measurements"]
                closest = min(measurements, key=lambda item: item["minimum_distance_angstrom"]) if measurements else None
                flank_summaries[auth] = {
                    "complete_states": flank["coverage"]["complete_positive_occupancy_states"],
                    "minimum_distance_angstrom": closest["minimum_distance_angstrom"] if closest else None,
                    "contacts_4_5A_at_min_state": closest["contact_counts_by_pairwise_heavy_atom_distance"]["4_5A"] if closest else None,
                }
            writer.writerow({
                "pdb_id": row["pdb_id"], "chain": row["chain"], "classification": row["classification"],
                "core_complete": row["core_complete"], "full_including_flanks_complete": row["full_including_flanks_complete"],
                "core_complete_residues": json.dumps(row["core_complete_residues"]),
                "core_positive_occupancy_residues": json.dumps(row["core_positive_occupancy_residues"]),
                "core_required_standard_heavy_total": row["core_required_standard_heavy_total"],
                "core_positive_standard_heavy_record_count_all_altlocs": row["core_positive_standard_heavy_record_count_all_altlocs"],
                "core_zero_occupancy_standard_heavy_record_count": row["core_zero_occupancy_standard_heavy_record_count"],
                "core_positive_by_state": json.dumps(row["core_positive_standard_heavy_record_count_by_separate_state"]),
                "core_B_factor_max": row["core_B_factor_max"], "core_atoms_B_ge_80": row["core_atoms_B_ge_80"],
                "flank_summaries": json.dumps(flank_summaries), "raw_mmcif_sha256": row["raw_mmcif_sha256"],
            })
    with (OUT / f"target_residues_{region_id}.csv").open("w", newline="", encoding="utf-8") as handle:
        fields = ["pdb_id", "chain", "role", "target_auth_seq", "target_label_seq", "target_identity", "donor_label_seq", "donor_auth_seq", "donor_identity", "required_heavy_count", "deposited_heavy_record_count", "positive_heavy_record_count", "zero_occupancy_heavy_record_count", "observed_required_by_state", "missing_by_state", "complete_states", "strict_complete_altlocs", "occupancies_by_state", "B_factors_by_state", "atoms_B_ge_80"]
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            for auth in region_doc["full_auth"]:
                residue = row["target_residues"][str(auth)]
                mapping = row["target_residue_mapping"][str(auth)]
                states = residue["per_separate_state_completeness"]
                writer.writerow({
                    "pdb_id": row["pdb_id"], "chain": row["chain"], "role": residue["role"],
                    "target_auth_seq": auth, "target_label_seq": mapping["target_label_seq"], "target_identity": mapping["target_residue_identity"],
                    "donor_label_seq": mapping["donor_label_seq"], "donor_auth_seq": mapping["donor_auth_seq"], "donor_identity": residue["deposited_identity"],
                    "required_heavy_count": residue["required_standard_heavy_atom_count"],
                    "deposited_heavy_record_count": residue["deposited_standard_heavy_record_count"],
                    "positive_heavy_record_count": residue["positive_occupancy_standard_heavy_record_count"],
                    "zero_occupancy_heavy_record_count": residue["zero_occupancy_standard_heavy_record_count"],
                    "observed_required_by_state": json.dumps({state: f"{stats['observed_standard_heavy_atom_count']}/{stats['required_standard_heavy_atom_count']}" for state, stats in states.items()}),
                    "missing_by_state": json.dumps({state: stats["missing_standard_heavy_atom_names"] for state, stats in states.items()}),
                    "complete_states": json.dumps(residue["complete_positive_occupancy_states"]),
                    "strict_complete_altlocs": json.dumps(residue["complete_strict_altloc_states"]),
                    "occupancies_by_state": json.dumps({state: stats["occupancies_exact_all_records"] for state, stats in states.items()}),
                    "B_factors_by_state": json.dumps({state: stats["B_factors_exact_all_records"] for state, stats in states.items()}),
                    "atoms_B_ge_80": residue["atoms_B_ge_80_all_records"],
                })


def main() -> int:
    started = utc()
    pre = json.loads((LOGS / "pre_extension_integrity.json").read_text(encoding="utf-8"))
    previous_manifest = ROOT / "results" / "evidence_manifest.json"
    base.require(sha(previous_manifest) == pre["previous_manifest_sha256"], "prior evidence manifest changed before extension")
    base.require(not pre["mismatches"] and pre["previous_verification_ok"], "prior integrity failure")
    source_integrity = dict(pre, schema="bace2-new-donor-survey/other-gaps-source-integrity/1", analysis_started_at_utc=started)
    write_json(OUT / "source_integrity.json", source_integrity)
    retrieval = json.loads((ROOT / "results" / "source_retrieval.json").read_text(encoding="utf-8"))
    retrieval_by_pdb = {row["pdb_id"]: row for row in retrieval["records"]}
    previous_mappings = json.loads((ROOT / "results" / "full_construct_mappings.json").read_text(encoding="utf-8"))
    previous_by_pdb = {row["pdb_id"]: row for row in previous_mappings["mappings"]}
    region_documents = []
    for region_id, region in REGIONS.items():
        label_map = target_label_map(region)
        full_seq3 = [base.TARGET_SEQ3[label_map[auth] - 1] for auth in region["full_auth"]]
        core_seq3 = [base.TARGET_SEQ3[label_map[auth] - 1] for auth in region["core_auth"]]
        base.require("".join(base.AA3_TO_1[name] for name in full_seq3) == region["full_sequence"], f"{region_id}: full target sequence drift")
        base.require("".join(base.AA3_TO_1[name] for name in core_seq3) == region["core_sequence"], f"{region_id}: core target sequence drift")
        chains = []
        chain_mappings = {}
        alignment_summaries = {}
        for pdb in PDBS:
            parsed = base.parse_entry(pdb, retrieval_by_pdb[pdb])
            previous_map = previous_by_pdb[pdb]["full_construct_alignment"]
            base.require(parsed["alignment"]["full_label_map"] == previous_map["full_label_map"], f"{pdb}: verified full NW map drift")
            base.require(parsed["alignment"]["full_label_map_sha256"] == previous_map["full_label_map_sha256"], f"{pdb}: verified full NW hash drift")
            alignment_summaries[pdb] = {
                key: parsed["alignment"][key] for key in ("score", "aligned_pair_count", "identical_pair_count", "substitution_count", "target_gap_count", "donor_gap_count", "full_label_map_sha256")
            }
            chain_mappings[pdb] = {}
            for chain in CHAINS[pdb]:
                row = review_region_chain(pdb, chain, region_id, region, parsed)
                chains.append(row)
                chain_mappings[pdb][chain] = row["target_residue_mapping"]
        base.require(len(chains) == 20, f"{region_id}: expected 20 chains, got {len(chains)}")
        candidates = [{"pdb_id": row["pdb_id"], "chain": row["chain"], "full_including_flanks_complete": row["full_including_flanks_complete"]} for row in chains if row["core_complete"]]
        mapping_doc = {
            "schema": f"bace2-new-donor-survey/other-gaps-mapping/{region_id}/1",
            "region_id": region_id, "target_range": region["target_range"], "target_labels": region["target_labels"],
            "full_sequence_with_flanks": region["full_sequence"], "core_sequence": region["core_sequence"],
            "mapping_policy": "verified existing full-construct Needleman-Wunsch map (match2/mismatch-1/gap-2, D>U>L), recompute-and-compare, then per-chain scheme and atom identity checks; expected donor labels are sanity checks only",
            "previous_verified_mapping_artifact": str(ROOT / "results" / "full_construct_mappings.json"),
            "previous_verified_mapping_sha256": sha(ROOT / "results" / "full_construct_mappings.json"),
            "alignment_summaries": alignment_summaries, "explicit_chain_residue_mappings": chain_mappings,
        }
        write_json(OUT / "mappings" / f"{region_id}.json", mapping_doc)
        region_doc = {
            "schema": f"bace2-new-donor-survey/other-gaps-coverage/{region_id}/1",
            "region_id": region_id, **region,
            "target_label_map": {str(key): value for key, value in label_map.items()},
            "coordinate_policy": "model1; standard amino-acid heavy atoms; H/D excluded; zero occupancy unobserved; exact altlocs and separate states retained without A+B union/averaging/occupancy promotion",
            "classification_policy": "core residues only determine no_mapped_coverage/fragment_only/atom-complete classification; immediate flanks and full-including-flanks completeness are reported separately",
            "source_integrity_path": str(OUT / "source_integrity.json"),
            "mapping_path": str(OUT / "mappings" / f"{region_id}.json"),
            "chains": chains, "atom_complete_local_candidates": candidates,
            "classification_counts": dict(Counter(row["classification"] for row in chains)),
            "failures": [],
        }
        write_json(OUT / f"coverage_{region_id}.json", region_doc)
        write_region_csv(region_doc)
        region_documents.append(region_doc)
    summary = {
        "schema": "bace2-new-donor-survey/other-gaps-summary/1", "generated_at_utc": utc(),
        "regions": {doc["region_id"]: {"classification_counts": doc["classification_counts"], "atom_complete_local_candidates": doc["atom_complete_local_candidates"]} for doc in region_documents},
        "chain_count_per_region": 20, "target_chain_residue_counts": {"A285_A288_NSET": 80, "A322_A330_MMGAGLNYE": 180},
        "new_structures_fetched": 0, "previous_A175_A183_results_modified": False,
        "wave13_blockers_total": 19, "wave13_blockers_remaining": 19,
        "eligible_states": 0, "docking_runs": 0, "redocking_gates_unchanged": True,
        "models_consumed": 10, "model_cap": 30, "models_remaining": 20,
        "predictions_modeling_refinement_docking_coordinate_transfer": 0,
        "biological_or_docking_advancement_claimed": False,
    }
    write_json(OUT / "summary.json", summary)
    write_json(OUT / "other_bace2_gaps_ledger.json", {
        "schema": "bace2-new-donor-survey/other-gaps-combined-ledger/1",
        "generated_at_utc": utc(), "source_integrity": str(OUT / "source_integrity.json"),
        "regions": {doc["region_id"]: doc for doc in region_documents}, "summary": summary,
    })
    write_json(LOGS / "analysis_execution.json", {
        "started_at_utc": started, "finished_at_utc": utc(), "command": f"{sys.executable} -B {Path(__file__).resolve()}",
        "entries": list(PDBS), "chains_per_region": 20, "regions": list(REGIONS),
        "new_structures_fetched": 0, "previous_results_modified": False,
        "models_predictions_refinement_docking_coordinate_transfer": 0,
    })
    print(json.dumps(summary["regions"], indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
