#!/usr/bin/env python3
"""Deterministically package the additive Wave 17 BACE2 donor census.

The dated raw packet was acquired and independently analyzed before repository
integration. This driver never uses the network, Gemmi, modeling, coordinate
transfer, refinement, docking, credentials, or Research Desk. It canonicalizes
only the preserved raw evidence and invokes the independent standard-library
raw-mmCIF verifier and mutation harness before writing the dossier.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import os
import shutil
import tempfile
from pathlib import Path
from typing import Any

import verify_bace2_donor_census as independent

REPO_ROOT = Path(__file__).resolve().parent.parent
RAW_ROOT = REPO_ROOT / "analysis" / "bace2-donor-census-raw-2026-12-18"
OUT = REPO_ROOT / "analysis" / "bace2-donor-census-run-2026-12-18"
WAVE11 = REPO_ROOT / "analysis" / "bace-pair-readiness-run-2026-12-15"
WAVE12 = REPO_ROOT / "analysis" / "bace-verubecestat-redocking-run-2026-12-15"
WAVE13 = REPO_ROOT / "analysis" / "bace-receptor-state-policy-run-2026-12-16"
WAVE14 = REPO_ROOT / "analysis" / "bace-template-feasibility-run-2026-12-16"
WAVE15 = REPO_ROOT / "analysis" / "bace-expanded-donor-run-2026-12-16"
WAVE15_RAW = REPO_ROOT / "analysis" / "bace-expanded-donor-raw-2026-12-16"
WAVE16 = REPO_ROOT / "analysis" / "bace-esmfold2-refinement-run-2026-12-17"
WAVE16_RAW = REPO_ROOT / "analysis" / "bace-esmfold2-refinement-raw-2026-12-17"
BASE_COMMIT = "8be72b3e7a3d56197c22050a984e54a8653339ba"
BRANCH = "wave17-bace2-donor-census-2026-12-18"  # SECRETS-GUARD-IGNORE: public wave branch label
STATUS = "BACE2_DONOR_CENSUS_COMPLETE_NO_MODELING_OR_DOCKING"
PDBS = independent.PDBS
CHAINS = independent.CHAINS
REGIONS = independent.REGIONS
RAW_REL = "analysis/bace2-donor-census-raw-2026-12-18"
OUT_REL = "analysis/bace2-donor-census-run-2026-12-18"
SEEDS = [20261215, 20261216, 20261217, 20261218]
PINS = {
    "wave13_receipt": "c6c8476d725a6a58759f976311bcb72aec8d847411cc7889e7eb656ad9cad2fe",
    "wave14_receipt": "1dd55035fcc2039378de45c08c77f0bd65d803433b95e664e9b5a8240b2dc6c5",
    "wave15_receipt": "5f747f44c789636ffbd2c8b930d38d6f1bdc9918ff0844413e4a67d052eabfd5",
    "wave16_receipt": "92f3fbaf8b02cf045db85461e31f6cdf59f9a881f92b68192391852fb7f9d68a",
}
PRIOR_BACE2 = ["7D5B", "6JSZ", "7D5U", "7F1G", "3ZKM", "3ZKN", "4BFB", "7N4N"]


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sha_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def meta(path: Path) -> dict[str, Any]:
    return {"bytes": path.stat().st_size, "sha256": sha(path)}


def load(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def write_bytes(path: Path, data: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)


def write_json(path: Path, value: Any) -> None:
    write_bytes(path, (json.dumps(value, indent=2, allow_nan=False) + "\n").encode())


def tree_record(root: Path) -> dict[str, Any]:
    files = sorted(path for path in root.rglob("*") if path.is_file())
    digest = sha_bytes("".join(f"{path.relative_to(root).as_posix()}\0{sha(path)}\n" for path in files).encode())
    return {"file_count": len(files), "tree_sha256": digest}


def raw_file(relative: str) -> Path:
    return RAW_ROOT / relative


def raw_json(relative: str) -> Any:
    return load(raw_file(relative))


def csv_bytes(fieldnames: list[str], rows: list[dict[str, Any]]) -> bytes:
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(buffer, fieldnames=fieldnames, lineterminator="\r\n")
    writer.writeheader()
    writer.writerows(rows)
    return buffer.getvalue().encode()


def regional_chain_rows() -> list[dict[str, Any]]:
    primary = raw_json("results/review_ledger.json")["chain_coverage"]
    middle = raw_json("results/other_bace2_gaps/coverage_A285_A288_NSET.json")["chains"]
    terminal = raw_json("results/other_bace2_gaps/coverage_A322_A330_MMGAGLNYE.json")["chains"]
    rows: list[dict[str, Any]] = []
    for region_id, records in [("A175_A183_GSGT", primary), ("A285_A288_NSET", middle), ("A322_A330_MMGAGLNYE", terminal)]:
        require(len(records) == 20, f"{region_id}: raw chain count drift")
        rows.extend(dict(row, region_id=region_id) for row in records)
    require(len(rows) == 60, "combined chain-region count drift")
    return rows


def core_numbers(region_id: str) -> tuple[int, ...]:
    return REGIONS[region_id]["core_auth"]


def chain_compact(row: dict[str, Any], fresh: dict[tuple[str, str, str, int], dict[str, Any]]) -> dict[str, Any]:
    region_id = row["region_id"]
    core_b = [value for number in core_numbers(region_id) for value in fresh[(region_id, row["pdb_id"], row["chain"], number)]["B_factors_exact_all_records"]]
    if region_id == "A175_A183_GSGT":
        core_complete = row["full_P176_T182_complete"]
        full_complete = all(row["target_residues"][str(number)]["complete_positive_occupancy_states"] for number in range(175, 184))
        return {
            "region_id": region_id, "pdb_id": row["pdb_id"], "chain": row["chain"],
            "classification": row["classification"], "core_complete": core_complete,
            "full_including_flanks_complete": full_complete,
            "core_positive_occupancy_residues": json.dumps(row["positive_occupancy_segment_residues"], separators=(",", ":")),
            "core_complete_residues": json.dumps(row["atom_complete_segment_residues"], separators=(",", ":")),
            "core_required_standard_heavy_total": sum(row["target_residues"][str(number)]["required_standard_heavy_atom_count"] for number in core_numbers(region_id)),
            "core_positive_standard_heavy_record_count_all_altlocs": sum(row["target_residues"][str(number)]["positive_occupancy_standard_heavy_record_count"] for number in core_numbers(region_id)),
            "core_zero_occupancy_standard_heavy_record_count": sum(row["target_residues"][str(number)]["zero_occupancy_standard_heavy_record_count"] for number in core_numbers(region_id)),
            "core_B_factor_max": max(core_b, default=None),
            "core_atoms_B_ge_80": sum(value >= 80 for value in core_b),
            "raw_mmcif_sha256": row["raw_mmcif_sha256"],
        }
    return {
        "region_id": region_id, "pdb_id": row["pdb_id"], "chain": row["chain"],
        "classification": row["classification"], "core_complete": row["core_complete"],
        "full_including_flanks_complete": row["full_including_flanks_complete"],
        "core_positive_occupancy_residues": json.dumps(row["core_positive_occupancy_residues"], separators=(",", ":")),
        "core_complete_residues": json.dumps(row["core_complete_residues"], separators=(",", ":")),
        "core_required_standard_heavy_total": row["core_required_standard_heavy_total"],
        "core_positive_standard_heavy_record_count_all_altlocs": row["core_positive_standard_heavy_record_count_all_altlocs"],
        "core_zero_occupancy_standard_heavy_record_count": row["core_zero_occupancy_standard_heavy_record_count"],
        "core_B_factor_max": max(core_b, default=None), "core_atoms_B_ge_80": sum(value >= 80 for value in core_b),
        "raw_mmcif_sha256": row["raw_mmcif_sha256"],
    }


CHAIN_FIELDS = ["region_id", "pdb_id", "chain", "classification", "core_complete", "full_including_flanks_complete", "core_positive_occupancy_residues", "core_complete_residues", "core_required_standard_heavy_total", "core_positive_standard_heavy_record_count_all_altlocs", "core_zero_occupancy_standard_heavy_record_count", "core_B_factor_max", "core_atoms_B_ge_80", "raw_mmcif_sha256"]
RESIDUE_FIELDS = ["region_id", "pdb_id", "chain", "role", "target_auth_seq", "target_label_seq", "target_identity", "donor_label_seq", "donor_auth_seq", "donor_identity", "required_heavy_count", "deposited_heavy_record_count", "positive_heavy_record_count", "zero_occupancy_heavy_record_count", "complete_states", "strict_complete_altlocs", "occupancies_by_state", "B_factors_by_state", "B_factor_min_all", "B_factor_max_all", "atoms_B_ge_80", "raw_mmcif_sha256"]


def residue_compact(row: dict[str, Any], number: int, fresh: dict[tuple[str, str, str, int], dict[str, Any]]) -> dict[str, Any]:
    region_id = row["region_id"]
    residue = row["target_residues"][str(number)]
    mapping = row["target_residue_mapping"][str(number)]
    fresh_record = fresh[(region_id, row["pdb_id"], row["chain"], number)]
    require(residue["B_factor_min_all_records"] == fresh_record["B_factor_min_all_records"] and residue["B_factor_max_all_records"] == fresh_record["B_factor_max_all_records"] and residue["atoms_B_ge_80_all_records"] == fresh_record["atoms_B_ge_80_all_records"], f"{region_id} {row['pdb_id']} {row['chain']} {number}: preserved/fresh B extrema mismatch")
    require(residue["per_separate_state_completeness"].keys() == fresh_record["per_separate_state_completeness"].keys(), f"{region_id} {row['pdb_id']} {row['chain']} {number}: fresh B state scope mismatch")
    for state, fresh_state in fresh_record["per_separate_state_completeness"].items():
        preserved_state = residue["per_separate_state_completeness"][state]
        require(all(preserved_state[key] == fresh_state[key] for key in ["B_factors_exact_all_records", "B_factor_min_all_records", "B_factor_max_all_records", "B_factor_mean_positive_occupancy"]), f"{region_id} {row['pdb_id']} {row['chain']} {number} {state}: fresh per-state B mismatch")
    states = residue["per_separate_state_completeness"]
    fresh_states = fresh_record["per_separate_state_completeness"]
    role = "core" if number in core_numbers(region_id) else "immediate_flank"
    return {
        "region_id": region_id, "pdb_id": row["pdb_id"], "chain": row["chain"], "role": role,
        "target_auth_seq": number, "target_label_seq": mapping["target_label_seq"],
        "target_identity": mapping["target_residue_identity"], "donor_label_seq": mapping["donor_label_seq"],
        "donor_auth_seq": mapping["donor_auth_seq"], "donor_identity": residue["deposited_identity"],
        "required_heavy_count": residue["required_standard_heavy_atom_count"],
        "deposited_heavy_record_count": residue["deposited_standard_heavy_record_count"],
        "positive_heavy_record_count": residue["positive_occupancy_standard_heavy_record_count"],
        "zero_occupancy_heavy_record_count": residue["zero_occupancy_standard_heavy_record_count"],
        "complete_states": json.dumps(residue["complete_positive_occupancy_states"], separators=(",", ":")),
        "strict_complete_altlocs": json.dumps(residue["complete_strict_altloc_states"], separators=(",", ":")),
        "occupancies_by_state": json.dumps({state: stats["occupancies_exact_all_records"] for state, stats in states.items()}, separators=(",", ":")),
        "B_factors_by_state": json.dumps({state: stats["B_factors_exact_all_records"] for state, stats in fresh_states.items()}, separators=(",", ":")),
        "B_factor_min_all": fresh_record["B_factor_min_all_records"], "B_factor_max_all": fresh_record["B_factor_max_all_records"],
        "atoms_B_ge_80": fresh_record["atoms_B_ge_80_all_records"], "raw_mmcif_sha256": row["raw_mmcif_sha256"],
    }


def chain_csv(fresh: dict[tuple[str, str, str, int], dict[str, Any]]) -> bytes:
    return csv_bytes(CHAIN_FIELDS, [chain_compact(row, fresh) for row in regional_chain_rows()])


def residue_csv(fresh: dict[tuple[str, str, str, int], dict[str, Any]]) -> bytes:
    rows = [residue_compact(row, number, fresh) for row in regional_chain_rows() for number in REGIONS[row["region_id"]]["full_auth"]]
    require(len(rows) == 440, "combined residue CSV count drift")
    return csv_bytes(RESIDUE_FIELDS, rows)


def summary_document() -> dict[str, Any]:
    first = raw_json("results/summary.json")
    other = raw_json("results/other_bace2_gaps/summary.json")
    expected = {
        "A175_A183_GSGT": {"no_mapped_coverage": 17, "fragment_only": 3},
        "A285_A288_NSET": {"atom_complete_local_candidate_requires_modeling_and_independent_validation": 12, "no_mapped_coverage": 7, "fragment_only": 1},
        "A322_A330_MMGAGLNYE": {"atom_complete_local_candidate_requires_modeling_and_independent_validation": 6, "fragment_only": 11, "no_mapped_coverage": 3},
    }
    actual = {
        "A175_A183_GSGT": first["classification_counts"],
        "A285_A288_NSET": other["regions"]["A285_A288_NSET"]["classification_counts"],
        "A322_A330_MMGAGLNYE": other["regions"]["A322_A330_MMGAGLNYE"]["classification_counts"],
    }
    require(actual == expected, "canonical regional classification drift")
    candidates = {
        "A175_A183_GSGT": first["atom_complete_local_candidates"],
        "A285_A288_NSET": other["regions"]["A285_A288_NSET"]["atom_complete_local_candidates"],
        "A322_A330_MMGAGLNYE": other["regions"]["A322_A330_MMGAGLNYE"]["atom_complete_local_candidates"],
    }
    require(candidates["A175_A183_GSGT"] == [] and len(candidates["A285_A288_NSET"]) == 12 and len(candidates["A322_A330_MMGAGLNYE"]) == 6, "atom-complete candidate partition drift")
    return {
        "schema": "reversible-iris-color-change/bace2-donor-census-summary/1", "status": STATUS,
        "new_experimental_entry_count": 11, "new_receptor_chain_count": 20,
        "chain_region_record_count": 60, "target_chain_residue_record_count": 440,
        "original_raw_evidence_file_count": 101, "additive_rereview_correction_file_count": 4,
        "current_raw_evidence_file_count": 105, "raw_and_canonical_B_extrema_records_verified": 440,
        "mutation_case_count": 13,
        "region_residue_counts": {"A175_A183_GSGT": 180, "A285_A288_NSET": 80, "A322_A330_MMGAGLNYE": 180},
        "classification_counts": actual, "atom_complete_local_candidates": candidates,
        "G179_S180_unobserved_in_all_20_new_chains": True,
        "full_P176_T182_or_G179_T182_chain_count": 0,
        "NSET_full_including_flanks_complete_count": 11,
        "N285_missing_only_in_6UJ0A_among_12_core_complete_chains": True,
        "MMGAGLNYE_full_including_flanks_complete_count": 6,
        "combined_experimental_Q9Y5Z0_entity_count": 19,
        "prior_experimental_Q9Y5Z0_entity_count": 8,
        "predicted_not_experimental_counted_as_donor": False,
        "wave13_blockers_total": 19, "wave13_blockers_remaining": 19,
        "models_consumed_total": 10, "model_cap": 30, "models_remaining": 20,
        "new_models_predictions_refinement_coordinate_transfer_or_docking": 0,
        "eligible_states": 0, "docking_runs": 0, "candidate_promotions": 0,
        "redocking_gates_unchanged": True, "next_modeling_scope": "not_authorized",
    }


def source_document() -> dict[str, Any]:
    provenance = raw_json("results/source_provenance.json")
    retrieval = raw_json("results/source_retrieval.json")
    require(retrieval["attempted_count"] == retrieval["successful_count"] == 11 and retrieval["failed_count"] == 0 and not retrieval["records"][0]["failure"], "retrieval disposition drift")
    structures = {}
    for source in provenance["sources"]:
        pdb = source["pdb_id"]
        download = dict(source["download"])
        download["raw_mmcif_path"] = f"{RAW_REL}/sources/{pdb}.cif"
        download["response_headers_path"] = f"{RAW_REL}/logs/{pdb}.response-headers.txt"
        structures[pdb] = {
            "pdb_id": pdb, "title": source["title"], "experimental_method": source["experimental_method"],
            "resolution_angstrom": source["resolution_angstrom"], "deposition_date": source["deposition_date"],
            "current_revision": source["current_revision"], "revision_history": source["revision_history"],
            "uniprot_accessions": source["uniprot_accessions_in_struct_ref_seq"], "entity_id": "1",
            "entity_description": source["entity_description"], "entity_pdbx_mutation": source["entity_pdbx_mutation"],
            "entity_sequence_length": source["entity_sequence_length"],
            "entity_sequence_one_letter_sha256": source["entity_sequence_sha256"],
            "entity_sequence_three_letter_sha256": source["entity_sequence_three_letter_sha256"],
            "full_entity_sequences_and_revision_source": f"{RAW_REL}/results/source_provenance.json",
            "receptor_auth_chains": source["receptor_auth_chains"], "model_numbers_deposited": source["model_numbers_deposited"],
            "coordinate_model_reviewed": 1, "download": download,
            "coordinates_modeled": False, "donor_atoms_copied_to_target": False,
        }
    require(set(structures) == set(PDBS), "canonical source scope drift")
    return {
        "schema": "reversible-iris-color-change/bace2-donor-census-source-provenance/1",
        "raw_directory": RAW_REL, "raw_mmcif_file_count": 11, "structures": structures,
        "raw_acquisition": {"attempted": 11, "successful": 11, "failed": 0, "failed_retrievals": [], "failure_disposition": f"{RAW_REL}/logs/failure-disposition.json", "development_failures_resolved_retained": True},
        "complete_retrieval_logs": f"{RAW_REL}/logs", "source_retrieval_ledger": f"{RAW_REL}/results/source_retrieval.json",
        "historical_artifacts_modified": False, "raw_structure_modifications_after_retrieval": False,
        "generation_network_access": False, "software_installed": False, "coordinate_modeling_invoked": False,
        "donor_coordinate_transfer_invoked": False, "refinement_invoked": False, "docking_engine_invoked": False,
    }


def entity_document() -> dict[str, Any]:
    new_source = source_document()["structures"]
    old14 = load(WAVE14 / "source_provenance.json")["structures"]
    old15 = load(WAVE15 / "source_provenance.json")["structures"]
    entries = []
    for pdb in PDBS:
        row = new_source[pdb]
        entries.append({
            "pdb_id": pdb, "uniprot": "Q9Y5Z0", "entity_id": "1", "evidence_class": "new_experimental_raw_analysis",
            "experimental_method": row["experimental_method"], "entity_sequence_length": row["entity_sequence_length"],
            "entity_sequence_one_letter_sha256": row["entity_sequence_one_letter_sha256"],
            "raw_mmcif": f"{RAW_REL}/sources/{pdb}.cif", "raw_mmcif_sha256": row["download"]["raw_mmcif_sha256"],
            "evidence_report": f"{OUT_REL}/BACE2_DONOR_CENSUS.md", "raw_ledger": f"{RAW_REL}/results/review_ledger.json",
        })
    for pdb in PRIOR_BACE2:
        expanded = pdb in old15
        row = old15[pdb] if expanded else old14[pdb]
        wave = "wave15" if expanded else "wave11_wave14"
        receipt_pin = PINS["wave15_receipt"] if expanded else PINS["wave14_receipt"]
        report = "analysis/bace-expanded-donor-run-2026-12-16/BACE_EXPANDED_DONOR.md" if expanded else "analysis/bace-template-feasibility-run-2026-12-16/BACE_TEMPLATE_FEASIBILITY.md"
        entries.append({
            "pdb_id": pdb, "uniprot": "Q9Y5Z0", "entity_id": "1", "evidence_class": "prior_independently_pinned_experimental_not_reanalyzed",
            "prior_evidence_wave": wave, "prior_report": report, "prior_receipt_sha256": receipt_pin,
            "entity_sequence_sha256": row["entity_sequence_sha256"], "raw_mmcif": row["raw_mmcif"],
            "raw_mmcif_sha256": row["raw_mmcif_sha256"], "new_raw_analysis_performed_in_wave17": False,
        })
    require(len(entries) == 19 and len({row["pdb_id"] for row in entries}) == 19, "19-entity census drift")
    return {
        "schema": "reversible-iris-color-change/bace2-experimental-entity-census/1",
        "uniprot": "Q9Y5Z0", "combined_experimental_entity_count": 19,
        "new_experimental_entity_count": 11, "prior_pinned_experimental_entity_count": 8,
        "experimental_entries": entries,
        "predicted_not_experimental": [{
            "model_id": "AF-Q9Y5Z0-F1", "version": 6, "uniprot": "Q9Y5Z0",
            "canonical_metadata_url": "https://alphafold.ebi.ac.uk/entry/Q9Y5Z0",
            "classification": "predicted_not_experimental", "donor": False,
            "coordinates_included": False, "coordinate_file_hash": None,
            "counted_in_19_experimental_entities": False,
            "reason": "AlphaFold prediction metadata is retained canonically without coordinates; it is not an experimental donor or new prediction.",
        }],
        "no_new_prediction_or_coordinate_generation": True,
    }


def state_document() -> dict[str, Any]:
    ledger = raw_json("results/review_ledger.json")
    sources = {row["pdb_id"]: row for row in raw_json("results/source_provenance.json")["sources"]}
    inventories = {}
    for row in ledger["entry_inventory_and_asymmetry"]:
        pdb = row["pdb_id"]
        source = sources[pdb]
        inventories[pdb] = dict(row,
            entry_state_from_title_and_ligands=source["entry_state_from_title_and_ligands"],
            title_ligand_state=source["title_ligand_state"],
            apo_inhibitor_inventory_policy=source["apo_inhibitor_inventory_policy"],
            water_and_state_coherence_established=False,
            donor_water_or_contacts_are_target_native=False,
        )
    require(len(inventories) == 11, "state-context inventory scope drift")
    return {
        "schema": "reversible-iris-color-change/bace2-donor-state-context-inventory/1",
        "entry_inventories": inventories,
        "altloc_policy": "exact altlocs plus separately tracked states; shared blank atoms inherited individually only when not overridden; no A+B union, coordinate averaging, or occupancy promotion",
        "zero_occupancy_policy": "zero occupancy is unobserved", "B_factor_policy": "exact per-atom values and B>=80 context are retained, never used as a validation cutoff",
        "water_state_coherence_established": False, "transferability_established": False,
        "native_7D5B_geometry_established": False, "modeling_or_docking_readiness_established": False,
    }


def historical_document() -> dict[str, Any]:
    blockers = load(WAVE13 / "blockers.json")
    require(len(blockers["blockers"]) == 19, "Wave13 blocker drift")
    cap = load(WAVE16 / "receipt.json")["cap_accounting"]
    require(cap["consumed_total"] == 10 and cap["remaining_global_cap"] == 20 and cap["global_model_cap"] == 30, "Wave16 cap drift")
    roots = {"wave11": WAVE11, "wave12": WAVE12, "wave13": WAVE13, "wave14": WAVE14, "wave15": WAVE15, "wave15_raw": WAVE15_RAW, "wave16": WAVE16, "wave16_raw": WAVE16_RAW}
    return {
        "schema": "reversible-iris-color-change/bace2-donor-census-historical-preservation/1",
        "historical_artifacts_modified": False,
        "previous_A175_A183_file_count": 60, "two_region_additive_source_file_count": 39,
        "original_raw_file_count_including_manifests": 101,
        "additive_rereview_correction_file_count": 4,
        "raw_manifest_count_including_manifests": 105,
        "previous_A175_A183_manifest_sha256": sha(raw_file("results/evidence_manifest.json")),
        "two_region_additive_manifest_sha256": sha(raw_file("results/other_bace2_gaps/evidence_manifest.json")),
        "current_manifest_sha256": sha(raw_file("corrections/b-extrema-rereview-manifest.json")),
        "correction_record_sha256": sha(raw_file("corrections/b-extrema-rereview-2026-12-18.json")),
        "superseded_raw_verifier_versions_preserved": 2,
        "raw_mmcif_byte_preserved": True, "original_scientific_ledgers_byte_preserved": True,
        "new_raw_tree": tree_record(RAW_ROOT),
        "prior_trees": {name: tree_record(root) for name, root in roots.items()},
        "prior_receipt_sha256": PINS,
        "wave13_blockers": blockers["blockers"], "all_19_wave13_blockers_unresolved": True,
        "model_accounting": {"consumed_total": 10, "global_model_cap": 30, "remaining_global_cap": 20, "new_wave17_models": 0},
        "redocking_gates_unchanged": True, "unified_historical_counts": {"runs": 14, "outputs": 85, "tracked_input_pins": 21},
    }


def redocking_gates() -> dict[str, Any]:
    old = load(WAVE14 / "run_manifest.json")["acceptance"]
    require(old == {"same_frame_symmetry_aware_exact_mapped_native_heavy_atom_RMSD_max_angstrom": 2.0, "alignment_allowed": False, "reference_substitution_allowed": False, "seed_relaxation_allowed": False, "all_required_native_catalytic_contacts_both_targets": True, "every_seed": SEEDS, "affinity_score_is_pose_validation": False, "passed": False}, "redocking gate drift")
    return old


def policy_document() -> dict[str, Any]:
    old = load(WAVE14 / "model_uncertainty_policy.json")
    return dict(old,
        schema="reversible-iris-color-change/bace2-donor-census-model-policy/1", status=STATUS,
        wave14_policy_sha256=sha(WAVE14 / "model_uncertainty_policy.json"),
        atom_complete_donor_coordinates_are_validated_native_like_templates=False,
        donor_atoms_copied_to_target_models=False, native_contact_recovery_inferred=False,
        model_accounting={"consumed_total": 10, "global_model_cap": 30, "remaining_global_cap": 20, "new_wave17_models": 0},
        next_modeling_scope="not_authorized", eligible_state_count=0, candidate_promotion_allowed=False,
    )


def manifest_document() -> dict[str, Any]:
    return {
        "schema": "reversible-iris-color-change/bace2-donor-census-run-manifest/1",
        "wave": 17, "date": "2026-12-18", "base_commit": BASE_COMMIT, "branch": BRANCH, "status": STATUS,
        "new_experimental_entry_count": 11, "new_receptor_chain_count": 20,
        "chain_region_record_count": 60, "target_chain_residue_record_count": 440,
        "combined_experimental_Q9Y5Z0_entity_count": 19,
        "original_raw_evidence_file_count": 101, "additive_rereview_correction_file_count": 4,
        "current_raw_evidence_file_count": 105,
        "raw_and_canonical_residue_B_extrema_records_verified": 440, "mutation_case_count": 13,
        "generated_model_count": 0, "generated_models": [], "new_prediction_count": 0,
        "model_accounting": {"consumed_total": 10, "global_model_cap": 30, "remaining_global_cap": 20, "new_wave17_models": 0},
        "eligible_state_count": 0, "executable_planned_docking_run_count": 0, "planned_docking_runs": [],
        "actual_docking_run_count": 0, "completed_docking_run_count": 0, "failed_docking_run_count": 0,
        "docking_executed": False, "docking_engine_invoked": False, "scores": [], "rmsd_values": [],
        "candidate_promotion_count": 0, "candidate_promotion_allowed": False,
        "donor_atoms_copied_to_target_count": 0, "native_contact_recovery_claimed": False,
        "coordinate_transfer_invoked": False, "refinement_invoked": False,
        "native_7D5B_geometry_established": False, "transferability_established": False,
        "water_state_coherence_established": False, "modeling_or_docking_readiness_established": False,
        "INTERNAL_CHAIN_GAP_NO_CONSERVATIVE_ENVELOPE_cleared": False,
        "acceptance": redocking_gates(), "wave13_blockers_remaining": 19,
        "next_modeling_scope": "not_authorized", "next_scope_permitted": False,
    }


def blockers_document() -> dict[str, Any]:
    historical = historical_document()
    return {
        "schema": "reversible-iris-color-change/bace2-donor-census-blockers/1", "status": STATUS,
        "wave13_blockers_total": 19, "wave13_blockers_remaining": 19,
        "wave13_blockers": historical["wave13_blockers"], "all_19_blockers_independently_unresolved": True,
        "local_donor_coordinates_do_not_clear": ["INTERNAL_CHAIN_GAP_NO_CONSERVATIVE_ENVELOPE", "native_7D5B_geometry", "transferability", "water_state_coherence", "modeling_readiness", "docking_readiness"],
        "atom_complete_coordinates_are_not_native_geometry": True,
        "eligible_state_count": 0, "docking_run_count": 0, "candidate_promotion_count": 0,
        "next_modeling_scope": "not_authorized",
    }


def no_run_document() -> dict[str, Any]:
    return {
        "schema": "reversible-iris-color-change/bace2-donor-census-no-actions/1", "status": STATUS,
        "new_models": 0, "new_predictions": 0, "coordinate_transfers": 0, "refinements": 0,
        "eligible_states": 0, "docking_runs": 0, "candidate_promotions": 0,
        "models_consumed_total": 10, "model_cap": 30, "models_remaining": 20,
        "biological_claims": False, "docking_or_modeling_readiness_claims": False,
        "next_modeling_scope": "not_authorized",
    }


def environment_document() -> dict[str, Any]:
    return {
        "schema": "reversible-iris-color-change/bace2-donor-census-environment/1",
        "runtime_contract": "Python standard library only; canonical generation and independent verification are offline and relocation-safe",
        "third_party_packages_required_for_generation_or_verification": False,
        "unified_and_explorer_ci_dependencies": ["numpy", "rdkit"],
        "rdkit_and_inchi_import_assertion_required_in_ci": True,
        "raw_acquisition_network_access": True, "generation_network_access": False,
        "software_installed": False, "coordinate_modeling_invoked": False,
        "new_prediction_invoked": False, "donor_coordinate_transfer_invoked": False,
        "refinement_invoked": False, "docking_engine_invoked": False,
        "other_repositories_modified": False, "credentials_or_research_desk_used": False,
    }


def commands_document() -> dict[str, Any]:
    return {
        "schema": "reversible-iris-color-change/bace2-donor-census-commands/1",
        "scientific_driver": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -S analysis/run_bace2_donor_census.py --execute",
        "receipt_regeneration": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -S analysis/run_bace2_donor_census.py --finalize",
        "offline_verifier": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_bace2_donor_census.py --offline --receipt-sha256 <release-receipt-sha256> --json",
        "online_verifier": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_bace2_donor_census.py --online --receipt-sha256 <release-receipt-sha256> --json",
        "focused_tests": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -m unittest analysis.test_bace2_donor_census -v",
        "mutation_tests": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_bace2_donor_census.py --offline --receipt-sha256 <release-receipt-sha256> --mutation-tests --json",
        "unified_receipt_verifier": "python -B analysis/verify_wave_receipts.py --check-explorer --json",
        "ci_dependency_install": "python -m pip install numpy rdkit",
        "ci_dependency_assertion": "python -B -c \"import rdkit; from rdkit import Chem; from rdkit.Chem import inchi; print(rdkit.__version__)\"",
        "external_pin": ".github/workflows/bace2-donor-census.yml contains the final literal receipt SHA-256",
        "online_policy": "online mode re-fetches each exact RCSB URL without redirects, bounds every response, compares bytes and SHA-256, and writes nothing; offline mode forbids verifier network access",
    }


def report_text() -> str:
    return f"""# Wave 17 — BACE2 new-donor experimental census

## Status: {STATUS}

This additive AI-assisted hobby-research dossier canonicalizes exactly **11 new experimental BACE2 entries, 20 receptor chains, 60 chain-region records and 440 target chain-residue records**. It preserves the complete dated raw packet under `{RAW_REL}`: exact current RCSB mmCIF bytes, response headers, UTC retrieval and failure dispositions, full sequences and revisions, full Needleman–Wunsch alignments, per-chain author/label maps, per-residue/per-altloc/per-atom ledgers, compact regional CSVs, water/ligand/helper/mutation/asymmetry inventories, and the earlier independent verification and mutation receipts. The original manifests retain **60 A175–A183 files plus 39 additive two-region files**; both original manifests are also retained, giving an original 101-file packet. Independent re-review added two byte-exact superseded verifier copies, an explicit correction record and a current additive manifest, giving **105 current raw files** without changing raw mmCIFs or scientific ledger values.

**No new predictions, modeling, coordinate transfer, refinement, docking, or biological claims occurred.** Generated models in this wave: 0; eligible states: 0; docking runs: 0; candidate promotions: 0. Overall model accounting remains **10/30 consumed and 20 remaining**. All **19 Wave 13 blockers remain unresolved**, all redocking gates are unchanged, and any next modeling scope is **not_authorized**.

## Canonical regional results

### A175–A183 / P176–T182 / G179–T182

The 180 target chain-residue records contain **17 `no_mapped_coverage`, 3 `fragment_only`, and zero atom-complete local chains**. The only segment fragments are **6UJ0A P176/V177/A178; 6UJ0B P176/V177; and 6UJ1A P176/G181/T182**. No chain covers full P176–T182 or G179–T182. **G179 and S180 remain unobserved in all 20 new chains.** These negative results and all absent flank records are retained rather than simplified away.

### A285–A288 / S286–E287

The 80 records contain **12 atom-complete local chains**: 2EWY A/B/C/D; 3ZKQ A; 3ZKX A; 3ZL7 A; 3ZLQ A/B; 6UJ0 A/B; and 6UJ1 A. There is **1 fragment-only chain (6UJ1B)** and **7 no-coverage chains**. Full NSET including both immediate flanks is complete in **11/12** core-complete chains; **6UJ0A lacks N285**. Core/full required-heavy checksums remain SE=15 and NSET=30.

### A322–A330 / M323–Y329

The 180 records contain **6 atom-complete local chains with complete MMGAGLNYE flanks**: 2EWY A/B/C/D and 3ZLQ A/B. The remaining records are **11 fragment-only and 3 no-coverage**. Core/full required-heavy checksums remain MGAGLNY=49 and MMGAGLNYE=66.

Model 1 and standard amino-acid heavy atoms are used throughout. Hydrogens/deuteriums are excluded; zero occupancy is unobserved; exact altlocs and separately tracked states are never unioned or averaged; occupancies are never promoted. Exact per-atom occupancies and B factors and every B>=80 context flag remain in the raw ledgers and the 440-row canonical residue CSV. B>=80 is context, not a completeness or validation cutoff. Immediate-flank distances use only positive-occupancy atoms on the same author chain and matching separate state.

## Source, state and combined entity boundaries

`source_provenance.json` indexes all 11 exact URLs, UTC retrieval records, bytes, SHA-256 values, current and historical mmCIF revisions, entity sequence hashes, methods, resolutions and receptor scopes. Full one-letter and three-letter sequences remain in the raw source packet. No retrieval, source-mapping or coordinate-analysis failure is omitted; resolved development failures are separately dispositioned. `state_context_inventory.json` retains title/ligand state, exact nonwater hetero and water inventories, helper classes, mutations/construct differences and chain asymmetry. No 66F is present in these 11 entries.

Together with the eight prior pinned experimental Q9Y5Z0 entities (7D5B, 6JSZ, 7D5U, 7F1G, 3ZKM, 3ZKN, 4BFB and 7N4N), the combined experimental census is now **19 Q9Y5Z0 entities**. `experimental_entity_census.json` gives exact old and new raw/report/receipt references. Prior Wave 11/14 and additive Wave 15 findings are linked only; they were not rewritten or treated as new Wave 17 raw analysis. **AlphaFold AF-Q9Y5Z0-F1 v6 is `predicted_not_experimental`, is not a donor, and is recorded only as canonical metadata without coordinates or inclusion in the 19-entity count.**

## Claim and readiness boundary

Local donor coordinates—even atom-complete coordinates with complete flanks—do **not** clear `INTERNAL_CHAIN_GAP_NO_CONSERVATIVE_ENVELOPE`, establish native 7D5B geometry, establish transferability or water/state coherence, or establish modeling/docking readiness. Deposited donor coordinates are not observed target coordinates and are not validated native-like templates. Donor waters, ligands, helpers, alternate states and chain asymmetry remain state-specific context, not target-native evidence.

The standalone standard-library verifier independently reparses all 11 raw mmCIFs, recomputes full mappings, 60 chain classifications, 440 residue ledgers, occupancies, altlocs, B factors, flanks, CSVs, source hashes and all claim/cap boundaries. It verifies the 60+39 preserved raw artifacts, both original manifests and the additive correction/supersession inventory, binds every canonical output and analysis source to `receipt.json`, freshly derives all 440 residue and 60 chain B-extrema records from raw atoms, and includes **13 mutation checks** for swapped residues, missing atoms, zero occupancy, altloc union, wrong mapping, source-hash change, omitted chains, stale/contradictory receipts, report tampering, raw-artifact deletion and a B-extrema-only mutation with internally rehashed manifests/source integrity. Online mode re-fetches the exact URLs without redirects and compares bounded bytes/hashes; offline mode forbids network access. Relocated verification uses only repository-relative evidence.

**No model or docking action was authorized or performed in Wave 17. No pose recovery, affinity, selectivity, iris efficacy, safety, reversibility, PK, clinical readiness, dose/regimen or human/animal-use recommendation is established.**
"""


def build_documents(raw_verification: dict[str, Any], mutations: dict[str, Any], fresh: dict[tuple[str, str, str, int], dict[str, Any]]) -> dict[str, bytes]:
    documents: dict[str, Any] = {
        "census_summary.json": summary_document(), "source_provenance.json": source_document(),
        "experimental_entity_census.json": entity_document(), "state_context_inventory.json": state_document(),
        "historical_preservation.json": historical_document(), "model_uncertainty_policy.json": policy_document(),
        "run_manifest.json": manifest_document(), "blockers.json": blockers_document(),
        "raw_outputs/no_models_or_docking.json": no_run_document(),
        "provenance/environment.json": environment_document(), "provenance/commands.json": commands_document(),
        "verification/independent_verification.json": raw_verification,
        "verification/mutation_results.json": mutations,
    }
    outputs = {name: (json.dumps(value, indent=2, allow_nan=False) + "\n").encode() for name, value in documents.items()}
    outputs["chain_census.csv"] = chain_csv(fresh)
    outputs["residue_census.csv"] = residue_csv(fresh)
    outputs["BACE2_DONOR_CENSUS.md"] = report_text().encode()
    outputs["provenance/scientific-driver-execution.log"] = (json.dumps({"status": STATUS, "new_models": 0, "new_predictions": 0, "coordinate_transfers": 0, "refinements": 0, "eligible_states": 0, "docking_runs": 0, "candidate_promotions": 0, "generation_network_access": False, "models_consumed_total": 10, "models_remaining": 20, "next_modeling_scope": "not_authorized"}, sort_keys=True) + "\n").encode()
    return outputs


GENERATED_FILES = {
    "BACE2_DONOR_CENSUS.md", "blockers.json", "census_summary.json", "chain_census.csv",
    "experimental_entity_census.json", "historical_preservation.json", "model_uncertainty_policy.json",
    "provenance/commands.json", "provenance/environment.json", "provenance/scientific-driver-execution.log",
    "raw_outputs/no_models_or_docking.json", "residue_census.csv", "run_manifest.json",
    "source_provenance.json", "state_context_inventory.json", "verification/independent_verification.json",
    "verification/mutation_results.json",
}
SOURCE_SCRIPTS = {"analysis/run_bace2_donor_census.py", "analysis/verify_bace2_donor_census.py", "analysis/test_bace2_donor_census.py"}


def validate_output_path(out: Path) -> Path:
    out = out.resolve()
    require(out != REPO_ROOT and not REPO_ROOT.is_relative_to(out), "output must not equal or contain the repository")
    protected = [RAW_ROOT, WAVE11, WAVE12, WAVE13, WAVE14, WAVE15, WAVE15_RAW, WAVE16, WAVE16_RAW]
    for root in protected:
        root = root.resolve()
        require(out != root and not out.is_relative_to(root) and not root.is_relative_to(out), f"unsafe overlapping output/input: {root}")
    return out


def validate_existing_output(out: Path) -> None:
    if not out.exists():
        return
    require(out.is_dir(), "existing output is not a directory")
    actual = {path.relative_to(out).as_posix() for path in out.rglob("*") if path.is_file()}
    receipt = out / "receipt.json"
    require(actual == GENERATED_FILES | ({"receipt.json"} if receipt.exists() else set()), "existing Wave17 exact file inventory drift")
    require(load(out / "run_manifest.json") == manifest_document(), "existing Wave17 manifest/source identity drift")
    require(load(out / "source_provenance.json") == source_document(), "existing Wave17 provenance drift")
    if receipt.exists():
        value = load(receipt)
        require(value.get("wave") == 17 and value.get("base_commit") == BASE_COMMIT and value.get("status") == STATUS, "existing receipt identity drift")
        for relative, expected in value["outputs"].items():
            require(expected == meta(out / relative), f"existing receipt-bound output hash drift: {relative}")


def _generate_dossier(out: Path) -> None:
    raw_verification = independent.verify_raw_evidence(RAW_ROOT)
    fresh = independent.fresh_residue_extrema(RAW_ROOT)
    mutations = independent.run_mutation_tests(RAW_ROOT, REPO_ROOT)
    for relative, data in build_documents(raw_verification, mutations, fresh).items():
        write_bytes(out / relative, data)


def scientific_run(out: Path = OUT) -> None:
    out = validate_output_path(out)
    validate_existing_output(out)
    existed = out.exists()
    if existed:
        for name in ["receipt.json", "BACE2_DONOR_CENSUS.md"]:
            path = out / name
            if path.exists():
                path.unlink()
    out.parent.mkdir(parents=True, exist_ok=True)
    stage = Path(tempfile.mkdtemp(prefix=f".{out.name}.stage-", dir=out.parent))
    backup = None
    try:
        _generate_dossier(stage)
        actual = {path.relative_to(stage).as_posix() for path in stage.rglob("*") if path.is_file()}
        require(actual == GENERATED_FILES, "generated stage file inventory drift")
        require(load(stage / "run_manifest.json") == manifest_document(), "generated stage manifest drift")
        if existed:
            backup = Path(tempfile.mkdtemp(prefix=f".{out.name}.backup-", dir=out.parent))
            backup.rmdir()
            os.replace(out, backup)
        try:
            os.replace(stage, out)
        except Exception:
            if backup is not None and backup.exists() and not out.exists():
                os.replace(backup, out)
                backup = None
            raise
        if backup is not None:
            shutil.rmtree(backup)
            backup = None
    finally:
        if stage.exists():
            shutil.rmtree(stage)
        if backup is not None and backup.exists() and not out.exists():
            os.replace(backup, out)


def finalize(out: Path = OUT) -> None:
    out = validate_output_path(out)
    validate_existing_output(out)
    files = sorted(path for path in out.rglob("*") if path.is_file() and path.name != "receipt.json")
    require({path.relative_to(out).as_posix() for path in files} == GENERATED_FILES, "finalization file inventory drift")
    sources = {relative: sha(REPO_ROOT / relative) for relative in sorted(SOURCE_SCRIPTS)}
    receipt = {
        "schema": "reversible-iris-color-change/bace2-donor-census-receipt/1",
        "wave": 17, "date": "2026-12-18", "base_commit": BASE_COMMIT, "branch": BRANCH, "status": STATUS,
        "new_experimental_entry_count": 11, "new_receptor_chain_count": 20,
        "chain_region_record_count": 60, "target_chain_residue_record_count": 440,
        "combined_experimental_Q9Y5Z0_entity_count": 19,
        "previous_A175_A183_files_verified": 60, "two_region_additive_files_verified": 39,
        "original_raw_evidence_files_verified_including_manifests": 101,
        "additive_rereview_correction_files": 4,
        "raw_manifest_count_including_manifests": 105,
        "raw_residue_B_extrema_records_verified": 440,
        "canonical_residue_B_extrema_records_verified": 440,
        "mutation_case_count": 13,
        "generated_model_count": 0, "new_prediction_count": 0, "coordinate_transfer_count": 0, "refinement_count": 0,
        "model_accounting": {"consumed_total": 10, "global_model_cap": 30, "remaining_global_cap": 20, "new_wave17_models": 0},
        "eligible_state_count": 0, "executable_planned_docking_run_count": 0, "actual_docking_run_count": 0,
        "docking_executed": False, "candidate_promotion_count": 0, "candidate_promotion_allowed": False,
        "donor_atoms_copied_to_target_count": 0, "native_contact_recovery_claimed": False,
        "acceptance_passed": False, "redocking_gates": redocking_gates(),
        "wave13_blockers_total": 19, "wave13_blockers_remaining": 19,
        "next_modeling_scope": "not_authorized", "biological_or_docking_advancement_claimed": False,
        "historical_preservation": historical_document(),
        "raw_tree": tree_record(RAW_ROOT), "analysis_sources": sources,
        "unified_wave_accounting": {"additive_wave17_donor_census_receipt": True, "included_in_unified_numerical_wave_count": False, "existing_unified_counts_expected": {"runs": 14, "outputs": 85, "tracked_input_pins": 21}, "unified_wave_receipt_counts_modified": False},
        "expected_file_inventory": [path.relative_to(out).as_posix() for path in files],
        "outputs": {path.relative_to(out).as_posix(): meta(path) for path in files},
    }
    temporary = out / ".receipt.tmp"
    write_json(temporary, receipt)
    os.replace(temporary, out / "receipt.json")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--execute", action="store_true")
    parser.add_argument("--finalize", action="store_true")
    args = parser.parse_args()
    require(args.execute != args.finalize, "choose exactly one of --execute or --finalize")
    if args.execute:
        scientific_run(args.out.resolve())
        print(json.dumps({"status": STATUS, "new_models": 0, "docking_runs": 0}, sort_keys=True))
    else:
        finalize(args.out.resolve())
        print(json.dumps({"status": STATUS, "receipt_sha256": sha(args.out.resolve() / "receipt.json")}, sort_keys=True))


if __name__ == "__main__":
    main()
