#!/usr/bin/env python3
"""Independent standard-library verification for the two additive BACE2 gap ledgers."""
from __future__ import annotations

import csv
import importlib.util
import json
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "other_bace2_gaps"
BASE_VERIFIER_PATH = ROOT / "scripts" / "verify_bace2_donor_survey.py"
SPEC = importlib.util.spec_from_file_location("bace2_stdlib_verifier", BASE_VERIFIER_PATH)
bv = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(bv)

PDBS = bv.PDBS
CHAINS = bv.CHAINS
REGIONS = {
    "A285_A288_NSET": {
        "full_auth": (285, 286, 287, 288), "core_auth": (286, 287), "flanks": (285, 288),
        "start_label": 273, "core_required": 15, "full_required": 30, "residue_rows": 80,
        "expected_donor_labels": {"short383": (270, 271, 272, 273), "construct386": (273, 274, 275, 276), "long460": (347, 348, 349, 350)},
    },
    "A322_A330_MMGAGLNYE": {
        "full_auth": (322, 323, 324, 325, 326, 327, 328, 329, 330), "core_auth": (323, 324, 325, 326, 327, 328, 329),
        "flanks": (322, 330), "start_label": 310, "core_required": 49, "full_required": 66, "residue_rows": 180,
        "expected_donor_labels": {"short383": (307, 308, 309, 310, 311, 312, 313, 314, 315), "construct386": (310, 311, 312, 313, 314, 315, 316, 317, 318), "long460": (384, 385, 386, 387, 388, 389, 390, 391, 392)},
    },
}


def load(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def construct_class(pdb: str) -> str:
    if pdb == "2EWY":
        return "short383"
    if pdb in ("6UJ0", "6UJ1"):
        return "long460"
    return "construct386"


def selected(atoms: list[dict[str, Any]], auth: str, ins: str) -> list[dict[str, Any]]:
    return [a for a in atoms if a["auth"] == auth and a["ins"] == ins and a["resname"] in bv.HEAVY and a["atom"] in bv.HEAVY[a["resname"]] and a["element"] not in ("H", "D")]


def check_previous_integrity(integrity: dict[str, Any]) -> None:
    previous_manifest = ROOT / "results" / "evidence_manifest.json"
    bv.require(bv.sha(previous_manifest) == integrity["previous_manifest_sha256"], "previous manifest hash")
    correction = load(ROOT / "corrections" / "b-extrema-rereview-2026-12-18.json")
    superseded = correction["superseded_verifiers"]
    for relative, expected in integrity["previous_file_hashes"].items():
        path = ROOT / relative
        if relative in superseded:
            record = superseded[relative]
            preserved = ROOT / record["superseded_path"]
            bv.require(expected["sha256"] == record["original_sha256"] and expected["bytes"] == record["original_bytes"], f"superseded verifier original pin: {relative}")
            bv.require(preserved.is_file() and preserved.stat().st_size == record["original_bytes"] and bv.sha(preserved) == record["original_sha256"], f"superseded verifier bytes: {relative}")
            bv.require(path.is_file() and path.stat().st_size == record["current_bytes"] and bv.sha(path) == record["current_sha256"], f"corrected verifier bytes: {relative}")
        else:
            bv.require(path.is_file() and path.stat().st_size == expected["bytes"] and bv.sha(path) == expected["sha256"], f"previous artifact changed: {relative}")


def verify(out: Path = OUT, write_receipt: bool = True) -> dict[str, Any]:
    integrity = load(out / "source_integrity.json")
    check_previous_integrity(integrity)
    summary = load(out / "summary.json")
    combined = load(out / "other_bace2_gaps_ledger.json")
    previous_mappings = load(ROOT / "results" / "full_construct_mappings.json")
    previous_by_pdb = {row["pdb_id"]: row for row in previous_mappings["mappings"]}
    all_results = {}
    total_residues = 0
    for region_id, region in REGIONS.items():
        doc = load(out / f"coverage_{region_id}.json")
        mapping_doc = load(out / "mappings" / f"{region_id}.json")
        bv.require(mapping_doc["previous_verified_mapping_sha256"] == bv.sha(ROOT / "results" / "full_construct_mappings.json"), f"{region_id}: previous mapping artifact hash")
        chains = {(row["pdb_id"], row["chain"]): row for row in doc["chains"]}
        expected_keys = {(pdb, chain) for pdb in PDBS for chain in CHAINS[pdb]}
        bv.require(len(doc["chains"]) == 20 and set(chains) == expected_keys, f"{region_id}: omitted or additional chains")
        computed_candidates = []
        computed_counts = Counter()
        for pdb in PDBS:
            path = ROOT / "sources" / f"{pdb}.cif"
            raw_expected = integrity["raw_sources"][pdb]
            bv.require(path.stat().st_size == raw_expected["bytes"] and bv.sha(path) == raw_expected["sha256"], f"{pdb}: source hash/bytes")
            text = path.read_text(encoding="utf-8")
            seq_rows = [row for row in bv.cif_rows(text, "entity_poly_seq") if bv.blank(row.get("entity_id")) == "1"]
            seq_rows.sort(key=lambda row: int(row["num"]))
            sequence = [bv.blank(row["mon_id"]) for row in seq_rows]
            expected_map = bv.nw(bv.TARGET_SEQ3, sequence)
            documented_previous_map = {int(key): value for key, value in previous_by_pdb[pdb]["full_construct_alignment"]["full_label_map"].items()}
            bv.require(documented_previous_map == expected_map, f"{pdb}: previous full NW map mismatch")
            scheme_rows = [row for row in bv.cif_rows(text, "pdbx_poly_seq_scheme") if bv.blank(row.get("entity_id")) == "1"]
            atoms = [bv.atom(row) for row in bv.cif_rows(text, "atom_site") if (bv.blank(row.get("pdbx_PDB_model_num")) or "1") == "1"]
            expected_labels = region["expected_donor_labels"][construct_class(pdb)]
            expected_label_by_auth = dict(zip(region["full_auth"], expected_labels))
            for chain in CHAINS[pdb]:
                actual = chains[(pdb, chain)]
                bv.require(actual["raw_mmcif_sha256"] == raw_expected["sha256"], f"{pdb} {chain}: row raw hash")
                bv.require(set(actual["target_residue_mapping"]) == {str(auth) for auth in region["full_auth"]}, f"{pdb} {chain}: mapping residue scope")
                bv.require(set(actual["target_residues"]) == {str(auth) for auth in region["full_auth"]}, f"{pdb} {chain}: residue scope")
                scheme = {int(row["seq_id"]): row for row in scheme_rows if bv.blank(row.get("pdb_strand_id")) == chain}
                bv.require(len(scheme) == len(sequence), f"{pdb} {chain}: scheme length")
                receptor = [a for a in atoms if a["group"] == "ATOM" and a["chain"] == chain and a["entity"] == "1"]
                core_atoms = []
                core_complete, full_complete, core_positive = [], [], []
                core_state_positive = {}
                for index, auth in enumerate(region["full_auth"]):
                    target_label = region["start_label"] + index
                    donor_label = expected_map[target_label]
                    bv.require(donor_label == expected_label_by_auth[auth], f"{pdb} {chain} A{auth}: donor-label sanity")
                    scheme_row = scheme[donor_label]
                    donor_auth = bv.blank(scheme_row.get("auth_seq_num")) or bv.blank(scheme_row.get("pdb_seq_num"))
                    ins = bv.blank(scheme_row.get("pdb_ins_code"))
                    resname = sequence[donor_label - 1]
                    target_resname = bv.TARGET_SEQ3[target_label - 1]
                    bv.require(resname == target_resname and bv.blank(scheme_row.get("mon_id")) == target_resname, f"{pdb} {chain} A{auth}: identity")
                    mapping = actual["target_residue_mapping"][str(auth)]
                    bv.require(mapping["target_label_seq"] == target_label and mapping["donor_label_seq"] == donor_label and mapping["donor_auth_seq"] == donor_auth, f"{pdb} {chain} A{auth}: explicit map")
                    bv.require(mapping["target_residue_identity"] == target_resname and mapping["donor_residue_identity_from_entity_and_scheme"] == resname, f"{pdb} {chain} A{auth}: mapped identities")
                    bv.require(mapping_doc["explicit_chain_residue_mappings"][pdb][chain][str(auth)] == mapping, f"{pdb} {chain} A{auth}: mapping document/ledger mismatch")
                    group = selected(receptor, donor_auth, ins)
                    bv.require(all(a["resname"] == resname for a in group), f"{pdb} {chain} A{auth}: coordinate identity")
                    documented = actual["target_residues"][str(auth)]
                    context = f"{pdb} {chain} {auth}"
                    bv.require(documented["required_standard_heavy_atom_count"] == len(bv.HEAVY[resname]), context + " required count")
                    bv.require(documented["deposited_standard_heavy_record_count"] == len(group), context + " deposited count")
                    bv.require(documented["positive_occupancy_standard_heavy_record_count"] == sum(a["occ"] > 0 for a in group), context + " positive count")
                    bv.require(documented["zero_occupancy_standard_heavy_record_count"] == sum(a["occ"] <= 0 for a in group), context + " zero count")
                    raw_actual = [(a["atom_site_id"], a["atom"], a["altloc"], a["occupancy"], a["b_factor"]) for a in documented["atoms"]]
                    raw_expected_atoms = [(a["id"], a["atom"], a["alt"], a["occ"], a["b"]) for a in group]
                    bv.require(raw_actual == raw_expected_atoms, context + " raw atoms")
                    labels = sorted({a["alt"] for a in group})
                    bv.require(set(documented["per_altloc_exact_records_and_completeness"]) == {state or "blank" for state in labels}, context + " strict states")
                    bv.require(set(documented["per_separate_state_completeness"]) == {state or "blank" for state in labels}, context + " separate states")
                    complete_states, strict_complete = [], []
                    for state in labels:
                        expected = bv.expected_state(group, resname, state, True)
                        bv.compare_state(documented["per_separate_state_completeness"][state or "blank"], expected, context + f" {state or 'blank'}")
                        strict = bv.expected_state(group, resname, state, False)
                        bv.compare_state(documented["per_altloc_exact_records_and_completeness"][state or "blank"], strict, context + f" strict {state or 'blank'}")
                        if expected["complete"]:
                            complete_states.append(state or "blank")
                        if strict["complete"]:
                            strict_complete.append(state or "blank")
                    bv.require(documented["complete_positive_occupancy_states"] == complete_states, context + " complete states")
                    bv.require(documented["complete_strict_altloc_states"] == strict_complete, context + " strict complete")
                    residue_b = [a["b"] for a in group]
                    bv.require(documented["B_factor_min_all_records"] == min(residue_b, default=None), context + " B_factor_min_all_records recomputed from raw atoms")
                    bv.require(documented["B_factor_max_all_records"] == max(residue_b, default=None), context + " B_factor_max_all_records recomputed from raw atoms")
                    bv.require(documented["atoms_B_ge_80_all_records"] == sum(a["b"] >= 80 for a in group), context + " B80")
                    if complete_states:
                        full_complete.append(auth)
                        if auth in region["core_auth"]:
                            core_complete.append(auth)
                    if auth in region["core_auth"]:
                        core_atoms.extend(group)
                        if any(a["occ"] > 0 for a in group):
                            core_positive.append(auth)
                        for state, stats in documented["per_separate_state_completeness"].items():
                            core_state_positive[state] = core_state_positive.get(state, 0) + stats["positive_occupancy_standard_heavy_record_count"]
                bv.require(actual["core_complete_residues"] == core_complete, f"{pdb} {chain}: core complete partition")
                bv.require(actual["full_complete_residues"] == full_complete, f"{pdb} {chain}: full complete partition")
                bv.require(actual["core_positive_occupancy_residues"] == core_positive, f"{pdb} {chain}: core positive partition")
                bv.require(actual["core_positive_standard_heavy_record_count_by_separate_state"] == core_state_positive, f"{pdb} {chain}: core state counts")
                core_complete_flag = len(core_complete) == len(region["core_auth"])
                full_complete_flag = len(full_complete) == len(region["full_auth"])
                bv.require(actual["core_complete"] == core_complete_flag and actual["full_including_flanks_complete"] == full_complete_flag, f"{pdb} {chain}: completeness flags")
                expected_class = "atom_complete_local_candidate_requires_modeling_and_independent_validation" if core_complete_flag else ("fragment_only" if core_positive else "no_mapped_coverage")
                bv.require(actual["classification"] == expected_class, f"{pdb} {chain}: classification")
                core_required = sum(len(bv.HEAVY[bv.TARGET_SEQ3[region["start_label"] + region["full_auth"].index(auth) - 1]]) for auth in region["core_auth"])
                full_required = sum(len(bv.HEAVY[bv.TARGET_SEQ3[region["start_label"] + index - 1]]) for index in range(len(region["full_auth"])))
                bv.require(core_required == region["core_required"] == actual["core_required_standard_heavy_total"], f"{pdb} {chain}: core heavy checksum")
                bv.require(full_required == region["full_required"] == actual["full_required_standard_heavy_total"], f"{pdb} {chain}: full heavy checksum")
                expected_positive = sum(a["occ"] > 0 for a in core_atoms)
                expected_zero = sum(a["occ"] <= 0 for a in core_atoms)
                bv.require(actual["core_positive_standard_heavy_record_count_all_altlocs"] == expected_positive, f"{pdb} {chain}: core positive total")
                bv.require(actual["core_zero_occupancy_standard_heavy_record_count"] == expected_zero, f"{pdb} {chain}: core zero total")
                core_b = [a["b"] for a in core_atoms]
                bv.require(actual["core_B_factor_max"] == max(core_b, default=None) and actual["core_atoms_B_ge_80"] == sum(value >= 80 for value in core_b), f"{pdb} {chain}: core B context")
                for flank_auth in region["flanks"]:
                    flank_map = actual["target_residue_mapping"][str(flank_auth)]
                    flank = selected(receptor, flank_map["donor_auth_seq"], flank_map["donor_auth_ins_code"])
                    bv.check_distances(actual["flanks"][str(flank_auth)]["segment_distances_and_contacts"], bv.expected_distances(core_atoms, flank), f"{pdb} {chain} flank {flank_auth}")
                computed_counts[expected_class] += 1
                if core_complete_flag:
                    computed_candidates.append({"pdb_id": pdb, "chain": chain, "full_including_flanks_complete": full_complete_flag})
        bv.require(combined["regions"][region_id] == doc, f"{region_id}: combined/regional ledger mismatch")
        bv.require(doc["classification_counts"] == dict(computed_counts), f"{region_id}: classification counts")
        bv.require(doc["atom_complete_local_candidates"] == computed_candidates, f"{region_id}: candidate list")
        with (out / f"coverage_{region_id}.csv").open(newline="", encoding="utf-8") as handle:
            csv_rows = list(csv.DictReader(handle))
        bv.require(len(csv_rows) == 20 and {(row["pdb_id"], row["chain"]) for row in csv_rows} == expected_keys, f"{region_id}: coverage CSV chains")
        for csv_row in csv_rows:
            actual = chains[(csv_row["pdb_id"], csv_row["chain"])]
            bv.require(csv_row["classification"] == actual["classification"], f"{region_id}: CSV classification")
            bv.require(csv_row["core_complete"] == str(actual["core_complete"]) and csv_row["full_including_flanks_complete"] == str(actual["full_including_flanks_complete"]), f"{region_id}: CSV completeness")
        with (out / f"target_residues_{region_id}.csv").open(newline="", encoding="utf-8") as handle:
            residue_rows = list(csv.DictReader(handle))
        bv.require(len(residue_rows) == region["residue_rows"], f"{region_id}: residue CSV count")
        bv.require({(row["pdb_id"], row["chain"], row["target_auth_seq"]) for row in residue_rows} == {(pdb, chain, str(auth)) for pdb in PDBS for chain in CHAINS[pdb] for auth in region["full_auth"]}, f"{region_id}: residue CSV scope")
        bv.require(summary["regions"][region_id]["classification_counts"] == doc["classification_counts"] and summary["regions"][region_id]["atom_complete_local_candidates"] == doc["atom_complete_local_candidates"], f"{region_id}: summary")
        all_results[region_id] = {"classification_counts": doc["classification_counts"], "atom_complete_local_candidates": doc["atom_complete_local_candidates"], "chains_verified": 20, "residues_verified": region["residue_rows"]}
        total_residues += region["residue_rows"]
    bv.require(summary["chain_count_per_region"] == 20 and summary["new_structures_fetched"] == 0, "summary scope")
    bv.require(summary["target_chain_residue_counts"] == {"A285_A288_NSET": 80, "A322_A330_MMGAGLNYE": 180}, "summary residue counts")
    bv.require(summary["wave13_blockers_total"] == summary["wave13_blockers_remaining"] == 19, "Wave13 blockers")
    bv.require(summary["eligible_states"] == summary["docking_runs"] == summary["predictions_modeling_refinement_docking_coordinate_transfer"] == 0, "no-run accounting")
    bv.require(summary["models_consumed"] == 10 and summary["models_remaining"] == 20 and summary["model_cap"] == 30, "model cap")
    bv.require(summary["redocking_gates_unchanged"] and not summary["previous_A175_A183_results_modified"] and not summary["biological_or_docking_advancement_claimed"], "claim boundaries")
    receipt = {
        "schema": "bace2-new-donor-survey/other-gaps-independent-verification/1",
        "verified_at_utc": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
        "ok": True, "parser": "independent Python standard-library mmCIF parser; no import of the additive survey driver",
        "raw_sources_reparsed": 11, "chain_region_rows_verified": 40, "chain_residues_verified": total_residues,
        "regions": all_results, "previous_A175_A183_files_reverified": len(integrity["previous_file_hashes"]),
        "new_structures_fetched": 0, "source_hash_changes": 0, "omitted_chains": 0, "failures": [],
        "claim_boundaries_verified": True,
    }
    if write_receipt:
        (out / "verification.json").write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return receipt


def main() -> None:
    result = verify()
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
