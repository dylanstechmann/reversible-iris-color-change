#!/usr/bin/env python3
"""Render additive compact two-region tables from the verified coordinate ledgers."""
from __future__ import annotations

import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "other_bace2_gaps"
REGIONS = ("A285_A288_NSET", "A322_A330_MMGAGLNYE")


def load(name: str):
    return json.loads((OUT / name).read_text(encoding="utf-8"))


def closest(flank: dict) -> tuple[float | None, int | None]:
    rows = flank["segment_distances_and_contacts"]["state_pair_measurements"]
    if not rows:
        return None, None
    row = min(rows, key=lambda item: item["minimum_distance_angstrom"])
    return row["minimum_distance_angstrom"], row["contact_counts_by_pairwise_heavy_atom_distance"]["4_5A"]


def flank_text(row: dict) -> str:
    values = []
    for auth, flank in row["flanks"].items():
        minimum, contacts = closest(flank)
        complete = "/".join(flank["coverage"]["complete_positive_occupancy_states"]) or "none"
        if minimum is None:
            values.append(f"A{auth}:complete={complete};distance=NA")
        else:
            values.append(f"A{auth}:complete={complete};min={minimum:.4f}A;contacts4.5={contacts}")
    return "; ".join(values)


def core_occupancies(row: dict, region_doc: dict) -> list[float]:
    return sorted({atom["occupancy"] for auth in region_doc["core_auth"] for atom in row["target_residues"][str(auth)]["atoms"]})


def main() -> None:
    docs = {region: load(f"coverage_{region}.json") for region in REGIONS}
    verification = load("verification.json")
    mutations = load("mutation_test_results.json")
    by_region_chain = {
        region: {(row["pdb_id"], row["chain"]): row for row in docs[region]["chains"]}
        for region in REGIONS
    }
    keys = list(by_region_chain[REGIONS[0]])
    nonblank_altloc_residues = 0
    zero_occupancy_records = 0
    nonblank_altloc_core_residues = 0
    nonunit_occupancy_residues = []
    all_occupancies = set()
    core_occupancy_values = set()
    for region in REGIONS:
        for row in docs[region]["chains"]:
            core_occupancy_values.update(core_occupancies(row, docs[region]))
            for auth, residue in row["target_residues"].items():
                occupancies = sorted({atom["occupancy"] for atom in residue["atoms"]})
                all_occupancies.update(occupancies)
                if any(value != 1.0 for value in occupancies):
                    nonunit_occupancy_residues.append({
                        "region_id": region, "pdb_id": row["pdb_id"], "chain": row["chain"],
                        "target_auth_seq": int(auth), "role": residue["role"], "occupancies": occupancies,
                        "B_factor_min": residue["B_factor_min_all_records"], "B_factor_max": residue["B_factor_max_all_records"],
                    })
                if any(state != "blank" for state in residue["altlocs_present"]):
                    nonblank_altloc_residues += 1
                    if int(auth) in docs[region]["core_auth"]:
                        nonblank_altloc_core_residues += 1
                zero_occupancy_records += residue["zero_occupancy_standard_heavy_record_count"]
    with (OUT / "compact_20_chain_two_region.csv").open("w", newline="", encoding="utf-8") as handle:
        fields = ["pdb_id", "chain"]
        for region in REGIONS:
            fields += [f"{region}_classification", f"{region}_core_complete", f"{region}_full_complete", f"{region}_core_complete_residues", f"{region}_core_positive_by_state", f"{region}_core_occupancies", f"{region}_core_Bmax", f"{region}_core_B80", f"{region}_flanks"]
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for pdb, chain in keys:
            output = {"pdb_id": pdb, "chain": chain}
            for region in REGIONS:
                row = by_region_chain[region][(pdb, chain)]
                output[f"{region}_classification"] = row["classification"]
                output[f"{region}_core_complete"] = row["core_complete"]
                output[f"{region}_full_complete"] = row["full_including_flanks_complete"]
                output[f"{region}_core_complete_residues"] = json.dumps(row["core_complete_residues"])
                output[f"{region}_core_positive_by_state"] = json.dumps(row["core_positive_standard_heavy_record_count_by_separate_state"])
                output[f"{region}_core_occupancies"] = json.dumps(core_occupancies(row, docs[region]))
                output[f"{region}_core_Bmax"] = row["core_B_factor_max"]
                output[f"{region}_core_B80"] = row["core_atoms_B_ge_80"]
                output[f"{region}_flanks"] = flank_text(row)
            writer.writerow(output)
    lines = [
        "# Additive BACE2 other-gap raw-mmCIF review",
        "",
        "Exactly the same 11 current raw mmCIFs and 20 receptor chains; no new structures. Regions are separate. Core classification uses S286-E287 (SE) and M323-Y329 (MGAGLNY); immediate flanks and full-span completeness are separately reported.",
        "",
        "Core/full required heavy checksums: SE=15, NSET=30, MGAGLNY=49, MMGAGLNYE=66. Distances are same-chain, same-separate-state positive-heavy minima; contacts4.5 is for the closest state. B>=80 is context, not a cutoff.",
        "",
        "|PDB chain|A285-A288 NSET: classification; core; full; Bmax/B80; flanks|A322-A330 MMGAGLNYE: classification; core; full; Bmax/B80; flanks|",
        "|---|---|---|",
    ]
    for pdb, chain in keys:
        cells = []
        for region in REGIONS:
            row = by_region_chain[region][(pdb, chain)]
            positive = row["core_positive_standard_heavy_record_count_by_separate_state"]
            cells.append(f"{row['classification']}; core={json.dumps(positive)}/{row['core_required_standard_heavy_total']}; complete_core={row['core_complete_residues']}; full_complete={row['full_including_flanks_complete']}; core_occ={core_occupancies(by_region_chain[region][(row['pdb_id'], row['chain'])], docs[region])}; B={row['core_B_factor_max']}/{row['core_atoms_B_ge_80']}; {flank_text(row)}")
        lines.append(f"|{pdb} {chain}|{cells[0]}|{cells[1]}|")
    lines += ["", "## Atom-complete local candidates", ""]
    for region in REGIONS:
        candidates = docs[region]["atom_complete_local_candidates"]
        lines.append(f"- **{region} ({len(candidates)}):** " + (", ".join(f"{row['pdb_id']} {row['chain']} (full_span_complete={row['full_including_flanks_complete']}; core_occ={core_occupancies(by_region_chain[region][(row['pdb_id'], row['chain'])], docs[region])})" for row in candidates) if candidates else "none"))
    lines += [
        "",
        f"Across all 260 target chain-residues: nonblank-altloc residue records={nonblank_altloc_residues}; nonblank-altloc core residue records={nonblank_altloc_core_residues}; zero-occupancy standard-heavy records={zero_occupancy_records}. Core occupancies={sorted(core_occupancy_values)}; all-span occupancies={sorted(all_occupancies)}. Non-unit occupancy residue records={len(nonunit_occupancy_residues)}; exact per-residue values are in nonunit_occupancy_residues.json and the regional ledgers. No occupancy was promoted.",
        "",
        "## Verification and limitations",
        "",
        f"Independent standard-library verification: ok={verification['ok']}; raw sources={verification['raw_sources_reparsed']}; chain-region rows={verification['chain_region_rows_verified']}; chain-residues={verification['chain_residues_verified']}; prior A175-A183 files reverified={verification['previous_A175_A183_files_reverified']}. Mutation checks: {mutations['passed_count']}/{mutations['case_count']} passed (swapped residues, missing atoms, zero occupancy, altloc union, wrong mapping, source hash change, omitted chain).",
        "",
        "These are deposited donor-coordinate coverage findings only. They are not observed 7D5B coordinates, native-like target geometry, coordinate transfer, model validation, INTERNAL_CHAIN_GAP_NO_CONSERVATIVE_ENVELOPE clearance, or docking eligibility. All 19 Wave13 blockers, zero eligible states, zero docking runs, unchanged redocking gates, and 10/30 consumed/20 remaining model accounting remain in force.",
    ]
    (OUT / "compact_other_bace2_gaps.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (OUT / "nonunit_occupancy_residues.json").write_text(json.dumps({
        "schema": "bace2-new-donor-survey/other-gaps-nonunit-occupancies/1",
        "record_count": len(nonunit_occupancy_residues), "records": nonunit_occupancy_residues,
        "occupancies_promoted": False,
    }, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    (OUT / "quality_totals.json").write_text(json.dumps({
        "schema": "bace2-new-donor-survey/other-gaps-quality-totals/1",
        "chain_residues": 260, "nonblank_altloc_residues": nonblank_altloc_residues,
        "nonblank_altloc_core_residues": nonblank_altloc_core_residues,
        "zero_occupancy_standard_heavy_records": zero_occupancy_records,
        "core_occupancies": sorted(core_occupancy_values), "all_span_occupancies": sorted(all_occupancies),
        "nonunit_occupancy_residue_count": len(nonunit_occupancy_residues),
        "nonunit_occupancy_details": "nonunit_occupancy_residues.json",
        "altloc_union_averaging_or_occupancy_promotion": False,
    }, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({"compact_rows": len(keys), "nonblank_altloc_residues": nonblank_altloc_residues, "nonblank_altloc_core_residues": nonblank_altloc_core_residues, "zero_occupancy_records": zero_occupancy_records, "core_occupancies": sorted(core_occupancy_values), "all_occupancies": sorted(all_occupancies), "nonunit_occupancy_residues": len(nonunit_occupancy_residues)}, indent=2))


if __name__ == "__main__":
    main()
