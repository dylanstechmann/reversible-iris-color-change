#!/usr/bin/env python3
"""Render compact, machine-derived review tables without changing the scientific ledger."""
from __future__ import annotations

import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
PDBS = ("2EWY", "3ZKG", "3ZKI", "3ZKQ", "3ZKS", "3ZKX", "3ZL7", "3ZLQ", "4BEL", "6UJ0", "6UJ1")
NUMBERS = tuple(range(175, 184))


def load(name: str):
    return json.loads((RESULTS / name).read_text(encoding="utf-8"))


def fmt(value) -> str:
    if value is None or value == [] or value == "":
        return "—"
    return str(value)


def states(row) -> str:
    return "/".join(row) if row else "none"


def flank(row, number: int) -> str:
    key = str(number)
    coverage = row["target_residues"][key]
    complete = states(coverage["complete_positive_occupancy_states"])
    occupancies = sorted({atom["occupancy"] for atom in coverage["atoms"]})
    b_values = [atom["b_factor"] for atom in coverage["atoms"]]
    quality = f"occ={occupancies}; Bmax={max(b_values, default=None)}; atoms>=80={sum(value >= 80 for value in b_values)}"
    measurements = row["flanks"][key]["segment_distances_and_contacts"]["state_pair_measurements"]
    if not measurements:
        return f"complete={complete}; {quality}; distance=NA"
    closest = min(measurements, key=lambda item: item["minimum_distance_angstrom"])
    contacts = closest["contact_counts_by_pairwise_heavy_atom_distance"]["4_5A"]
    return f"complete={complete}; {quality}; min={closest['minimum_distance_angstrom']:.4f}A ({closest['separate_state']}); contacts4.5={contacts}"


def main() -> None:
    provenance = load("source_provenance.json")
    ledger = load("review_ledger.json")
    sources = {row["pdb_id"]: row for row in provenance["sources"]}
    chains = ledger["chain_coverage"]
    with (RESULTS / "entry_provenance.csv").open("w", newline="", encoding="utf-8") as handle:
        fields = ["pdb_id", "url", "retrieved_at_utc", "bytes", "sha256", "title", "method", "resolution_angstrom", "deposition_date", "current_revision", "current_revision_date", "sequence_length", "sequence_sha256"]
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for pdb in PDBS:
            source = sources[pdb]
            writer.writerow({
                "pdb_id": pdb, "url": source["download"]["requested_url"], "retrieved_at_utc": source["download"]["retrieved_at_utc"],
                "bytes": source["download"]["raw_mmcif_bytes"], "sha256": source["download"]["raw_mmcif_sha256"],
                "title": source["title"], "method": source["experimental_method"], "resolution_angstrom": source["resolution_angstrom"],
                "deposition_date": source["deposition_date"], "current_revision": f"{source['current_revision']['major_revision']}.{source['current_revision']['minor_revision']}",
                "current_revision_date": source["current_revision"]["revision_date"], "sequence_length": source["entity_sequence_length"],
                "sequence_sha256": source["entity_sequence_sha256"],
            })
    with (RESULTS / "mapping_summary.csv").open("w", newline="", encoding="utf-8") as handle:
        fields = ["pdb_id", "chain", "mapping_A175_through_A183"]
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in chains:
            values = []
            for number in NUMBERS:
                item = row["target_residue_mapping"][str(number)]
                values.append(f"A{number}/TL{item['target_label_seq']}={item['target_residue_identity']}>DL{item['donor_label_seq']}/DA{item['donor_auth_seq']}/{item['donor_residue_identity_from_entity_and_scheme']}")
            writer.writerow({"pdb_id": row["pdb_id"], "chain": row["chain"], "mapping_A175_through_A183": "; ".join(values)})
    lines = [
        "# Compact BACE2 new-donor raw-mmCIF review",
        "",
        "Scope: exactly 11 entries and 20 receptor chains; model 1; standard amino-acid heavy atoms; zero occupancy unobserved; altlocs separate. Full per-atom occupancies, B factors, mappings, inventories, contacts, source text and sequences are in review_ledger.json/source_provenance.json/full_construct_mappings.json.",
        "",
        "## Source/provenance",
        "",
        "All methods are X-RAY DIFFRACTION. URLs are exactly https://files.rcsb.org/download/PDB.cif; all returned HTTP 200 with zero redirects and no source/revision substitution.",
        "",
        "|PDB|Title|Resolution A|Deposited|Current revision|Retrieved UTC|Bytes|SHA-256|Entity sequence aa / SHA-256|",
        "|---|---|---:|---|---|---|---:|---|---|",
    ]
    for pdb in PDBS:
        source = sources[pdb]
        revision = source["current_revision"]
        lines.append(f"|{pdb}|{source['title']}|{source['resolution_angstrom']}|{source['deposition_date']}|{revision['major_revision']}.{revision['minor_revision']} @ {revision['revision_date']}|{source['download']['retrieved_at_utc']}|{source['download']['raw_mmcif_bytes']}|`{source['download']['raw_mmcif_sha256']}`|{source['entity_sequence_length']} / `{source['entity_sequence_sha256']}`|")
    lines += [
        "",
        "Full entity sequences (one-letter and three-letter), full revision histories, response headers and raw bytes are retained. Retrieval failures: none. Scientific mapping/provenance failures: none.",
        "",
        "## Twenty-chain coverage",
        "",
        "Complete-residue lists use 7D5B author numbering. Distances are positive-occupancy, same-chain, same-separate-state heavy-atom minima; contacts4.5 is the pairwise count for the listed closest state. Bmax/atoms>=80 is context, not a cutoff.",
        "",
        "|PDB chain|Classification|P176-T182 complete|G179-T182 complete|Positive segment residues|A175 flank|A183 flank|Segment Bmax / atoms>=80|",
        "|---|---|---|---|---|---|---|---:|",
    ]
    nonblank_altloc_residues = 0
    zero_occupancy_records = 0
    for row in chains:
        segment = [row["target_residues"][str(number)] for number in range(176, 183)]
        b_values = [atom["b_factor"] for residue in segment for atom in residue["atoms"]]
        b80 = sum(value >= 80 for value in b_values)
        bmax = max(b_values, default=None)
        for number in NUMBERS:
            residue = row["target_residues"][str(number)]
            zero_occupancy_records += residue["zero_occupancy_standard_heavy_record_count"]
            if any(state != "blank" for state in residue["altlocs_present"]):
                nonblank_altloc_residues += 1
        lines.append(f"|{row['pdb_id']} {row['chain']}|{row['classification']}|{fmt(row['atom_complete_segment_residues'])}|{fmt(row['atom_complete_primary_G179_T182_residues'])}|{fmt(row['positive_occupancy_segment_residues'])}|{flank(row,175)}|{flank(row,183)}|{fmt(bmax)} / {b80}|")
    lines += [
        "",
        f"Across all 180 target chain-residues: nonblank-altloc residue records = {nonblank_altloc_residues}; zero-occupancy standard-heavy records = {zero_occupancy_records}. No A+B or cross-altloc union was used. All observed P176-T182 segment atoms have occupancy 1.0; A183 is complete but at occupancy 0.5 in 3ZKG A/B and 3ZKI A/B, without occupancy promotion.",
        "",
        "Atom-complete P176-T182 candidates: none. G179-T182 complete chains: none.",
        "",
        "## Explicit mapping for every hit",
        "",
        "Notation A<target author>/TL<target label>=target identity>DL<donor label>/DA<donor author>/donor identity. Every entry below covers A175,A176,A177,A178,A179,A180,A181,A182,A183 in order.",
        "",
        "|PDB chain|A175-A183 mapping|",
        "|---|---|",
    ]
    for row in chains:
        values = []
        for number in NUMBERS:
            item = row["target_residue_mapping"][str(number)]
            values.append(f"A{number}/TL{item['target_label_seq']}={item['target_residue_identity']}>DL{item['donor_label_seq']}/DA{item['donor_auth_seq']}/{item['donor_residue_identity_from_entity_and_scheme']}")
        lines.append(f"|{row['pdb_id']} {row['chain']}|{' ; '.join(values)}|")
    lines += ["", "## Entry inventory and chain asymmetry", "", "|PDB|Construct/mutation|Helper polymer chains|Nonwater hetero by author chain|Water residues by receptor chain|Asymmetry summary|", "|---|---|---|---|---|---|"]
    inventory = {row["pdb_id"]: row for row in ledger["entry_inventory_and_asymmetry"]}
    for pdb in PDBS:
        source = sources[pdb]
        inv = inventory[pdb]
        differences = inv["construct_differences_from_full_alignment"]
        substitutions = [row for row in differences if row["relation"] == "substitution"]
        gaps = [row for row in differences if row["relation"] != "substitution"]
        construct = f"length={source['entity_sequence_length']}; substitution(s)={len(substitutions)}; gap(s)={len(gaps)}; entity mutation={source['entity_pdbx_mutation'] or 'none recorded'}"
        helpers = "; ".join(f"{row['role']} entity {row['entity_id']} chains {','.join(row['auth_chains'])} ({row['sequence_length']} aa)" for row in inv["polymer_inventory_helpers"] if row["entity_id"] != "1") or "none"
        hetero = "; ".join(f"{row['auth_chain']}:{row['ccd_id']}({row['heavy_atom_record_count']} heavy, occ={row['occupancies_exact']})" for row in inv["nonwater_hetero_inventory"]) or "none"
        water = "; ".join(f"{row['chain']}:{row['chain_water_residue_count']}" for row in chains if row["pdb_id"] == pdb)
        asymmetry = inv["chain_asymmetry"]
        asymmetry_text = "single chain" if not asymmetry["applicable"] else f"any_asymmetry={asymmetry['any_asymmetry']}; pairwise details in ledger"
        lines.append(f"|{pdb}|{construct}|{helpers}|{hetero}|{water}|{asymmetry_text}|")
    lines += [
        "",
        "## Boundaries and next step",
        "",
        "No 66F and no Fab was found in these 11 entries. Exact chemical names, hetero atom counts, water residue IDs, title-vs-deposited ligand state, and pairwise asymmetry are in review_ledger.json.",
        "",
        "No generated models, predictions, refinement, coordinate transfer, docking, eligible states, biological advancement, blocker clearance, or redocking-gate change. Wave13 remains 19/19 blockers; model accounting remains 10/30 consumed and 20 remaining.",
        "",
        "Recommended next safe step: retain this read-only evidence. Seek separate authorization before any modeling/coordinate transfer, with independent geometry/native-like validation; no donor is promoted to docking eligibility.",
    ]
    (RESULTS / "compact_review.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(json.dumps({"entry_provenance_rows": 11, "mapping_rows": 20, "chain_rows": 20, "nonblank_altloc_residues": nonblank_altloc_residues, "zero_occupancy_records": zero_occupancy_records}, indent=2))


if __name__ == "__main__":
    main()
