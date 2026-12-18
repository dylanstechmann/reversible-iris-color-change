#!/usr/bin/env python3
"""Independent standard-library reparse/verification of the BACE2 donor ledger."""
from __future__ import annotations

import csv
import hashlib
import itertools
import json
import math
import shlex
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
SOURCES = ROOT / "sources"
RESULTS = ROOT / "results"
PDBS = ("2EWY", "3ZKG", "3ZKI", "3ZKQ", "3ZKS", "3ZKX", "3ZL7", "3ZLQ", "4BEL", "6UJ0", "6UJ1")
CHAINS = {
    "2EWY": ("A", "B", "C", "D"), "3ZKG": ("A", "B"), "3ZKI": ("A", "B"),
    "3ZKQ": ("A",), "3ZKS": ("A",), "3ZKX": ("A",), "3ZL7": ("A",),
    "3ZLQ": ("A", "B"), "4BEL": ("A", "B"), "6UJ0": ("A", "B"), "6UJ1": ("A", "B"),
}
TARGET_NUMBERS = tuple(range(175, 184))
SEGMENT_NUMBERS = tuple(range(176, 183))
PRIMARY_NUMBERS = tuple(range(179, 183))
TARGET_ONE_LETTER = "ANFLAMVDNLQGDSGRGYYLEMLIGTPPQKLQILVDTGSSNFAVAGTPHSYIDTYFDTERSSTYRSKGFDVTVKYTQGSWTGFVGEDLVTIPKGFNTSFLVNIATIFESENFFLPGIKWNGILGLAYATLAKPSSSLETFFDSLVTQANIPNVFSMQMCGAGLPVAGSGTNGGSLVLGGIEPSLYKGDIWYTPIKEEWYYQIEILKLEIGGQSLNLDCREYNADKAIVDSGTTLLRLPQKVFDAVVEAVARASLIPEFSDGFWTGSQLACWTNSETPWSYFPKISIYLRDENSSRSFRITILPQLYIQPMMGAGLNYECYRFGISPSTNALVIGATVMEGFYVIFDRAQKRVGFAASPCAEIAGAAVSEISGPFSTEDVASNCVPA"
HEAVY = {
    "ALA": {"N", "CA", "C", "O", "CB"}, "ARG": {"N", "CA", "C", "O", "CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"},
    "ASN": {"N", "CA", "C", "O", "CB", "CG", "OD1", "ND2"}, "ASP": {"N", "CA", "C", "O", "CB", "CG", "OD1", "OD2"},
    "CYS": {"N", "CA", "C", "O", "CB", "SG"}, "GLN": {"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "NE2"},
    "GLU": {"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "OE2"}, "GLY": {"N", "CA", "C", "O"},
    "HIS": {"N", "CA", "C", "O", "CB", "CG", "ND1", "CD2", "CE1", "NE2"}, "ILE": {"N", "CA", "C", "O", "CB", "CG1", "CG2", "CD1"},
    "LEU": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2"}, "LYS": {"N", "CA", "C", "O", "CB", "CG", "CD", "CE", "NZ"},
    "MET": {"N", "CA", "C", "O", "CB", "CG", "SD", "CE"}, "PHE": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"},
    "PRO": {"N", "CA", "C", "O", "CB", "CG", "CD"}, "SER": {"N", "CA", "C", "O", "CB", "OG"},
    "THR": {"N", "CA", "C", "O", "CB", "OG1", "CG2"}, "TRP": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"},
    "TYR": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"}, "VAL": {"N", "CA", "C", "O", "CB", "CG1", "CG2"},
}
AA3_TO_1 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}
TARGET_SEQ3 = [next(name for name, code in AA3_TO_1.items() if code == aa) for aa in TARGET_ONE_LETTER]


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def blank(value: Any) -> str:
    return "" if value in (None, "", ".", "?") else str(value).strip()


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def cif_rows(text: str, category: str) -> list[dict[str, str]]:
    lines = text.splitlines()
    prefix = "_" + category + "."
    for index, line in enumerate(lines):
        if line.strip() != "loop_":
            continue
        cursor = index + 1
        columns = []
        while cursor < len(lines) and lines[cursor].startswith(prefix):
            columns.append(lines[cursor].strip())
            cursor += 1
        if not columns:
            continue
        result = []
        while cursor < len(lines) and lines[cursor].strip() and not lines[cursor].startswith(("_", "#", "loop_")):
            values = shlex.split(lines[cursor], posix=True)
            require(len(values) == len(columns), f"malformed {category} at line {cursor + 1}")
            result.append({column.split(".", 1)[1]: value for column, value in zip(columns, values)})
            cursor += 1
        return result
    return []


def cif_scalar(text: str, key: str) -> str:
    lines = text.splitlines()
    for index, line in enumerate(lines):
        if not line.startswith(key):
            continue
        fields = shlex.split(line, posix=True)
        if len(fields) == 2:
            return fields[1]
        require(len(fields) == 1 and index + 1 < len(lines), f"malformed scalar {key}")
        following = lines[index + 1]
        if not following.startswith(";"):
            continued = shlex.split(following, posix=True)
            require(len(continued) == 1, f"malformed continued scalar {key}")
            return continued[0]
        values = []
        for value in lines[index + 1:]:
            if value == ";":
                return "\n".join(values).strip()
            values.append(value[1:] if value.startswith(";") else value)
    return ""


def atom(row: dict[str, str]) -> dict[str, Any]:
    return {
        "id": blank(row.get("id")), "group": blank(row.get("group_PDB")),
        "model": blank(row.get("pdbx_PDB_model_num")) or "1",
        "chain": blank(row.get("auth_asym_id")), "entity": blank(row.get("label_entity_id")),
        "resname": blank(row.get("auth_comp_id")), "auth": blank(row.get("auth_seq_id")),
        "label": blank(row.get("label_seq_id")), "ins": blank(row.get("pdbx_PDB_ins_code")),
        "atom": blank(row.get("auth_atom_id")), "element": blank(row.get("type_symbol")).upper(),
        "alt": blank(row.get("label_alt_id")), "occ": float(row["occupancy"]), "b": float(row["B_iso_or_equiv"]),
        "xyz": [float(row["Cartn_x"]), float(row["Cartn_y"]), float(row["Cartn_z"])],
    }


def nw(target: list[str], donor: list[str]) -> dict[int, int | None]:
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
    result = {}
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


def selected(atoms: list[dict[str, Any]], state: str, inherit: bool) -> list[dict[str, Any]]:
    specific = [a for a in atoms if a["alt"] == state]
    if not state or not inherit:
        return specific
    names = {a["atom"] for a in specific}
    return specific + [a for a in atoms if not a["alt"] and a["atom"] not in names]


def expected_state(atoms: list[dict[str, Any]], resname: str, state: str, inherit: bool) -> dict[str, Any]:
    group = selected(atoms, state, inherit)
    required = HEAVY[resname]
    positive = [a for a in group if a["occ"] > 0]
    names = {a["atom"] for a in positive}
    counts = Counter(a["atom"] for a in positive)
    complete = names == required and len(group) == len(required) and len(positive) == len(required) and all(counts[name] == 1 for name in required)
    return {
        "atoms": group, "required": len(required), "deposited": len(group), "positive": len(positive),
        "observed": len(names), "observed_names": sorted(names), "missing": sorted(required - names),
        "zero": len(group) - len(positive), "complete": complete,
        "occ": [a["occ"] for a in group], "b": [a["b"] for a in group],
        "b80": sum(a["b"] >= 80 for a in group),
        "b80_positive": sum(a["b"] >= 80 for a in positive),
    }


def compare_state(actual: dict[str, Any], expected: dict[str, Any], context: str) -> None:
    require(actual["required_standard_heavy_atom_count"] == expected["required"], context + " required")
    require(actual["deposited_standard_heavy_record_count"] == expected["deposited"], context + " deposited")
    require(actual["positive_occupancy_standard_heavy_record_count"] == expected["positive"], context + " positive")
    require(actual["observed_standard_heavy_atom_count"] == expected["observed"], context + " observed")
    require(actual["observed_standard_heavy_atom_names"] == expected["observed_names"], context + " observed names")
    require(actual["missing_standard_heavy_atom_names"] == expected["missing"], context + " missing")
    require(actual["zero_occupancy_standard_heavy_record_count"] == expected["zero"], context + " zero")
    require(actual["complete_positive_occupancy_standard_heavy_state"] == expected["complete"], context + " complete")
    require(actual["occupancies_exact_all_records"] == expected["occ"], context + " occupancies")
    require(actual["B_factors_exact_all_records"] == expected["b"], context + " B factors")
    require(actual["B_factor_min_all_records"] == min(expected["b"], default=None), context + " B_factor_min_all_records recomputed from raw atoms")
    require(actual["B_factor_max_all_records"] == max(expected["b"], default=None), context + " B_factor_max_all_records recomputed from raw atoms")
    positive_b = [a["b"] for a in expected["atoms"] if a["occ"] > 0]
    expected_mean = sum(positive_b) / len(positive_b) if positive_b else None
    require(actual["B_factor_mean_positive_occupancy"] == expected_mean, context + " B_factor_mean_positive_occupancy recomputed from raw atoms")
    require(actual["atoms_B_ge_80_all_records"] == expected["b80"], context + " B80")
    require(actual["atoms_B_ge_80_positive_occupancy"] == expected["b80_positive"], context + " positive B80")
    actual_atoms = [(a["atom_site_id"], a["atom"], a["altloc"], a["occupancy"], a["b_factor"]) for a in actual["atoms"]]
    expected_atoms = [(a["id"], a["atom"], a["alt"], a["occ"], a["b"]) for a in expected["atoms"]]
    require(actual_atoms == expected_atoms, context + " atom records/order")


def state_atoms(atoms: list[dict[str, Any]]) -> dict[str, list[dict[str, Any]]]:
    return {state or "blank": [a for a in selected(atoms, state, True) if a["occ"] > 0] for state in sorted({a["alt"] for a in atoms})}


def dist(a: list[float], b: list[float]) -> float:
    return math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))


def expected_distances(segment: list[dict[str, Any]], flank: list[dict[str, Any]]) -> list[dict[str, Any]]:
    left_states, right_states = state_atoms(segment), state_atoms(flank)
    result = []
    for state in sorted(set(left_states) & set(right_states)):
        left, right = left_states[state], right_states[state]
        if not left or not right:
            continue
        values = [(dist(a["xyz"], b["xyz"]), a, b) for a, b in itertools.product(left, right)]
        minimum = min(value[0] for value in values)
        result.append({
            "state": state, "min": minimum,
            "4_0A": sum(value[0] <= 4.0 for value in values),
            "4_5A": sum(value[0] <= 4.5 for value in values),
            "5_0A": sum(value[0] <= 5.0 for value in values),
        })
    return result


def check_distances(actual: dict[str, Any], expected: list[dict[str, Any]], context: str) -> None:
    rows = actual["state_pair_measurements"]
    require(len(rows) == len(expected), context + " state count")
    for got, want in zip(rows, expected):
        require(got["separate_state"] == want["state"], context + " state")
        require(math.isclose(got["minimum_distance_angstrom"], want["min"], abs_tol=1e-9), context + " minimum")
        require(got["contact_counts_by_pairwise_heavy_atom_distance"] == {key: want[key] for key in ("4_0A", "4_5A", "5_0A")}, context + " contacts")
    expected_min = min((row["min"] for row in expected), default=None)
    got_min = actual["minimum_across_reported_state_pairs_angstrom"]
    require((got_min is None and expected_min is None) or math.isclose(got_min, expected_min, abs_tol=1e-9), context + " aggregate minimum")


def main() -> int:
    provenance = load(RESULTS / "source_provenance.json")
    mappings = load(RESULTS / "full_construct_mappings.json")
    ledger = load(RESULTS / "review_ledger.json")
    summary = load(RESULTS / "summary.json")
    retrieval = load(RESULTS / "source_retrieval.json")
    require(provenance["scope"]["entry_count"] == 11 and provenance["scope"]["chain_count"] == 20, "scope")
    require(not provenance["scope"]["additional_entries_inspected"], "additional entry scope")
    require(retrieval["attempted_count"] == retrieval["successful_count"] == 11 and retrieval["failed_count"] == 0, "retrieval counts")
    require(len(ledger["chain_coverage"]) == 20 and not ledger["failures"], "chain/failure ledger")
    require(len(provenance["sources"]) == len(mappings["mappings"]) == 11, "entry documents")
    sources = {row["pdb_id"]: row for row in provenance["sources"]}
    maps = {row["pdb_id"]: row for row in mappings["mappings"]}
    chains = {(row["pdb_id"], row["chain"]): row for row in ledger["chain_coverage"]}
    require(set(sources) == set(maps) == set(PDBS), "entry key scope")
    require(set(chains) == {(pdb, chain) for pdb in PDBS for chain in CHAINS[pdb]}, "chain key scope")
    raw_hashes = {}
    for pdb in PDBS:
        path = SOURCES / f"{pdb}.cif"
        source = sources[pdb]
        download = source["download"]
        require(download["requested_url"] == f"https://files.rcsb.org/download/{pdb}.cif", pdb + " URL")
        require(download["effective_url"] == download["requested_url"] and download["redirect_count"] == 0, pdb + " source substitution")
        require(download["retrieval_succeeded"] and download["failure"] is None, pdb + " retrieval failure")
        require(path.stat().st_size == download["raw_mmcif_bytes"] and sha(path) == download["raw_mmcif_sha256"], pdb + " raw hash/bytes")
        raw_hashes[pdb] = sha(path)
        text = path.read_text(encoding="utf-8")
        require(cif_scalar(text, "_entry.id") == pdb and cif_scalar(text, "_struct.entry_id") == pdb, pdb + " accession")
        require(source["title"] == cif_scalar(text, "_struct.title"), pdb + " title")
        require(source["experimental_method"] == cif_scalar(text, "_exptl.method") == "X-RAY DIFFRACTION", pdb + " method")
        require(source["resolution_angstrom"] == float(cif_scalar(text, "_refine.ls_d_res_high")), pdb + " resolution")
        require(source["deposition_date"] == cif_scalar(text, "_pdbx_database_status.recvd_initial_deposition_date"), pdb + " deposition")
        revisions = [{"ordinal": blank(row.get("ordinal")), "data_content_type": blank(row.get("data_content_type")), "major_revision": blank(row.get("major_revision")), "minor_revision": blank(row.get("minor_revision")), "revision_date": blank(row.get("revision_date"))} for row in cif_rows(text, "pdbx_audit_revision_history")]
        require(source["revision_history"] == revisions and source["current_revision"] == revisions[-1], pdb + " revisions")
        seq_rows = [row for row in cif_rows(text, "entity_poly_seq") if blank(row.get("entity_id")) == "1"]
        seq_rows.sort(key=lambda row: int(row["num"]))
        sequence = [blank(row["mon_id"]) for row in seq_rows]
        require(source["entity_sequence_three_letter"] == sequence, pdb + " full sequence")
        one = "".join(AA3_TO_1[resname] for resname in sequence)
        require(source["entity_sequence_one_letter"] == one and source["entity_sequence_length"] == len(sequence), pdb + " sequence/length")
        require(source["entity_sequence_sha256"] == hashlib.sha256(one.encode()).hexdigest(), pdb + " sequence hash")
        expected_map = nw(TARGET_SEQ3, sequence)
        documented_map = {int(key): value for key, value in maps[pdb]["full_construct_alignment"]["full_label_map"].items()}
        require(documented_map == expected_map, pdb + " NW map")
        scheme_rows = [row for row in cif_rows(text, "pdbx_poly_seq_scheme") if blank(row.get("entity_id")) == "1"]
        require({blank(row.get("pdb_strand_id")) for row in scheme_rows} == set(CHAINS[pdb]), pdb + " scheme chains")
        atom_rows = [atom(row) for row in cif_rows(text, "atom_site") if (blank(row.get("pdbx_PDB_model_num")) or "1") == "1"]
        # Independent nonwater/water inventory, per chain and entry totals.
        hetero = [a for a in atom_rows if a["group"] == "HETATM" and a["element"] not in ("H", "D")]
        nonwater = [a for a in hetero if a["resname"] != "HOH"]
        waters = [a for a in hetero if a["resname"] == "HOH"]
        require(source["nonwater_hetero_heavy_atom_record_count"] == len(nonwater), pdb + " nonwater total")
        require(source["water_heavy_atom_record_count"] == len(waters), pdb + " water atom total")
        water_keys = {(a["chain"], a["entity"], a["auth"], a["ins"]) for a in waters}
        require(source["water_residue_count"] == len(water_keys), pdb + " water residue total")
        require(source["66F_present"] == any(a["resname"] == "66F" for a in nonwater), pdb + " 66F")
        for chain in CHAINS[pdb]:
            actual = chains[(pdb, chain)]
            scheme = {int(row["seq_id"]): row for row in scheme_rows if blank(row.get("pdb_strand_id")) == chain}
            require(len(scheme) == len(sequence), f"{pdb} {chain} scheme length")
            receptor = [a for a in atom_rows if a["group"] == "ATOM" and a["chain"] == chain and a["entity"] == "1"]
            segment_atoms = []
            positive, complete, primary = [], [], []
            for number in TARGET_NUMBERS:
                target_label = number - 12
                donor_label = expected_map[target_label]
                require(donor_label is not None, f"{pdb} {chain} {number} unexpected donor gap")
                scheme_row = scheme[donor_label]
                donor_auth = blank(scheme_row.get("auth_seq_num")) or blank(scheme_row.get("pdb_seq_num"))
                ins = blank(scheme_row.get("pdb_ins_code"))
                resname = sequence[donor_label - 1]
                documented_mapping = actual["target_residue_mapping"][str(number)]
                require(documented_mapping["target_label_seq"] == target_label and documented_mapping["donor_label_seq"] == donor_label and documented_mapping["donor_auth_seq"] == donor_auth, f"{pdb} {chain} {number} explicit map")
                require(documented_mapping["target_residue_identity"] == TARGET_SEQ3[target_label - 1] and documented_mapping["donor_residue_identity_from_entity_and_scheme"] == resname, f"{pdb} {chain} {number} identities")
                require(resname == TARGET_SEQ3[target_label - 1] and documented_mapping["residue_identity_match"], f"{pdb} {chain} {number} target identity")
                group = [a for a in receptor if a["auth"] == donor_auth and a["ins"] == ins and a["resname"] in HEAVY and a["atom"] in HEAVY[a["resname"]] and a["element"] not in ("H", "D")]
                require(all(a["resname"] == resname for a in group), f"{pdb} {chain} {number} coordinate identity")
                documented = actual["target_residues"][str(number)]
                require(documented["required_standard_heavy_atom_count"] == len(HEAVY[resname]), f"{pdb} {chain} {number} required count")
                require(documented["deposited_standard_heavy_record_count"] == len(group), f"{pdb} {chain} {number} atom count")
                require(documented["positive_occupancy_standard_heavy_record_count"] == sum(a["occ"] > 0 for a in group), f"{pdb} {chain} {number} positive count")
                require(documented["zero_occupancy_standard_heavy_record_count"] == sum(a["occ"] <= 0 for a in group), f"{pdb} {chain} {number} zero count")
                raw_actual = [(a["atom_site_id"], a["atom"], a["altloc"], a["occupancy"], a["b_factor"]) for a in documented["atoms"]]
                raw_expected = [(a["id"], a["atom"], a["alt"], a["occ"], a["b"]) for a in group]
                require(raw_actual == raw_expected, f"{pdb} {chain} {number} raw atoms")
                labels = sorted({a["alt"] for a in group})
                require(set(documented["per_altloc_exact_records_and_completeness"]) == {state or "blank" for state in labels}, f"{pdb} {chain} {number} strict states")
                require(set(documented["per_separate_state_completeness"]) == {state or "blank" for state in labels}, f"{pdb} {chain} {number} separate states")
                complete_states = []
                strict_complete = []
                for state in labels:
                    expected = expected_state(group, resname, state, True)
                    compare_state(documented["per_separate_state_completeness"][state or "blank"], expected, f"{pdb} {chain} {number} {state or 'blank'}")
                    strict = expected_state(group, resname, state, False)
                    compare_state(documented["per_altloc_exact_records_and_completeness"][state or "blank"], strict, f"{pdb} {chain} {number} strict {state or 'blank'}")
                    if expected["complete"]:
                        complete_states.append(state or "blank")
                    if strict["complete"]:
                        strict_complete.append(state or "blank")
                require(documented["complete_positive_occupancy_states"] == complete_states, f"{pdb} {chain} {number} complete states")
                require(documented["complete_strict_altloc_states"] == strict_complete, f"{pdb} {chain} {number} strict complete")
                all_b = [a["b"] for a in group]
                require(documented["B_factor_min_all_records"] == min(all_b, default=None), f"{pdb} {chain} {number} B_factor_min_all_records recomputed from raw atoms")
                require(documented["B_factor_max_all_records"] == max(all_b, default=None), f"{pdb} {chain} {number} B_factor_max_all_records recomputed from raw atoms")
                require(documented["atoms_B_ge_80_all_records"] == sum(value >= 80 for value in all_b), f"{pdb} {chain} {number} B80 total")
                if number in SEGMENT_NUMBERS:
                    segment_atoms.extend(group)
                    if any(a["occ"] > 0 for a in group):
                        positive.append(number)
                    if complete_states:
                        complete.append(number)
                    if number in PRIMARY_NUMBERS and complete_states:
                        primary.append(number)
            require(actual["positive_occupancy_segment_residues"] == positive, f"{pdb} {chain} positive partition")
            require(actual["atom_complete_segment_residues"] == complete, f"{pdb} {chain} complete partition")
            require(actual["atom_complete_primary_G179_T182_residues"] == primary, f"{pdb} {chain} primary partition")
            full = len(complete) == 7
            primary_full = len(primary) == 4
            require(actual["full_P176_T182_complete"] == full and actual["G179_T182_complete"] == primary_full, f"{pdb} {chain} completeness flags")
            expected_class = "atom_complete_local_candidate_requires_modeling_and_independent_validation" if full else ("fragment_only" if positive else "no_mapped_coverage")
            require(actual["classification"] == expected_class, f"{pdb} {chain} classification")
            for flank_number in (175, 183):
                flank_map = actual["target_residue_mapping"][str(flank_number)]
                flank_auth = flank_map["donor_auth_seq"]
                flank_ins = flank_map["donor_auth_ins_code"]
                flank = [a for a in receptor if a["auth"] == flank_auth and a["ins"] == flank_ins and a["resname"] in HEAVY and a["atom"] in HEAVY[a["resname"]] and a["element"] not in ("H", "D")]
                check_distances(actual["flanks"][str(flank_number)]["segment_distances_and_contacts"], expected_distances(segment_atoms, flank), f"{pdb} {chain} flank {flank_number}")
            chain_nonwater = [a for a in nonwater if a["chain"] == chain]
            chain_water = [a for a in waters if a["chain"] == chain]
            require(actual["chain_water_heavy_atom_record_count"] == len(chain_water), f"{pdb} {chain} water atoms")
            require(actual["chain_water_residue_count"] == len({(a["entity"], a["auth"], a["ins"]) for a in chain_water}), f"{pdb} {chain} water residues")
            expected_hetero_keys = {(a["entity"], a["resname"], a["auth"], a["ins"]) for a in chain_nonwater}
            documented_hetero_keys = {(row["entity_id"], row["ccd_id"], row["auth_seq"], row["ins_code"]) for row in actual["chain_nonwater_hetero_inventory"]}
            require(documented_hetero_keys == expected_hetero_keys, f"{pdb} {chain} hetero groups")
            require(actual["chain_nonwater_hetero_ccd_ids"] == sorted({a["resname"] for a in chain_nonwater}), f"{pdb} {chain} hetero CCDs")
    expected_candidates = [{"pdb_id": pdb, "chain": chain} for pdb in PDBS for chain in CHAINS[pdb] if chains[(pdb, chain)]["full_P176_T182_complete"]]
    expected_primary = [{"pdb_id": pdb, "chain": chain} for pdb in PDBS for chain in CHAINS[pdb] if chains[(pdb, chain)]["G179_T182_complete"]]
    require(ledger["atom_complete_local_candidates"] == expected_candidates == [], "candidate result")
    require(ledger["G179_T182_complete_chains"] == expected_primary == [], "primary result")
    require(summary["classification_counts"] == dict(Counter(row["classification"] for row in chains.values())), "classification counts")
    with (RESULTS / "chain_coverage.csv").open(newline="", encoding="utf-8") as handle:
        require(len(list(csv.DictReader(handle))) == 20, "chain CSV count")
    with (RESULTS / "target_residue_coverage.csv").open(newline="", encoding="utf-8") as handle:
        require(len(list(csv.DictReader(handle))) == 180, "residue CSV count")
    claims = ledger["claim_boundaries"]
    require(claims["wave13_blockers_total"] == claims["wave13_blockers_remaining"] == 19, "Wave13 blockers")
    require(claims["eligible_states"] == claims["docking_runs"] == claims["new_models_predictions_refinement_docking_or_coordinate_transfer"] == 0, "no advancement counts")
    require(claims["models_consumed"] == 10 and claims["models_remaining"] == 20 and claims["model_cap"] == 30, "model accounting")
    require(claims["redocking_gates_unchanged"] and not claims["biological_or_docking_advancement_claimed"], "claim boundaries")
    verification = {
        "schema": "bace2-new-donor-survey/independent-verification/1",
        "verified_at_utc": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
        "ok": True, "parser": "Python standard-library mmCIF row/scalar parser, independent of survey Gemmi parser",
        "entries_reparsed": 11, "chains_recomputed": 20, "target_chain_residues_recomputed": 180,
        "network_access": False, "raw_mmcif_sha256": raw_hashes,
        "classification_counts": summary["classification_counts"],
        "atom_complete_local_candidates": [], "G179_T182_complete_chains": [],
        "source_substitutions": 0, "failures": [],
        "artifact_sha256": {name: sha(RESULTS / name) for name in ("source_retrieval.json", "source_provenance.json", "full_construct_mappings.json", "review_ledger.json", "chain_coverage.csv", "target_residue_coverage.csv", "summary.json")},
        "claim_boundaries_verified": True,
    }
    (RESULTS / "verification.json").write_text(json.dumps(verification, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({"ok": True, "entries": 11, "chains": 20, "residues": 180, "candidates": [], "primary_complete": []}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
