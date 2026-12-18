#!/usr/bin/env python3
"""Read-only current-revision raw-mmCIF survey of exactly eleven human BACE2 donors."""
from __future__ import annotations

import csv
import hashlib
import itertools
import json
import math
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import gemmi

ROOT = Path(__file__).resolve().parent.parent
SOURCES = ROOT / "sources"
RESULTS = ROOT / "results"
LOGS = ROOT / "logs"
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
TARGET_METADATA = {
    "pdb_id": "7D5B", "entity_id": "1", "chain": "A",
    "sequence_source_url": "https://data.rcsb.org/rest/v1/core/polymer_entity/7D5B/1",
    "sequence_retrieved_at_utc_prior_metadata_census": "2026-12-18T10:16:27.384514Z",
    "sequence_sha256": "2a01be4427f54320a69b172ef64d60ad1e5c2e107d68dadd8308bccb9d272138",
    "coordinate_file_downloaded_in_this_stage": False,
}
HEAVY = {
    "ALA": {"N", "CA", "C", "O", "CB"},
    "ARG": {"N", "CA", "C", "O", "CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"},
    "ASN": {"N", "CA", "C", "O", "CB", "CG", "OD1", "ND2"},
    "ASP": {"N", "CA", "C", "O", "CB", "CG", "OD1", "OD2"},
    "CYS": {"N", "CA", "C", "O", "CB", "SG"},
    "GLN": {"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "NE2"},
    "GLU": {"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "OE2"},
    "GLY": {"N", "CA", "C", "O"},
    "HIS": {"N", "CA", "C", "O", "CB", "CG", "ND1", "CD2", "CE1", "NE2"},
    "ILE": {"N", "CA", "C", "O", "CB", "CG1", "CG2", "CD1"},
    "LEU": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2"},
    "LYS": {"N", "CA", "C", "O", "CB", "CG", "CD", "CE", "NZ"},
    "MET": {"N", "CA", "C", "O", "CB", "CG", "SD", "CE"},
    "PHE": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"},
    "PRO": {"N", "CA", "C", "O", "CB", "CG", "CD"},
    "SER": {"N", "CA", "C", "O", "CB", "OG"},
    "THR": {"N", "CA", "C", "O", "CB", "OG1", "CG2"},
    "TRP": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"},
    "TYR": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"},
    "VAL": {"N", "CA", "C", "O", "CB", "CG1", "CG2"},
}
AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
    "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
    "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}
TARGET_SEQ3 = [next(name for name, code in AA3_TO_1.items() if code == aa) for aa in TARGET_ONE_LETTER]
HIGH_B = 80.0


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def utc() -> str:
    return datetime.now(timezone.utc).isoformat().replace("+00:00", "Z")


def clean(value: Any) -> str:
    if value in (None, "", ".", "?"):
        return ""
    text = str(value)
    # Gemmi raw=True retains semicolon delimiters on multiline CIF text values.
    if text.startswith(";"):
        text = text[1:]
    if text.endswith(";"):
        text = text[:-1]
    text = text.strip()
    if len(text) >= 2 and ((text.startswith("'") and text.endswith("'")) or (text.startswith('"') and text.endswith('"'))):
        text = text[1:-1].strip()
    return text


def sha_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha(path: Path) -> str:
    return sha_bytes(path.read_bytes())


def write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def rows(block: gemmi.cif.Block, category: str) -> list[dict[str, str]]:
    raw = block.get_mmcif_category(category, raw=True)
    if not raw:
        return []
    lengths = {len(values) for values in raw.values()}
    require(len(lengths) == 1, f"ragged mmCIF category {category}")
    return [dict(zip(raw.keys(), values)) for values in zip(*raw.values())]


def first(rows_value: list[dict[str, str]]) -> dict[str, str]:
    return rows_value[0] if rows_value else {}


def scalar(block: gemmi.cif.Block, category: str, field: str, default: str = "") -> str:
    return clean(first(rows(block, category)).get(field, default))


def distance(a: list[float], b: list[float]) -> float:
    return math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))


def alignment(target: list[str], donor: list[str]) -> dict[str, Any]:
    """Full-construct Needleman-Wunsch, score 2/-1/-2, traceback D>U>L ties."""
    n, m = len(target), len(donor)
    scores = [[0] * (m + 1) for _ in range(n + 1)]
    moves = [[""] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        scores[i][0], moves[i][0] = -2 * i, "U"
    for j in range(1, m + 1):
        scores[0][j], moves[0][j] = -2 * j, "L"
    rank = {"D": 0, "U": 1, "L": 2}
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            options = [
                (scores[i - 1][j - 1] + (2 if target[i - 1] == donor[j - 1] else -1), "D"),
                (scores[i - 1][j] - 2, "U"),
                (scores[i][j - 1] - 2, "L"),
            ]
            scores[i][j], moves[i][j] = max(options, key=lambda item: (item[0], -rank[item[1]]))
    label_map: dict[int, int | None] = {}
    pairs = []
    target_aligned, donor_aligned = [], []
    i, j = n, m
    while i or j:
        move = moves[i][j]
        if move == "D":
            label_map[i] = j
            relation = "identical" if target[i - 1] == donor[j - 1] else "substitution"
            pairs.append({"target_label_seq": i, "donor_label_seq": j, "target_mon_id": target[i - 1], "donor_mon_id": donor[j - 1], "relation": relation})
            target_aligned.append(AA3_TO_1[target[i - 1]])
            donor_aligned.append(AA3_TO_1[donor[j - 1]])
            i, j = i - 1, j - 1
        elif move == "U":
            label_map[i] = None
            pairs.append({"target_label_seq": i, "donor_label_seq": None, "target_mon_id": target[i - 1], "donor_mon_id": None, "relation": "donor_gap"})
            target_aligned.append(AA3_TO_1[target[i - 1]])
            donor_aligned.append("-")
            i -= 1
        elif move == "L":
            pairs.append({"target_label_seq": None, "donor_label_seq": j, "target_mon_id": None, "donor_mon_id": donor[j - 1], "relation": "target_gap"})
            target_aligned.append("-")
            donor_aligned.append(AA3_TO_1[donor[j - 1]])
            j -= 1
        else:
            raise ValueError(f"alignment traceback failure at {i},{j}")
    pairs.reverse()
    target_aligned.reverse()
    donor_aligned.reverse()
    serialized_map = json.dumps(label_map, sort_keys=True, separators=(",", ":"))
    return {
        "algorithm": "Needleman-Wunsch full-construct global alignment",
        "scoring": {"match": 2, "mismatch": -1, "gap": -2},
        "tie_handling": "deterministic traceback priority diagonal > up > left (D>U>L)",
        "score": scores[n][m],
        "target_length": n, "donor_length": m,
        "aligned_pair_count": sum(pair["relation"] in ("identical", "substitution") for pair in pairs),
        "identical_pair_count": sum(pair["relation"] == "identical" for pair in pairs),
        "substitution_count": sum(pair["relation"] == "substitution" for pair in pairs),
        "target_gap_count": sum(pair["relation"] == "target_gap" for pair in pairs),
        "donor_gap_count": sum(pair["relation"] == "donor_gap" for pair in pairs),
        "full_label_map": {str(key): value for key, value in label_map.items()},
        "full_label_map_sha256": sha_bytes(serialized_map.encode()),
        "aligned_target_one_letter": "".join(target_aligned),
        "aligned_donor_one_letter": "".join(donor_aligned),
        "alignment_pairs": pairs,
    }


def atom_record(row: dict[str, str]) -> dict[str, Any]:
    return {
        "atom_site_id": clean(row.get("id")),
        "group": clean(row.get("group_PDB")),
        "model": clean(row.get("pdbx_PDB_model_num")) or "1",
        "auth_chain": clean(row.get("auth_asym_id")),
        "label_chain": clean(row.get("label_asym_id")),
        "entity_id": clean(row.get("label_entity_id")),
        "resname": clean(row.get("auth_comp_id")) or clean(row.get("label_comp_id")),
        "auth_seq": clean(row.get("auth_seq_id")),
        "label_seq": clean(row.get("label_seq_id")),
        "ins_code": clean(row.get("pdbx_PDB_ins_code")),
        "atom": clean(row.get("auth_atom_id")) or clean(row.get("label_atom_id")),
        "element": clean(row.get("type_symbol")).upper(),
        "altloc": clean(row.get("label_alt_id")),
        "occupancy": float(row["occupancy"]),
        "b_factor": float(row["B_iso_or_equiv"]),
        "xyz": [float(row["Cartn_x"]), float(row["Cartn_y"]), float(row["Cartn_z"])],
    }


def public_atom(atom: dict[str, Any]) -> dict[str, Any]:
    return {key: atom[key] for key in ("atom_site_id", "atom", "element", "altloc", "occupancy", "b_factor", "auth_seq", "label_seq", "ins_code")} | {"B_ge_80_context_not_cutoff": atom["b_factor"] >= HIGH_B}


def state_selection(atoms: list[dict[str, Any]], state: str) -> tuple[list[dict[str, Any]], list[str]]:
    """Blank is common; a nonblank state inherits only blank atoms not overridden by that state."""
    specific = [atom for atom in atoms if atom["altloc"] == state]
    if not state:
        return specific, []
    specific_names = {atom["atom"] for atom in specific}
    inherited = [atom for atom in atoms if not atom["altloc"] and atom["atom"] not in specific_names]
    return specific + inherited, sorted({atom["atom"] for atom in inherited})


def state_stats(atoms: list[dict[str, Any]], resname: str, state: str, inherit_blank: bool) -> dict[str, Any]:
    selected, inherited = state_selection(atoms, state) if inherit_blank else ([atom for atom in atoms if atom["altloc"] == state], [])
    required = HEAVY[resname]
    positive = [atom for atom in selected if atom["occupancy"] > 0]
    positive_names = {atom["atom"] for atom in positive}
    positive_counts = Counter(atom["atom"] for atom in positive)
    complete = (
        positive_names == required
        and len(selected) == len(required)
        and len(positive) == len(required)
        and all(positive_counts[name] == 1 for name in required)
    )
    b_values = [atom["b_factor"] for atom in selected]
    positive_b = [atom["b_factor"] for atom in positive]
    return {
        "state": state or "blank",
        "blank_sharing_policy": "shared blank atoms inherited individually, never A+B union" if inherit_blank and state else "exact altloc records only",
        "inherited_shared_blank_atom_names": inherited,
        "required_standard_heavy_atom_count": len(required),
        "required_standard_heavy_atom_names": sorted(required),
        "deposited_standard_heavy_record_count": len(selected),
        "positive_occupancy_standard_heavy_record_count": len(positive),
        "observed_standard_heavy_atom_count": len(positive_names),
        "observed_standard_heavy_atom_names": sorted(positive_names),
        "missing_standard_heavy_atom_names": sorted(required - positive_names),
        "zero_occupancy_standard_heavy_record_count": len(selected) - len(positive),
        "duplicate_positive_atom_names": sorted(name for name, count in positive_counts.items() if count > 1),
        "complete_positive_occupancy_standard_heavy_state": complete,
        "occupancies_exact_all_records": [atom["occupancy"] for atom in selected],
        "B_factors_exact_all_records": b_values,
        "B_factor_min_all_records": min(b_values, default=None),
        "B_factor_max_all_records": max(b_values, default=None),
        "B_factor_mean_positive_occupancy": sum(positive_b) / len(positive_b) if positive_b else None,
        "atoms_B_ge_80_all_records": sum(value >= HIGH_B for value in b_values),
        "atoms_B_ge_80_positive_occupancy": sum(value >= HIGH_B for value in positive_b),
        "B_ge_80_is_context_not_cutoff": True,
        "atoms": [public_atom(atom) for atom in selected],
    }


def residue_record(atoms: list[dict[str, Any]], resname: str) -> dict[str, Any]:
    labels = sorted({atom["altloc"] for atom in atoms})
    strict = {state or "blank": state_stats(atoms, resname, state, False) for state in labels}
    separate = {state or "blank": state_stats(atoms, resname, state, True) for state in labels}
    all_b = [atom["b_factor"] for atom in atoms]
    return {
        "deposited_identity": resname,
        "required_standard_heavy_atom_count": len(HEAVY[resname]),
        "required_standard_heavy_atom_names": sorted(HEAVY[resname]),
        "deposited_standard_heavy_record_count": len(atoms),
        "positive_occupancy_standard_heavy_record_count": sum(atom["occupancy"] > 0 for atom in atoms),
        "zero_occupancy_standard_heavy_record_count": sum(atom["occupancy"] <= 0 for atom in atoms),
        "altlocs_present": [state or "blank" for state in labels],
        "per_altloc_exact_records_and_completeness": strict,
        "per_separate_state_completeness": separate,
        "complete_positive_occupancy_states": [state for state, row in separate.items() if row["complete_positive_occupancy_standard_heavy_state"]],
        "complete_strict_altloc_states": [state for state, row in strict.items() if row["complete_positive_occupancy_standard_heavy_state"]],
        "B_factor_min_all_records": min(all_b, default=None),
        "B_factor_max_all_records": max(all_b, default=None),
        "atoms_B_ge_80_all_records": sum(value >= HIGH_B for value in all_b),
        "atoms": [public_atom(atom) for atom in atoms],
    }


def empty_residue_record(resname: str) -> dict[str, Any]:
    return residue_record([], resname)


def separate_state_atoms(atoms: list[dict[str, Any]]) -> dict[str, list[dict[str, Any]]]:
    result = {}
    for state in sorted({atom["altloc"] for atom in atoms}):
        selected, _ = state_selection(atoms, state)
        result[state or "blank"] = [atom for atom in selected if atom["occupancy"] > 0]
    return result


def flank_distances(segment_atoms: list[dict[str, Any]], flank_atoms: list[dict[str, Any]]) -> dict[str, Any]:
    segment_states = separate_state_atoms(segment_atoms)
    flank_states = separate_state_atoms(flank_atoms)
    measurements = []
    for state in sorted(set(segment_states) & set(flank_states)):
        left = segment_states[state]
        right = flank_states[state]
        if not left or not right:
            continue
        best = None
        contacts = {"4_0A": 0, "4_5A": 0, "5_0A": 0}
        for a, b in itertools.product(left, right):
            value = distance(a["xyz"], b["xyz"])
            contacts["4_0A"] += value <= 4.0
            contacts["4_5A"] += value <= 4.5
            contacts["5_0A"] += value <= 5.0
            candidate = (value, a["auth_seq"], a["atom"], b["auth_seq"], b["atom"])
            if best is None or candidate < best[0]:
                best = (candidate, a, b, value)
        measurements.append({
            "separate_state": state,
            "segment_positive_heavy_atom_count": len(left),
            "flank_positive_heavy_atom_count": len(right),
            "minimum_distance_angstrom": best[3],
            "closest_segment_atom": {"auth_seq": best[1]["auth_seq"], "atom": best[1]["atom"], "altloc": best[1]["altloc"] or "blank"},
            "closest_flank_atom": {"auth_seq": best[2]["auth_seq"], "atom": best[2]["atom"], "altloc": best[2]["altloc"] or "blank"},
            "contact_counts_by_pairwise_heavy_atom_distance": contacts,
        })
    return {
        "policy": "positive-occupancy standard-heavy atoms; same author chain; matching separately tracked state only; no cross-altloc pooled distances",
        "state_pair_measurements": measurements,
        "minimum_across_reported_state_pairs_angstrom": min((row["minimum_distance_angstrom"] for row in measurements), default=None),
        "absent_or_unmeasurable_flanks_remain_absent": True,
    }


def helper_class(description: str) -> str:
    text = description.lower()
    if "xaperone" in text or "xa4813" in text or "xa4815" in text:
        return "Xaperone"
    if "fynomer" in text:
        return "Fynomer"
    if "fab" in text or "antibody" in text or "immunoglobulin" in text:
        return "Fab"
    if "unidentified" in text:
        return "unidentified_polypeptide"
    return "other_polymer"


def title_ligand_state(title: str) -> str:
    text = title.lower()
    if "unbound" in text or " apo " in f" {text} ":
        return "apo_or_unbound_by_title"
    if "inhibitor" in text or "with ligand" in text or "macrocyclic" in text:
        return "ligand_or_inhibitor_bound_by_title"
    return "apo_inhibitor_state_not_established_by_title"


def hetero_inventory(atoms: list[dict[str, Any]], entity_names: dict[str, str]) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    nonwater_groups: dict[tuple[str, ...], list[dict[str, Any]]] = defaultdict(list)
    water_groups: dict[tuple[str, ...], list[dict[str, Any]]] = defaultdict(list)
    for atom in atoms:
        if atom["group"] != "HETATM" or atom["element"] in ("H", "D"):
            continue
        key = (atom["auth_chain"], atom["entity_id"], atom["resname"], atom["auth_seq"], atom["ins_code"])
        (water_groups if atom["resname"] == "HOH" else nonwater_groups)[key].append(atom)
    nonwater = []
    for (chain, entity, resname, auth_seq, ins_code), group in sorted(nonwater_groups.items()):
        nonwater.append({
            "auth_chain": chain, "entity_id": entity, "entity_name": entity_names.get(entity, ""),
            "ccd_id": resname, "auth_seq": auth_seq, "ins_code": ins_code,
            "is_66F": resname == "66F",
            "heavy_atom_record_count": len(group),
            "positive_occupancy_heavy_atom_record_count": sum(atom["occupancy"] > 0 for atom in group),
            "altlocs": sorted({atom["altloc"] or "blank" for atom in group}),
            "occupancies_exact": sorted({atom["occupancy"] for atom in group}),
            "B_factor_min": min(atom["b_factor"] for atom in group),
            "B_factor_max": max(atom["b_factor"] for atom in group),
        })
    waters = []
    for (chain, entity, resname, auth_seq, ins_code), group in sorted(water_groups.items()):
        waters.append({
            "auth_chain": chain, "entity_id": entity, "ccd_id": resname,
            "auth_seq": auth_seq, "ins_code": ins_code,
            "heavy_atom_record_count": len(group),
            "positive_occupancy_heavy_atom_record_count": sum(atom["occupancy"] > 0 for atom in group),
            "altlocs": sorted({atom["altloc"] or "blank" for atom in group}),
            "occupancies_exact": sorted({atom["occupancy"] for atom in group}),
        })
    return nonwater, waters


def parse_entry(pdb: str, retrieval: dict[str, Any]) -> dict[str, Any]:
    path = SOURCES / f"{pdb}.cif"
    require(path.is_file(), f"{pdb}: missing raw mmCIF")
    require(path.stat().st_size == retrieval["raw_mmcif_bytes"] and sha(path) == retrieval["raw_mmcif_sha256"], f"{pdb}: raw byte/hash drift")
    document = gemmi.cif.read(str(path))
    block = document.sole_block()
    require(scalar(block, "_entry", "id").upper() == pdb, f"{pdb}: entry accession mismatch")
    require(scalar(block, "_struct", "entry_id").upper() == pdb, f"{pdb}: struct accession mismatch")
    sequence_rows = [row for row in rows(block, "_entity_poly_seq") if clean(row.get("entity_id")) == "1"]
    sequence_rows.sort(key=lambda row: int(row["num"]))
    sequence = [clean(row["mon_id"]) for row in sequence_rows]
    require(sequence and all(resname in HEAVY for resname in sequence), f"{pdb}: nonstandard/empty receptor entity sequence")
    require([int(row["num"]) for row in sequence_rows] == list(range(1, len(sequence) + 1)), f"{pdb}: entity sequence numbering gap")
    one_letter = "".join(AA3_TO_1[resname] for resname in sequence)
    entity_poly = first([row for row in rows(block, "_entity_poly") if clean(row.get("entity_id")) == "1"])
    canonical = "".join(clean(entity_poly.get("pdbx_seq_one_letter_code_can")).split())
    require(canonical == one_letter, f"{pdb}: canonical/entity_poly_seq mismatch")
    entity_rows = rows(block, "_entity")
    entity_by_id = {clean(row.get("id")): row for row in entity_rows}
    require("1" in entity_by_id and "beta-secretase 2" in clean(entity_by_id["1"].get("pdbx_description")).lower(), f"{pdb}: receptor entity identity failure")
    entity_names = {entity_id: clean(row.get("pdbx_description")) for entity_id, row in entity_by_id.items()}
    for row in rows(block, "_pdbx_entity_nonpoly"):
        entity_names[clean(row.get("entity_id"))] = clean(row.get("name"))
    scheme_rows = [row for row in rows(block, "_pdbx_poly_seq_scheme") if clean(row.get("entity_id")) == "1"]
    receptor_scheme_chains = sorted({clean(row.get("pdb_strand_id")) for row in scheme_rows})
    require(set(receptor_scheme_chains) == set(CHAINS[pdb]), f"{pdb}: receptor chain scope mismatch {receptor_scheme_chains}")
    scheme_by_chain = {}
    for chain in CHAINS[pdb]:
        selected = [row for row in scheme_rows if clean(row.get("pdb_strand_id")) == chain]
        require(len(selected) == len(sequence), f"{pdb} {chain}: incomplete poly-seq scheme")
        mapping = {}
        for row in selected:
            label = int(row["seq_id"])
            require(label not in mapping, f"{pdb} {chain}: duplicate scheme label {label}")
            require(clean(row.get("mon_id")) == sequence[label - 1], f"{pdb} {chain}: scheme/entity identity mismatch at {label}")
            mapping[label] = row
        require(set(mapping) == set(range(1, len(sequence) + 1)), f"{pdb} {chain}: scheme sequence gap")
        scheme_by_chain[chain] = mapping
    atom_rows = rows(block, "_atom_site")
    model_numbers = sorted({clean(row.get("pdbx_PDB_model_num")) or "1" for row in atom_rows})
    atoms = [atom_record(row) for row in atom_rows if (clean(row.get("pdbx_PDB_model_num")) or "1") == "1"]
    require(atoms, f"{pdb}: no model-1 atoms")
    nonpoly_scheme = rows(block, "_pdbx_nonpoly_scheme")
    revisions = [{
        "ordinal": clean(row.get("ordinal")), "data_content_type": clean(row.get("data_content_type")),
        "major_revision": clean(row.get("major_revision")), "minor_revision": clean(row.get("minor_revision")),
        "revision_date": clean(row.get("revision_date")),
    } for row in rows(block, "_pdbx_audit_revision_history")]
    require(revisions, f"{pdb}: missing revision history")
    current_revision = revisions[-1]
    mutation_rows = rows(block, "_struct_ref_seq_dif")
    entity_mutation = clean(entity_by_id["1"].get("pdbx_mutation"))
    ref_rows = [row for row in rows(block, "_struct_ref_seq") if clean(row.get("pdbx_strand_id")) in CHAINS[pdb]]
    uniprot_accessions = sorted({clean(row.get("pdbx_db_accession")) for row in ref_rows if clean(row.get("pdbx_db_accession"))})
    require(uniprot_accessions == ["Q9Y5Z0"], f"{pdb}: expected only human BACE2 Q9Y5Z0 references, got {uniprot_accessions}")
    align = alignment(TARGET_SEQ3, sequence)
    construct_differences = [pair for pair in align["alignment_pairs"] if pair["relation"] != "identical"]
    nonwater, waters = hetero_inventory(atoms, entity_names)
    polymer_inventory = []
    all_scheme = rows(block, "_pdbx_poly_seq_scheme")
    for entity_id, entity in sorted(entity_by_id.items(), key=lambda item: int(item[0])):
        if clean(entity.get("type")) != "polymer":
            continue
        seq_rows = [row for row in rows(block, "_entity_poly_seq") if clean(row.get("entity_id")) == entity_id]
        seq3 = [clean(row.get("mon_id")) for row in seq_rows]
        auth_chains_for_entity = sorted({clean(row.get("pdb_strand_id")) for row in all_scheme if clean(row.get("entity_id")) == entity_id})
        description = clean(entity.get("pdbx_description"))
        polymer_inventory.append({
            "entity_id": entity_id, "description": description,
            "role": "receptor" if entity_id == "1" else helper_class(description),
            "auth_chains": auth_chains_for_entity,
            "sequence_length": len(seq3),
            "sequence_three_letter_sha256": sha_bytes(",".join(seq3).encode()),
            "entity_pdbx_mutation": clean(entity.get("pdbx_mutation")),
            "model1_atom_record_count": sum(atom["group"] == "ATOM" and atom["entity_id"] == entity_id for atom in atoms),
        })
    title = scalar(block, "_struct", "title")
    method = scalar(block, "_exptl", "method")
    resolution_text = scalar(block, "_refine", "ls_d_res_high")
    resolution = float(resolution_text) if resolution_text else None
    deposition = scalar(block, "_pdbx_database_status", "recvd_initial_deposition_date")
    source = {
        "pdb_id": pdb, "entry_accession": pdb, "title": title, "experimental_method": method,
        "resolution_angstrom": resolution, "deposition_date": deposition,
        "current_revision": current_revision, "revision_history": revisions,
        "uniprot_accessions_in_struct_ref_seq": uniprot_accessions,
        "download": retrieval,
        "entity_id": "1", "entity_description": clean(entity_by_id["1"].get("pdbx_description")),
        "entity_pdbx_mutation": entity_mutation,
        "entity_sequence_one_letter": one_letter,
        "entity_sequence_length": len(sequence),
        "entity_sequence_sha256": sha_bytes(one_letter.encode()),
        "entity_sequence_three_letter": sequence,
        "entity_sequence_three_letter_sha256": sha_bytes(",".join(sequence).encode()),
        "receptor_auth_chains": list(CHAINS[pdb]),
        "model_numbers_deposited": model_numbers,
        "coordinate_model_reviewed": 1,
        "struct_ref_seq_dif": mutation_rows,
        "polymer_inventory": polymer_inventory,
        "nonwater_hetero_inventory": nonwater,
        "water_inventory": waters,
        "nonwater_hetero_heavy_atom_record_count": sum(row["heavy_atom_record_count"] for row in nonwater),
        "water_residue_count": len(waters),
        "water_heavy_atom_record_count": sum(row["heavy_atom_record_count"] for row in waters),
        "66F_present": any(row["is_66F"] for row in nonwater),
        "entry_state_from_title_and_ligands": title,
        "title_ligand_state": title_ligand_state(title),
        "apo_inhibitor_inventory_policy": "entry title state and exact per-chain deposited hetero inventory are retained separately; a CCD ID alone is not used to infer inhibitor function",
        "full_construct_alignment": align,
        "construct_differences": construct_differences,
        "nonpoly_scheme": nonpoly_scheme,
    }
    return {"block": block, "source": source, "sequence": sequence, "scheme": scheme_by_chain, "atoms": atoms, "alignment": align}


def chain_review(pdb: str, chain: str, parsed: dict[str, Any]) -> dict[str, Any]:
    source = parsed["source"]
    sequence = parsed["sequence"]
    scheme = parsed["scheme"][chain]
    atoms = parsed["atoms"]
    align = parsed["alignment"]
    receptor_atoms = [atom for atom in atoms if atom["group"] == "ATOM" and atom["auth_chain"] == chain and atom["entity_id"] == "1"]
    # Validate every observed receptor label/author pair against the deposited full scheme.
    for atom in receptor_atoms:
        if atom["label_seq"]:
            label = int(atom["label_seq"])
            require(label in scheme, f"{pdb} {chain}: observed label absent from scheme: {label}")
            scheme_row = scheme[label]
            expected_auth = clean(scheme_row.get("auth_seq_num")) or clean(scheme_row.get("pdb_seq_num"))
            require(atom["auth_seq"] == expected_auth, f"{pdb} {chain}: atom/scheme author mismatch at label {label}: {atom['auth_seq']} != {expected_auth}")
    target_maps = {}
    target_residues = {}
    segment_atoms = []
    mapping_failures = []
    for target_auth in TARGET_NUMBERS:
        target_label = target_auth - 12
        donor_label = align["full_label_map"].get(str(target_label))
        key = str(target_auth)
        failure = None
        donor_auth = ""
        donor_resname = ""
        donor_atoms = []
        nonstandard_excluded = []
        if donor_label is None:
            failure = "full-construct alignment has a donor gap"
            donor_resname = TARGET_SEQ3[target_label - 1]
        else:
            scheme_row = scheme[donor_label]
            donor_auth = clean(scheme_row.get("auth_seq_num")) or clean(scheme_row.get("pdb_seq_num"))
            donor_resname = sequence[donor_label - 1]
            auth_ins = clean(scheme_row.get("pdb_ins_code"))
            for atom in receptor_atoms:
                if atom["auth_seq"] == donor_auth and atom["ins_code"] == auth_ins:
                    if atom["resname"] in HEAVY and atom["atom"] in HEAVY[atom["resname"]] and atom["element"] not in ("H", "D"):
                        donor_atoms.append(atom)
                    else:
                        nonstandard_excluded.append(public_atom(atom))
        target_resname = TARGET_SEQ3[target_label - 1]
        identity_match = donor_label is not None and donor_resname == target_resname and (not donor_atoms or all(atom["resname"] == donor_resname for atom in donor_atoms))
        if donor_label is not None and donor_resname != target_resname:
            failure = "aligned donor residue identity differs from target"
        target_maps[key] = {
            "target_pdb_id": "7D5B", "target_auth_seq": str(target_auth), "target_label_seq": target_label,
            "target_residue_identity": target_resname,
            "donor_pdb_id": pdb, "donor_auth_chain": chain,
            "donor_label_seq": donor_label, "donor_auth_seq": donor_auth or None,
            "donor_auth_ins_code": clean(scheme[donor_label].get("pdb_ins_code")) if donor_label is not None else None,
            "donor_residue_identity_from_entity_and_scheme": donor_resname,
            "residue_identity_match": identity_match,
            "mapping_failure": failure,
        }
        if failure:
            mapping_failures.append({"target_auth_seq": target_auth, "failure": failure})
        record = empty_residue_record(donor_resname) if not donor_atoms else residue_record(donor_atoms, donor_resname)
        record.update({
            "target_auth_seq": str(target_auth), "target_label_seq": target_label,
            "target_residue_identity": target_resname, "donor_label_seq": donor_label,
            "donor_auth_seq": donor_auth or None, "donor_residue_identity": donor_resname,
            "residue_identity_match": identity_match,
            "nonstandard_or_hydrogen_atom_records_excluded": nonstandard_excluded,
        })
        target_residues[key] = record
        if target_auth in SEGMENT_NUMBERS:
            segment_atoms.extend(donor_atoms)
    # Immediate flanks are part of target_residues; calculate only same-state distances.
    flanks = {}
    for flank_auth in (175, 183):
        key = str(flank_auth)
        flank_record = target_residues[key]
        flank_atoms = [atom for atom in segment_atoms if False]  # explicit empty typed list
        donor_auth = target_maps[key]["donor_auth_seq"]
        if donor_auth is not None:
            flank_atoms = [atom for atom in receptor_atoms if atom["auth_seq"] == donor_auth and atom["resname"] in HEAVY and atom["atom"] in HEAVY[atom["resname"]] and atom["element"] not in ("H", "D")]
        flanks[key] = {
            "mapping": target_maps[key],
            "coverage": flank_record,
            "segment_distances_and_contacts": flank_distances(segment_atoms, flank_atoms),
        }
    positive_segment = [number for number in SEGMENT_NUMBERS if target_residues[str(number)]["positive_occupancy_standard_heavy_record_count"] > 0]
    complete_segment = [number for number in SEGMENT_NUMBERS if target_residues[str(number)]["residue_identity_match"] and target_residues[str(number)]["complete_positive_occupancy_states"]]
    complete_primary = [number for number in PRIMARY_NUMBERS if target_residues[str(number)]["residue_identity_match"] and target_residues[str(number)]["complete_positive_occupancy_states"]]
    full_complete = len(complete_segment) == len(SEGMENT_NUMBERS)
    primary_complete = len(complete_primary) == len(PRIMARY_NUMBERS)
    if mapping_failures and any(row["failure"] == "full-construct alignment has a donor gap" for row in mapping_failures):
        classification = "provenance/mapping_failure"
    elif full_complete:
        classification = "atom_complete_local_candidate_requires_modeling_and_independent_validation"
    elif positive_segment:
        classification = "fragment_only"
    else:
        classification = "no_mapped_coverage"
    chain_nonwater = [row for row in source["nonwater_hetero_inventory"] if row["auth_chain"] == chain]
    chain_waters = [row for row in source["water_inventory"] if row["auth_chain"] == chain]
    coverage_signature = {
        str(number): {
            "identity": target_residues[str(number)]["residue_identity_match"],
            "positive": target_residues[str(number)]["positive_occupancy_standard_heavy_record_count"],
            "complete_states": target_residues[str(number)]["complete_positive_occupancy_states"],
        } for number in SEGMENT_NUMBERS
    }
    return {
        "pdb_id": pdb, "chain": chain, "donor_entity_id": "1",
        "target": {"pdb_id": "7D5B", "entity_id": "1", "auth_chain": "A", "range": "A175-A183"},
        "classification": classification,
        "mapping_failures": mapping_failures,
        "target_residue_mapping": target_maps,
        "target_residues": target_residues,
        "positive_occupancy_segment_residues": positive_segment,
        "atom_complete_segment_residues": complete_segment,
        "atom_complete_primary_G179_T182_residues": complete_primary,
        "full_P176_T182_complete": full_complete,
        "G179_T182_complete": primary_complete,
        "complete_local_candidate_requires_modeling_and_independent_validation": full_complete,
        "complete_donor_coordinates_are_observed_7D5B_coordinates": False,
        "validated_native_like_target_geometry": False,
        "wave13_INTERNAL_CHAIN_GAP_NO_CONSERVATIVE_ENVELOPE_cleared": False,
        "docking_eligible": False,
        "flanks": flanks,
        "chain_nonwater_hetero_inventory": chain_nonwater,
        "chain_water_inventory": chain_waters,
        "chain_nonwater_hetero_ccd_ids": sorted({row["ccd_id"] for row in chain_nonwater}),
        "apo_inhibitor_state": {
            "entry_title_state": source["title_ligand_state"],
            "deposited_receptor_chain_nonwater_hetero_ccd_ids": sorted({row["ccd_id"] for row in chain_nonwater}),
            "chain_has_deposited_66F": any(row["is_66F"] for row in chain_nonwater),
            "interpretation": "title and deposited hetero inventory retained separately; no functional inhibitor inference from CCD ID alone",
        },
        "chain_water_residue_count": len(chain_waters),
        "chain_water_heavy_atom_record_count": sum(row["heavy_atom_record_count"] for row in chain_waters),
        "coverage_asymmetry_signature": coverage_signature,
        "coverage_asymmetry_signature_sha256": sha_bytes(json.dumps(coverage_signature, sort_keys=True, separators=(",", ":")).encode()),
    }


def asymmetry_review(pdb: str, chain_rows: list[dict[str, Any]]) -> dict[str, Any]:
    if len(chain_rows) == 1:
        return {"applicable": False, "reason": "single receptor chain", "pairwise_comparisons": []}
    comparisons = []
    by_chain = {row["chain"]: row for row in chain_rows}
    for left, right in itertools.combinations(sorted(by_chain), 2):
        a, b = by_chain[left], by_chain[right]
        a_hetero = sorted((row["ccd_id"], row["auth_seq"], row["heavy_atom_record_count"]) for row in a["chain_nonwater_hetero_inventory"])
        b_hetero = sorted((row["ccd_id"], row["auth_seq"], row["heavy_atom_record_count"]) for row in b["chain_nonwater_hetero_inventory"])
        coverage_equal = a["coverage_asymmetry_signature_sha256"] == b["coverage_asymmetry_signature_sha256"]
        hetero_equal = a_hetero == b_hetero
        comparisons.append({
            "chains": [left, right],
            "segment_coverage_and_complete_states_identical": coverage_equal,
            "nonwater_hetero_composition_identical": hetero_equal,
            "water_residue_counts": [a["chain_water_residue_count"], b["chain_water_residue_count"]],
            "full_P176_T182_complete": [a["full_P176_T182_complete"], b["full_P176_T182_complete"]],
            "G179_T182_complete": [a["G179_T182_complete"], b["G179_T182_complete"]],
            "asymmetry_present": not coverage_equal or not hetero_equal or a["chain_water_residue_count"] != b["chain_water_residue_count"],
        })
    return {"applicable": True, "pairwise_comparisons": comparisons, "any_asymmetry": any(row["asymmetry_present"] for row in comparisons)}


def write_csv_outputs(chain_rows: list[dict[str, Any]]) -> None:
    with (RESULTS / "chain_coverage.csv").open("w", newline="", encoding="utf-8") as handle:
        fields = ["pdb_id", "chain", "classification", "full_P176_T182_complete", "G179_T182_complete", "positive_occupancy_segment_residues", "atom_complete_segment_residues", "atom_complete_primary_G179_T182_residues", "A175_complete_states", "A183_complete_states", "A175_min_segment_distance_angstrom", "A183_min_segment_distance_angstrom", "nonwater_hetero_ccd_ids", "water_residue_count", "raw_mmcif_sha256"]
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in chain_rows:
            writer.writerow({
                "pdb_id": row["pdb_id"], "chain": row["chain"], "classification": row["classification"],
                "full_P176_T182_complete": row["full_P176_T182_complete"], "G179_T182_complete": row["G179_T182_complete"],
                "positive_occupancy_segment_residues": json.dumps(row["positive_occupancy_segment_residues"]),
                "atom_complete_segment_residues": json.dumps(row["atom_complete_segment_residues"]),
                "atom_complete_primary_G179_T182_residues": json.dumps(row["atom_complete_primary_G179_T182_residues"]),
                "A175_complete_states": json.dumps(row["target_residues"]["175"]["complete_positive_occupancy_states"]),
                "A183_complete_states": json.dumps(row["target_residues"]["183"]["complete_positive_occupancy_states"]),
                "A175_min_segment_distance_angstrom": row["flanks"]["175"]["segment_distances_and_contacts"]["minimum_across_reported_state_pairs_angstrom"],
                "A183_min_segment_distance_angstrom": row["flanks"]["183"]["segment_distances_and_contacts"]["minimum_across_reported_state_pairs_angstrom"],
                "nonwater_hetero_ccd_ids": json.dumps(row["chain_nonwater_hetero_ccd_ids"]),
                "water_residue_count": row["chain_water_residue_count"],
                "raw_mmcif_sha256": row["raw_mmcif_sha256"],
            })
    with (RESULTS / "target_residue_coverage.csv").open("w", newline="", encoding="utf-8") as handle:
        fields = ["pdb_id", "chain", "target_auth_seq", "target_label_seq", "target_identity", "donor_label_seq", "donor_auth_seq", "donor_identity", "identity_match", "required_heavy_count", "deposited_heavy_record_count", "positive_heavy_record_count", "observed_required_counts_by_separate_state", "complete_states", "strict_complete_altlocs", "occupancies_by_state", "B_min_all", "B_max_all", "atoms_B_ge_80"]
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in chain_rows:
            for number in TARGET_NUMBERS:
                residue = row["target_residues"][str(number)]
                mapping = row["target_residue_mapping"][str(number)]
                states = residue["per_separate_state_completeness"]
                writer.writerow({
                    "pdb_id": row["pdb_id"], "chain": row["chain"], "target_auth_seq": number,
                    "target_label_seq": mapping["target_label_seq"], "target_identity": mapping["target_residue_identity"],
                    "donor_label_seq": mapping["donor_label_seq"], "donor_auth_seq": mapping["donor_auth_seq"],
                    "donor_identity": residue["deposited_identity"], "identity_match": residue["residue_identity_match"],
                    "required_heavy_count": residue["required_standard_heavy_atom_count"],
                    "deposited_heavy_record_count": residue["deposited_standard_heavy_record_count"],
                    "positive_heavy_record_count": residue["positive_occupancy_standard_heavy_record_count"],
                    "observed_required_counts_by_separate_state": json.dumps({state: f"{value['observed_standard_heavy_atom_count']}/{value['required_standard_heavy_atom_count']}" for state, value in states.items()}),
                    "complete_states": json.dumps(residue["complete_positive_occupancy_states"]),
                    "strict_complete_altlocs": json.dumps(residue["complete_strict_altloc_states"]),
                    "occupancies_by_state": json.dumps({state: value["occupancies_exact_all_records"] for state, value in states.items()}),
                    "B_min_all": residue["B_factor_min_all_records"], "B_max_all": residue["B_factor_max_all_records"],
                    "atoms_B_ge_80": residue["atoms_B_ge_80_all_records"],
                })


def main() -> int:
    started = utc()
    retrieval_ledger = json.loads((RESULTS / "source_retrieval.json").read_text(encoding="utf-8"))
    require(retrieval_ledger["successful_count"] == len(PDBS) and not retrieval_ledger["failures"], "not all exact raw sources retrieved")
    retrieval_by_pdb = {row["pdb_id"]: row for row in retrieval_ledger["records"]}
    require(tuple(retrieval_by_pdb) == PDBS, "source scope/order drift")
    require(len(TARGET_ONE_LETTER) == 386 and sha_bytes(TARGET_ONE_LETTER.encode()) == TARGET_METADATA["sequence_sha256"], "target sequence/hash drift")
    require("".join(TARGET_ONE_LETTER[162:171]) == "LPVAGSGTN", "target A175-A183 frame drift")
    require("".join(TARGET_ONE_LETTER[163:170]) == "PVAGSGT", "target P176-T182 frame drift")
    require("".join(TARGET_ONE_LETTER[166:170]) == "GSGT", "target G179-T182 frame drift")
    sources = []
    mappings = []
    chains = []
    inventories = []
    failures = []
    for pdb in PDBS:
        try:
            parsed = parse_entry(pdb, retrieval_by_pdb[pdb])
            source = parsed["source"]
            source["current_revision_metadata_status"] = "parsed from current raw _pdbx_audit_revision_history; final ordinal treated as current"
            sources.append(source)
            chain_maps = {}
            for chain in CHAINS[pdb]:
                try:
                    row = chain_review(pdb, chain, parsed)
                    row["raw_mmcif_sha256"] = source["download"]["raw_mmcif_sha256"]
                    chains.append(row)
                    chain_maps[chain] = row["target_residue_mapping"]
                except Exception as exc:
                    failure = {"pdb_id": pdb, "chain": chain, "stage": "chain_mapping_or_coordinate_review", "error": str(exc)}
                    failures.append(failure)
                    chains.append({
                        "pdb_id": pdb, "chain": chain, "classification": "provenance/mapping_failure",
                        "mapping_failures": [failure], "full_P176_T182_complete": False, "G179_T182_complete": False,
                        "docking_eligible": False, "raw_mmcif_sha256": source["download"]["raw_mmcif_sha256"],
                    })
                    raise
            mappings.append({
                "pdb_id": pdb, "target": TARGET_METADATA,
                "donor_entity_id": "1", "donor_sequence_length": source["entity_sequence_length"],
                "donor_sequence_sha256": source["entity_sequence_sha256"],
                "full_construct_alignment": parsed["alignment"],
                "explicit_chain_residue_mappings": chain_maps,
                "author_number_uniprot_number_or_motif_alone_admissible": False,
            })
            entry_chains = [row for row in chains if row["pdb_id"] == pdb]
            inventories.append({
                "pdb_id": pdb, "title": source["title"],
                "entry_title_state": source["title"],
                "entity_pdbx_mutation": source["entity_pdbx_mutation"],
                "struct_ref_seq_dif": source["struct_ref_seq_dif"],
                "construct_differences_from_full_alignment": source["construct_differences"],
                "polymer_inventory_helpers": source["polymer_inventory"],
                "nonwater_hetero_inventory": source["nonwater_hetero_inventory"],
                "water_inventory": source["water_inventory"],
                "66F_present": source["66F_present"],
                "chain_asymmetry": asymmetry_review(pdb, entry_chains),
            })
        except Exception as exc:
            failures.append({"pdb_id": pdb, "stage": "entry_parse_or_review", "error": str(exc)})
            # Fail closed: do not substitute another source or continue with partial claims for this entry.
    if failures:
        write_json(RESULTS / "analysis_failures.json", {"failures": failures})
    require(len(chains) == 20, f"expected exactly 20 chains, got {len(chains)}")
    if failures:
        raise ValueError(f"analysis failed closed with {len(failures)} failure(s); see analysis_failures.json")
    write_csv_outputs(chains)
    candidates = [{"pdb_id": row["pdb_id"], "chain": row["chain"]} for row in chains if row["full_P176_T182_complete"]]
    primary_candidates = [{"pdb_id": row["pdb_id"], "chain": row["chain"]} for row in chains if row["G179_T182_complete"]]
    generated = utc()
    provenance = {
        "schema": "bace2-new-donor-survey/provenance/1", "generated_at_utc": generated,
        "target_reference": TARGET_METADATA,
        "scope": {"pdb_ids": list(PDBS), "chains": {pdb: list(value) for pdb, value in CHAINS.items()}, "entry_count": 11, "chain_count": 20, "additional_entries_inspected": []},
        "source_acquisition": retrieval_ledger,
        "sources": sources,
        "failures": failures,
        "no_source_or_revision_substitution": True,
        "gemmi_version": gemmi.__version__,
    }
    mapping_document = {
        "schema": "bace2-new-donor-survey/full-construct-mappings/1",
        "target_frame": {
            "7D5B_entity_1_chain_A_author_range": "A175-A183", "label_range": "163-171", "sequence": "LPVAGSGTN",
            "P176_T182": {"label_range": "164-170", "sequence": "PVAGSGT"},
            "G179_T182": {"label_range": "167-170", "sequence": "GSGT"},
            "flanks": ["A175/L163", "A183/N171"],
        },
        "policy": "Full entity-1 construct Needleman-Wunsch (2/-1/-2), deterministic D>U>L ties, plus per-chain pdbx_poly_seq_scheme author/label mapping and atom/scheme identity checks. Neither author numbers, UniProt numbers nor motifs alone are admissible.",
        "mappings": mappings, "failures": failures,
    }
    ledger = {
        "schema": "bace2-new-donor-survey/read-only-raw-mmcif-ledger/1",
        "generated_at_utc": generated, "started_at_utc": started,
        "status": "READ_ONLY_CURRENT_REVISION_RAW_MMCIF_REVIEW_COMPLETE" if not failures else "PROVENANCE_OR_MAPPING_FAILURE",
        "completeness_policy": "model 1; standard amino-acid heavy atoms only; H/D excluded; zero occupancy unobserved; each altloc retained separately; shared blank atoms are inherited individually into one nonblank state only when not overridden, never A+B union; no coordinate averaging or occupancy promotion",
        "B_factor_policy": "exact per-atom B factors retained; atoms_B_ge_80 reported as context, never a completeness or promotion cutoff",
        "classification_policy": "atom-complete candidate requires every P176-T182 residue to have target-matching identity and a complete positive-occupancy separately tracked state; G179-T182 reported independently; no pooled altloc/global-conformer inference",
        "target_reference": TARGET_METADATA,
        "source_provenance_path": str(RESULTS / "source_provenance.json"),
        "full_construct_mappings_path": str(RESULTS / "full_construct_mappings.json"),
        "chain_coverage": chains,
        "entry_inventory_and_asymmetry": inventories,
        "atom_complete_local_candidates": candidates,
        "G179_T182_complete_chains": primary_candidates,
        "claim_boundaries": {
            "complete_donor_coordinates_are_observed_7D5B_coordinates": False,
            "validated_native_like_target_geometry": False,
            "wave13_INTERNAL_CHAIN_GAP_NO_CONSERVATIVE_ENVELOPE_cleared": False,
            "wave13_blockers_total": 19, "wave13_blockers_remaining": 19,
            "eligible_states": 0, "docking_runs": 0,
            "redocking_gates_unchanged": True,
            "models_consumed": 10, "model_cap": 30, "models_remaining": 20,
            "new_models_predictions_refinement_docking_or_coordinate_transfer": 0,
            "biological_or_docking_advancement_claimed": False,
            "repository_files_modified": False, "credentials_or_research_desk_used": False,
        },
        "failures": failures,
    }
    write_json(RESULTS / "source_provenance.json", provenance)
    write_json(RESULTS / "full_construct_mappings.json", mapping_document)
    write_json(RESULTS / "review_ledger.json", ledger)
    summary = {
        "schema": "bace2-new-donor-survey/summary/1", "generated_at_utc": generated,
        "entry_count": len(sources), "chain_count": len(chains),
        "classification_counts": dict(Counter(row["classification"] for row in chains)),
        "atom_complete_local_candidates": candidates, "G179_T182_complete_chains": primary_candidates,
        "failures": failures, "claim_boundaries": ledger["claim_boundaries"],
        "recommended_next_safe_step": "Preserve this read-only ledger. Before any coordinate transfer or promotion, obtain separate authorization for modeling plus independent geometry/native-like validation; do not treat local atom completeness as target-native geometry, blocker clearance, eligible states, or docking readiness.",
        "artifacts": {
            "ledger": str(RESULTS / "review_ledger.json"), "provenance": str(RESULTS / "source_provenance.json"),
            "mappings": str(RESULTS / "full_construct_mappings.json"), "chain_csv": str(RESULTS / "chain_coverage.csv"),
            "residue_csv": str(RESULTS / "target_residue_coverage.csv"), "survey_script": str(ROOT / "scripts" / "survey_bace2_donors.py"),
            "acquisition_script": str(ROOT / "scripts" / "fetch_mmcif.py"),
        },
    }
    write_json(RESULTS / "summary.json", summary)
    write_json(LOGS / "survey_execution.json", {
        "started_at_utc": started, "finished_at_utc": utc(), "command": f"{sys.executable} -B {Path(__file__).resolve()}",
        "gemmi_version": gemmi.__version__, "entries_reviewed": list(PDBS), "chains_reviewed": sum(len(value) for value in CHAINS.values()),
        "raw_sources_modified_after_retrieval": False, "analysis_failures": failures,
        "models_predictions_refinement_docking_coordinates_transferred": 0,
    })
    print(json.dumps({"entries": len(sources), "chains": len(chains), "classifications": summary["classification_counts"], "atom_complete_candidates": candidates, "G179_T182_complete": primary_candidates, "failures": failures}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
