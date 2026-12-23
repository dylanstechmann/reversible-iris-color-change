#!/usr/bin/env python3
"""Generate the additive Wave 13 BACE receptor-state/completeness policy.

The driver reads deposited mmCIF and Wave 11 reference poses, performs no
repair, receptor conversion, conformer generation, docking, or network access,
and writes only the Wave 13 dossier (or an explicitly supplied output folder).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import platform
import re
import shlex
import shutil
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
SOURCE = REPO_ROOT / "analysis" / "bace-pair-readiness-run-2026-12-15"
WAVE12 = REPO_ROOT / "analysis" / "bace-verubecestat-redocking-run-2026-12-15"
OUT = REPO_ROOT / "analysis" / "bace-receptor-state-policy-run-2026-12-16"
BASE_COMMIT = "71ca972edd1c32fd481220ed0257ea4cda2775c2"
BRANCH = "wave13-receptor-state-policy-2026-12-16"  # SECRETS-GUARD-IGNORE: public wave branch label
WAVE12_MANIFEST_SHA256 = "ef25a2e74e7dac05171238c937fed3a48974d38d7a33beaf114fa4b136ce21b0"
DIAGNOSTIC_LOG_SHA256 = "b531cc84c91bd231f47dfee9dc6d56934b352a773da9c8a52ac1573b7c737521"
SEEDS = [20261215, 20261216, 20261217, 20261218]
TARGETS = {
    "7D2V": {
        "target": "BACE1", "entity": "4", "ligand_resseq": "506", "asps": [32, 228],
        "loop": list(range(9, 17)), "flap": list(range(67, 78)),
        "raw_sha256": "2ae0b06b2f2f787eb5e6e1c1daea7b858e239c47c68c5179e345d6b17ae9735c",
        "pose_sha256": "ff026450faa07cba75e3541347a2061e70ca757ec009939c1e5ed33dee3dc946",
        "coordinate_sha256": "ccb76b72647a403120a8f5ed3266d7599ad3588bdbeef8da36557e7848cdbd88",
        "partial_atoms": 52, "partial_residues": 15, "whole_residues": 37,
        "blocking_partial": 3, "waters": 231, "displaced_waters": 9,
    },
    "7D5B": {
        "target": "BACE2", "entity": "3", "ligand_resseq": "401", "asps": [48, 241],
        "loop": list(range(25, 33)), "flap": list(range(83, 94)),
        "raw_sha256": "0e65b557e095a3b19adcee48d97f87897c329ea953090bcba555d30331098f6f",
        "pose_sha256": "43670fc866441d40e64bc415c68ebfb4837d641dedd8c2b23652b537115dc037",
        "coordinate_sha256": "448c9e6ab823bd38d022e1440ad9656b7440a7fabc712bb4e00d3c314ef1a4e0",
        "partial_atoms": 55, "partial_residues": 18, "whole_residues": 17,
        "blocking_partial": 8, "waters": 355, "displaced_waters": 12,
    },
}
EXPECTED_INTERNAL_GAPS = {
    "7D2V": [(157, 168)],
    "7D5B": [(176, 182), (286, 287), (323, 329)],
}
EXPECTED_ALTLOC_RESIDUES = [
    ("GLU", "33"), ("ILE", "36"), ("GLN", "44"), ("VAL", "101"),
    ("SER", "110"), ("ILE", "134"), ("THR", "141"), ("SER", "148"),
    ("THR", "158"), ("MET", "168"), ("THR", "245"), ("SER", "265"),
    ("ARG", "307"), ("GLN", "320"), ("GLU", "373"),
]
PARTIAL_WATER_IDS = ["501", "636", "684", "702", "756", "779", "798", "800", "801", "807", "821", "850", "854"]
DISPLACED_WATER_IDS = ["502", "534", "560", "571", "579", "580", "587", "648", "658", "727", "793", "797"]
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
CITATIONS = [
    {"method": "wwPDB mmCIF alternate-location dictionary", "locator": "https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_atom_site.label_alt_id.html", "use": "alternate-location identity; not a global-conformer assignment"},
    {"method": "wwPDB mmCIF occupancy dictionary", "locator": "https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_atom_site.occupancy.html", "use": "deposited occupancy is preserved, never normalized or promoted"},
    {"method": "qFit 3", "locator": "https://doi.org/10.1002/pro.4001", "use": "multiconformer modeling context, not validation of these states"},
    {"method": "correlated multiconformer discussion", "locator": "https://elifesciences.org/articles/90606", "use": "local alternatives do not establish global all-A/all-B conformers"},
    {"method": "PDB2PQR examples and repair limitations", "locator": "https://pdb2pqr.readthedocs.io/en/latest/using/examples.html", "use": "diagnostic repair/debumping limitations"},
    {"method": "PDB2PQR algorithms", "locator": "https://pdb2pqr.readthedocs.io/en/latest/using/algorithms.html", "use": "rebuilt atoms are synthetic diagnostics, not deposited native coordinates"},
    {"method": "MODELLER missing-residue guidance", "locator": "https://salilab.org/modeller/manual/node17.html", "use": "any future modeling needs separate templates and uncertainty states"},
    {"method": "Fiser, Do and Sali", "locator": "https://doi.org/10.1110/ps.9.9.1753", "use": "loop/modeling uncertainty context"},
    {"method": "Roberts and Mancera", "locator": "https://doi.org/10.1021/ci700285e", "use": "receptor-flexibility and docking limitations"},
    {"method": "DockRMSD", "locator": "https://doi.org/10.1186/s13321-019-0362-7", "use": "future exact-mapped symmetry-aware heavy-atom RMSD only"},
    {"method": "PoseBusters", "locator": "https://doi.org/10.1039/D3SC04185A", "use": "future geometry/plausibility checks, not a state endorsement"},
    {"method": "MolProbity", "locator": "https://doi.org/10.1002/pro.3330", "use": "future geometry/clash checks, not a state endorsement"},
]


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sha_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def meta(path: Path) -> dict[str, Any]:
    return {"bytes": path.stat().st_size, "sha256": sha(path)}


def write_bytes(path: Path, data: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)


def write_json(path: Path, payload: Any) -> None:
    write_bytes(path, (json.dumps(payload, indent=2, allow_nan=False) + "\n").encode())


def load_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def rel(path: Path, out: Path) -> str:
    return path.relative_to(out).as_posix()


def loop_rows(text: str, category: str) -> list[dict[str, str]]:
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
        rows = []
        while cursor < len(lines) and lines[cursor].strip() and not lines[cursor].startswith(("_", "#", "loop_")):
            values = shlex.split(lines[cursor], posix=True)
            require(len(values) == len(columns), f"malformed mmCIF {category}")
            rows.append({column.split(".", 1)[1]: value for column, value in zip(columns, values)})
            cursor += 1
        return rows
    return []


def clean(value: str | None) -> str:
    return "" if value in {None, "", ".", "?"} else value


def atom_record(row: dict[str, str]) -> dict[str, Any]:
    return {
        "chain": row["auth_asym_id"], "resname": row["auth_comp_id"],
        "resseq": row["auth_seq_id"], "inscode": clean(row.get("PDB_ins_code")),
        "atom": row["auth_atom_id"], "element": row["type_symbol"].upper(),
        "altloc": clean(row.get("label_alt_id")), "occupancy": float(row["occupancy"]),
        "xyz": [float(row["Cartn_x"]), float(row["Cartn_y"]), float(row["Cartn_z"])],
        "entity_id": row.get("label_entity_id", ""), "group": row.get("group_PDB", ""),
    }


def atom_key(atom: dict[str, Any]) -> dict[str, Any]:
    return {key: atom[key] for key in ["chain", "resname", "resseq", "inscode", "atom", "altloc"]}


def residue_key(atom: dict[str, Any]) -> str:
    return f"{atom['chain']}:{atom['resname']}:{atom['resseq']}"


def water_key(atom: dict[str, Any]) -> str:
    return f"{atom['chain']}:HOH:{atom['resseq']}:{atom['atom']}:{atom['altloc'] or 'blank'}"


def distance(left: list[float], right: list[float]) -> float:
    return math.sqrt(sum((a - b) ** 2 for a, b in zip(left, right)))


def centroid(atoms: list[dict[str, Any]]) -> list[float]:
    return [sum(atom["xyz"][axis] for atom in atoms) / len(atoms) for axis in range(3)]


def coordinate_digest(atoms: list[dict[str, Any]]) -> str:
    canonical = [{"atom": atom["atom"], "element": atom["element"], "xyz": atom["xyz"]} for atom in atoms]
    return sha_bytes(json.dumps(sorted(canonical, key=lambda item: item["atom"]), separators=(",", ":")).encode())


def source_data(pdb: str) -> tuple[list[dict[str, Any]], list[dict[str, str]], list[dict[str, str]]]:
    path = SOURCE / "raw" / "structures" / f"{pdb}.cif"
    require(sha(path) == TARGETS[pdb]["raw_sha256"], f"{pdb}: raw mmCIF hash drift")
    text = path.read_text(encoding="utf-8")
    atoms = [atom_record(row) for row in loop_rows(text, "atom_site") if row.get("pdbx_PDB_model_num", "1") == "1"]
    missing_residues = [row for row in loop_rows(text, "pdbx_unobs_or_zero_occ_residues") if row.get("PDB_model_num", "1") == "1"]
    missing_atoms = [row for row in loop_rows(text, "pdbx_unobs_or_zero_occ_atoms") if row.get("PDB_model_num", "1") == "1"]
    require(not any(atom["chain"] == "A" and atom["resname"] in HEAVY and atom["inscode"] for atom in atoms), f"{pdb}: insertion-code policy requires explicit review")
    return atoms, missing_residues, missing_atoms


def native_ligand(atoms: list[dict[str, Any]], pdb: str) -> list[dict[str, Any]]:
    spec = TARGETS[pdb]
    ligand = [atom for atom in atoms if atom["chain"] == "A" and atom["resname"] == "66F" and atom["resseq"] == spec["ligand_resseq"] and atom["entity_id"] == spec["entity"] and atom["group"] == "HETATM"]
    require(len(ligand) == 28 and not any(atom["altloc"] for atom in ligand) and all(atom["occupancy"] == 1.0 for atom in ligand), f"{pdb}: native ligand identity/occupancy drift")
    require(coordinate_digest(ligand) == spec["coordinate_sha256"], f"{pdb}: native coordinate drift")
    pose_path = SOURCE / "reference-poses" / f"{pdb}_66F.sdf"
    require(sha(pose_path) == spec["pose_sha256"], f"{pdb}: reference pose hash drift")
    lines = pose_path.read_text(encoding="utf-8").splitlines()
    count = int(lines[3][0:3])
    require(count == 28, f"{pdb}: reference pose atom count drift")
    pose_xyz = [[float(lines[4 + index][0:10]), float(lines[4 + index][10:20]), float(lines[4 + index][20:30])] for index in range(count)]
    for index, atom in enumerate(ligand):
        require(distance(pose_xyz[index], atom["xyz"]) < 1e-9, f"{pdb}: reference pose/frame substitution")
    return ligand


def polymer_atoms(atoms: list[dict[str, Any]], chain: str = "A") -> list[dict[str, Any]]:
    return [atom for atom in atoms if atom["chain"] == chain and atom["resname"] in HEAVY and atom["group"] == "ATOM"]


def state_atoms(atoms: list[dict[str, Any]], state: str | None) -> list[dict[str, Any]]:
    return [atom for atom in polymer_atoms(atoms) if atom["occupancy"] > 0 and (state is None and not atom["altloc"] or state is not None and atom["altloc"] in {"", state})]


def candidate_atoms(atoms: list[dict[str, Any]], ile_state: str, thr_state: str) -> list[dict[str, Any]]:
    selected = []
    for atom in polymer_atoms(atoms):
        if atom["occupancy"] <= 0:
            continue
        local = (atom["resname"], atom["resseq"]) in {("ILE", "134"), ("THR", "245")}
        if not atom["altloc"]:
            selected.append(atom)
        elif local and atom["altloc"] == (ile_state if atom["resseq"] == "134" else thr_state):
            selected.append(atom)
    return selected


def contact_pairs(selected: list[dict[str, Any]], ligand: list[dict[str, Any]]) -> list[dict[str, Any]]:
    pairs = []
    for receptor in selected:
        if receptor["element"] == "H":
            continue
        for ligand_atom in ligand:
            measured = distance(receptor["xyz"], ligand_atom["xyz"])
            if measured <= 4.5:
                pairs.append({"receptor": atom_key(receptor), "ligand_atom": ligand_atom["atom"], "distance_angstrom": measured})
    return sorted(pairs, key=lambda pair: (int(pair["receptor"]["resseq"]), pair["receptor"]["atom"], pair["receptor"]["altloc"], pair["ligand_atom"]))


def inside_box(atom: dict[str, Any], center: list[float]) -> bool:
    return all(abs(atom["xyz"][axis] - center[axis]) <= 13.0 for axis in range(3))


def observed_metrics(residue: list[dict[str, Any]], ligand: list[dict[str, Any]], center: list[float]) -> dict[str, Any]:
    observed = [atom for atom in residue if atom["occupancy"] > 0 and atom["element"] != "H"]
    ca = next((atom for atom in observed if atom["atom"] == "CA"), None)
    return {
        "metric_scope": "observed deposited coordinates only; missing atoms have no direct distances",
        "observed_heavy_atom_count": len(observed),
        "observed_min_heavy_to_native_angstrom": min((distance(atom["xyz"], ligand_atom["xyz"]) for atom in observed for ligand_atom in ligand), default=None),
        "observed_CA_to_native_centroid_angstrom": distance(ca["xyz"], centroid(ligand)) if ca else None,
        "observed_atoms_in_26A_control_box": [atom_key(atom) for atom in observed if inside_box(atom, center)],
    }


def partial_inventory(atoms: list[dict[str, Any]], pdb: str) -> list[dict[str, Any]]:
    spec = TARGETS[pdb]
    ligand = native_ligand(atoms, pdb)
    center = centroid(ligand)
    contacts = {state: contact_pairs(state_atoms(atoms, state), ligand) for state in (["A", "B"] if pdb == "7D5B" else [None])}
    rows = []
    polymer = polymer_atoms(atoms)
    observed_numbers = {int(atom["resseq"]) for atom in polymer if atom["occupancy"] > 0}
    first_observed, last_observed = min(observed_numbers), max(observed_numbers)
    residues = sorted({(atom["resname"], atom["resseq"]) for atom in polymer}, key=lambda key: int(key[1]))
    for resname, resseq in residues:
        residue = [atom for atom in polymer_atoms(atoms) if atom["resname"] == resname and atom["resseq"] == resseq]
        observed = {atom["atom"] for atom in residue if atom["occupancy"] > 0 and atom["element"] != "H"}
        missing = sorted(HEAVY[resname] - observed)
        if not missing:
            continue
        number = int(resseq)
        contact_count = sum(1 for pairs in contacts.values() for pair in pairs if pair["receptor"]["resname"] == resname and pair["receptor"]["resseq"] == resseq)
        metrics = observed_metrics(residue, ligand, center)
        regions = []
        if number in spec["asps"]:
            regions.append("catalytic")
        if number in spec["loop"]:
            regions.append("10s_loop")
        if number in spec["flap"]:
            regions.append("flap")
        if contact_count:
            regions.append("native_contact")
        if metrics["observed_min_heavy_to_native_angstrom"] is not None and metrics["observed_min_heavy_to_native_angstrom"] <= 8.0:
            regions.append("pocket_observed_8A")
        if metrics["observed_atoms_in_26A_control_box"]:
            regions.append("control_box")
        terminal = "n_terminal_expression_tag" if number == first_observed else "c_terminal_tail" if number == last_observed else "internal_or_nonterminal"
        if not observed:
            regions = ["whole_observed_record_zero_positive_occupancy", "control_box_undetermined"]
        elif not regions:
            regions = ["control_region_outside_box"]
        blocking = not observed or any(region in {"catalytic", "10s_loop", "flap", "native_contact", "pocket_observed_8A", "control_box"} for region in regions)
        rows.append({
            "chain": "A", "resname": resname, "resseq": resseq,
            "residue_id": f"A:{resname}:{resseq}", "terminal_classification": terminal,
            "expected_heavy_atom_count": len(HEAVY[resname]),
            "observed_atom_keys": sorted([atom_key(atom) for atom in residue if atom["occupancy"] > 0 and atom["element"] != "H"], key=lambda key: (key["atom"], key["altloc"])),
            "zero_occupancy_atom_keys": sorted([atom_key(atom) for atom in residue if atom["occupancy"] <= 0 and atom["element"] != "H"], key=lambda key: (key["atom"], key["altloc"])),
            "missing_heavy_atoms": missing,
            "deposited_unobserved_atom_ids": [f"A:{resname}:{resseq}:{name}:deposited-unobserved" for name in missing],
            "regions": regions, "native_contact_pair_count_any_state": contact_count,
            **metrics, "blocking_under_no_modeled_repair": blocking,
            "policy_effect": "blocking_control_region_partial_residue" if blocking else "inventoried_outside_control_regions_not_repaired_or_promoted",
        })
    return rows


def flank_record(residue: list[dict[str, Any]], ligand: list[dict[str, Any]], center: list[float]) -> dict[str, Any] | None:
    if not residue:
        return None
    identity = residue_key(residue[0])
    metrics = observed_metrics(residue, ligand, center)
    ca = next((atom for atom in residue if atom["atom"] == "CA" and atom["occupancy"] > 0), None)
    return {"residue_id": identity, "observed_CA_xyz_angstrom": ca["xyz"] if ca else None, **metrics}


def gap_inventory(atoms: list[dict[str, Any]], missing_rows: list[dict[str, str]], pdb: str) -> list[dict[str, Any]]:
    ligand = native_ligand(atoms, pdb)
    center = centroid(ligand)
    polymer = polymer_atoms(atoms)
    observed_numbers = {int(atom["resseq"]) for atom in polymer if atom["occupancy"] > 0}
    first_observed, last_observed = min(observed_numbers), max(observed_numbers)
    selected = sorted({(row["auth_comp_id"], int(row["auth_seq_id"])) for row in missing_rows if row.get("auth_asym_id") == "A" and row.get("polymer_flag") == "Y"}, key=lambda key: key[1])
    groups: list[list[tuple[str, int]]] = []
    for item in selected:
        if not groups or item[1] != groups[-1][-1][1] + 1:
            groups.append([item])
        else:
            groups[-1].append(item)
    result = []
    for group in groups:
        start, end = group[0][1], group[-1][1]
        classification = "n_terminal_expression_tail" if end < first_observed else "c_terminal_tail" if start > last_observed else "internal_chain_gap"
        before_number = max((number for number in {int(atom["resseq"]) for atom in polymer} if number < start), default=None)
        after_number = min((number for number in {int(atom["resseq"]) for atom in polymer} if number > end), default=None)
        before = [atom for atom in polymer if int(atom["resseq"]) == before_number] if before_number is not None else []
        after = [atom for atom in polymer if int(atom["resseq"]) == after_number] if after_number is not None else []
        left, right = flank_record(before, ligand, center), flank_record(after, ligand, center)
        left_ca = left["observed_CA_xyz_angstrom"] if left else None
        right_ca = right["observed_CA_xyz_angstrom"] if right else None
        result.append({
            "chain": "A", "start": start, "end": end, "range": f"A{start}-{end}",
            "classification": classification, "residue_count": len(group),
            "unobserved_residues": [f"A:{resname}:{number}" for resname, number in group],
            "observed_flanks": {"before": left, "after": right, "flank_CA_distance_angstrom": distance(left_ca, right_ca) if left_ca and right_ca else None},
            "missing_coordinate_distance_policy": "no direct distances for unobserved residues; flank/CA metrics are observed-coordinate labels only",
            "conservative_segment_envelope_box_analysis": "not_available_missing_coordinates_have_no_deposited_envelope",
            "segment_envelope_sensitivity_control": "absent",
            "box_clearance_established": False,
            "blocking_under_no_modeled_repair": classification == "internal_chain_gap",
            "policy_effect": "internal_gap_blocks_until_conservative_envelope_and_sensitivity_control" if classification == "internal_chain_gap" else "terminal_tail_separately_classified_not_an_internal_gap_blocker",
        })
    require([(row["start"], row["end"]) for row in result if row["classification"] == "internal_chain_gap"] == EXPECTED_INTERNAL_GAPS[pdb], f"{pdb}: internal gap identity drift")
    return result


def xaperone_audit(atoms: list[dict[str, Any]], missing_residues: list[dict[str, str]], missing_atoms: list[dict[str, str]]) -> dict[str, Any]:
    residues = sorted({f"D:{row['auth_comp_id']}:{row['auth_seq_id']}" for row in missing_residues if row.get("auth_asym_id") == "D" and row.get("polymer_flag") == "Y"})
    partial = sorted({f"D:{row['auth_comp_id']}:{row['auth_seq_id']}:{row['auth_atom_id']}" for row in missing_atoms if row.get("auth_asym_id") == "D" and row.get("polymer_flag") == "Y"})
    waters = sorted({water_key(atom) for atom in atoms if atom["chain"] == "D" and atom["resname"] == "HOH" and atom["atom"] == "O"})
    polymer_residues = sorted({residue_key(atom) for atom in polymer_atoms(atoms, "D")})
    return {
        "present": bool(polymer_residues), "chain": "D" if polymer_residues else None,
        "polymer_residue_count": len(polymer_residues), "wholly_unobserved_residues": residues,
        "deposited_unobserved_partial_atom_ids": partial, "water_count": len(waters),
        "target_only_preparation_excludes": ["chain D Xaperone polymer and defects", "chain D waters", "66F", "ions and non-water heteroatoms"] if polymer_residues else ["66F", "ions and non-water heteroatoms"],
        "target_chain_A_blocker_count_contribution": 0,
    }


def completeness_audit(atoms: list[dict[str, Any]], missing_residues: list[dict[str, str]], missing_atoms: list[dict[str, str]], pdb: str) -> dict[str, Any]:
    partial = partial_inventory(atoms, pdb)
    gaps = gap_inventory(atoms, missing_residues, pdb)
    raw_partial = sorted({f"A:{row['auth_comp_id']}:{row['auth_seq_id']}:{row['auth_atom_id']}:deposited-unobserved" for row in missing_atoms if row.get("auth_asym_id") == "A" and row.get("polymer_flag") == "Y"})
    derived_partial = sorted({identity for row in partial for identity in row["deposited_unobserved_atom_ids"]})
    require(raw_partial == derived_partial, f"{pdb}: deposited-unobserved atoms differ from coordinate-derived completeness")
    whole = sorted({f"A:{row['auth_comp_id']}:{row['auth_seq_id']}" for row in missing_residues if row.get("auth_asym_id") == "A" and row.get("polymer_flag") == "Y"})
    derived_whole = sorted({identity for gap in gaps for identity in gap["unobserved_residues"]})
    require(whole == derived_whole, f"{pdb}: wholly unobserved residue identity drift")
    spec = TARGETS[pdb]
    require((len(raw_partial), len(partial), len(whole), sum(row["blocking_under_no_modeled_repair"] for row in partial)) == (spec["partial_atoms"], spec["partial_residues"], spec["whole_residues"], spec["blocking_partial"]), f"{pdb}: completeness summary drift")
    return {
        "pdb_id": pdb, "target": spec["target"], "chain": "A",
        "summary": {
            "deposited_unobserved_polymer_heavy_atoms_on_partial_residues": len(raw_partial),
            "partial_residue_count": len(partial), "wholly_unobserved_residue_count": len(whole),
            "blocking_partial_residue_count": sum(row["blocking_under_no_modeled_repair"] for row in partial),
            "internal_gap_count": sum(gap["classification"] == "internal_chain_gap" for gap in gaps),
            "terminal_gap_count": sum(gap["classification"] != "internal_chain_gap" for gap in gaps),
        },
        "partial_residues": partial, "gap_segments": gaps,
        "xaperone_separate_from_target": xaperone_audit(atoms, missing_residues, missing_atoms),
    }


def altloc_audit(atoms: list[dict[str, Any]], pdb: str) -> dict[str, Any]:
    ligand = native_ligand(atoms, pdb)
    center = centroid(ligand)
    polymer = polymer_atoms(atoms)
    state_contacts = {state: contact_pairs([atom for atom in polymer if atom["occupancy"] > 0 and atom["altloc"] in {"", state}], ligand) for state in ["A", "B"]} if pdb == "7D5B" else {}
    residues = sorted({(atom["resname"], atom["resseq"]) for atom in polymer if atom["altloc"]}, key=lambda key: int(key[1]))
    rows = []
    for resname, resseq in residues:
        residue = [atom for atom in polymer if atom["resname"] == resname and atom["resseq"] == resseq]
        alternatives = sorted({atom["altloc"] for atom in residue if atom["altloc"]})
        states = {}
        for state in alternatives:
            selected = [atom for atom in residue if atom["altloc"] == state and atom["element"] != "H"]
            local_pairs = [pair for pair in state_contacts[state] if pair["receptor"]["resname"] == resname and pair["receptor"]["resseq"] == resseq]
            states[state] = {
                "heavy_atom_records": len(selected), "atom_keys": sorted([atom_key(atom) for atom in selected], key=lambda key: key["atom"]),
                "occupancies": sorted({atom["occupancy"] for atom in selected}),
                "complete_expected_heavy_atoms": {atom["atom"] for atom in selected if atom["occupancy"] > 0} == HEAVY[resname],
                "all_occupancies_positive": all(atom["occupancy"] > 0 for atom in selected),
                "native_contact_pairs": local_pairs,
            }
        shared = [atom_key(atom) for atom in residue if not atom["altloc"] and atom["element"] != "H"]
        contact = any(states[state]["native_contact_pairs"] for state in alternatives)
        metrics = observed_metrics(residue, ligand, center)
        rows.append({
            "chain": "A", "resname": resname, "resseq": resseq, "residue_id": f"A:{resname}:{resseq}",
            "altlocs": alternatives, "shared_blank_altloc_heavy_atom_keys": shared,
            "coordinate_processing": "separate_deposited_coordinates_no_averaging",
            "selection_rule": "no_alphabetical_A_promotion_no_occupancy_promotion",
            "global_conformer_inference": "not_inferred_from_matching_altloc_letters",
            "complete_positive_inventory_each_state": all(states[state]["complete_expected_heavy_atoms"] and states[state]["all_occupancies_positive"] for state in alternatives),
            "classification": "native_contact_altloc" if contact else "non_native_contact_altloc_audited_not_irrelevant",
            "observed_atoms_in_26A_control_box": metrics["observed_atoms_in_26A_control_box"],
            "state_admission": "blocked_unresolved_local_geometry_and_global_coherence",
            "altloc_states": states,
        })
    if pdb == "7D5B":
        require([(row["resname"], row["resseq"]) for row in rows] == EXPECTED_ALTLOC_RESIDUES, "7D5B: all-altloc residue identity drift")
        require(all(row["altlocs"] == ["A", "B"] and row["complete_positive_inventory_each_state"] and not row["shared_blank_altloc_heavy_atom_keys"] and all(row["altloc_states"][state]["occupancies"] == [0.5] for state in ["A", "B"]) for row in rows), "7D5B: complete 0.5/0.5 altloc rule drift")
        require(sum(row["altloc_states"]["A"]["heavy_atom_records"] for row in rows) == sum(row["altloc_states"]["B"]["heavy_atom_records"] for row in rows) == 117, "7D5B: 117-record uniform-state inventory drift")
    else:
        require(not rows, "7D2V: unexpected target altlocs")
    return {"pdb_id": pdb, "target": TARGETS[pdb]["target"], "residue_count": len(rows), "heavy_atom_records_per_uniform_state": sum(row["altloc_states"]["A"]["heavy_atom_records"] for row in rows) if rows else 0, "residues": rows}


def native_contacts(atoms: list[dict[str, Any]], pdb: str) -> dict[str, Any]:
    ligand = native_ligand(atoms, pdb)
    states = ["A", "B"] if pdb == "7D5B" else [None]
    inventories = {state or "blank": contact_pairs(state_atoms(atoms, state), ligand) for state in states}
    result = {
        "pdb_id": pdb, "target": TARGETS[pdb]["target"], "coordinate_frame": "deposited PDB frame; no alignment, averaging or coordinate regeneration",
        "native_coordinate_sha256": TARGETS[pdb]["coordinate_sha256"], "contact_cutoff_angstrom": 4.5,
        "state_contact_inventories": inventories,
        "rmsd_contract": {"metric": "same-frame symmetry-aware exact-mapped native heavy-atom RMSD", "maximum_angstrom": 2.0, "alignment_allowed": False, "reference_substitution_allowed": False, "every_seed_must_pass": True, "seeds": SEEDS, "all_required_native_catalytic_contacts_required": True},
    }
    if pdb == "7D5B":
        controls = {}
        for resname, resseq, atom_a, atom_b, ligand_atom in [("ILE", "134", "CD1", "CD1", "C3"), ("THR", "245", "CG2", "OG1", "C20")]:
            state_control = {}
            for state, atom_name in [("A", atom_a), ("B", atom_b)]:
                local = [pair for pair in inventories[state] if pair["receptor"]["resname"] == resname and pair["receptor"]["resseq"] == resseq]
                selected = [pair for pair in local if pair["receptor"]["atom"] == atom_name and pair["ligand_atom"] == ligand_atom]
                state_control[state] = {"contact_pair_count": len(local), "control_atom": atom_name, "control_ligand_atom": ligand_atom, "minimum_control_distance_angstrom": min(pair["distance_angstrom"] for pair in selected)}
            controls[f"{resname}:{resseq}"] = state_control
        require(controls["ILE:134"]["A"]["contact_pair_count"] == 8 and controls["ILE:134"]["B"]["contact_pair_count"] == 1, "ILE134 exact contact count drift")
        require(round(controls["ILE:134"]["A"]["minimum_control_distance_angstrom"], 4) == 3.6606 and round(controls["ILE:134"]["B"]["minimum_control_distance_angstrom"], 4) == 3.7172, "ILE134 exact control minima drift")
        require(controls["THR:245"]["A"]["contact_pair_count"] == controls["THR:245"]["B"]["contact_pair_count"] == 14, "THR245 exact contact count drift")
        require(round(controls["THR:245"]["A"]["minimum_control_distance_angstrom"], 4) == 3.3141 and round(controls["THR:245"]["B"]["minimum_control_distance_angstrom"], 4) == 3.4723, "THR245 exact control minima drift")
        result["exact_contact_controls"] = controls
    return result


def ligand_water_pairs(water: dict[str, Any], ligand: list[dict[str, Any]]) -> list[dict[str, Any]]:
    return sorted([{"ligand_atom": atom["atom"], "distance_angstrom": distance(water["xyz"], atom["xyz"])} for atom in ligand if distance(water["xyz"], atom["xyz"]) <= 4.5], key=lambda pair: (pair["ligand_atom"], pair["distance_angstrom"]))


def water_audit(atoms: list[dict[str, Any]], pdb: str, receptor: list[dict[str, Any]] | None = None) -> dict[str, Any]:
    ligand = native_ligand(atoms, pdb)
    waters = [atom for atom in atoms if atom["chain"] == "A" and atom["resname"] == "HOH" and atom["atom"] == "O"]
    keys = [water_key(atom) for atom in waters]
    require(len(keys) == len(set(keys)), f"{pdb}: duplicate full-key water identities")
    require(not any(atom["altloc"] for atom in waters), f"{pdb}: target water altloc policy drift")
    rows = []
    for water in sorted(waters, key=lambda atom: int(atom["resseq"])):
        identity = water_key(water)
        positive = water["occupancy"] > 0
        full = water["occupancy"] == 1.0
        ligand_pairs = ligand_water_pairs(water, ligand) if positive else []
        minimum = min((distance(water["xyz"], atom["xyz"]) for atom in ligand), default=None) if positive else None
        receptor_pairs = []
        if receptor is not None and positive:
            for atom in receptor:
                if atom["element"] == "H":
                    continue
                measured = distance(water["xyz"], atom["xyz"])
                if measured <= 4.5:
                    receptor_pairs.append({"receptor": atom_key(atom), "distance_angstrom": measured})
        receptor_pairs.sort(key=lambda pair: (int(pair["receptor"]["resseq"]), pair["receptor"]["atom"], pair["receptor"]["altloc"]))
        membership = "excluded_zero_occupancy" if not positive else "excluded_partial_occupancy" if not full else "displaced" if minimum is not None and minimum <= 5.0 else "retained"
        rows.append({
            "water_id": identity, "water_key": atom_key(water), "occupancy": water["occupancy"],
            "occupancy_preserved": True, "native_ligand_min_distance_angstrom": minimum,
            "native_ligand_contacts_4_5A": ligand_pairs,
            "native_ligand_clashes_2_2A": [pair for pair in ligand_pairs if pair["distance_angstrom"] <= 2.2],
            "retention_variant_membership": "retained" if full else "excluded_partial_occupancy" if positive else "excluded_zero_occupancy",
            "displacement_variant_membership": membership,
        })
        if receptor is not None:
            rows[-1]["candidate_receptor_min_distance_angstrom"] = min((pair["distance_angstrom"] for pair in receptor_pairs), default=None)
            rows[-1]["candidate_receptor_contacts_4_5A"] = receptor_pairs
            rows[-1]["candidate_receptor_clashes_2_2A"] = [pair for pair in receptor_pairs if pair["distance_angstrom"] <= 2.2]
    full_rows = [row for row in rows if row["occupancy"] == 1.0]
    partial_rows = [row for row in rows if 0 < row["occupancy"] < 1.0]
    displaced = [row for row in full_rows if row["displacement_variant_membership"] == "displaced"]
    summary = {
        "chain_A_positive_water_count": sum(row["occupancy"] > 0 for row in rows),
        "full_occupancy_count": len(full_rows), "partial_occupancy_count": len(partial_rows),
        "zero_occupancy_count": sum(row["occupancy"] <= 0 for row in rows),
        "full_occupancy_displaced_count": len(displaced), "displacement_cutoff_angstrom": 5.0,
        "clash_cutoff_angstrom": 2.2, "contact_cutoff_angstrom": 4.5,
    }
    variants = {
        "deposited_full_occupancy_water_retention": {"retained_water_ids": [row["water_id"] for row in full_rows], "displaced_water_ids": [], "excluded_partial_occupancy_water_ids": [row["water_id"] for row in partial_rows]},
        "full_occupancy_water_displacement_sensitivity": {"retained_water_ids": [row["water_id"] for row in full_rows if row["displacement_variant_membership"] == "retained"], "displaced_water_ids": [row["water_id"] for row in displaced], "excluded_partial_occupancy_water_ids": [row["water_id"] for row in partial_rows]},
    }
    require(summary["chain_A_positive_water_count"] == TARGETS[pdb]["waters"] and summary["full_occupancy_displaced_count"] == TARGETS[pdb]["displaced_waters"], f"{pdb}: water/displacement count drift")
    if pdb == "7D5B":
        require([row["water_key"]["resseq"] for row in partial_rows] == PARTIAL_WATER_IDS, "7D5B: partial-water identity drift")
        require([row["water_key"]["resseq"] for row in displaced] == DISPLACED_WATER_IDS, "7D5B: full-occupancy displacement identity drift")
        require((summary["full_occupancy_count"], summary["partial_occupancy_count"]) == (342, 13), "7D5B: water occupancy partition drift")
    else:
        require(not partial_rows, "7D2V: unexpected partial waters")
    return {"summary": summary, "variants": variants, "waters": rows}


def diagnostic_repair(atoms: list[dict[str, Any]]) -> dict[str, Any]:
    log = WAVE12 / "provenance" / "7D2V-receptor-pdb2pqr-attempt.log"
    require(sha(log) == DIAGNOSTIC_LOG_SHA256, "Wave 12 PDB2PQR diagnostic log hash drift")
    text = log.read_text(encoding="utf-8")
    added = [{"atom": match.group(1), "resname": match.group(2), "resseq": match.group(3)} for match in re.finditer(r"Added atom (\S+) to residue (\S+) A (\S+) at coordinates", text)]
    require(len(added) == 53, "PDB2PQR diagnostic added-atom count drift")
    synthetic = [row for row in added if row == {"atom": "OXT", "resname": "ASN", "resseq": "385"}]
    require(len(synthetic) == 1, "synthetic ASN385 OXT identity drift")
    structural = [row for row in added if row not in synthetic]
    raw_missing = {f"{row['resname']}:{row['resseq']}:{row['atom']}" for row in structural}
    derived_missing = {f"{row['resname']}:{row['resseq']}:{name}" for row in partial_inventory(atoms, "7D2V") for name in row["missing_heavy_atoms"]}
    require(raw_missing == derived_missing and len(structural) == 52, "PDB2PQR 52 structural repairs differ from raw defects")
    return {
        "schema": "reversible-iris-color-change/bace-receptor-diagnostic-repair/1",
        "wave12_log": "analysis/bace-verubecestat-redocking-run-2026-12-15/provenance/7D2V-receptor-pdb2pqr-attempt.log",
        "wave12_log_sha256": DIAGNOSTIC_LOG_SHA256, "tool": "PDB2PQR 3.8.0 diagnostic only",
        "tool_added_heavy_atom_count": 53, "deposited_unobserved_structural_atom_count": 52,
        "synthetic_terminal_atoms": synthetic, "structural_defect_atoms_separate_from_terminal_oxt": structural,
        "native_coordinates_admitted": False, "accepted_for_docking": False,
        "independent_blocker_count_contribution": 0,
        "boundary": "diagnostic/model-built atoms are not deposited native coordinates and are not counted as an additional structural defect",
    }


def blocker_list(completeness: dict[str, Any], altlocs: dict[str, Any], waters: dict[str, Any]) -> list[dict[str, Any]]:
    blockers = []
    for pdb in TARGETS:
        target = TARGETS[pdb]["target"]
        comp = completeness["targets"][pdb]
        for gap in comp["gap_segments"]:
            if gap["classification"] != "internal_chain_gap":
                continue
            blockers.append({"code": "INTERNAL_CHAIN_GAP_NO_CONSERVATIVE_ENVELOPE", "pdb_id": pdb, "target": target, "chain": "A", "range": gap["range"], "residues": gap["unobserved_residues"], "reason": "internal gap lacks deposited segment coordinates, conservative segment-envelope/box analysis and sensitivity control", "evidence": f"analysis/bace-pair-readiness-run-2026-12-15/raw/structures/{pdb}.cif"})
        for residue in comp["partial_residues"]:
            if not residue["blocking_under_no_modeled_repair"]:
                continue
            blockers.append({"code": "CONTROL_REGION_PARTIAL_HEAVY_ATOMS", "pdb_id": pdb, "target": target, "chain": "A", "residue_id": residue["residue_id"], "missing_heavy_atoms": residue["missing_heavy_atoms"], "regions": residue["regions"], "reason": "observed pocket/flap/10s-loop/native-contact/control-box geometry makes missing deposited atoms preparation-blocking; no model-built repair admitted", "evidence": f"analysis/bace-pair-readiness-run-2026-12-15/raw/structures/{pdb}.cif"})
        if pdb == "7D5B":
            for residue in altlocs["targets"][pdb]["residues"]:
                if residue["classification"] == "native_contact_altloc":
                    blockers.append({"code": "NATIVE_CONTACT_ALTLOC_STATE_UNRESOLVED", "pdb_id": pdb, "target": target, "chain": "A", "residue_id": residue["residue_id"], "altlocs": residue["altlocs"], "reason": "complete 0.5/0.5 A/B states have state-specific native chemistry; no averaging, alphabetical promotion or global-conformer inference", "evidence": "analysis/bace-pair-readiness-run-2026-12-15/raw/structures/7D5B.cif"})
            other = [row["residue_id"] for row in altlocs["targets"][pdb]["residues"] if row["classification"] != "native_contact_altloc"]
            require(len(other) == 13, "13 non-contact altloc identities drift")
            blockers.append({"code": "OTHER_ALTLOC_COHERENCE_UNRESOLVED", "pdb_id": pdb, "target": target, "chain": "A", "residue_ids": other, "reason": "13 additional complete 0.5/0.5 altloc residues are audited, not declared irrelevant; global coherence and state admission remain unresolved", "evidence": "analysis/bace-pair-readiness-run-2026-12-15/raw/structures/7D5B.cif"})
            partial = waters["targets"][pdb]["variants"]["deposited_full_occupancy_water_retention"]["excluded_partial_occupancy_water_ids"]
            blockers.append({"code": "PARTIAL_OCCUPANCY_WATERS_NOT_ADMITTED", "pdb_id": pdb, "target": target, "chain": "A", "water_ids": partial, "reason": "13 occupancy-0.5 waters are excluded by full identity in every candidate variant; occupancy is never rewritten to 1.0", "evidence": "analysis/bace-pair-readiness-run-2026-12-15/raw/structures/7D5B.cif"})
    return blockers


def candidate_record(atoms: list[dict[str, Any]], ile_state: str, thr_state: str, blocker_indices: list[int]) -> dict[str, Any]:
    selected = candidate_atoms(atoms, ile_state, thr_state)
    ligand = native_ligand(atoms, "7D5B")
    state_id = f"7D5B__ILE134-{ile_state}__THR245-{thr_state}"
    return {
        "schema": "reversible-iris-color-change/bace-receptor-candidate-state/1",
        "candidate_state_id": state_id, "pdb_id": "7D5B", "target": "BACE2", "chain": "A",
        "model_scope": "local deposited-altloc computational candidate only; not an observed global conformer or complete admitted receptor",
        "selection": {"ILE:134": ile_state, "THR:245": thr_state, "other_13_altloc_residues": "excluded_unresolved_not_A_promoted", "blank_altloc_polymer_atoms": "preserved", "coordinate_averaging": False},
        "native_coordinate_sha256": TARGETS["7D5B"]["coordinate_sha256"],
        "native_contacts_4_5A": contact_pairs(selected, ligand),
        "water_audit": water_audit(atoms, "7D5B", selected),
        "eligible": False, "eligible_state_count_contribution": 0,
        "blocking_blocker_indices": blocker_indices,
        "no_global_all_A_or_all_B_physical_coherence_claim": True,
        "docking_executable": False, "docking_run_count": 0,
    }


def policy_document() -> dict[str, Any]:
    return {
        "schema": "reversible-iris-color-change/bace-receptor-state-policy/1", "wave": 13, "date": "2026-12-16",
        "status": "PREPARATION_BLOCKED", "docking_executed": False,
        "native_coordinate_contract": "only deposited model-1 chain-A coordinates with positive occupancy are observed; PDB2PQR/MODELLER/model-built atoms and archived alternate structures are not native 66F-frame receptor coordinates",
        "completeness_rules": {
            "expected_heavy_atoms": "standard deposited amino-acid heavy-atom inventory; zero occupancy is unobserved; whole-residue absence yields the full residue inventory",
            "partial_residues": "inventory every chain-A residue; classify catalytic, 10s-loop, flap, native-contact, observed-pocket (8 A), 26 A control-box and outside-box control regions",
            "internal_gaps": "always block without a conservative missing-segment-envelope/box analysis and sensitivity control; distant flanks/contact cutoffs cannot clear a gap",
            "terminal_tails": "N-terminal expression tags/tails and C-terminal tails are separate from internal gaps and remain labeled",
            "metrics": "missing atoms have no direct distances; only observed-atom, observed-CA and observed-flank metrics are reported",
        },
        "altloc_rules": {
            "inventory": "preserve complete separate A/B atom and native-contact inventories plus shared blank-altloc atoms",
            "selection": "never average coordinates, select A alphabetically, promote 0.6/0.4, or infer global conformers from matching altloc letters",
            "local_candidates": "ILE134/THR245 AA/AB/BA/BB are local computational candidates only; the other 13 altloc residues remain audited and unresolved",
            "admission": "no state admitted while native chemistry, geometry or global coherence is unresolved",
        },
        "water_rules": {
            "identity": "chain/resname/resseq/atom/altloc full key; zero occupancy is not observed; occupancy is never rewritten",
            "retention": "retain only full-occupancy chain-A waters; partial waters are explicitly excluded by full ID",
            "displacement": "full-occupancy water O within 5.0 A of native 66F heavy atoms is displaced only in the sensitivity variant; exact IDs are preserved",
            "clashes_contacts": "state-specific observed-coordinate contacts at 4.5 A and clashes at 2.2 A are inventories, not energy or plausibility validation",
            "variants": "retained and displaced are separate sensitivity variants; neither proves transferability; chain-D/Xaperone waters are excluded",
        },
        "unchanged_redocking_gates": {"same_frame_native_heavy_atom_RMSD_max_angstrom": 2.0, "symmetry_aware_exact_mapping": True, "alignment_allowed": False, "reference_pose_substitution_allowed": False, "all_required_native_catalytic_contacts": True, "every_seed": SEEDS, "affinity_score_is_pose_validation": False},
        "future_modeling_if_separately_authorized": {"native_by_default": False, "required": ["atom-level ledger", "template provenance", "multiple uncertainty states", "geometry and clash checks", "unchanged same-frame RMSD/contact/all-seed gates"], "archived_alternate_structures_supply_native_66F_coordinates": False},
        "claim_boundaries": {"structural_policy_defined": True, "docking": False, "pose_recovery": False, "affinity": False, "selectivity": False, "iris_efficacy": False, "safety": False, "reversibility": False, "pharmacokinetics": False, "clinical_readiness": False, "dose_or_regimen": False, "human_or_animal_use_recommendation": False},
        "method_sources": CITATIONS,
        "citation_boundary": "method citations explain controls and limitations; none validates these receptor states",
    }


def report_text(completeness: dict[str, Any], altlocs: dict[str, Any], waters: dict[str, Any], native: dict[str, Any], blockers: list[dict[str, Any]]) -> str:
    c2, c5 = completeness["targets"]["7D2V"]["summary"], completeness["targets"]["7D5B"]["summary"]
    w2, w5 = waters["targets"]["7D2V"]["summary"], waters["targets"]["7D5B"]["summary"]
    controls = native["targets"]["7D5B"]["exact_contact_controls"]
    blocking2 = [row["residue_id"] for row in completeness["targets"]["7D2V"]["partial_residues"] if row["blocking_under_no_modeled_repair"]]
    blocking5 = [row["residue_id"] for row in completeness["targets"]["7D5B"]["partial_residues"] if row["blocking_under_no_modeled_repair"]]
    return f"""# Wave 13 — BACE receptor-state and completeness policy

## Status: PREPARATION_BLOCKED

This additive AI-assisted hobby-research dossier defines structural policy only. **Candidate local states: 4; eligible states: 0; executable planned docking runs: 0; actual docking runs: 0.** No docking engine was invoked. Wave 12 remains historically `80 planned / 0 actual`; no executable 120/200-run matrix is introduced here.

There are **{len(blockers)} exact structural blocker records**. The retained Wave 12 PDB2PQR diagnostic is separate and contributes zero additional independent blockers.

## Raw completeness findings

- **7D2V:** {c2['deposited_unobserved_polymer_heavy_atoms_on_partial_residues']} unobserved polymer heavy atoms across {c2['partial_residue_count']} partially observed chain-A residues; {c2['wholly_unobserved_residue_count']} wholly unobserved chain-A residues. Terminal segments are N-terminal A-22--6 expression tail and C-terminal A386-393; internal A157-168 remains blocking. Control-region partial blockers are {', '.join(blocking2)}. Thus LYS9 and GLN73 are not the only inventoried defects: all 15 residues and 52 atoms are listed in `completeness_inventory.json`.
- **7D5B:** {c5['deposited_unobserved_polymer_heavy_atoms_on_partial_residues']} unobserved polymer heavy atoms across {c5['partial_residue_count']} partially observed chain-A residues; {c5['wholly_unobserved_residue_count']} wholly unobserved chain-A residues. Internal gaps are A176-182, A286-287 and A323-329; C-terminal A398 is separate. Control-region partial blockers are {', '.join(blocking5)}. **LEU126 CD1/CD2 is restored to the blocker inventory.** GLU122 CD/OE1/OE2 and LYS130 NZ are blocking from observed control-box geometry, not from a hand-selected residue list. TYR63 and THR340 also enter through observed control-box geometry; ARG28 additionally has native contacts, LYS86 and GLN89 are in the flap.
- Missing atoms have no deposited coordinates and therefore no invented direct distances. Per-residue observed-heavy minima, observed-CA/centroid and observed-box records are explicitly labeled. Internal gaps record observed flanks/CA only; no distant-flank or contact-cutoff clearance is allowed. Conservative missing-segment envelopes and sensitivity controls are absent, so every internal gap remains blocking.

PDB2PQR's Wave 12 diagnostic added 53 heavy atoms: 52 correspond to the raw 7D2V deposited-unobserved partial-residue inventory and the other is synthetic terminal ASN385 OXT. It is not native and not an additional structural-defect count. No PDB2PQR/model-built/archived-alternate coordinate is admitted as native 66F-frame evidence.

## Altloc and native-contact controls

7D5B has **15 chain-A A/B altloc residues, 117 heavy-atom records per uniform state, 0 shared blank-altloc heavy atoms within those residues, complete expected atoms per state, and occupancy 0.5/0.5 throughout**. The 13 non-native-contact altloc residues are explicitly audited and remain unresolved; they are not called irrelevant. No coordinate averaging, alphabetical A promotion, 0.6/0.4 promotion, or matching-letter global-conformer inference is permitted.

ILE134 has {controls['ILE:134']['A']['contact_pair_count']} A-state and {controls['ILE:134']['B']['contact_pair_count']} B-state native-contact pairs; CD1–C3 minima are {controls['ILE:134']['A']['minimum_control_distance_angstrom']:.4f}/{controls['ILE:134']['B']['minimum_control_distance_angstrom']:.4f} A. THR245 has {controls['THR:245']['A']['contact_pair_count']} pairs in each state, but equal counts are not equivalent chemistry: A uses CG2 with CG2–C20 minimum {controls['THR:245']['A']['minimum_control_distance_angstrom']:.4f} A; B uses OG1 with OG1–C20 minimum {controls['THR:245']['B']['minimum_control_distance_angstrom']:.4f} A.

The four local ILE134/THR245 combinations AA/AB/BA/BB have separate full native-contact and water-contact/clash inventories in `candidate-states/`. They are candidate deposited-altloc computational models, **not observed global conformers**, not all-A/all-B physical-coherence claims, and not eligible receptors.

## Water policy

- **7D2V:** {w2['chain_A_positive_water_count']} blank-altloc full-occupancy chain-A waters; {w2['full_occupancy_displaced_count']} full-occupancy displacement records; 0 partial-occupancy waters.
- **7D5B:** {w5['chain_A_positive_water_count']} blank-altloc chain-A waters = {w5['full_occupancy_count']} full occupancy + {w5['partial_occupancy_count']} occupancy 0.5. Partial residue IDs are exactly {', '.join(PARTIAL_WATER_IDS)}. The {w5['full_occupancy_displaced_count']} full-occupancy displacement IDs are exactly {', '.join(DISPLACED_WATER_IDS)}. Partial waters are excluded by full key in both candidate variants and never promoted to occupancy 1.0.
- **Xaperone:** chain D has 112 polymer residues, its separate deposited defects, and 180 waters. Target-only preparation excludes all chain-D polymer defects and waters.

Retained and displaced full-occupancy waters are separate sensitivity variants. Neither proves transferability. State-specific files retain exact water identities, occupancies, native-ligand contacts/clashes, candidate-receptor contacts/clashes, and retained/displaced/excluded membership.

## Admission and unchanged gates

Internal gaps, control-region partial residues, unresolved altloc chemistry/coherence and partial-water handling fail closed. Terminal tags/tails are classified separately rather than silently repaired or counted as internal gaps. Any future modeling must be separately labeled with an atom ledger, template provenance, multiple uncertainty states, geometry/clash checks, and unchanged redocking gates. Archived structures cannot silently supply native coordinates.

If docking later becomes eligible, every seed ({SEEDS}) still requires a same-frame symmetry-aware exact-mapped native heavy-atom RMSD <=2.0 A and all required native catalytic contacts on both targets. No alignment, reference-pose substitution, all-seed relaxation, or affinity-as-pose-validation is allowed.

## Files, methods, and verification

- `policy.json`: explicit gap/altloc/water rules and claim boundaries.
- `completeness_inventory.json`: all partial atoms/residues, all gaps, observed geometry labels, and separate Xaperone defects.
- `altloc_inventory.json`, `native_contact_inventory.json`: all 15 altlocs and complete separate native-contact inventories.
- `water_policy.json`, `candidate-states/`: full water identities/variants and four state-specific audits.
- `blockers.json`, `candidate_state_index.json`, `run_manifest.json`: exact blockers, 4 candidates / 0 eligible / 0 executable / 0 actual.
- `diagnostic_repair.json`, `source_provenance.json`, `provenance/`: source/software pins, raw execution evidence and the separate 53=52+OXT diagnostic accounting.
- `receipt.json`: SHA-256 coverage for every generated file and analysis source.

Method context: wwPDB altloc/occupancy dictionary; qFit 3 (DOI 10.1002/pro.4001); correlated multiconformer discussion (eLife 90606); PDB2PQR official examples/algorithms; MODELLER missing-residue guidance; Fiser/Do/Sali (10.1110/ps.9.9.1753); Roberts/Mancera (10.1021/ci700285e); DockRMSD (10.1186/s13321-019-0362-7); PoseBusters (10.1039/D3SC04185A); MolProbity (10.1002/pro.3330). These citations do **not** validate these receptor states.

The standalone verifier independently reparses raw mmCIF and requires an external `--receipt-sha256`. Deterministic regeneration and adversarial tests cover deletion/substitution/truncation, A promotion, averaging, occupancy flips, LEU126 omission, whole-residue/zero occupancy, partial-water promotion, state-specific mutations, frame/reference substitution, stale success and contradictory counts.

**Claim boundary:** structural policy is defined. No docking, pose recovery, affinity, selectivity, iris efficacy, safety, reversibility, PK, clinical readiness, dose/regimen, or human/animal-use recommendation is established.
"""


def scientific_run(out: Path = OUT) -> None:
    if out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True)
    raw = {pdb: source_data(pdb) for pdb in TARGETS}
    completeness = {"schema": "reversible-iris-color-change/bace-completeness-inventory/1", "targets": {}}
    altlocs = {"schema": "reversible-iris-color-change/bace-all-altloc-inventory/1", "targets": {}}
    native = {"schema": "reversible-iris-color-change/bace-native-state-contacts/1", "targets": {}}
    waters = {"schema": "reversible-iris-color-change/bace-water-state-policy/1", "targets": {}}
    for pdb, (atoms, missing_residues, missing_atoms) in raw.items():
        native_ligand(atoms, pdb)
        completeness["targets"][pdb] = completeness_audit(atoms, missing_residues, missing_atoms, pdb)
        altlocs["targets"][pdb] = altloc_audit(atoms, pdb)
        native["targets"][pdb] = native_contacts(atoms, pdb)
        target_water = water_audit(atoms, pdb)
        target_water.update({"pdb_id": pdb, "target": TARGETS[pdb]["target"], "chain": "A", "coordinate_frame": "deposited; missing atoms never assigned distances", "xaperone": completeness["targets"][pdb]["xaperone_separate_from_target"], "retained_and_displaced_prove_transferability": False})
        waters["targets"][pdb] = target_water
    write_json(out / "policy.json", policy_document())
    write_json(out / "completeness_inventory.json", completeness)
    write_json(out / "altloc_inventory.json", altlocs)
    write_json(out / "native_contact_inventory.json", native)
    write_json(out / "water_policy.json", waters)
    diagnostic = diagnostic_repair(raw["7D2V"][0])
    write_json(out / "diagnostic_repair.json", diagnostic)
    blockers = blocker_list(completeness, altlocs, waters)
    require(len(blockers) == 19, "exact 19-blocker policy accounting drift")
    blocker_document = {"schema": "reversible-iris-color-change/bace-receptor-state-blockers/1", "status": "PREPARATION_BLOCKED", "acceptance_passed": False, "independent_structural_blocker_count": len(blockers), "diagnostic_repair_included_as_independent_blocker": False, "blockers": blockers}
    write_json(out / "blockers.json", blocker_document)
    target_blocker_indices = [index for index, blocker in enumerate(blockers) if blocker["pdb_id"] == "7D5B"]
    index_rows = []
    for ile_state, thr_state in [("A", "A"), ("A", "B"), ("B", "A"), ("B", "B")]:
        candidate = candidate_record(raw["7D5B"][0], ile_state, thr_state, target_blocker_indices)
        state_id = candidate["candidate_state_id"]
        write_json(out / "candidate-states" / f"{state_id}.json", candidate)
        index_rows.append({"candidate_state_id": state_id, "path": f"candidate-states/{state_id}.json", "selection": candidate["selection"], "eligible": False, "blocking_blocker_indices": target_blocker_indices, "docking_run_count": 0})
    write_json(out / "candidate_state_index.json", {"schema": "reversible-iris-color-change/bace-candidate-state-index/1", "candidate_state_count": 4, "eligible_state_count": 0, "candidate_states": index_rows})
    manifest = {
        "schema": "reversible-iris-color-change/bace-receptor-state-run-manifest/1", "wave": 13, "date": "2026-12-16", "base_commit": BASE_COMMIT, "branch": BRANCH,
        "status": "PREPARATION_BLOCKED", "candidate_state_count": 4, "eligible_state_count": 0,
        "executable_planned_run_count": 0, "planned_runs": [], "actual_run_count": 0,
        "completed_run_count": 0, "failed_run_count": 0, "docking_executed": False,
        "docking_engine_invoked": False, "modes": [], "scores": [], "rmsd_values": [],
        "candidate_promotion_allowed": False, "mechanism_pair_docking_allowed": False,
        "acceptance": {"same_frame_native_heavy_atom_RMSD_max_angstrom": 2.0, "alignment_allowed": False, "reference_substitution_allowed": False, "all_required_native_catalytic_contacts": True, "every_seed": SEEDS, "passed": False},
        "historical_wave12": {"manifest": "analysis/bace-verubecestat-redocking-run-2026-12-15/run_manifest.json", "manifest_sha256": WAVE12_MANIFEST_SHA256, "planned_run_count": 80, "actual_run_count": 0, "manifest_unchanged": True},
        "blockers": blockers, "next_scope_permitted": False,
    }
    historical = load_json(WAVE12 / "run_manifest.json")
    require(sha(WAVE12 / "run_manifest.json") == WAVE12_MANIFEST_SHA256 and historical["planned_run_count"] == 80 and historical["run_count"] == 0, "Wave 12 historical manifest changed")
    write_json(out / "run_manifest.json", manifest)
    no_runs = {"schema": "reversible-iris-color-change/bace-receptor-state-no-runs/1", "status": "PREPARATION_BLOCKED", "eligible_state_count": 0, "executable_planned_run_count": 0, "docking_executed": False, "run_count": 0, "modes": [], "scores": [], "rmsd_values": [], "blocker_codes": [row["code"] for row in blockers], "reason": "structural completeness, altloc coherence and water-occupancy policy gates fail closed; no candidate or mechanism-pair docking"}
    write_json(out / "raw_outputs" / "no_docking_runs.json", no_runs)
    source_provenance = {
        "schema": "reversible-iris-color-change/bace-receptor-source-provenance/1",
        "structures": {pdb: {"raw_mmcif": f"analysis/bace-pair-readiness-run-2026-12-15/raw/structures/{pdb}.cif", "raw_mmcif_sha256": TARGETS[pdb]["raw_sha256"], "reference_pose": f"analysis/bace-pair-readiness-run-2026-12-15/reference-poses/{pdb}_66F.sdf", "reference_pose_sha256": TARGETS[pdb]["pose_sha256"], "native_coordinate_sha256": TARGETS[pdb]["coordinate_sha256"], "frame": "Wave 11 deposited native 66F frame"} for pdb in TARGETS},
        "wave12_manifest_sha256": WAVE12_MANIFEST_SHA256, "wave12_planned_run_count": 80, "wave12_actual_run_count": 0,
        "diagnostic_log_sha256": DIAGNOSTIC_LOG_SHA256, "raw_structure_modifications": False,
        "wave11_or_wave12_artifacts_modified": False, "network_access": False, "software_installed": False,
        "docking_engine_invoked": False, "repair_or_receptor_conversion_invoked": False,
    }
    write_json(out / "source_provenance.json", source_provenance)
    environment = {"schema": "reversible-iris-color-change/bace-receptor-state-environment/1", "python": platform.python_version(), "implementation": "Python standard library only", "repo_venv_required_for_tests": True, "software_installed": False, "network_access": False, "docking_engine_invoked": False, "repair_or_receptor_conversion_invoked": False, "regen_workbench_files_modified": False, "other_repositories_modified": False}
    write_json(out / "provenance" / "environment.json", environment)
    commands = {"schema": "reversible-iris-color-change/bace-receptor-state-commands/1", "scientific_driver": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/run_bace_receptor_state_policy.py --execute", "receipt_regeneration": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/run_bace_receptor_state_policy.py --finalize", "standalone_verifier": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_bace_receptor_state_policy.py --receipt-sha256 <release-receipt-sha256> --json", "focused_tests": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -m unittest analysis.test_bace_receptor_state_policy -v", "external_pin": ".github/workflows/bace-receptor-state-policy.yml contains the final literal receipt SHA-256", "mutation_test_pin_policy": "in-process no-pin calls are temporary mutation tests only; production CLI always requires --receipt-sha256"}
    write_json(out / "provenance" / "commands.json", commands)
    execution = {"status": "PREPARATION_BLOCKED", "candidate_states": 4, "eligible_states": 0, "executable_planned_runs": 0, "actual_runs": 0, "docking_executed": False, "repair_or_receptor_conversion_invoked": False, "software_installed": False, "blockers_verified_by_driver": len(blockers)}
    write_bytes(out / "provenance" / "scientific-driver-execution.log", (json.dumps(execution, sort_keys=True) + "\n").encode())
    write_bytes(out / "BACE_RECEPTOR_STATE_POLICY.md", report_text(completeness, altlocs, waters, native, blockers).encode())
    print(json.dumps(execution, sort_keys=True))


def finalize(out: Path = OUT) -> None:
    for name in ["receipt.json"]:
        path = out / name
        if path.exists():
            path.unlink()
    manifest = load_json(out / "run_manifest.json")
    blockers = load_json(out / "blockers.json")["blockers"]
    files = sorted(path for path in out.rglob("*") if path.is_file() and path != out / "receipt.json")
    sources = {f"analysis/{name}": sha(REPO_ROOT / "analysis" / name) for name in ["run_bace_receptor_state_policy.py", "verify_bace_receptor_state_policy.py", "test_bace_receptor_state_policy.py"]}
    receipt = {
        "schema": "reversible-iris-color-change/bace-receptor-state-policy-receipt/1", "wave": 13, "date": "2026-12-16", "base_commit": BASE_COMMIT, "branch": BRANCH,
        "status": "PREPARATION_BLOCKED", "candidate_state_count": 4, "eligible_state_count": 0,
        "executable_planned_run_count": 0, "actual_run_count": 0, "docking_executed": False,
        "acceptance_passed": False, "candidate_promotion_allowed": False, "mechanism_pair_docking_allowed": False,
        "native_ligand": {"name": "verubecestat", "ccd_id": "66F"},
        "structure_identity_pins": {pdb: {"raw_mmcif_sha256": TARGETS[pdb]["raw_sha256"], "reference_pose_sha256": TARGETS[pdb]["pose_sha256"], "native_coordinate_sha256": TARGETS[pdb]["coordinate_sha256"]} for pdb in TARGETS},
        "historical_wave12": {"manifest_sha256": WAVE12_MANIFEST_SHA256, "planned_run_count": 80, "actual_run_count": 0, "manifest_unchanged": True},
        "claim_flags": {"structural_policy_defined": True, "docking": False, "pose_recovery": False, "affinity": False, "selectivity": False, "iris_efficacy": False, "safety": False, "reversibility": False, "pharmacokinetics": False, "clinical_readiness": False, "dose_or_regimen": False, "human_or_animal_use_recommendation": False},
        "unified_wave_accounting": {"additive_structural_policy_receipt": True, "included_in_unified_numerical_wave_count": False, "existing_unified_counts_expected": {"runs": 14, "outputs": 85, "tracked_input_pins": 21}, "unified_wave_receipt_counts_modified": False},
        "independent_structural_blocker_count": len(blockers), "analysis_sources": sources,
        "expected_file_inventory": [rel(path, out) for path in files], "outputs": {rel(path, out): meta(path) for path in files},
    }
    require(manifest["blockers"] == blockers and manifest["eligible_state_count"] == 0 and manifest["actual_run_count"] == 0, "finalization manifest semantics drift")
    write_json(out / "receipt.json", receipt)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--execute", action="store_true")
    parser.add_argument("--finalize", action="store_true")
    args = parser.parse_args()
    require(args.execute != args.finalize, "choose exactly one of --execute or --finalize")
    if args.execute:
        scientific_run(args.out.resolve())
    else:
        finalize(args.out.resolve())


if __name__ == "__main__":
    main()
