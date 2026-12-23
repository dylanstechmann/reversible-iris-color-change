#!/usr/bin/env python3
"""Independent offline verifier for the Wave 13 receptor-state policy.

This file deliberately does not import the generator. It reparses deposited
mmCIF/SDF, rederives all structural records and requires an external receipt
SHA-256 on the production CLI. No-pin calls exist only for mutation tests.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import platform
import re
import shlex
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_DOSSIER = REPO_ROOT / "analysis" / "bace-receptor-state-policy-run-2026-12-16"
SOURCE = REPO_ROOT / "analysis" / "bace-pair-readiness-run-2026-12-15"
WAVE12 = REPO_ROOT / "analysis" / "bace-verubecestat-redocking-run-2026-12-15"
BASE_COMMIT = "71ca972edd1c32fd481220ed0257ea4cda2775c2"
BRANCH = "wave13-receptor-state-policy-2026-12-16"  # SECRETS-GUARD-IGNORE: public wave branch label
WAVE12_MANIFEST_SHA256 = "ef25a2e74e7dac05171238c937fed3a48974d38d7a33beaf114fa4b136ce21b0"
DIAGNOSTIC_LOG_SHA256 = "b531cc84c91bd231f47dfee9dc6d56934b352a773da9c8a52ac1573b7c737521"
EXPECTED_REPORT_SHA256 = "684e421915d523448506621f36289c923b5b23755f9969db0ed4b58011bd51ae"
EXPECTED_POLICY_SHA256 = "0fdefc58cb44942e957d019a0d571598f0ecb34d6090c31079ae29ab77750e47"
EXPECTED_FILE_SET_SHA256 = "237a8be1d028bb6a8fbfa269913f0c9e808d6042f5a5bce29959206f601b4a47"
EXPECTED_DIRECTORY_SET_SHA256 = "3424a609489c0585ce805982198f4b41998bf1a9c6a6c6771839ddead671ffef"
SEEDS = [20261215, 20261216, 20261217, 20261218]
HEX64 = re.compile(r"^[0-9a-f]{64}$")
TARGETS = {
    "7D2V": {"target": "BACE1", "entity": "4", "ligand_resseq": "506", "asps": [32, 228], "loop": list(range(9, 17)), "flap": list(range(67, 78)), "raw_sha256": "2ae0b06b2f2f787eb5e6e1c1daea7b858e239c47c68c5179e345d6b17ae9735c", "pose_sha256": "ff026450faa07cba75e3541347a2061e70ca757ec009939c1e5ed33dee3dc946", "coordinate_sha256": "ccb76b72647a403120a8f5ed3266d7599ad3588bdbeef8da36557e7848cdbd88", "partial_atoms": 52, "partial_residues": 15, "whole_residues": 37, "blocking_partial": 3, "waters": 231, "displaced_waters": 9},
    "7D5B": {"target": "BACE2", "entity": "3", "ligand_resseq": "401", "asps": [48, 241], "loop": list(range(25, 33)), "flap": list(range(83, 94)), "raw_sha256": "0e65b557e095a3b19adcee48d97f87897c329ea953090bcba555d30331098f6f", "pose_sha256": "43670fc866441d40e64bc415c68ebfb4837d641dedd8c2b23652b537115dc037", "coordinate_sha256": "448c9e6ab823bd38d022e1440ad9656b7440a7fabc712bb4e00d3c314ef1a4e0", "partial_atoms": 55, "partial_residues": 18, "whole_residues": 17, "blocking_partial": 8, "waters": 355, "displaced_waters": 12},
}
INTERNAL_GAPS = {"7D2V": [(157, 168)], "7D5B": [(176, 182), (286, 287), (323, 329)]}
ALTLOC_RESIDUES = [("GLU", "33"), ("ILE", "36"), ("GLN", "44"), ("VAL", "101"), ("SER", "110"), ("ILE", "134"), ("THR", "141"), ("SER", "148"), ("THR", "158"), ("MET", "168"), ("THR", "245"), ("SER", "265"), ("ARG", "307"), ("GLN", "320"), ("GLU", "373")]
PARTIAL_WATER_IDS = ["501", "636", "684", "702", "756", "779", "798", "800", "801", "807", "821", "850", "854"]
DISPLACED_WATER_IDS = ["502", "534", "560", "571", "579", "580", "587", "648", "658", "727", "793", "797"]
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
SOURCE_SCRIPTS = {"analysis/run_bace_receptor_state_policy.py", "analysis/verify_bace_receptor_state_policy.py", "analysis/test_bace_receptor_state_policy.py"}
SCHEMAS = {
    "policy.json": ("reversible-iris-color-change/bace-receptor-state-policy/1", {"schema", "wave", "date", "status", "docking_executed", "native_coordinate_contract", "completeness_rules", "altloc_rules", "water_rules", "unchanged_redocking_gates", "future_modeling_if_separately_authorized", "claim_boundaries", "method_sources", "citation_boundary"}),
    "completeness_inventory.json": ("reversible-iris-color-change/bace-completeness-inventory/1", {"schema", "targets"}),
    "altloc_inventory.json": ("reversible-iris-color-change/bace-all-altloc-inventory/1", {"schema", "targets"}),
    "native_contact_inventory.json": ("reversible-iris-color-change/bace-native-state-contacts/1", {"schema", "targets"}),
    "water_policy.json": ("reversible-iris-color-change/bace-water-state-policy/1", {"schema", "targets"}),
    "diagnostic_repair.json": ("reversible-iris-color-change/bace-receptor-diagnostic-repair/1", {"schema", "wave12_log", "wave12_log_sha256", "tool", "tool_added_heavy_atom_count", "deposited_unobserved_structural_atom_count", "synthetic_terminal_atoms", "structural_defect_atoms_separate_from_terminal_oxt", "native_coordinates_admitted", "accepted_for_docking", "independent_blocker_count_contribution", "boundary"}),
    "blockers.json": ("reversible-iris-color-change/bace-receptor-state-blockers/1", {"schema", "status", "acceptance_passed", "independent_structural_blocker_count", "diagnostic_repair_included_as_independent_blocker", "blockers"}),
    "candidate_state_index.json": ("reversible-iris-color-change/bace-candidate-state-index/1", {"schema", "candidate_state_count", "eligible_state_count", "candidate_states"}),
    "run_manifest.json": ("reversible-iris-color-change/bace-receptor-state-run-manifest/1", {"schema", "wave", "date", "base_commit", "branch", "status", "candidate_state_count", "eligible_state_count", "executable_planned_run_count", "planned_runs", "actual_run_count", "completed_run_count", "failed_run_count", "docking_executed", "docking_engine_invoked", "modes", "scores", "rmsd_values", "candidate_promotion_allowed", "mechanism_pair_docking_allowed", "acceptance", "historical_wave12", "blockers", "next_scope_permitted"}),
    "raw_outputs/no_docking_runs.json": ("reversible-iris-color-change/bace-receptor-state-no-runs/1", {"schema", "status", "eligible_state_count", "executable_planned_run_count", "docking_executed", "run_count", "modes", "scores", "rmsd_values", "blocker_codes", "reason"}),
    "source_provenance.json": ("reversible-iris-color-change/bace-receptor-source-provenance/1", {"schema", "structures", "wave12_manifest_sha256", "wave12_planned_run_count", "wave12_actual_run_count", "diagnostic_log_sha256", "raw_structure_modifications", "wave11_or_wave12_artifacts_modified", "network_access", "software_installed", "docking_engine_invoked", "repair_or_receptor_conversion_invoked"}),
    "provenance/environment.json": ("reversible-iris-color-change/bace-receptor-state-environment/1", {"schema", "python", "implementation", "repo_venv_required_for_tests", "software_installed", "network_access", "docking_engine_invoked", "repair_or_receptor_conversion_invoked", "regen_workbench_files_modified", "other_repositories_modified"}),
    "provenance/commands.json": ("reversible-iris-color-change/bace-receptor-state-commands/1", {"schema", "scientific_driver", "receipt_regeneration", "standalone_verifier", "focused_tests", "external_pin", "mutation_test_pin_policy"}),
    "receipt.json": ("reversible-iris-color-change/bace-receptor-state-policy-receipt/1", {"schema", "wave", "date", "base_commit", "branch", "status", "candidate_state_count", "eligible_state_count", "executable_planned_run_count", "actual_run_count", "docking_executed", "acceptance_passed", "candidate_promotion_allowed", "mechanism_pair_docking_allowed", "native_ligand", "structure_identity_pins", "historical_wave12", "claim_flags", "unified_wave_accounting", "independent_structural_blocker_count", "analysis_sources", "expected_file_inventory", "outputs"}),
}
for _ile in ["A", "B"]:
    for _thr in ["A", "B"]:
        _state = f"7D5B__ILE134-{_ile}__THR245-{_thr}"
        SCHEMAS[f"candidate-states/{_state}.json"] = ("reversible-iris-color-change/bace-receptor-candidate-state/1", {"schema", "candidate_state_id", "pdb_id", "target", "chain", "model_scope", "selection", "native_coordinate_sha256", "native_contacts_4_5A", "water_audit", "eligible", "eligible_state_count_contribution", "blocking_blocker_indices", "no_global_all_A_or_all_B_physical_coherence_claim", "docking_executable", "docking_run_count"})


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def pairs_no_duplicates(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key: {key}")
        result[key] = value
    return result


def no_constant(token):
    raise ValueError(f"non-finite JSON constant: {token}")


def load_strict(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=pairs_no_duplicates, parse_constant=no_constant)


def load_schema(dossier: Path, relative: str) -> Any:
    value = load_strict(dossier / relative)
    schema, keys = SCHEMAS[relative]
    require(isinstance(value, dict) and value.get("schema") == schema and set(value) == keys, f"top-level keys/schema drift: {relative}")
    return value


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sha_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def meta(path: Path) -> dict[str, Any]:
    return {"bytes": path.stat().st_size, "sha256": sha(path)}


def valid_hash(value: Any) -> bool:
    return isinstance(value, str) and HEX64.fullmatch(value) is not None


def cif_rows(text: str, category: str) -> list[dict[str, str]]:
    # Independent line/loop reader: no generator function or generated inventory is used.
    lines = text.splitlines()
    start = None
    for index, line in enumerate(lines):
        if line.strip() == "loop_" and index + 1 < len(lines) and lines[index + 1].startswith("_" + category + "."):
            start = index + 1
            break
    if start is None:
        return []
    columns = []
    cursor = start
    while cursor < len(lines) and lines[cursor].startswith("_" + category + "."):
        columns.append(lines[cursor].strip().split(".", 1)[1])
        cursor += 1
    rows = []
    while cursor < len(lines) and lines[cursor].strip() and not lines[cursor].startswith(("_", "#", "loop_")):
        values = shlex.split(lines[cursor], posix=True)
        require(len(values) == len(columns), f"malformed mmCIF {category}")
        rows.append(dict(zip(columns, values)))
        cursor += 1
    return rows


def blank(value: str | None) -> str:
    return "" if value in {None, "", ".", "?"} else value


def parse_atom(row: dict[str, str]) -> dict[str, Any]:
    return {"chain": row["auth_asym_id"], "resname": row["auth_comp_id"], "resseq": row["auth_seq_id"], "inscode": blank(row.get("PDB_ins_code")), "atom": row["auth_atom_id"], "element": row["type_symbol"].upper(), "altloc": blank(row.get("label_alt_id")), "occupancy": float(row["occupancy"]), "xyz": [float(row["Cartn_x"]), float(row["Cartn_y"]), float(row["Cartn_z"])], "entity_id": row.get("label_entity_id", ""), "group": row.get("group_PDB", "")}


def read_raw(pdb: str):
    path = SOURCE / "raw" / "structures" / f"{pdb}.cif"
    require(sha(path) == TARGETS[pdb]["raw_sha256"], f"{pdb}: raw mmCIF hash drift")
    text = path.read_text(encoding="utf-8")
    atoms = [parse_atom(row) for row in cif_rows(text, "atom_site") if row.get("pdbx_PDB_model_num", "1") == "1"]
    residues = [row for row in cif_rows(text, "pdbx_unobs_or_zero_occ_residues") if row.get("PDB_model_num", "1") == "1"]
    missing = [row for row in cif_rows(text, "pdbx_unobs_or_zero_occ_atoms") if row.get("PDB_model_num", "1") == "1"]
    require(not any(a["chain"] == "A" and a["resname"] in HEAVY and a["inscode"] for a in atoms), f"{pdb}: insertion-code drift")
    return atoms, residues, missing


def full_key(a: dict[str, Any]) -> dict[str, Any]:
    return {k: a[k] for k in ["chain", "resname", "resseq", "inscode", "atom", "altloc"]}


def residue_id(a: dict[str, Any]) -> str:
    return f"{a['chain']}:{a['resname']}:{a['resseq']}"


def water_id(a: dict[str, Any]) -> str:
    return f"{a['chain']}:HOH:{a['resseq']}:{a['atom']}:{a['altloc'] or 'blank'}"


def dist(a: list[float], b: list[float]) -> float:
    return math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))


def center_of(atoms: list[dict[str, Any]]) -> list[float]:
    return [sum(a["xyz"][axis] for a in atoms) / len(atoms) for axis in range(3)]


def coord_hash(atoms: list[dict[str, Any]]) -> str:
    canonical = [{"atom": a["atom"], "element": a["element"], "xyz": a["xyz"]} for a in atoms]
    return sha_bytes(json.dumps(sorted(canonical, key=lambda row: row["atom"]), separators=(",", ":")).encode())


def ligand66F(atoms: list[dict[str, Any]], pdb: str) -> list[dict[str, Any]]:
    spec = TARGETS[pdb]
    ligand = [a for a in atoms if a["chain"] == "A" and a["resname"] == "66F" and a["resseq"] == spec["ligand_resseq"] and a["entity_id"] == spec["entity"] and a["group"] == "HETATM"]
    require(len(ligand) == 28 and not any(a["altloc"] for a in ligand) and all(a["occupancy"] == 1.0 for a in ligand), f"{pdb}: native ligand drift")
    require(coord_hash(ligand) == spec["coordinate_sha256"], f"{pdb}: native coordinate drift")
    pose = SOURCE / "reference-poses" / f"{pdb}_66F.sdf"
    require(sha(pose) == spec["pose_sha256"], f"{pdb}: reference pose hash drift")
    lines = pose.read_text(encoding="utf-8").splitlines()
    require(int(lines[3][0:3]) == 28, f"{pdb}: reference atom count drift")
    for index, atom in enumerate(ligand):
        xyz = [float(lines[4 + index][0:10]), float(lines[4 + index][10:20]), float(lines[4 + index][20:30])]
        require(dist(xyz, atom["xyz"]) < 1e-9, f"{pdb}: reference pose/frame substitution")
    return ligand


def protein(atoms: list[dict[str, Any]], chain: str = "A") -> list[dict[str, Any]]:
    return [a for a in atoms if a["chain"] == chain and a["resname"] in HEAVY and a["group"] == "ATOM"]


def uniform_state(atoms: list[dict[str, Any]], state: str | None) -> list[dict[str, Any]]:
    return [a for a in protein(atoms) if a["occupancy"] > 0 and (state is None and not a["altloc"] or state is not None and a["altloc"] in {"", state})]


def local_state(atoms: list[dict[str, Any]], ile: str, thr: str) -> list[dict[str, Any]]:
    result = []
    for a in protein(atoms):
        if a["occupancy"] <= 0:
            continue
        local = (a["resname"], a["resseq"]) in {("ILE", "134"), ("THR", "245")}
        if not a["altloc"] or local and a["altloc"] == (ile if a["resseq"] == "134" else thr):
            result.append(a)
    return result


def contacts(selected: list[dict[str, Any]], ligand: list[dict[str, Any]]) -> list[dict[str, Any]]:
    result = []
    for receptor in selected:
        if receptor["element"] == "H":
            continue
        for atom in ligand:
            d = dist(receptor["xyz"], atom["xyz"])
            if d <= 4.5:
                result.append({"receptor": full_key(receptor), "ligand_atom": atom["atom"], "distance_angstrom": d})
    return sorted(result, key=lambda p: (int(p["receptor"]["resseq"]), p["receptor"]["atom"], p["receptor"]["altloc"], p["ligand_atom"]))


def in_box(a: dict[str, Any], center: list[float]) -> bool:
    return all(abs(a["xyz"][axis] - center[axis]) <= 13.0 for axis in range(3))


def geometry(residue: list[dict[str, Any]], ligand: list[dict[str, Any]], center: list[float]) -> dict[str, Any]:
    observed = [a for a in residue if a["occupancy"] > 0 and a["element"] != "H"]
    ca = next((a for a in observed if a["atom"] == "CA"), None)
    return {"metric_scope": "observed deposited coordinates only; missing atoms have no direct distances", "observed_heavy_atom_count": len(observed), "observed_min_heavy_to_native_angstrom": min((dist(a["xyz"], b["xyz"]) for a in observed for b in ligand), default=None), "observed_CA_to_native_centroid_angstrom": dist(ca["xyz"], center_of(ligand)) if ca else None, "observed_atoms_in_26A_control_box": [full_key(a) for a in observed if in_box(a, center)]}


def expected_partial(atoms: list[dict[str, Any]], pdb: str) -> list[dict[str, Any]]:
    spec = TARGETS[pdb]
    ligand = ligand66F(atoms, pdb)
    center = center_of(ligand)
    state_contacts = {state: contacts(uniform_state(atoms, state), ligand) for state in (["A", "B"] if pdb == "7D5B" else [None])}
    poly = protein(atoms)
    observed_numbers = {int(a["resseq"]) for a in poly if a["occupancy"] > 0}
    first_observed, last_observed = min(observed_numbers), max(observed_numbers)
    rows = []
    for resname, resseq in sorted({(a["resname"], a["resseq"]) for a in poly}, key=lambda key: int(key[1])):
        residue = [a for a in protein(atoms) if a["resname"] == resname and a["resseq"] == resseq]
        observed = {a["atom"] for a in residue if a["occupancy"] > 0 and a["element"] != "H"}
        missing = sorted(HEAVY[resname] - observed)
        if not missing:
            continue
        number = int(resseq)
        contact_count = sum(1 for values in state_contacts.values() for p in values if p["receptor"]["resname"] == resname and p["receptor"]["resseq"] == resseq)
        g = geometry(residue, ligand, center)
        regions = []
        if number in spec["asps"]: regions.append("catalytic")
        if number in spec["loop"]: regions.append("10s_loop")
        if number in spec["flap"]: regions.append("flap")
        if contact_count: regions.append("native_contact")
        if g["observed_min_heavy_to_native_angstrom"] is not None and g["observed_min_heavy_to_native_angstrom"] <= 8.0: regions.append("pocket_observed_8A")
        if g["observed_atoms_in_26A_control_box"]: regions.append("control_box")
        terminal = "n_terminal_expression_tag" if number == first_observed else "c_terminal_tail" if number == last_observed else "internal_or_nonterminal"
        if not observed: regions = ["whole_observed_record_zero_positive_occupancy", "control_box_undetermined"]
        elif not regions: regions = ["control_region_outside_box"]
        blocking = not observed or any(r in {"catalytic", "10s_loop", "flap", "native_contact", "pocket_observed_8A", "control_box"} for r in regions)
        rows.append({"chain": "A", "resname": resname, "resseq": resseq, "residue_id": f"A:{resname}:{resseq}", "terminal_classification": terminal, "expected_heavy_atom_count": len(HEAVY[resname]), "observed_atom_keys": sorted([full_key(a) for a in residue if a["occupancy"] > 0 and a["element"] != "H"], key=lambda k: (k["atom"], k["altloc"])), "zero_occupancy_atom_keys": sorted([full_key(a) for a in residue if a["occupancy"] <= 0 and a["element"] != "H"], key=lambda k: (k["atom"], k["altloc"])), "missing_heavy_atoms": missing, "deposited_unobserved_atom_ids": [f"A:{resname}:{resseq}:{name}:deposited-unobserved" for name in missing], "regions": regions, "native_contact_pair_count_any_state": contact_count, **g, "blocking_under_no_modeled_repair": blocking, "policy_effect": "blocking_control_region_partial_residue" if blocking else "inventoried_outside_control_regions_not_repaired_or_promoted"})
    return rows


def flank(residue: list[dict[str, Any]], ligand: list[dict[str, Any]], center: list[float]) -> dict[str, Any] | None:
    if not residue: return None
    ca = next((a for a in residue if a["atom"] == "CA" and a["occupancy"] > 0), None)
    return {"residue_id": residue_id(residue[0]), "observed_CA_xyz_angstrom": ca["xyz"] if ca else None, **geometry(residue, ligand, center)}


def expected_gaps(atoms: list[dict[str, Any]], missing_rows: list[dict[str, str]], pdb: str) -> list[dict[str, Any]]:
    ligand = ligand66F(atoms, pdb)
    center = center_of(ligand)
    poly = protein(atoms)
    observed_numbers = {int(a["resseq"]) for a in poly if a["occupancy"] > 0}
    first_observed, last_observed = min(observed_numbers), max(observed_numbers)
    missing = sorted({(r["auth_comp_id"], int(r["auth_seq_id"])) for r in missing_rows if r.get("auth_asym_id") == "A" and r.get("polymer_flag") == "Y"}, key=lambda key: key[1])
    groups = []
    for item in missing:
        if not groups or item[1] != groups[-1][-1][1] + 1: groups.append([item])
        else: groups[-1].append(item)
    result = []
    for group in groups:
        start, end = group[0][1], group[-1][1]
        classification = "n_terminal_expression_tail" if end < first_observed else "c_terminal_tail" if start > last_observed else "internal_chain_gap"
        before_n = max((n for n in {int(a["resseq"]) for a in poly} if n < start), default=None)
        after_n = min((n for n in {int(a["resseq"]) for a in poly} if n > end), default=None)
        before = [a for a in poly if int(a["resseq"]) == before_n] if before_n is not None else []
        after = [a for a in poly if int(a["resseq"]) == after_n] if after_n is not None else []
        left, right = flank(before, ligand, center), flank(after, ligand, center)
        left_ca = left["observed_CA_xyz_angstrom"] if left else None
        right_ca = right["observed_CA_xyz_angstrom"] if right else None
        result.append({"chain": "A", "start": start, "end": end, "range": f"A{start}-{end}", "classification": classification, "residue_count": len(group), "unobserved_residues": [f"A:{name}:{number}" for name, number in group], "observed_flanks": {"before": left, "after": right, "flank_CA_distance_angstrom": dist(left_ca, right_ca) if left_ca and right_ca else None}, "missing_coordinate_distance_policy": "no direct distances for unobserved residues; flank/CA metrics are observed-coordinate labels only", "conservative_segment_envelope_box_analysis": "not_available_missing_coordinates_have_no_deposited_envelope", "segment_envelope_sensitivity_control": "absent", "box_clearance_established": False, "blocking_under_no_modeled_repair": classification == "internal_chain_gap", "policy_effect": "internal_gap_blocks_until_conservative_envelope_and_sensitivity_control" if classification == "internal_chain_gap" else "terminal_tail_separately_classified_not_an_internal_gap_blocker"})
    require([(g["start"], g["end"]) for g in result if g["classification"] == "internal_chain_gap"] == INTERNAL_GAPS[pdb], f"{pdb}: internal gap identity drift")
    return result


def expected_xaperone(atoms: list[dict[str, Any]], residues: list[dict[str, str]], missing: list[dict[str, str]]) -> dict[str, Any]:
    whole = sorted({f"D:{r['auth_comp_id']}:{r['auth_seq_id']}" for r in residues if r.get("auth_asym_id") == "D" and r.get("polymer_flag") == "Y"})
    partial = sorted({f"D:{r['auth_comp_id']}:{r['auth_seq_id']}:{r['auth_atom_id']}" for r in missing if r.get("auth_asym_id") == "D" and r.get("polymer_flag") == "Y"})
    waters = sorted({water_id(a) for a in atoms if a["chain"] == "D" and a["resname"] == "HOH" and a["atom"] == "O"})
    poly = sorted({residue_id(a) for a in protein(atoms, "D")})
    return {"present": bool(poly), "chain": "D" if poly else None, "polymer_residue_count": len(poly), "wholly_unobserved_residues": whole, "deposited_unobserved_partial_atom_ids": partial, "water_count": len(waters), "target_only_preparation_excludes": ["chain D Xaperone polymer and defects", "chain D waters", "66F", "ions and non-water heteroatoms"] if poly else ["66F", "ions and non-water heteroatoms"], "target_chain_A_blocker_count_contribution": 0}


def expected_completeness(atoms: list[dict[str, Any]], residues: list[dict[str, str]], missing: list[dict[str, str]], pdb: str) -> dict[str, Any]:
    partial = expected_partial(atoms, pdb)
    gaps = expected_gaps(atoms, residues, pdb)
    raw = sorted({f"A:{r['auth_comp_id']}:{r['auth_seq_id']}:{r['auth_atom_id']}:deposited-unobserved" for r in missing if r.get("auth_asym_id") == "A" and r.get("polymer_flag") == "Y"})
    derived = sorted({identity for row in partial for identity in row["deposited_unobserved_atom_ids"]})
    require(raw == derived, f"{pdb}: raw/coordinate partial inventory mismatch")
    whole = sorted({f"A:{r['auth_comp_id']}:{r['auth_seq_id']}" for r in residues if r.get("auth_asym_id") == "A" and r.get("polymer_flag") == "Y"})
    require(whole == sorted({identity for gap in gaps for identity in gap["unobserved_residues"]}), f"{pdb}: whole-residue identity mismatch")
    spec = TARGETS[pdb]
    require((len(raw), len(partial), len(whole), sum(r["blocking_under_no_modeled_repair"] for r in partial)) == (spec["partial_atoms"], spec["partial_residues"], spec["whole_residues"], spec["blocking_partial"]), f"{pdb}: completeness totals drift")
    return {"pdb_id": pdb, "target": spec["target"], "chain": "A", "summary": {"deposited_unobserved_polymer_heavy_atoms_on_partial_residues": len(raw), "partial_residue_count": len(partial), "wholly_unobserved_residue_count": len(whole), "blocking_partial_residue_count": sum(r["blocking_under_no_modeled_repair"] for r in partial), "internal_gap_count": sum(g["classification"] == "internal_chain_gap" for g in gaps), "terminal_gap_count": sum(g["classification"] != "internal_chain_gap" for g in gaps)}, "partial_residues": partial, "gap_segments": gaps, "xaperone_separate_from_target": expected_xaperone(atoms, residues, missing)}


def expected_altlocs(atoms: list[dict[str, Any]], pdb: str) -> dict[str, Any]:
    ligand = ligand66F(atoms, pdb)
    center = center_of(ligand)
    poly = protein(atoms)
    state_contacts = {state: contacts([a for a in poly if a["occupancy"] > 0 and a["altloc"] in {"", state}], ligand) for state in ["A", "B"]} if pdb == "7D5B" else {}
    rows = []
    for resname, resseq in sorted({(a["resname"], a["resseq"]) for a in poly if a["altloc"]}, key=lambda key: int(key[1])):
        residue = [a for a in poly if a["resname"] == resname and a["resseq"] == resseq]
        alternatives = sorted({a["altloc"] for a in residue if a["altloc"]})
        states = {}
        for state in alternatives:
            selected = [a for a in residue if a["altloc"] == state and a["element"] != "H"]
            local = [p for p in state_contacts[state] if p["receptor"]["resname"] == resname and p["receptor"]["resseq"] == resseq]
            states[state] = {"heavy_atom_records": len(selected), "atom_keys": sorted([full_key(a) for a in selected], key=lambda k: k["atom"]), "occupancies": sorted({a["occupancy"] for a in selected}), "complete_expected_heavy_atoms": {a["atom"] for a in selected if a["occupancy"] > 0} == HEAVY[resname], "all_occupancies_positive": all(a["occupancy"] > 0 for a in selected), "native_contact_pairs": local}
        shared = [full_key(a) for a in residue if not a["altloc"] and a["element"] != "H"]
        contact = any(states[s]["native_contact_pairs"] for s in alternatives)
        g = geometry(residue, ligand, center)
        rows.append({"chain": "A", "resname": resname, "resseq": resseq, "residue_id": f"A:{resname}:{resseq}", "altlocs": alternatives, "shared_blank_altloc_heavy_atom_keys": shared, "coordinate_processing": "separate_deposited_coordinates_no_averaging", "selection_rule": "no_alphabetical_A_promotion_no_occupancy_promotion", "global_conformer_inference": "not_inferred_from_matching_altloc_letters", "complete_positive_inventory_each_state": all(states[s]["complete_expected_heavy_atoms"] and states[s]["all_occupancies_positive"] for s in alternatives), "classification": "native_contact_altloc" if contact else "non_native_contact_altloc_audited_not_irrelevant", "observed_atoms_in_26A_control_box": g["observed_atoms_in_26A_control_box"], "state_admission": "blocked_unresolved_local_geometry_and_global_coherence", "altloc_states": states})
    if pdb == "7D5B":
        require([(r["resname"], r["resseq"]) for r in rows] == ALTLOC_RESIDUES, "7D5B: altloc identities drift")
        require(all(r["altlocs"] == ["A", "B"] and r["complete_positive_inventory_each_state"] and not r["shared_blank_altloc_heavy_atom_keys"] and all(r["altloc_states"][s]["occupancies"] == [0.5] for s in ["A", "B"]) for r in rows), "7D5B: occupancy/completeness drift")
        require(sum(r["altloc_states"]["A"]["heavy_atom_records"] for r in rows) == sum(r["altloc_states"]["B"]["heavy_atom_records"] for r in rows) == 117, "7D5B: 117-record drift")
    else:
        require(not rows, "7D2V: unexpected altlocs")
    return {"pdb_id": pdb, "target": TARGETS[pdb]["target"], "residue_count": len(rows), "heavy_atom_records_per_uniform_state": sum(r["altloc_states"]["A"]["heavy_atom_records"] for r in rows) if rows else 0, "residues": rows}


def expected_native(atoms: list[dict[str, Any]], pdb: str) -> dict[str, Any]:
    ligand = ligand66F(atoms, pdb)
    states = ["A", "B"] if pdb == "7D5B" else [None]
    inventories = {state or "blank": contacts(uniform_state(atoms, state), ligand) for state in states}
    result = {"pdb_id": pdb, "target": TARGETS[pdb]["target"], "coordinate_frame": "deposited PDB frame; no alignment, averaging or coordinate regeneration", "native_coordinate_sha256": TARGETS[pdb]["coordinate_sha256"], "contact_cutoff_angstrom": 4.5, "state_contact_inventories": inventories, "rmsd_contract": {"metric": "same-frame symmetry-aware exact-mapped native heavy-atom RMSD", "maximum_angstrom": 2.0, "alignment_allowed": False, "reference_substitution_allowed": False, "every_seed_must_pass": True, "seeds": SEEDS, "all_required_native_catalytic_contacts_required": True}}
    if pdb == "7D5B":
        controls = {}
        for resname, resseq, atom_a, atom_b, ligand_atom in [("ILE", "134", "CD1", "CD1", "C3"), ("THR", "245", "CG2", "OG1", "C20")]:
            state_control = {}
            for state, atom_name in [("A", atom_a), ("B", atom_b)]:
                local = [p for p in inventories[state] if p["receptor"]["resname"] == resname and p["receptor"]["resseq"] == resseq]
                selected = [p for p in local if p["receptor"]["atom"] == atom_name and p["ligand_atom"] == ligand_atom]
                state_control[state] = {"contact_pair_count": len(local), "control_atom": atom_name, "control_ligand_atom": ligand_atom, "minimum_control_distance_angstrom": min(p["distance_angstrom"] for p in selected)}
            controls[f"{resname}:{resseq}"] = state_control
        require(controls["ILE:134"]["A"]["contact_pair_count"] == 8 and controls["ILE:134"]["B"]["contact_pair_count"] == 1, "ILE134 contact-count drift")
        require(round(controls["ILE:134"]["A"]["minimum_control_distance_angstrom"], 4) == 3.6606 and round(controls["ILE:134"]["B"]["minimum_control_distance_angstrom"], 4) == 3.7172, "ILE134 minima drift")
        require(controls["THR:245"]["A"]["contact_pair_count"] == controls["THR:245"]["B"]["contact_pair_count"] == 14, "THR245 contact-count drift")
        require(round(controls["THR:245"]["A"]["minimum_control_distance_angstrom"], 4) == 3.3141 and round(controls["THR:245"]["B"]["minimum_control_distance_angstrom"], 4) == 3.4723, "THR245 minima drift")
        result["exact_contact_controls"] = controls
    return result


def expected_waters(atoms: list[dict[str, Any]], pdb: str, receptor: list[dict[str, Any]] | None = None) -> dict[str, Any]:
    ligand = ligand66F(atoms, pdb)
    waters = [a for a in atoms if a["chain"] == "A" and a["resname"] == "HOH" and a["atom"] == "O"]
    require(len({water_id(a) for a in waters}) == len(waters), f"{pdb}: duplicate water identity")
    require(not any(a["altloc"] for a in waters), f"{pdb}: water altloc drift")
    rows = []
    for water in sorted(waters, key=lambda a: int(a["resseq"])):
        positive = water["occupancy"] > 0
        full = water["occupancy"] == 1.0
        ligand_pairs = sorted([{"ligand_atom": a["atom"], "distance_angstrom": dist(water["xyz"], a["xyz"])} for a in ligand if dist(water["xyz"], a["xyz"]) <= 4.5], key=lambda p: (p["ligand_atom"], p["distance_angstrom"])) if positive else []
        minimum = min((dist(water["xyz"], a["xyz"]) for a in ligand), default=None) if positive else None
        receptor_pairs = []
        if receptor is not None and positive:
            for a in receptor:
                if a["element"] == "H": continue
                d = dist(water["xyz"], a["xyz"])
                if d <= 4.5: receptor_pairs.append({"receptor": full_key(a), "distance_angstrom": d})
        receptor_pairs.sort(key=lambda p: (int(p["receptor"]["resseq"]), p["receptor"]["atom"], p["receptor"]["altloc"]))
        membership = "excluded_zero_occupancy" if not positive else "excluded_partial_occupancy" if not full else "displaced" if minimum is not None and minimum <= 5.0 else "retained"
        row = {"water_id": water_id(water), "water_key": full_key(water), "occupancy": water["occupancy"], "occupancy_preserved": True, "native_ligand_min_distance_angstrom": minimum, "native_ligand_contacts_4_5A": ligand_pairs, "native_ligand_clashes_2_2A": [p for p in ligand_pairs if p["distance_angstrom"] <= 2.2], "retention_variant_membership": "retained" if full else "excluded_partial_occupancy" if positive else "excluded_zero_occupancy", "displacement_variant_membership": membership}
        if receptor is not None:
            row["candidate_receptor_min_distance_angstrom"] = min((p["distance_angstrom"] for p in receptor_pairs), default=None)
            row["candidate_receptor_contacts_4_5A"] = receptor_pairs
            row["candidate_receptor_clashes_2_2A"] = [p for p in receptor_pairs if p["distance_angstrom"] <= 2.2]
        rows.append(row)
    full_rows = [r for r in rows if r["occupancy"] == 1.0]
    partial = [r for r in rows if 0 < r["occupancy"] < 1.0]
    displaced = [r for r in full_rows if r["displacement_variant_membership"] == "displaced"]
    summary = {"chain_A_positive_water_count": sum(r["occupancy"] > 0 for r in rows), "full_occupancy_count": len(full_rows), "partial_occupancy_count": len(partial), "zero_occupancy_count": sum(r["occupancy"] <= 0 for r in rows), "full_occupancy_displaced_count": len(displaced), "displacement_cutoff_angstrom": 5.0, "clash_cutoff_angstrom": 2.2, "contact_cutoff_angstrom": 4.5}
    variants = {"deposited_full_occupancy_water_retention": {"retained_water_ids": [r["water_id"] for r in full_rows], "displaced_water_ids": [], "excluded_partial_occupancy_water_ids": [r["water_id"] for r in partial]}, "full_occupancy_water_displacement_sensitivity": {"retained_water_ids": [r["water_id"] for r in full_rows if r["displacement_variant_membership"] == "retained"], "displaced_water_ids": [r["water_id"] for r in displaced], "excluded_partial_occupancy_water_ids": [r["water_id"] for r in partial]}}
    require(summary["chain_A_positive_water_count"] == TARGETS[pdb]["waters"] and summary["full_occupancy_displaced_count"] == TARGETS[pdb]["displaced_waters"], f"{pdb}: water counts drift")
    if pdb == "7D5B":
        require([r["water_key"]["resseq"] for r in partial] == PARTIAL_WATER_IDS, "7D5B: partial-water IDs drift")
        require([r["water_key"]["resseq"] for r in displaced] == DISPLACED_WATER_IDS, "7D5B: displaced-water IDs drift")
        require((summary["full_occupancy_count"], summary["partial_occupancy_count"]) == (342, 13), "7D5B: water occupancy partition drift")
    else:
        require(not partial, "7D2V: unexpected partial waters")
    return {"summary": summary, "variants": variants, "waters": rows}


def expected_diagnostic(atoms: list[dict[str, Any]]) -> dict[str, Any]:
    log = WAVE12 / "provenance" / "7D2V-receptor-pdb2pqr-attempt.log"
    require(sha(log) == DIAGNOSTIC_LOG_SHA256, "Wave 12 diagnostic log hash drift")
    added = [{"atom": m.group(1), "resname": m.group(2), "resseq": m.group(3)} for m in re.finditer(r"Added atom (\S+) to residue (\S+) A (\S+) at coordinates", log.read_text(encoding="utf-8"))]
    require(len(added) == 53, "diagnostic count drift")
    synthetic = [r for r in added if r == {"atom": "OXT", "resname": "ASN", "resseq": "385"}]
    require(len(synthetic) == 1, "terminal OXT drift")
    structural = [r for r in added if r not in synthetic]
    require({f"{r['resname']}:{r['resseq']}:{r['atom']}" for r in structural} == {f"{r['resname']}:{r['resseq']}:{name}" for r in expected_partial(atoms, "7D2V") for name in r["missing_heavy_atoms"]} and len(structural) == 52, "diagnostic/raw defect mismatch")
    return {"schema": "reversible-iris-color-change/bace-receptor-diagnostic-repair/1", "wave12_log": "analysis/bace-verubecestat-redocking-run-2026-12-15/provenance/7D2V-receptor-pdb2pqr-attempt.log", "wave12_log_sha256": DIAGNOSTIC_LOG_SHA256, "tool": "PDB2PQR 3.8.0 diagnostic only", "tool_added_heavy_atom_count": 53, "deposited_unobserved_structural_atom_count": 52, "synthetic_terminal_atoms": synthetic, "structural_defect_atoms_separate_from_terminal_oxt": structural, "native_coordinates_admitted": False, "accepted_for_docking": False, "independent_blocker_count_contribution": 0, "boundary": "diagnostic/model-built atoms are not deposited native coordinates and are not counted as an additional structural defect"}


def expected_blockers(completeness: dict[str, Any], altlocs: dict[str, Any], waters: dict[str, Any]) -> list[dict[str, Any]]:
    blockers = []
    for pdb in TARGETS:
        target = TARGETS[pdb]["target"]
        comp = completeness["targets"][pdb]
        for gap in comp["gap_segments"]:
            if gap["classification"] == "internal_chain_gap":
                blockers.append({"code": "INTERNAL_CHAIN_GAP_NO_CONSERVATIVE_ENVELOPE", "pdb_id": pdb, "target": target, "chain": "A", "range": gap["range"], "residues": gap["unobserved_residues"], "reason": "internal gap lacks deposited segment coordinates, conservative segment-envelope/box analysis and sensitivity control", "evidence": f"analysis/bace-pair-readiness-run-2026-12-15/raw/structures/{pdb}.cif"})
        for residue in comp["partial_residues"]:
            if residue["blocking_under_no_modeled_repair"]:
                blockers.append({"code": "CONTROL_REGION_PARTIAL_HEAVY_ATOMS", "pdb_id": pdb, "target": target, "chain": "A", "residue_id": residue["residue_id"], "missing_heavy_atoms": residue["missing_heavy_atoms"], "regions": residue["regions"], "reason": "observed pocket/flap/10s-loop/native-contact/control-box geometry makes missing deposited atoms preparation-blocking; no model-built repair admitted", "evidence": f"analysis/bace-pair-readiness-run-2026-12-15/raw/structures/{pdb}.cif"})
        if pdb == "7D5B":
            for residue in altlocs["targets"][pdb]["residues"]:
                if residue["classification"] == "native_contact_altloc":
                    blockers.append({"code": "NATIVE_CONTACT_ALTLOC_STATE_UNRESOLVED", "pdb_id": pdb, "target": target, "chain": "A", "residue_id": residue["residue_id"], "altlocs": residue["altlocs"], "reason": "complete 0.5/0.5 A/B states have state-specific native chemistry; no averaging, alphabetical promotion or global-conformer inference", "evidence": "analysis/bace-pair-readiness-run-2026-12-15/raw/structures/7D5B.cif"})
            other = [r["residue_id"] for r in altlocs["targets"][pdb]["residues"] if r["classification"] != "native_contact_altloc"]
            require(len(other) == 13, "13-altloc identity drift")
            blockers.append({"code": "OTHER_ALTLOC_COHERENCE_UNRESOLVED", "pdb_id": pdb, "target": target, "chain": "A", "residue_ids": other, "reason": "13 additional complete 0.5/0.5 altloc residues are audited, not declared irrelevant; global coherence and state admission remain unresolved", "evidence": "analysis/bace-pair-readiness-run-2026-12-15/raw/structures/7D5B.cif"})
            partial = waters["targets"][pdb]["variants"]["deposited_full_occupancy_water_retention"]["excluded_partial_occupancy_water_ids"]
            blockers.append({"code": "PARTIAL_OCCUPANCY_WATERS_NOT_ADMITTED", "pdb_id": pdb, "target": target, "chain": "A", "water_ids": partial, "reason": "13 occupancy-0.5 waters are excluded by full identity in every candidate variant; occupancy is never rewritten to 1.0", "evidence": "analysis/bace-pair-readiness-run-2026-12-15/raw/structures/7D5B.cif"})
    require(len(blockers) == 19, "19-blocker accounting drift")
    return blockers


def expected_candidate(atoms: list[dict[str, Any]], ile: str, thr: str, blocker_indices: list[int]) -> dict[str, Any]:
    selected = local_state(atoms, ile, thr)
    ligand = ligand66F(atoms, "7D5B")
    state_id = f"7D5B__ILE134-{ile}__THR245-{thr}"
    return {"schema": "reversible-iris-color-change/bace-receptor-candidate-state/1", "candidate_state_id": state_id, "pdb_id": "7D5B", "target": "BACE2", "chain": "A", "model_scope": "local deposited-altloc computational candidate only; not an observed global conformer or complete admitted receptor", "selection": {"ILE:134": ile, "THR:245": thr, "other_13_altloc_residues": "excluded_unresolved_not_A_promoted", "blank_altloc_polymer_atoms": "preserved", "coordinate_averaging": False}, "native_coordinate_sha256": TARGETS["7D5B"]["coordinate_sha256"], "native_contacts_4_5A": contacts(selected, ligand), "water_audit": expected_waters(atoms, "7D5B", selected), "eligible": False, "eligible_state_count_contribution": 0, "blocking_blocker_indices": blocker_indices, "no_global_all_A_or_all_B_physical_coherence_claim": True, "docking_executable": False, "docking_run_count": 0}


def derive_documents():
    raw = {pdb: read_raw(pdb) for pdb in TARGETS}
    completeness = {"schema": "reversible-iris-color-change/bace-completeness-inventory/1", "targets": {}}
    altlocs = {"schema": "reversible-iris-color-change/bace-all-altloc-inventory/1", "targets": {}}
    native = {"schema": "reversible-iris-color-change/bace-native-state-contacts/1", "targets": {}}
    waters = {"schema": "reversible-iris-color-change/bace-water-state-policy/1", "targets": {}}
    for pdb, (atoms, residues, missing) in raw.items():
        completeness["targets"][pdb] = expected_completeness(atoms, residues, missing, pdb)
        altlocs["targets"][pdb] = expected_altlocs(atoms, pdb)
        native["targets"][pdb] = expected_native(atoms, pdb)
        water = expected_waters(atoms, pdb)
        water.update({"pdb_id": pdb, "target": TARGETS[pdb]["target"], "chain": "A", "coordinate_frame": "deposited; missing atoms never assigned distances", "xaperone": completeness["targets"][pdb]["xaperone_separate_from_target"], "retained_and_displaced_prove_transferability": False})
        waters["targets"][pdb] = water
    blockers = expected_blockers(completeness, altlocs, waters)
    indices = [i for i, b in enumerate(blockers) if b["pdb_id"] == "7D5B"]
    documents = {"completeness_inventory.json": completeness, "altloc_inventory.json": altlocs, "native_contact_inventory.json": native, "water_policy.json": waters, "diagnostic_repair.json": expected_diagnostic(raw["7D2V"][0])}
    index = []
    for ile, thr in [("A", "A"), ("A", "B"), ("B", "A"), ("B", "B")]:
        candidate = expected_candidate(raw["7D5B"][0], ile, thr, indices)
        state = candidate["candidate_state_id"]
        documents[f"candidate-states/{state}.json"] = candidate
        index.append({"candidate_state_id": state, "path": f"candidate-states/{state}.json", "selection": candidate["selection"], "eligible": False, "blocking_blocker_indices": indices, "docking_run_count": 0})
    documents["candidate_state_index.json"] = {"schema": "reversible-iris-color-change/bace-candidate-state-index/1", "candidate_state_count": 4, "eligible_state_count": 0, "candidate_states": index}
    documents["blockers.json"] = {"schema": "reversible-iris-color-change/bace-receptor-state-blockers/1", "status": "PREPARATION_BLOCKED", "acceptance_passed": False, "independent_structural_blocker_count": 19, "diagnostic_repair_included_as_independent_blocker": False, "blockers": blockers}
    documents["run_manifest.json"] = {"schema": "reversible-iris-color-change/bace-receptor-state-run-manifest/1", "wave": 13, "date": "2026-12-16", "base_commit": BASE_COMMIT, "branch": BRANCH, "status": "PREPARATION_BLOCKED", "candidate_state_count": 4, "eligible_state_count": 0, "executable_planned_run_count": 0, "planned_runs": [], "actual_run_count": 0, "completed_run_count": 0, "failed_run_count": 0, "docking_executed": False, "docking_engine_invoked": False, "modes": [], "scores": [], "rmsd_values": [], "candidate_promotion_allowed": False, "mechanism_pair_docking_allowed": False, "acceptance": {"same_frame_native_heavy_atom_RMSD_max_angstrom": 2.0, "alignment_allowed": False, "reference_substitution_allowed": False, "all_required_native_catalytic_contacts": True, "every_seed": SEEDS, "passed": False}, "historical_wave12": {"manifest": "analysis/bace-verubecestat-redocking-run-2026-12-15/run_manifest.json", "manifest_sha256": WAVE12_MANIFEST_SHA256, "planned_run_count": 80, "actual_run_count": 0, "manifest_unchanged": True}, "blockers": blockers, "next_scope_permitted": False}
    documents["raw_outputs/no_docking_runs.json"] = {"schema": "reversible-iris-color-change/bace-receptor-state-no-runs/1", "status": "PREPARATION_BLOCKED", "eligible_state_count": 0, "executable_planned_run_count": 0, "docking_executed": False, "run_count": 0, "modes": [], "scores": [], "rmsd_values": [], "blocker_codes": [b["code"] for b in blockers], "reason": "structural completeness, altloc coherence and water-occupancy policy gates fail closed; no candidate or mechanism-pair docking"}
    return documents


def expected_report_text(completeness: dict[str, Any], altlocs: dict[str, Any], waters: dict[str, Any], native: dict[str, Any], blockers: list[dict[str, Any]]) -> str:
    """Independently render the canonical report from raw-derived documents."""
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


def expected_commands() -> dict[str, Any]:
    return {
        "schema": "reversible-iris-color-change/bace-receptor-state-commands/1",
        "scientific_driver": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/run_bace_receptor_state_policy.py --execute",
        "receipt_regeneration": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/run_bace_receptor_state_policy.py --finalize",
        "standalone_verifier": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_bace_receptor_state_policy.py --receipt-sha256 <release-receipt-sha256> --json",
        "focused_tests": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -m unittest analysis.test_bace_receptor_state_policy -v",
        "external_pin": ".github/workflows/bace-receptor-state-policy.yml contains the final literal receipt SHA-256",
        "mutation_test_pin_policy": "in-process no-pin calls are temporary mutation tests only; production CLI always requires --receipt-sha256",
    }


def assert_no_unsupported_claims(text: str, label: str) -> None:
    """Match affirmative clauses locally; earlier negative clauses never exempt later ones."""
    normalized = re.sub(r"\s+", " ", text.lower())
    strong_clauses = re.split(r"[.!?;\n]+|\b(?:but|however|nevertheless|nonetheless|yet)\b", normalized)
    micro_clauses = [micro for clause in strong_clauses for micro in clause.split(",")]
    claim_item = r"(?:pose\s+recovery|affinity|selectivity|iris\s+efficacy|safety|reversibility|pharmacokinetics|pk|tissue\s+distribution)"
    claim_pattern = claim_item + r"(?:\s*,\s*" + claim_item + r")*(?:\s*,?\s*(?:and|or)\s*" + claim_item + r")?\s+(?:established|validated|achieved|confirmed|demonstrated|passed|successful)\b"
    patterns = [
        r"\b(?:docking|redocking)\s+(?:succeeded|successful|completed|validated|passed)\b",
        r"\b(?:docking|redocking)\s+(?:was|is)\s+(?:succeeded|successful|completed|validated|passed)\b",
        claim_pattern,
        r"\b(?:safe|harmless)\s+(?:for|in)\s+(?:humans?|animals?)\b",
        r"\b(?:safe|harmless)\s+for\s+(?:human|animal|clinical)\s+use\b",
        r"\brecommended\s+for\s+(?:clinical|human|animal)\s+use\b",
        r"\brecommended\s+(?:dose|doses|dosing|regimen|regimens)\b",
        r"\b(?:dose|doses|dosing|regimen|regimens)\s+(?:recommended|established|validated|confirmed)\b",
        r"\bclinical\s+(?:readiness|use)\s+(?:established|validated|confirmed|demonstrated)\b",
        r"\bclinically\s+ready\b",
    ]

    def check(clause: str, pattern: str) -> None:
        for match in re.finditer(pattern, clause):
            # Only an immediately adjacent local negator can qualify a match;
            # no prefix window crosses commas, semicolons, or contrast clauses.
            prefix = clause[:match.start()].strip()
            if re.search(r"(?:^|\s)(?:no|not|never|without)$", prefix):
                continue
            raise ValueError(f"unsupported affirmative claim in {label}: {match.group(0)}")

    for clause in strong_clauses:
        # Preserve comma-separated lists for the shared-predicate pattern.
        check(clause, claim_pattern)
    for clause in micro_clauses:
        for pattern in patterns:
            check(clause, pattern)


def validate_public_documentation(repo_root: Path, expected_receipt_sha256: str | None = None) -> None:
    root = repo_root.resolve()
    root_readme = root / "README.md"
    analysis_readme = root / "analysis" / "README.md"
    workflow = root / ".github" / "workflows" / "bace-receptor-state-policy.yml"
    report = root / "analysis" / "bace-receptor-state-policy-run-2026-12-16" / "BACE_RECEPTOR_STATE_POLICY.md"
    for path in [root_readme, analysis_readme, workflow, report]:
        require(path.is_file() and path.stat().st_size > 0, f"required public documentation/link target missing: {path}")
    root_text = root_readme.read_text(encoding="utf-8")
    analysis_text = analysis_readme.read_text(encoding="utf-8")
    workflow_text = workflow.read_text(encoding="utf-8")
    require("(analysis/bace-receptor-state-policy-run-2026-12-16/BACE_RECEPTOR_STATE_POLICY.md)" in root_text, "root README Wave 13 report link drift")
    require("(bace-receptor-state-policy-run-2026-12-16/BACE_RECEPTOR_STATE_POLICY.md)" in analysis_text, "analysis README Wave 13 report link drift")
    required_root = ["Wave 13", "PREPARATION_BLOCKED", "0 eligible states, 0 executable planned runs and 0 docking runs", "19 structural blockers", "LEU126 CD1/CD2", "117 records per uniform state", "Wave 12 remains historically 80 planned/0 actual", "14/85/21", "No docking, pose recovery, affinity/selectivity, iris efficacy, safety, reversibility, PK, clinical readiness, dose/regimen or human/animal-use recommendation is established."]
    required_analysis = ["Wave 13", "PREPARATION_BLOCKED", "0` eligible states, `0` executable planned runs and `0` docking runs", "19` structural blockers", "LEU126 CD1/CD2", "117` heavy-atom records per uniform state", "Wave 12 remains `80` planned/`0` actual", "14/85/21", "No docking, pose recovery, affinity/selectivity, iris efficacy, safety, reversibility, PK, clinical readiness, dose/regimen or human/animal-use claim is made."]
    require(all(fragment in root_text for fragment in required_root), "root README required Wave 13 claims/link boundaries drift")
    require(all(fragment in analysis_text for fragment in required_analysis), "analysis README required Wave 13 claims/link boundaries drift")
    analysis_pins = re.findall(r"analysis/verify_bace_receptor_state_policy\.py\s*\\?\s*--receipt-sha256 ([0-9a-f]{64})", analysis_text)
    anchored_commands = re.findall(r"(?m)^[ \t]*run:[ \t]*(python -B analysis/verify_bace_receptor_state_policy\.py --receipt-sha256 ([0-9a-f]{64}) --json)[ \t]*$", workflow_text)
    anchored_tests = re.findall(r"(?m)^[ \t]*run:[ \t]*(python -B -m unittest analysis\.test_bace_receptor_state_policy -v)[ \t]*$", workflow_text)
    require(len(anchored_commands) == len(anchored_tests) == 1, "CI must contain one anchored standalone verifier run and one anchored focused-test run")
    workflow_pins = [anchored_commands[0][1]]
    require(len(analysis_pins) == len(workflow_pins) == 1 and analysis_pins[0] == workflow_pins[0], "analysis README/CI receipt pin agreement drift")
    documented_pin = analysis_pins[0]
    if expected_receipt_sha256 is not None:
        require(documented_pin == expected_receipt_sha256, "external receipt SHA does not match analysis README/CI pin")
    require("analysis/verify_bace_receptor_state_policy.py" in analysis_text and "analysis.test_bace_receptor_state_policy" in analysis_text and f"--receipt-sha256 {documented_pin}" in analysis_text, "analysis README verifier/test/pin command drift")
    require(anchored_commands[0][0] == f"python -B analysis/verify_bace_receptor_state_policy.py --receipt-sha256 {documented_pin} --json", "CI standalone verifier command/pin drift")
    assert_no_unsupported_claims(root_text, "root README")
    assert_no_unsupported_claims(analysis_text, "analysis README")


def verify_dossier(dossier: Path = DEFAULT_DOSSIER, repo_root: Path = REPO_ROOT, expected_receipt_sha256: str | None = None) -> dict[str, Any]:
    dossier = dossier.resolve()
    receipt_path = dossier / "receipt.json"
    receipt_sha = sha(receipt_path)
    if expected_receipt_sha256 is not None:
        require(valid_hash(expected_receipt_sha256), "expected receipt SHA-256 must be 64 lowercase hexadecimal characters")
        require(receipt_sha == expected_receipt_sha256, "receipt SHA-256 mismatch")
    receipt = load_schema(dossier, "receipt.json")
    require(receipt["base_commit"] == BASE_COMMIT and receipt["branch"] == BRANCH and receipt["status"] == "PREPARATION_BLOCKED", "receipt identity/status drift")
    require([receipt[k] for k in ["candidate_state_count", "eligible_state_count", "executable_planned_run_count", "actual_run_count"]] == [4, 0, 0, 0] and receipt["docking_executed"] is False, "receipt state/run accounting drift")
    require(receipt["native_ligand"] == {"name": "verubecestat", "ccd_id": "66F"} and receipt["acceptance_passed"] is False and receipt["candidate_promotion_allowed"] is False and receipt["mechanism_pair_docking_allowed"] is False, "receipt scope/promotion drift")
    require(receipt["historical_wave12"] == {"manifest_sha256": WAVE12_MANIFEST_SHA256, "planned_run_count": 80, "actual_run_count": 0, "manifest_unchanged": True}, "Wave 12 preservation claim drift")
    require(receipt["unified_wave_accounting"] == {"additive_structural_policy_receipt": True, "included_in_unified_numerical_wave_count": False, "existing_unified_counts_expected": {"runs": 14, "outputs": 85, "tracked_input_pins": 21}, "unified_wave_receipt_counts_modified": False}, "unified accounting drift")
    require(receipt["claim_flags"] == {"structural_policy_defined": True, "docking": False, "pose_recovery": False, "affinity": False, "selectivity": False, "iris_efficacy": False, "safety": False, "reversibility": False, "pharmacokinetics": False, "clinical_readiness": False, "dose_or_regimen": False, "human_or_animal_use_recommendation": False}, "claim boundary drift")
    actual_files = {p.relative_to(dossier).as_posix() for p in dossier.rglob("*") if p.is_file() and p != receipt_path}
    nested_receipts = sorted(relative for relative in actual_files if Path(relative).name == "receipt.json")
    for relative in nested_receipts:
        nested = load_strict(dossier / relative)
        require(isinstance(nested, dict) and nested.get("schema") == receipt["schema"] and set(nested) == set(receipt), f"nested receipt schema drift: {relative}")
        require(nested.get("status") == "PREPARATION_BLOCKED" and nested.get("docking_executed") is False and [nested.get(key) for key in ["candidate_state_count", "eligible_state_count", "executable_planned_run_count", "actual_run_count"]] == [4, 0, 0, 0], f"nested receipt execution/count drift: {relative}")
    actual_dirs = {p.relative_to(dossier).as_posix() for p in dossier.rglob("*") if p.is_dir()}
    require(sha_bytes("\n".join(sorted(actual_files)).encode()) == EXPECTED_FILE_SET_SHA256 and sha_bytes("\n".join(sorted(actual_dirs)).encode()) == EXPECTED_DIRECTORY_SET_SHA256, "verifier-owned file/directory inventory pins drift")
    require(receipt["expected_file_inventory"] == sorted(actual_files) and set(receipt["outputs"]) == actual_files, "receipt inventory drift")
    for relative, expected in receipt["outputs"].items():
        path = (dossier / relative).resolve()
        require(relative and not relative.startswith("/") and ".." not in Path(relative).parts and path.is_relative_to(dossier) and path.is_file() and path.stat().st_size > 0 and expected == meta(path), f"missing/empty/hash-drift output: {relative}")
    require(set(receipt["analysis_sources"]) == SOURCE_SCRIPTS, "analysis source inventory drift")
    for relative, digest in receipt["analysis_sources"].items():
        path = (repo_root / relative).resolve()
        require(path.is_file() and valid_hash(digest) and sha(path) == digest, f"analysis source hash drift: {relative}")
    validate_public_documentation(repo_root, expected_receipt_sha256)
    for relative in SCHEMAS:
        if relative != "receipt.json":
            load_schema(dossier, relative)
    require(sha(dossier / "BACE_RECEPTOR_STATE_POLICY.md") == EXPECTED_REPORT_SHA256 and sha(dossier / "policy.json") == EXPECTED_POLICY_SHA256, "verifier-owned report/policy hash drift")
    commands = load_schema(dossier, "provenance/commands.json")
    require(commands == expected_commands(), "exact command provenance drift")
    execution = load_strict(dossier / "provenance" / "scientific-driver-execution.log")
    require(execution == {"actual_runs": 0, "blockers_verified_by_driver": 19, "candidate_states": 4, "docking_executed": False, "eligible_states": 0, "executable_planned_runs": 0, "repair_or_receptor_conversion_invoked": False, "software_installed": False, "status": "PREPARATION_BLOCKED"}, "scientific-driver execution semantics drift")
    environment = load_schema(dossier, "provenance/environment.json")
    require(environment["python"] == platform.python_version() and environment["implementation"] == "Python standard library only" and environment["repo_venv_required_for_tests"] is True and all(environment[k] is False for k in ["software_installed", "network_access", "docking_engine_invoked", "repair_or_receptor_conversion_invoked", "regen_workbench_files_modified", "other_repositories_modified"]), "environment/Python/no-run provenance drift")
    provenance = load_schema(dossier, "source_provenance.json")
    expected_provenance = {
        "schema": "reversible-iris-color-change/bace-receptor-source-provenance/1",
        "structures": {pdb: {"raw_mmcif": f"analysis/bace-pair-readiness-run-2026-12-15/raw/structures/{pdb}.cif", "raw_mmcif_sha256": TARGETS[pdb]["raw_sha256"], "reference_pose": f"analysis/bace-pair-readiness-run-2026-12-15/reference-poses/{pdb}_66F.sdf", "reference_pose_sha256": TARGETS[pdb]["pose_sha256"], "native_coordinate_sha256": TARGETS[pdb]["coordinate_sha256"], "frame": "Wave 11 deposited native 66F frame"} for pdb in TARGETS},
        "wave12_manifest_sha256": WAVE12_MANIFEST_SHA256, "wave12_planned_run_count": 80, "wave12_actual_run_count": 0,
        "diagnostic_log_sha256": DIAGNOSTIC_LOG_SHA256, "raw_structure_modifications": False,
        "wave11_or_wave12_artifacts_modified": False, "network_access": False, "software_installed": False,
        "docking_engine_invoked": False, "repair_or_receptor_conversion_invoked": False,
    }
    require(provenance == expected_provenance, "source provenance/frame/no-run semantics drift")
    historical = load_strict(WAVE12 / "run_manifest.json")
    require(sha(WAVE12 / "run_manifest.json") == WAVE12_MANIFEST_SHA256 and historical["planned_run_count"] == 80 and historical["run_count"] == 0, "historical Wave 12 manifest changed")
    policy = load_schema(dossier, "policy.json")
    require(policy["status"] == "PREPARATION_BLOCKED" and policy["docking_executed"] is False and policy["claim_boundaries"] == receipt["claim_flags"], "policy status/claims drift")
    require(policy["unchanged_redocking_gates"] == {"same_frame_native_heavy_atom_RMSD_max_angstrom": 2.0, "symmetry_aware_exact_mapping": True, "alignment_allowed": False, "reference_pose_substitution_allowed": False, "all_required_native_catalytic_contacts": True, "every_seed": SEEDS, "affinity_score_is_pose_validation": False}, "unchanged redocking gates drift")
    require({row["locator"] for row in policy["method_sources"]} == {row["locator"] for row in [
        {"locator": "https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_atom_site.label_alt_id.html"}, {"locator": "https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_atom_site.occupancy.html"}, {"locator": "https://doi.org/10.1002/pro.4001"}, {"locator": "https://elifesciences.org/articles/90606"}, {"locator": "https://pdb2pqr.readthedocs.io/en/latest/using/examples.html"}, {"locator": "https://pdb2pqr.readthedocs.io/en/latest/using/algorithms.html"}, {"locator": "https://salilab.org/modeller/manual/node17.html"}, {"locator": "https://doi.org/10.1110/ps.9.9.1753"}, {"locator": "https://doi.org/10.1021/ci700285e"}, {"locator": "https://doi.org/10.1186/s13321-019-0362-7"}, {"locator": "https://doi.org/10.1039/D3SC04185A"}, {"locator": "https://doi.org/10.1002/pro.3330"}]} and policy["citation_boundary"] == "method citations explain controls and limitations; none validates these receptor states", "method-source/citation boundary drift")
    derived = derive_documents()
    for relative, expected in derived.items():
        require(load_schema(dossier, relative) == expected, f"independently rederived structural document drift: {relative}")
    blockers = derived["blockers.json"]["blockers"]
    manifest = derived["run_manifest.json"]
    require(manifest["blockers"] == blockers and derived["raw_outputs/no_docking_runs.json"]["blocker_codes"] == [b["code"] for b in blockers], "manifest/no-run blocker consistency drift")
    require(receipt["independent_structural_blocker_count"] == len(blockers) == 19, "receipt blocker count drift")
    for pdb in TARGETS:
        require(receipt["structure_identity_pins"][pdb] == {"raw_mmcif_sha256": TARGETS[pdb]["raw_sha256"], "reference_pose_sha256": TARGETS[pdb]["pose_sha256"], "native_coordinate_sha256": TARGETS[pdb]["coordinate_sha256"]}, f"{pdb}: receipt structure pins drift")
        require(provenance["structures"][pdb]["raw_mmcif_sha256"] == TARGETS[pdb]["raw_sha256"] and provenance["structures"][pdb]["reference_pose_sha256"] == TARGETS[pdb]["pose_sha256"] and provenance["structures"][pdb]["native_coordinate_sha256"] == TARGETS[pdb]["coordinate_sha256"], f"{pdb}: provenance structure pins drift")
    report = (dossier / "BACE_RECEPTOR_STATE_POLICY.md").read_text(encoding="utf-8")
    require(report == expected_report_text(derived["completeness_inventory.json"], derived["altloc_inventory.json"], derived["water_policy.json"], derived["native_contact_inventory.json"], blockers), "independently rendered canonical report drift")
    require("Status: PREPARATION_BLOCKED" in report and "eligible states: 0" in report and "actual docking runs: 0" in report and "LEU126 CD1/CD2" in report and "not observed global conformers" in report and "Neither proves transferability" in report, "report required-boundary text drift")
    assert_no_unsupported_claims(report, "generated report")
    return {"ok": True, "receipt_sha256": receipt_sha, "status": "PREPARATION_BLOCKED", "candidate_states": 4, "eligible_states": 0, "executable_planned_runs": 0, "actual_runs": 0, "docking_executed": False, "blockers_verified": len(blockers), "files_verified": len(receipt["outputs"]) + 1, "candidate_promotion_allowed": False}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dossier", type=Path, default=DEFAULT_DOSSIER)
    parser.add_argument("--receipt-sha256", required=True)
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()
    print(json.dumps(verify_dossier(args.dossier, expected_receipt_sha256=args.receipt_sha256), indent=2))


if __name__ == "__main__":
    main()
