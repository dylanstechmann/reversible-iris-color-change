#!/usr/bin/env python3
"""Synthetic fixture builder and mutation self-test suite for Wave28 verification.

Separated from verify_bace_wave28_four_state_control.py so production verification
stays focused while --self-test and unit tests exercise every fail-closed invariant.
"""
from __future__ import annotations

import copy
import json
import math
import shutil
import tempfile
import zipfile
from pathlib import Path
from typing import Any

import verify_bace_wave28_four_state_control as _v

REPO_ROOT = _v.REPO_ROOT
POLICY_REL = _v.POLICY_REL
DEFAULT_DOSSIER_REL = _v.DEFAULT_DOSSIER_REL
expected_zip_members = _v.expected_zip_members
PASS_STATUS = _v.PASS_STATUS
FAIL_STATUS = _v.FAIL_STATUS
PENDING_STATUS = _v.PENDING_STATUS
SMOKE_FAIL_STATUS = _v.SMOKE_FAIL_STATUS
INTEGRITY_FAIL_STATUS = _v.INTEGRITY_FAIL_STATUS
STATES = _v.STATES
NEW_STATES = _v.NEW_STATES
SEEDS = _v.SEEDS
EXPECTED_CAPS = _v.EXPECTED_CAPS
EXPECTED_VINA = _v.EXPECTED_VINA
TRUSTED_START_BALANCE = _v.TRUSTED_START_BALANCE
sha256_bytes = _v.sha256_bytes
sha256_file = _v.sha256_file
json_bytes = _v.json_bytes
strict_json_load = _v.strict_json_load
expected_altloc_composition = _v.expected_altloc_composition
expected_selection = _v.expected_selection
parse_pdbqt_models = _v.parse_pdbqt_models
parse_ligand_pdbqt_identity = _v.parse_ligand_pdbqt_identity
reference_geometry = _v.reference_geometry
receptor_coords_from_file = _v.receptor_coords_from_file
recompute_mode = _v.recompute_mode
compute_mechanism_summary = _v.compute_mechanism_summary
json_diff_paths = _v.json_diff_paths
review_correction_allowed_paths = _v.review_correction_allowed_paths
verify_dossier = _v.verify_dossier


def build_synthetic_fixture(base_dir: Path) -> dict[str, Any]:
    """Deterministic synthetic repo + complete passing dossier for self-tests."""
    repo = Path(base_dir) / "repo"
    analysis = repo / "analysis"
    analysis.mkdir(parents=True, exist_ok=True)

    def put(rel: str, data: bytes) -> Path:
        path = repo / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
        return path

    def put_json(rel: str, obj: Any) -> Path:
        return put(rel, json_bytes(obj))

    def cif_row(serial, resname, resseq, atom, alt, element, x, y, z, occ=1.0):
        return {
            "group_PDB": "ATOM", "id": str(serial), "type_symbol": element,
            "label_atom_id": atom, "label_alt_id": alt or ".", "label_comp_id": resname,
            "label_asym_id": "A", "label_entity_id": "1", "label_seq_id": str(resseq),
            "pdbx_PDB_ins_code": "?", "Cartn_x": f"{x:.3f}", "Cartn_y": f"{y:.3f}",
            "Cartn_z": f"{z:.3f}", "occupancy": f"{occ:.2f}", "B_iso_or_equiv": "20.00",
            "pdbx_PDB_model_num": "1", "auth_seq_id": str(resseq),
            "auth_comp_id": resname, "auth_asym_id": "A",
        }

    rows = []
    serial = 1
    ile_atoms = [("N", "N", 0.0, 0.0, 0.0), ("CA", "C", 1.45, 0.0, 0.0), ("C", "C", 2.0, 1.4, 0.0), ("O", "O", 1.9, 2.5, 0.0), ("CB", "C", 1.8, -0.7, 1.2), ("CG1", "C", 1.2, -2.0, 1.2), ("CG2", "C", 3.2, -0.8, 1.3), ("CD1", "C", 2.0, -2.9, 2.1)]
    thr_atoms = [("N", "N", 10.0, 0.0, 0.0), ("CA", "C", 11.45, 0.0, 0.0), ("C", "C", 12.0, 1.4, 0.0), ("O", "O", 11.9, 2.5, 0.0), ("CB", "C", 11.8, -0.7, 1.2), ("OG1", "O", 11.2, -2.0, 1.2), ("CG2", "C", 13.2, -0.8, 1.3)]
    for resname, resseq, atoms in (("ILE", 134, ile_atoms), ("THR", 245, thr_atoms)):
        for alt in ("A", "B"):
            shift = 0.0 if alt == "A" else 0.35
            for name, elem, x, y, z in atoms:
                side = shift if name in {"CG1", "CG2", "CD1", "OG1"} else 0.0
                rows.append(cif_row(serial, resname, resseq, name, alt, elem, x + side, y + side, z, 0.50))
                serial += 1
    for index in range(13):
        resseq = 100 + index
        for alt in ("A", "B"):
            rows.append(cif_row(serial, "SER", resseq, "CA", alt, "C", 30.0 + index * 2.0 + (0.5 if alt == "B" else 0.0), 0.0, 0.0, 0.50))
            serial += 1
    asp48_atoms = [("N", "N", 20.0, 0.0, 0.0), ("CA", "C", 21.0, 0.0, 0.0), ("C", "C", 21.5, 1.0, 0.0), ("O", "O", 21.0, 2.0, 0.0), ("CB", "C", 21.5, -1.0, 0.0), ("OD1", "O", 23.0, 2.5, 0.0), ("OD2", "O", 23.0, 3.5, 0.0)]
    asp241_atoms = [("N", "N", 40.0, 0.0, 0.0), ("CA", "C", 41.0, 0.0, 0.0), ("C", "C", 41.5, 1.0, 0.0), ("O", "O", 41.0, 2.0, 0.0), ("CB", "C", 41.5, -1.0, 0.0), ("OD1", "O", 19.0, 2.5, 0.0), ("OD2", "O", 19.0, 3.5, 0.0)]
    for resname, resseq, atoms in (("ASP", 48, asp48_atoms), ("ASP", 241, asp241_atoms)):
        for name, elem, x, y, z in atoms:
            rows.append(cif_row(serial, resname, resseq, name, "", elem, x, y, z, 1.00))
            serial += 1
    rows.append(cif_row(serial, "GLY", 300, "CA", "", "C", 50.0, 0.0, 0.0, 1.00))
    columns = list(rows[0].keys())
    cif_lines = ["data_SYNTH", "#", "_atom_site.group_PDB"] + [f"_atom_site.{c}" for c in columns[1:]]
    for row in rows:
        cif_lines.append(" ".join(str(row[c]) for c in columns))
    cif_lines.append("#")
    raw_rel = "analysis/bace-pair-readiness-run-2026-12-15/raw/structures/7D5B.cif"
    raw_path = put(raw_rel, ("\n".join(cif_lines) + "\n").encode())
    state_records = []
    var_hash = {}
    for resname, resseq, label_seq, atoms in (("ILE", "134", "122", ile_atoms), ("THR", "245", "233", thr_atoms)):
        for alt in ("A", "B"):
            h = sha256_bytes(f"coord:{resname}:{resseq}:{alt}".encode())
            var_hash[(resname, alt)] = h
            state_records.append({
                "state_id": f"7D5B:1:A:{resname}:{resseq}:{alt}", "entry": "7D5B", "auth_chain": "A",
                "auth_resname": resname, "auth_seq": resseq, "label_seq": label_seq, "altloc": alt,
                "atom_count": len(atoms), "positive_heavy_atom_count": len(atoms),
                "required_heavy_atom_names": sorted(a[0] for a in atoms), "coordinate_sha256": h,
                "occupancies": [0.5], "occupancy_rewritten": False, "coordinate_averaged": False,
                "altloc_union": False, "A_promoted": False,
                "all_atom_geometry_status": "UNRESOLVED_HYDROGENS_NOT_GENERATED",
                "atom_keys": [{"entry": "7D5B", "auth_chain": "A", "auth_resname": resname, "auth_seq": resseq, "label_resname": resname, "label_seq": label_seq, "altloc": alt, "atom": a[0], "group": "ATOM", "entity_id": "1", "model": "1", "insertion_code": "", "label_chain": "A"} for a in atoms],
                "atoms": [],
            })
    local_rel = "analysis/bace2-experimental-state-geometry-run-2026-12-21/local_state_geometry.json"
    put_json(local_rel, {"schema": "reversible-iris-color-change/bace2-experimental-state-geometry/1", "records": state_records})
    ligand_pdbqt = (
        "REMARK INDEX MAP 1 1 2 2 3 3 4 4\n"
        "ATOM      1  C   UNL     1      18.500   2.000   0.000  1.00  0.00    +0.000 A \n"
        "ATOM      2  N8  UNL     1      20.500   2.000   0.000  1.00  0.00    +0.000 N \n"
        "ATOM      3  N9  UNL     1      21.500   2.000   0.000  1.00  0.00    +0.000 N \n"
        "ATOM      4  O   UNL     1      22.500   2.000   0.000  1.00  0.00    +0.000 OA\nEND\n"
    )
    put("analysis/bace-verubecestat-redocking-run-2026-12-15/prepared_ligand/7D5B_66F_native.pdbqt", ligand_pdbqt.encode())
    ref_json = {"atoms": [
        {"atom": "C1", "xyz": [18.5, 2.0, 0.0]}, {"atom": "N8", "xyz": [20.5, 2.0, 0.0]},
        {"atom": "N9", "xyz": [21.5, 2.0, 0.0]}, {"atom": "O1", "xyz": [22.5, 2.0, 0.0]},
    ]}
    put_json("analysis/bace-pair-readiness-run-2026-12-15/reference-poses/7D5B_66F.json", ref_json)
    put("analysis/bace-pair-readiness-run-2026-12-15/reference-poses/7D5B_66F.sdf", b"synthetic-sdf\n$$$$\n")
    required = [
        {"receptor": {"chain": "A", "resname": "ASP", "resseq": "241", "atom": "OD1", "altloc": ""}, "ligand_atom": "N9", "recovery_cutoff_angstrom": 4.0},
        {"receptor": {"chain": "A", "resname": "ASP", "resseq": "241", "atom": "OD2", "altloc": ""}, "ligand_atom": "N9", "recovery_cutoff_angstrom": 4.0},
        {"receptor": {"chain": "A", "resname": "ASP", "resseq": "48", "atom": "OD1", "altloc": ""}, "ligand_atom": "N8", "recovery_cutoff_angstrom": 4.0},
        {"receptor": {"chain": "A", "resname": "ASP", "resseq": "48", "atom": "OD1", "altloc": ""}, "ligand_atom": "N9", "recovery_cutoff_angstrom": 4.0},
        {"receptor": {"chain": "A", "resname": "ASP", "resseq": "48", "atom": "OD2", "altloc": ""}, "ligand_atom": "N8", "recovery_cutoff_angstrom": 4.0},
        {"receptor": {"chain": "A", "resname": "ASP", "resseq": "48", "atom": "OD2", "altloc": ""}, "ligand_atom": "N9", "recovery_cutoff_angstrom": 4.0},
    ]
    native_base = [{"receptor": c["receptor"], "ligand_atom": c["ligand_atom"]} for c in required]
    native_a = native_base + [
        {"receptor": {"chain": "A", "resname": "ILE", "resseq": "134", "atom": "CD1", "altloc": "A"}, "ligand_atom": "C1"},
        {"receptor": {"chain": "A", "resname": "ILE", "resseq": "134", "atom": "CG2", "altloc": "A"}, "ligand_atom": "C1"},
        {"receptor": {"chain": "A", "resname": "THR", "resseq": "245", "atom": "CG2", "altloc": "A"}, "ligand_atom": "O1"},
    ]
    native_b = native_base + [
        {"receptor": {"chain": "A", "resname": "ILE", "resseq": "134", "atom": "CD1", "altloc": "B"}, "ligand_atom": "C1"},
        {"receptor": {"chain": "A", "resname": "THR", "resseq": "245", "atom": "OG1", "altloc": "B"}, "ligand_atom": "O1"},
    ]
    put_json("analysis/bace-verubecestat-redocking-run-2026-12-15/native-contact-reports/7D5B-native-contact-report.json", {"schema": "reversible-iris-color-change/bace-verubecestat-native-contact-report/2", "pdb_id": "7D5B", "target": "BACE2", "native_contact_sets": {"A": native_a, "B": native_b}, "required_catalytic_contacts": required})
    put_json("analysis/bace-verubecestat-redocking-run-2026-12-15/box_definitions.json", {"schema": "reversible-iris-color-change/bace-verubecestat-boxes/2", "targets": {"7D5B": {"center_angstrom": [21.340535714285714, -8.62042857142857, -17.580964285714284], "size_angstrom": [26.0, 26.0, 26.0]}}})
    put_json("analysis/bace-compound-triage-policy.json", {"synthetic": "wave22_policy"})
    put_json("analysis/bace-compound-triage-run-2026-12-22/receipt.json", {"synthetic": "wave22_receipt"})
    put_json("analysis/program-cost-planning-run-2026-12-24/receipt.json", {"synthetic": "wave26_receipt"})
    put("analysis/run_bace_compound_triage.py", b"# synthetic Wave22 selection source stub\n")
    put_json("analysis/bace_wave27_native_control_policy.json", {"synthetic": "wave27_policy"})
    put_json("analysis/bace-wave27-native-control-run-2026-12-24/receipt.json", {"synthetic": "wave27_receipt"})
    # Wave27 source runs.
    wave27_runs = []
    wave27_root = "analysis/bace-wave27-native-control-run-2026-12-24/native_control"
    for seed in SEEDS:
        chunk_name = "wave27_native_chunk3" if seed in (20261215, 20261216) else "wave27_native_chunk4"
        pose_rel = f"{wave27_root}/{chunk_name}/poses/7D5B_seed{seed}_poses.pdbqt"
        pose_lines = []
        for model_idx in (1, 2):
            pose_lines.append(f"MODEL {model_idx}")
            pose_lines.append("REMARK INDEX MAP 1 1 2 2 3 3 4 4")
            pose_lines.append("REMARK VINA RESULT: -9.000 0.000 0.000")
            dx = 0.01 * (model_idx - 1)
            for idx, (name, x, ad_type) in enumerate((("C", 18.5, "A"), ("N8", 20.5, "N"), ("N9", 21.5, "N"), ("O", 22.5, "OA")), start=1):
                pose_lines.append(f"ATOM  {idx:5d} {name:<3s} UNL     1    {x + dx:8.3f}{2.0:8.3f}{0.0:8.3f}  1.00  0.00    +0.000 {ad_type:<2s}")
            pose_lines.append("ENDMDL")
        pose_lines.append("END")
        pose_path = put(pose_rel, ("\n".join(pose_lines) + "\n").encode())
        legacy = {k: v for k, v in EXPECTED_VINA.items() if k not in {"sf_name", "version"}}
        log_doc = {"target": "7D5B", "seed": seed, "status": "completed", "error": None, "elapsed_seconds": 1.0, "settings": legacy, "energies": [[-9.0, 0.0, 0.0, 0.0, 0.0], [-8.9, 0.1, 0.0, 0.0, 0.0]], "mode_count": 2, "receptor": "7D5B_proxy.pdbqt", "ligand": "7D5B_66F_native.pdbqt", "pose": pose_path.name}
        log_rel = f"{wave27_root}/{chunk_name}/logs/7D5B_seed{seed}.log"
        log_path = put_json(log_rel, log_doc)
        summary_rel = f"{wave27_root}/{chunk_name}/native_summary.json"
        summary_path = repo / summary_rel
        summary_doc = strict_json_load(summary_path) if summary_path.is_file() else {"schema": "reversible-iris-color-change/bace-wave27-native-chunk/1", "stage": "native", "chunk": chunk_name, "settings": legacy, "runs": []}
        summary_doc["runs"].append({"target": "7D5B", "seed": seed, "status": "completed", "settings": legacy, "pose_file": pose_path.name, "pose_sha256": sha256_file(pose_path), "mode_count": 2, "energies": log_doc["energies"]})
        put_json(summary_rel, summary_doc)
        wave27_runs.append({"chunk": chunk_name, "seed": seed, "pose_rel": pose_rel, "log_rel": log_rel, "summary_rel": summary_rel, "pose_sha": sha256_file(pose_path), "log_sha": sha256_file(log_path), "summary_sha": sha256_file(summary_path)})
    counts = {"chain_rows": len(rows), "selected_rows": len(rows) - 28, "dropped_altloc_rows": 28, "altloc_residues": 15, "other_altlocs": 13, "local_heavy_atoms": 15}
    selected_by_state = {state: expected_selection(raw_path, state, counts)["atoms"] for state in STATES}

    def pdb_lines(atoms):
        lines = []
        for serial, atom in enumerate(atoms, start=1):
            name = atom["name"]
            name_field = f" {name:<3s}" if len(name) <= 3 else f"{name[:4]}"
            occ = atom.get("occupancy", 1.0)
            lines.append(f"ATOM  {serial:5d} {name_field} {atom['resname']:>3s} A{atom['resseq']:4d}    {atom['x']:8.3f}{atom['y']:8.3f}{atom['z']:8.3f}{occ:6.2f}{20.0:6.2f}          {atom['element']:>2s}")
        return lines

    def pdbqt_lines(atoms):
        lines = []
        for serial, atom in enumerate(atoms, start=1):
            name = atom["name"]
            name_field = f" {name:<3s}" if len(name) <= 3 else f"{name[:4]}"
            lines.append(f"ATOM  {serial:5d} {name_field} {atom['resname']:>3s} A{atom['resseq']:4d}    {atom['x']:8.3f}{atom['y']:8.3f}{atom['z']:8.3f}  1.00  0.00    +0.000 C ")
        return lines

    dossier = Path(base_dir) / "dossier"

    def write_dossier(rel: str, data: bytes) -> Path:
        path = dossier / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
        return path

    def write_dossier_json(rel: str, obj: Any) -> Path:
        return write_dossier(rel, json_bytes(obj))

    def make_prep(state: str, target_dir: Path) -> dict[str, Any]:
        target_dir.mkdir(parents=True, exist_ok=True)
        selected = selected_by_state[state]
        input_pdb = target_dir / f"7D5B_{state}_selected_input.pdb"
        input_pdb.write_text("\n".join(pdb_lines(selected)) + "\nEND\n", encoding="utf-8")
        h_atoms = [dict(a) for a in selected]
        for atom in h_atoms:
            if atom["resseq"] == 100 and atom["resname"] == "SER" and atom["name"] == "CA":
                atom["y"] = atom["y"] + 0.02
        h_atoms.append({"name": "H", "element": "H", "resname": "ILE", "chain": "A", "resseq": 134, "x": 1.0, "y": 0.0, "z": 0.0, "occupancy": 1.0})
        h_atoms.append({"name": "OXT", "element": "O", "resname": "GLY", "chain": "A", "resseq": 300, "x": 51.0, "y": 0.0, "z": 0.0, "occupancy": 1.0})
        h_atoms.append({"name": "CZ", "element": "C", "resname": "ARG", "chain": "A", "resseq": 400, "x": 60.0, "y": 0.0, "z": 0.0, "occupancy": 1.0})
        h_pdb = target_dir / f"7D5B_{state}_hydrogenated.pdb"
        h_pdb.write_text("\n".join(pdb_lines(h_atoms)) + "\nEND\n", encoding="utf-8")
        pqr = target_dir / f"7D5B_{state}.pqr"
        pqr.write_text("REMARK synthetic PQR\n" + "\n".join(pdb_lines(h_atoms)) + "\nEND\n", encoding="utf-8")
        pdbqt_atoms = [a for a in h_atoms if a["element"] != "H"]
        pdbqt = target_dir / f"7D5B_{state}.pdbqt"
        pdbqt.write_text("\n".join(pdbqt_lines(pdbqt_atoms)) + "\nEND\n", encoding="utf-8")
        pdb2pqr_log = target_dir / f"7D5B_{state}_pdb2pqr.log"
        pdb2pqr_log.write_text('COMMAND: ["pdb2pqr30", "--ff=PARSE", "--with-ph=7.0", "--keep-chain", "--pdb-output", "h.pdb", "in.pdb", "out.pqr"]\nEXIT_CODE: 0\nSTDOUT:\n\nSTDERR:\n', encoding="utf-8")
        meeko_log = target_dir / f"7D5B_{state}_meeko.log"
        meeko_log.write_text('COMMAND: ["mk_prepare_receptor.py", "--read_pdb", "h.pdb", "-o", "prefix", "-p"]\nEXIT_CODE: 0\nSTDOUT:\n\nSTDERR:\n', encoding="utf-8")
        input_heavy = {(a["resseq"], a["resname"], a["name"]): a for a in selected if a["element"] != "H"}
        h_heavy = {(a["resseq"], a["resname"], a["name"]): a for a in h_atoms if a["element"] != "H"}
        local_keys = sorted(k for k in input_heavy if k[0] in (134, 245))
        h_heavy_count = len(h_heavy)
        pdbqt_count = len(pdbqt_atoms)
        h_atoms = h_atoms  # local repaired heavy atoms include moved/rebuilt/OXT
        origin_atoms = []
        origin_counts = {"deposited_selected_retained": 0, "deposited_selected_moved": 0, "pdb2pqr_rebuilt_missing_heavy": 0, "pdb2pqr_added_oxt": 0, "pdb2pqr_added_hydrogen": 0}
        moved_retained = []
        rebuilt_missing = []
        added_oxt = []
        hydrogen_count = 0
        for atom in h_atoms:
            if atom["element"] == "H":
                hydrogen_count += 1
                origin_counts["pdb2pqr_added_hydrogen"] += 1
                origin = "pdb2pqr_added_hydrogen"
            elif (atom["resseq"], atom["resname"], atom["name"]) in input_heavy:
                src = input_heavy[(atom["resseq"], atom["resname"], atom["name"])]
                d = math.dist((src["x"], src["y"], src["z"]), (atom["x"], atom["y"], atom["z"]))
                if d > 0.001 + 1e-9:
                    origin = "deposited_selected_moved"
                    origin_counts[origin] += 1
                    moved_retained.append({"resname": atom["resname"], "resseq": atom["resseq"], "atom": atom["name"], "displacement_angstrom": round(d, 4), "selected_input_xyz": [src["x"], src["y"], src["z"]], "pdb2pqr_xyz": [atom["x"], atom["y"], atom["z"]]})
                else:
                    origin = "deposited_selected_retained"
                    origin_counts[origin] += 1
            elif atom["name"] == "OXT":
                origin = "pdb2pqr_added_oxt"
                origin_counts[origin] += 1
                added_oxt.append(f"{atom['resname']}:{atom['resseq']}:{atom['name']}")
            else:
                origin = "pdb2pqr_rebuilt_missing_heavy"
                origin_counts[origin] += 1
                rebuilt_missing.append({"resname": atom["resname"], "resseq": atom["resseq"], "atom": atom["name"], "count": 1})
            origin_atoms.append({"resseq": atom["resseq"], "resname": atom["resname"], "atom": atom["name"], "element": atom["element"], "origin": origin})
        moved_retained.sort(key=lambda item: (-item["displacement_angstrom"], item["resseq"], item["atom"]))
        rebuilt_missing.sort(key=lambda item: (item["resseq"], item["atom"]))
        added_oxt.sort()
        local_preservation = [{"resseq": k[0], "resname": k[1], "atom": k[2], "displacement_angstrom": 0.0, "survives_within_0.001A": True} for k in local_keys]
        local_pdbqt = [{"resseq": k[0], "resname": k[1], "atom": k[2], "displacement_angstrom": 0.0, "pdbqt_occupancy": "1.00"} for k in local_keys]
        contact_atoms = [{"receptor": f"{c['receptor']['resname']}:{c['receptor']['resseq']}:{c['receptor']['atom']}", "ligand_atom": c["ligand_atom"], "displacement_angstrom": 0.0} for c in required]
        origin_ledger = {
            "schema": "reversible-iris-color-change/bace-wave28-atom-origin-ledger/1", "state": state,
            "selected_input_heavy_atom_count": len(input_heavy), "hydrogenated_heavy_atom_count": h_heavy_count,
            "pdb2pqr_hydrogen_count": hydrogen_count, "receptor_pdbqt_atom_count": pdbqt_count,
            "receptor_pdbqt_heavy_atom_count": pdbqt_count, "origin_counts": origin_counts,
            "local_variable_preservation": local_preservation, "local_variable_pdbqt": local_pdbqt,
            "required_contact_atoms": contact_atoms, "atoms": origin_atoms,
        }
        rebuilt_ledger = {
            "schema": "reversible-iris-color-change/bace-wave28-rebuilt-atoms-ledger/1", "state": state,
            "local_altloc_selector_generated_coordinates": False,
            "local_altloc_selector_sidechain_invention": False,
            "pdb2pqr_coordinate_rebuilding_performed": True,
            "pdb2pqr_rebuilt_missing_heavy_atoms": rebuilt_missing,
            "pdb2pqr_rebuilt_missing_heavy_atom_count_excluding_oxt": len(rebuilt_missing),
            "pdb2pqr_added_oxt": added_oxt, "pdb2pqr_added_oxt_count": len(added_oxt),
            "pdb2pqr_hydrogen_count": hydrogen_count,
            "pdb2pqr_moved_retained_heavy_atoms": moved_retained,
            "pdb2pqr_moved_retained_heavy_atom_count_gt_0.001A": len(moved_retained),
            "note": "The local altloc selector uses deposited state-selected altloc coordinates only; PDB2PQR independently rebuilds missing heavy atoms and moves retained heavy atoms in the proxy receptor; all preparation repairs are recorded explicitly.",
        }
        occ_ledger = {
            "schema": "reversible-iris-color-change/bace-wave28-occupancy-ledger/1", "state": state,
            "selected_input_unique_occupancies": sorted({round(a["occupancy"], 4) for a in selected}),
            "hydrogenated_pdb_unique_occupancies": sorted({round(a["occupancy"], 4) for a in h_atoms}),
            "receptor_pdbqt_unique_occupancies": ["1.00"],
            "local_selected_input_occupancies": {f"{k[1]}:{k[0]}:{k[2]}": 0.5 for k in local_keys},
            "local_pdbqt_occupancies": {f"{k[1]}:{k[0]}:{k[2]}": "1.00" for k in local_keys},
            "occupancy_rewritten_by_preparation": True, "occupancy_promotion": False,
        }
        origin_path = target_dir / f"7D5B_{state}_atom_origin_ledger.json"
        rebuilt_path = target_dir / f"7D5B_{state}_rebuilt_atoms_ledger.json"
        occ_path = target_dir / f"7D5B_{state}_occupancy_ledger.json"
        origin_path.write_bytes(json_bytes(origin_ledger))
        rebuilt_path.write_bytes(json_bytes(rebuilt_ledger))
        occ_path.write_bytes(json_bytes(occ_ledger))
        filenames = {
            "selected_input_pdb": input_pdb, "hydrogenated_pdb": h_pdb, "pqr": pqr,
            "receptor_pdbqt": pdbqt, "pdb2pqr_log": pdb2pqr_log, "meeko_log": meeko_log,
            "atom_origin_ledger": origin_path, "rebuilt_atoms_ledger": rebuilt_path, "occupancy_ledger": occ_path,
        }
        files_rec = {k: {"filename": p.name, "sha256": sha256_file(p), "bytes": p.stat().st_size} for k, p in filenames.items()}
        prep = {
            "state": state, "status": "completed",
            "altloc_composition": {"ILE134_altloc": state[0], "THR245_altloc": state[1], "other_13_altlocs": "A-selected complete proxy"},
            "commands": [
                {"cmd": ["pdb2pqr30", "--ff=PARSE", "--with-ph=7.0", "--keep-chain", "--pdb-output", h_pdb.name, input_pdb.name, pqr.name], "exit_code": 0, "log": pdb2pqr_log.name},
                {"cmd": ["mk_prepare_receptor.py", "--read_pdb", h_pdb.name, "-o", pdbqt.stem, "-p"], "exit_code": 0, "log": meeko_log.name},
            ],
            "files": files_rec,
            "local_atom_preservation": {"max_displacement_angstrom": 0.001, "local_heavy_atom_count": 15, "all_local_atoms_present": True, "moved_or_missing": False, "details": local_preservation},
            "repairs": {"local_altloc_selector_generated_coordinates": False, "local_altloc_selector_sidechain_invention": False, "pdb2pqr_coordinate_rebuilding_performed": True, "preparation_repairs_disclosed": True, "rebuilt_missing_heavy_atoms": rebuilt_missing, "rebuilt_missing_heavy_atom_count_excluding_oxt": len(rebuilt_missing), "added_oxt": added_oxt, "added_oxt_count": len(added_oxt), "hydrogen_count": hydrogen_count, "moved_retained_heavy_atoms": moved_retained, "moved_retained_heavy_atom_count_gt_0.001A": len(moved_retained)},
            "occupancy": {"selected_input_unique_occupancies": occ_ledger["selected_input_unique_occupancies"], "hydrogenated_pdb_unique_occupancies": occ_ledger["hydrogenated_pdb_unique_occupancies"], "receptor_pdbqt_unique_occupancies": ["1.00"], "local_selected_input_occupancies": occ_ledger["local_selected_input_occupancies"], "local_pdbqt_occupancies": occ_ledger["local_pdbqt_occupancies"], "occupancy_rewritten_by_preparation": True, "occupancy_promotion": False},
            "required_contact_atoms": contact_atoms, "receptor_pdbqt_atom_count": pdbqt_count,
            "receptor_pdbqt_heavy_atom_count": pdbqt_count, "receptor_pdbqt_sha256": sha256_file(pdbqt),
        }
        env_doc = {"packages": {"pdb2pqr": "3.8.0", "meeko": "0.8.0", "gemmi": "0.7.5", "rdkit": "2026.09.3", "vina": "1.2.7", "numpy": "2.5.4", "scipy": "1.18.1"}}
        (target_dir / "environment.json").write_bytes(json_bytes(env_doc))
        (target_dir / "commands.json").write_bytes(json_bytes(prep["commands"]))
        return prep

    # Create dossier prep directories and AA receptor for synthetic repo.
    smoke_prep = make_prep("AA", dossier / "native_controls" / "smoke")
    smoke_summary = {"schema": "reversible-iris-color-change/bace-wave28-smoke/1", "stage": "smoke", "state": "AA", "status": "completed", "aa_rebuild_byte_identical": True, "expected_aa_pdbqt_sha256": smoke_prep["receptor_pdbqt_sha256"], "rebuilt_aa_pdbqt_sha256": smoke_prep["receptor_pdbqt_sha256"], "receptor_pdbqt_sha256": smoke_prep["receptor_pdbqt_sha256"], "preparation": smoke_prep, "settings": EXPECTED_VINA, "fail_closed": False}
    write_dossier_json("native_controls/smoke/smoke_summary.json", smoke_summary)
    write_dossier_json("native_controls/smoke/state.json", {"stage": "smoke", "status": "completed", "state": "AA"})
    write_dossier_json("native_controls/smoke/events.json", [{"event": "smoke_hash_match"}])
    aa_receptor_rel = "analysis/bace-compound-triage-run-2026-12-22/proxy_docking/receptors/7D5B_proxy.pdbqt"
    (repo / aa_receptor_rel).parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(dossier / "native_controls/smoke/7D5B_AA.pdbqt", repo / aa_receptor_rel)
    aa_receptor_sha = sha256_file(repo / aa_receptor_rel)
    prep_by_state = {}
    for state in NEW_STATES:
        prep = make_prep(state, dossier / "native_controls" / state)
        prep_by_state[state] = prep
    # AA reuse archive copies.
    wave27_by_seed = {item["seed"]: item for item in wave27_runs}
    binding_runs = []
    archive_entries = []
    for seed in SEEDS:
        item = wave27_by_seed[seed]
        pose_dst = dossier / "native_pose_archive" / "AA" / f"seed{seed}" / Path(item["pose_rel"]).name
        log_dst = dossier / "native_pose_archive" / "AA" / f"seed{seed}" / Path(item["log_rel"]).name
        pose_dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(repo / item["pose_rel"], pose_dst)
        shutil.copy2(repo / item["log_rel"], log_dst)
        binding_runs.append({"seed": seed, "source_chunk": item["chunk"], "source_pose_path": item["pose_rel"], "source_pose_sha256": item["pose_sha"], "source_log_path": item["log_rel"], "source_log_sha256": item["log_sha"], "source_summary_path": item["summary_rel"], "source_summary_sha256": item["summary_sha"], "archived_pose_path": str(pose_dst.relative_to(dossier)), "archived_pose_sha256": sha256_file(pose_dst), "archived_log_path": str(log_dst.relative_to(dossier)), "archived_log_sha256": sha256_file(log_dst)})
        archive_entries.append({"state": "AA", "seed": seed, "reused_from_wave27": True, "pose_path": str(pose_dst.relative_to(dossier)), "pose_sha256": sha256_file(pose_dst), "log_path": str(log_dst.relative_to(dossier)), "log_sha256": sha256_file(log_dst), "source_pose_path": item["pose_rel"], "source_log_path": item["log_rel"]})
    write_dossier_json("native_controls/AA/reuse_binding.json", {"schema": "reversible-iris-color-change/bace-wave28-aa-reuse-binding/1", "state": "AA", "reused_from_wave27": True, "recomputed": False, "relabeled": False, "source_dossier": "analysis/bace-wave27-native-control-run-2026-12-24", "source_policy_sha256": sha256_file(repo / "analysis/bace_wave27_native_control_policy.json"), "source_receipt_sha256": sha256_file(repo / "analysis/bace-wave27-native-control-run-2026-12-24/receipt.json"), "receptor_path": aa_receptor_rel, "receptor_sha256": aa_receptor_sha, "settings": EXPECTED_VINA, "runs": binding_runs})
    # Synthetic policy derived from repository policy with synthetic inputs/hashes.
    for item in wave27_runs:
        item["summary_sha"] = sha256_file(repo / item["summary_rel"])
    policy = copy.deepcopy(strict_json_load(REPO_ROOT / POLICY_REL))
    policy["preparation"]["repairs_disclosure"].update({
        "pdb2pqr_rebuilt_missing_heavy_atom_count_excluding_oxt": 1,
        "pdb2pqr_moved_retained_heavy_atom_count_gt_0.001A": 1,
        "pdb2pqr_added_oxt_count": 1,
    })
    policy["inputs"] = copy.deepcopy(policy["inputs"])
    policy["selectors"]["source_sha256"] = sha256_file(repo / local_rel)
    for variable in policy["selectors"]["variable_residues"]:
        for alt in ("A", "B"):
            variable["altloc_coordinate_sha256"][alt] = var_hash[(variable["auth_resname"], alt)]
    policy["reuse_wave27_aa"]["bound_receptor_sha256"] = aa_receptor_sha
    policy["reuse_wave27_aa"]["source_receipt_sha256"] = sha256_file(repo / "analysis/bace-wave27-native-control-run-2026-12-24/receipt.json")
    policy["reuse_wave27_aa"]["source_policy_sha256"] = sha256_file(repo / "analysis/bace_wave27_native_control_policy.json")
    policy["reuse_wave27_aa"]["runs"] = [{"chunk": item["chunk"], "seed": item["seed"], "pose_path": item["pose_rel"], "pose_sha256": item["pose_sha"], "log_path": item["log_rel"], "log_sha256": item["log_sha"], "source_summary_path": item["summary_rel"], "source_summary_sha256": item["summary_sha"]} for item in wave27_runs]
    for key, item in list(policy["inputs"].items()):
        rel = item["path"]
        if not (repo / rel).is_file():
            put_json(rel, {"synthetic_input": key})
        item["sha256"] = sha256_file(repo / rel)
    policy["inputs"]["raw_cif_7D5B"] = {"path": raw_rel, "sha256": sha256_file(repo / raw_rel)}
    put_json(POLICY_REL, policy)
    policy_sha = sha256_file(repo / POLICY_REL)
    write_dossier("policy.json", (repo / POLICY_REL).read_bytes())
    put("analysis/wave28-colab-requirements.txt", b"pdb2pqr==3.8.0 --hash=sha256:e4bb6a51bd40faaf3a9c012c2a5057cb4e0afbb927c7e6706852172d115a253e\nvina==1.2.7\nmeeko==0.8.0\n")
    write_dossier("requirements.txt", (repo / "analysis/wave28-colab-requirements.txt").read_bytes())
    stage_bytes = b"#!/usr/bin/env python3\n# synthetic wave28 stage stub for hash binding\n"
    put("analysis/wave28_colab_stage.py", stage_bytes)
    write_dossier("colab_stage.py", stage_bytes)
    write_dossier("colab_stage_source_hash.txt", (sha256_bytes(stage_bytes) + "\n").encode())
    for rel in ("analysis/run_bace_wave28_four_state_control.py", "analysis/verify_bace_wave28_four_state_control.py", "analysis/test_bace_wave28_four_state_control.py"):
        put(rel, f"# synthetic stub {rel}\n".encode())
    tool_sources = {}
    for rel in (POLICY_REL, "analysis/wave28-colab-requirements.txt", "analysis/run_bace_wave28_four_state_control.py", "analysis/wave28_colab_stage.py", "analysis/verify_bace_wave28_four_state_control.py", "analysis/test_bace_wave28_four_state_control.py", "analysis/run_bace_compound_triage.py"):
        tool_sources[rel] = {"sha256": sha256_file(repo / rel), "bytes": (repo / rel).stat().st_size}
    write_dossier_json("tool_source_hashes.json", {"schema": "reversible-iris-color-change/bace-wave28-tool-source-hashes/1", "sources": tool_sources})
    # Selectors document.
    aa_expected = expected_selection(raw_path, "AA", counts)
    selectors_doc = {
        "schema": "reversible-iris-color-change/bace-wave28-selectors/1",
        "source": local_rel, "source_sha256": sha256_file(repo / local_rel),
        "raw_cif": raw_rel, "raw_cif_sha256": sha256_file(repo / raw_rel),
        "variable_residues": [
            {"id": "ILE134", "auth_resname": "ILE", "auth_seq": 134, "altloc_coordinate_sha256": {"A": var_hash[("ILE", "A")], "B": var_hash[("ILE", "B")]}},
            {"id": "THR245", "auth_resname": "THR", "auth_seq": 245, "altloc_coordinate_sha256": {"A": var_hash[("THR", "A")], "B": var_hash[("THR", "B")]}},
        ],
        "records": [1, 2, 3, 4],
        "other_altloc_residues": aa_expected["other_altlocs"], "other_altloc_count": 13,
        "combinations": [{"id": c["id"], "ILE134_altloc": c["ile134_altloc"], "THR245_altloc": c["thr245_altloc"], "reused_from_wave27": c["reused_from_wave27"], "observed_global_conformer": False} for c in policy["selectors"]["combinations"]],
        "declarative_only": True, "local_altloc_selector_generated_coordinates": False,
        "local_altloc_selector_sidechain_invention": False, "local_altloc_selector_coordinate_generation": False,
        "candidate_2_pow_15_generation": False, "no_2_pow_15": True, "altloc_union": False,
        "altloc_averaging": False, "combinations_are_not_observed_global_conformers": True,
        "receptor_construction": False, "docking": False, "full_candidate_claim": False,
    }
    write_dossier_json("selectors/wave28_selectors.json", selectors_doc)
    # colab_inputs copies and manifest.
    colab_sources = {
        "7D5B.cif": raw_rel, "7D5B_66F_native.pdbqt": "analysis/bace-verubecestat-redocking-run-2026-12-15/prepared_ligand/7D5B_66F_native.pdbqt",
        "7D5B_66F.sdf": "analysis/bace-pair-readiness-run-2026-12-15/reference-poses/7D5B_66F.sdf",
        "7D5B_66F.json": "analysis/bace-pair-readiness-run-2026-12-15/reference-poses/7D5B_66F.json",
        "7D5B-native-contact-report.json": "analysis/bace-verubecestat-redocking-run-2026-12-15/native-contact-reports/7D5B-native-contact-report.json",
        "box_definitions.json": "analysis/bace-verubecestat-redocking-run-2026-12-15/box_definitions.json",
        "local_state_geometry.json": local_rel,
    }
    cm_files = {}
    for name, rel in colab_sources.items():
        write_dossier(f"colab_inputs/{name}", (repo / rel).read_bytes())
        cm_files[name] = {"source_path": rel, "sha256": sha256_file(repo / rel), "bytes": (repo / rel).stat().st_size}
    sel_bytes = json_bytes(selectors_doc)
    write_dossier("colab_inputs/wave28_selectors.json", sel_bytes)
    cm_files["wave28_selectors.json"] = {"source_path": "generated:selectors", "sha256": sha256_bytes(sel_bytes), "bytes": len(sel_bytes)}
    write_dossier_json("colab_inputs/manifest.json", {"schema": "reversible-iris-color-change/bace-wave28-colab-inputs/1", "files": cm_files})

    policy_sha = sha256_file(repo / POLICY_REL)

    def make_pose_text(dx_base: float) -> str:
        lines = []
        for model_idx in (1, 2):
            lines.append(f"MODEL {model_idx}")
            lines.append("REMARK INDEX MAP 1 1 2 2 3 3 4 4")
            lines.append("REMARK VINA RESULT: -9.000 0.000 0.000")
            dx = dx_base + 0.01 * (model_idx - 1)
            for idx, (name, x, ad_type) in enumerate((("C", 18.5, "A"), ("N8", 20.5, "N"), ("N9", 21.5, "N"), ("O", 22.5, "OA")), start=1):
                lines.append(f"ATOM  {idx:5d} {name:<3s} UNL     1    {x + dx:8.3f}{2.0:8.3f}{0.0:8.3f}  1.00  0.00    +0.000 {ad_type:<2s}")
            lines.append("ENDMDL")
        lines.append("END")
        return "\n".join(lines) + "\n"

    ligand_sha = policy["inputs"]["native_ligand_7D5B"]["sha256"]
    energies = [[-9.0, 0.0, 0.0, 0.0, 0.0], [-8.9, 0.1, 0.0, 0.0, 0.0]]
    ref_geom = reference_geometry(policy, repo, {"synthetic": True})
    contact_report = strict_json_load(repo / policy["inputs"]["native_contact_report_7D5B"]["path"])
    for state in NEW_STATES:
        prep = prep_by_state[state]
        runs = []
        for seed in SEEDS:
            pose_rel = f"native_pose_archive/{state}/seed{seed}/7D5B_{state}_seed{seed}_poses.pdbqt"
            log_rel = f"native_pose_archive/{state}/seed{seed}/7D5B_{state}_seed{seed}.log"
            pose_bytes = make_pose_text(0.0).encode()
            write_dossier(pose_rel, pose_bytes)
            log_doc = {"state": state, "target": "7D5B", "seed": seed, "status": "completed", "error": None, "elapsed_seconds": 1.0, "settings": EXPECTED_VINA, "energies": energies, "mode_count": 2, "receptor": f"7D5B_{state}.pdbqt", "receptor_sha256": prep["receptor_pdbqt_sha256"], "ligand": "7D5B_66F_native.pdbqt", "ligand_sha256": ligand_sha, "pose": f"7D5B_{state}_seed{seed}_poses.pdbqt", "log_file": f"7D5B_{state}_seed{seed}.log"}
            write_dossier_json(log_rel, log_doc)
            pose_sha = sha256_bytes(pose_bytes)
            log_sha = sha256_file(dossier / log_rel)
            runs.append({"state": state, "target": "7D5B", "seed": seed, "status": "completed", "error": None, "elapsed_seconds": 1.0, "settings": EXPECTED_VINA, "receptor": f"7D5B_{state}.pdbqt", "receptor_sha256": prep["receptor_pdbqt_sha256"], "ligand": "7D5B_66F_native.pdbqt", "ligand_sha256": ligand_sha, "pose_file": f"7D5B_{state}_seed{seed}_poses.pdbqt", "pose_sha256": pose_sha, "log_file": f"7D5B_{state}_seed{seed}.log", "mode_count": 2, "energies": energies})
            archive_entries.append({"state": state, "seed": seed, "reused_from_wave27": False, "pose_path": pose_rel, "pose_sha256": pose_sha, "log_path": log_rel, "log_sha256": log_sha})
        summary = {"schema": "reversible-iris-color-change/bace-wave28-native-chunk/1", "stage": "native", "state": state, "status": "completed", "fail_closed": False, "failure_class": None, "chunk": f"native_chunk{NEW_STATES.index(state) + 1}", "runs_expected": 4, "runs_completed": 4, "runs_failed": 0, "total_modes": 8, "runs": runs, "settings": EXPECTED_VINA, "preparation": prep, "receptor_pdbqt_sha256": prep["receptor_pdbqt_sha256"], "altloc_composition": prep["altloc_composition"]}
        write_dossier_json(f"native_controls/{state}/native_summary.json", summary)
        write_dossier_json(f"native_controls/{state}/state.json", {"stage": "native", "status": "completed", "state": state})
        write_dossier_json(f"native_controls/{state}/events.json", [{"event": "native_run_completed", "state": state, "seed": seed} for seed in SEEDS])
    # AA state.json/events for smoke already; archive manifest.
    write_dossier_json("native_pose_archive/manifest.json", {"schema": "reversible-iris-color-change/bace-wave28-native-pose-archive/1", "states": list(STATES), "seeds": list(SEEDS), "runs": sorted(archive_entries, key=lambda item: (STATES.index(item["state"]), int(item["seed"])))})
    # Per-mode metrics for all 16 runs with mechanism summaries.
    ligand_identity = parse_ligand_pdbqt_identity(repo / policy["inputs"]["native_ligand_7D5B"]["path"])
    all_metric_runs = []
    for entry in archive_entries:
        state, seed = entry["state"], int(entry["seed"])
        pose_path = dossier / entry["pose_path"]
        models = parse_pdbqt_models(pose_path)
        rec_path = repo / aa_receptor_rel if state == "AA" else dossier / "native_controls" / state / f"7D5B_{state}.pdbqt"
        rec_coords = receptor_coords_from_file(rec_path)
        modes = [recompute_mode(ref_geom, model, rec_coords, contact_report, index, ligand_identity, state=state) for index, model in enumerate(models, start=1)]
        passing = [m["mode_index"] for m in modes if m["passes_wave28_acceptance"]]
        best = min(modes, key=lambda item: item["rmsd_heavy_symmetry_aware_angstrom"])
        all_metric_runs.append({
            "state": state, "target": "7D5B", "seed": seed, "status": "completed", "mode_count": len(models),
            "all_modes_retained": True, "passing_mode_indices": passing, "seed_passed": bool(passing),
            "modes": modes, "best_rmsd_mode": best, "mechanism_summary": compute_mechanism_summary(modes),
            "reused_from_wave27": state == "AA",
        })
    state_summaries = {}
    for state in STATES:
        runs = sorted([r for r in all_metric_runs if r["state"] == state], key=lambda r: int(r["seed"]))
        modes_all = [m for r in runs for m in r["modes"]]
        state_summaries[state] = {
            "runs": len(runs),
            "runs_passed": sum(1 for r in runs if r["seed_passed"]),
            "all_seeds_passed": len(runs) == 4 and all(r["seed_passed"] and r["all_modes_retained"] for r in runs),
            "all_modes_retained": True,
            "reused_from_wave27": state == "AA",
            "altloc_composition": expected_altloc_composition(state),
            "modes_produced": sum(r["mode_count"] for r in runs),
            "modes_retained": sum(len(r["modes"]) for r in runs),
            "seed_mechanisms": {str(r["seed"]): r["mechanism_summary"] for r in runs},
            "mechanism_summary": compute_mechanism_summary(modes_all),
        }
    write_dossier_json("native_controls/native_metrics.json", {"schema": "reversible-iris-color-change/bace-wave28-native-metrics/1", "runs": all_metric_runs, "by_state": state_summaries, "acceptance_rule": policy["native_control"]["acceptance"]["per_state_seed"]})

    # Retained synthetic remote zips matching dossier extracted content.
    import zipfile as _zipfile
    zip_dir = dossier / "provenance" / "remote_zips"
    zip_dir.mkdir(parents=True, exist_ok=True)
    zip_names = {"smoke": "wave28_smoke.zip", "AB": "wave28_native_AB.zip", "BA": "wave28_native_BA.zip", "BB": "wave28_native_BB.zip"}
    zips_manifest = {"schema": "reversible-iris-color-change/bace-wave28-remote-zips/1", "zips": {}}
    zip_hashes = {}

    def _add_member(zf, arcname, data):
        info = _zipfile.ZipInfo(arcname, date_time=(2026, 1, 1, 0, 0, 0))
        info.compress_type = _zipfile.ZIP_DEFLATED
        zf.writestr(info, data)

    synthetic_corrections = []
    for zkey, state_key in (("smoke", "AA"), ("AB", "AB"), ("BA", "BA"), ("BB", "BB")):
        zpath = zip_dir / zip_names[zkey]
        base = dossier / "native_controls" / ("smoke" if zkey == "smoke" else state_key)
        ab_override = {}
        if zkey == "AB":
            ledger_name = f"7D5B_{state_key}_rebuilt_atoms_ledger.json"
            summary_name = "native_summary.json"
            corrected_ledger = strict_json_load(base / ledger_name)
            raw_ledger = copy.deepcopy(corrected_ledger)
            for key in ("local_altloc_selector_generated_coordinates", "local_altloc_selector_sidechain_invention", "pdb2pqr_coordinate_rebuilding_performed"):
                raw_ledger.pop(key, None)
            raw_ledger["note"] = "PDB2PQR/Meeko repairs are recorded proxy-preparation repairs only; variable ILE134/THR245 heavy atoms are deposited and survive within 0.001 A."
            raw_ledger["no_generated_sidechain_coordinates"] = True
            raw_ledger["pdb2pqr_rebuilt_atoms_are_proxy_repairs_only"] = True
            raw_ledger_bytes = json_bytes(raw_ledger)
            raw_ledger_sha = sha256_bytes(raw_ledger_bytes)
            corrected_ledger_bytes = json_bytes(corrected_ledger)
            corrected_ledger_sha = sha256_bytes(corrected_ledger_bytes)
            corrected_summary = strict_json_load(base / summary_name)
            raw_summary = copy.deepcopy(corrected_summary)
            raw_summary["preparation"]["files"]["rebuilt_atoms_ledger"]["sha256"] = raw_ledger_sha
            raw_summary["preparation"]["files"]["rebuilt_atoms_ledger"]["bytes"] = len(raw_ledger_bytes)
            rap = raw_summary["preparation"]["repairs"]
            for key in ("local_altloc_selector_generated_coordinates", "local_altloc_selector_sidechain_invention", "pdb2pqr_coordinate_rebuilding_performed", "preparation_repairs_disclosed"):
                rap.pop(key, None)
            rap["pdb2pqr_rebuilt_atoms_are_proxy_repairs_only"] = True
            raw_summary_bytes = json_bytes(raw_summary)
            corrected_summary_bytes = json_bytes(corrected_summary)
            ab_override[ledger_name] = raw_ledger_bytes
            ab_override[summary_name] = raw_summary_bytes
            synthetic_corrections.append({
                "zip": "AB", "member": ledger_name, "member_kind": "rebuilt_atoms_ledger",
                "raw_member_sha256": raw_ledger_sha, "corrected_sha256": corrected_ledger_sha,
                "allowed_json_path_patterns": review_correction_allowed_paths("rebuilt_atoms_ledger"),
                "observed_json_diff_paths": json_diff_paths(raw_ledger, corrected_ledger),
                "reason": "synthetic allowed disclosure correction",
            })
            synthetic_corrections.append({
                "zip": "AB", "member": summary_name, "member_kind": "summary",
                "raw_member_sha256": sha256_bytes(raw_summary_bytes), "corrected_sha256": sha256_bytes(corrected_summary_bytes),
                "allowed_json_path_patterns": review_correction_allowed_paths("summary"),
                "observed_json_diff_paths": json_diff_paths(raw_summary, corrected_summary),
                "reason": "synthetic allowed disclosure correction",
            })
        with _zipfile.ZipFile(zpath, "w") as zf:
            for f in sorted(base.iterdir()):
                if f.is_file():
                    _add_member(zf, f.name, ab_override.get(f.name, f.read_bytes()))
            if zkey != "smoke":
                for seed in SEEDS:
                    for kind in ("poses", "logs"):
                        sdir = dossier / "native_pose_archive" / state_key / f"seed{seed}"
                        for f in sorted(sdir.iterdir()):
                            if f.is_file() and ((kind == "poses" and f.name.endswith("_poses.pdbqt")) or (kind == "logs" and f.name.endswith(".log"))):
                                _add_member(zf, f"{kind}/{f.name}", f.read_bytes())
        with _zipfile.ZipFile(zpath) as zf:
            members = {name: sha256_bytes(zf.read(name)) for name in sorted(zf.namelist())}
        zips_manifest["zips"][zkey] = {"path": str(zpath.relative_to(dossier)), "sha256": sha256_file(zpath), "bytes": zpath.stat().st_size, "members": members}
        zip_hashes[zkey] = sha256_file(zpath)
    write_dossier_json("provenance/remote_zips/manifest.json", zips_manifest)
    write_dossier_json("provenance/review_corrections.json", {
        "schema": "reversible-iris-color-change/bace-wave28-review-corrections/2",
        "allowed_json_path_patterns": {
            "rebuilt_atoms_ledger": review_correction_allowed_paths("rebuilt_atoms_ledger"),
            "summary": review_correction_allowed_paths("summary"),
        },
        "field_scope_policy": "Only explicit disclosure/claim and corrected-ledger hash-pointer JSON paths may differ.",
        "corrections": synthetic_corrections,
        "note": "synthetic field-scoped corrections fixture",
    })
    write_dossier_json("provenance/redaction_ledger.json", {"schema": "reversible-iris-color-change/bace-wave28-redaction-ledger/1", "entries": [{"placeholder": "<FOREIGN_SESSION_NAME>", "description": "synthetic placeholder"}], "note": "synthetic redaction ledger"})
    exec_source = dossier / "provenance" / "executed_stage_source.py"
    exec_source.write_bytes(stage_bytes)
    build_pins = {}
    raw_outputs = []
    for bname, bstage, bstate, psha in (
        ("build_smoke", "smoke", None, "a" * 64),
        ("build_AB", "native", "AB", "b" * 64),
        ("build_BA", "native", "BA", "c" * 64),
        ("build_BA_retry", "native", "BA", "c" * 64),
        ("build_BB", "native", "BB", "d" * 64),
    ):
        bdoc = {"ok": True, "stage": bstage, "state": bstate, "chunk": {"AB": "native_chunk1", "BA": "native_chunk2", "BB": "native_chunk3"}.get(bstate), "path": f"/tmp/{bname}.py", "bytes": 100, "sha256": "e" * 64, "payload_sha256": psha}
        pins = {"stage": bstage, "state": bstate, "payload_sha256": psha, "wrapper_sha256": "e" * 64, "bytes": 100}
        build_pins[bname] = pins
        raw_outputs.append({"name": bname, "command": "build-remote", "exit_code": 0, "stdout": json.dumps(bdoc), "stderr": "", "started_at_utc": "2026-12-25T00:00:00Z", "ended_at_utc": "2026-12-25T00:00:01Z"})
    write_dossier_json("provenance/executed_source_manifest.json", {"schema": "reversible-iris-color-change/bace-wave28-executed-source-manifest/1", "executed_stage_source_path": "provenance/executed_stage_source.py", "executed_stage_source_sha256": sha256_bytes(stage_bytes), "build_payload_pins": build_pins, "executed_commit": "SQUASHED_INTO_RELEASE"})

    # Usage receipts with raw command/session evidence.
    balances = [TRUSTED_START_BALANCE]
    stages = [("smoke", None, 0.10), ("native_chunk1", "AB", 0.20), ("native_chunk2", "BA", 0.20), ("native_chunk3", "BB", 0.20), ("retrieval_idle", None, 0.05), ("post_run_balance", None, 0.0)]
    usage_records = []
    raw_sessions_outputs = []
    session_names = ["sessions_before_smoke", "sessions_after_smoke", "sessions_after_native_chunk1", "sessions_after_native_chunk2_retry", "sessions_after_native_chunk3", "sessions_final_wave28"]
    for sname in session_names:
        sdoc = {"name": sname, "command": ["colab", "--auth", "adc", "sessions"], "exit_code": 0, "stdout": "[colab] No active sessions found on server.\n", "stderr": "", "started_at_utc": "2026-12-25T00:00:00Z", "ended_at_utc": "2026-12-25T00:00:01Z"}
        raw_sessions_outputs.append(sdoc)
    session_by_name = {x["name"]: x for x in raw_sessions_outputs}
    stage_receipt_names = {"smoke": ("usage_before_smoke", "usage_after_smoke"), "native_chunk1": ("usage_before_native_chunk1", "usage_after_native_chunk1"), "native_chunk2": ("usage_before_native_chunk2", "usage_after_native_chunk2"), "native_chunk3": ("usage_before_native_chunk3", "usage_after_native_chunk3"), "retrieval_idle": ("usage_after_native_chunk3", "usage_after_retrieval_idle"), "post_run_balance": ("usage_after_retrieval_idle", "usage_final_wave28")}
    raw_usage_by_balance = {}
    def _usage_entry(name, raw):
        ts = "2026-12-25T00:00:00Z"
        entry = {"name": name, "command": ["colab", "--auth", "adc", "usage"], "exit_code": 0, "stdout": raw, "stderr": "", "started_at_utc": ts, "ended_at_utc": "2026-12-25T00:00:01Z"}
        raw_usage_by_balance[name] = raw
        return entry
    for index, (stage, state, delta) in enumerate(stages):
        before = round(balances[-1], 2)
        after = round(before - delta, 2)
        balances.append(after)
        raw_before = f"Current balance: {before:.2f} compute units\nUsage rate: 0.00/hr\nActive assignments: 0\n"
        raw_after = f"Current balance: {after:.2f} compute units\nUsage rate: 0.00/hr\nActive assignments: 0\n"
        bname, aname = stage_receipt_names[stage]
        rec = {
            "stage": stage, "measurement_kind": "post_run_balance_observation" if stage == "post_run_balance" else "stage_boundary_observation",
            "command": "colab --auth adc usage", "raw_before": raw_before, "raw_after": raw_after,
            "before": {"balance_compute_units": before, "usage_rate_per_hour": 0.0, "active_assignments": 0},
            "after": {"balance_compute_units": after, "usage_rate_per_hour": 0.0, "active_assignments": 0},
            "observed_balance_delta_at_measurement": round(before - after, 6),
            "before_receipt": bname, "after_receipt": aname,
            "before_observed_at_utc": "2026-12-25T00:00:00Z", "after_observed_at_utc": "2026-12-25T00:00:00Z",
        }
        if state:
            rec["state"] = state
        usage_records.append(rec)
        if bname not in raw_usage_by_balance:
            raw_outputs.append(_usage_entry(bname, raw_before))
        if aname not in raw_usage_by_balance:
            raw_outputs.append(_usage_entry(aname, raw_after))
    # Exec/download/stop/build raw evidence.
    native_chunk = {"AB": "native_chunk1", "BA": "native_chunk2", "BB": "native_chunk3"}
    def _exec_entry(name, result_doc, zip_sha, exit_code=0, stderr=""):
        stdout = ("WAVE28_RESULT " + json.dumps(result_doc, sort_keys=True) + "\n") if result_doc is not None else ""
        raw_outputs.append({"name": name, "command": "colab exec", "exit_code": exit_code, "stdout": stdout, "stderr": stderr, "started_at_utc": "2026-12-25T00:00:00Z", "ended_at_utc": "2026-12-25T00:01:00Z"})
    smoke_result = {"stage": "smoke", "state": "AA", "chunk": None, "zip": "/content/wave28/wave28_smoke.zip", "zip_sha256": zip_hashes["smoke"], "status": "completed", "summary": {"state": "AA", "status": "completed", "aa_rebuild_byte_identical": True, "expected_aa_pdbqt_sha256": aa_receptor_sha, "rebuilt_aa_pdbqt_sha256": aa_receptor_sha}}
    _exec_entry("exec_smoke", smoke_result, zip_hashes["smoke"])
    _exec_entry("exec_native_ba", None, None, exit_code=1, stderr="RuntimeError: Connection was lost.\n")
    for state in NEW_STATES:
        if state == "BA":
            continue
        summary_doc = strict_json_load(dossier / f"native_controls/{state}/native_summary.json")
        res = {"stage": "native", "state": state, "chunk": native_chunk[state], "zip": f"/content/wave28/wave28_native_{state}.zip", "zip_sha256": zip_hashes[state], "status": "completed", "summary": {"state": state, "status": "completed", "chunk": native_chunk[state], "runs_completed": 4, "runs_expected": 4, "runs_failed": 0, "total_modes": summary_doc["total_modes"], "receptor_pdbqt_sha256": summary_doc["receptor_pdbqt_sha256"]}}
        _exec_entry("exec_native_" + state.lower(), res, zip_hashes[state])
    ba_summary = strict_json_load(dossier / "native_controls/BA/native_summary.json")
    ba_res = {"stage": "native", "state": "BA", "chunk": "native_chunk2", "zip": "/content/wave28/wave28_native_BA.zip", "zip_sha256": zip_hashes["BA"], "status": "completed", "summary": {"state": "BA", "status": "completed", "chunk": "native_chunk2", "runs_completed": 4, "runs_expected": 4, "runs_failed": 0, "total_modes": ba_summary["total_modes"], "receptor_pdbqt_sha256": ba_summary["receptor_pdbqt_sha256"]}}
    _exec_entry("exec_native_ba_retry", ba_res, zip_hashes["BA"])
    for dname, rc in (("download_smoke", 0), ("download_native_ab", 0), ("download_native_ba", 1), ("download_native_ba_retry", 0), ("download_native_bb", 0), ("stop_smoke", 0), ("stop_native_ab", 0), ("stop_native_ba_retry", 0), ("stop_native_bb", 0)):
        raw_outputs.append({"name": dname, "command": "colab", "exit_code": rc, "stdout": "", "stderr": "", "started_at_utc": "2026-12-25T00:00:00Z", "ended_at_utc": "2026-12-25T00:00:01Z"})
    caveat = "Stage rows are observed raw Colab usage snapshots at measurement time, not stage-synchronous billing events; Wave27 observed usage is not a forecast."
    usage_raw = {
        "schema": "reversible-iris-color-change/bace-wave28-usage-receipts/1",
        "stage_delta_field": "observed_balance_delta_at_measurement",
        "measurement_caveat": caveat,
        "records": usage_records,
        "raw_command_outputs": raw_outputs,
        "raw_sessions_outputs": raw_sessions_outputs,
        "transient_infrastructure_failure": {"stage": "native_chunk2", "state": "BA", "attempt": 1, "retry_performed": True, "scientific_output_retained": False, "no_pose_selection_or_retry_to_seek_pass": True, "retry_receipts": ["new_native_ba_retry", "exec_native_ba_retry", "download_native_ba_retry", "stop_native_ba_retry"]},
    }
    write_dossier_json("usage_receipts.json", usage_raw)
    caveat = "Stage rows are observed raw Colab usage snapshots at measurement time, not stage-synchronous billing events; Wave27 observed usage is not a forecast."
    run_usage = {"schema": "reversible-iris-color-change/bace-wave28-run-usage/1", "caps": EXPECTED_CAPS, "stage_to_category": policy["authorization"]["category_for_stage"], "starting_balance_compute_units": TRUSTED_START_BALANCE, "records": [dict(r) for r in usage_records], "per_chunk_usage": [{"stage": r["stage"], "state": r.get("state"), "delta": r["observed_balance_delta_at_measurement"], "before_balance": r["before"]["balance_compute_units"], "after_balance": r["after"]["balance_compute_units"]} for r in usage_records if r["stage"].startswith("native_chunk")], "category_usage": {"smoke": 0.1, "native": 0.6, "retrieval_idle": 0.05}, "all_readable": True, "negative_delta": False, "cap_exceeded": False, "active_assignment_remaining": False, "total_observed_usage_compute_units": 0.75, "final_balance_compute_units": round(TRUSTED_START_BALANCE - 0.75, 2), "final_active_assignments": 0, "stage_delta_field": "observed_balance_delta_at_measurement", "measurement_caveat": caveat, "errors": []}
    write_dossier_json("run_usage.json", run_usage)
    active_obs = [{"stage": name, "active_assignments": 0} for name in session_names]
    write_dossier_json("colab_active_assignments.json", {"schema": "reversible-iris-color-change/bace-wave28-colab-active-assignments/1", "freshly_created_assignments": 5, "stopped_assignments": 5, "all_assignments_stopped": True, "final_active_assignments": 0, "final_sessions_stdout": session_by_name["sessions_final_wave28"]["stdout"], "observations": active_obs, "raw_sessions_outputs": raw_sessions_outputs})
    write_dossier_json("native_gate_status.json", {
        "schema": "reversible-iris-color-change/bace-wave28-native-gate-status/1", "status": PASS_STATUS,
        "native_gate_cleared": False, "candidate_promotion_allowed": False, "candidate_docking_performed": False,
        "clinical_claim": False, "human_use_claim": False, "animal_ready": False,
        "affinity_or_selectivity_claim": False, "iris_efficacy_or_safety_claim": False,
        "vina_score_is_measured_affinity": False, "wave22_candidate_results_are_diagnostic": True,
        "combinations_are_not_observed_global_conformers": True, "waters_excluded": True,
        "ph7_single_protonation": True, "occupancy_rewritten_by_preparation": True,
        "local_altloc_selector_generated_coordinates": False, "local_altloc_selector_sidechain_invention": False,
        "local_altloc_selector_coordinate_generation": False, "pdb2pqr_coordinate_rebuilding_performed": True,
        "preparation_repairs_disclosed": True, "pdb2pqr_meeko_repairs_recorded": True,
        "state_receptor_construction_performed": True, "runs_reused": 4,
        "all_16_runs_passed": True, "all_new_states_passed": True, "states": state_summaries,
    })
    # Derived report matching verifier-required lines.
    report_lines = ["# Wave28 synthetic report", "", f"- Status: `{PASS_STATUS}`", f"- AA smoke byte-identical: `{aa_receptor_sha}`", f"- Produced modes: `{sum(s['modes_produced'] for s in state_summaries.values())}`", "", "| State | Reused | Seeds passed | Modes produced | Modes retained | any_rmsd_le2 | any_all_six_contacts | any_joint | rmsd_capable_modes | contact_capable_modes | contact_capable_rmsd_range_angstrom | failure_mechanism |", "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for state in STATES:
        summ = state_summaries[state]
        mech = summ["mechanism_summary"]
        report_lines.append(f"| {state} | {str(summ['reused_from_wave27']).lower()} | {summ['runs_passed']}/{summ['runs']} | {summ['modes_produced']} | {summ['modes_retained']} | {str(mech['any_rmsd_le2']).lower()} | {str(mech['any_all_six_contacts']).lower()} | {str(mech['any_joint']).lower()} | {mech['rmsd_capable_mode_count']} | {mech['contact_capable_mode_count']} | {json.dumps(mech['contact_capable_rmsd_range_angstrom'])} | {mech['failure_mechanism']} |")
        for seed in SEEDS:
            sm = summ["seed_mechanisms"][str(seed)]
            report_lines.append(f"- {state} seed {seed}: failure_mechanism={sm['failure_mechanism']}; any_rmsd_le2={str(sm['any_rmsd_le2']).lower()}; any_all_six_contacts={str(sm['any_all_six_contacts']).lower()}; any_joint={str(sm['any_joint']).lower()}; rmsd_capable_modes={sm['rmsd_capable_mode_count']}; contact_capable_modes={sm['contact_capable_mode_count']}; contact_capable_rmsd_range_angstrom={json.dumps(sm['contact_capable_rmsd_range_angstrom'])}")
    report_lines.extend(["", f"- Wave28 usage total=`{run_usage['total_observed_usage_compute_units']}` final_balance=`{run_usage['final_balance_compute_units']}`", f"- PDB2PQR repaired rebuilt_missing_heavy_atoms_excluding_oxt=`{policy['preparation']['repairs_disclosure']['pdb2pqr_rebuilt_missing_heavy_atom_count_excluding_oxt']}`; moved=`{policy['preparation']['repairs_disclosure']['pdb2pqr_moved_retained_heavy_atom_count_gt_0.001A']}`; oxt=`{policy['preparation']['repairs_disclosure']['pdb2pqr_added_oxt_count']}`"])
    write_dossier("report.md", ("\n".join(report_lines) + "\n").encode())
    hist_pins = {"wave22_receipt_sha256": sha256_file(repo / "analysis/bace-compound-triage-run-2026-12-22/receipt.json"), "wave20_local_state_geometry_sha256": sha256_file(repo / local_rel), "wave26_receipt_sha256": sha256_file(repo / "analysis/program-cost-planning-run-2026-12-24/receipt.json"), "wave27_receipt_sha256": sha256_file(repo / "analysis/bace-wave27-native-control-run-2026-12-24/receipt.json"), "wave27_aa_receptor_sha256": aa_receptor_sha}
    finalize_command = "python3 analysis/run_bace_wave28_four_state_control.py finalize --smoke-zip analysis/bace-wave28-four-state-control-run-2026-12-25/provenance/remote_zips/wave28_smoke.zip --native-state AB=analysis/bace-wave28-four-state-control-run-2026-12-25/provenance/remote_zips/wave28_native_AB.zip --native-state BA=analysis/bace-wave28-four-state-control-run-2026-12-25/provenance/remote_zips/wave28_native_BA.zip --native-state BB=analysis/bace-wave28-four-state-control-run-2026-12-25/provenance/remote_zips/wave28_native_BB.zip --usage-receipts analysis/bace-wave28-four-state-control-run-2026-12-25/usage_receipts.json --out /tmp/wave28-regeneration"
    write_dossier_json("reproduction_manifest.json", {"schema": "reversible-iris-color-change/bace-wave28-reproduction-manifest/1", "deterministic_regeneration_excludes": ["live_colab_assignment_ids", "live_balances", "timestamps"], "timestamps_asserted": False, "live_assignment_ids_embedded": False, "finalize_command": finalize_command, "historical_pins": hist_pins, "source_hashes": tool_sources})
    claims = {key: False for key in ("native_gate_cleared", "candidate_promotion_allowed", "candidate_docking_performed", "clinical_claim", "human_use_claim", "animal_ready", "affinity_or_selectivity_claim", "iris_efficacy_or_safety_claim", "vina_score_is_measured_affinity", "local_altloc_selector_generated_coordinates", "local_altloc_selector_sidechain_invention", "local_altloc_selector_coordinate_generation", "altloc_union", "altloc_averaging", "candidate_2_pow_15_generation")}
    claims.update({key: True for key in ("wave22_candidate_results_are_diagnostic", "combinations_are_not_observed_global_conformers", "waters_excluded", "ph7_single_protonation", "occupancy_rewritten_by_preparation", "pdb2pqr_meeko_repairs_recorded", "pdb2pqr_coordinate_rebuilding_performed", "pdb2pqr_rebuilt_missing_heavy_atoms_recorded", "pdb2pqr_moved_retained_heavy_atoms_recorded", "preparation_repairs_disclosed")})
    claims["state_receptor_construction_performed"] = True
    receipt = {
        "schema": "reversible-iris-color-change/bace-wave28-receipt/1", "wave": 28, "date": "2026-12-25",
        "branch": policy["branch"], "base_commit": policy["base_commit"], "policy_sha256": policy_sha,
        "status": PASS_STATUS, "executed": True, "statuses": {"pass": PASS_STATUS, "scientific_fail": FAIL_STATUS, "pending": PENDING_STATUS, "smoke_fail": SMOKE_FAIL_STATUS, "integrity_fail": INTEGRITY_FAIL_STATUS},
        "claims": claims, "historical_preservation": {"historical_runs": 14, "historical_outputs": 85, "historical_tracked_input_pins": 21, "historical_dossiers_modified": False, **hist_pins},
        "reuse_wave27_aa": {"source_dossier": "analysis/bace-wave27-native-control-run-2026-12-24", "source_receipt_sha256": sha256_file(repo / "analysis/bace-wave27-native-control-run-2026-12-24/receipt.json"), "bound_receptor_sha256": aa_receptor_sha, "runs_reused": list(SEEDS), "copied_not_relabeled_or_recomputed": True},
        "smoke": {"executed": True, "aa_rebuild_byte_identical": True, "expected_aa_pdbqt_sha256": aa_receptor_sha},
        "native_control": {"executed": True, "states": list(STATES), "new_states": list(NEW_STATES), "runs_expected": 16, "new_runs_expected": 12, "reused_aa_runs": 4, "runs_reused": 4, "runs_completed": 16, "all_new_states_passed": True, "all_16_runs_passed": True, "by_state": state_summaries},
        "usage": run_usage,
        "selectors": {"source": local_rel, "source_sha256": sha256_file(repo / local_rel), "combinations": ["AA", "AB", "BA", "BB"], "combinations_are_not_observed_global_conformers": True, "local_altloc_selector_generated_coordinates": False, "local_altloc_selector_sidechain_invention": False, "local_altloc_selector_coordinate_generation": False, "altloc_union": False, "altloc_averaging": False},
        "analysis_sources": tool_sources, "errors": [],
    }
    write_dossier_json("receipt.json", receipt)
    actual_files = {str(p.relative_to(dossier)): p for p in sorted(dossier.rglob("*")) if p.is_file() and p.name not in {"receipt.json", "run_manifest.json"}}
    receipt["outputs"] = {rel: {"sha256": sha256_file(p), "bytes": p.stat().st_size} for rel, p in actual_files.items()}
    write_dossier_json("receipt.json", receipt)
    actual_files = {str(p.relative_to(dossier)): p for p in sorted(dossier.rglob("*")) if p.is_file() and p.name not in {"receipt.json", "run_manifest.json"}}
    write_dossier_json("run_manifest.json", {"schema": "reversible-iris-color-change/bace-wave28-run-manifest/1", "status": PASS_STATUS, "policy_sha256": policy_sha, "files": {rel: {"sha256": sha256_file(p), "bytes": p.stat().st_size} for rel, p in actual_files.items()}})
    trusted = {
        "policy_sha256": policy_sha,
        "wave22_receipt": sha256_file(repo / "analysis/bace-compound-triage-run-2026-12-22/receipt.json"),
        "wave20_local_state": sha256_file(repo / local_rel),
        "wave26_receipt": sha256_file(repo / "analysis/program-cost-planning-run-2026-12-24/receipt.json"),
        "wave27_receipt": sha256_file(repo / "analysis/bace-wave27-native-control-run-2026-12-24/receipt.json"),
        "wave27_policy": sha256_file(repo / "analysis/bace_wave27_native_control_policy.json"),
        "aa_receptor": aa_receptor_sha,
        "synthetic": True,
        "executed_stage_source_sha256": sha256_bytes(stage_bytes),
        "selection_counts": counts,
    }
    return {"repo": repo, "dossier": dossier, "trusted": trusted, "receipt_sha256": sha256_file(dossier / "receipt.json")}

def _reseal_dossier(dossier: Path) -> str:
    receipt_path = dossier / "receipt.json"
    receipt = strict_json_load(receipt_path)
    actual_files = {str(p.relative_to(dossier)): p for p in sorted(dossier.rglob("*")) if p.is_file() and p.name not in {"receipt.json", "run_manifest.json"}}
    receipt["outputs"] = {rel: {"sha256": sha256_file(p), "bytes": p.stat().st_size} for rel, p in actual_files.items()}
    receipt_path.write_bytes(json_bytes(receipt))
    manifest_path = dossier / "run_manifest.json"
    manifest = strict_json_load(manifest_path) if manifest_path.is_file() else {}
    manifest.update({"schema": "reversible-iris-color-change/bace-wave28-run-manifest/1", "status": receipt.get("status"), "policy_sha256": receipt.get("policy_sha256"), "files": {rel: {"sha256": sha256_file(p), "bytes": p.stat().st_size} for rel, p in actual_files.items()}})
    manifest_path.write_bytes(json_bytes(manifest))
    return sha256_file(receipt_path)


def _clone_fixture(fixture: dict[str, Any], base: Path) -> dict[str, Any]:
    repo = base / "repo"
    dossier = base / "dossier"
    shutil.copytree(fixture["repo"], repo)
    shutil.copytree(fixture["dossier"], dossier)
    return {"repo": repo, "dossier": dossier, "trusted": dict(fixture["trusted"]), "receipt_sha256": sha256_file(dossier / "receipt.json")}


def _mutate_file(path: Path, transform) -> None:
    path.write_bytes(transform(path.read_bytes()))


def run_self_test() -> dict[str, Any]:
    results = []
    with tempfile.TemporaryDirectory(prefix="wave28-selftest-") as temporary:
        root = Path(temporary)
        fixture = build_synthetic_fixture(root / "base")
        baseline = verify_dossier(fixture["repo"], fixture["dossier"], fixture["receipt_sha256"], trusted=fixture["trusted"])
        results.append({"name": "synthetic_baseline", "caught": baseline["ok"] is True, "expected": True, "errors": baseline["errors"][:3]})
        mutations: list[tuple[str, Any]] = []

        def mut_state_swap(fx):
            src = (fx["dossier"] / "native_controls/BB/7D5B_BB_selected_input.pdb").read_bytes()
            (fx["dossier"] / "native_controls/AB/7D5B_AB_selected_input.pdb").write_bytes(src)
            _reseal_dossier(fx["dossier"])

        def mut_state_union(fx):
            path = fx["dossier"] / "native_controls/AB/7D5B_AB_selected_input.pdb"
            lines = path.read_text().splitlines()
            lines.insert(-1, lines[0])
            path.write_text("\n".join(lines) + "\n")
            _reseal_dossier(fx["dossier"])

        def mut_state_averaging(fx):
            path = fx["dossier"] / "native_controls/AB/7D5B_AB_selected_input.pdb"
            out = []
            for line in path.read_text().splitlines():
                if line.startswith("ATOM") and line[17:20].strip() == "ILE" and int(line[22:26]) == 134 and line[12:16].strip() == "CG1":
                    x = float(line[30:38]) + 0.17
                    line = line[:30] + f"{x:8.3f}" + line[38:]
                out.append(line)
            path.write_text("\n".join(out) + "\n")
            _reseal_dossier(fx["dossier"])

        def mut_occupancy_promotion(fx):
            path = fx["dossier"] / "native_controls/AB/7D5B_AB_selected_input.pdb"
            out = []
            for line in path.read_text().splitlines():
                if line.startswith("ATOM") and line[17:20].strip() == "ILE" and int(line[22:26]) == 134:
                    line = line[:54] + "  1.00" + line[60:]
                out.append(line)
            path.write_text("\n".join(out) + "\n")
            _reseal_dossier(fx["dossier"])

        def mut_aa_clone_bb(fx):
            src = fx["dossier"] / "native_controls/smoke/7D5B_AA.pdbqt"
            dst = fx["dossier"] / "native_controls/BB/7D5B_BB.pdbqt"
            shutil.copy2(src, dst)
            summary_path = fx["dossier"] / "native_controls/BB/native_summary.json"
            summary = strict_json_load(summary_path)
            new_sha = sha256_file(dst)
            summary["receptor_pdbqt_sha256"] = new_sha
            summary["preparation"]["receptor_pdbqt_sha256"] = new_sha
            for run in summary["runs"]:
                run["receptor_sha256"] = new_sha
            summary_path.write_bytes(json_bytes(summary))
            for seed in SEEDS:
                log_path = fx["dossier"] / f"native_pose_archive/BB/seed{seed}/7D5B_BB_seed{seed}.log"
                log = strict_json_load(log_path)
                log["receptor_sha256"] = new_sha
                log_path.write_bytes(json_bytes(log))
            manifest_path = fx["dossier"] / "native_pose_archive/manifest.json"
            manifest = strict_json_load(manifest_path)
            for item in manifest["runs"]:
                if item["state"] == "BB":
                    item["log_sha256"] = sha256_file(fx["dossier"] / item["log_path"])
            manifest_path.write_bytes(json_bytes(manifest))
            _reseal_dossier(fx["dossier"])

        def mut_missing_state(fx):
            (fx["dossier"] / "native_controls/AB/native_summary.json").unlink()
            _reseal_dossier(fx["dossier"])

        def mut_moved_atom(fx):
            path = fx["dossier"] / "native_controls/AB/7D5B_AB_hydrogenated.pdb"
            out = []
            for line in path.read_text().splitlines():
                if line.startswith("ATOM") and int(line[22:26]) in (134, 245) and line[12:16].strip() == "CG1":
                    y = float(line[38:46]) + 0.05
                    line = line[:38] + f"{y:8.3f}" + line[46:]
                out.append(line)
            path.write_text("\n".join(out) + "\n")
            _reseal_dossier(fx["dossier"])

        def mut_dropped_mode(fx):
            seed = SEEDS[0]
            pose_path = fx["dossier"] / f"native_pose_archive/AB/seed{seed}/7D5B_AB_seed{seed}_poses.pdbqt"
            text = pose_path.read_text()
            first = text.find("MODEL 2")
            pose_path.write_text(text[:first] + "END\n")
            new_pose_sha = sha256_file(pose_path)
            summary_path = fx["dossier"] / "native_controls/AB/native_summary.json"
            summary = strict_json_load(summary_path)
            for run in summary["runs"]:
                if int(run["seed"]) == seed:
                    run["pose_sha256"] = new_pose_sha
                    run["mode_count"] = 2
            summary_path.write_bytes(json_bytes(summary))
            log_path = fx["dossier"] / f"native_pose_archive/AB/seed{seed}/7D5B_AB_seed{seed}.log"
            log = strict_json_load(log_path)
            log["mode_count"] = 2
            log_path.write_bytes(json_bytes(log))
            manifest_path = fx["dossier"] / "native_pose_archive/manifest.json"
            manifest = strict_json_load(manifest_path)
            for item in manifest["runs"]:
                if item["state"] == "AB" and int(item["seed"]) == seed:
                    item["pose_sha256"] = new_pose_sha
                    item["log_sha256"] = sha256_file(log_path)
            manifest_path.write_bytes(json_bytes(manifest))
            _reseal_dossier(fx["dossier"])

        def mut_dropped_contact(fx):
            path = fx["dossier"] / "native_controls/native_metrics.json"
            metrics = strict_json_load(path)
            for run in metrics["runs"]:
                if run["state"] == "AB" and int(run["seed"]) == SEEDS[0]:
                    run["modes"][0]["required_contact_details"] = [d for d in run["modes"][0]["required_contact_details"] if d["receptor"] != "ASP:48:OD1"]
            path.write_bytes(json_bytes(metrics))
            _reseal_dossier(fx["dossier"])

        def mut_fabricated_pass(fx):
            seed = SEEDS[0]
            state = "AB"
            pose_path = fx["dossier"] / f"native_pose_archive/{state}/seed{seed}/7D5B_{state}_seed{seed}_poses.pdbqt"
            out = []
            for line in pose_path.read_text().splitlines():
                if line.startswith("ATOM"):
                    x = float(line[30:38]) + 50.0
                    line = line[:30] + f"{x:8.3f}" + line[38:]
                out.append(line)
            pose_path.write_text("\n".join(out) + "\n")
            new_pose_sha = sha256_file(pose_path)
            summary_path = fx["dossier"] / f"native_controls/{state}/native_summary.json"
            summary = strict_json_load(summary_path)
            for run in summary["runs"]:
                if int(run["seed"]) == seed:
                    run["pose_sha256"] = new_pose_sha
            summary_path.write_bytes(json_bytes(summary))
            log_path = fx["dossier"] / f"native_pose_archive/{state}/seed{seed}/7D5B_{state}_seed{seed}.log"
            log = strict_json_load(log_path)
            log["pose_sha256"] = new_pose_sha
            log_path.write_bytes(json_bytes(log))
            manifest_path = fx["dossier"] / "native_pose_archive/manifest.json"
            manifest = strict_json_load(manifest_path)
            for item in manifest["runs"]:
                if item["state"] == state and int(item["seed"]) == seed:
                    item["pose_sha256"] = new_pose_sha
                    item["log_sha256"] = sha256_file(log_path)
            manifest_path.write_bytes(json_bytes(manifest))
            _reseal_dossier(fx["dossier"])

        def _base_dir(fx, state):
            return fx["dossier"] / "native_controls" / ("smoke" if state == "AA" else state)

        def _save_summary(fx, state, summary):
            _base_dir(fx, state).joinpath("smoke_summary.json" if state == "AA" else "native_summary.json").write_bytes(json_bytes(summary))

        def _refresh_prep_file_records(fx, state):
            base = _base_dir(fx, state)
            summary_path = base / ("smoke_summary.json" if state == "AA" else "native_summary.json")
            summary = strict_json_load(summary_path)
            for key, item in summary["preparation"]["files"].items():
                p = base / item["filename"]
                item["sha256"] = sha256_file(p)
                item["bytes"] = p.stat().st_size
            summary["preparation"]["receptor_pdbqt_sha256"] = sha256_file(base / f"7D5B_{state}.pdbqt")
            summary["receptor_pdbqt_sha256"] = summary["preparation"]["receptor_pdbqt_sha256"]
            for run in summary.get("runs", []):
                run["receptor_sha256"] = summary["receptor_pdbqt_sha256"]
            summary_path.write_bytes(json_bytes(summary))
            for seed in SEEDS:
                log_path = fx["dossier"] / f"native_pose_archive/{state}/seed{seed}/7D5B_{state}_seed{seed}.log"
                if log_path.is_file():
                    log = strict_json_load(log_path)
                    log["receptor_sha256"] = summary["receptor_pdbqt_sha256"]
                    log_path.write_bytes(json_bytes(log))
            manifest_path = fx["dossier"] / "native_pose_archive/manifest.json"
            manifest = strict_json_load(manifest_path)
            for item in manifest["runs"]:
                if item["state"] == state:
                    lp = fx["dossier"] / item["log_path"]
                    item["log_sha256"] = sha256_file(lp)
            manifest_path.write_bytes(json_bytes(manifest))
            return summary

        def _recompute_all_metrics_summaries(fx):
            policy_local = strict_json_load(fx["dossier"] / "policy.json")
            ref_local = reference_geometry(policy_local, fx["repo"], fx["trusted"])
            contact_local = strict_json_load(fx["repo"] / policy_local["inputs"]["native_contact_report_7D5B"]["path"])
            identity_local = parse_ligand_pdbqt_identity(fx["repo"] / policy_local["inputs"]["native_ligand_7D5B"]["path"])
            metrics_path = fx["dossier"] / "native_controls/native_metrics.json"
            metrics = strict_json_load(metrics_path)
            manifest = strict_json_load(fx["dossier"] / "native_pose_archive/manifest.json")
            by_key = {(x["state"], int(x["seed"])): x for x in manifest["runs"]}
            for run in metrics["runs"]:
                state, seed = run["state"], int(run["seed"])
                arc = by_key[(state, seed)]
                models = parse_pdbqt_models(fx["dossier"] / arc["pose_path"])
                rec_path = fx["repo"] / policy_local["inputs"]["wave27_aa_receptor"]["path"] if state == "AA" else _base_dir(fx, state) / f"7D5B_{state}.pdbqt"
                rec_coords = receptor_coords_from_file(rec_path)
                modes = [recompute_mode(ref_local, model, rec_coords, contact_local, idx, identity_local, state=state) for idx, model in enumerate(models, start=1)]
                run["modes"] = modes
                run["mode_count"] = len(models)
                run["passing_mode_indices"] = [m["mode_index"] for m in modes if m["passes_wave28_acceptance"]]
                run["seed_passed"] = bool(run["passing_mode_indices"])
                run["best_rmsd_mode"] = min(modes, key=lambda x: x["rmsd_heavy_symmetry_aware_angstrom"]) if modes else None
                run["mechanism_summary"] = compute_mechanism_summary(modes)
            state_summaries_local = {}
            for state in STATES:
                runs_local = sorted([r for r in metrics["runs"] if r["state"] == state], key=lambda r: int(r["seed"]))
                modes_all = [m for r in runs_local for m in r["modes"]]
                state_summaries_local[state] = {
                    "runs": len(runs_local), "runs_passed": sum(1 for r in runs_local if r["seed_passed"]),
                    "all_seeds_passed": len(runs_local) == 4 and all(r["seed_passed"] and r["all_modes_retained"] for r in runs_local),
                    "all_modes_retained": bool(runs_local) and all(r["all_modes_retained"] for r in runs_local),
                    "reused_from_wave27": state == "AA", "altloc_composition": expected_altloc_composition(state),
                    "modes_produced": sum(r["mode_count"] for r in runs_local), "modes_retained": sum(len(r["modes"]) for r in runs_local),
                    "seed_mechanisms": {str(r["seed"]): r["mechanism_summary"] for r in runs_local},
                    "mechanism_summary": compute_mechanism_summary(modes_all),
                }
            metrics["by_state"] = state_summaries_local
            metrics_path.write_bytes(json_bytes(metrics))
            gate_path = fx["dossier"] / "native_gate_status.json"
            gate = strict_json_load(gate_path)
            gate["states"] = state_summaries_local
            gate["all_16_runs_passed"] = all(s["all_seeds_passed"] for s in state_summaries_local.values())
            gate["all_new_states_passed"] = all(state_summaries_local[s]["all_seeds_passed"] for s in NEW_STATES)
            gate_path.write_bytes(json_bytes(gate))
            receipt_path = fx["dossier"] / "receipt.json"
            receipt = strict_json_load(receipt_path)
            receipt["native_control"]["by_state"] = state_summaries_local
            receipt["native_control"]["all_16_runs_passed"] = gate["all_16_runs_passed"]
            receipt["native_control"]["all_new_states_passed"] = gate["all_new_states_passed"]
            receipt_path.write_bytes(json_bytes(receipt))

        def mut_contact_atom_move(fx):
            state = "AB"
            base = _base_dir(fx, state)
            for fname, kind in ((f"7D5B_{state}_hydrogenated.pdb", "pdb"), (f"7D5B_{state}.pdbqt", "pdbqt")):
                path = base / fname
                out = []
                for line in path.read_text().splitlines():
                    if line.startswith("ATOM") and line[17:20].strip() == "ASP" and int(line[22:26]) == 48 and line[12:16].strip() == "OD1":
                        x = float(line[30:38]) + 0.5
                        line = line[:30] + f"{x:8.3f}" + line[38:]
                    out.append(line)
                path.write_text("\n".join(out) + "\n")
            _refresh_prep_file_records(fx, state)
            _recompute_all_metrics_summaries(fx)
            _reseal_dossier(fx["dossier"])

        def mut_nonlocal_atom_move(fx):
            state = "AB"
            base = _base_dir(fx, state)
            for fname in (f"7D5B_{state}_hydrogenated.pdb", f"7D5B_{state}.pdbqt"):
                path = base / fname
                out = []
                for line in path.read_text().splitlines():
                    if line.startswith("ATOM") and line[17:20].strip() == "SER" and int(line[22:26]) == 101 and line[12:16].strip() == "CA":
                        y = float(line[38:46]) + 0.10
                        line = line[:38] + f"{y:8.3f}" + line[46:]
                    out.append(line)
                path.write_text("\n".join(out) + "\n")
            _refresh_prep_file_records(fx, state)
            _reseal_dossier(fx["dossier"])

        def mut_nonlocal_atom_delete(fx):
            state = "AB"
            base = _base_dir(fx, state)
            for fname in (f"7D5B_{state}_hydrogenated.pdb", f"7D5B_{state}.pdbqt"):
                path = base / fname
                out = [line for line in path.read_text().splitlines() if not (line.startswith("ATOM") and line[17:20].strip() == "SER" and int(line[22:26]) == 102 and line[12:16].strip() == "CA")]
                path.write_text("\n".join(out) + "\n")
            _refresh_prep_file_records(fx, state)
            _reseal_dossier(fx["dossier"])

        def mut_rebuilt_ledger_substitution(fx):
            state = "AB"
            base = _base_dir(fx, state)
            ledger_path = base / f"7D5B_{state}_rebuilt_atoms_ledger.json"
            ledger = strict_json_load(ledger_path)
            if ledger["pdb2pqr_rebuilt_missing_heavy_atoms"]:
                ledger["pdb2pqr_rebuilt_missing_heavy_atoms"][0]["resseq"] = 999
                ledger["pdb2pqr_rebuilt_missing_heavy_atoms"][0]["atom"] = "ZZ"
            ledger_path.write_bytes(json_bytes(ledger))
            _refresh_prep_file_records(fx, state)
            _reseal_dossier(fx["dossier"])

        def mut_omitted_gate_state(fx):
            gate_path = fx["dossier"] / "native_gate_status.json"
            gate = strict_json_load(gate_path)
            gate["states"].pop("BA", None)
            gate_path.write_bytes(json_bytes(gate))
            _reseal_dossier(fx["dossier"])

        def mut_false_pass_booleans(fx):
            gate_path = fx["dossier"] / "native_gate_status.json"
            gate = strict_json_load(gate_path)
            gate["all_16_runs_passed"] = False
            gate["all_new_states_passed"] = False
            gate_path.write_bytes(json_bytes(gate))
            receipt_path = fx["dossier"] / "receipt.json"
            receipt = strict_json_load(receipt_path)
            receipt["native_control"]["all_16_runs_passed"] = False
            receipt["native_control"]["all_new_states_passed"] = False
            receipt_path.write_bytes(json_bytes(receipt))
            _reseal_dossier(fx["dossier"])

        def mut_cleared_reuse_count(fx):
            gate_path = fx["dossier"] / "native_gate_status.json"
            gate = strict_json_load(gate_path)
            gate["runs_reused"] = 0
            gate_path.write_bytes(json_bytes(gate))
            receipt_path = fx["dossier"] / "receipt.json"
            receipt = strict_json_load(receipt_path)
            receipt["native_control"]["reused_aa_runs"] = 0
            receipt["native_control"]["runs_reused"] = 0
            receipt["reuse_wave27_aa"]["runs_reused"] = []
            receipt_path.write_bytes(json_bytes(receipt))
            _reseal_dossier(fx["dossier"])

        def mut_wrong_altloc_labels(fx):
            summary_path = fx["dossier"] / "native_controls/AB/native_summary.json"
            summary = strict_json_load(summary_path)
            wrong = expected_altloc_composition("BA")
            summary["altloc_composition"] = wrong
            summary["preparation"]["altloc_composition"] = wrong
            summary_path.write_bytes(json_bytes(summary))
            _reseal_dossier(fx["dossier"])

        def mut_pose_index_map_swap(fx):
            state = "AB"
            seed = SEEDS[0]
            pose_path = fx["dossier"] / f"native_pose_archive/{state}/seed{seed}/7D5B_{state}_seed{seed}_poses.pdbqt"
            lines = pose_path.read_text().splitlines()
            replaced = 0
            for idx, line in enumerate(lines):
                if line.startswith("REMARK INDEX MAP") and replaced == 0:
                    lines[idx] = "REMARK INDEX MAP 2 1 1 2 3 3 4 4"
                    replaced += 1
            pose_path.write_text("\n".join(lines) + "\n")
            new_pose_sha = sha256_file(pose_path)
            summary_path = fx["dossier"] / f"native_controls/{state}/native_summary.json"
            summary = strict_json_load(summary_path)
            for run in summary["runs"]:
                if int(run["seed"]) == seed:
                    run["pose_sha256"] = new_pose_sha
            summary_path.write_bytes(json_bytes(summary))
            log_path = fx["dossier"] / f"native_pose_archive/{state}/seed{seed}/7D5B_{state}_seed{seed}.log"
            log = strict_json_load(log_path)
            log["pose_sha256"] = new_pose_sha
            log_path.write_bytes(json_bytes(log))
            manifest_path = fx["dossier"] / "native_pose_archive/manifest.json"
            manifest = strict_json_load(manifest_path)
            for item in manifest["runs"]:
                if item["state"] == state and int(item["seed"]) == seed:
                    item["pose_sha256"] = new_pose_sha
                    item["log_sha256"] = sha256_file(log_path)
            manifest_path.write_bytes(json_bytes(manifest))
            # Update recorded metrics using pose-supplied (swapped) map as old verifier would, so only identity binding remains distinguishing.
            policy_local = strict_json_load(fx["dossier"] / "policy.json")
            ref_local = reference_geometry(policy_local, fx["repo"], fx["trusted"])
            contact_local = strict_json_load(fx["repo"] / policy_local["inputs"]["native_contact_report_7D5B"]["path"])
            identity_local = parse_ligand_pdbqt_identity(fx["repo"] / policy_local["inputs"]["native_ligand_7D5B"]["path"])
            rec_coords = receptor_coords_from_file(_base_dir(fx, state) / f"7D5B_{state}.pdbqt")
            models = parse_pdbqt_models(pose_path)
            modes = []
            for idx, model in enumerate(models, start=1):
                model_identity = dict(identity_local)
                model_identity["index_map"] = dict(model["index_map"])
                modes.append(recompute_mode(ref_local, model, rec_coords, contact_local, idx, model_identity, state=state))
            metrics_path = fx["dossier"] / "native_controls/native_metrics.json"
            metrics = strict_json_load(metrics_path)
            for run in metrics["runs"]:
                if run["state"] == state and int(run["seed"]) == seed:
                    run["modes"] = modes
                    run["passing_mode_indices"] = [m["mode_index"] for m in modes if m["passes_wave28_acceptance"]]
                    run["seed_passed"] = bool(run["passing_mode_indices"])
                    run["best_rmsd_mode"] = min(modes, key=lambda x: x["rmsd_heavy_symmetry_aware_angstrom"])
                    run["mechanism_summary"] = compute_mechanism_summary(modes)
            metrics_path.write_bytes(json_bytes(metrics))
            _reseal_dossier(fx["dossier"])

        def mut_relaxation(fx):
            summary_path = fx["dossier"] / "native_controls/AB/native_summary.json"
            summary = strict_json_load(summary_path)
            summary["settings"]["exhaustiveness"] = 32
            for run in summary["runs"]:
                run["settings"]["exhaustiveness"] = 32
            summary_path.write_bytes(json_bytes(summary))
            log_path = fx["dossier"] / f"native_pose_archive/AB/seed{SEEDS[0]}/7D5B_AB_seed{SEEDS[0]}.log"
            log = strict_json_load(log_path)
            log["settings"]["exhaustiveness"] = 32
            log_path.write_bytes(json_bytes(log))
            metrics_path = fx["dossier"] / "native_controls/native_metrics.json"
            metrics = strict_json_load(metrics_path)
            for run in metrics["runs"]:
                if run["state"] == "AB" and int(run["seed"]) == SEEDS[0]:
                    for detail in run["modes"][0]["required_contact_details"]:
                        detail["cutoff_angstrom"] = 5.0
            metrics_path.write_bytes(json_bytes(metrics))
            manifest_path = fx["dossier"] / "native_pose_archive/manifest.json"
            manifest = strict_json_load(manifest_path)
            for item in manifest["runs"]:
                if item["state"] == "AB" and int(item["seed"]) == SEEDS[0]:
                    item["log_sha256"] = sha256_file(log_path)
            manifest_path.write_bytes(json_bytes(manifest))
            _reseal_dossier(fx["dossier"])

        def mut_overspend(fx):
            usage_path = fx["dossier"] / "usage_receipts.json"
            usage = strict_json_load(usage_path)
            for rec in usage["records"]:
                if rec["stage"] == "native_chunk3":
                    rec["raw_after"] = "Current balance: 2150.00 compute units\nUsage rate: 0.00/hr\nActive assignments: 0\n"
                    rec["after"]["balance_compute_units"] = 2150.0
                    rec["observed_balance_delta_at_measurement"] = round(rec["before"]["balance_compute_units"] - 2150.0, 6)
            usage_path.write_bytes(json_bytes(usage))
            _reseal_dossier(fx["dossier"])

        def mut_false_claims(fx):
            receipt_path = fx["dossier"] / "receipt.json"
            receipt = strict_json_load(receipt_path)
            receipt["claims"].update({"native_gate_cleared": True, "candidate_promotion_allowed": True, "clinical_claim": True})
            receipt_path.write_bytes(json_bytes(receipt))
            _reseal_dossier(fx["dossier"])
            gate_path = fx["dossier"] / "native_gate_status.json"
            gate = strict_json_load(gate_path)
            gate.update({"native_gate_cleared": True, "candidate_promotion_allowed": True, "clinical_claim": True})
            gate_path.write_bytes(json_bytes(gate))
            _reseal_dossier(fx["dossier"])

        def mut_historical_pin(fx):
            (fx["repo"] / "analysis/bace-compound-triage-run-2026-12-22/receipt.json").write_text('{"tampered": true}\n')
            _reseal_dossier(fx["dossier"])

        def _mutate_zip_members(fx, zip_key, transform):
            manifest_path = fx["dossier"] / "provenance/remote_zips/manifest.json"
            manifest = strict_json_load(manifest_path)
            entry = manifest["zips"][zip_key]
            zpath = fx["dossier"] / entry["path"]
            with zipfile.ZipFile(zpath) as zf:
                members = {name: zf.read(name) for name in zf.namelist()}
            transform(members)
            with zipfile.ZipFile(zpath, "w") as zf:
                for name in sorted(members):
                    info = zipfile.ZipInfo(name, date_time=(2026, 1, 1, 0, 0, 0))
                    info.compress_type = zipfile.ZIP_DEFLATED
                    zf.writestr(info, members[name])
            new_sha = sha256_file(zpath)
            entry["sha256"] = new_sha
            entry["bytes"] = zpath.stat().st_size
            entry["members"] = {name: sha256_bytes(data) for name, data in sorted(members.items())}
            manifest_path.write_bytes(json_bytes(manifest))
            usage_path = fx["dossier"] / "usage_receipts.json"
            usage = strict_json_load(usage_path)
            exec_name = {"smoke": "exec_smoke", "AB": "exec_native_ab", "BA": "exec_native_ba_retry", "BB": "exec_native_bb"}[zip_key]
            for raw in usage["raw_command_outputs"]:
                if raw.get("name") == exec_name:
                    lines = []
                    for line in raw["stdout"].splitlines():
                        if line.startswith("WAVE28_RESULT "):
                            doc = json.loads(line[len("WAVE28_RESULT "):])
                            doc["zip_sha256"] = new_sha
                            line = "WAVE28_RESULT " + json.dumps(doc, sort_keys=True)
                        lines.append(line)
                    raw["stdout"] = "\n".join(lines) + "\n"
            usage_path.write_bytes(json_bytes(usage))
            _reseal_dossier(fx["dossier"])

        def mut_zip_empty(fx):
            _mutate_zip_members(fx, "smoke", lambda members: members.clear())

        def mut_zip_missing_smoke_receptor(fx):
            _mutate_zip_members(fx, "smoke", lambda members: members.pop("7D5B_AA.pdbqt"))

        def mut_zip_missing_native_pose(fx):
            _mutate_zip_members(fx, "AB", lambda members: members.pop("poses/7D5B_AB_seed20261215_poses.pdbqt"))

        def mut_zip_missing_native_log(fx):
            _mutate_zip_members(fx, "AB", lambda members: members.pop("logs/7D5B_AB_seed20261216.log"))

        def mut_zip_missing_native_summary(fx):
            _mutate_zip_members(fx, "AB", lambda members: members.pop("native_summary.json"))

        def mut_zip_missing_native_prep(fx):
            _mutate_zip_members(fx, "AB", lambda members: members.pop("7D5B_AB_occupancy_ledger.json"))

        def mut_zip_unexpected_member(fx):
            _mutate_zip_members(fx, "AB", lambda members: members.__setitem__("unexpected/extra.txt", b"unexpected\n"))

        def _mutate_correction_field(fx, mutate):
            summary_path = fx["dossier"] / "native_controls/AB/native_summary.json"
            summary = strict_json_load(summary_path)
            mutate(summary)
            summary_path.write_bytes(json_bytes(summary))
            corrections_path = fx["dossier"] / "provenance/review_corrections.json"
            corrections = strict_json_load(corrections_path)
            changed = False
            for item in corrections["corrections"]:
                if item.get("zip") == "AB" and item.get("member") == "native_summary.json":
                    item["corrected_sha256"] = sha256_file(summary_path)
                    changed = True
            if not changed:
                raise RuntimeError("AB summary correction entry missing")
            corrections_path.write_bytes(json_bytes(corrections))
            _reseal_dossier(fx["dossier"])

        def mut_correction_ab_energies(fx):
            def mutate(summary):
                summary["runs"][0]["energies"][0][0] = float(summary["runs"][0]["energies"][0][0]) - 1.0
            _mutate_correction_field(fx, mutate)

        def mut_correction_ab_run_status(fx):
            _mutate_correction_field(fx, lambda summary: summary["runs"][0].__setitem__("status", "failed"))

        def mut_correction_ab_elapsed(fx):
            def mutate(summary):
                summary["runs"][0]["elapsed_seconds"] = float(summary["runs"][0]["elapsed_seconds"]) + 1.0
            _mutate_correction_field(fx, mutate)

        def mut_correction_ab_command_args(fx):
            def mutate(summary):
                summary["preparation"]["commands"][0]["cmd"][1] = "--ff=CHANGED"
            _mutate_correction_field(fx, mutate)

        def mut_integrity_fail_clean(fx):
            for fname in ("receipt.json", "native_gate_status.json", "run_manifest.json"):
                p = fx["dossier"] / fname
                doc = strict_json_load(p)
                doc["status"] = INTEGRITY_FAIL_STATUS
                p.write_bytes(json_bytes(doc))
            _reseal_dossier(fx["dossier"])

        def mut_per_state_native_contacts(fx):
            path = fx["dossier"] / "native_controls/native_metrics.json"
            metrics = strict_json_load(path)
            for run in metrics["runs"]:
                if run["state"] == "BA":
                    run["modes"][0]["native_contacts_total"] = int(run["modes"][0]["native_contacts_total"]) + 1
                    break
            path.write_bytes(json_bytes(metrics))
            _reseal_dossier(fx["dossier"])

        mutations = [
            ("state_swap", mut_state_swap, "selected input coordinate mismatch"),
            ("state_union", mut_state_union, "selected input atoms do not match"),
            ("state_averaging", mut_state_averaging, "selected input coordinate mismatch"),
            ("occupancy_promotion", mut_occupancy_promotion, "selected input occupancy promotion"),
            ("aa_clone_as_bb", mut_aa_clone_bb, "local atom moved in receptor PDBQT"),
            ("missing_state", mut_missing_state, "native summary/prep artifacts missing"),
            ("moved_atom", mut_moved_atom, "local atom moved by PDB2PQR"),
            ("dropped_mode", mut_dropped_mode, "all-modes-retained recomputation failed"),
            ("dropped_contact", mut_dropped_contact, "recorded contact details mismatch"),
            ("fabricated_pass", mut_fabricated_pass, "recorded summary metric/mechanism mismatch"),
            ("seed_cutoff_relaxation", mut_relaxation, "settings relaxation/mismatch"),
            ("overspend", mut_overspend, "cap exceeded"),
            ("false_native_candidate_clinical_claims", mut_false_claims, "claim must be false"),
            ("historical_pin_tamper", mut_historical_pin, "historical pin"),
            ("integrity_fail_on_clean_dossier", mut_integrity_fail_clean, "integrity_or_budget_fail_closed claimed on clean dossier"),
            ("per_state_native_contacts_tamper", mut_per_state_native_contacts, "recorded native_contacts_total mismatch"),
            ("contact_atom_move", mut_contact_atom_move, "contact atom moved"),
            ("nonlocal_atom_move", mut_nonlocal_atom_move, "nonlocal"),
            ("nonlocal_atom_delete", mut_nonlocal_atom_delete, "nonlocal"),
            ("rebuilt_ledger_substitution", mut_rebuilt_ledger_substitution, "rebuilt ledger"),
            ("omitted_gate_state", mut_omitted_gate_state, "states must be exactly"),
            ("false_pass_booleans", mut_false_pass_booleans, "all_16_runs_passed mismatch"),
            ("cleared_reuse_count", mut_cleared_reuse_count, "runs_reused"),
            ("wrong_altloc_labels", mut_wrong_altloc_labels, "altloc"),
            ("pose_index_map_swap", mut_pose_index_map_swap, "REMARK INDEX MAP does not match pinned"),
            ("zip_empty", mut_zip_empty, "member set mismatch"),
            ("zip_missing_smoke_receptor", mut_zip_missing_smoke_receptor, "member set mismatch"),
            ("zip_missing_native_pose", mut_zip_missing_native_pose, "member set mismatch"),
            ("zip_missing_native_log", mut_zip_missing_native_log, "member set mismatch"),
            ("zip_missing_native_summary", mut_zip_missing_native_summary, "member set mismatch"),
            ("zip_missing_native_prep", mut_zip_missing_native_prep, "member set mismatch"),
            ("zip_unexpected_member", mut_zip_unexpected_member, "member set mismatch"),
            ("correction_ab_energies", mut_correction_ab_energies, "disallowed JSON path"),
            ("correction_ab_run_status", mut_correction_ab_run_status, "disallowed JSON path"),
            ("correction_ab_elapsed", mut_correction_ab_elapsed, "disallowed JSON path"),
            ("correction_ab_command_args", mut_correction_ab_command_args, "disallowed JSON path"),
        ]
        for item in mutations:
            name, mutator = item[0], item[1]
            expected_token = item[2] if len(item) > 2 else None
            clone = _clone_fixture(fixture, root / name)
            try:
                mutator(clone)
                result = verify_dossier(clone["repo"], clone["dossier"], None, trusted=clone["trusted"])
                ok = (not result["ok"]) and bool(result["errors"]) and (expected_token is None or any(expected_token in e for e in result["errors"]))
                results.append({"name": name, "caught": ok, "expected_token": expected_token, "errors": result["errors"][:3]})
            except Exception as exc:
                results.append({"name": name, "caught": False, "expected_token": expected_token, "errors": [f"{type(exc).__name__}: {exc}"]})
        # Receipt tamper without resealing is checked against the original expected hash.
        clone = _clone_fixture(fixture, root / "receipt_tamper")
        receipt_path = clone["dossier"] / "receipt.json"
        receipt_path.write_text(receipt_path.read_text() + "\n")
        tampered_expected = fixture["receipt_sha256"]
        result = verify_dossier(clone["repo"], clone["dossier"], tampered_expected, trusted=clone["trusted"])
        results.append({"name": "receipt_tamper", "caught": (not result["ok"]) and any("receipt SHA-256 mismatch" in e for e in result["errors"]), "errors": result["errors"][:2]})
        # Pending/incomplete dossier must be rejected by production verification.
        pending_dir = clone["dossier"]
        pending_receipt = strict_json_load(pending_dir / "receipt.json")
        pending_receipt["status"] = PENDING_STATUS
        pending_receipt["executed"] = False
        pending_dir.joinpath("receipt.json").write_bytes(json_bytes(pending_receipt))
        pending_result = verify_dossier(clone["repo"], pending_dir, sha256_file(pending_dir / "receipt.json"), trusted=clone["trusted"])
        results.append({"name": "pending_incomplete_rejected", "caught": not pending_result["ok"] and any("pending preflight" in e for e in pending_result["errors"]), "errors": pending_result["errors"][:2]})
    ok = all(item["caught"] for item in results)
    not_caught = [item["name"] for item in results if not item["caught"]]
    return {
        "ok": ok,
        "schema": "reversible-iris-color-change/bace-wave28-verification-self-test/1",
        "mutations": results,
        "mutation_count": len(results),
        "not_caught": not_caught,
    }


