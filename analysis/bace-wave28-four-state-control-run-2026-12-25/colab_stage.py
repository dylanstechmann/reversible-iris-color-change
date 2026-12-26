#!/usr/bin/env python3
"""Self-contained Colab CPU stage for Wave28 four-state BACE2 control.

The local orchestrator injects a gzip+base64 payload into PAYLOAD_B64 and sends
the result to a Colab CPU kernel with `colab exec -f`. The stage installs only
the pinned Wave28 wheels, validates every input hash, builds exactly one
deposited-altloc state receptor with the copied Wave22 raw-mmCIF selection
functions plus PDB2PQR and Meeko, and either validates the AA rebuild (smoke)
or docks the four fixed seeds (AB, BA, BB). It never builds candidate ligands,
never enumerates altloc combinations, and never pads or filters produced modes.
"""
from __future__ import annotations

import argparse
import base64
import tempfile
import gzip
import hashlib
import json
import math
import os
import platform
import re
import shutil
import subprocess
import sys
import time
import traceback
import zipfile
from pathlib import Path

PAYLOAD_B64 = "__WAVE28_PAYLOAD__"
WORK = Path("/content/wave28")
VARIABLE_RESIDUES = {("134", "ILE"): 0, ("245", "THR"): 1}
LOCAL_HEAVY_LIMIT = 0.001


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(Path(path).read_bytes())


def json_bytes(obj) -> bytes:
    return (json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=True) + "\n").encode("utf-8")


def write_json(path: Path, obj) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(json_bytes(obj))


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def load_payload() -> dict:
    if PAYLOAD_B64 == "__WAVE28_PAYLOAD__":
        raise SystemExit("no injected payload")
    raw = gzip.decompress(base64.b64decode(PAYLOAD_B64.encode("ascii")))
    return json.loads(raw.decode("utf-8"))


def _safe_rel(root: Path, rel: str) -> Path:
    if not isinstance(rel, str) or not rel or "\x00" in rel or "\\" in rel or rel.startswith("/") or Path(rel).is_absolute():
        raise SystemExit(f"unsafe payload path: {rel!r}")
    if any(part == ".." for part in Path(rel).parts):
        raise SystemExit(f"unsafe payload traversal: {rel!r}")
    root_res = root.resolve()
    cand = (root_res / rel).resolve()
    if not cand.is_relative_to(root_res) or cand == root_res:
        raise SystemExit(f"unsafe payload path escapes root: {rel!r}")
    return cand


def materialize(payload: dict) -> tuple[Path, dict]:
    root = WORK / "inputs"
    for subdir in (root, WORK / "outputs", WORK / "poses", WORK / "logs"):
        if subdir.exists():
            shutil.rmtree(subdir)
        subdir.mkdir(parents=True, exist_ok=True)
    for rel, encoded in payload["files"].items():
        target = _safe_rel(root, rel)
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(base64.b64decode(encoded.encode("ascii")))
    for rel, expected in payload["input_hashes"].items():
        actual = sha256_file(_safe_rel(root, rel))
        if actual != expected:
            raise SystemExit(f"input hash mismatch: {rel}: {actual} != {expected}")
    return root, payload


def install_requirements(payload: dict) -> dict:
    req = WORK / "requirements.txt"
    req.parent.mkdir(parents=True, exist_ok=True)
    req.write_text(payload["requirements"], encoding="utf-8")
    cmd = [sys.executable, "-m", "pip", "install", "--no-deps", "--require-hashes", "-r", str(req)]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False, timeout=600)
    log = {
        "command": " ".join(cmd),
        "exit_code": proc.returncode,
        "stdout_tail": proc.stdout[-6000:],
        "stderr_tail": proc.stderr[-6000:],
    }
    if proc.returncode != 0:
        raise SystemExit(f"pinned install failed: {proc.returncode}\n{proc.stderr[-3000:]}")
    return log


def parse_mmcif_atom_site(path: Path) -> list[dict[str, str]]:
    """Copied pure parser from analysis/run_bace_compound_triage.py."""
    lines = path.read_text(encoding="utf-8").splitlines()
    start = None
    for index, line in enumerate(lines):
        if line.strip() == "_atom_site.group_PDB":
            start = index
            break
    if start is None:
        raise ValueError(f"no _atom_site group_PDB header in {path}")
    columns: list[str] = []
    index = start
    while index < len(lines) and lines[index].strip().startswith("_atom_site."):
        columns.append(lines[index].strip().split(".", 1)[1])
        index += 1
    rows: list[dict[str, str]] = []
    while index < len(lines):
        stripped = lines[index].strip()
        if stripped.startswith("#"):
            break
        if stripped.startswith("ATOM ") or stripped.startswith("HETATM "):
            parts = stripped.split()
            if len(parts) != len(columns):
                raise ValueError(f"unexpected atom_site row width in {path}: {len(parts)} vs {len(columns)}")
            rows.append(dict(zip(columns, parts)))
        index += 1
    return rows


def write_proxy_pdb(atoms: list[dict], path: Path) -> None:
    """Copied PDB writer from analysis/run_bace_compound_triage.py."""
    lines = []
    for serial, atom in enumerate(atoms, start=1):
        name = atom["name"]
        name_field = f" {name:<3s}" if len(name) <= 3 else f"{name[:4]}"
        lines.append(
            f"ATOM  {serial:5d} {name_field} {atom['resname']:>3s} {atom['chain']}{atom['resseq']:4d}{atom['icode']:1s}"
            f"   {atom['x']:8.3f}{atom['y']:8.3f}{atom['z']:8.3f}{atom['occupancy']:6.2f}{atom['bfactor']:6.2f}"
            f"          {atom['element']:>2s}"
        )
    lines.append("END")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def state_altlocs(state: str) -> dict[tuple[str, str], str]:
    if state not in {"AA", "AB", "BA", "BB"}:
        raise ValueError(f"unknown state: {state}")
    return {("134", "ILE"): state[0], ("245", "THR"): state[1]}


def select_state_atoms(cif_path: Path, state: str) -> dict:
    """Exact Wave22 selection with only ILE134/THR245 altlocs varied by state."""
    rows = parse_mmcif_atom_site(cif_path)
    chain_rows = [
        row
        for row in rows
        if row.get("auth_asym_id") == "A"
        and row.get("group_PDB") == "ATOM"
        and row.get("label_entity_id") == "1"
        and row.get("pdbx_PDB_model_num") == "1"
    ]
    desired = state_altlocs(state)
    altloc_residue_map: dict[tuple[str, str], set[str]] = {}
    for row in chain_rows:
        alt = row.get("label_alt_id", ".")
        if alt in (".", "?", ""):
            continue
        key = (row["auth_seq_id"], row["auth_comp_id"])
        altloc_residue_map.setdefault(key, set()).add(alt)
    altloc_residues = []
    for (resseq, resname), states in sorted(altloc_residue_map.items()):
        selected = desired.get((resseq, resname), "A")
        if selected not in states:
            raise ValueError(f"requested altloc {selected} absent for {resname} {resseq}")
        altloc_residues.append({"resseq": int(resseq), "resname": resname, "states": sorted(states), "selected": selected})
    selected_rows = []
    dropped_rows = 0
    selected_alt_by_residue: dict[tuple[str, str], set[str]] = {}
    for row in chain_rows:
        alt = row.get("label_alt_id", ".")
        key = (row["auth_seq_id"], row["auth_comp_id"])
        if alt in (".", "?", ""):
            selected_rows.append(row)
            continue
        wanted = desired.get(key, "A")
        if alt == wanted:
            selected_rows.append(row)
            selected_alt_by_residue.setdefault(key, set()).add(alt)
        else:
            dropped_rows += 1
    for key, states in altloc_residue_map.items():
        wanted = desired.get(key, "A")
        if selected_alt_by_residue.get(key) != {wanted}:
            raise ValueError(f"altloc selection policy violation for {key}: {selected_alt_by_residue.get(key)} != {wanted}")
    atoms: list[dict] = []
    for row in selected_rows:
        icode = row.get("pdbx_PDB_ins_code", "?")
        if icode in ("?", "."):
            icode = " "
        atoms.append(
            {
                "name": row["label_atom_id"],
                "element": row["type_symbol"],
                "resname": row["auth_comp_id"],
                "chain": row["auth_asym_id"],
                "resseq": int(row["auth_seq_id"]),
                "icode": icode[:1],
                "x": float(row["Cartn_x"]),
                "y": float(row["Cartn_y"]),
                "z": float(row["Cartn_z"]),
                "occupancy": float(row["occupancy"]),
                "bfactor": float(row.get("B_iso_or_equiv", "0")),
            }
        )
    return {
        "atoms": atoms,
        "altloc_residues": altloc_residues,
        "selected_rows": len(selected_rows),
        "dropped_altloc_rows": dropped_rows,
        "chain_rows": len(chain_rows),
        "selected_alt_by_residue": {f"{k[1]}:{k[0]}": sorted(v) for k, v in sorted(selected_alt_by_residue.items())},
    }


def verify_wave20_state_hashes(local_state_path: Path, selectors_doc: dict, state: str) -> None:
    data = json.loads(local_state_path.read_text(encoding="utf-8"))
    desired = state_altlocs(state)
    by_state_id = {record["state_id"]: record for record in data["records"]}
    for variable in selectors_doc["variable_residues"]:
        resseq = str(variable["auth_seq"])
        resname = variable["auth_resname"]
        altloc = desired[(resseq, resname)]
        state_id = f"7D5B:1:A:{resname}:{resseq}:{altloc}"
        record = by_state_id.get(state_id)
        if record is None:
            raise SystemExit(f"Wave20 local state record missing: {state_id}")
        expected = variable["altloc_coordinate_sha256"][altloc]
        if record.get("coordinate_sha256") != expected:
            raise SystemExit(f"Wave20 local state coordinate hash mismatch: {state_id}")
        if record.get("occupancies") != [0.5] or record.get("occupancy_rewritten") is not False:
            raise SystemExit(f"Wave20 local state occupancy metadata mismatch: {state_id}")


def parse_pdb_atom_lines(path: Path) -> list[dict]:
    atoms: list[dict] = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.startswith("ATOM"):
            continue
        if len(line) < 54:
            continue
        name = line[12:16].strip()
        resname = line[17:20].strip()
        chain = line[21:22]
        resseq = int(line[22:26])
        element = line[76:78].strip() if len(line) >= 78 else ""
        if not element:
            element = re.sub(r"[^A-Za-z]", "", name)[:1]
        occupancy = float(line[54:60]) if len(line) >= 60 and line[54:60].strip() else None
        bfactor = float(line[60:66]) if len(line) >= 66 and line[60:66].strip() else None
        atoms.append(
            {
                "name": name,
                "resname": resname,
                "chain": chain,
                "resseq": resseq,
                "x": float(line[30:38]),
                "y": float(line[38:46]),
                "z": float(line[46:54]),
                "occupancy": occupancy,
                "bfactor": bfactor,
                "element": element.upper(),
            }
        )
    return atoms


def parse_pdbqt_atom_lines(path: Path) -> list[dict]:
    atoms: list[dict] = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.startswith("ATOM"):
            continue
        tokens = line.split()
        if len(tokens) < 13:
            continue
        atom = {
            "serial": int(tokens[1]),
            "name": tokens[2],
            "resname": tokens[3],
            "chain": tokens[4],
            "resseq": int(tokens[5]),
            "x": float(tokens[6]),
            "y": float(tokens[7]),
            "z": float(tokens[8]),
            "occupancy": line[54:60].strip() if len(line) >= 60 else "",
            "charge": tokens[11],
            "ad_type": tokens[12],
        }
        atom["heavy"] = not atom["ad_type"].strip().upper().startswith("H")
        atoms.append(atom)
    return atoms


def parse_pdbqt_models(path: Path) -> list[dict]:
    text = path.read_text(encoding="utf-8", errors="replace")
    models = []
    current = None
    for line in text.splitlines():
        if line.startswith("MODEL"):
            if current is not None:
                models.append(current)
            current = {"score": None, "atoms": []}
        elif line.startswith("REMARK VINA RESULT:") and current is not None:
            match = re.search(r"(-?\d+(?:\.\d+)?)\s+(-?\d+(?:\.\d+)?)\s+(-?\d+(?:\.\d+)?)", line)
            if match:
                current["score"] = float(match.group(1))
        elif line.startswith("ATOM") and current is not None:
            tokens = line.split()
            if len(tokens) >= 12:
                current["atoms"].append(
                    {
                        "serial": int(tokens[1]),
                        "name": tokens[2],
                        "x": float(tokens[5]),
                        "y": float(tokens[6]),
                        "z": float(tokens[7]),
                        "ad_type": tokens[11],
                    }
                )
        elif line.startswith("ENDMDL") and current is not None:
            models.append(current)
            current = None
    if current is not None:
        models.append(current)
    return models


def run_subprocess_logged(cmd: list[str], cwd: Path, log_path: Path) -> int:
    log_path.parent.mkdir(parents=True, exist_ok=True)
    completed = subprocess.run(cmd, cwd=str(cwd), capture_output=True, text=True, check=False, timeout=600)
    log_path.write_text(
        "COMMAND: " + json.dumps(cmd) + "\nEXIT_CODE: " + str(completed.returncode) + "\nSTDOUT:\n" + completed.stdout + "\nSTDERR:\n" + completed.stderr,
        encoding="utf-8",
    )
    return int(completed.returncode)


class PreparationError(RuntimeError):
    pass


def resolve_tool(name: str) -> str:
    candidate = Path(sys.executable).parent / name
    if candidate.is_file():
        return str(candidate)
    found = shutil.which(name)
    if found:
        return found
    raise PreparationError(f"required tool missing on PATH: {name}")


def prepare_state_receptor(state: str, inputs: Path, payload: dict) -> dict:
    cif_path = inputs / "7D5B.cif"
    selectors_doc = payload["selectors"]
    verify_wave20_state_hashes(inputs / "local_state_geometry.json", selectors_doc, state)
    selected = select_state_atoms(cif_path, state)
    if selected["chain_rows"] != 2921 or selected["selected_rows"] != 2804 or selected["dropped_altloc_rows"] != 117:
        raise PreparationError(
            f"raw CIF selection counts drift for {state}: chain={selected['chain_rows']} selected={selected['selected_rows']} dropped={selected['dropped_altloc_rows']}"
        )
    if len(selected["altloc_residues"]) != 15:
        raise PreparationError(f"expected 15 deposited altloc residues, got {len(selected['altloc_residues'])}")
    other = [item for item in selected["altloc_residues"] if (item["resseq"], item["resname"]) not in {(134, "ILE"), (245, "THR")}]
    if len(other) != 13 or any(item["selected"] != "A" or item["states"] != ["A", "B"] for item in other):
        raise PreparationError("other 13 altloc A-selected complete proxy policy failed")
    input_pdb = WORK / f"7D5B_{state}_selected_input.pdb"
    h_pdb = WORK / f"7D5B_{state}_hydrogenated.pdb"
    pqr_path = WORK / f"7D5B_{state}.pqr"
    prefix = WORK / f"7D5B_{state}"
    pdbqt_path = WORK / f"7D5B_{state}.pdbqt"
    pdb2pqr_log = WORK / f"7D5B_{state}_pdb2pqr.log"
    meeko_log = WORK / f"7D5B_{state}_meeko.log"
    write_proxy_pdb(selected["atoms"], input_pdb)

    pdb2pqr_cmd = [
        resolve_tool("pdb2pqr30"),
        "--ff=PARSE",
        "--with-ph=7.0",
        "--keep-chain",
        "--pdb-output",
        str(h_pdb),
        str(input_pdb),
        str(pqr_path),
    ]
    rc1 = run_subprocess_logged(pdb2pqr_cmd, WORK, pdb2pqr_log)
    meeko_cmd = [resolve_tool("mk_prepare_receptor.py"), "--read_pdb", str(h_pdb), "-o", str(prefix), "-p"]
    rc2 = run_subprocess_logged(meeko_cmd, WORK, meeko_log)
    if rc1 != 0 or rc2 != 0 or not h_pdb.is_file() or not pqr_path.is_file() or not pdbqt_path.is_file():
        raise PreparationError(f"receptor preparation failed for {state}: pdb2pqr={rc1} meeko={rc2}")

    input_atoms = parse_pdb_atom_lines(input_pdb)
    h_atoms = parse_pdb_atom_lines(h_pdb)
    pdbqt_atoms = parse_pdbqt_atom_lines(pdbqt_path)

    input_heavy = {(a["resseq"], a["resname"], a["name"]): a for a in input_atoms if a["element"] != "H"}
    h_heavy = {(a["resseq"], a["resname"], a["name"]): a for a in h_atoms if a["element"] != "H"}
    h_all_keys = {(a["resseq"], a["resname"], a["name"]) for a in h_atoms}
    local_keys = sorted(key for key in input_heavy if key[0] in (134, 245))
    expected_local = 15
    if len(local_keys) != expected_local:
        raise PreparationError(f"local variable heavy atom count {len(local_keys)} != {expected_local}")
    local_preservation = []
    for key in local_keys:
        before = input_heavy[key]
        after = h_heavy.get(key)
        if after is None or key not in h_all_keys:
            raise PreparationError(f"local variable heavy atom missing after PDB2PQR: {key}")
        distance = math.dist((before["x"], before["y"], before["z"]), (after["x"], after["y"], after["z"]))
        if distance > LOCAL_HEAVY_LIMIT + 1e-9:
            raise PreparationError(f"local variable heavy atom moved by PDB2PQR: {key}: {distance:.6f} A")
        local_preservation.append(
            {
                "resseq": key[0],
                "resname": key[1],
                "atom": key[2],
                "selected_input_xyz": [before["x"], before["y"], before["z"]],
                "hydrogenated_xyz": [after["x"], after["y"], after["z"]],
                "displacement_angstrom": round(distance, 6),
                "survives_within_0.001A": True,
            }
        )

    pdbqt_heavy = {(a["resseq"], a["resname"], a["name"]): a for a in pdbqt_atoms if a["heavy"]}
    local_pdbqt = []
    for key in local_keys:
        if key not in pdbqt_heavy:
            raise PreparationError(f"local variable heavy atom missing from Meeko PDBQT: {key}")
        after = h_heavy[key]
        rec = pdbqt_heavy[key]
        distance = math.dist((after["x"], after["y"], after["z"]), (rec["x"], rec["y"], rec["z"]))
        if distance > LOCAL_HEAVY_LIMIT + 1e-9:
            raise PreparationError(f"local variable heavy atom moved in Meeko PDBQT: {key}: {distance:.6f} A")
        local_pdbqt.append(
            {
                "resseq": key[0],
                "resname": key[1],
                "atom": key[2],
                "hydrogenated_xyz": [after["x"], after["y"], after["z"]],
                "pdbqt_xyz": [rec["x"], rec["y"], rec["z"]],
                "displacement_angstrom": round(distance, 6),
                "pdbqt_occupancy": rec["occupancy"],
                "pdbqt_charge": rec["charge"],
                "pdbqt_ad_type": rec["ad_type"],
            }
        )

    moved_retained = []
    origin_ledger_atoms = []
    rebuilt_missing = []
    added_oxt = []
    hydrogen_count = 0
    for atom in h_atoms:
        key = (atom["resseq"], atom["resname"], atom["name"])
        if atom["element"] == "H":
            hydrogen_count += 1
            origin_ledger_atoms.append(
                {"resseq": key[0], "resname": key[1], "atom": key[2], "element": "H", "origin": "pdb2pqr_added_hydrogen"}
            )
            continue
        if key in input_heavy:
            before = input_heavy[key]
            distance = math.dist((before["x"], before["y"], before["z"]), (atom["x"], atom["y"], atom["z"]))
            if distance > 0.001 + 1e-9:
                moved_retained.append(
                    {
                        "resname": key[1],
                        "resseq": key[0],
                        "atom": key[2],
                        "displacement_angstrom": round(distance, 4),
                        "selected_input_xyz": [before["x"], before["y"], before["z"]],
                        "pdb2pqr_xyz": [atom["x"], atom["y"], atom["z"]],
                    }
                )
                origin = "deposited_selected_moved"
            else:
                origin = "deposited_selected_retained"
            origin_ledger_atoms.append(
                {
                    "resseq": key[0],
                    "resname": key[1],
                    "atom": key[2],
                    "element": atom["element"],
                    "origin": origin,
                    "displacement_angstrom": round(distance, 6),
                }
            )
        else:
            if key[2] == "OXT":
                added_oxt.append(f"{key[1]}:{key[0]}:{key[2]}")
                origin = "pdb2pqr_added_oxt"
            else:
                rebuilt_missing.append({"resname": key[1], "resseq": key[0], "atom": key[2], "count": 1})
                origin = "pdb2pqr_rebuilt_missing_heavy"
            origin_ledger_atoms.append(
                {
                    "resseq": key[0],
                    "resname": key[1],
                    "atom": key[2],
                    "element": atom["element"],
                    "origin": origin,
                }
            )
    moved_retained.sort(key=lambda item: (-item["displacement_angstrom"], item["resseq"], item["atom"]))
    rebuilt_missing.sort(key=lambda item: (item["resseq"], item["atom"]))

    contact_report = json.loads((inputs / "7D5B-native-contact-report.json").read_text(encoding="utf-8"))
    contact_atoms = []
    for contact in contact_report["required_catalytic_contacts"]:
        rec = contact["receptor"]
        key = (int(rec["resseq"]), rec["resname"], rec["atom"])
        if key not in pdbqt_heavy:
            raise PreparationError(f"required contact receptor atom missing from PDBQT: {key}")
        if key not in h_heavy:
            raise PreparationError(f"required contact receptor atom missing from hydrogenated PDB: {key}")
        h_atom = h_heavy[key]
        rec_atom = pdbqt_heavy[key]
        distance = math.dist((h_atom["x"], h_atom["y"], h_atom["z"]), (rec_atom["x"], rec_atom["y"], rec_atom["z"]))
        if distance > LOCAL_HEAVY_LIMIT + 1e-9:
            raise PreparationError(f"required contact receptor atom moved in PDBQT: {key}: {distance:.6f} A")
        contact_atoms.append(
            {
                "receptor": f"{key[1]}:{key[0]}:{key[2]}",
                "ligand_atom": contact["ligand_atom"],
                "pdbqt_xyz": [rec_atom["x"], rec_atom["y"], rec_atom["z"]],
                "hydrogenated_xyz": [h_atom["x"], h_atom["y"], h_atom["z"]],
                "displacement_angstrom": round(distance, 6),
            }
        )

    selected_occupancies = sorted({round(a["occupancy"], 4) for a in input_atoms if a["occupancy"] is not None})
    h_occupancies = sorted({round(a["occupancy"], 4) for a in h_atoms if a["occupancy"] is not None})
    pdbqt_occupancies = sorted({atom["occupancy"] for atom in pdbqt_atoms})
    local_input_occ = {f"{k[1]}:{k[0]}:{k[2]}": input_heavy[k]["occupancy"] for k in local_keys}
    local_pdbqt_occ = {f"{k[1]}:{k[0]}:{k[2]}": pdbqt_heavy[k]["occupancy"] for k in local_keys}
    occupancy_ledger = {
        "schema": "reversible-iris-color-change/bace-wave28-occupancy-ledger/1",
        "state": state,
        "selected_input_unique_occupancies": selected_occupancies,
        "hydrogenated_pdb_unique_occupancies": h_occupancies,
        "receptor_pdbqt_unique_occupancies": pdbqt_occupancies,
        "local_selected_input_occupancies": local_input_occ,
        "local_pdbqt_occupancies": local_pdbqt_occ,
        "occupancy_rewritten_by_preparation": True,
        "note": "Deposited selected altloc occupancy 0.50 is rewritten to 1.00 in the Meeko receptor PDBQT; this does not promote any altloc or global conformer.",
        "occupancy_promotion": False,
    }
    atom_origin_ledger = {
        "schema": "reversible-iris-color-change/bace-wave28-atom-origin-ledger/1",
        "state": state,
        "selected_input_heavy_atom_count": len(input_heavy),
        "hydrogenated_heavy_atom_count": len(h_heavy),
        "pdb2pqr_hydrogen_count": hydrogen_count,
        "receptor_pdbqt_atom_count": len(pdbqt_atoms),
        "receptor_pdbqt_heavy_atom_count": len(pdbqt_heavy),
        "origin_counts": {
            "deposited_selected_retained": sum(1 for item in origin_ledger_atoms if item["origin"] == "deposited_selected_retained"),
            "deposited_selected_moved": len(moved_retained),
            "pdb2pqr_rebuilt_missing_heavy": len(rebuilt_missing),
            "pdb2pqr_added_oxt": len(added_oxt),
            "pdb2pqr_added_hydrogen": hydrogen_count,
        },
        "local_variable_preservation": local_preservation,
        "local_variable_pdbqt": local_pdbqt,
        "required_contact_atoms": contact_atoms,
        "atoms": origin_ledger_atoms,
    }
    rebuilt_ledger = {
        "schema": "reversible-iris-color-change/bace-wave28-rebuilt-atoms-ledger/1",
        "state": state,
        "local_altloc_selector_generated_coordinates": False,
        "local_altloc_selector_sidechain_invention": False,
        "pdb2pqr_coordinate_rebuilding_performed": True,
        "pdb2pqr_rebuilt_missing_heavy_atoms": rebuilt_missing,
        "pdb2pqr_rebuilt_missing_heavy_atom_count_excluding_oxt": len(rebuilt_missing),
        "pdb2pqr_added_oxt": added_oxt,
        "pdb2pqr_added_oxt_count": len(added_oxt),
        "pdb2pqr_hydrogen_count": hydrogen_count,
        "pdb2pqr_moved_retained_heavy_atoms": moved_retained,
        "pdb2pqr_moved_retained_heavy_atom_count_gt_0.001A": len(moved_retained),
        "note": "The local altloc selector uses deposited state-selected altloc coordinates only; PDB2PQR independently rebuilds missing heavy atoms and moves retained heavy atoms in the proxy receptor; all preparation repairs are recorded explicitly.",
    }
    write_json(WORK / f"7D5B_{state}_atom_origin_ledger.json", atom_origin_ledger)
    write_json(WORK / f"7D5B_{state}_rebuilt_atoms_ledger.json", rebuilt_ledger)
    write_json(WORK / f"7D5B_{state}_occupancy_ledger.json", occupancy_ledger)
    files = {
        "selected_input_pdb": input_pdb.name,
        "hydrogenated_pdb": h_pdb.name,
        "pqr": pqr_path.name,
        "receptor_pdbqt": pdbqt_path.name,
        "pdb2pqr_log": pdb2pqr_log.name,
        "meeko_log": meeko_log.name,
        "atom_origin_ledger": f"7D5B_{state}_atom_origin_ledger.json",
        "rebuilt_atoms_ledger": f"7D5B_{state}_rebuilt_atoms_ledger.json",
        "occupancy_ledger": f"7D5B_{state}_occupancy_ledger.json",
    }
    return {
        "state": state,
        "status": "completed",
        "altloc_composition": {
            "ILE134_altloc": state[0],
            "THR245_altloc": state[1],
            "other_13_altlocs": "A-selected complete proxy",
        },
        "selection": {
            "chain_rows": selected["chain_rows"],
            "selected_rows": selected["selected_rows"],
            "dropped_altloc_rows": selected["dropped_altloc_rows"],
            "altloc_residue_count": len(selected["altloc_residues"]),
            "other_altloc_count": len(other),
            "selected_altloc_by_residue": selected["selected_alt_by_residue"],
            "raw_cif_sha256": sha256_file(cif_path),
        },
        "commands": [
            {"cmd": pdb2pqr_cmd, "exit_code": rc1, "log": pdb2pqr_log.name},
            {"cmd": meeko_cmd, "exit_code": rc2, "log": meeko_log.name},
        ],
        "files": {name: {"filename": filename, "sha256": sha256_file(WORK / filename), "bytes": (WORK / filename).stat().st_size} for name, filename in files.items()},
        "local_atom_preservation": {
            "max_displacement_angstrom": LOCAL_HEAVY_LIMIT,
            "local_heavy_atom_count": len(local_keys),
            "all_local_atoms_present": True,
            "moved_or_missing": False,
            "details": local_preservation,
        },
        "repairs": {
            "local_altloc_selector_generated_coordinates": False,
            "local_altloc_selector_sidechain_invention": False,
            "pdb2pqr_coordinate_rebuilding_performed": True,
            "preparation_repairs_disclosed": True,
            "rebuilt_missing_heavy_atoms": rebuilt_missing,
            "rebuilt_missing_heavy_atom_count_excluding_oxt": len(rebuilt_missing),
            "added_oxt": added_oxt,
            "added_oxt_count": len(added_oxt),
            "hydrogen_count": hydrogen_count,
            "moved_retained_heavy_atoms": moved_retained,
            "moved_retained_heavy_atom_count_gt_0.001A": len(moved_retained),
        },
        "occupancy": {
            "selected_input_unique_occupancies": selected_occupancies,
            "hydrogenated_pdb_unique_occupancies": h_occupancies,
            "receptor_pdbqt_unique_occupancies": pdbqt_occupancies,
            "local_selected_input_occupancies": local_input_occ,
            "local_pdbqt_occupancies": local_pdbqt_occ,
            "occupancy_rewritten_by_preparation": True,
            "occupancy_promotion": False,
        },
        "required_contact_atoms": contact_atoms,
        "receptor_pdbqt_atom_count": len(pdbqt_atoms),
        "receptor_pdbqt_heavy_atom_count": len(pdbqt_heavy),
        "receptor_pdbqt_sha256": sha256_file(pdbqt_path),
    }


def run_smoke(payload: dict, inputs: Path) -> dict:
    state = "AA"
    prep = prepare_state_receptor(state, inputs, payload)
    expected = payload["expected_aa_pdbqt_sha256"]
    actual = prep["receptor_pdbqt_sha256"]
    match = actual == expected
    summary = {
        "schema": "reversible-iris-color-change/bace-wave28-smoke/1",
        "stage": "smoke",
        "state": state,
        "status": "completed" if match else "fail_closed_aa_rebuild_hash_mismatch",
        "aa_rebuild_byte_identical": match,
        "expected_aa_pdbqt_sha256": expected,
        "rebuilt_aa_pdbqt_sha256": actual,
        "receptor_pdbqt_sha256": actual,
        "preparation": prep,
        "settings": payload.get("settings", {}),
        "input_hashes": payload["input_hashes"],
        "fail_closed": not match,
        "note": "Smoke validates that the exact Wave22/Wave27 AA receptor rebuild is byte-identical; it performs no docking.",
    }
    events = [
        {"event": "smoke_rebuild_completed", "aa_rebuild_byte_identical": match},
        {"event": "smoke_hash_mismatch_fail_closed" if not match else "smoke_hash_match"},
    ]
    return {"summary": summary, "events": events, "commands": prep["commands"]}


def run_native(payload: dict, inputs: Path) -> dict:
    from vina import Vina

    state = payload["state"]
    if state not in {"AB", "BA", "BB"}:
        raise SystemExit(f"native stage only constructs AB/BA/BB; got {state}")
    events = []
    runs = []
    commands = []
    prep = prepare_state_receptor(state, inputs, payload)
    receptor = WORK / f"7D5B_{state}.pdbqt"
    for run in payload["runs"]:
        seed = int(run["seed"])
        settings = run["settings"]
        ligand = inputs / run["ligand"]
        pose_name = f"7D5B_{state}_seed{seed}_poses.pdbqt"
        pose_path = WORK / "poses" / pose_name
        pose_path.parent.mkdir(parents=True, exist_ok=True)
        log_path = WORK / "logs" / f"7D5B_{state}_seed{seed}.log"
        log_path.parent.mkdir(parents=True, exist_ok=True)
        started = time.time()
        status = "completed"
        failure_class = None
        error = None
        energies = []
        try:
            v = Vina(sf_name=str(settings.get("sf_name", "vina")), cpu=int(settings["cpu"]), seed=seed, verbosity=0)
            v.set_receptor(str(receptor))
            v.set_ligand_from_file(str(ligand))
            v.compute_vina_maps(center=list(run["center"]), box_size=list(run["box_size"]))
            v.dock(exhaustiveness=int(settings["exhaustiveness"]), n_poses=int(settings["n_poses"]), min_rmsd=float(settings["min_rmsd"]))
            v.write_poses(str(pose_path), n_poses=int(settings["n_poses"]), energy_range=float(settings["energy_range"]))
            try:
                energies = [[round(float(value), 6) for value in row] for row in v.energies(n_poses=int(settings["n_poses"]))]
            except Exception as exc:
                energies = []
                events.append({"event": "energies_unavailable", "state": state, "seed": seed, "error": f"{type(exc).__name__}: {exc}"})
        except Exception as exc:
            status = "integrity_failed"
            failure_class = "integrity_or_infrastructure"
            error = f"{type(exc).__name__}: {exc}"
        elapsed = round(time.time() - started, 3)
        models = []
        pose_error = None
        if status == "completed":
            if not pose_path.is_file() or pose_path.stat().st_size == 0:
                pose_error = "missing or empty pose file"
            else:
                try:
                    models = parse_pdbqt_models(pose_path)
                except Exception as exc:
                    pose_error = f"malformed pose file: {type(exc).__name__}: {exc}"
                    models = []
        mode_count = len(models)
        if status == "completed":
            if pose_error:
                status = "integrity_failed"
                failure_class = "integrity_or_infrastructure"
                error = pose_error
            elif not (1 <= mode_count <= int(settings["n_poses"])):
                status = "integrity_failed"
                failure_class = "integrity_or_infrastructure"
                error = f"zero or out-of-range retained mode count: {mode_count}"
            elif len(energies) != mode_count or any(not isinstance(row, list) or len(row) < 5 for row in energies):
                status = "integrity_failed"
                failure_class = "integrity_or_infrastructure"
                error = f"energy/mode count mismatch or malformed energies: {len(energies)} vs {mode_count}"
        log_doc = {
            "state": state,
            "target": run["target"],
            "seed": seed,
            "status": status,
            "failure_class": failure_class,
            "error": error,
            "elapsed_seconds": elapsed,
            "settings": settings,
            "energies": energies,
            "mode_count": mode_count,
            "receptor": receptor.name,
            "receptor_sha256": prep["receptor_pdbqt_sha256"],
            "ligand": run["ligand"],
            "ligand_sha256": sha256_file(ligand),
            "pose": pose_name,
        }
        try:
            log_path.write_text(json.dumps(log_doc, indent=2, sort_keys=True) + "\n", encoding="utf-8")
            parsed_log = json.loads(log_path.read_text(encoding="utf-8"))
            if parsed_log.get("state") != state or int(parsed_log.get("seed", -1)) != seed or parsed_log.get("status") != status or int(parsed_log.get("mode_count", -1)) != mode_count:
                raise ValueError("malformed native log readback")
        except Exception as exc:
            status = "integrity_failed"
            failure_class = "integrity_or_infrastructure"
            error = f"log write/readback failure: {type(exc).__name__}: {exc}"
        commands.append(
            {
                "state": state,
                "seed": seed,
                "command": "Vina(sf_name='vina', cpu=1, seed=%d).set_receptor(%s).set_ligand_from_file(%s).compute_vina_maps(center=%s, box_size=%s).dock(exhaustiveness=%d, n_poses=%d, min_rmsd=%s).write_poses(n_poses=%d, energy_range=%s)"
                % (
                    seed,
                    receptor.name,
                    run["ligand"],
                    run["center"],
                    run["box_size"],
                    int(settings["exhaustiveness"]),
                    int(settings["n_poses"]),
                    settings["min_rmsd"],
                    int(settings["n_poses"]),
                    settings["energy_range"],
                ),
            }
        )
        runs.append(
            {
                "state": state,
                "target": run["target"],
                "seed": seed,
                "status": status,
                "failure_class": failure_class,
                "error": error,
                "elapsed_seconds": elapsed,
                "settings": settings,
                "receptor": receptor.name,
                "receptor_sha256": prep["receptor_pdbqt_sha256"],
                "ligand": run["ligand"],
                "ligand_sha256": sha256_file(ligand),
                "pose_file": pose_name,
                "pose_sha256": sha256_file(pose_path) if pose_path.is_file() else None,
                "log_file": f"7D5B_{state}_seed{seed}.log",
                "mode_count": mode_count,
                "energies": energies,
            }
        )
        event_row = {"event": "native_run_completed" if status == "completed" else "native_run_failed", "state": state, "seed": seed, "mode_count": mode_count, "elapsed_seconds": elapsed}
        if status != "completed":
            event_row["error"] = error
            event_row["failure_class"] = failure_class
        events.append(event_row)
    runs_completed = sum(1 for run in runs if run["status"] == "completed")
    runs_failed = sum(1 for run in runs if run["status"] != "completed")
    integrity_failure = any(run["status"] != "completed" or run.get("failure_class") == "integrity_or_infrastructure" or int(run.get("mode_count", 0)) <= 0 for run in runs)
    summary = {
        "schema": "reversible-iris-color-change/bace-wave28-native-chunk/1",
        "stage": "native",
        "state": state,
        "status": "completed" if not integrity_failure and runs_completed == len(payload["runs"]) else "integrity_or_infrastructure_fail_closed",
        "fail_closed": integrity_failure or runs_completed != len(payload["runs"]),
        "failure_class": "integrity_or_infrastructure" if integrity_failure else None,
        "chunk": payload["chunk"],
        "runs_expected": len(payload["runs"]),
        "runs_completed": runs_completed,
        "runs_failed": runs_failed,
        "total_modes": sum(run["mode_count"] for run in runs),
        "runs": runs,
        "settings": payload["settings"],
        "input_hashes": payload["input_hashes"],
        "preparation": prep,
        "receptor_pdbqt_sha256": prep["receptor_pdbqt_sha256"],
        "altloc_composition": prep["altloc_composition"],
        "labels": {
            "combinations_are_not_observed_global_conformers": True,
            "waters_excluded": True,
            "ph7_single_protonation": True,
            "occupancy_rewritten_by_preparation": True,
            "pdb2pqr_meeko_repairs_recorded": True,
        },
    }
    return {"summary": summary, "events": events, "commands": commands, "prep": prep}


def write_zip(stage: str, payload: dict, result: dict, extra: dict) -> Path:
    WORK.mkdir(parents=True, exist_ok=True)
    if stage == "smoke":
        out = WORK / "wave28_smoke.zip"
    else:
        out = WORK / f"wave28_native_{payload['state']}.zip"
    failed = result["summary"].get("status") != "completed" or result["summary"].get("fail_closed") is True
    with zipfile.ZipFile(out, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr(
            "state.json",
            json_bytes(
                {
                    "stage": stage,
                    "status": "failed_fail_closed" if failed else "completed",
                    "state": payload.get("state"),
                    "chunk": payload.get("chunk"),
                    "input_hashes": payload["input_hashes"],
                    "settings": payload.get("settings"),
                    "install": result.get("install"),
                }
            ),
        )
        zf.writestr("events.json", json_bytes(result.get("events", [])))
        zf.writestr("commands.json", json_bytes(result.get("commands", [])))
        zf.writestr(
            "environment.json",
            json_bytes({"python": sys.version, "platform": platform.platform(), "packages": extra.get("packages", {})}),
        )
        if stage == "smoke":
            zf.writestr("smoke_summary.json", json_bytes(result["summary"]))
        else:
            zf.writestr("native_summary.json", json_bytes(result["summary"]))
            for run in result["summary"].get("runs", []):
                if run["pose_file"] and (WORK / "poses" / run["pose_file"]).is_file():
                    zf.write(WORK / "poses" / run["pose_file"], f"poses/{run['pose_file']}")
                log_name = f"7D5B_{payload['state']}_seed{run['seed']}.log"
                if (WORK / "logs" / log_name).is_file():
                    zf.write(WORK / "logs" / log_name, f"logs/{log_name}")
        prep = result.get("prep") or result["summary"].get("preparation")
        if prep:
            for item in prep["files"].values():
                filename = item["filename"]
                if (WORK / filename).is_file():
                    zf.write(WORK / filename, filename)
    try:
        with zipfile.ZipFile(out, "r") as check:
            bad = check.testzip()
            names = set(check.namelist())
        required_members = {"state.json", "events.json", "commands.json", "environment.json", "smoke_summary.json" if stage == "smoke" else "native_summary.json"}
        if bad is not None or not required_members.issubset(names):
            raise ValueError(f"archive verification failed: bad={bad}, missing={sorted(required_members - names)}")
    except Exception as exc:
        raise RuntimeError(f"archive failure: {type(exc).__name__}: {exc}")
    return out


def ensure_python312_venv() -> Path:
    base = Path(os.environ.get("WAVE28_VENV_DIR") or tempfile.mkdtemp(prefix="wave28-stage-venv-"))
    os.chmod(base, 0o700)
    venv = base / "venv"
    py = venv / "bin" / "python"
    if py.is_file():
        return py
    apt_env = {**os.environ, "DEBIAN_FRONTEND": "noninteractive"}
    apt = subprocess.run(["apt-get", "install", "-y", "python3.12-venv"], env=apt_env, capture_output=True, text=True, check=False, timeout=300)
    if apt.returncode != 0:
        subprocess.run(["apt-get", "update", "-qq"], env=apt_env, capture_output=True, text=True, check=False, timeout=180)
        subprocess.run(["apt-get", "install", "-y", "python3.12-venv"], env=apt_env, capture_output=True, text=True, check=False, timeout=300)
    proc = subprocess.run(["/usr/bin/python3.12", "-m", "venv", str(venv)], capture_output=True, text=True, check=False, timeout=300)
    if proc.returncode != 0 or not py.is_file():
        raise SystemExit(f"python3.12 venv creation failed: {proc.stderr[-2000:]}")
    return py


def main(argv=None) -> int:
    if argv is not None:
        parser = argparse.ArgumentParser(description=__doc__)
        parser.parse_args(argv)
    if os.environ.get("WAVE28_STAGE_VENV") != "1":
        py = ensure_python312_venv()
        script = Path(__file__).resolve()
        proc = subprocess.run([str(py), str(script)], env={**os.environ, "WAVE28_STAGE_VENV": "1"}, check=False, timeout=1650)
        return int(proc.returncode)
    payload = load_payload()
    WORK.mkdir(parents=True, exist_ok=True)
    inputs, payload = materialize(payload)
    install_log = install_requirements(payload)
    try:
        if payload["stage"] == "smoke":
            result = run_smoke(payload, inputs)
        elif payload["stage"] == "native":
            result = run_native(payload, inputs)
        else:
            raise SystemExit(f"unknown stage: {payload['stage']}")
    except PreparationError as exc:
        failure = {
            "schema": "reversible-iris-color-change/bace-wave28-stage-failure/1",
            "stage": payload.get("stage"),
            "state": payload.get("state"),
            "status": "fail_closed_preparation_error",
            "fail_closed": True,
            "error": str(exc),
            "input_hashes": payload.get("input_hashes", {}),
        }
        result = {"summary": failure, "events": [{"event": "preparation_failed_fail_closed", "error": str(exc)}], "commands": []}
        packages = {}
        for module_name in ("pdb2pqr", "propka", "mmcif", "gemmi", "meeko", "rdkit", "numpy", "scipy", "vina"):
            try:
                module = __import__(module_name)
                packages[module_name] = getattr(module, "__version__", "unknown")
            except Exception as import_exc:
                packages[module_name] = f"import_error:{type(import_exc).__name__}"
        result["install"] = install_log
        try:
            out = write_zip(payload["stage"], payload, result, {"packages": packages})
        except Exception as archive_exc:
            print("WAVE28_ARCHIVE_FAIL " + json.dumps({"error": str(archive_exc), "preparation_error": str(exc)}, sort_keys=True))
            return 1
        print("WAVE28_FAIL " + json.dumps({"error": str(exc), "zip": str(out), "zip_sha256": sha256_file(out)}, sort_keys=True))
        return 1
    packages = {}
    for module_name in ("pdb2pqr", "propka", "mmcif", "gemmi", "meeko", "rdkit", "numpy", "scipy", "vina"):
        try:
            module = __import__(module_name)
            packages[module_name] = getattr(module, "__version__", "unknown")
        except Exception as exc:
            packages[module_name] = f"import_error:{type(exc).__name__}"
    result["install"] = install_log
    try:
        out = write_zip(payload["stage"], payload, result, {"packages": packages})
    except Exception as archive_exc:
        print("WAVE28_ARCHIVE_FAIL " + json.dumps({"error": str(archive_exc), "stage": payload["stage"], "state": payload.get("state")}, sort_keys=True))
        return 1
    failed = result["summary"].get("status") != "completed" or result["summary"].get("fail_closed") is True
    compact = {
        "stage": payload["stage"],
        "state": payload.get("state"),
        "chunk": payload.get("chunk"),
        "zip": str(out),
        "zip_sha256": sha256_file(out),
        "status": result["summary"].get("status"),
        "summary": {
            key: result["summary"][key]
            for key in (
                "state",
                "status",
                "chunk",
                "runs_completed",
                "runs_expected",
                "runs_failed",
                "total_modes",
                "aa_rebuild_byte_identical",
                "expected_aa_pdbqt_sha256",
                "rebuilt_aa_pdbqt_sha256",
                "receptor_pdbqt_sha256",
            )
            if key in result["summary"]
        },
    }
    print("WAVE28_RESULT " + json.dumps(compact, sort_keys=True))
    return 1 if failed else 0


if __name__ == "__main__":
    try:
        raise SystemExit(main(sys.argv[1:]))
    except SystemExit:
        raise
    except Exception:
        traceback.print_exc()
        raise SystemExit(1)
