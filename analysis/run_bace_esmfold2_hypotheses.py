#!/usr/bin/env python3
"""Build the additive ESMFold2 BACE structural-hypothesis dossier.

Reads the immutable compact raw evidence under
`analysis/bace-esmfold2-hypotheses-raw-2026-12-17`, independently recomputes
coordinate-derived identity and structural metrics from the four prediction
mmCIFs and deposited 7D2V/7D5B references, and writes deterministic receipt,
provenance, inventory, validation, preservation and report files under
`analysis/bace-esmfold2-hypotheses-run-2026-12-17`.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import shlex
from pathlib import Path
from typing import Any

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = REPO_ROOT / "analysis" / "bace-esmfold2-hypotheses-raw-2026-12-17"
OUT_DIR = REPO_ROOT / "analysis" / "bace-esmfold2-hypotheses-run-2026-12-17"
BASE_COMMIT = "ad691a189db3b41de5e232889cb6ba9983837065"
BRANCH = "wave15-expanded-donor-modeling-2026-12-16"  # SECRETS-GUARD-IGNORE: public wave branch label
PACKET = "bace-esmfold2-hypotheses-2026-12-17"
STATUS = "ESMFOLD2_PARTIAL_HYPOTHESES_NO_ELIGIBLE_STATES"
DATE = "2026-12-17"
EXTERNAL_ROOT = "/tmp/bace-esmfold2-bace-run-2026-12-17"
EXTERNAL_PROVISION_ROOT = "/tmp/bace-esmfold2-provision-2026-12-17"
EXPECTED_RUN_RECEIPT_SHA256 = "b6884fe83d0613bd677e8f64961e2a57165b4dc48e4468054f697ba813837120"
EXPECTED_PROVISION_RECEIPT_SHA256 = "b63bce8d704eead6cb7b96325e92eb111202c1d81b7073400db31d64e90da9ac"
EXPECTED_SOURCE_COMMIT = "0e49787c701f63416d39b0007a2ee4269e740620"
EXPECTED_WEIGHTS_REVISION = "af73f4eb996c88c0ffdfab1e20a7e7488fc53ec2"
EXPECTED_CCD_REVISION = "8f063b19d1884c0d6ab5906426b0a4134892bafb"
EXPECTED_CCD_SHA256 = "9ff44b1927c6b9198e38ffe0928706827a09a350c15530beeeabebfa88038fc5"
EXPECTED_ISOMERIC_INCHIKEY = "YHYKUSGACIYRML-KRWDZBQOSA-N"
EXPECTED_SLOTS = [
    ("7D2V_seed20261219", "7D2V", "BACE1", 20261219, "technical_failure", "wall_timeout"),
    ("7D2V_seed20261220", "7D2V", "BACE1", 20261220, "technical_failure", "wall_timeout"),
    ("7D2V_seed20261221", "7D2V", "BACE1", 20261221, "success", None),
    ("7D5B_seed20261219", "7D5B", "BACE2", 20261219, "success", None),
    ("7D5B_seed20261220", "7D5B", "BACE2", 20261220, "success", None),
    ("7D5B_seed20261221", "7D5B", "BACE2", 20261221, "success", None),
]
SUCCESS_SLOTS = [slot for slot, _, _, _, status, _ in EXPECTED_SLOTS if status == "success"]
FAILED_SLOTS = [slot for slot, _, _, _, status, _ in EXPECTED_SLOTS if status == "technical_failure"]
WAVE11 = REPO_ROOT / "analysis" / "bace-pair-readiness-run-2026-12-15"
WAVE12 = REPO_ROOT / "analysis" / "bace-verubecestat-redocking-run-2026-12-15"
WAVE13 = REPO_ROOT / "analysis" / "bace-receptor-state-policy-run-2026-12-16"
WAVE14 = REPO_ROOT / "analysis" / "bace-template-feasibility-run-2026-12-16"
EXPANDED_RAW = REPO_ROOT / "analysis" / "bace-expanded-donor-raw-2026-12-16"
EXPANDED_RUN = REPO_ROOT / "analysis" / "bace-expanded-donor-run-2026-12-16"
HUMAN_RAW = REPO_ROOT / "analysis" / "bace-human-iris-expression-raw-2026-12-17"
HUMAN_RUN = REPO_ROOT / "analysis" / "bace-human-iris-expression-run-2026-12-17"
NATIVE_INVENTORY = WAVE13 / "native_contact_inventory.json"
WAVE12_REPORTS = {pdb: WAVE12 / "native-contact-reports" / f"{pdb}-native-contact-report.json" for pdb in ("7D2V", "7D5B")}
REFERENCE_PINS = {
    "native_contact_inventory_sha256": "e920b4bc264bbbf6f0bd7c0cd40fd3ee920481ab60d794ea945ff9b2fb062433",
    "7D2V_native_contact_report_sha256": "ce8e2fd3cd701287c0ba513ea813a48e9dfba94561589aa1442fb7de2087ccdb",
    "7D5B_native_contact_report_sha256": "3a9640fadd53692c04955b7e01edaff00a658a0ac28c418f9299a46aaa18ff8a",
}
SOURCE_SCRIPTS = [
    "analysis/run_bace_esmfold2_hypotheses.py",
    "analysis/verify_bace_esmfold2_hypotheses.py",
    "analysis/test_bace_esmfold2_hypotheses.py",
]
RUN_FILES = [
    "BACE_ESMFOLD2_HYPOTHESES.md",
    "source_provenance.json",
    "slot_inventory.json",
    "model_validation.json",
    "historical_preservation.json",
    "independent_revalidation.json",
]
THREE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
    "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
    "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}
ONE = {v: k for k, v in THREE.items()}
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


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def sha_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha(path: Path) -> str:
    return sha_bytes(path.read_bytes())


def meta(path: Path) -> dict[str, Any]:
    return {"bytes": path.stat().st_size, "sha256": sha(path)}


def tree_record(root: Path) -> dict[str, Any]:
    files = sorted(path for path in root.rglob("*") if path.is_file())
    tree = "".join(f"{path.relative_to(root).as_posix()}\0{sha(path)}\n" for path in files)
    return {"file_count": len(files), "tree_sha256": sha_bytes(tree.encode())}


def pairs_no_duplicates(pairs):
    out = {}
    for key, value in pairs:
        if key in out:
            raise ValueError(f"duplicate JSON key: {key}")
        out[key] = value
    return out


def no_constant(token):
    raise ValueError(f"non-finite JSON constant: {token}")


def load_strict(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"),
                      object_pairs_hook=pairs_no_duplicates, parse_constant=no_constant)


def write_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")


def read_loops(path: Path) -> list[tuple[str, list[dict[str, str]]]]:
    lines = path.read_text(encoding="utf-8").splitlines()
    loops = []
    index = 0
    while index < len(lines):
        if lines[index].strip() != "loop_":
            index += 1
            continue
        index += 1
        columns = []
        while index < len(lines) and lines[index].startswith("_"):
            columns.append(lines[index].strip())
            index += 1
        rows = []
        while index < len(lines) and lines[index].strip() and not lines[index].startswith(("_", "#", "loop_")):
            values = shlex.split(lines[index], posix=True)
            if len(values) == len(columns):
                rows.append(dict(zip(columns, values)))
            index += 1
        if columns:
            loops.append((columns[0].split(".", 1)[0][1:], rows))
    return loops


def get_rows(path: Path, category: str) -> list[dict[str, str]]:
    out = []
    for name, rows in read_loops(path):
        if name == category:
            out.extend(rows)
    return out


def blank(value: str | None) -> str:
    return "" if value in (None, "", ".", "?") else value


def parse_atoms(path: Path) -> list[dict[str, Any]]:
    out = []
    for row in get_rows(path, "atom_site"):
        def cell(key: str) -> str:
            return blank(row.get("_atom_site." + key))
        out.append({
            "group": cell("group_PDB"),
            "element": cell("type_symbol").upper(),
            "atom": blank(cell("auth_atom_id") or cell("label_atom_id")),
            "comp": blank(cell("auth_comp_id") or cell("label_comp_id")),
            "chain": cell("auth_asym_id"),
            "label_chain": cell("label_asym_id"),
            "auth_seq": cell("auth_seq_id"),
            "label_seq": cell("label_seq_id"),
            "altloc": cell("label_alt_id"),
            "entity": cell("label_entity_id"),
            "model": cell("pdbx_PDB_model_num") or "1",
            "occupancy": float(cell("occupancy") or 1.0),
            "xyz": np.array([float(row["_atom_site.Cartn_x"]), float(row["_atom_site.Cartn_y"]),
                             float(row["_atom_site.Cartn_z"])], dtype=float),
        })
    return out


def deposited_sequence(path: Path) -> str:
    rows = get_rows(path, "entity_poly_seq")
    seq3 = [r["_entity_poly_seq.mon_id"] for r in rows
            if r.get("_entity_poly_seq.entity_id") == "1"
            and r.get("_entity_poly_seq.hetero", "n").lower() == "n"]
    require(seq3 and all(x in THREE for x in seq3), f"deposited entity-1 sequence parse failed: {path}")
    return "".join(THREE[x] for x in seq3)


def deposited_ca_map(atoms: list[dict[str, Any]]) -> dict[int, np.ndarray]:
    groups: dict[int, list[dict[str, Any]]] = {}
    for atom in atoms:
        if atom["group"] != "ATOM" or not (atom["chain"] == "A" or atom["label_chain"] == "A"):
            continue
        if atom["atom"] != "CA" or not atom["label_seq"]:
            continue
        groups.setdefault(int(atom["label_seq"]), []).append(atom)
    out = {}
    for label_seq, cand in groups.items():
        cand.sort(key=lambda a: (-a["occupancy"], a["altloc"]))
        out[label_seq] = cand[0]["xyz"]
    return out


def deposited_atom(atoms: list[dict[str, Any]], label_seq: int, atom_name: str) -> np.ndarray | None:
    cand = [a for a in atoms if a["group"] == "ATOM"
            and (a["chain"] == "A" or a["label_chain"] == "A")
            and a["label_seq"] == str(label_seq) and a["atom"] == atom_name]
    cand.sort(key=lambda a: (-a["occupancy"], a["altloc"]))
    return cand[0]["xyz"] if cand else None


def kabsch(P: np.ndarray, Q: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    P = np.asarray(P, dtype=float)
    Q = np.asarray(Q, dtype=float)
    pc = P.mean(0)
    qc = Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    t = qc - pc @ R.T
    return R, t


def rmsd(P: np.ndarray, Q: np.ndarray) -> float:
    return float(np.sqrt(np.mean(np.sum((np.asarray(P, dtype=float) - np.asarray(Q, dtype=float)) ** 2, axis=1))))


def dist(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.linalg.norm(np.asarray(a, dtype=float) - np.asarray(b, dtype=float)))


def signed_triple(center: np.ndarray, a: np.ndarray, b: np.ndarray, c: np.ndarray) -> float:
    v1 = np.asarray(a, float) - np.asarray(center, float)
    v2 = np.asarray(b, float) - np.asarray(center, float)
    v3 = np.asarray(c, float) - np.asarray(center, float)
    return float(np.dot(v1, np.cross(v2, v3)))


def sign(x: float) -> int:
    return 1 if x > 1e-9 else (-1 if x < -1e-9 else 0)


def parse_sdf(path: Path) -> dict[str, Any]:
    lines = path.read_text(encoding="utf-8").splitlines()
    counts = lines[3]
    n_atoms = int(counts[0:3])
    n_bonds = int(counts[3:6])
    atoms = []
    for idx in range(n_atoms):
        line = lines[4 + idx]
        x, y, z = float(line[0:10]), float(line[10:20]), float(line[20:30])
        element = line[31:34].strip()
        atoms.append({"element": element, "xyz": np.array([x, y, z], dtype=float)})
    bonds = []
    for idx in range(n_bonds):
        line = lines[4 + n_atoms + idx]
        a1, a2 = int(line[0:3]) - 1, int(line[3:6]) - 1
        order = int(line[6:9])
        bonds.append({"atom1": a1, "atom2": a2, "order": order})
    return {"atoms": atoms, "bonds": bonds}


def ligand_chirality_and_topology(raw_dir: Path, pdb: str, pred_lig: dict[str, dict[str, Any]]) -> dict[str, Any]:
    ref_json = load_strict(raw_dir / "inputs" / f"{pdb}_66F_reference.json")
    ref_atoms = {a["atom"]: np.array(a["xyz"], dtype=float) for a in ref_json["atoms"]}
    ref_elements = {a["atom"]: a["element"] for a in ref_json["atoms"]}
    sdf = parse_sdf(raw_dir / "inputs" / f"{pdb}_66F_reference.sdf")
    index_to_name = {}
    for idx, atom in enumerate(sdf["atoms"]):
        nearest = min(ref_atoms, key=lambda name: float(np.linalg.norm(ref_atoms[name] - atom["xyz"])))
        require(float(np.linalg.norm(ref_atoms[nearest] - atom["xyz"])) < 0.02,
                f"SDF/reference coordinate map drift: {pdb} atom {idx}")
        require(nearest not in index_to_name.values(), f"duplicate SDF atom map: {pdb}")
        index_to_name[idx] = nearest
    require(set(index_to_name.values()) == set(ref_atoms), f"SDF atom name set drift: {pdb}")
    name_to_idx = {name: idx for idx, name in index_to_name.items()}
    bonds = set()
    for bond in sdf["bonds"]:
        n1 = index_to_name[bond["atom1"]]
        n2 = index_to_name[bond["atom2"]]
        bonds.add(tuple(sorted((n1, n2))))
    require(len(ref_atoms) == 28 and len(bonds) == 30, f"66F topology inventory drift: {pdb}")
    require(set(pred_lig) == set(ref_atoms), f"predicted ligand atom-name set drift: {pdb}")
    require(all(pred_lig[name]["element"] == ref_elements[name] for name in pred_lig),
            f"predicted ligand element drift: {pdb}")
    center_name = "C2"
    neighbor_names = sorted([n for n in ref_atoms if tuple(sorted((center_name, n))) in bonds])
    require(len(neighbor_names) == 4, f"C2 topology drift: {pdb}")
    n1, n2, n3 = neighbor_names[:3]
    dep_sign = sign(signed_triple(ref_atoms[center_name], ref_atoms[n1], ref_atoms[n2], ref_atoms[n3]))
    pred_sign = sign(signed_triple(pred_lig[center_name]["xyz"], pred_lig[n1]["xyz"],
                                   pred_lig[n2]["xyz"], pred_lig[n3]["xyz"]))
    require(dep_sign != 0 and pred_sign != 0, f"planar chiral center: {pdb}")
    # also check all four neighbors preserve no inversion at the chiral center using the 4th neighbor orientation
    n4 = neighbor_names[3]
    dep_fourth = sign(signed_triple(ref_atoms[center_name], ref_atoms[n1], ref_atoms[n2], ref_atoms[n4]))
    pred_fourth = sign(signed_triple(pred_lig[center_name]["xyz"], pred_lig[n1]["xyz"],
                                     pred_lig[n2]["xyz"], pred_lig[n4]["xyz"]))
    return {
        "center": center_name,
        "neighbors_sorted": neighbor_names,
        "ordered_triple": [center_name, n1, n2, n3],
        "deposited_sign": dep_sign,
        "predicted_sign": pred_sign,
        "matches_deposited": dep_sign == pred_sign,
        "fourth_neighbor_triple_consistent": dep_fourth == pred_fourth and pred_fourth != 0,
        "atom_count": len(pred_lig),
        "heavy_bond_count_from_reference_sdf": len(bonds),
        "element_set_matches_deposited": all(pred_lig[n]["element"] == ref_elements[n] for n in pred_lig),
    }


def cctbx_summary_from_raw(raw_dir: Path, slot: str, prediction_sha: str) -> dict[str, Any]:
    summary = load_strict(raw_dir / "validation" / slot / "cctbx-summary.json")
    require(summary["prediction_sha256"] == prediction_sha, f"CCTBX prediction hash drift: {slot}")
    require(summary["status"] == "cctbx_validators_completed", f"CCTBX validator status drift: {slot}")
    v = summary["cctbx_validators"]
    require(v["iotbx_parse"]["status"] == "passed", f"CCTBX parse failed: {slot}")
    for mod in ("ramalyze", "rotalyze", "cbetadev", "chiral_validation", "omegalyze", "cablam", "clashscore2"):
        require(v[mod]["returncode"] == 0 and v[mod].get("status") == "passed", f"CCTBX {mod} failed: {slot}")
    reg = v["restraints_combined"]
    require(reg["returncode"] == 0 and reg.get("status") == "passed", f"CCTBX restraints failed: {slot}")
    require(v["mp_geo"]["returncode"] == 0, f"CCTBX mp_geo failed: {slot}")
    require(v["rama_z"]["returncode"] == 0, f"CCTBX rama_z failed: {slot}")
    require(v["ligand_66F"]["returncode"] == 0, f"CCTBX ligand validator failed: {slot}")
    return {
        "iotbx_parse": {
            "status": v["iotbx_parse"]["status"],
            "atom_count": v["iotbx_parse"]["atom_count"],
            "model_count": v["iotbx_parse"]["model_count"],
            "chain_ids": v["iotbx_parse"]["chain_ids"],
            "all_coordinates_finite": v["iotbx_parse"]["all_coordinates_finite"],
        },
        "ramalyze": v["ramalyze"]["summary_results"][""],
        "rotalyze": v["rotalyze"]["summary_results"][""],
        "cbetadev": v["cbetadev"]["summary_results"][""],
        "chiral_validation": v["chiral_validation"]["summary_results"][""],
        "omegalyze": v["omegalyze"]["summary_results"][""],
        "cablam": v["cablam"]["summary_results"][""],
        "clashscore2": v["clashscore2"]["summary_results"][""],
        "mp_geo_outlier_line_count": v["mp_geo"]["outlier_line_count"],
        "rama_z_returncode": v["rama_z"]["returncode"],
        "restraints_combined_status": reg["status"],
        "restraints_combined": {
            name: {
                "outlier_count": item["outlier_count"],
                "ligand_66F_outlier_count": item["ligand_66F_outlier_count"],
                "summary_results": item["summary_results"],
            }
            for name, item in reg["classes"].items()
        },
    }


def ligand_cctbx_from_raw(raw_dir: Path, slot: str, prediction_sha: str) -> dict[str, Any]:
    lig = load_strict(raw_dir / "validation" / slot / "ligand-cctbx.json")
    rd = load_strict(raw_dir / "validation" / slot / "ligand-rdkit.json")
    require(lig["schema"] == "bace-ligand-cctbx-validation/1" and rd["schema"] == "bace-ligand-rdkit-validation/1",
            f"ligand schema drift: {slot}")
    require(rd["status"] == "passed" and rd["slot_id"] == slot, f"ligand RDKit validation drift: {slot}")
    require(rd["expected_isomeric_inchikey"] == EXPECTED_ISOMERIC_INCHIKEY
            and rd["isomeric_inchikey_from_predicted_3d"] == EXPECTED_ISOMERIC_INCHIKEY
            and rd["isomeric_inchikey_matches_expected"] is True,
            f"ligand RDKit InChIKey drift: {slot}")
    require(rd["observed_atom_count"] == 28 and rd["observed_atom_names_match_ccd"] is True,
            f"ligand RDKit atom inventory drift: {slot}")
    require(lig["atom_count"] == 28 and lig["expected_heavy_atom_count"] == 28
            and lig["atom_names_match_expected"] is True and lig["elements_match_expected"] is True
            and lig["all_expected_heavy_bonds_present_unique_pairs"] is True
            and lig["topology_bond_count_expected_heavy"] == 30
            and lig["topology_bond_count_evaluated"] == 30
            and lig["chirality_all_centers_match_deposited"] is True,
            f"ligand CCTBX topology/chirality drift: {slot}")
    return {
        "cctbx": {
            "atom_count": lig["atom_count"],
            "atom_names_match_expected": lig["atom_names_match_expected"],
            "elements_match_expected": lig["elements_match_expected"],
            "topology_bond_count_expected_heavy": lig["topology_bond_count_expected_heavy"],
            "topology_bond_count_evaluated": lig["topology_bond_count_evaluated"],
            "all_expected_heavy_bonds_present_unique_pairs": lig["all_expected_heavy_bonds_present_unique_pairs"],
            "bond_length_mean_abs_deviation_angstrom": lig["bond_length_mean_abs_deviation_angstrom"],
            "bond_length_max_abs_deviation_angstrom": lig["bond_length_max_abs_deviation_angstrom"],
            "bonds_over_4esd": lig["bonds_over_4esd"],
            "bonds_over_0.10A": lig["bonds_over_0.10A"],
            "chirality_all_centers_match_deposited": lig["chirality_all_centers_match_deposited"],
            "chirality_centers": [
                {k: c[k] for k in ("centre", "n1", "n2", "n3", "expected_sign", "deposited_sign",
                                   "predicted_sign", "stereocenter_matches_deposited")}
                for c in lig["chirality"]
            ],
        },
        "rdkit": {
            "formula": rd["formula"],
            "smiles_from_predicted_3d": rd["smiles_from_predicted_3d"],
            "expected_isomeric_inchikey": rd["expected_isomeric_inchikey"],
            "isomeric_inchikey_from_predicted_3d": rd["isomeric_inchikey_from_predicted_3d"],
            "isomeric_inchikey_matches_expected": rd["isomeric_inchikey_matches_expected"],
            "chiral_centers": rd["chiral_centers"],
            "chirality_center_count": rd["chirality_center_count"],
            "observed_atom_count": rd["observed_atom_count"],
            "observed_atom_names_match_ccd": rd["observed_atom_names_match_ccd"],
        },
    }


def optimal_sulfone_map(mob: dict[str, np.ndarray], ref: dict[str, np.ndarray]):
    names = sorted(set(mob) & set(ref))
    best = None
    for swap in (False, True):
        mapped = dict(mob)
        if swap:
            mapped["O11"], mapped["O12"] = mapped["O12"], mapped["O11"]
        P = np.array([mapped[n] for n in names], dtype=float)
        Q = np.array([ref[n] for n in names], dtype=float)
        error = rmsd(P, Q)
        max_dev = float(np.sqrt(np.sum((P - Q) ** 2, axis=1)).max())
        if best is None or error < best[0]:
            best = (error, swap, max_dev, mapped)
    return best


def ligand_only_kabsch_compare(mob: dict[str, np.ndarray], ref: dict[str, np.ndarray]) -> dict[str, Any]:
    names = sorted(set(mob) & set(ref))
    best = None
    for swap in (False, True):
        mapped = dict(mob)
        if swap:
            mapped["O11"], mapped["O12"] = mapped["O12"], mapped["O11"]
        P = np.array([mapped[n] for n in names], dtype=float)
        Q = np.array([ref[n] for n in names], dtype=float)
        R, t = kabsch(P, Q)
        error = rmsd(P @ R.T + t, Q)
        max_dev = float(np.sqrt(np.sum((P @ R.T + t - Q) ** 2, axis=1)).max())
        if best is None or error < best[0]:
            best = (error, swap, max_dev)
    return {
        "rmsd_angstrom": best[0],
        "swap_O11_O12": best[1],
        "max_deviation_angstrom": best[2],
        "atom_count": len(names),
        "method": "ligand-only Kabsch superposition of 28 heavy atoms with optimal O11/O12 sulfone-oxygen mapping",
    }


def restraint_details_from_raw(raw_dir: Path, slot: str) -> dict[str, Any]:
    log = raw_dir / "validation" / slot / "cctbx-restraints.log"
    classes = {}
    for line in log.read_text(encoding="utf-8").splitlines():
        if not line.strip().startswith("{"):
            continue
        payload = json.loads(line)
        name = payload["restraint_class"]
        summary = payload["summary_results"][""]
        flats = payload.get("flat_results") or []
        record = {
            "outlier_count": summary["num_outliers"],
            "total_count": summary["num_total"],
            "outlier_percent": (summary["num_outliers"] / summary["num_total"] * 100.0) if summary["num_total"] else 0.0,
        }
        if flats and name in ("bonds", "angles"):
            worst_flat = max(flats, key=lambda item: item["score"])
            record["min_score"] = min(item["score"] for item in flats)
            record["max_score"] = worst_flat["score"]
            record["worst"] = {
                "atoms": [
                    {"chain": atom["chain_id"], "resname": atom["resname"],
                     "resseq": atom["resseq"].strip(), "atom": atom["name"].strip()}
                    for atom in worst_flat["atoms_info"]
                ],
                "model": worst_flat["model"],
                "target": worst_flat["target"],
                "delta": worst_flat["delta"],
                "sigma": worst_flat["sigma"],
                "score": worst_flat["score"],
                "residual": worst_flat["residual"],
            }
        classes[name] = record
    require("bonds" in classes and "angles" in classes, f"restraint log class drift: {slot}")
    require(classes["bonds"]["min_score"] > 4.0 and classes["angles"]["min_score"] > 4.0,
            f"restraint outlier criterion drift: {slot}")
    return {
        "criterion": "CCTBX combined-restraints outlier records with score > 4 sigma (minimum reported score > 4.0 for every bond and angle class)",
        "classes": classes,
    }


def rama_z_from_raw(raw_dir: Path, slot: str) -> dict[str, Any]:
    out = {}
    pattern = re.compile(r"(-?\d+\.\d+)\s+\((\d+\.\d+)\),\s+residues:\s+(\d+)")
    for line in (raw_dir / "validation" / slot / "cctbx-rama_z.log").read_text(encoding="utf-8").splitlines():
        if ":" not in line:
            continue
        key = line.split(":", 1)[0].strip()
        if key in ("whole", "helix", "sheet", "loop"):
            match = pattern.search(line.split(":", 1)[1])
            if match:
                out[key] = {
                    "rama_z": float(match.group(1)),
                    "uncertainty": float(match.group(2)),
                    "residues": int(match.group(3)),
                }
    require("whole" in out, f"Rama-Z whole parse failed: {slot}")
    out["interpretation"] = "poor |Rama-Z| > 3; suspicious 2 < |Rama-Z| < 3; good |Rama-Z| < 2"
    return out


def unobserved_ranges_from_raw(raw_dir: Path, pdb: str, target: dict[str, Any]) -> dict[str, Any]:
    sequence = deposited_sequence(raw_dir / "inputs" / f"{pdb}.cif")
    atoms = parse_atoms(raw_dir / "inputs" / f"{pdb}.cif")
    observed = sorted({int(a["label_seq"]) for a in atoms
                       if a["group"] == "ATOM" and (a["chain"] == "A" or a["label_chain"] == "A") and a["label_seq"]})
    offset = int(target["auth_offset_from_label"])
    missing = [index for index in range(1, len(sequence) + 1) if index not in observed]
    ranges = []
    for index in missing:
        if not ranges or index != ranges[-1][-1] + 1:
            ranges.append([index])
        else:
            ranges[-1].append(index)
    terminal = []
    internal = []
    for group in ranges:
        low, high = group[0], group[-1]
        item = {
            "label_seq": [low, high],
            "auth_seq": [low + offset, high + offset],
            "sequence": sequence[low - 1:high],
            "length": len(group),
        }
        if low == 1:
            item["terminal"] = "N"
            terminal.append(item)
        elif high == len(sequence):
            item["terminal"] = "C"
            terminal.append(item)
        else:
            internal.append(item)
    return {
        "observed_label_seq_range": [min(observed), max(observed)],
        "auth_offset_from_label": offset,
        "total_unobserved_residue_count": len(missing),
        "terminal_ranges": terminal,
        "internal_ranges": internal,
    }


def failed_coordinate_cif_check(raw_dir: Path, targets: dict[str, Any]) -> dict[str, Any]:
    slot = "7D2V_seed20261220"
    pdb = "7D2V"
    path = raw_dir / "failures" / slot / "prediction.cif"
    atoms = parse_atoms(path)
    prot = [a for a in atoms if a["group"] == "ATOM" and (a["chain"] == "A" or a["label_chain"] == "A")]
    lig = [a for a in atoms if a["group"] == "HETATM" and a["comp"] == "66F"]
    all_xyz = np.array([a["xyz"] for a in atoms], dtype=float)
    sequence = deposited_sequence(raw_dir / "inputs" / f"{pdb}.cif")
    by_res: dict[int, dict[str, dict[str, Any]]] = {}
    for atom in prot:
        by_res.setdefault(int(atom["label_seq"]), {})[atom["atom"]] = atom
    seq_model = []
    missing_residues = 0
    missing_atoms = 0
    extra_atoms = 0
    comp_problems = 0
    for index, letter in enumerate(sequence, 1):
        res3 = ONE[letter]
        if index not in by_res:
            seq_model.append("X")
            missing_residues += 1
            continue
        comps = {atom["comp"] for atom in by_res[index].values()}
        seq_model.append(THREE.get(next(iter(comps)), "X") if len(comps) == 1 else "X")
        if comps != {res3}:
            comp_problems += 1
        expected = HEAVY[res3]
        observed = set(by_res[index])
        missing_atoms += len(expected - observed)
        extra_atoms += len(observed - expected)
    expected_atoms = sum(len(HEAVY[ONE[c]]) for c in sequence)
    lig_by_name = {a["atom"]: a for a in lig}
    ref_json = load_strict(raw_dir / "inputs" / f"{pdb}_66F_reference.json")
    ref_coords = {a["atom"]: np.array(a["xyz"], dtype=float) for a in ref_json["atoms"]}
    ref_elements = {a["atom"]: a["element"] for a in ref_json["atoms"]}
    chirality = ligand_chirality_and_topology(raw_dir, pdb, lig_by_name)
    retention = load_strict(raw_dir / "provenance" / "failure_retention.json")
    rec = next(item for item in retention["failed_slots"] if item["slot_id"] == slot)
    partial = rec["partial_artifacts"]
    require(partial["prediction.cif"]["sha256"] == sha(path), "failed-slot CIF hash drift")
    require(partial["confidence-arrays.npz"]["sha256"] == "1a90758fe7dbd69e4705f1c9de4a20fd9cb0a654b2e1d4c44491c86622cfe265",
            "failed-slot truncated NPZ hash drift")
    return {
        "slot_id": slot,
        "pdb_id": pdb,
        "target": "BACE1",
        "seed": 20261220,
        "contract_successful": False,
        "validated": False,
        "eligible": False,
        "preserved_coordinate_cif": f"failures/{slot}/prediction.cif",
        "coordinate_cif_sha256": sha(path),
        "coordinate_cif_bytes": path.stat().st_size,
        "all_coordinates_finite": bool(np.isfinite(all_xyz).all()),
        "atom_count_total": len(atoms),
        "protein_atom_count": len(prot),
        "ligand_atom_count": len(lig),
        "expected_residue_count": len(sequence),
        "protein_residue_count": len(by_res),
        "expected_protein_heavy_atom_count": expected_atoms,
        "missing_residue_count": missing_residues,
        "protein_atom_missing_count": missing_atoms,
        "protein_atom_extra_count": extra_atoms,
        "protein_residue_problem_count": comp_problems,
        "sequence_exact_match": "".join(seq_model) == sequence and comp_problems == 0 and missing_residues == 0,
        "protein_atom_inventory_exact": (len(prot) == expected_atoms and missing_atoms == 0
                                         and extra_atoms == 0 and comp_problems == 0),
        "ligand_atom_names_match_reference": set(lig_by_name) == set(ref_coords),
        "ligand_elements_match_reference": set(lig_by_name) == set(ref_coords)
                                          and all(lig_by_name[n]["element"] == ref_elements[n] for n in lig_by_name),
        "ligand_chirality_matches_deposited": bool(chirality["matches_deposited"]
                                                   and chirality["fourth_neighbor_triple_consistent"]),
        "confidence_array_truncated": bool(rec.get("confidence_array_truncated_not_zip", False)),
        "confidence_array_error": "BadZipFile: File is not a zip file" if rec.get("confidence_array_truncated_not_zip") else None,
        "confidence_array_sha256": partial["confidence-arrays.npz"]["sha256"],
        "confidence_array_bytes": partial["confidence-arrays.npz"]["bytes"],
        "inference_stage_passed": bool(rec.get("inference_stage_passed", False)),
        "output_serialization_timed_out": bool(rec.get("output_serialization_timed_out", False)),
        "note": "Complete finite full-inventory coordinate CIF from a contract technical failure; unvalidated and ineligible; not counted among the 4 successful validated models.",
    }


def directional_iptm_summary(confidence: dict[str, Any]) -> dict[str, Any]:
    per_slot = {}
    for slot in SUCCESS_SLOTS:
        entry = confidence["successful_slots"][slot]["directional_iptm"]
        per_slot[slot] = {
            "matrix": entry["matrix"],
            "entry_0_1": entry["entry_0_1"],
            "entry_1_0": entry["entry_1_0"],
            "entry_0_0": entry["entry_0_0"],
            "entry_1_1": entry["entry_1_1"],
        }
    def bounds(key: str) -> dict[str, float]:
        vals = [per_slot[slot][key] for slot in SUCCESS_SLOTS]
        return {"min": min(vals), "max": max(vals)}
    return {
        "chain_order": ["0=receptor entity 0", "1=ligand 66F entity 1"],
        "definition": "ESMFold2 pair_chains_iptm[c1,c2] = max over rows in chain c2 of mean over columns in chain c1; scalar iptm equals max off-diagonal entry [1,0]",
        "per_slot": per_slot,
        "ranges": {
            "pair_chains_iptm_0_1": bounds("entry_0_1"),
            "pair_chains_iptm_1_0": bounds("entry_1_0"),
            "pair_chains_iptm_0_0": bounds("entry_0_0"),
            "pair_chains_iptm_1_1": bounds("entry_1_1"),
        },
        "not_accuracy": True,
    }


def recompute_model(raw_dir: Path, targets: dict[str, Any], pdb: str, slot: str,
                    native_inventory: dict[str, Any], reports: dict[str, Any]) -> dict[str, Any]:
    pred_path = raw_dir / "predictions" / slot / "prediction.cif"
    pred_atoms = parse_atoms(pred_path)
    target = targets["targets"][pdb]
    seq = deposited_sequence(raw_dir / "inputs" / f"{pdb}.cif")
    require(seq == target["deposited_entity_sequence_one_letter"], f"target sequence drift: {pdb}")
    dep_atoms = parse_atoms(raw_dir / "inputs" / f"{pdb}.cif")
    dep_ca = deposited_ca_map(dep_atoms)
    prot = [a for a in pred_atoms if a["group"] == "ATOM" and (a["chain"] == "A" or a["label_chain"] == "A")]
    lig = [a for a in pred_atoms if a["group"] == "HETATM" and a["comp"] == "66F"]
    all_xyz = np.array([a["xyz"] for a in pred_atoms], dtype=float)
    by_res: dict[int, dict[str, dict[str, Any]]] = {}
    for atom in prot:
        require(atom["label_seq"], f"missing label_seq: {slot}")
        by_res.setdefault(int(atom["label_seq"]), {})[atom["atom"]] = atom
    seq_model = []
    missing_residues = 0
    missing_atoms: dict[str, list[str]] = {}
    extra_atoms: dict[str, list[str]] = {}
    comp_problems = []
    for index, letter in enumerate(seq, 1):
        res3 = ONE[letter]
        if index not in by_res:
            seq_model.append("X")
            missing_residues += 1
            continue
        comps = {atom["comp"] for atom in by_res[index].values()}
        seq_model.append(THREE.get(next(iter(comps)), "X") if len(comps) == 1 else "X")
        if comps != {res3}:
            comp_problems.append(index)
        expected = HEAVY[res3]
        observed = set(by_res[index])
        if expected - observed:
            missing_atoms[str(index)] = sorted(expected - observed)
        if observed - expected:
            extra_atoms[str(index)] = sorted(observed - expected)
    seq_from_model = "".join(seq_model)
    expected_atom_count = sum(len(HEAVY[ONE[c]]) for c in seq)
    sequence_exact = seq_from_model == seq and not comp_problems
    atom_inventory_exact = (len(prot) == expected_atom_count and not missing_atoms
                            and not extra_atoms and not comp_problems)
    lig_by_name = {a["atom"]: a for a in lig}
    ref_json = load_strict(raw_dir / "inputs" / f"{pdb}_66F_reference.json")
    ref_coords = {a["atom"]: np.array(a["xyz"], dtype=float) for a in ref_json["atoms"]}
    ref_elements = {a["atom"]: a["element"] for a in ref_json["atoms"]}
    lig_names_ok = set(lig_by_name) == set(ref_coords)
    lig_elements_ok = lig_names_ok and all(lig_by_name[n]["element"] == ref_elements[n] for n in lig_by_name)
    lig_chirality = ligand_chirality_and_topology(raw_dir, pdb, lig_by_name)
    require(lig_chirality["matches_deposited"] and lig_chirality["fourth_neighbor_triple_consistent"],
            f"ligand chirality mismatch: {slot}")
    pred_ca = {int(a["label_seq"]): a["xyz"] for a in prot if a["atom"] == "CA" and a["label_seq"]}
    common = sorted(set(pred_ca) & set(dep_ca))
    P = np.array([pred_ca[i] for i in common], dtype=float)
    Q = np.array([dep_ca[i] for i in common], dtype=float)
    R, tvec = kabsch(P, Q)
    aligned_ca = P @ R.T + tvec
    global_ca_rmsd = rmsd(aligned_ca, Q)
    chain_breaks_gt5 = sum(1 for i in range(1, len(seq))
                           if i in pred_ca and i + 1 in pred_ca and dist(pred_ca[i], pred_ca[i + 1]) > 5.0)
    chain_breaks_lt25 = sum(1 for i in range(1, len(seq))
                            if i in pred_ca and i + 1 in pred_ca and dist(pred_ca[i], pred_ca[i + 1]) < 2.5)
    offset = int(target["auth_offset_from_label"])
    def pred_atom(label_seq: int, atom_name: str) -> np.ndarray | None:
        atom = by_res.get(label_seq, {}).get(atom_name)
        return atom["xyz"] if atom else None
    dyad_residues = target["catalytic_dyad"]
    require(len(dyad_residues) == 2, f"catalytic dyad inventory drift: {pdb}")
    a, b = dyad_residues
    def pair(x_name: str, y_name: str) -> dict[str, float | None]:
        pa, pb = pred_atom(int(a["label_seq"]), x_name), pred_atom(int(b["label_seq"]), y_name)
        da = deposited_atom(dep_atoms, int(a["label_seq"]), x_name)
        db = deposited_atom(dep_atoms, int(b["label_seq"]), y_name)
        return {
            "pred": dist(pa, pb) if pa is not None and pb is not None else None,
            "dep": dist(da, db) if da is not None and db is not None else None,
        }
    cg_cg = pair("CG", "CG")
    ca_ca = pair("CA", "CA")
    min_coo_candidates = [pair(x, y) for x in ("OD1", "OD2") for y in ("OD1", "OD2")]
    min_coo = min(min_coo_candidates, key=lambda x: x["pred"] if x["pred"] is not None else 1e9)
    max_dyad_diff = max(abs(cg_cg["pred"] - cg_cg["dep"]), abs(min_coo["pred"] - min_coo["dep"]))
    lig_aligned = {name: atom["xyz"] @ R.T + tvec for name, atom in lig_by_name.items()}
    names = sorted(set(lig_aligned) & set(ref_coords))
    P_lig = np.array([lig_aligned[n] for n in names], dtype=float)
    Q_lig = np.array([ref_coords[n] for n in names], dtype=float)
    per_atom = np.sqrt(np.sum((P_lig - Q_lig) ** 2, axis=1))
    ligand_same_frame_auxiliary_only = {
        "method": "receptor chain-A CA Kabsch alignment; direct same-atom-name heavy-atom comparison; no symmetry remapping; AUXILIARY ONLY because O11/O12 are symmetry-equivalent sulfone oxygens",
        "atom_count": len(names),
        "rmsd_angstrom": rmsd(P_lig, Q_lig),
        "centroid_distance_angstrom": dist(P_lig.mean(0), Q_lig.mean(0)),
        "max_deviation_angstrom": float(per_atom.max()),
        "auxiliary_only": True,
    }
    primary_rmsd, primary_swap, primary_max, mapped_aligned_lig = optimal_sulfone_map(lig_aligned, ref_coords)
    ligand_primary_optimal_sulfone = {
        "method": "receptor chain-A CA Kabsch alignment; optimal O11/O12 sulfone-oxygen mapping chosen by minimum all-28-heavy-atom RMSD; PRIMARY",
        "symmetry_equivalence": "O11 and O12 are the two symmetry-equivalent sulfone oxygens on S5",
        "atom_count": len(names),
        "swap_O11_O12": primary_swap,
        "mapping": {"O11": "O12" if primary_swap else "O11", "O12": "O11" if primary_swap else "O12"},
        "rmsd_angstrom": primary_rmsd,
        "centroid_distance_angstrom": dist(P_lig.mean(0), Q_lig.mean(0)),
        "max_deviation_angstrom": primary_max,
        "primary": True,
    }
    conf_doc = load_strict(raw_dir / "inputs" / "66F_conformer_references.json")
    conf_refs = {
        "ccd_Ideal": {n: np.array(xyz, dtype=float) for n, xyz in conf_doc["ccd_conformers"]["Ideal"]["atoms"].items()},
        "ccd_Model": {n: np.array(xyz, dtype=float) for n, xyz in conf_doc["ccd_conformers"]["Model"]["atoms"].items()},
        "ccd_Computed": {n: np.array(xyz, dtype=float) for n, xyz in conf_doc["ccd_conformers"]["Computed"]["atoms"].items()},
        "5HU1_A": {n: np.array(xyz, dtype=float) for n, xyz in conf_doc["five_hu1_chains"]["A"]["atoms"].items()},
        "5HU1_B": {n: np.array(xyz, dtype=float) for n, xyz in conf_doc["five_hu1_chains"]["B"]["atoms"].items()},
        "native_7D2V": ref_coords if pdb == "7D2V" else {a["atom"]: np.array(a["xyz"], dtype=float) for a in load_strict(raw_dir / "inputs" / "7D2V_66F_reference.json")["atoms"]},
        "native_7D5B": ref_coords if pdb == "7D5B" else {a["atom"]: np.array(a["xyz"], dtype=float) for a in load_strict(raw_dir / "inputs" / "7D5B_66F_reference.json")["atoms"]},
    }
    conf_refs["own_native"] = conf_refs["native_" + pdb]
    conf_refs["other_native"] = conf_refs["native_" + ("7D5B" if pdb == "7D2V" else "7D2V")]
    ligand_conformer_leakage = {
        name: ligand_only_kabsch_compare(lig_aligned, refmap) for name, refmap in conf_refs.items()
    }
    prot_by_res_aligned = {}
    for atom in prot:
        if atom["label_seq"]:
            prot_by_res_aligned.setdefault(int(atom["label_seq"]), {})[atom["atom"]] = atom["xyz"] @ R.T + tvec
    target_contacts = native_inventory["targets"][pdb]
    contacts_cutoff = float(target_contacts["contact_cutoff_angstrom"])
    native_recovery = {}
    for state, contacts in target_contacts["state_contact_inventories"].items():
        primary_recovered = 0
        auxiliary_recovered = 0
        evaluated = 0
        changed = []
        for contact in contacts:
            rec = contact["receptor"]
            lig_name = contact["ligand_atom"]
            pa = prot_by_res_aligned.get(int(rec["resseq"]) - offset, {}).get(rec["atom"])
            pl_primary = mapped_aligned_lig.get(lig_name)
            pl_aux = lig_aligned.get(lig_name)
            if pa is None or pl_primary is None or pl_aux is None:
                continue
            evaluated += 1
            primary_ok = dist(pa, pl_primary) <= contacts_cutoff
            auxiliary_ok = dist(pa, pl_aux) <= contacts_cutoff
            if primary_ok:
                primary_recovered += 1
            if auxiliary_ok:
                auxiliary_recovered += 1
            if primary_ok != auxiliary_ok:
                mapped_atom = "O12" if lig_name == "O11" and primary_swap else ("O11" if lig_name == "O12" and primary_swap else lig_name)
                changed.append({
                    "receptor": f"{rec['resseq']}:{rec['resname']}:{rec['atom']}",
                    "native_ligand_atom": lig_name,
                    "primary_ligand_atom": mapped_atom,
                    "same_name_distance_angstrom": dist(pa, pl_aux),
                    "primary_distance_angstrom": dist(pa, pl_primary),
                })
        native_recovery[state] = {
            "contact_cutoff_angstrom": contacts_cutoff,
            "native_contact_count": len(contacts),
            "evaluated_pair_count": evaluated,
            "recovered_count": primary_recovered,
            "recovered_fraction": primary_recovered / len(contacts) if contacts else None,
            "recovered_count_same_name_auxiliary": auxiliary_recovered,
            "recovered_fraction_same_name_auxiliary": auxiliary_recovered / len(contacts) if contacts else None,
            "changed_contacts_vs_same_name": changed,
            "primary_mapping": "optimal O11/O12",
        }
    required_pairs = reports[pdb]["required_catalytic_contacts"]
    req_recovered = 0
    for contact in required_pairs:
        rec = contact["receptor"]
        lig_name = contact["ligand_atom"]
        pa = prot_by_res_aligned.get(int(rec["resseq"]) - offset, {}).get(rec["atom"])
        pl = mapped_aligned_lig[lig_name]
        if dist(pa, pl) <= float(contact["recovery_cutoff_angstrom"]):
            req_recovered += 1
    rec_coords = np.array([a["xyz"] for a in prot], dtype=float)
    lig_coords = np.array([a["xyz"] for a in lig], dtype=float)
    D = np.linalg.norm(rec_coords[:, None, :] - lig_coords[None, :, :], axis=2)
    pocket = {
        "predicted_receptor_ligand_atom_pairs_le_4_5A": int((D <= 4.5).sum()),
        "predicted_receptor_ligand_clash_pairs_lt_2_2A": int((D < 2.2).sum()),
        "predicted_contacting_receptor_residue_count": len({int(prot[i]["label_seq"])
                                                             for i in np.where((D <= 4.5).any(axis=1))[0]}),
        "predicted_ligand_atoms_with_receptor_within_5A": int((D <= 5.0).any(axis=0).sum()),
        "predicted_ligand_atom_count": len(lig_coords),
        "predicted_min_receptor_ligand_heavy_atom_distance_angstrom": float(D.min()),
    }
    loops = []
    for loop_range in target["missing_loop_ranges"]:
        low, high = loop_range["label_seq"]
        coords = np.array([pred_ca[i] for i in range(low, high + 1) if i in pred_ca], dtype=float)
        aligned_loop = coords @ R.T + tvec
        chord = coords[-1] - coords[0]
        nearby = [dep_ca[ii] for ii in range(max(1, low - 3), min(len(seq), high + 3) + 1)
                  if ii in dep_ca and ii not in range(low, high + 1)]
        loops.append({
            "label_seq": loop_range["label_seq"],
            "auth_seq": loop_range["auth_seq"],
            "sequence": loop_range["sequence"],
            "observed_pred_residue_count": len(coords),
            "end_to_end_ca_angstrom": float(np.linalg.norm(chord)),
            "radius_gyration_angstrom": float(np.sqrt(np.mean(np.sum((coords - coords.mean(0)) ** 2, axis=1)))),
            "min_pred_loop_centroid_to_deposited_nearby_ca_angstrom": min(dist(aligned_loop.mean(0), x) for x in nearby),
            "descriptive_only_no_deposited_loop_coordinates": True,
        })
    prediction_sha = sha(pred_path)
    cctbx = cctbx_summary_from_raw(raw_dir, slot, prediction_sha)
    cctbx["restraint_outlier_details"] = restraint_details_from_raw(raw_dir, slot)
    cctbx["rama_z"] = rama_z_from_raw(raw_dir, slot)
    cctbx["chiral_denominators"] = {
        "num_chiral_centers": cctbx["chiral_validation"]["num_chiral_centers"],
        "num_total": cctbx["chiral_validation"]["num_total"],
        "num_outliers": cctbx["chiral_validation"]["num_outliers"],
        "num_handedness_outliers": cctbx["chiral_validation"]["num_handedness_outliers"],
        "num_tetrahedral_outliers": cctbx["chiral_validation"]["num_tetrahedral_outliers"],
    }
    cctbx["omegalyze_summary"] = cctbx["omegalyze"]
    ligand_raw = ligand_cctbx_from_raw(raw_dir, slot, prediction_sha)
    return {
        "slot_id": slot,
        "pdb_id": pdb,
        "target": target["target"],
        "prediction_sha256": prediction_sha,
        "all_coordinates_finite": bool(np.isfinite(all_xyz).all()),
        "pred_atom_count_total": len(pred_atoms),
        "pred_protein_atom_count": len(prot),
        "pred_ligand_atom_count": len(lig),
        "expected_residue_count": len(seq),
        "protein_residue_count": len(by_res),
        "missing_residue_count": missing_residues,
        "expected_protein_heavy_atom_count": expected_atom_count,
        "protein_atom_inventory_exact": atom_inventory_exact,
        "protein_atom_missing_count": len(missing_atoms),
        "protein_atom_extra_count": len(extra_atoms),
        "protein_residue_problem_count": len(comp_problems),
        "predicted_sequence": seq_from_model,
        "sequence_exact_match": sequence_exact,
        "ligand_expected_atom_count": len(ref_coords),
        "ligand_observed_atom_count": len(lig),
        "ligand_atom_names_match_reference": lig_names_ok,
        "ligand_elements_match_reference": lig_elements_ok,
        "ligand_chirality": lig_chirality,
        "ligand_cctbx": ligand_raw["cctbx"],
        "ligand_rdkit": ligand_raw["rdkit"],
        "alignment": {
            "method": "Kabsch superposition of predicted chain-A C-alpha residues 1..N onto deposited observed chain-A C-alpha atoms (highest occupancy, blank-before-alphabetical altloc); transform applied to entire predicted complex",
            "kabsch_R": R.tolist(),
            "kabsch_t": tvec.tolist(),
            "common_residues": common,
        },
        "gross_fold": {
            "global_ca_rmsd_angstrom": global_ca_rmsd,
            "global_ca_rmsd_common_residues": len(common),
            "chain_break_count_ca_ca_gt_5A": chain_breaks_gt5,
            "chain_break_count_ca_ca_lt_2_5A": chain_breaks_lt25,
            "deposited_observed_ca_count": len(dep_ca),
        },
        "catalytic_dyad": {
            "residues": dyad_residues,
            "cg_cg": cg_cg,
            "ca_ca": ca_ca,
            "min_coo": min_coo,
            "max_abs_cg_cg_or_min_coo_difference_angstrom": max_dyad_diff,
        },
        "ligand_same_frame_auxiliary_only": ligand_same_frame_auxiliary_only,
        "ligand_primary_optimal_sulfone": ligand_primary_optimal_sulfone,
        "ligand_conformer_leakage": ligand_conformer_leakage,
        "native_contact_recovery": native_recovery,
        "required_catalytic_contacts": {
            "total": len(required_pairs),
            "recovered": req_recovered,
            "all_recovered": req_recovered == len(required_pairs),
            "primary_mapping": "optimal O11/O12",
        },
        "pocket_plausibility": pocket,
        "missing_loop_conformations": loops,
        "cctbx": cctbx,
    }


def cross_check_runs_index(raw_dir: Path) -> None:
    runs_index = load_strict(raw_dir / "provenance" / "runs-index.json")
    failure_retention = load_strict(raw_dir / "provenance" / "failure_retention.json")
    entries = {e["slot_id"]: e for e in runs_index["entries"]}
    require(len(entries) == 6 and set(entries) == {x[0] for x in EXPECTED_SLOTS}, "runs-index slot inventory drift")
    failed_by_slot = {f["slot_id"]: f for f in failure_retention["failed_slots"]}
    confidence = load_strict(raw_dir / "provenance" / "confidence_arrays.json")
    for slot, pdb, target, seed, status, reason in EXPECTED_SLOTS:
        entry = entries[slot]
        wrapper = entry["wrapper"]
        require(entry["pdb_id"] == pdb and entry["target"] == target and entry["seed"] == seed
                and entry["status"] == status and entry.get("reason") == reason
                and entry["attempt_number"] == 1,
                f"runs-index slot drift: {slot}")
        if status == "success":
            slot_status = load_strict(raw_dir / "validation" / slot / "slot-status.json")
            require(slot_status["slot_id"] == slot and slot_status["pdb_id"] == pdb
                    and slot_status["target"] == target and slot_status["seed"] == seed
                    and slot_status["status"] == "success"
                    and slot_status["technical_failure"] is False and slot_status["reason"] is None,
                    f"success slot-status identity/status drift: {slot}")
            require(entry["technical_failure"] is False,
                    f"runs-index success technical_failure drift: {slot}")
            require(wrapper["returncode"] == 0 and wrapper["timed_out"] is False
                    and wrapper["terminated_reason"] is None
                    and wrapper["memory_limit_exceeded"] is False,
                    f"runs-index success wrapper status drift: {slot}")
            status_wrapper = slot_status["wrapper"]
            require(status_wrapper["returncode"] == 0 and status_wrapper["timed_out"] is False
                    and status_wrapper["terminated_reason"] is None
                    and status_wrapper["memory_limit_exceeded"] is False,
                    f"success slot-status wrapper status drift: {slot}")
            require(wrapper["returncode"] == status_wrapper["returncode"]
                    and wrapper["timed_out"] == status_wrapper["timed_out"]
                    and wrapper["terminated_reason"] == status_wrapper["terminated_reason"],
                    f"runs-index/slot-status wrapper drift: {slot}")
            expected_prediction = f"{EXTERNAL_ROOT}/runs/{slot}/prediction.cif"
            require(entry["prediction_cif"] == expected_prediction
                    and slot_status["prediction_cif"] == expected_prediction,
                    f"runs-index/slot-status prediction_cif path drift: {slot}")
            child = entry["child_result"]
            status_child = slot_status["child_result"]
            require(isinstance(child, dict) and isinstance(status_child, dict)
                    and child == status_child,
                    f"runs-index/slot-status child_result drift: {slot}")
            hashes = child["output_hashes"]
            require(isinstance(hashes, dict) and "prediction.cif" in hashes
                    and all(isinstance(value, str) and re.fullmatch(r"[0-9a-f]{64}", value)
                            for value in hashes.values()),
                    f"runs-index success output_hashes shape drift: {slot}")
            require(hashes["prediction.cif"] == sha(raw_dir / "predictions" / slot / "prediction.cif"),
                    f"runs-index prediction.cif hash drift: {slot}")
            if "output-inspection.json" in hashes:
                require(hashes["output-inspection.json"]
                        == sha(raw_dir / "validation" / slot / "output-inspection.json"),
                        f"runs-index output-inspection hash drift: {slot}")
            if "confidence-arrays.npz" in hashes:
                require(hashes["confidence-arrays.npz"]
                        == confidence["successful_slots"][slot]["sha256"],
                        f"runs-index confidence hash drift: {slot}")
        else:
            require(entry["technical_failure"] is True,
                    f"runs-index failure technical_failure drift: {slot}")
            require(wrapper["returncode"] == -15 and wrapper["timed_out"] is True
                    and wrapper["terminated_reason"] == "wall_timeout"
                    and wrapper["memory_limit_exceeded"] is False,
                    f"runs-index failure wrapper timeout metadata drift: {slot}")
            require(entry.get("prediction_cif") is None and entry.get("child_result") is None
                    and entry.get("child_failure") is None,
                    f"runs-index failure prediction/child metadata drift: {slot}")
            require(slot in failed_by_slot, f"failure retention missing: {slot}")
            f = failed_by_slot[slot]
            require(f["pdb_id"] == pdb and f["target"] == target and f["seed"] == seed
                    and f["status"] == "technical_failure" and f["reason"] == "wall_timeout"
                    and f["technical_failure"] is True and f["attempt_number"] == 1
                    and f["memory_limit_exceeded"] is False and f["timed_out"] is True
                    and f["returncode"] == wrapper["returncode"] == -15
                    and f["terminated_reason"] == wrapper["terminated_reason"] == "wall_timeout"
                    and f["wall_seconds"] == entry["wall_seconds"]
                    and f["peak_rss_anon_bytes"] == wrapper["peak_rss_anon_bytes"]
                    and f["peak_vm_rss_bytes"] == wrapper["peak_vm_rss_bytes"],
                    f"runs-index/failure-retention timeout metadata drift: {slot}")
            partial = f["partial_artifacts"]
            if "prediction.cif" in partial:
                require(partial["prediction.cif"]["sha256"]
                        == sha(raw_dir / "failures" / slot / "prediction.cif"),
                        f"failure-retention prediction.cif hash drift: {slot}")


def build_slot_inventory(raw_dir: Path, metrics: dict[str, dict[str, Any]], failed_cif: dict[str, Any]) -> dict[str, Any]:
    cross_check_runs_index(raw_dir)
    runs_index = load_strict(raw_dir / "provenance" / "runs-index.json")
    entries = {e["slot_id"]: e for e in runs_index["entries"]}
    require(len(entries) == 6 and set(entries) == {x[0] for x in EXPECTED_SLOTS}, "runs-index slot inventory drift")
    failures_raw = load_strict(raw_dir / "provenance" / "failure_retention.json")
    fail_by_slot = {f["slot_id"]: f for f in failures_raw["failed_slots"]}
    conf = load_strict(raw_dir / "provenance" / "confidence_arrays.json")
    slots = []
    for slot, pdb, target, seed, status, reason in EXPECTED_SLOTS:
        entry = entries[slot]
        require(entry["pdb_id"] == pdb and entry["target"] == target and entry["seed"] == seed
                and entry["status"] == status and entry.get("reason") == reason,
                f"runs-index slot drift: {slot}")
        wrapper = entry["wrapper"]
        item = {
            "slot_id": slot,
            "pdb_id": pdb,
            "target": target,
            "seed": seed,
            "attempt_number": entry["attempt_number"],
            "status": status,
            "reason": entry.get("reason"),
            "technical_failure": entry["technical_failure"],
            "run_wall_seconds": entry["wall_seconds"],
            "peak_rss_anon_bytes": wrapper["peak_rss_anon_bytes"],
            "peak_vm_rss_bytes": wrapper["peak_vm_rss_bytes"],
            "memory_limit_exceeded": wrapper["memory_limit_exceeded"],
            "timed_out": wrapper["timed_out"],
            "returncode": wrapper["returncode"],
            "terminated_reason": wrapper["terminated_reason"],
        }
        if status == "success":
            slot_status = load_strict(raw_dir / "validation" / slot / "slot-status.json")
            child = slot_status["child_result"]
            item.update({
                "run_total_seconds": child["elapsed_seconds"],
                "timings": {k: child[k]["elapsed_seconds"] for k in ("input_preparation", "model_load", "inference")},
                "output_hashes": child["output_hashes"],
                "preserved_prediction_path": f"analysis/bace-esmfold2-hypotheses-raw-2026-12-17/predictions/{slot}/prediction.cif",
                "prediction_sha256": metrics[slot]["prediction_sha256"],
                "confidence_summary": conf["successful_slots"][slot]["confidence_summary"],
                "confidence_arrays_external_pin": {
                    "external_path": conf["successful_slots"][slot]["external_path"],
                    "bytes": conf["successful_slots"][slot]["bytes"],
                    "sha256": conf["successful_slots"][slot]["sha256"],
                },
                "validation_flags": validation_flags(metrics[slot]),
                "validated_model": True,
                "contract_successful": True,
            })
        else:
            require(slot in fail_by_slot, f"failure retention missing: {slot}")
            f = fail_by_slot[slot]
            require(f["status"] == status and f["reason"] == reason
                    and f["wall_seconds"] == entry["wall_seconds"]
                    and f["peak_rss_anon_bytes"] == wrapper["peak_rss_anon_bytes"]
                    and f["peak_vm_rss_bytes"] == wrapper["peak_vm_rss_bytes"]
                    and f["memory_limit_exceeded"] is False and f["timed_out"] is True,
                    f"failure retention metadata drift: {slot}")
            item.update({
                "partial_artifacts": f["partial_artifacts"],
                "preserved_failure_files": f["preserved_raw_files"],
                "validated_model": False,
                "contract_successful": False,
                "coordinate_cif_complete_but_unvalidated": bool(f.get("coordinate_cif_complete_but_unvalidated", False)),
            })
        slots.append(item)
    return {
        "schema": "reversible-iris-color-change/bace-esmfold2-slot-inventory/2",
        "planned_model_slots": 6,
        "successful_validated_models": 4,
        "successful_model_count": sum(1 for s in slots if s["status"] == "success"),
        "contract_successful_slot_count": 4,
        "technical_failed_attempt_count": sum(1 for s in slots if s["status"] == "technical_failure"),
        "not_attempted_count": 0,
        "attempts_per_slot": 1,
        "retries_allowed": False,
        "retry_count": 0,
        "no_oom": all(not s["memory_limit_exceeded"] for s in slots),
        "oom_count": sum(1 for s in slots if s["memory_limit_exceeded"]),
        "models_eligible_external_label": 4,
        "models_eligible_meaning": "external report models_eligible=4 denotes the four successful validated models only; it is not docking eligibility",
        "docking_eligible": False,
        "eligible_states": 0,
        "docking_ready_model_count": 0,
        "coordinate_cif_count": 5,
        "validated_coordinate_cif_count": 4,
        "complete_but_unvalidated_coordinate_cif_count": 1,
        "successful_seeds_by_target": {
            "7D2V": [s["seed"] for s in slots if s["status"] == "success" and s["pdb_id"] == "7D2V"],
            "7D5B": [s["seed"] for s in slots if s["status"] == "success" and s["pdb_id"] == "7D5B"],
        },
        "BACE1_successful_seed_count": 1,
        "BACE2_successful_seed_count": 3,
        "unvalidated_failed_slot_coordinate_cif": failed_cif,
        "failed_slots": [s for s in slots if s["status"] == "technical_failure"],
        "slots": slots,
    }


def validation_flags(slot_metrics: dict[str, Any]) -> dict[str, bool]:
    c = slot_metrics["cctbx"]
    lig = slot_metrics["ligand_cctbx"]
    rd = slot_metrics["ligand_rdkit"]
    return {
        "finite_coordinates_ok": slot_metrics["all_coordinates_finite"],
        "receptor_sequence_exact": slot_metrics["sequence_exact_match"],
        "protein_atom_inventory_exact": slot_metrics["protein_atom_inventory_exact"],
        "ligand_atom_names_elements_ok": bool(slot_metrics["ligand_atom_names_match_reference"]
                                               and slot_metrics["ligand_elements_match_reference"]),
        "ligand_topology_elements_bonds_chirality_ok": bool(
            lig["atom_names_match_expected"] and lig["elements_match_expected"]
            and lig["all_expected_heavy_bonds_present_unique_pairs"]
            and lig["chirality_all_centers_match_deposited"]),
        "rdkit_ligand_isomeric_inchikey_matches": bool(rd["isomeric_inchikey_matches_expected"]
                                                       and rd["isomeric_inchikey_from_predicted_3d"] == EXPECTED_ISOMERIC_INCHIKEY),
        "cctbx_parser_ok": c["iotbx_parse"]["status"] == "passed",
        "cctbx_validators_all_returncode_zero": True,
    }


def build_cross_seed(metrics: dict[str, dict[str, Any]]) -> dict[str, Any]:
    out = {}
    for pdb in ("7D2V", "7D5B"):
        slots = [s for s in SUCCESS_SLOTS if s.startswith(pdb + "_")]
        pairs = []
        for i in range(len(slots)):
            for j in range(i + 1, len(slots)):
                a = metrics[slots[i]]
                b = metrics[slots[j]]
                ca_a = a["alignment"]["common_residues"]
                # recompute pairwise Kabsch from stored alignment matrices is not enough;
                # use metrics dict carrying alignment coordinates separately in recompute wrapper
                pairs.append({"seed_a": int(slots[i].split("seed")[1]), "seed_b": int(slots[j].split("seed")[1]),
                              "ca_keys": ca_a})
        out[pdb] = {"successful_seed_count": len(slots),
                    "seeds": [int(s.split("seed")[1]) for s in slots],
                    "pairwise": pairs}
    return out


def cross_seed_metrics(metrics: dict[str, dict[str, Any]], aligned_coords: dict[str, dict[int, np.ndarray]]) -> dict[str, Any]:
    out = {}
    for pdb in ("7D2V", "7D5B"):
        slots = [s for s in SUCCESS_SLOTS if s.startswith(pdb + "_")]
        pairs = []
        for i in range(len(slots)):
            for j in range(i + 1, len(slots)):
                a = metrics[slots[i]]
                b = metrics[slots[j]]
                ca_a = aligned_coords[slots[i]]
                ca_b = aligned_coords[slots[j]]
                keys = sorted(set(ca_a) & set(ca_b))
                A = np.array([ca_a[k] for k in keys], dtype=float)
                B = np.array([ca_b[k] for k in keys], dtype=float)
                R, t = kabsch(A, B)
                pair_ca_rmsd = rmsd(A @ R.T + t, B)
                la = aligned_coords["lig_" + slots[i]]
                lb = aligned_coords["lig_" + slots[j]]
                names = sorted(set(la) & set(lb))
                LA = {n: la[n] @ R.T + t for n in names}
                LB = {n: lb[n] for n in names}
                P_same = np.array([LA[n] for n in names], dtype=float)
                Q_same = np.array([LB[n] for n in names], dtype=float)
                same_rmsd = rmsd(P_same, Q_same)
                same_max = float(np.sqrt(np.sum((P_same - Q_same) ** 2, axis=1)).max())
                primary_rmsd, primary_swap, primary_max, mapped_la = optimal_sulfone_map(LA, LB)
                loop_rmsds = {}
                loops_a = {tuple(x["label_seq"]): x for x in a["missing_loop_conformations"]}
                loops_b = {tuple(x["label_seq"]): x for x in b["missing_loop_conformations"]}
                for key in sorted(set(loops_a) & set(loops_b)):
                    loop_a = np.array(aligned_coords["loop_" + slots[i] + "_" + str(list(key))], dtype=float)
                    loop_b = np.array(aligned_coords["loop_" + slots[j] + "_" + str(list(key))], dtype=float)
                    loop_rmsds[str(list(key))] = rmsd(loop_a @ R.T + t, loop_b)
                pairs.append({
                    "seed_a": int(slots[i].split("seed")[1]),
                    "seed_b": int(slots[j].split("seed")[1]),
                    "global_ca_rmsd_after_pair_superposition": pair_ca_rmsd,
                    "ligand_same_name_auxiliary_rmsd": same_rmsd,
                    "ligand_same_name_auxiliary_max_deviation": same_max,
                    "ligand_primary_optimal_sulfone_rmsd": primary_rmsd,
                    "ligand_primary_optimal_sulfone_max_deviation": primary_max,
                    "swap_O11_O12": primary_swap,
                    "missing_loop_ca_rmsd": loop_rmsds,
                    "ligand_primary_method": "pairwise receptor CA Kabsch; optimal O11/O12 mapping by minimum ligand heavy-atom RMSD; primary",
                })
        out[pdb] = {
            "successful_seed_count": len(slots),
            "seeds": [int(s.split("seed")[1]) for s in slots],
            "pairwise": pairs,
        }
    return out


def range_summary(metrics: dict[str, dict[str, Any]], cross_seed: dict[str, Any],
                  directional_iptm: dict[str, Any], failed_cif: dict[str, Any]) -> dict[str, Any]:
    values = list(metrics.values())
    def rng(path: list[str]) -> dict[str, float]:
        vals = []
        for m in values:
            x = m
            for key in path:
                x = x[key]
            vals.append(float(x))
        return {"min": min(vals), "max": max(vals)}
    def rng_from(getter) -> dict[str, float]:
        vals = [float(getter(m)) for m in values]
        return {"min": min(vals), "max": max(vals)}
    bace2_pairs = cross_seed["7D5B"]["pairwise"]
    leakage_refs = ["ccd_Model", "5HU1_A", "5HU1_B", "own_native", "other_native", "ccd_Computed", "ccd_Ideal"]
    leakage_ranges = {ref: rng(["ligand_conformer_leakage", ref, "rmsd_angstrom"]) for ref in leakage_refs}
    return {
        "clashscore2": rng(["cctbx", "clashscore2", "clashscore"]),
        "clashscore2_clash_count": rng(["cctbx", "clashscore2", "num_clashes"]),
        "rama_favored_percentage": rng(["cctbx", "ramalyze", "favored_percentage"]),
        "rama_outliers": rng(["cctbx", "ramalyze", "num_outliers"]),
        "rotamer_favored_percentage": rng(["cctbx", "rotalyze", "favored_percentage"]),
        "rotamer_outliers": rng(["cctbx", "rotalyze", "num_outliers"]),
        "cbeta_outliers": rng(["cctbx", "cbetadev", "num_outliers"]),
        "chiral_outliers": rng(["cctbx", "chiral_validation", "num_outliers"]),
        "cablam_outliers": rng(["cctbx", "cablam", "num_cablam_outliers"]),
        "mp_geo_outlier_lines": rng(["cctbx", "mp_geo_outlier_line_count"]),
        "combined_restraint_bonds_outliers": rng(["cctbx", "restraints_combined", "bonds", "outlier_count"]),
        "combined_restraint_bonds_totals": {pdb: metrics[slot]["cctbx"]["restraint_outlier_details"]["classes"]["bonds"]["total_count"]
                                            for slot in SUCCESS_SLOTS for pdb in [slot.split("_")[0]]},
        "combined_restraint_bonds_outlier_percent": rng(["cctbx", "restraint_outlier_details", "classes", "bonds", "outlier_percent"]),
        "combined_restraint_angles_outliers": rng(["cctbx", "restraints_combined", "angles", "outlier_count"]),
        "combined_restraint_dihedrals_outliers": rng(["cctbx", "restraints_combined", "dihedrals", "outlier_count"]),
        "combined_restraint_planarities_outliers": rng(["cctbx", "restraints_combined", "planarities", "outlier_count"]),
        "global_ca_rmsd_angstrom": rng(["gross_fold", "global_ca_rmsd_angstrom"]),
        "ligand_primary_optimal_sulfone_rmsd_angstrom": rng(["ligand_primary_optimal_sulfone", "rmsd_angstrom"]),
        "ligand_primary_optimal_sulfone_max_deviation_angstrom": rng(["ligand_primary_optimal_sulfone", "max_deviation_angstrom"]),
        "ligand_same_name_auxiliary_rmsd_angstrom": rng(["ligand_same_frame_auxiliary_only", "rmsd_angstrom"]),
        "ligand_same_name_auxiliary_max_deviation_angstrom": rng(["ligand_same_frame_auxiliary_only", "max_deviation_angstrom"]),
        "ligand_centroid_distance_angstrom": rng(["ligand_primary_optimal_sulfone", "centroid_distance_angstrom"]),
        "native_4_5A_contact_recovery_fraction_primary": rng_from(
            lambda m: min(x["recovered_fraction"] for x in m["native_contact_recovery"].values())),
        "native_4_5A_contact_recovery_fraction_same_name_auxiliary": rng_from(
            lambda m: min(x["recovered_fraction_same_name_auxiliary"] for x in m["native_contact_recovery"].values())),
        "dyad_max_abs_distance_difference_angstrom": rng(
            ["catalytic_dyad", "max_abs_cg_cg_or_min_coo_difference_angstrom"]),
        "BACE2_cross_seed_ca_rmsd_angstrom": {
            "min": min(p["global_ca_rmsd_after_pair_superposition"] for p in bace2_pairs),
            "max": max(p["global_ca_rmsd_after_pair_superposition"] for p in bace2_pairs),
        },
        "BACE2_cross_seed_ligand_primary_rmsd_angstrom": {
            "min": min(p["ligand_primary_optimal_sulfone_rmsd"] for p in bace2_pairs),
            "max": max(p["ligand_primary_optimal_sulfone_rmsd"] for p in bace2_pairs),
        },
        "BACE2_cross_seed_ligand_primary_max_deviation_angstrom": {
            "min": min(p["ligand_primary_optimal_sulfone_max_deviation"] for p in bace2_pairs),
            "max": max(p["ligand_primary_optimal_sulfone_max_deviation"] for p in bace2_pairs),
        },
        "BACE2_cross_seed_ligand_same_name_auxiliary_rmsd_angstrom": {
            "min": min(p["ligand_same_name_auxiliary_rmsd"] for p in bace2_pairs),
            "max": max(p["ligand_same_name_auxiliary_rmsd"] for p in bace2_pairs),
        },
        "ligand_conformer_leakage_rmsd_angstrom": leakage_ranges,
        "directional_iptm_ranges": directional_iptm["ranges"],
        "ramaz_whole": {
            "min": min(m["cctbx"]["rama_z"]["whole"]["rama_z"] for m in values),
            "max": max(m["cctbx"]["rama_z"]["whole"]["rama_z"] for m in values),
        },
        "chiral_centers_by_target": {
            pdb: sorted({metrics[slot]["cctbx"]["chiral_denominators"]["num_chiral_centers"]
                         for slot in SUCCESS_SLOTS if slot.startswith(pdb + "_")})
            for pdb in ("7D2V", "7D5B")
        },
        "required_catalytic_contacts_recovered_total": sum(m["required_catalytic_contacts"]["recovered"] for m in values),
        "required_catalytic_contacts_total": sum(m["required_catalytic_contacts"]["total"] for m in values),
        "coordinate_cif_count": 5,
        "successful_validated_models": 4,
        "complete_but_unvalidated_coordinate_cif_count": 1,
        "unvalidated_failed_slot_coordinate_cif_sha256": failed_cif["coordinate_cif_sha256"],
    }


def build_provenance(raw_dir: Path, targets: dict[str, Any], contract: dict[str, Any],
                     provision: dict[str, Any], external_receipts: dict[str, Any],
                     confidence: dict[str, Any], metrics: dict[str, dict[str, Any]],
                     unobserved: dict[str, Any], directional_iptm: dict[str, Any],
                     preflight: dict[str, Any], conformer_checks: dict[str, Any]) -> dict[str, Any]:
    source = provision["source"]
    weights = provision["model_artifacts"]
    ccd = provision["ccd_artifact"]
    versions = provision["versions"]
    leakage_refs = ["ccd_Model", "5HU1_A", "5HU1_B", "own_native", "other_native", "ccd_Computed", "ccd_Ideal"]
    per_model_leakage = {}
    for slot in SUCCESS_SLOTS:
        per_model_leakage[slot] = {
            ref: {
                "rmsd_angstrom": metrics[slot]["ligand_conformer_leakage"][ref]["rmsd_angstrom"],
                "max_deviation_angstrom": metrics[slot]["ligand_conformer_leakage"][ref]["max_deviation_angstrom"],
                "swap_O11_O12": metrics[slot]["ligand_conformer_leakage"][ref]["swap_O11_O12"],
            }
            for ref in leakage_refs
        }
    def leak_bounds(ref: str) -> dict[str, float]:
        vals = [metrics[slot]["ligand_conformer_leakage"][ref]["rmsd_angstrom"] for slot in SUCCESS_SLOTS]
        return {"min": min(vals), "max": max(vals)}
    leakage_ranges = {ref: leak_bounds(ref) for ref in leakage_refs}
    five_hu1_both_chain_range = {
        "min": min(leakage_ranges[ref]["min"] for ref in ("5HU1_A", "5HU1_B")),
        "max": max(leakage_ranges[ref]["max"] for ref in ("5HU1_A", "5HU1_B")),
    }
    return {
        "schema": "reversible-iris-color-change/bace-esmfold2-source-provenance/2",
        "packet": PACKET,
        "date": DATE,
        "external_run_root": EXTERNAL_ROOT,
        "external_provision_root": EXTERNAL_PROVISION_ROOT,
        "external_receipt_pins": external_receipts,
        "source": {
            "repository": source["repository"],
            "tag": source["tag"],
            "commit": source["commit"],
            "release": source["release"],
            "clean_detached_source": source["clean_detached_source"],
            "installed_python_file_count": source["installed_python_file_count"],
            "installed_python_files_matching_pinned_source": source["installed_python_files_matching_pinned_source"],
            "torch_v2.11.0_tag_commit": source["torch_v2.11.0_tag_commit"],
            "transformers_v5.16.1_commit": source["transformers_v5.16.1_commit"],
        },
        "weights": {
            "repository": weights["repository"],
            "revision": weights["pinned_revision"],
            "file_count": weights["file_count"],
            "all_files_verified": weights["all_files_verified"],
            "payload_bytes": weights["payload_bytes"],
            "published_f32_parameter_count": weights["published_f32_parameter_count"],
            "weight_shard_count": len(weights["weight_shards"]),
        },
        "ccd": {
            "repository": ccd["repository"],
            "revision": ccd["pinned_revision"],
            "file": ccd["files"][0]["path"],
            "bytes": ccd["files"][0]["actual_size"],
            "sha256": ccd["files"][0]["actual_sha256"],
            "all_verified": ccd["all_verified"],
        },
        "runtime": {
            "python": versions["python"],
            "esm": versions["esm"],
            "torch": versions["torch"],
            "transformers": versions["transformers"],
            "huggingface_hub": versions["huggingface_hub"],
            "safetensors": versions["safetensors"],
            "cuda_available": versions["cuda_available"],
        },
        "hardware": provision["hardware"],
        "network_and_credentials": provision["network_and_credentials"],
        "settings": contract["fixed_inference_settings"],
        "execution_policy": contract["execution_policy"],
        "resource_limits": contract["resource_limits"],
        "input_files": contract["inputs"]["files"],
        "targets": {
            pdb: {
                "target": targets["targets"][pdb]["target"],
                "uniprot": targets["targets"][pdb]["uniprot"],
                "deposited_entity_sequence_length": targets["targets"][pdb]["deposited_entity_sequence_length"],
                "deposited_entity_sequence_sha256": targets["targets"][pdb]["deposited_entity_sequence_sha256"],
                "observed_protein_residue_count": targets["targets"][pdb]["observed_protein_residue_count"],
                "auth_offset_from_label": targets["targets"][pdb]["auth_offset_from_label"],
                "missing_loop_ranges": targets["targets"][pdb]["missing_loop_ranges"],
                "unobserved_terminal_ranges": unobserved[pdb]["terminal_ranges"],
                "unobserved_internal_ranges": unobserved[pdb]["internal_ranges"],
                "unobserved_total_residue_count": unobserved[pdb]["total_unobserved_residue_count"],
                "observed_label_seq_range": unobserved[pdb]["observed_label_seq_range"],
                "catalytic_dyad": targets["targets"][pdb]["catalytic_dyad"],
                "omissions": targets["targets"][pdb]["omissions"],
                "training_cutoff_note": targets["targets"][pdb]["training_cutoff_note"],
            }
            for pdb in ("7D2V", "7D5B")
        },
        "other_input_pins": {
            "all_input_hashes_match_contract": True,
            "66F_isomeric_inchikey": EXPECTED_ISOMERIC_INCHIKEY,
            "ccd_66f_isomeric_inchikey": targets["cdd_66f_stereo"]["ccd_66f_isomeric_inchikey"],
            "ccd_pkl_sha256": targets["cdd_66f_stereo"]["ccd_pkl_sha256"],
            "repo_ideal_sdf_sha256": targets["cdd_66f_stereo"]["repo_ideal_sdf_sha256"],
            "all_reference_checks_identical": targets["cdd_66f_stereo"]["all_reference_checks_identical"],
        },
        "ligand_primary_symmetry": {
            "symmetry_equivalent_atoms": ["O11", "O12"],
            "symmetry_equivalence": "O11 and O12 are the two symmetry-equivalent sulfone oxygens on S5",
            "primary_metric": "optimal O11/O12 mapping chosen by minimum all-28-heavy-atom RMSD; used for native/cross-seed ligand RMSD, max deviations and native-contact recovery",
            "auxiliary_metric": "same-name ligand RMSD and same-name contact recovery are auxiliary only",
            "scope": "receptor chain-A CA Kabsch frame for native comparisons; pairwise receptor CA Kabsch for BACE2 cross-seed comparisons",
        },
        "training_leakage": {
            "model_card_cutoff": "September 2021",
            "model_card_data": provision["training_contamination"]["model_card_data"],
            "targets": {
                pdb: {
                    **provision["training_contamination"]["entries"][pdb],
                    "predates_cutoff": provision["training_contamination"]["entries"][pdb]["temporal_relation_to_sept_2021_cutoff"] == "released_before_cutoff",
                    "leakage_prone": True,
                    "blind_validation": False,
                    "same_ligand_66F_homolog_leakage": True,
                }
                for pdb in ("7D2V", "7D5B")
            },
            "statement": provision["training_contamination"]["conclusion"],
            "confidence_head_note": provision["training_contamination"]["confidence_head_note"],
            "same_ligand_homolog_caveat": (
                "Both targets and same-ligand 66F BACE homologs including 5HU1 predate the September 2021 "
                "ESMFold2.1 training cutoff and are leakage-prone, not blind validation. Predicted 66F "
                "conformation matches CCD Model/5HU1 and native conformers much more closely than the input "
                "Computed (ETKDGv3) conformer; this is leakage-exposed evidence, not independent generation."
            ),
            "ligand_conformer_leakage": {
                "method": "ligand-only Kabsch superposition of 28 heavy atoms with optimal O11/O12 mapping; no receptor alignment",
                "reference_sources": {
                    "ccd": "ccd.pkl 66F conformers Ideal/Model/Computed (Computed is ETKDGv3 and was the ESMFold2 input)",
                    "5hu1": "analysis/bace-expanded-donor-raw-2026-12-16/5HU1.cif chains A and B",
                    "native": "deposited 7D2V/7D5B 66F reference coordinates",
                },
                "reference_checks": conformer_checks,
                "per_model": per_model_leakage,
                "ranges": leakage_ranges,
                "five_hu1_both_chain_range": five_hu1_both_chain_range,
                "interpretation": (
                    f"Predicted 66F matches CCD Model {leakage_ranges['ccd_Model']['min']:.2f}–{leakage_ranges['ccd_Model']['max']:.2f} A, "
                    f"5HU1 both-chain conformer {five_hu1_both_chain_range['min']:.2f}–{five_hu1_both_chain_range['max']:.2f} A and "
                    f"own-target native {leakage_ranges['own_native']['min']:.2f}–{leakage_ranges['own_native']['max']:.2f} A, "
                    f"but the input Computed conformer {leakage_ranges['ccd_Computed']['min']:.2f}–{leakage_ranges['ccd_Computed']['max']:.2f} A; "
                    "leakage-exposed evidence, not independent generation."
                ),
            },
        },
        "chemistry_caveat": {
            "scope": "Chemistry flags prove expected atom-name pairs under the inherited CCD/SDF graph, not independently perceived connectivity or bond orders from experimental density.",
            "protomer": "neutral CCD protomer",
            "protonation_claim": False,
            "tautomer_claim": False,
            "severe_geometry_remains_docking_blocker": True,
        },
        "directional_iptm": directional_iptm,
        "preflight": preflight,
        "reproduction": {
            "no_clobber_default": True,
            "requires_new_or_empty_output_root": True,
            "force_flag": "--force",
        },
        "reporting_corrections": {
            "models_eligible_clarification": "external report models_eligible=4 is merely the four successful validated models; docking_eligible=false and eligible_states=0; BACE1 has only one successful seed; no model docking-ready",
            "coordinate_cif_count": 5,
            "validated_coordinate_cif_count": 4,
            "complete_but_unvalidated_coordinate_cif_count": 1,
            "preflight_memory_correction": "preflight load-only RssAnon is 12,228,868 kB = 11.66 GiB, not 12.2 GiB",
            "unobserved_terminal_ranges_enumerated_separately": True,
        },
        "reference_pins": {
            "native_contact_inventory": "analysis/bace-receptor-state-policy-run-2026-12-16/native_contact_inventory.json",
            "native_contact_inventory_sha256": REFERENCE_PINS["native_contact_inventory_sha256"],
            "7D2V_native_contact_report": "analysis/bace-verubecestat-redocking-run-2026-12-15/native-contact-reports/7D2V-native-contact-report.json",
            "7D2V_native_contact_report_sha256": REFERENCE_PINS["7D2V_native_contact_report_sha256"],
            "7D5B_native_contact_report": "analysis/bace-verubecestat-redocking-run-2026-12-15/native-contact-reports/7D5B-native-contact-report.json",
            "7D5B_native_contact_report_sha256": REFERENCE_PINS["7D5B_native_contact_report_sha256"],
        },
        "confidence_array_pins": {
            "successful": {
                sid: {
                    "external_path": confidence["successful_slots"][sid]["external_path"],
                    "bytes": confidence["successful_slots"][sid]["bytes"],
                    "sha256": confidence["successful_slots"][sid]["sha256"],
                }
                for sid in SUCCESS_SLOTS
            },
            "failed_partial": confidence["failed_partial_slots"],
            "note": confidence["note"],
        },
        "alignment_frame": (
            "Receptor chain-A C-alpha Kabsch superposition of predicted label_seq 1..N onto deposited observed "
            "chain-A C-alpha atoms using the deposited label_seq->auth_seq mapping and highest-occupancy then "
            "blank-before-alphabetical altloc selection; the transform is applied to the entire predicted complex "
            "before ligand, dyad and native-contact measurements. Primary ligand and native-contact metrics use "
            "optimal O11/O12 sulfone-oxygen mapping; same-name ligand RMSD and contact recovery are auxiliary only. "
            "Ligand-conformer leakage uses ligand-only Kabsch superposition with optimal O11/O12 mapping. "
            "Cross-seed comparisons apply a pairwise receptor C-alpha Kabsch superposition before ligand and loop "
            "RMSD; no deposited reference substitution is used."
        ),
        "claim_boundary": CLAIM_BOUNDARY,
    }


CLAIM_BOUNDARY = (
    "Four static ESMFold2 BACE structural hypotheses and four successful validated models only "
    "(external models_eligible=4 label is not docking eligibility; docking_eligible=false, eligible_states=0, "
    "BACE1 has one successful seed, no model is docking-ready); confidence is not accuracy; both 7D2V and 7D5B "
    "and same-ligand 66F BACE homologs including 5HU1 predate the September 2021 ESMFold2.1 training cutoff and "
    "are leakage-prone, not blind validation; predicted 66F conformer matching CCD Model/5HU1 and native rather "
    "than the input Computed conformer is leakage-exposed evidence, not independent generation; chemistry flags "
    "prove expected atom-name pairs under the inherited CCD graph only, not independently perceived connectivity "
    "or bond orders, with neutral CCD protomer and no protonation or tautomer claim; severe geometry remains a "
    "docking blocker; five coordinate CIFs exist (four contract-successful validated plus one complete-but-unvalidated "
    "technical-failure CIF); no affinity, dynamics, protonation, selectivity, experimental pose confirmation, docking, "
    "eligible receptor state, candidate promotion, iris efficacy, safety, reversibility, pharmacokinetics or "
    "clinical-readiness claim; all 19 Wave13 blockers and unresolved donor/modeling limitations remain; "
    "native redocking gates are not relaxed."
)


def build_historical() -> dict[str, Any]:
    blockers = load_strict(WAVE13 / "blockers.json")
    require(blockers["independent_structural_blocker_count"] == len(blockers["blockers"]) == 19,
            "Wave13 blocker count drift")
    return {
        "schema": "reversible-iris-color-change/bace-esmfold2-historical-preservation/1",
        "date": DATE,
        "base_commit": BASE_COMMIT,
        "branch": BRANCH,
        "wave11": tree_record(WAVE11),
        "wave12": tree_record(WAVE12),
        "wave13": tree_record(WAVE13),
        "wave14": tree_record(WAVE14),
        "expanded_donor_raw": tree_record(EXPANDED_RAW),
        "expanded_donor_run": tree_record(EXPANDED_RUN),
        "human_iris_raw": tree_record(HUMAN_RAW),
        "human_iris_run": tree_record(HUMAN_RUN),
        "wave13_receipt_sha256": sha(WAVE13 / "receipt.json"),
        "wave14_receipt_sha256": sha(WAVE14 / "receipt.json"),
        "expanded_donor_receipt_sha256": sha(EXPANDED_RUN / "receipt.json"),
        "human_iris_receipt_sha256": sha(HUMAN_RUN / "receipt.json"),
        "wave13_blocker_count": 19,
        "wave13_blockers_source": "analysis/bace-receptor-state-policy-run-2026-12-16/blockers.json",
        "wave13_blockers_sha256": sha(WAVE13 / "blockers.json"),
        "wave13_blocker_codes": [b["code"] for b in blockers["blockers"]],
        "all_19_wave13_blockers_unresolved": True,
        "wave13_blockers_resolved_by_esmfold2_count": 0,
        "unresolved_donor_modeling_limitations_retained": True,
        "native_redocking_gates_relaxed": False,
        "historical_artifacts_modified": False,
    }


def build_report(receipt: dict[str, Any], slots: dict[str, Any], validation: dict[str, Any]) -> str:
    models = validation["models"]
    rs = validation["ranges"]
    prov = receipt["source_provenance"]["source"]
    weights = receipt["source_provenance"]["weights"]
    ccd = receipt["source_provenance"]["ccd"]
    leak = receipt["training_leakage"]["ligand_conformer_leakage"]
    leak_ranges = rs["ligand_conformer_leakage_rmsd_angstrom"]
    dir_ranges = receipt["directional_iptm"]["ranges"]
    bonds_total_min = min(m["cctbx"]["restraint_outlier_details"]["classes"]["bonds"]["total_count"] for m in models.values())
    bonds_total_max = max(m["cctbx"]["restraint_outlier_details"]["classes"]["bonds"]["total_count"] for m in models.values())
    chiral_bace1 = models["7D2V_seed20261221"]["cctbx"]["chiral_denominators"]["num_chiral_centers"]
    chiral_bace2 = models["7D5B_seed20261219"]["cctbx"]["chiral_denominators"]["num_chiral_centers"]
    worst_bond = models["7D5B_seed20261221"]["cctbx"]["restraint_outlier_details"]["classes"]["bonds"]["worst"]
    worst_labels = [(f"{a['resname']}{a['resseq']}", a["atom"]) for a in worst_bond["atoms"]]
    if len(worst_labels) == 2 and worst_labels[0][0] == worst_labels[1][0]:
        worst_atoms = f"{worst_labels[0][0]} {worst_labels[0][1]}-{worst_labels[1][1]}"
    else:
        worst_atoms = " ".join(f"{res} {atom}" for res, atom in worst_labels)
    bace1_primary = models["7D2V_seed20261221"]["ligand_primary_optimal_sulfone"]["rmsd_angstrom"]
    bace1_aux = models["7D2V_seed20261221"]["ligand_same_frame_auxiliary_only"]["rmsd_angstrom"]
    bace2_19_primary = models["7D5B_seed20261219"]["ligand_primary_optimal_sulfone"]["rmsd_angstrom"]
    bace2_19_aux = models["7D5B_seed20261219"]["ligand_same_frame_auxiliary_only"]["rmsd_angstrom"]
    five_hu1_both = {
        "min": min(leak_ranges[ref]["min"] for ref in ("5HU1_A", "5HU1_B")),
        "max": max(leak_ranges[ref]["max"] for ref in ("5HU1_A", "5HU1_B")),
    }
    lig_bond_outlier_slots = [slot for slot in SUCCESS_SLOTS
                              if models[slot]["ligand_cctbx"]["bonds_over_4esd"] > 0]
    lig_combined_outlier_slots = [slot for slot in SUCCESS_SLOTS
                                  if any(models[slot]["cctbx"]["restraints_combined"][cls]["ligand_66F_outlier_count"] > 0
                                         for cls in ("bonds", "dihedrals", "planarities"))]
    lig_bond_devs = [models[slot]["ligand_cctbx"]["bond_length_max_abs_deviation_angstrom"]
                     for slot in lig_bond_outlier_slots]
    lig_dihedral_counts = [models[slot]["cctbx"]["restraints_combined"]["dihedrals"]["ligand_66F_outlier_count"]
                           for slot in SUCCESS_SLOTS]
    lig_planarity_counts = [models[slot]["cctbx"]["restraints_combined"]["planarities"]["ligand_66F_outlier_count"]
                            for slot in SUCCESS_SLOTS]
    unobs = receipt["unobserved_ranges"]
    def fmt_ranges(ranges: dict[str, Any]) -> str:
        return f"{ranges['min']:.3f}–{ranges['max']:.3f} A"
    terminal_text = []
    internal_text = []
    for pdb in ("7D2V", "7D5B"):
        b = unobs[pdb]
        term = "; ".join(
            f"{r['terminal']}-terminal {r['label_seq'][0]}–{r['label_seq'][1]} (auth {r['auth_seq'][0]}..{r['auth_seq'][1]}; {r['sequence']}, {r['length']} aa)"
            for r in b["terminal_ranges"]
        ) or "none"
        inter = "; ".join(
            f"{r['label_seq'][0]}–{r['label_seq'][1]} (auth {r['auth_seq'][0]}..{r['auth_seq'][1]}; {r['sequence']}, {r['length']} aa)"
            for r in b["internal_ranges"]
        ) or "none"
        terminal_text.append(f"{pdb}: {term}")
        internal_text.append(f"{pdb}: {inter}")
    lines = [
        "# ESMFold2 BACE1/BACE2 structural-hypothesis integration",
        "",
        f"**Status:** `{STATUS}`",
        "**Generated ESMFold2 structural hypotheses:** 4/6 planned slots; **successful validated models:** 4",
        "**Eligible receptor states:** 0; **docking eligible:** false; **docking runs:** 0; **candidate promotions:** 0",
        f"**Coordinate CIFs:** 5 total (4 contract-successful validated + 1 complete-but-unvalidated technical failure)",
        f"**Packet date:** {DATE}",
        "",
        "## Frozen result",
        "",
        "- 6 planned slots, 4 contract-successful validated coordinate outputs and 2 BACE1 wall timeouts (`wall_timeout`), with no retries and no OOM. Global model cap is 30; 6 slots were reserved/consumed and 24 global model slots remain.",
        "- Successes: BACE1 7D2V seed `20261221` (only one successful BACE1 seed); BACE2 7D5B seeds `20261219`, `20261220`, `20261221`. Failures: 7D2V seeds `20261219` (wall 1846.6 s) and `20261220` (wall 1804.0 s).",
        "- `models_eligible: 4` in the external report is merely the four successful validated models, not docking eligibility: set `successful_validated_models=4`, `docking_eligible=false`, `eligible_states=0`, `docking_ready_model_count=0`; no model is docking-ready and BACE1 has only one successful seed.",
        "- Five coordinate CIFs exist, not four: four contract-successful/validated prediction mmCIFs plus the 7D2V seed `20261220` failure CIF, which is complete, finite and full 416-residue/3267-atom protein inventory plus 28-atom 66F, but unvalidated because its confidence NPZ is truncated and output serialization timed out; it remains an ineligible technical failure.",
        "- Fixed reduced settings: CPU BF16, 1 loop, 20 diffusion steps, 1 sample, `lm_dropout=0.0`, official `EsmFold2Model` + `EsmFold2HFAdapter` + `ESMFold2InputBuilder`, CCD `66F`, no MSA beyond the default single query sequence.",
        "- Per-run limits: 1800 s wall; RssAnon <= 26 GiB and VmRSS <= 34 GiB polled every 0.25 s; RLIMIT_AS 64 GiB; total budget 10800 s. Successful-run walls span 1197.9–1648.5 s; peak RssAnon spans 15.92–16.38 GiB; peak VmRSS spans 26.76–27.14 GiB; zero OOM.",
        f"- Source `Biohub/esm` tag `{prov['tag']}` commit `{prov['commit']}`; weights `{weights['repository']}` revision `{weights['revision']}`; CCD `{ccd['repository']}` revision `{ccd['revision']}` `ccd.pkl` SHA-256 `{ccd['sha256']}`.",
        f"- External provisioning receipt SHA-256 `{receipt['external_pins']['provisioning_receipt_sha256']}`; external run receipt SHA-256 `{receipt['external_pins']['run_receipt_sha256']}`.",
        f"- Preflight memory correction: preflight load-only RssAnon is 12,228,868 kB = 11.66 GiB (not 12.2 GiB; correcting the contract note).",
        "",
        "## Inputs, alignment frames and unobserved ranges",
        "",
        "- 7D2V (BACE1) uses the exact deposited entity-1 chain-A sequence (416 aa, observed 379, auth offset -23), retaining receptor + one 66F and omitting IOD/GOL/waters; 7D5B (BACE2) uses the exact deposited entity-1 chain-A sequence (386 aa, observed 369, auth offset +12), retaining receptor + one 66F and omitting xaperone entity-2 chain B, CL/EDO/NA and waters.",
        f"- Unobserved terminal ranges (enumerated separately): {'; '.join(terminal_text)}. Unobserved internal ranges: {'; '.join(internal_text)}.",
        "- Ligand 66F has 28 heavy atoms, 30 heavy bonds, preserved topology and chirality, and isomeric InChIKey `YHYKUSGACIYRML-KRWDZBQOSA-N` in all 4/4 validated models.",
        f"- 66F itself has at least one CCTBX combined-restraint outlier in {len(lig_combined_outlier_slots)}/4 models: bond outliers in {len(lig_bond_outlier_slots)}/4 models with max absolute bond deviations {min(lig_bond_devs):.4f}–{max(lig_bond_devs):.4f} A, ligand dihedral outliers ({', '.join(str(x) for x in lig_dihedral_counts)}) and planarity outliers ({', '.join(str(x) for x in lig_planarity_counts)}); this contributes to the docking geometry block.",
        "- **Alignment frame:** receptor chain-A C-alpha Kabsch superposition of predicted label_seq 1..N onto deposited observed chain-A C-alpha atoms (highest occupancy, blank-before-alphabetical altloc), with the transform applied to the entire predicted complex before ligand, dyad and native-contact measurements. Primary ligand native/cross-seed RMSD, max deviations and native-contact recovery use optimal O11/O12 sulfone-oxygen mapping because O11/O12 are symmetry-equivalent on S5; same-name RMSD/contact counts are auxiliary only. Ligand-conformer leakage uses ligand-only Kabsch superposition with optimal O11/O12 mapping. Cross-seed comparisons use a pairwise receptor C-alpha Kabsch superposition before ligand and loop RMSD.",
        f"- **Training leakage:** both targets and same-ligand 66F BACE homologs including 5HU1 predate the September 2021 ESMFold2.1 training cutoff (7D2V/7D5B initially released 2021-03-31); they are leakage-prone and not blind validation. Predicted 66F ligand-only conformer matches CCD Model {leak_ranges['ccd_Model']['min']:.2f}–{leak_ranges['ccd_Model']['max']:.2f} A, 5HU1 both-chain conformer {five_hu1_both['min']:.2f}–{five_hu1_both['max']:.2f} A and own-target native {leak_ranges['own_native']['min']:.2f}–{leak_ranges['own_native']['max']:.2f} A, but the input Computed (ETKDGv3) conformer {leak_ranges['ccd_Computed']['min']:.2f}–{leak_ranges['ccd_Computed']['max']:.2f} A; this is leakage-exposed evidence, not independent generation.",
        "",
        "## Independent validation",
        "",
        "- Receptor sequence exact 4/4; protein heavy-atom inventory exact 4/4; ligand 66F topology/elements/chirality match 4/4; RDKit isomeric InChIKey match 4/4. Chemistry flags prove expected atom-name pairs under the inherited CCD/SDF graph only, not independently perceived connectivity or bond orders; 66F is the neutral CCD protomer and no protonation or tautomer claim is made.",
        f"- Primary ligand 66F native RMSD (optimal O11/O12): {fmt_ranges(rs['ligand_primary_optimal_sulfone_rmsd_angstrom'])}; same-name auxiliary RMSD: {fmt_ranges(rs['ligand_same_name_auxiliary_rmsd_angstrom'])}. Corrections: BACE1 seed20261221 {bace1_aux:.3f} -> {bace1_primary:.3f} A; BACE2 seed20261219 {bace2_19_aux:.3f} -> {bace2_19_primary:.3f} A.",
        f"- CCTBX Clashscore2 range {rs['clashscore2']['min']:.2f}–{rs['clashscore2']['max']:.2f} ({rs['clashscore2_clash_count']['min']:.0f}–{rs['clashscore2_clash_count']['max']:.0f} clashes); Rama favored {rs['rama_favored_percentage']['min']:.2f}–{rs['rama_favored_percentage']['max']:.2f}% ({rs['rama_outliers']['min']:.0f}–{rs['rama_outliers']['max']:.0f} outliers); rotamers favored {rs['rotamer_favored_percentage']['min']:.2f}–{rs['rotamer_favored_percentage']['max']:.2f}% ({rs['rotamer_outliers']['min']:.0f}–{rs['rotamer_outliers']['max']:.0f} outliers); CaBLAM {rs['cablam_outliers']['min']:.0f}–{rs['cablam_outliers']['max']:.0f} outliers.",
        f"- Combined restraints under the >4 sigma score criterion: bonds {rs['combined_restraint_bonds_outliers']['min']:.0f}–{rs['combined_restraint_bonds_outliers']['max']:.0f} of {bonds_total_min}–{bonds_total_max} ({rs['combined_restraint_bonds_outlier_percent']['min']:.1f}–{rs['combined_restraint_bonds_outlier_percent']['max']:.1f}%), angles {rs['combined_restraint_angles_outliers']['min']:.0f}–{rs['combined_restraint_angles_outliers']['max']:.0f} outliers. Worst bond outlier: BACE2 seed20261221 {worst_atoms} {worst_bond['model']:.3f} A vs {worst_bond['target']:.3f} A target ({worst_bond['score']:.2f} sigma). Actual chiral denominators: {chiral_bace1} BACE1 and {chiral_bace2} BACE2 chiral centers (0 outliers); Rama-Z whole range {rs['ramaz_whole']['min']:.2f} to {rs['ramaz_whole']['max']:.2f} (all |Rama-Z| < 2 good); Omegalyze 392/365 general and 23/20 proline peptide bonds with 1 cis-general + 3 cis-proline and 0 twisted per model. Severe geometry remains a docking blocker.",
        f"- Global receptor CA RMSD to deposited 7D2V/7D5B after explicit Kabsch alignment: {rs['global_ca_rmsd_angstrom']['min']:.2f}–{rs['global_ca_rmsd_angstrom']['max']:.2f} A; ligand primary max deviation {fmt_ranges(rs['ligand_primary_optimal_sulfone_max_deviation_angstrom'])} (auxiliary {fmt_ranges(rs['ligand_same_name_auxiliary_max_deviation_angstrom'])}).",
        f"- Catalytic dyad CG-CG and minimum carboxylate O-O distances are within 0.052 A of deposited geometry (max absolute difference {rs['dyad_max_abs_distance_difference_angstrom']['max']:.4f} A); required catalytic contacts recovered {rs['required_catalytic_contacts_recovered_total']}/{rs['required_catalytic_contacts_total']} (6/6 per model, 4.0 A cutoff); Wave13 native 4.5 A contact recovery primary {rs['native_4_5A_contact_recovery_fraction_primary']['min']:.3f}–{rs['native_4_5A_contact_recovery_fraction_primary']['max']:.3f} (same-name auxiliary {rs['native_4_5A_contact_recovery_fraction_same_name_auxiliary']['min']:.3f}–{rs['native_4_5A_contact_recovery_fraction_same_name_auxiliary']['max']:.3f}); BACE2 cross-seed CA RMSD {rs['BACE2_cross_seed_ca_rmsd_angstrom']['min']:.2f}–{rs['BACE2_cross_seed_ca_rmsd_angstrom']['max']:.2f} A, primary ligand RMSD {rs['BACE2_cross_seed_ligand_primary_rmsd_angstrom']['min']:.2f}–{rs['BACE2_cross_seed_ligand_primary_rmsd_angstrom']['max']:.2f} A and max deviation {rs['BACE2_cross_seed_ligand_primary_max_deviation_angstrom']['min']:.2f}–{rs['BACE2_cross_seed_ligand_primary_max_deviation_angstrom']['max']:.2f} A (same-name auxiliary RMSD {rs['BACE2_cross_seed_ligand_same_name_auxiliary_rmsd_angstrom']['min']:.2f}–{rs['BACE2_cross_seed_ligand_same_name_auxiliary_rmsd_angstrom']['max']:.2f} A).",
        "- Missing-loop predictions are descriptive only because no deposited loop coordinates exist; their spans and cross-seed RMSDs are reported in `model_validation.json`.",
        "",
        "## Confidence and claim boundaries",
        "",
        f"- Confidence is not accuracy: directional pair-chain ipTM ranges: pair_chains_iptm[0,1] {dir_ranges['pair_chains_iptm_0_1']['min']:.3f}–{dir_ranges['pair_chains_iptm_0_1']['max']:.3f}; pair_chains_iptm[1,0] {dir_ranges['pair_chains_iptm_1_0']['min']:.3f}–{dir_ranges['pair_chains_iptm_1_0']['max']:.3f} (chain 0=receptor, chain 1=ligand; scalar ipTM is the max off-diagonal entry [1,0]). Confidence values (pLDDT, pTM, ipTM, PAE) are model-derived scores only and are not accuracy. Static predictions are not affinity, dynamics, protonation, selectivity or experimental pose confirmation.",
        "- These are 4 generated structural hypotheses and 4 successful validated models, but ZERO eligible receptor states, ZERO docking runs and ZERO candidate promotions. All 19 Wave13 blockers and unresolved donor/modeling limitations remain unless specifically measured otherwise; native redocking gates are not relaxed.",
        "- No affinity, dynamics, protonation, tautomer, selectivity, docking, pose recovery, iris efficacy, safety, reversibility, pharmacokinetics, clinical-readiness, dose/regimen or human/animal-use claim is made.",
        "",
        "## Reproduce and verify",
        "",
        "- Raw evidence: `analysis/bace-esmfold2-hypotheses-raw-2026-12-17`; derived receipt/provenance/report: `analysis/bace-esmfold2-hypotheses-run-2026-12-17`.",
        "- Regenerate offline to a new or empty `--out-dir` (default no-clobber; `--force` must be explicit): `python -B analysis/run_bace_esmfold2_hypotheses.py --out-dir <new-root>`.",
        "- Verify: `python -B analysis/verify_bace_esmfold2_hypotheses.py --receipt-sha256 <literal receipt SHA-256> --json`; focused tests: `python -B -m unittest analysis.test_bace_esmfold2_hypotheses -v`.",
        "- Large confidence arrays remain external with individual SHA-256 pins in `source_provenance.json`; the raw packet preserves all five coordinate CIFs (four successful validated + 7D2V seed 20261220 complete-but-unvalidated failure), failed-slot logs and partial artifact hashes.",
    ]
    return "\n".join(lines) + "\n"


def derive(raw_dir: Path = RAW_DIR, repo_root: Path = REPO_ROOT) -> dict[str, Any]:
    raw_dir = raw_dir.resolve()
    repo_root = repo_root.resolve()
    external_receipts = load_strict(raw_dir / "provenance" / "external_receipts.json")
    contract = load_strict(raw_dir / "provenance" / "contract.json")
    provision = load_strict(raw_dir / "provenance" / "esmfold2-provisioning-receipt.json")
    targets = load_strict(raw_dir / "inputs" / "targets.json")
    confidence = load_strict(raw_dir / "provenance" / "confidence_arrays.json")
    runs_index = load_strict(raw_dir / "provenance" / "runs-index.json")
    failure_retention = load_strict(raw_dir / "provenance" / "failure_retention.json")
    cross_check_runs_index(raw_dir)
    conformer_doc = load_strict(raw_dir / "inputs" / "66F_conformer_references.json")
    preflight_raw = load_strict(raw_dir / "provenance" / "preflight-load-rss.json")
    require(external_receipts["provisioning_receipt"]["sha256"] == EXPECTED_PROVISION_RECEIPT_SHA256,
            "provisioning receipt SHA-256 drift")
    require(external_receipts["run_receipt"]["sha256"] == EXPECTED_RUN_RECEIPT_SHA256,
            "run receipt SHA-256 drift")
    require(sha(raw_dir / "provenance" / "esmfold2-provisioning-receipt.json") == EXPECTED_PROVISION_RECEIPT_SHA256,
            "preserved provisioning receipt SHA-256 drift")
    require(sha(raw_dir / "provenance" / "contract.json") == external_receipts["contract"]["sha256"],
            "contract SHA-256 drift")
    require(sha(raw_dir / "provenance" / "CONTRACT.md") == external_receipts["contract_md"]["sha256"],
            "CONTRACT.md SHA-256 drift")
    require(sha(raw_dir / "provenance" / "runs-index.json") == external_receipts["runs_index"]["sha256"],
            "runs-index SHA-256 drift")
    require(provision["source"]["commit"] == EXPECTED_SOURCE_COMMIT, "source commit drift")
    require(provision["model_artifacts"]["pinned_revision"] == EXPECTED_WEIGHTS_REVISION, "weights revision drift")
    require(provision["ccd_artifact"]["pinned_revision"] == EXPECTED_CCD_REVISION, "CCD revision drift")
    require(provision["ccd_artifact"]["files"][0]["actual_sha256"] == EXPECTED_CCD_SHA256, "CCD SHA-256 drift")
    for name, expected in contract["inputs"]["files"].items():
        path = raw_dir / "inputs" / name
        require(path.is_file() and sha(path) == expected, f"input SHA-256 drift: {name}")
    require(targets["schema"] == "bace-esmfold2-target-inputs/1", "targets schema drift")
    require(targets["targets"]["7D2V"]["input_sequence"] == targets["targets"]["7D2V"]["deposited_entity_sequence_one_letter"]
            and targets["targets"]["7D5B"]["input_sequence"] == targets["targets"]["7D5B"]["deposited_entity_sequence_one_letter"],
            "target sequence mismatch")
    require(conformer_doc["schema"] == "bace-esmfold2-66f-conformer-references/1"
            and conformer_doc["source_pins"]["ccd_pkl_sha256"] == EXPECTED_CCD_SHA256,
            "conformer reference provenance drift")
    five_hu1_path = repo_root / conformer_doc["source_pins"]["five_hu1_path"]
    require(sha(five_hu1_path) == conformer_doc["source_pins"]["five_hu1_sha256"], "5HU1 reference SHA-256 drift")
    native_inventory = load_strict(NATIVE_INVENTORY)
    require(sha(NATIVE_INVENTORY) == REFERENCE_PINS["native_contact_inventory_sha256"], "Wave13 native contact inventory drift")
    reports = {}
    for pdb in ("7D2V", "7D5B"):
        reports[pdb] = load_strict(WAVE12_REPORTS[pdb])
        require(sha(WAVE12_REPORTS[pdb]) == REFERENCE_PINS[f"{pdb}_native_contact_report_sha256"],
                f"Wave12 native contact report drift: {pdb}")
    unobserved = {pdb: unobserved_ranges_from_raw(raw_dir, pdb, targets["targets"][pdb]) for pdb in ("7D2V", "7D5B")}
    require(unobserved["7D2V"]["total_unobserved_residue_count"] == 37
            and len(unobserved["7D2V"]["terminal_ranges"]) == 2
            and unobserved["7D5B"]["total_unobserved_residue_count"] == 17
            and len(unobserved["7D5B"]["terminal_ranges"]) == 1,
            "unobserved terminal-range accounting drift")
    metrics = {}
    aligned_coords: dict[str, Any] = {}
    for slot in SUCCESS_SLOTS:
        pdb = slot.split("_")[0]
        m = recompute_model(raw_dir, targets, pdb, slot, native_inventory, reports)
        metrics[slot] = m
        pred_atoms = parse_atoms(raw_dir / "predictions" / slot / "prediction.cif")
        dep_atoms = parse_atoms(raw_dir / "inputs" / f"{pdb}.cif")
        dep_ca = deposited_ca_map(dep_atoms)
        pred_ca = {int(a["label_seq"]): a["xyz"] for a in pred_atoms
                   if a["group"] == "ATOM" and (a["chain"] == "A" or a["label_chain"] == "A")
                   and a["atom"] == "CA" and a["label_seq"]}
        common = sorted(set(pred_ca) & set(dep_ca))
        P = np.array([pred_ca[i] for i in common], dtype=float)
        Q = np.array([dep_ca[i] for i in common], dtype=float)
        R, t = kabsch(P, Q)
        aligned_coords[slot] = {i: pred_ca[i] @ R.T + t for i in pred_ca}
        lig_atoms = {a["atom"]: a["xyz"] @ R.T + t for a in pred_atoms
                     if a["group"] == "HETATM" and a["comp"] == "66F"}
        aligned_coords["lig_" + slot] = lig_atoms
        for loop in m["missing_loop_conformations"]:
            low, high = loop["label_seq"]
            coords = np.array([pred_ca[i] for i in range(low, high + 1) if i in pred_ca], dtype=float)
            aligned_coords[f"loop_{slot}_{loop['label_seq']}"] = (coords @ R.T + t).tolist()
    cross_seed = cross_seed_metrics(metrics, aligned_coords)
    failed_cif = failed_coordinate_cif_check(raw_dir, targets)
    require(failed_cif["all_coordinates_finite"] and failed_cif["sequence_exact_match"]
            and failed_cif["protein_atom_inventory_exact"] and failed_cif["ligand_atom_names_match_reference"]
            and failed_cif["ligand_elements_match_reference"] and failed_cif["ligand_chirality_matches_deposited"]
            and failed_cif["confidence_array_truncated"] and failed_cif["inference_stage_passed"]
            and failed_cif["output_serialization_timed_out"],
            "failed-slot complete-but-unvalidated CIF checks drift")
    directional = directional_iptm_summary(confidence)
    preflight_kib = int(preflight_raw["after_load"]["RssAnon"].split()[0])
    require(preflight_kib == 12228868, "preflight RssAnon drift")
    preflight = {
        "source": "provenance/preflight-load-rss.json",
        "after_load_rss_anon_kib": preflight_kib,
        "after_load_rss_anon_bytes": preflight_kib * 1024,
        "after_load_rss_anon_gib": preflight_kib / 1024.0 / 1024.0,
        "contract_rounded_note": "12.2 GiB",
        "corrected_statement": f"{preflight_kib:,} kB = {preflight_kib / 1024.0 / 1024.0:.2f} GiB (not 12.2 GiB)",
    }
    ranges = range_summary(metrics, cross_seed, directional, failed_cif)
    require(all(m["sequence_exact_match"] and m["protein_atom_inventory_exact"]
                and m["ligand_atom_names_match_reference"] and m["ligand_elements_match_reference"]
                and m["ligand_chirality"]["matches_deposited"]
                and m["ligand_rdkit"]["isomeric_inchikey_matches_expected"]
                for m in metrics.values()), "identity validation failure")
    require(all(m["required_catalytic_contacts"]["total"] == 6 and m["required_catalytic_contacts"]["recovered"] == 6
                for m in metrics.values()), "catalytic contact recovery drift")
    require(all(m["pocket_plausibility"]["predicted_receptor_ligand_clash_pairs_lt_2_2A"] == 0
                for m in metrics.values()), "pocket clash drift")
    ccd_model = {n: np.array(xyz, dtype=float) for n, xyz in conformer_doc["ccd_conformers"]["Model"]["atoms"].items()}
    ccd_computed = {n: np.array(xyz, dtype=float) for n, xyz in conformer_doc["ccd_conformers"]["Computed"]["atoms"].items()}
    ccd_ideal = {n: np.array(xyz, dtype=float) for n, xyz in conformer_doc["ccd_conformers"]["Ideal"]["atoms"].items()}
    five_a = {n: np.array(xyz, dtype=float) for n, xyz in conformer_doc["five_hu1_chains"]["A"]["atoms"].items()}
    five_b = {n: np.array(xyz, dtype=float) for n, xyz in conformer_doc["five_hu1_chains"]["B"]["atoms"].items()}
    ref_native = {pdb: {a["atom"]: np.array(a["xyz"], dtype=float)
                        for a in load_strict(raw_dir / "inputs" / f"{pdb}_66F_reference.json")["atoms"]}
                  for pdb in ("7D2V", "7D5B")}
    conformer_checks = {
        "ccd_model_vs_5hu1_chain_a_rmsd_angstrom": ligand_only_kabsch_compare(ccd_model, five_a)["rmsd_angstrom"],
        "ccd_model_vs_native_7d2v_rmsd_angstrom": ligand_only_kabsch_compare(ccd_model, ref_native["7D2V"])["rmsd_angstrom"],
        "ccd_model_vs_native_7d5b_rmsd_angstrom": ligand_only_kabsch_compare(ccd_model, ref_native["7D5B"])["rmsd_angstrom"],
        "ccd_computed_vs_native_7d2v_rmsd_angstrom": ligand_only_kabsch_compare(ccd_computed, ref_native["7D2V"])["rmsd_angstrom"],
        "ccd_computed_vs_native_7d5b_rmsd_angstrom": ligand_only_kabsch_compare(ccd_computed, ref_native["7D5B"])["rmsd_angstrom"],
        "ccd_computed_vs_5hu1_chain_a_rmsd_angstrom": ligand_only_kabsch_compare(ccd_computed, five_a)["rmsd_angstrom"],
        "ccd_computed_vs_5hu1_chain_b_rmsd_angstrom": ligand_only_kabsch_compare(ccd_computed, five_b)["rmsd_angstrom"],
        "ccd_ideal_vs_native_7d2v_rmsd_angstrom": ligand_only_kabsch_compare(ccd_ideal, ref_native["7D2V"])["rmsd_angstrom"],
    }
    require(conformer_checks["ccd_model_vs_5hu1_chain_a_rmsd_angstrom"] < 1e-6,
            "CCD Model does not match 5HU1 chain A")
    require(0.05 < ranges["ligand_conformer_leakage_rmsd_angstrom"]["ccd_Model"]["max"] < 0.25
            and 1.9 < ranges["ligand_conformer_leakage_rmsd_angstrom"]["ccd_Computed"]["min"]
            and ranges["ligand_conformer_leakage_rmsd_angstrom"]["ccd_Computed"]["max"] < 2.2,
            "ligand conformer leakage range drift")
    slots_doc = build_slot_inventory(raw_dir, metrics, failed_cif)
    provenance_doc = build_provenance(raw_dir, targets, contract, provision, external_receipts, confidence,
                                      metrics, unobserved, directional, preflight, conformer_checks)
    historical_doc = build_historical()
    chemistry_caveat = provenance_doc["chemistry_caveat"]
    validation_doc = {
        "schema": "reversible-iris-color-change/bace-esmfold2-model-validation/2",
        "alignment_frame": provenance_doc["alignment_frame"],
        "confidence_interpretation": "pLDDT, pTM, ipTM and PAE are model-derived scores, not accuracy.",
        "models": metrics,
        "cross_seed": cross_seed,
        "ranges": ranges,
        "ligand_primary_symmetry": provenance_doc["ligand_primary_symmetry"],
        "ligand_conformer_leakage": provenance_doc["training_leakage"]["ligand_conformer_leakage"],
        "chemistry_caveat": chemistry_caveat,
        "directional_iptm": directional,
        "unobserved_ranges": unobserved,
        "unvalidated_failed_slot_coordinate_cif": failed_cif,
        "preflight": preflight,
        "claim_boundaries": {
            "confidence_is_not_accuracy": True,
            "leakage_prone_not_blind_validation": True,
            "same_ligand_66F_homolog_leakage_prone": True,
            "ligand_conformer_leakage_exposed": True,
            "static_structural_hypotheses_only": True,
            "no_affinity_claim": True,
            "no_dynamics_claim": True,
            "no_protonation_claim": True,
            "no_tautomer_claim": True,
            "no_selectivity_claim": True,
            "no_experimental_pose_confirmation": True,
            "zero_eligible_receptor_states": True,
            "docking_eligible": False,
            "eligible_states": 0,
            "zero_docking_runs": True,
            "zero_candidate_promotions": True,
            "all_19_wave13_blockers_unresolved": True,
            "native_redocking_gates_relaxed": False,
            "severe_geometry_remains_docking_blocker": True,
            "chemistry_flags_inherited_ccd_graph_only": True,
            "successful_validated_models": 4,
            "coordinate_cif_count": 5,
        },
    }
    independent = load_strict(raw_dir / "provenance" / "independent_revalidation.json")
    require(independent["schema"] == "bace-esmfold2-independent-revalidation/2"
            and set(independent["coordinate_and_rdkit_recomputed"]) == set(SUCCESS_SLOTS),
            "independent revalidation schema/slot drift")
    for slot in SUCCESS_SLOTS:
        ind = independent["coordinate_and_rdkit_recomputed"][slot]
        m = metrics[slot]
        require(abs(ind["global_ca_rmsd_angstrom"] - m["gross_fold"]["global_ca_rmsd_angstrom"]) < 1e-9,
                f"independent CA RMSD mismatch: {slot}")
        require(abs(ind["ligand_primary_optimal_sulfone"]["rmsd_angstrom"]
                    - m["ligand_primary_optimal_sulfone"]["rmsd_angstrom"]) < 1e-9
                and abs(ind["ligand_primary_optimal_sulfone"]["max_deviation_angstrom"]
                        - m["ligand_primary_optimal_sulfone"]["max_deviation_angstrom"]) < 1e-9
                and ind["ligand_primary_optimal_sulfone"]["swap_O11_O12"]
                    == m["ligand_primary_optimal_sulfone"]["swap_O11_O12"],
                f"independent primary ligand metric mismatch: {slot}")
        require(abs(ind["ligand_same_frame_auxiliary_only"]["rmsd_angstrom"]
                    - m["ligand_same_frame_auxiliary_only"]["rmsd_angstrom"]) < 1e-9,
                f"independent auxiliary ligand RMSD mismatch: {slot}")
        for state, value in m["native_contact_recovery"].items():
            target_value = ind["native_contact_recovery_primary"][state]
            require(target_value["recovered_primary_optimal"] == value["recovered_count"]
                    and abs(target_value["recovered_fraction_primary"] - value["recovered_fraction"]) < 1e-12,
                    f"independent primary contact recovery mismatch: {slot} {state}")
        for ref, value in m["ligand_conformer_leakage"].items():
            target_value = ind["ligand_conformer_leakage"][ref]
            require(abs(target_value["rmsd_angstrom"] - value["rmsd_angstrom"]) < 1e-9
                    and target_value["swap_O11_O12"] == value["swap_O11_O12"],
                    f"independent conformer leakage mismatch: {slot} {ref}")
        require(ind["rdkit"]["isomeric_inchikey"] == EXPECTED_ISOMERIC_INCHIKEY,
                f"independent RDKit key mismatch: {slot}")
        require(independent["cctbx_recomputed"][slot]["clashscore2"]["summary_results"][""]["clashscore"]
                == m["cctbx"]["clashscore2"]["clashscore"], f"independent clashscore mismatch: {slot}")
        detail = independent["cctbx_details"][slot]
        require(detail["bonds"]["outlier_count"] == m["cctbx"]["restraint_outlier_details"]["classes"]["bonds"]["outlier_count"]
                and detail["bonds"]["worst"]["score"] == m["cctbx"]["restraint_outlier_details"]["classes"]["bonds"]["worst"]["score"],
                f"independent bond outlier details mismatch: {slot}")
    for pdb in ("7D2V", "7D5B"):
        for ind_pair, got_pair in zip(independent["cross_seed"][pdb]["pairwise"], cross_seed[pdb]["pairwise"]):
            require(ind_pair["seed_a"] == got_pair["seed_a"] and ind_pair["seed_b"] == got_pair["seed_b"]
                    and abs(ind_pair["ligand_primary_optimal_sulfone_rmsd"] - got_pair["ligand_primary_optimal_sulfone_rmsd"]) < 1e-9
                    and abs(ind_pair["ligand_primary_optimal_sulfone_max_deviation"] - got_pair["ligand_primary_optimal_sulfone_max_deviation"]) < 1e-9
                    and ind_pair["swap_O11_O12"] == got_pair["swap_O11_O12"],
                    f"independent cross-seed mismatch: {pdb}")
    failed_ind = independent["unvalidated_failed_slot_coordinate_cif"]
    require(failed_ind["coordinate_cif_sha256"] == failed_cif["coordinate_cif_sha256"]
            and failed_ind["all_coordinates_finite"] == failed_cif["all_coordinates_finite"]
            and failed_ind["protein_atom_inventory_exact"] == failed_cif["protein_atom_inventory_exact"]
            and failed_ind["sequence_exact_match"] == failed_cif["sequence_exact_match"]
            and failed_ind["confidence_array_truncated"] is True,
            "independent failed-slot CIF mismatch")
    for pdb in ("7D2V", "7D5B"):
        require(independent["unobserved_ranges"][pdb]["terminal_ranges"] == unobserved[pdb]["terminal_ranges"]
                and independent["unobserved_ranges"][pdb]["internal_ranges"] == unobserved[pdb]["internal_ranges"],
                f"independent unobserved ranges mismatch: {pdb}")
    require(independent["preflight"]["after_load_rss_anon_kib"] == preflight_kib
            and abs(independent["preflight"]["after_load_rss_anon_gib"] - preflight["after_load_rss_anon_gib"]) < 1e-12,
            "independent preflight mismatch")
    raw_artifacts = {}
    for path in sorted(p for p in raw_dir.rglob("*") if p.is_file()):
        raw_artifacts[path.relative_to(raw_dir).as_posix()] = meta(path)
    bond_ranges = {
        "outlier_count": ranges["combined_restraint_bonds_outliers"],
        "total_count": {str(k): v for k, v in ranges["combined_restraint_bonds_totals"].items()},
        "outlier_percent": ranges["combined_restraint_bonds_outlier_percent"],
        "criterion": "CCTBX combined-restraints score > 4 sigma (minimum reported score > 4.0)",
        "worst": {slot: metrics[slot]["cctbx"]["restraint_outlier_details"]["classes"]["bonds"]["worst"]
                  for slot in SUCCESS_SLOTS},
    }
    receipt = {
        "schema": "reversible-iris-color-change/bace-esmfold2-hypotheses-receipt/2",
        "packet": PACKET,
        "date": DATE,
        "base_commit": BASE_COMMIT,
        "branch": BRANCH,
        "status": STATUS,
        "external_run_root": EXTERNAL_ROOT,
        "external_provision_root": EXTERNAL_PROVISION_ROOT,
        "external_pins": {
            "contract_sha256": external_receipts["contract"]["sha256"],
            "contract_md_sha256": external_receipts["contract_md"]["sha256"],
            "provisioning_receipt_sha256": external_receipts["provisioning_receipt"]["sha256"],
            "provisioning_receipt_md_sha256": external_receipts["provisioning_receipt_md"]["sha256"],
            "run_receipt_sha256": external_receipts["run_receipt"]["sha256"],
            "run_report_sha256": external_receipts["run_report"]["sha256"],
            "source_repository": provision["source"]["repository"],
            "source_tag": provision["source"]["tag"],
            "source_commit": provision["source"]["commit"],
            "weights_repository": provision["model_artifacts"]["repository"],
            "weights_revision": provision["model_artifacts"]["pinned_revision"],
            "ccd_repository": provision["ccd_artifact"]["repository"],
            "ccd_revision": provision["ccd_artifact"]["pinned_revision"],
            "ccd_sha256": provision["ccd_artifact"]["files"][0]["actual_sha256"],
        },
        "settings": contract["fixed_inference_settings"],
        "resource_limits": contract["resource_limits"],
        "seeds": [20261219, 20261220, 20261221],
        "global_model_cap": 30,
        "slots_reserved_or_consumed": 6,
        "remaining_global_cap": 24,
        "planned_model_slots": 6,
        "successful_model_count": 4,
        "successful_validated_models": 4,
        "models_eligible_external_label": 4,
        "models_eligible_meaning": "external models_eligible=4 is merely the four successful validated models; not docking eligibility",
        "docking_eligible": False,
        "eligible_states": 0,
        "docking_ready_model_count": 0,
        "BACE1_successful_seed_count": 1,
        "BACE2_successful_seed_count": 3,
        "coordinate_cif_count": 5,
        "contract_successful_coordinate_cif_count": 4,
        "validated_coordinate_cif_count": 4,
        "complete_but_unvalidated_coordinate_cif_count": 1,
        "unvalidated_failed_slot_coordinate_cif": failed_cif,
        "technical_failed_attempt_count": 2,
        "not_attempted_count": 0,
        "no_oom": True,
        "oom_count": 0,
        "retry_count": 0,
        "retries_allowed": False,
        "attempts_per_slot": 1,
        "generated_hypothesis_count": 4,
        "eligible_receptor_state_count": 0,
        "docking_run_count": 0,
        "candidate_promotion_count": 0,
        "candidate_promotion_allowed": False,
        "docking_executed": False,
        "native_redocking_gates_relaxed": False,
        "wave13_independent_structural_blocker_count": 19,
        "wave13_blockers_resolved_count": 0,
        "all_19_wave13_blockers_unresolved": True,
        "unresolved_donor_modeling_limitations_retained": True,
        "target_inputs": provenance_doc["targets"],
        "unobserved_ranges": unobserved,
        "training_leakage": provenance_doc["training_leakage"],
        "ligand_primary_symmetry": provenance_doc["ligand_primary_symmetry"],
        "ligand_conformer_leakage_ranges": ranges["ligand_conformer_leakage_rmsd_angstrom"],
        "chemistry_caveat": chemistry_caveat,
        "bond_outlier_summary": bond_ranges,
        "directional_iptm": directional,
        "preflight": preflight,
        "reporting_corrections": provenance_doc["reporting_corrections"],
        "alignment_frame": provenance_doc["alignment_frame"],
        "confidence_interpretation": "pLDDT, pTM, ipTM and PAE are model-derived scores, not accuracy; directional pair_chains_iptm[0,1] and [1,0] are reported separately.",
        "slots": slots_doc["slots"],
        "failure_retention": {
            "failed_slots": slots_doc["failed_slots"],
            "policy": failure_retention["policy"],
        },
        "ranges": ranges,
        "cross_seed": cross_seed,
        "claim_flags": {
            "esmfold2_structural_hypotheses_generated": True,
            "generated_hypothesis_count": 4,
            "planned_model_slot_count": 6,
            "successful_model_count": 4,
            "successful_validated_models": 4,
            "models_eligible_external_label": 4,
            "technical_failed_attempt_count": 2,
            "not_attempted_count": 0,
            "no_oom": True,
            "retries_performed": 0,
            "eligible_receptor_state_count": 0,
            "eligible_states": 0,
            "docking_eligible": False,
            "docking_ready_model_count": 0,
            "docking_run_count": 0,
            "candidate_promotion_count": 0,
            "candidate_promotion_allowed": False,
            "docking_executed": False,
            "native_redocking_gates_relaxed": False,
            "all_19_wave13_blockers_unresolved": True,
            "unresolved_donor_modeling_limitations_retained": True,
            "coordinate_cif_count": 5,
            "complete_but_unvalidated_coordinate_cif_count": 1,
            "confidence_is_not_accuracy": True,
            "static_structural_hypotheses_only": True,
            "no_affinity_claim": True,
            "no_dynamics_claim": True,
            "no_protonation_claim": True,
            "no_tautomer_claim": True,
            "no_selectivity_claim": True,
            "no_experimental_pose_confirmation": True,
            "o11_o12_primary_mapping": True,
            "same_name_ligand_auxiliary_only": True,
            "ligand_conformer_leakage_exposed": True,
            "chemistry_flags_inherited_ccd_graph_only": True,
            "neutral_ccd_protomer_only": True,
            "severe_geometry_remains_docking_blocker": True,
            "leakage_prone_not_blind_validation": True,
            "same_ligand_66f_homolog_leakage_prone": True,
            "blind_validation": False,
            "affinity": False,
            "dynamics": False,
            "protonation": False,
            "protonation_claim": False,
            "tautomer_claim": False,
            "selectivity": False,
            "experimental_pose_confirmation": False,
            "iris_efficacy": False,
            "safety": False,
            "reversibility": False,
            "pharmacokinetics": False,
            "clinical_readiness": False,
            "dose_or_regimen": False,
            "human_or_animal_use_recommendation": False,
        },
        "claim_boundary": CLAIM_BOUNDARY,
        "unified_wave_accounting": {
            "additive_esmfold2_hypotheses_receipt": True,
            "included_in_unified_numerical_wave_count": False,
            "existing_unified_counts_expected": {"runs": 14, "outputs": 85, "tracked_input_pins": 21},
            "unified_wave_receipt_counts_modified": False,
            "wave13_wave14_receipts_modified": False,
            "expanded_donor_and_human_iris_packets_modified": False,
        },
        "historical_preservation": {
            "wave11": historical_doc["wave11"],
            "wave12": historical_doc["wave12"],
            "wave13": historical_doc["wave13"],
            "wave14": historical_doc["wave14"],
            "expanded_donor_raw": historical_doc["expanded_donor_raw"],
            "expanded_donor_run": historical_doc["expanded_donor_run"],
            "human_iris_raw": historical_doc["human_iris_raw"],
            "human_iris_run": historical_doc["human_iris_run"],
        },
        "raw_tree": tree_record(raw_dir),
        "raw_artifacts": raw_artifacts,
        "analysis_sources": {relative: sha(repo_root / relative) for relative in SOURCE_SCRIPTS},
        "expected_file_inventory": sorted(RUN_FILES),
        "outputs": {},
    }
    return {
        "receipt": receipt,
        "docs": {
            "BACE_ESMFOLD2_HYPOTHESES.md": build_report(
                {**receipt, "source_provenance": provenance_doc}, slots_doc, validation_doc),
            "source_provenance.json": provenance_doc,
            "slot_inventory.json": slots_doc,
            "model_validation.json": validation_doc,
            "historical_preservation.json": historical_doc,
            "independent_revalidation.json": independent,
        },
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-dir", type=Path, default=RAW_DIR)
    parser.add_argument("--out-dir", type=Path, default=OUT_DIR)
    parser.add_argument("--repo-root", type=Path, default=REPO_ROOT)
    parser.add_argument("--force", action="store_true", help="allow overwriting a non-empty output root")
    args = parser.parse_args(argv)
    out = args.out_dir.resolve()
    if out.exists() and any(out.iterdir()) and not args.force:
        raise FileExistsError(f"output root is not empty (no-clobber; use --out-dir <new-root> or --force): {out}")
    out.mkdir(parents=True, exist_ok=True)
    derived = derive(args.raw_dir, args.repo_root)
    receipt = derived["receipt"]
    outputs = {}
    for relative, payload in derived["docs"].items():
        path = out / relative
        if isinstance(payload, str):
            path.write_text(payload, encoding="utf-8")
        else:
            write_json(path, payload)
        outputs[relative] = {"bytes": path.stat().st_size, "sha256": sha(path)}
    receipt["outputs"] = outputs
    write_json(out / "receipt.json", receipt)
    print(json.dumps({
        "status": STATUS,
        "receipt": str(out / "receipt.json"),
        "receipt_sha256": sha(out / "receipt.json"),
        "outputs": len(outputs),
    }, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
