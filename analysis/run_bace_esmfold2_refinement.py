#!/usr/bin/env python3
"""Build the additive Wave 16 bounded ESMFold2-to-PyRosetta 66F refinement dossier.

Reads immutable compact raw evidence under
`analysis/bace-esmfold2-refinement-raw-2026-12-17`, deterministically
recomputes coordinate-derived displacement, atom-origin, deposited-reference,
ligand, loop, dyad, contact and pocket metrics, checks all 15 paired CCTBX
validation categories, and writes receipt, provenance, inventory, paired
validation, atom-origin ledger, historical preservation, failure retention and
report files under `analysis/bace-esmfold2-refinement-run-2026-12-17`.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import shlex
import shutil
from pathlib import Path
from typing import Any

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = REPO_ROOT / "analysis" / "bace-esmfold2-refinement-raw-2026-12-17"
OUT_DIR = REPO_ROOT / "analysis" / "bace-esmfold2-refinement-run-2026-12-17"
WAVE15_RAW = REPO_ROOT / "analysis" / "bace-esmfold2-hypotheses-raw-2026-12-17"
WAVE11 = REPO_ROOT / "analysis" / "bace-pair-readiness-run-2026-12-15"
WAVE12 = REPO_ROOT / "analysis" / "bace-verubecestat-redocking-run-2026-12-15"
WAVE13 = REPO_ROOT / "analysis" / "bace-receptor-state-policy-run-2026-12-16"
WAVE14 = REPO_ROOT / "analysis" / "bace-template-feasibility-run-2026-12-16"
EXPANDED_RAW = REPO_ROOT / "analysis" / "bace-expanded-donor-raw-2026-12-16"
EXPANDED_RUN = REPO_ROOT / "analysis" / "bace-expanded-donor-run-2026-12-16"
HUMAN_RAW = REPO_ROOT / "analysis" / "bace-human-iris-expression-raw-2026-12-17"
HUMAN_RUN = REPO_ROOT / "analysis" / "bace-human-iris-expression-run-2026-12-17"
WAVE15_RUN = REPO_ROOT / "analysis" / "bace-esmfold2-hypotheses-run-2026-12-17"
WAVE13_BLOCKERS = WAVE13 / "blockers.json"
NATIVE_INVENTORY = WAVE13 / "native_contact_inventory.json"
WAVE12_REPORTS = {pdb: WAVE12 / "native-contact-reports" / f"{pdb}-native-contact-report.json" for pdb in ("7D2V", "7D5B")}

BASE_COMMIT = "91c6232f70b73dff0900518728f50de70a11be9a"
BRANCH = "wave16-esmfold2-refinement-2026-12-17"
PACKET = "bace-esmfold2-refinement-2026-12-17"
DATE = "2026-12-17"
STATUS = "BOUNDED_REFINEMENT_GEOMETRY_ONLY_NO_ELIGIBLE_STATES"
EXTERNAL_ROOT = "/tmp/bace-esmfold2-refinement-run-2026-12-17"
EXPECTED_ISOMERIC_INCHIKEY = "YHYKUSGACIYRML-KRWDZBQOSA-N"
SLOTS = [
    ("7D2V_seed20261221", "7D2V", "BACE1", 20261221, "b8bdf68abac70379d2b905fc4b5df0ca0718478c246c16126bc071a7c10644a3", 282103),
    ("7D5B_seed20261219", "7D5B", "BACE2", 20261219, "29ce77edc0fd34ee870c89b088b43e7ba9665d0471453c390a70e1b8facfcfad", 256597),
    ("7D5B_seed20261220", "7D5B", "BACE2", 20261220, "b4a58c3a0fa6c9dab69eef4c1ceb5f0a0588a4079ea8b9674f99d4e5573c238c", 256597),
    ("7D5B_seed20261221", "7D5B", "BACE2", 20261221, "8294656072da2ada3b3535fadacdf944d9b7729b66c0d9eb6bb7a902c415b939", 256597),
]
EXPECTED_UNRESOLVED = {
    "7D2V": [
        {"auth_range": [157, 168], "label_range": [180, 191], "sequence": "AGFPLNQSEVLA"},
    ],
    "7D5B": [
        {"auth_range": [176, 182], "label_range": [164, 170], "sequence": "PVAGSGT"},
        {"auth_range": [286, 287], "label_range": [274, 275], "sequence": "SE"},
        {"auth_range": [323, 329], "label_range": [311, 317], "sequence": "MGAGLNY"},
        {"auth_range": [398, 398], "label_range": [386, 386], "sequence": "A", "terminal": True},
    ],
}
EXPECTED_TERMINAL_TAILS = {
    "7D2V": [
        {"auth_range": [-22, -6], "label_range": [1, 17], "sequence": "GSHMLPRETDEEPEEPG",
         "tighter_unresolved_restraint_applied": False, "only_global_backbone_restraint_applied": True},
        {"auth_range": [386, 393], "label_range": [409, 416], "sequence": "IPQTDEST",
         "tighter_unresolved_restraint_applied": False, "only_global_backbone_restraint_applied": True},
    ],
    "7D5B": [],
}
EXPECTED_DISULFIDES = {
    "7D2V": [[178, 382], [240, 405], [292, 342]],
    "7D5B": [[159, 359], [218, 383], [270, 319]],
}
EXPECTED_PROTEIN_HEAVY = {"7D2V": 3267, "7D5B": 2968}
EXPECTED_PROTEIN_RESIDUES = {"7D2V": 416, "7D5B": 386}
EXPECTED_LIGAND_HEAVY = [
    "C1", "C2", "C3", "C4", "S5", "N6", "C7", "N8", "N9", "C10", "O11", "O12",
    "C13", "C14", "C15", "C16", "C17", "F18", "N19", "C20", "C21", "C22", "N23",
    "C24", "C25", "C26", "O27", "F28",
]
EXPECTED_LIGAND_ELEMENTS = {
    "C1": "C", "C2": "C", "C3": "C", "C4": "C", "S5": "S", "N6": "N", "C7": "C",
    "N8": "N", "N9": "N", "C10": "C", "O11": "O", "O12": "O", "C13": "C", "C14": "C",
    "C15": "C", "C16": "C", "C17": "C", "F18": "F", "N19": "N", "C20": "C", "C21": "C",
    "C22": "C", "N23": "N", "C24": "C", "C25": "C", "C26": "C", "O27": "O", "F28": "F",
}
CATEGORIES = [
    "topology", "continuity", "closure", "anchors", "bonds", "angles", "chirality",
    "cis_trans_omega", "ramachandran", "rotamer", "cbeta", "all_atom_clashes",
    "ligand", "water", "observed_predicted_displacement",
]
RUN_FILES = [
    "BACE_ESMFOLD2_REFINEMENT.md",
    "source_provenance.json",
    "slot_inventory.json",
    "paired_validation.json",
    "atom_origin_ledger.json",
    "historical_preservation.json",
    "failure_retention.json",
]
SOURCE_SCRIPTS = [
    "analysis/run_bace_esmfold2_refinement.py",
    "analysis/verify_bace_esmfold2_refinement.py",
    "analysis/test_bace_esmfold2_refinement.py",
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
UNCHANGED_GATES = {
    "same_frame_symmetry_aware_exact_mapped_native_heavy_atom_RMSD_max_angstrom": 2.0,
    "alignment_allowed": False,
    "reference_substitution_allowed": False,
    "seed_relaxation_allowed": False,
    "every_seed": [20261215, 20261216, 20261217, 20261218],
    "all_required_native_catalytic_contacts_both_targets": True,
    "affinity_score_is_pose_validation": False,
    "synthetic_criterion_owner_approved": False,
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
    files = sorted(p for p in root.rglob("*") if p.is_file())
    tree = "".join(f"{p.relative_to(root).as_posix()}\0{sha(p)}\n" for p in files)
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
    return json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=pairs_no_duplicates, parse_constant=no_constant)


def load_jsonl_strict(path: Path) -> list[Any]:
    lines = path.read_text(encoding="utf-8").splitlines()
    require(len(lines) > 0, f"empty JSONL: {path}")
    out = []
    for line_no, line in enumerate(lines, 1):
        require(line.strip() != "", f"blank line in JSONL {path}:{line_no}")
        out.append(json.loads(line, object_pairs_hook=pairs_no_duplicates, parse_constant=no_constant))
    return out


def validate_restraint_line(obj: Any, path: Path) -> None:
    require(isinstance(obj, dict), f"restraint JSONL line is not an object: {path}")
    require({"restraint_class", "summary_results", "flat_results"} <= set(obj),
            f"restraint JSONL line missing required schema fields: {path}")
    require(isinstance(obj["restraint_class"], str) and obj["restraint_class"], f"invalid restraint_class: {path}")
    require(isinstance(obj["summary_results"], dict) and "" in obj["summary_results"]
            and isinstance(obj["summary_results"][""], dict)
            and {"num_outliers", "num_total"} <= set(obj["summary_results"][""]),
            f"invalid summary_results schema: {path}")
    require(isinstance(obj["flat_results"], list), f"flat_results is not a list: {path}")
    for fr in obj["flat_results"]:
        require(isinstance(fr, dict) and isinstance(fr.get("atoms_info"), list),
                f"flat_results entry missing atoms_info list: {path}")


def parse_mp_geo_counts(path: Path, summary_total: int) -> dict[str, int]:
    lines = [line for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
    bonds = angles = other = 0
    for line in lines:
        parts = line.split(":")
        atom_part = parts[6] if len(parts) > 6 else ""
        if "--" in atom_part:
            bonds += 1
        elif "-" in atom_part:
            angles += 1
        else:
            other += 1
    require(len(lines) == summary_total, f"mp_geo line count drift: {path}")
    require(other == 0, f"mp_geo line class could not be split: {path}")
    return {"bond": bonds, "angle": angles, "other": other, "combined": len(lines)}


def range_drift_stats(entries: list[dict[str, Any]], label_range: list[int], auth_range: list[int],
                      sequence: str) -> dict[str, Any]:
    lo, hi = label_range
    atoms = [e for e in entries if e["group"] == "ATOM" and e["chain"] == "A" and lo <= int(e["label_seq"]) <= hi]
    all_d = [float(e["displacement_angstrom"]) for e in atoms]
    bb_d = [float(e["displacement_angstrom"]) for e in atoms if e["atom"] in ("N", "CA", "C", "O")]
    sc_d = [float(e["displacement_angstrom"]) for e in atoms if e["atom"] not in ("N", "CA", "C", "O")]
    return {
        "auth_range": auth_range, "label_range": label_range, "sequence": sequence,
        "atom_count": len(atoms),
        "mean_angstrom": float(np.mean(all_d)) if all_d else None,
        "max_angstrom": float(np.max(all_d)) if all_d else None,
        "all_atom_mean_angstrom": float(np.mean(all_d)) if all_d else None,
        "all_atom_max_angstrom": float(np.max(all_d)) if all_d else None,
        "backbone_mean_angstrom": float(np.mean(bb_d)) if bb_d else None,
        "backbone_max_angstrom": float(np.max(bb_d)) if bb_d else None,
        "sidechain_mean_angstrom": float(np.mean(sc_d)) if sc_d else None,
        "sidechain_max_angstrom": float(np.max(sc_d)) if sc_d else None,
    }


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
    return "" if value is None else str(value).strip()


def parse_cif_atoms(path: Path) -> list[dict[str, Any]]:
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
            "occupancy": cell("occupancy"),
            "b_factor_raw": cell("B_iso_or_equiv"),
            "xyz": np.array([float(row["_atom_site.Cartn_x"]), float(row["_atom_site.Cartn_y"]),
                             float(row["_atom_site.Cartn_z"])], dtype=float),
        })
    return out


def atom_signature(atom: dict[str, Any]) -> tuple[str, ...]:
    return (
        atom["group"], atom["element"], atom["atom"], atom["comp"], atom["chain"],
        atom["label_seq"], atom["auth_seq"], atom["entity"], atom["b_factor_raw"],
        atom["occupancy"], atom["altloc"], atom["model"],
    )


def parse_pdb_atoms(path: Path) -> list[dict[str, Any]]:
    out = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        element = line[76:78].strip().upper()
        if not element:
            element = "".join(ch for ch in line[12:16] if ch.isalpha())[:1].upper()
        out.append({
            "group": line[:6].strip(), "element": element,
            "atom": line[12:16].strip(), "comp": line[17:20].strip(),
            "chain": line[21], "resseq": int(line[22:26]),
            "xyz": np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=float),
        })
    return out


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
        cand.sort(key=lambda a: (-float(a["occupancy"] or 1.0), a["altloc"]))
        out[label_seq] = cand[0]["xyz"]
    return out


def deposited_atom(atoms: list[dict[str, Any]], label_seq: int, atom_name: str) -> np.ndarray | None:
    cand = [a for a in atoms if a["group"] == "ATOM"
            and (a["chain"] == "A" or a["label_chain"] == "A")
            and a["label_seq"] == str(label_seq) and a["atom"] == atom_name]
    if not cand:
        return None
    cand.sort(key=lambda a: (-float(a["occupancy"] or 1.0), a["altloc"]))
    return cand[0]["xyz"]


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
    P = np.asarray(P, dtype=float)
    Q = np.asarray(Q, dtype=float)
    return float(np.sqrt(np.mean(np.sum((P - Q) ** 2, axis=1))))


def dist(a, b) -> float:
    return float(np.linalg.norm(np.asarray(a, dtype=float) - np.asarray(b, dtype=float)))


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


def clean_float(value: Any) -> Any:
    if isinstance(value, float):
        require(math.isfinite(value), "non-finite derived float")
        return round(float(value), 9)
    if isinstance(value, dict):
        return {k: clean_float(v) for k, v in value.items()}
    if isinstance(value, list):
        return [clean_float(v) for v in value]
    return value


def raw_pins(raw_dir: Path) -> tuple[dict[str, dict], dict]:
    files = sorted(p for p in raw_dir.rglob("*") if p.is_file())
    pins = {p.relative_to(raw_dir).as_posix(): meta(p) for p in files}
    return pins, tree_record(raw_dir)


def numeric_delta(unref: Any, refined: Any, prefix: str = "") -> dict[str, float]:
    out: dict[str, float] = {}
    if isinstance(unref, dict) and isinstance(refined, dict):
        for key in sorted(set(unref) & set(refined)):
            path = f"{prefix}|{key}" if prefix else str(key)
            out.update(numeric_delta(unref[key], refined[key], path))
    elif isinstance(unref, (int, float)) and not isinstance(unref, bool) and isinstance(refined, (int, float)) and not isinstance(refined, bool):
        out[prefix] = float(refined) - float(unref)
    return out


# ---------- coordinate descriptor computation ----------

def state_coordinates(atoms: list[dict[str, Any]], pdb_id: str) -> dict[str, Any]:
    nres = EXPECTED_PROTEIN_RESIDUES[pdb_id]
    prot = [a for a in atoms if a["group"] == "ATOM" and a["chain"] == "A"]
    lig = [a for a in atoms if a["group"] == "HETATM" and a["comp"] == "66F" and a["chain"] == "L"]
    by_res: dict[int, dict[str, dict[str, Any]]] = {}
    for a in prot:
        require(a["label_seq"], "missing label_seq")
        by_res.setdefault(int(a["label_seq"]), {})[a["atom"]] = a
    seq = []
    for i in range(1, nres + 1):
        require(i in by_res, f"missing protein residue {i}")
        comps = {a["comp"] for a in by_res[i].values()}
        require(len(comps) == 1, f"mixed residue composition {i}")
        seq.append(THREE[next(iter(comps))])
    return {"protein": prot, "ligand": lig, "by_res": by_res, "sequence": "".join(seq), "ligand_map": {a["atom"]: a for a in lig}}


def compute_descriptor(atoms, pdb_id, target, dep_atoms, dep_ca, ref_coords,
                       native_target, required_contacts) -> dict[str, Any]:
    nres = EXPECTED_PROTEIN_RESIDUES[pdb_id]
    offset = int(target["auth_offset_from_label"])
    coords = state_coordinates(atoms, pdb_id)
    prot, lig, by_res, seq = coords["protein"], coords["ligand"], coords["by_res"], coords["sequence"]
    require(seq == target["input_sequence"], f"sequence mismatch: {pdb_id}")
    lig_map = coords["ligand_map"]
    require(set(lig_map) == set(EXPECTED_LIGAND_HEAVY), f"ligand atom inventory mismatch: {pdb_id}")
    require(all(lig_map[n]["element"] == EXPECTED_LIGAND_ELEMENTS[n] for n in lig_map), "ligand element mismatch")
    # topology / exact heavy inventory
    inv_exact = True
    for i in range(1, nres + 1):
        res3 = ONE[seq[i - 1]]
        if set(by_res[i]) != HEAVY[res3]:
            inv_exact = False
    protein_heavy_count = len(prot)
    # continuity
    cn_d, ca_d = [], []
    for i in range(1, nres):
        c = by_res[i]["C"]["xyz"]
        n = by_res[i + 1]["N"]["xyz"]
        cn_d.append(dist(c, n))
        ca_d.append(dist(by_res[i]["CA"]["xyz"], by_res[i + 1]["CA"]["xyz"]))
    continuity = {
        "peptide_bond_count": len(cn_d),
        "expected_peptide_bond_count": nres - 1,
        "peptide_bond_length_min_angstrom": float(np.min(cn_d)),
        "peptide_bond_length_mean_angstrom": float(np.mean(cn_d)),
        "peptide_bond_length_max_angstrom": float(np.max(cn_d)),
        "peptide_bonds_over_2_0A": int(sum(1 for d in cn_d if d > 2.0)),
        "peptide_bonds_complete": bool(len(cn_d) == nres - 1 and all(d <= 2.0 for d in cn_d)),
        "ca_ca_bond_count": len(ca_d),
        "ca_ca_min_angstrom": float(np.min(ca_d)),
        "ca_ca_mean_angstrom": float(np.mean(ca_d)),
        "ca_ca_max_angstrom": float(np.max(ca_d)),
        "chain_breaks_ca_ca_over_5A": int(sum(1 for d in ca_d if d > 5.0)),
        "chain_breaks_ca_ca_under_2_5A": int(sum(1 for d in ca_d if d < 2.5)),
    }
    # closure + anchors for declared unresolved regions
    closure_ranges = {}
    anchors = []
    for entry in EXPECTED_UNRESOLVED[pdb_id]:
        a, b = entry["label_range"]
        expected_seq = entry["sequence"]
        present = [i for i in range(a, b + 1) if i in by_res]
        model_seq = "".join(THREE[next(iter({x["comp"] for x in by_res[i].values()}))] for i in present)
        ca_coords = np.array([by_res[i]["CA"]["xyz"] for i in present], dtype=float)
        if len(ca_coords) >= 2:
            e2e = dist(ca_coords[0], ca_coords[-1])
        else:
            e2e = 0.0
        rg = float(np.sqrt(np.mean(np.sum((ca_coords - ca_coords.mean(0)) ** 2, axis=1))))
        left_bond = right_bond = None
        left_anchor = right_anchor = None
        if a - 1 >= 1 and a - 1 in by_res:
            left_anchor = {
                "range": f"{a}-{b}", "role": "before", "label_seq": a - 1,
                "auth_seq": (a - 1) + offset,
                "expected_resname": ONE[target["input_sequence"][a - 2]],
                "model_resname": by_res[a - 1][next(iter(by_res[a - 1]))]["comp"],
                "present": True,
            }
            left_anchor["matches_expected"] = left_anchor["expected_resname"] == left_anchor["model_resname"]
            anchors.append(left_anchor)
            if a in by_res:
                left_bond = dist(by_res[a - 1]["C"]["xyz"], by_res[a]["N"]["xyz"])
        if b + 1 <= nres and b + 1 in by_res:
            right_anchor = {
                "range": f"{a}-{b}", "role": "after", "label_seq": b + 1,
                "auth_seq": (b + 1) + offset,
                "expected_resname": ONE[target["input_sequence"][b]],
                "model_resname": by_res[b + 1][next(iter(by_res[b + 1]))]["comp"],
                "present": True,
            }
            right_anchor["matches_expected"] = right_anchor["expected_resname"] == right_anchor["model_resname"]
            anchors.append(right_anchor)
            if b in by_res:
                right_bond = dist(by_res[b]["C"]["xyz"], by_res[b + 1]["N"]["xyz"])
        closed = bool(
            len(present) == (b - a + 1) and model_seq == expected_seq
            and (left_bond is None or left_bond <= 2.0)
            and (right_bond is None or right_bond <= 2.0)
        )
        if not entry.get("terminal"):
            closed = closed and left_bond is not None and right_bond is not None
        closure_ranges[f"{a}-{b}"] = {
            "auth_range": entry["auth_range"], "label_range": [a, b],
            "expected_sequence": expected_seq, "model_sequence": model_seq,
            "sequence_exact": model_seq == expected_seq,
            "residue_count": b - a + 1, "present_count": len(present),
            "terminal": bool(entry.get("terminal", False)),
            "end_to_end_ca_angstrom": float(e2e),
            "radius_gyration_angstrom": rg,
            "left_flank_peptide_bond_cn_angstrom": left_bond,
            "right_flank_peptide_bond_cn_angstrom": right_bond,
            "closed_to_flanks": closed,
        }
    closure = {"unresolved_ranges": closure_ranges,
               "all_unresolved_ranges_closed": bool(closure_ranges) and all(v["closed_to_flanks"] for v in closure_ranges.values())}
    anchor_summary = {"anchors": anchors,
                      "anchor_count": len(anchors),
                      "expected_anchor_count": sum(2 if not e.get("terminal") else 1 for e in EXPECTED_UNRESOLVED[pdb_id]),
                      "all_anchor_residues_present": bool(anchors) and all(a["present"] and a["matches_expected"] for a in anchors)}
    # alignment to deposited observed CA
    ca_map = {i: by_res[i]["CA"]["xyz"] for i in range(1, nres + 1)}
    common = sorted(set(ca_map) & set(dep_ca))
    P = np.array([ca_map[i] for i in common], dtype=float)
    Q = np.array([dep_ca[i] for i in common], dtype=float)
    R, tvec = kabsch(P, Q)
    aligned_ca = P @ R.T + tvec
    global_ca_rmsd = rmsd(aligned_ca, Q)
    lig_aligned = {n: lig_map[n]["xyz"] @ R.T + tvec for n in lig_map}
    names = sorted(set(lig_aligned) & set(ref_coords))
    require(len(names) == 28, "ligand reference atom set mismatch")
    P_lig = np.array([lig_aligned[n] for n in names], dtype=float)
    Q_lig = np.array([ref_coords[n] for n in names], dtype=float)
    per_atom = np.sqrt(np.sum((P_lig - Q_lig) ** 2, axis=1))
    primary_rmsd, primary_swap, primary_max, mapped_aligned = optimal_sulfone_map(lig_aligned, ref_coords)
    deposited_alignment = {
        "method": "Kabsch superposition of model chain-A CA atoms onto deposited observed chain-A CA atoms using label_seq mapping; same-frame ligand/dyad/contact comparisons use this receptor transform.",
        "common_ca_count": len(common),
        "receptor_ca_kabsch_rmsd_angstrom": float(global_ca_rmsd),
        "ligand_primary_optimal_o11_o12_rmsd_angstrom": float(primary_rmsd),
        "ligand_primary_optimal_o11_o12_max_deviation_angstrom": float(primary_max),
        "ligand_primary_swap_o11_o12": bool(primary_swap),
        "ligand_same_name_auxiliary_rmsd_angstrom": rmsd(P_lig, Q_lig),
        "ligand_same_name_auxiliary_max_deviation_angstrom": float(per_atom.max()),
        "ligand_centroid_distance_angstrom": dist(P_lig.mean(0), Q_lig.mean(0)),
        "ligand_atom_count": len(names),
    }
    # catalytic dyad
    dyad = target["catalytic_dyad"]
    require(len(dyad) == 2, "catalytic dyad inventory drift")
    ra, rb = int(dyad[0]["label_seq"]), int(dyad[1]["label_seq"])
    def pair_states(x: str, y: str):
        pa, pb = by_res[ra][x]["xyz"], by_res[rb][y]["xyz"]
        da, db = deposited_atom(dep_atoms, ra, x), deposited_atom(dep_atoms, rb, y)
        return {"model": dist(pa, pb), "deposited": dist(da, db)}
    cg_cg = pair_states("CG", "CG")
    ca_ca = pair_states("CA", "CA")
    min_pair = None
    for x in ("OD1", "OD2"):
        for y in ("OD1", "OD2"):
            val = pair_states(x, y)
            if min_pair is None or val["model"] < min_pair["model"]:
                min_pair = val
    max_abs_diff = max(abs(cg_cg["model"] - cg_cg["deposited"]),
                       abs(ca_ca["model"] - ca_ca["deposited"]),
                       abs(min_pair["model"] - min_pair["deposited"]))
    catalytic_dyad = {
        "dyad_residues": [{"name": d["name"], "label_seq": int(d["label_seq"]), "auth_seq": d["auth_seq"]} for d in dyad],
        "cg_cg_model_angstrom": float(cg_cg["model"]), "cg_cg_deposited_angstrom": float(cg_cg["deposited"]),
        "cg_cg_abs_difference_angstrom": float(abs(cg_cg["model"] - cg_cg["deposited"])),
        "ca_ca_model_angstrom": float(ca_ca["model"]), "ca_ca_deposited_angstrom": float(ca_ca["deposited"]),
        "ca_ca_abs_difference_angstrom": float(abs(ca_ca["model"] - ca_ca["deposited"])),
        "min_carboxylate_oxygen_model_angstrom": float(min_pair["model"]),
        "min_carboxylate_oxygen_deposited_angstrom": float(min_pair["deposited"]),
        "min_carboxylate_oxygen_abs_difference_angstrom": float(abs(min_pair["model"] - min_pair["deposited"])),
        "max_abs_difference_angstrom": float(max_abs_diff),
    }
    # native contact recovery and required catalytic contacts
    prot_aligned = {i: {nm: a["xyz"] @ R.T + tvec for nm, a in by_res[i].items()} for i in range(1, nres + 1)}
    cutoff = float(native_target["contact_cutoff_angstrom"])
    native_recovery = {}
    for st, contacts in native_target["state_contact_inventories"].items():
        ev = rec = rec_aux = 0
        changed = 0
        for contact in contacts:
            recd = contact["receptor"]
            label = int(recd["resseq"]) - offset
            pa = prot_aligned.get(label, {}).get(recd["atom"])
            pl = mapped_aligned.get(contact["ligand_atom"])
            aux = lig_aligned.get(contact["ligand_atom"])
            if pa is None or pl is None or aux is None:
                continue
            ev += 1
            if dist(pa, pl) <= cutoff:
                rec += 1
            if dist(pa, aux) <= cutoff:
                rec_aux += 1
            if (dist(pa, pl) <= cutoff) != (dist(pa, aux) <= cutoff):
                changed += 1
        native_recovery[st] = {
            "contact_cutoff_angstrom": cutoff,
            "native_contact_count": len(contacts),
            "evaluated_pair_count": ev,
            "recovered_count": rec,
            "recovered_fraction": rec / len(contacts) if contacts else None,
            "recovered_count_same_name_auxiliary": rec_aux,
            "recovered_fraction_same_name_auxiliary": rec_aux / len(contacts) if contacts else None,
            "changed_contact_count_vs_same_name": changed,
        }
    req_rows = []
    for contact in required_contacts:
        recd = contact["receptor"]
        label = int(recd["resseq"]) - offset
        pa = prot_aligned.get(label, {}).get(recd["atom"])
        pl = mapped_aligned[contact["ligand_atom"]]
        d = dist(pa, pl)
        cutoff_req = float(contact["recovery_cutoff_angstrom"])
        req_rows.append({
            "receptor": f"{recd['resseq']}:{recd['resname']}:{recd['atom']}",
            "ligand_atom": contact["ligand_atom"],
            "native_distance_angstrom": float(contact["native_distance_angstrom"]),
            "model_distance_angstrom": float(d),
            "recovery_cutoff_angstrom": cutoff_req,
            "recovered": bool(d <= cutoff_req),
        })
    req_recovered = sum(1 for r in req_rows if r["recovered"])
    required_catalytic = {
        "total": len(req_rows), "recovered": req_recovered,
        "all_recovered": bool(req_rows) and req_recovered == len(req_rows),
        "pairs": req_rows,
    }
    # pocket contacts/clashes (internal geometry)
    rec_coords = np.array([a["xyz"] for a in prot], dtype=float)
    lig_coords = np.array([a["xyz"] for a in lig], dtype=float)
    D = np.linalg.norm(rec_coords[:, None, :] - lig_coords[None, :, :], axis=2)
    pocket = {
        "receptor_ligand_atom_pairs_le_4_5A": int((D <= 4.5).sum()),
        "contacting_receptor_residue_count": len({int(prot[i]["label_seq"]) for i in np.where((D <= 4.5).any(axis=1))[0]}),
        "receptor_ligand_clash_pairs_lt_2_2A": int((D < 2.2).sum()),
        "min_receptor_ligand_heavy_atom_distance_angstrom": float(D.min()),
        "ligand_atoms_with_receptor_within_5A": int((D <= 5.0).any(axis=0).sum()),
        "ligand_heavy_atom_count": len(lig_coords),
    }
    # water inspection
    water_atoms = sum(1 for a in atoms if a["comp"] == "HOH")
    return {
        "sequence": seq,
        "protein_heavy_atom_count": protein_heavy_count,
        "protein_atom_inventory_exact": bool(inv_exact and protein_heavy_count == EXPECTED_PROTEIN_HEAVY[pdb_id]),
        "ligand_heavy_atom_count": len(lig),
        "ligand_atom_names_match_expected": set(lig_map) == set(EXPECTED_LIGAND_HEAVY),
        "ligand_elements_match_expected": all(lig_map[n]["element"] == EXPECTED_LIGAND_ELEMENTS[n] for n in lig_map),
        "continuity": continuity,
        "closure": closure,
        "anchors": anchor_summary,
        "deposited_alignment": deposited_alignment,
        "catalytic_dyad": catalytic_dyad,
        "native_contact_recovery": native_recovery,
        "required_catalytic_contacts": required_catalytic,
        "pocket_plausibility": pocket,
        "water_atom_count": water_atoms,
        "coords": coords,
    }


def restraint_data_from_raw(path: Path) -> dict[str, Any]:
    classes = {}
    expected_classes = {"bonds", "angles", "dihedrals", "chiralities", "planarities"}
    for obj in load_jsonl_strict(path):
        validate_restraint_line(obj, path)
        name = obj["restraint_class"]
        require(name in expected_classes, f"unknown restraint class {name}: {path}")
        require(name not in classes, f"duplicate restraint class {name}: {path}")
        summary = obj["summary_results"][""]
        flats = obj.get("flat_results") or []
        require(int(summary["num_outliers"]) == len(flats), f"restraint flat count mismatch: {name}")
        lig_flats = [fr for fr in flats if any(ai.get("resname") == "66F" for ai in fr.get("atoms_info", []))]
        worst = max(flats, key=lambda fr: abs(float(fr.get("score", 0.0)))) if flats else None
        worst_out = None
        if worst is not None:
            worst_out = {
                "atoms": [
                    {"chain": ai.get("chain_id"), "resname": ai.get("resname"),
                     "resseq": str(ai.get("resseq", "")).strip(), "atom": str(ai.get("name", "")).strip()}
                    for ai in worst.get("atoms_info", [])
                ],
                "model": worst.get("model"), "target": worst.get("target"),
                "delta": worst.get("delta"), "sigma": worst.get("sigma"),
                "score": worst.get("score"), "residual": worst.get("residual"),
            }
        classes[name] = {
            "summary_results": summary,
            "num_outliers": int(summary["num_outliers"]),
            "num_total": int(summary["num_total"]),
            "outlier_percent": (float(summary["num_outliers"]) / float(summary["num_total"]) * 100.0) if summary["num_total"] else 0.0,
            "ligand_66F_outlier_count": len(lig_flats),
            "worst_outlier": worst_out,
            "min_score": min((float(fr.get("score", 0.0)) for fr in flats), default=None),
            "max_score": max((float(fr.get("score", 0.0)) for fr in flats), default=None),
        }
    require(set(classes) == {"bonds", "angles", "dihedrals", "chiralities", "planarities"}, f"restraint classes drift: {path}")
    return classes


def load_validation_state(raw_dir: Path, slot: str, state: str, pdb_id: str, model_sha: str) -> dict[str, Any]:
    sdir = raw_dir / "validation" / slot / state
    summary = load_strict(sdir / "cctbx-summary.json")
    require(summary["schema"] == "bace-esmfold2-refinement-cctbx-validation/1", "validation schema drift")
    require(summary["slot_id"] == slot and summary["pdb_id"] == pdb_id and summary["state"] == state, "validation identity drift")
    require(summary["model_sha256"] == model_sha, f"validation model hash drift: {slot} {state}")
    require(summary["status"] == "cctbx_validators_completed", f"validation status drift: {slot} {state}")
    require(summary["reduce2_preflight"]["returncode"] == 0 and summary["reduce2_preflight"]["status"] == "passed", "Reduce2 preflight failed")
    require(summary["reduce2_ignore_missing_restraints"] is False and summary["legacy_holton_gate_used"] is False, "validation flags drift")
    v = summary["cctbx_validators"]
    require(v["iotbx_parse"]["status"] == "passed" and v["iotbx_parse"]["all_coordinates_finite"] is True, "iotbx parse failed")
    for mod in ("ramalyze", "rotalyze", "cbetadev", "chiral_validation", "omegalyze", "cablam", "clashscore2"):
        require(v[mod]["returncode"] == 0 and v[mod]["status"] == "passed", f"CCTBX {mod} failed: {slot} {state}")
    require(v["restraints_combined"]["returncode"] == 0 and v["restraints_combined"]["status"] == "passed", "restraints failed")
    require(v["rama_z"]["returncode"] == 0 and v["rama_z"]["status"] == "passed", "rama_z failed")
    require(v["mp_geo"]["returncode"] == 0 and v["mp_geo"]["status"] == "passed", "mp_geo failed")
    require(v["ligand_66F_cctbx"]["returncode"] == 0 and v["ligand_66F_cctbx"]["status"] == "passed", "ligand cctbx failed")
    require(v["ligand_66F_rdkit"]["returncode"] == 0 and v["ligand_66F_rdkit"]["status"] == "passed", "ligand rdkit failed")
    lig = load_strict(sdir / "ligand-cctbx.json")
    rd = load_strict(sdir / "ligand-rdkit.json")
    require(lig["schema"] == "bace-ligand-cctbx-validation/2" and lig["model_sha256"] == model_sha, "ligand cctbx raw drift")
    require(rd["schema"] == "bace-ligand-rdkit-validation/1" and rd["model_sha256"] == model_sha, "ligand rdkit raw drift")
    require(rd["status"] == "passed" and rd["isomeric_inchikey_matches_expected"] is True
            and rd["isomeric_inchikey_from_coordinates_3d"] == EXPECTED_ISOMERIC_INCHIKEY, "RDKit identity failure")
    require(lig["atom_count"] == 28 and lig["atom_names_match_expected"] and lig["elements_match_expected"]
            and lig["all_expected_heavy_bonds_present_unique_pairs"] and lig["chirality_all_centers_match_geostd"]
            and lig["chirality_all_centers_match_deposited"], "ligand CCTBX chemistry failure")
    restraints = restraint_data_from_raw(sdir / "restraints-five-class.jsonl")
    mp_geo_counts = parse_mp_geo_counts(sdir / "cctbx-mp_geo.log", int(v["mp_geo"]["outlier_line_count"]))
    return {"summary": summary, "ligand_cctbx": lig, "ligand_rdkit": rd, "restraints": restraints,
            "mp_geo_counts": mp_geo_counts, "dir": sdir}


def build_category_block(slot: str, pdb_id: str, state: str, desc: dict[str, Any], val: dict[str, Any],
                         refined_drift: dict[str, Any] | None, input_desc: dict[str, Any] | None) -> dict[str, Any]:
    s = val["summary"]
    v = s["cctbx_validators"]
    r = val["restraints"]
    lig = val["ligand_cctbx"]
    rd = val["ligand_rdkit"]
    def summ(mod: str) -> dict[str, Any]:
        return v[mod]["summary_results"][""]
    ram = summ("ramalyze"); rot = summ("rotalyze"); cb = summ("cbetadev")
    ch = summ("chiral_validation"); om = summ("omegalyze"); cab = summ("cablam"); cl = summ("clashscore2")
    rz = v["rama_z"]["parsed"]
    require(set(rz) == {"whole", "helix", "sheet", "loop"}, "rama_z parsed blocks drift")
    lig_floor = {c: int(r[c]["ligand_66F_outlier_count"]) for c in ("bonds", "angles", "dihedrals", "chiralities", "planarities")}
    topo = {
        "sequence_exact": True,
        "protein_residue_count": EXPECTED_PROTEIN_RESIDUES[pdb_id],
        "expected_protein_residue_count": EXPECTED_PROTEIN_RESIDUES[pdb_id],
        "protein_heavy_atom_count": desc["protein_heavy_atom_count"],
        "expected_protein_heavy_atom_count": EXPECTED_PROTEIN_HEAVY[pdb_id],
        "protein_atom_inventory_exact": desc["protein_atom_inventory_exact"],
        "ligand_heavy_atom_count": desc["ligand_heavy_atom_count"],
        "ligand_atom_names_match_expected": desc["ligand_atom_names_match_expected"],
        "ligand_elements_match_expected": desc["ligand_elements_match_expected"],
        "ligand_topology_bond_count_expected_heavy": lig["topology_bond_count_expected_heavy"],
        "ligand_topology_bond_count_evaluated": lig["topology_bond_count_evaluated"],
        "all_expected_heavy_bonds_present_unique_pairs": lig["all_expected_heavy_bonds_present_unique_pairs"],
        "ligand_cctbx_chirality_all_centers_match_geostd": lig["chirality_all_centers_match_geostd"],
        "ligand_rdkit_isomeric_inchikey": rd["isomeric_inchikey_from_coordinates_3d"],
        "ligand_rdkit_matches_expected": rd["isomeric_inchikey_matches_expected"],
        "ligand_rdkit_chirality_center_count": rd["chirality_center_count"],
        "cctbx_parse_status": v["iotbx_parse"]["status"],
        "cctbx_parse_heavy_atom_count": v["iotbx_parse"]["heavy_atom_count"],
        "all_coordinates_finite": v["iotbx_parse"]["all_coordinates_finite"],
        "water_atom_count": desc["water_atom_count"],
    }
    continuity = desc["continuity"]
    closure = desc["closure"]
    anchors = desc["anchors"]
    def class_block(cname: str) -> dict[str, Any]:
        c = r[cname]
        return {
            "num_outliers": c["num_outliers"],
            "num_total": c["num_total"],
            "outlier_percent": c["outlier_percent"],
            "min_outlier_score": c["min_score"],
            "max_outlier_score": c["max_score"],
            "worst_outlier": c["worst_outlier"],
            "ligand_66F_outlier_count": c["ligand_66F_outlier_count"],
            "criterion": "CCTBX combined-restraints outliers (score > 4 sigma; reported min score > 4.0)",
        }
    bonds = class_block("bonds")
    bonds["mp_geo_bond_outlier_line_count"] = val["mp_geo_counts"]["bond"]
    bonds["mp_geo_combined_outlier_line_count"] = val["mp_geo_counts"]["combined"]
    angles = class_block("angles")
    angles["mp_geo_angle_outlier_line_count"] = val["mp_geo_counts"]["angle"]
    angles["mp_geo_combined_outlier_line_count"] = val["mp_geo_counts"]["combined"]
    chirality = {
        "chiral_validation": {
            "num_chiral_centers": ch["num_chiral_centers"],
            "num_handedness_outliers": ch["num_handedness_outliers"],
            "num_tetrahedral_outliers": ch["num_tetrahedral_outliers"],
            "num_pseudochiral_outliers": ch["num_pseudochiral_outliers"],
            "num_outliers": ch["num_outliers"],
            "num_total": ch["num_total"],
        },
        "restraints_chiralities": {
            "num_outliers": r["chiralities"]["num_outliers"],
            "num_total": r["chiralities"]["num_total"],
            "num_chiral_centers": r["chiralities"]["summary_results"].get("num_chiral_centers"),
        },
        "ligand_cctbx_chirality_all_centers_match_geostd": lig["chirality_all_centers_match_geostd"],
        "ligand_cctbx_chirality_all_centers_match_deposited": lig["chirality_all_centers_match_deposited"],
        "ligand_rdkit_chirality_center_count": rd["chirality_center_count"],
        "ligand_rdkit_chiral_centers": rd["chiral_centers"],
    }
    cis_trans_omega = {
        "omegalyze": {
            "num_cis_general": om["num_cis_general"], "num_cis_proline": om["num_cis_proline"],
            "num_general": om["num_general"], "num_proline": om["num_proline"],
            "num_twisted_general": om["num_twisted_general"], "num_twisted_proline": om["num_twisted_proline"],
        },
        "restraints_dihedrals_num_outliers": r["dihedrals"]["num_outliers"],
        "restraints_dihedrals_num_total": r["dihedrals"]["num_total"],
        "restraints_dihedrals_worst_outlier": r["dihedrals"]["worst_outlier"],
    }
    ramachandran = {
        "ramalyze": {
            "num_residues": ram["num_residues"], "num_favored": ram["num_favored"],
            "num_allowed": ram["num_allowed"], "num_outliers": ram["num_outliers"],
            "favored_percentage": ram["favored_percentage"], "outlier_percentage": ram["outlier_percentage"],
            "favored_goal": ram.get("favored_goal"), "outlier_goal": ram.get("outlier_goal"),
        },
        "rama_z": rz,
    }
    rotamer = {
        "rotalyze": {
            "num_residues": rot["num_residues"], "num_favored": rot["num_favored"],
            "num_allowed": rot["num_allowed"], "num_outliers": rot["num_outliers"],
            "favored_percentage": rot["favored_percentage"], "outlier_percentage": rot["outlier_percentage"],
            "favored_goal": rot.get("favored_goal"), "outlier_goal": rot.get("outlier_goal"),
        }
    }
    cbeta = {
        "cbetadev": {
            "num_cbeta_residues": cb["num_cbeta_residues"], "num_outliers": cb["num_outliers"],
            "outlier_percentage": cb["outlier_percentage"], "outlier_goal": cb.get("outlier_goal"),
        }
    }
    clashes = {
        "reduce2_preflight": {
            "status": s["reduce2_preflight"]["status"], "returncode": s["reduce2_preflight"]["returncode"],
            "ignore_missing_restraints": False,
        },
        "clashscore2": {"clashscore": cl["clashscore"], "num_clashes": cl["num_clashes"],
                        "ignore_missing_restraints": False},
        "legacy_holton_gate_used": False,
    }
    ligand_block = {
        "atom_count": lig["atom_count"],
        "atom_names_match_expected": lig["atom_names_match_expected"],
        "elements_match_expected": lig["elements_match_expected"],
        "all_expected_heavy_bonds_present_unique_pairs": lig["all_expected_heavy_bonds_present_unique_pairs"],
        "topology_bond_count_expected_heavy": lig["topology_bond_count_expected_heavy"],
        "topology_bond_count_evaluated": lig["topology_bond_count_evaluated"],
        "bond_length_mean_abs_deviation_angstrom": lig["bond_length_mean_abs_deviation_angstrom"],
        "bond_length_max_abs_deviation_angstrom": lig["bond_length_max_abs_deviation_angstrom"],
        "bonds_over_4esd": lig["bonds_over_4esd"],
        "bonds_over_0.10A": lig["bonds_over_0.10A"],
        "expected_heavy_angle_count": lig["expected_heavy_angle_count"],
        "evaluated_heavy_angle_count": lig["evaluated_heavy_angle_count"],
        "all_expected_heavy_angles_present_unique_triples": lig["all_expected_heavy_angles_present_unique_triples"],
        "angle_mean_abs_deviation_deg": lig["angle_mean_abs_deviation_deg"],
        "angle_max_abs_deviation_deg": lig["angle_max_abs_deviation_deg"],
        "angles_over_4esd": lig["angles_over_4esd"],
        "angles_over_10deg": lig["angles_over_10deg"],
        "chirality_all_centers_match_geostd": lig["chirality_all_centers_match_geostd"],
        "chirality_all_centers_match_deposited": lig["chirality_all_centers_match_deposited"],
        "rdkit": {
            "formula": rd["formula"],
            "smiles": rd["smiles_from_coordinates_3d"],
            "isomeric_inchikey": rd["isomeric_inchikey_from_coordinates_3d"],
            "isomeric_inchikey_matches_expected": rd["isomeric_inchikey_matches_expected"],
            "chirality_center_count": rd["chirality_center_count"],
            "chiral_centers": rd["chiral_centers"],
        },
        "cctbx_ligand_outlier_counts": lig_floor,
        "cctbx_ligand_bond_outlier_count": lig_floor["bonds"],
        "cctbx_ligand_angle_outlier_count": lig_floor["angles"],
        "cctbx_ligand_dihedral_outlier_count": lig_floor["dihedrals"],
        "cctbx_ligand_chirality_outlier_count": lig_floor["chiralities"],
        "cctbx_ligand_planarity_outlier_count": lig_floor["planarities"],
        "validator_execution_completed": True,
        "topology_and_chirality_identity_checks_passed": True,
        "ligand_geometry_clean": bool(all(v == 0 for v in lig_floor.values())),
        "geometry_cleanliness": "clean" if all(v == 0 for v in lig_floor.values()) else "not_clean",
    }
    water = {
        "water_atom_count": desc["water_atom_count"],
        "waters_modeled": bool(desc["water_atom_count"] > 0),
        "status": "no_waters_present" if desc["water_atom_count"] == 0 else "waters_present",
        "note": "ESMFold2 inputs and refined outputs contain no water atoms; no water placement or validation claim is made.",
    }
    disp: dict[str, Any] = {
        "deposited_alignment": desc["deposited_alignment"],
        "catalytic_dyad": desc["catalytic_dyad"],
        "native_contact_recovery": desc["native_contact_recovery"],
        "required_catalytic_contacts": desc["required_catalytic_contacts"],
        "pocket_plausibility": desc["pocket_plausibility"],
        "selection_used": False,
        "native_rmsd_contacts_confidence_or_score_selection_used": False,
        "status": "checked",
    }
    if state == "unrefined":
        def zero_range(e: dict[str, Any]) -> dict[str, Any]:
            atoms = [nm for r in range(e["label_range"][0], e["label_range"][1] + 1)
                     for nm in desc["coords"]["by_res"].get(r, {})]
            bb = [nm for r in range(e["label_range"][0], e["label_range"][1] + 1)
                  for nm in desc["coords"]["by_res"].get(r, {}) if nm in ("N", "CA", "C", "O")]
            return {
                "auth_range": e["auth_range"], "label_range": e["label_range"], "sequence": e["sequence"],
                "atom_count": len(atoms), "mean_angstrom": 0.0, "max_angstrom": 0.0,
                "all_atom_mean_angstrom": 0.0, "all_atom_max_angstrom": 0.0,
                "backbone_mean_angstrom": 0.0, "backbone_max_angstrom": 0.0,
                "sidechain_mean_angstrom": 0.0, "sidechain_max_angstrom": 0.0,
            }
        loop_ranges = [zero_range(e) for e in EXPECTED_UNRESOLVED[pdb_id]]
        tail_ranges = []
        for e in EXPECTED_TERMINAL_TAILS[pdb_id]:
            rr = zero_range(e)
            rr["tighter_unresolved_restraint_applied"] = False
            rr["only_global_backbone_restraint_applied"] = True
            tail_ranges.append(rr)
        disp["input_vs_refined"] = {
            "not_applicable_unrefined": True,
            "self_displacement_rmsd_angstrom": 0.0,
            "loop_drift": {
                "ranges": loop_ranges,
                "max_all_atom_angstrom": 0.0, "max_backbone_angstrom": 0.0,
                "tighter_unresolved_restraint_scope": "declared unresolved loop/terminal-ALA398 ranges only",
            },
            "terminal_tail_drift": {
                "ranges": tail_ranges,
                "max_all_atom_angstrom": 0.0, "max_backbone_angstrom": 0.0,
                "executed_tighter_unresolved_restraint_included": False,
                "note": "BACE1 unobserved terminal tails label 1-17 and 409-416 were not in the executed tight unresolved-region restraint set; only global backbone restraint applied.",
            },
            "unresolved_region_drift": loop_ranges,
            "per_residue_max_drift_angstrom": {str(i): 0.0 for i in range(1, EXPECTED_PROTEIN_RESIDUES[pdb_id] + 1)},
        }
    else:
        require(refined_drift is not None and input_desc is not None, "missing drift data")
        disp["input_vs_refined"] = refined_drift
    return {
        "topology": topo,
        "continuity": continuity,
        "closure": closure,
        "anchors": anchors,
        "bonds": bonds,
        "angles": angles,
        "chirality": chirality,
        "cis_trans_omega": cis_trans_omega,
        "ramachandran": ramachandran,
        "rotamer": rotamer,
        "cbeta": cbeta,
        "all_atom_clashes": clashes,
        "ligand": ligand_block,
        "water": water,
        "observed_predicted_displacement": disp,
    }


# ---------- main derivation ----------

def derive(raw_dir: Path = RAW_DIR, repo_root: Path = REPO_ROOT) -> dict[str, Any]:
    raw_dir = raw_dir.resolve()
    repo_root = repo_root.resolve()
    raw_files = sorted(p for p in raw_dir.rglob("*") if p.is_file())
    raw_artifacts = {p.relative_to(raw_dir).as_posix(): meta(p) for p in raw_files}
    raw_tree = tree_record(raw_dir)
    contract = load_strict(raw_dir / "provenance/contract.json")
    contract_md = (raw_dir / "provenance/CONTRACT.md").read_bytes()
    contract_sha_file = (raw_dir / "provenance/contract.sha256").read_text(encoding="utf-8").strip()
    require(contract["schema"] == "reversible-iris-color-change/bace-esmfold2-refinement-contract/1", "contract schema drift")
    require(contract_sha_file == sha(raw_dir / "provenance/contract.json"), "contract sha file drift")
    require(contract["branch"] == BRANCH and contract["base_commit"] == BASE_COMMIT, "contract branch/base drift")
    require(contract["attempts_per_slot"] == 1 and contract["retries_allowed"] is False and contract["retry_count"] == 0, "attempt policy drift")
    require(contract["max_refined_outputs"] == 4 and contract["global_model_cap"] == 30, "cap drift")
    require(contract["prior_consumed_model_slots"] == 6 and contract["planned_refinement_slots"] == 4, "planned cap drift")
    inputs_doc = load_strict(raw_dir / "provenance/inputs.json")
    env_doc = load_strict(raw_dir / "provenance/external_environment.json")
    origin_doc = load_strict(raw_dir / "provenance/atom_origin_extension.json")
    preflight = load_strict(raw_dir / "provenance/preflight.json")
    trial_index = load_strict(raw_dir / "provenance/trial_index.json")
    failure_raw = load_strict(raw_dir / "provenance/failure_retention.json")
    validation_index = load_strict(raw_dir / "provenance/validation_index.json")
    require(origin_doc["extension_version"] == "wave16-refinement-origin-extension/2", "origin extension version drift")
    require(origin_doc["never_relabel_observed_deposited"] is True and origin_doc["observed_deposited_used_for_prediction_atoms"] is False, "origin boundary drift")
    require(preflight["status"] == "PREFLIGHT_PASSED" and preflight["failed_count"] == 0, "preflight not passed")
    require(all(a["status"] == "passed" for a in preflight["attempts"]), "preflight attempt not passed")
    require(trial_index["schema"] == "bace-esmfold2-refinement-runs-index/1", "trial index schema drift")
    require(trial_index["attempts_per_slot"] == 1 and trial_index["retries_allowed"] is False and trial_index["retry_count"] == 0, "trial attempt policy drift")

    targets = load_strict(WAVE15_RAW / "inputs/targets.json")
    require(sha(WAVE15_RAW / "inputs/targets.json") == inputs_doc["targets_pin"]["sha256"], "targets pin drift")
    native_inventory = load_strict(NATIVE_INVENTORY)
    wave12_reports = {pdb: load_strict(path) for pdb, path in WAVE12_REPORTS.items()}
    blockers_doc = load_strict(WAVE13_BLOCKERS)
    require(blockers_doc["independent_structural_blocker_count"] == len(blockers_doc["blockers"]) == 19, "Wave13 blocker count drift")
    require(sha(WAVE13_BLOCKERS) == "0f9760a1f4260437785ac233a6c0ba008870a8cfab0db4dcd5971d9826294524", "Wave13 blockers pin drift")
    require(sha(NATIVE_INVENTORY) == "e920b4bc264bbbf6f0bd7c0cd40fd3ee920481ab60d794ea945ff9b2fb062433", "native inventory pin drift")
    require(sha(WAVE12_REPORTS["7D2V"]) == "ce8e2fd3cd701287c0ba513ea813a48e9dfba94561589aa1442fb7de2087ccdb", "7D2V report pin drift")
    require(sha(WAVE12_REPORTS["7D5B"]) == "3a9640fadd53692c04955b7e01edaff00a658a0ac28c418f9299a46aaa18ff8a", "7D5B report pin drift")

    entries_by_slot = {e["slot_id"]: e for e in trial_index["entries"]}
    require(set(entries_by_slot) == {s[0] for s in SLOTS}, "trial slot set drift")
    require(trial_index["successful_slot_count"] == 4 and trial_index["technical_failed_attempt_count"] == 0
            and trial_index["not_attempted_total_budget_count"] == 0 and trial_index["attempted_slots"] == 4, "trial outcome drift")
    require(trial_index["total_trial_wall_seconds"] <= 3600.0, "total trial budget exceeded")
    indexed_validation_artifacts = 0
    raw_validation_files = {p.relative_to(raw_dir).as_posix() for p in (raw_dir / "validation").rglob("*") if p.is_file()}
    indexed_raw_validation_files = set()
    for ve in validation_index["entries"]:
        for state, st in ve["states"].items():
            if "artifacts" not in st:
                continue
            for rel, pin in st["artifacts"].items():
                rrel = f"validation/{ve['slot_id']}/{state}/{rel}"
                require(rrel in raw_artifacts and raw_artifacts[rrel] == pin, f"raw validation artifact pin drift: {rrel}")
                indexed_raw_validation_files.add(rrel)
                indexed_validation_artifacts += 1
    require(len(indexed_raw_validation_files) == indexed_validation_artifacts == 200,
            "indexed validation artifact count drift")
    require(raw_validation_files == indexed_raw_validation_files, "raw validation artifact inventory drift")

    paired_slots = {}
    ledger_slots = {}
    slot_inventory = {}
    geometry_summary = {}
    validation_checks = {}
    for slot, pdb_id, target_name, seed, input_sha, input_bytes in SLOTS:
        inp_pin = next((x for x in inputs_doc["inputs"] if x["slot_id"] == slot), None)
        require(inp_pin is not None and inp_pin["sha256"] == input_sha and inp_pin["bytes"] == input_bytes, f"input pin drift: {slot}")
        input_path = repo_root / inp_pin["repo_relative_path"] if "repo_relative_path" in inp_pin else repo_root / inp_pin["path"]
        require(meta(input_path) == {"bytes": input_bytes, "sha256": input_sha}, f"live input drift: {slot}")
        refined_rel = f"refined/{slot}/refined.cif"
        require(refined_rel in raw_artifacts, f"refined output missing: {slot}")
        refined_path = raw_dir / refined_rel
        refined_sha = sha(refined_path)
        full_pdb_rel = f"trials/{slot}/ros_minimized_full.pdb"
        require(full_pdb_rel in raw_artifacts, f"full-atom trace missing: {slot}")
        full_pdb = parse_pdb_atoms(raw_dir / full_pdb_rel)
        in_atoms = parse_cif_atoms(input_path)
        out_atoms = parse_cif_atoms(refined_path)
        require(len(in_atoms) == len(out_atoms), f"refined atom count drift: {slot}")
        for a, b in zip(in_atoms, out_atoms):
            require(atom_signature(a) == atom_signature(b), f"input/output signature or pLDDT drift: {slot}")
        require(len(in_atoms) == EXPECTED_PROTEIN_HEAVY[pdb_id] + 28, f"input inventory count drift: {slot}")
        # full-atom trace heavy readback and hydrogen ledger
        full_heavy = [a for a in full_pdb if a["element"] != "H" and a["atom"] != "OXT"]
        require(len(full_heavy) == len(out_atoms), f"full trace heavy count drift: {slot}")
        full_map = {(a["chain"], a["resseq"], a["atom"]): a for a in full_heavy}
        for a in out_atoms:
            key = (a["chain"], int(a["label_seq"]), a["atom"])
            require(key in full_map, f"full trace missing heavy atom: {slot} {key}")
            require(float(np.linalg.norm(full_map[key]["xyz"] - a["xyz"])) <= 1e-6, f"full trace coordinate drift: {slot} {key}")
        oxt = [a for a in full_pdb if a["atom"] == "OXT"]
        require(len(oxt) == 1 and oxt[0]["chain"] == "A" and oxt[0]["resseq"] == EXPECTED_PROTEIN_RESIDUES[pdb_id], f"terminal OXT drift: {slot}")
        h_groups: dict[tuple[str, int, str], list[str]] = {}
        for a in full_pdb:
            if a["element"] == "H":
                h_groups.setdefault((a["chain"], a["resseq"], a["comp"]), []).append(a["atom"])
        ligand_h = [a["atom"] for a in full_pdb if a["element"] == "H" and a["comp"] == "66F"]
        require(sorted(ligand_h) == sorted(f"H{i}" for i in range(1, 18)), f"ligand hydrogen inventory drift: {slot}")
        hydrogen_entries = [
            {"chain": chain, "resseq": resseq, "resname": resname,
             "atom_names": sorted(names), "count": len(names), "origin": "H",
             "in_refined_heavy_atom_coordinate_output": False,
             "in_rosetta_full_atom_trace": True}
            for (chain, resseq, resname), names in sorted(h_groups.items())
        ]
        hydrogen_count = sum(e["count"] for e in hydrogen_entries)
        # drift and atom origins
        in_by_key = {}
        for a in in_atoms:
            key = (a["group"], a["chain"], int(a["label_seq"]), a["comp"], a["atom"], a["element"])
            in_by_key.setdefault(key, []).append(a)
        out_by_key = {}
        for a in out_atoms:
            key = (a["group"], a["chain"], int(a["label_seq"]), a["comp"], a["atom"], a["element"])
            out_by_key.setdefault(key, []).append(a)
        require(set(in_by_key) == set(out_by_key), f"atom key set drift: {slot}")
        require(all(len(v) == 1 for v in in_by_key.values()) and all(len(v) == 1 for v in out_by_key.values()), f"duplicate atom keys: {slot}")
        out_entries = []
        per_res_max: dict[str, float] = {}
        unresolved_labels = {f"{e['label_range'][0]}-{e['label_range'][1]}": e for e in EXPECTED_UNRESOLVED[pdb_id]}
        tail_labels = {f"{e['label_range'][0]}-{e['label_range'][1]}": e for e in EXPECTED_TERMINAL_TAILS[pdb_id]}
        target_offset = int(targets["targets"][pdb_id]["auth_offset_from_label"])
        unresolved_drift_acc: dict[str, list[float]] = {k: [] for k in unresolved_labels}
        resolved_drift_acc: list[float] = []
        drift_all, drift_bb, drift_sc, drift_lig, drift_unres = [], [], [], [], []
        for key in sorted(in_by_key):
            group, chain, label_seq, comp, atom_name, element = key
            a0, a1 = in_by_key[key][0], out_by_key[key][0]
            disp = float(np.linalg.norm(a1["xyz"] - a0["xyz"]))
            moved = bool(a1["xyz"].tolist() != a0["xyz"].tolist())
            origin = "relaxed" if moved else "predicted_hypothesis"
            if group != "ATOM":
                drift_region = "ligand_66F"
            elif any(u["label_range"][0] <= label_seq <= u["label_range"][1] for u in unresolved_labels.values()):
                drift_region = "unresolved_loop_or_declared_unresolved"
            elif any(t["label_range"][0] <= label_seq <= t["label_range"][1] for t in tail_labels.values()):
                drift_region = "terminal_unobserved_tail"
            else:
                drift_region = "resolved_region"
            entry = {
                "group": group, "chain": chain, "label_seq": label_seq, "auth_seq": a0["auth_seq"],
                "resname": comp, "atom": atom_name, "element": element,
                "source_origin": "predicted_hypothesis", "output_origin": origin,
                "moved": moved, "displacement_angstrom": disp,
                "drift_region": drift_region,
                "never_observed_deposited": True,
            }
            out_entries.append(entry)
            drift_all.append(disp)
            if group == "ATOM":
                rmax = per_res_max.get(str(label_seq), 0.0)
                per_res_max[str(label_seq)] = max(rmax, disp)
                if atom_name in ("N", "CA", "C", "O"):
                    drift_bb.append(disp)
                else:
                    drift_sc.append(disp)
                is_unres = False
                for urange, uentry in unresolved_labels.items():
                    if uentry["label_range"][0] <= label_seq <= uentry["label_range"][1]:
                        unresolved_drift_acc[urange].append(disp)
                        drift_unres.append(disp)
                        is_unres = True
                if not is_unres:
                    resolved_drift_acc.append(disp)
            else:
                drift_lig.append(disp)
        require(len(out_entries) == len(in_atoms), "atom origin ledger count drift")
        # descriptors
        target = targets["targets"][pdb_id]
        dep_atoms = parse_cif_atoms(repo_root / "analysis/bace-esmfold2-hypotheses-raw-2026-12-17/inputs" / f"{pdb_id}.cif")
        dep_ca = deposited_ca_map(dep_atoms)
        ref_json = load_strict(repo_root / "analysis/bace-esmfold2-hypotheses-raw-2026-12-17/inputs" / f"{pdb_id}_66F_reference.json")
        ref_coords = {a["atom"]: np.array(a["xyz"], dtype=float) for a in ref_json["atoms"]}
        input_desc = compute_descriptor(
            in_atoms, pdb_id, target, dep_atoms, dep_ca, ref_coords,
            native_inventory["targets"][pdb_id], wave12_reports[pdb_id]["required_catalytic_contacts"],
        )
        refined_desc = compute_descriptor(
            out_atoms, pdb_id, target, dep_atoms, dep_ca, ref_coords,
            native_inventory["targets"][pdb_id], wave12_reports[pdb_id]["required_catalytic_contacts"],
        )
        # ligand drift and centroids
        lig_in = input_desc["coords"]["ligand_map"]
        lig_out = refined_desc["coords"]["ligand_map"]
        lig_ds = [float(np.linalg.norm(lig_out[n]["xyz"] - lig_in[n]["xyz"])) for n in EXPECTED_LIGAND_HEAVY]
        lig_in_arr = np.array([lig_in[n]["xyz"] for n in EXPECTED_LIGAND_HEAVY])
        lig_out_arr = np.array([lig_out[n]["xyz"] for n in EXPECTED_LIGAND_HEAVY])
        ligand_rmsd = float(np.sqrt(np.mean(np.sum((lig_out_arr - lig_in_arr) ** 2, axis=1))))
        ligand_max = float(np.max(lig_ds))
        ligand_centroid_shift = dist(lig_out_arr.mean(0), lig_in_arr.mean(0))
        loop_drift_ranges = [
            range_drift_stats(out_entries, u["label_range"], u["auth_range"], u["sequence"])
            for u in EXPECTED_UNRESOLVED[pdb_id]
        ]
        tail_drift_ranges = []
        for t in EXPECTED_TERMINAL_TAILS[pdb_id]:
            rr = range_drift_stats(out_entries, t["label_range"], t["auth_range"], t["sequence"])
            rr["tighter_unresolved_restraint_applied"] = False
            rr["only_global_backbone_restraint_applied"] = True
            tail_drift_ranges.append(rr)
        loop_max_all = max((r["all_atom_max_angstrom"] for r in loop_drift_ranges), default=None)
        loop_max_bb = max((r["backbone_max_angstrom"] for r in loop_drift_ranges), default=None)
        tail_max_all = max((r["all_atom_max_angstrom"] for r in tail_drift_ranges), default=None)
        tail_max_bb = max((r["backbone_max_angstrom"] for r in tail_drift_ranges), default=None)
        refined_drift = {
            "heavy_atom_rmsd_angstrom": float(np.sqrt(np.mean(np.square(drift_all)))),
            "heavy_atom_mean_displacement_angstrom": float(np.mean(drift_all)),
            "heavy_atom_max_displacement_angstrom": float(np.max(drift_all)),
            "protein_backbone_mean_angstrom": float(np.mean(drift_bb)),
            "protein_backbone_max_angstrom": float(np.max(drift_bb)),
            "protein_sidechain_mean_angstrom": float(np.mean(drift_sc)),
            "protein_sidechain_max_angstrom": float(np.max(drift_sc)),
            "ligand_heavy_rmsd_angstrom": ligand_rmsd,
            "ligand_heavy_max_displacement_angstrom": ligand_max,
            "ligand_centroid_shift_angstrom": ligand_centroid_shift,
            "resolved_region_mean_angstrom": float(np.mean(resolved_drift_acc)),
            "resolved_region_max_angstrom": float(np.max(resolved_drift_acc)),
            "unresolved_region_mean_angstrom": float(np.mean(drift_unres)) if drift_unres else None,
            "unresolved_region_max_angstrom": float(np.max(drift_unres)) if drift_unres else None,
            "unresolved_region_drift": loop_drift_ranges,
            "loop_drift": {
                "ranges": loop_drift_ranges,
                "max_all_atom_angstrom": loop_max_all,
                "max_backbone_angstrom": loop_max_bb,
                "tighter_unresolved_restraint_scope": "declared unresolved loop/terminal-ALA398 ranges only",
            },
            "terminal_tail_drift": {
                "ranges": tail_drift_ranges,
                "max_all_atom_angstrom": tail_max_all,
                "max_backbone_angstrom": tail_max_bb,
                "executed_tighter_unresolved_restraint_included": False,
                "note": "BACE1 unobserved terminal tails label 1-17 and 409-416 were omitted from the executed tighter unresolved-region restraint set; only global backbone N/CA/C/O sd=0.5 A applied and sidechains were unrestrained.",
            },
            "per_residue_max_drift_angstrom": per_res_max,
            "moved_atom_count": sum(1 for e in out_entries if e["moved"]),
            "unmoved_atom_count": sum(1 for e in out_entries if not e["moved"]),
            "hydrogen_count_full_atom_pose": hydrogen_count,
            "terminal_oxt_in_full_atom_pose": True,
        }
        # validation
        val_unref = load_validation_state(raw_dir, slot, "unrefined", pdb_id, input_sha)
        val_ref = load_validation_state(raw_dir, slot, "refined", pdb_id, refined_sha)
        cat_unref = build_category_block(slot, pdb_id, "unrefined", input_desc, val_unref, None, input_desc)
        cat_ref = build_category_block(slot, pdb_id, "refined", refined_desc, val_ref, refined_drift, input_desc)
        categories = {}
        for cat in CATEGORIES:
            u, r = cat_unref[cat], cat_ref[cat]
            delta = numeric_delta(u, r)
            if cat == "observed_predicted_displacement":
                alias = {
                    "deposited_ca_rmsd_refined_minus_unrefined": r["deposited_alignment"]["receptor_ca_kabsch_rmsd_angstrom"] - u["deposited_alignment"]["receptor_ca_kabsch_rmsd_angstrom"],
                    "ligand_primary_rmsd_refined_minus_unrefined": r["deposited_alignment"]["ligand_primary_optimal_o11_o12_rmsd_angstrom"] - u["deposited_alignment"]["ligand_primary_optimal_o11_o12_rmsd_angstrom"],
                    "ligand_primary_max_deviation_refined_minus_unrefined": r["deposited_alignment"]["ligand_primary_optimal_o11_o12_max_deviation_angstrom"] - u["deposited_alignment"]["ligand_primary_optimal_o11_o12_max_deviation_angstrom"],
                    "ligand_centroid_distance_refined_minus_unrefined": r["deposited_alignment"]["ligand_centroid_distance_angstrom"] - u["deposited_alignment"]["ligand_centroid_distance_angstrom"],
                    "catalytic_dyad_max_abs_difference_refined_minus_unrefined": r["catalytic_dyad"]["max_abs_difference_angstrom"] - u["catalytic_dyad"]["max_abs_difference_angstrom"],
                    "required_contacts_recovered_refined_minus_unrefined": r["required_catalytic_contacts"]["recovered"] - u["required_catalytic_contacts"]["recovered"],
                    "native_contact_min_recovered_fraction_refined_minus_unrefined": min(v["recovered_fraction"] for v in r["native_contact_recovery"].values()) - min(v["recovered_fraction"] for v in u["native_contact_recovery"].values()),
                    "pocket_contact_pairs_refined_minus_unrefined": r["pocket_plausibility"]["receptor_ligand_atom_pairs_le_4_5A"] - u["pocket_plausibility"]["receptor_ligand_atom_pairs_le_4_5A"],
                    "pocket_clash_pairs_refined_minus_unrefined": r["pocket_plausibility"]["receptor_ligand_clash_pairs_lt_2_2A"] - u["pocket_plausibility"]["receptor_ligand_clash_pairs_lt_2_2A"],
                    "pocket_min_distance_refined_minus_unrefined": r["pocket_plausibility"]["min_receptor_ligand_heavy_atom_distance_angstrom"] - u["pocket_plausibility"]["min_receptor_ligand_heavy_atom_distance_angstrom"],
                }
                delta.update(alias)
            categories[cat] = {"unrefined": u, "refined": r, "delta": delta, "status": "checked"}
        paired_slots[slot] = {
            "slot_id": slot, "pdb_id": pdb_id, "target": target_name, "input_seed": seed,
            "input_prediction_sha256": input_sha, "refined_output_sha256": refined_sha,
            "categories": categories,
            "selection_policy": "No selection by native RMSD, native contacts, confidence, or Rosetta score; all four refined outputs retained.",
            "geometry_improvement_is_not_experimental_accuracy": True,
            "status": "paired_validation_complete",
        }
        validation_checks[slot] = {
            "schema": "bace-esmfold2-refinement-paired-slot/1",
            "unrefined": {"model_sha256": input_sha, "summary_sha256": sha(raw_dir / "validation" / slot / "unrefined/cctbx-summary.json")},
            "refined": {"model_sha256": refined_sha, "summary_sha256": sha(raw_dir / "validation" / slot / "refined/cctbx-summary.json")},
        }
        oxt_records = [{
            "chain": oxt[0]["chain"], "label_seq": EXPECTED_PROTEIN_RESIDUES[pdb_id],
            "auth_seq": EXPECTED_PROTEIN_RESIDUES[pdb_id] + target_offset,
            "resname": oxt[0]["comp"], "atom": "OXT", "element": "O",
            "xyz": [float(round(float(v), 3)) for v in oxt[0]["xyz"]],
            "origin": "non_input_terminal_atom", "non_input": True,
            "in_full_atom_trace": True, "excluded_from_refined_cif": True,
        }]
        ledger_slots[slot] = {
            "pdb_id": pdb_id, "target": target_name,
            "input_prediction_sha256": input_sha, "refined_output_sha256": refined_sha,
            "input_heavy_atom_count": len(in_atoms), "output_heavy_atom_count": len(out_entries),
            "heavy_atom_inventory_exact": True,
            "source_origin_counts": {"predicted_hypothesis": len(out_entries)},
            "output_origin_counts": {
                "predicted_hypothesis": sum(1 for e in out_entries if e["output_origin"] == "predicted_hypothesis"),
                "relaxed": sum(1 for e in out_entries if e["output_origin"] == "relaxed"),
            },
            "drift_region_counts": {
                region: sum(1 for e in out_entries if e["drift_region"] == region)
                for region in ("resolved_region", "unresolved_loop_or_declared_unresolved", "terminal_unobserved_tail", "ligand_66F")
            },
            "loop_drift": refined_drift["loop_drift"],
            "terminal_tail_drift": refined_drift["terminal_tail_drift"],
            "hydrogen_count_full_atom_pose": hydrogen_count,
            "hydrogen_groups": hydrogen_entries,
            "terminal_oxt_in_full_atom_trace": oxt[0]["resseq"],
            "terminal_oxt_excluded_from_refined_cif": True,
            "terminal_oxt_atoms": oxt_records,
            "never_observed_deposited": True,
            "output_atoms": out_entries,
        }
        trial = entries_by_slot[slot]
        scores = trial["scores"]
        slot_inventory[slot] = {
            "slot_id": slot, "pdb_id": pdb_id, "target": target_name, "input_seed": seed,
            "input_prediction_path": inp_pin.get("repo_relative_path", inp_pin.get("path")),
            "input_prediction_sha256": input_sha,
            "refined_output_path": refined_rel, "refined_output_sha256": refined_sha,
            "refined_output_bytes": raw_artifacts[refined_rel]["bytes"],
            "trial_status": trial["status"],
            "technical_failure": trial["technical_failure"],
            "attempt_number": 1,
            "resource_usage": {
                "wall_seconds": trial["wall_seconds"],
                "limits": trial["wrapper"]["limits"],
                "peak_rss_anon_bytes": trial["wrapper"]["peak_rss_anon_bytes"],
                "peak_vm_rss_bytes": trial["wrapper"]["peak_vm_rss_bytes"],
                "peak_vm_peak_bytes": trial["wrapper"]["peak_vm_peak_bytes"],
                "returncode": trial["wrapper"]["returncode"],
                "terminated_reason": trial["wrapper"]["terminated_reason"],
                "timed_out": trial["wrapper"]["timed_out"],
                "memory_limit_exceeded": trial["wrapper"]["memory_limit_exceeded"],
            },
            "score_before_minimization": scores["score_before_minimization"],
            "score_after_minimization": scores["score_after_minimization"],
            "score_delta": scores["score_delta"],
            "scorefunction": scores["scorefunction"],
            "scorefunction_sha256": scores["scorefunction_sha256"],
            "constraint_counts": scores["constraint_counts"],
            "restraint_sd_angstrom": scores["restraint_sd_angstrom"],
            "disulfides": scores["disulfides"],
            "ligand_heavy_atom_count": 28,
            "ligand_hydrogen_count": 17,
            "ligand_isomeric_inchikey": EXPECTED_ISOMERIC_INCHIKEY,
            "ligand_rdkit_isomeric_inchikey": val_ref["ligand_rdkit"]["isomeric_inchikey_from_coordinates_3d"],
            "plddt_b_factor_copied_from_input": True,
            "pLDDT_PAE_linked_not_accuracy_evidence": True,
            "geometry_summary": {
                "input_vs_refined_heavy_atom_rmsd_angstrom": refined_drift["heavy_atom_rmsd_angstrom"],
                "input_vs_refined_heavy_atom_max_displacement_angstrom": refined_drift["heavy_atom_max_displacement_angstrom"],
                "protein_backbone_max_drift_angstrom": refined_drift["protein_backbone_max_angstrom"],
                "ligand_heavy_rmsd_angstrom": refined_drift["ligand_heavy_rmsd_angstrom"],
                "ligand_centroid_shift_angstrom": refined_drift["ligand_centroid_shift_angstrom"],
                "unresolved_region_max_drift_angstrom": refined_drift["loop_drift"]["max_all_atom_angstrom"],
                "loop_unresolved_max_all_atom_drift_angstrom": refined_drift["loop_drift"]["max_all_atom_angstrom"],
                "loop_unresolved_max_backbone_drift_angstrom": refined_drift["loop_drift"]["max_backbone_angstrom"],
                "terminal_tail_max_all_atom_drift_angstrom": refined_drift["terminal_tail_drift"]["max_all_atom_angstrom"],
                "terminal_tail_max_backbone_drift_angstrom": refined_drift["terminal_tail_drift"]["max_backbone_angstrom"],
                "terminal_tail_tight_restraints_executed": False,
                "loop_drift": refined_drift["loop_drift"],
                "terminal_tail_drift": refined_drift["terminal_tail_drift"],
                "unresolved_region_drift": refined_drift["unresolved_region_drift"],
                "clashscore_unrefined": cat_unref["all_atom_clashes"]["clashscore2"]["clashscore"],
                "clashscore_refined": cat_ref["all_atom_clashes"]["clashscore2"]["clashscore"],
                "clashscore_delta": cat_ref["all_atom_clashes"]["clashscore2"]["clashscore"] - cat_unref["all_atom_clashes"]["clashscore2"]["clashscore"],
                "combined_restraints_bonds_outliers_unrefined": cat_unref["bonds"]["num_outliers"],
                "combined_restraints_bonds_outliers_refined": cat_ref["bonds"]["num_outliers"],
                "combined_restraints_angles_outliers_unrefined": cat_unref["angles"]["num_outliers"],
                "combined_restraints_angles_outliers_refined": cat_ref["angles"]["num_outliers"],
                "ramachandran_outliers_unrefined": cat_unref["ramachandran"]["ramalyze"]["num_outliers"],
                "ramachandran_outliers_refined": cat_ref["ramachandran"]["ramalyze"]["num_outliers"],
                "mp_geo_bond_outlier_lines_unrefined": cat_unref["bonds"]["mp_geo_bond_outlier_line_count"],
                "mp_geo_bond_outlier_lines_refined": cat_ref["bonds"]["mp_geo_bond_outlier_line_count"],
                "mp_geo_angle_outlier_lines_unrefined": cat_unref["angles"]["mp_geo_angle_outlier_line_count"],
                "mp_geo_angle_outlier_lines_refined": cat_ref["angles"]["mp_geo_angle_outlier_line_count"],
                "mp_geo_combined_outlier_lines_unrefined": cat_unref["bonds"]["mp_geo_combined_outlier_line_count"],
                "mp_geo_combined_outlier_lines_refined": cat_ref["bonds"]["mp_geo_combined_outlier_line_count"],
                "ligand_cctbx_bonds_over_4esd_unrefined": cat_unref["ligand"]["bonds_over_4esd"],
                "ligand_cctbx_bonds_over_4esd_refined": cat_ref["ligand"]["bonds_over_4esd"],
                "ligand_cctbx_outlier_counts_unrefined": cat_unref["ligand"]["cctbx_ligand_outlier_counts"],
                "ligand_cctbx_outlier_counts_refined": cat_ref["ligand"]["cctbx_ligand_outlier_counts"],
                "ligand_cctbx_angles_over_4esd_unrefined": cat_unref["ligand"]["angles_over_4esd"],
                "ligand_cctbx_angles_over_4esd_refined": cat_ref["ligand"]["angles_over_4esd"],
                "refined_ligand_geometry_clean": cat_ref["ligand"]["ligand_geometry_clean"],
                "refined_ligand_geometry_cleanliness": cat_ref["ligand"]["geometry_cleanliness"],
                "residual_refined_ligand_geometry_blocker": not bool(cat_ref["ligand"]["ligand_geometry_clean"]),
                "deposited_receptor_ca_rmsd_unrefined": cat_unref["observed_predicted_displacement"]["deposited_alignment"]["receptor_ca_kabsch_rmsd_angstrom"],
                "deposited_receptor_ca_rmsd_refined": cat_ref["observed_predicted_displacement"]["deposited_alignment"]["receptor_ca_kabsch_rmsd_angstrom"],
                "deposited_ligand_primary_rmsd_unrefined": cat_unref["observed_predicted_displacement"]["deposited_alignment"]["ligand_primary_optimal_o11_o12_rmsd_angstrom"],
                "deposited_ligand_primary_rmsd_refined": cat_ref["observed_predicted_displacement"]["deposited_alignment"]["ligand_primary_optimal_o11_o12_rmsd_angstrom"],
                "catalytic_dyad_max_abs_difference_unrefined": cat_unref["observed_predicted_displacement"]["catalytic_dyad"]["max_abs_difference_angstrom"],
                "catalytic_dyad_max_abs_difference_refined": cat_ref["observed_predicted_displacement"]["catalytic_dyad"]["max_abs_difference_angstrom"],
                "required_catalytic_contacts_recovered_unrefined": cat_unref["observed_predicted_displacement"]["required_catalytic_contacts"]["recovered"],
                "required_catalytic_contacts_recovered_refined": cat_ref["observed_predicted_displacement"]["required_catalytic_contacts"]["recovered"],
                "required_catalytic_contacts_total": cat_ref["observed_predicted_displacement"]["required_catalytic_contacts"]["total"],
                "pocket_clash_pairs_unrefined": cat_unref["observed_predicted_displacement"]["pocket_plausibility"]["receptor_ligand_clash_pairs_lt_2_2A"],
                "pocket_clash_pairs_refined": cat_ref["observed_predicted_displacement"]["pocket_plausibility"]["receptor_ligand_clash_pairs_lt_2_2A"],
            },
        }
        geometry_summary[slot] = slot_inventory[slot]["geometry_summary"]

    # ledgers + paired validation + inventory docs
    atom_origin_ledger = {
        "schema": "reversible-iris-color-change/bace-esmfold2-refinement-atom-origin-ledger/1",
        "extension_version": "wave16-refinement-origin-extension/2",
        "vocabulary": ["predicted_hypothesis", "relaxed", "H"],
        "never_relabel_observed_deposited": True,
        "observed_deposited_used_for_prediction_atoms": False,
        "moved_rule": origin_doc["moved_rule"],
        "slots": ledger_slots,
    }
    paired_validation = {
        "schema": "reversible-iris-color-change/bace-esmfold2-refinement-paired-validation/1",
        "date": DATE,
        "alignment_frame": "Receptor chain-A C-alpha Kabsch superposition of model label_seq 1..N onto deposited observed chain-A C-alpha atoms using the deposited label_seq->auth_seq mapping and highest-occupancy then blank-before-alphabetical altloc selection; the transform is applied to the entire model before ligand, dyad and native-contact measurements. Primary ligand and native-contact metrics use optimal O11/O12 sulfone-oxygen mapping; same-name values are auxiliary only.",
        "profile": "Identical paired CCTBX/MMTBX validation on each unrefined ESMFold2 input and every refined output; modern ramalyze/rotalyze/cbetadev/chiral_validation/omegalyze/cablam/rama_z/mp_geo/five-class combined restraints/Clashscore2 with ignore_missing_restraints=False and explicit fail-closed Reduce2 preflight; legacy holton aggregate not used as a gate.",
        "categories": CATEGORIES,
        "category_count": 15,
        "legacy_holton_aggregate_gate_used": False,
        "reduce2_ignore_missing_restraints": False,
        "rdkit_isomeric_inchikey_expected": EXPECTED_ISOMERIC_INCHIKEY,
        "original_plddt_pae_linked_not_accuracy_evidence": True,
        "selection_policy": "No selection by native RMSD, native contacts, confidence, or Rosetta score; all four refined outputs retained; geometry improvement is not experimental accuracy and cannot clear blockers.",
        "validation_source_checks": validation_checks,
        "slots": paired_slots,
    }

    # historical preservation
    historical = {
        "schema": "reversible-iris-color-change/bace-esmfold2-refinement-historical-preservation/1",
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
        "wave15_esmfold2_raw": tree_record(WAVE15_RAW),
        "wave15_esmfold2_run": tree_record(WAVE15_RUN),
        "wave13_receipt_sha256": sha(WAVE13 / "receipt.json"),
        "wave14_receipt_sha256": sha(WAVE14 / "receipt.json"),
        "expanded_donor_receipt_sha256": sha(EXPANDED_RUN / "receipt.json"),
        "human_iris_receipt_sha256": sha(HUMAN_RUN / "receipt.json"),
        "wave15_esmfold2_receipt_sha256": sha(WAVE15_RUN / "receipt.json"),
        "wave13_blocker_count": 19,
        "wave13_blockers_source": "analysis/bace-receptor-state-policy-run-2026-12-16/blockers.json",
        "wave13_blockers_sha256": sha(WAVE13_BLOCKERS),
        "wave13_blocker_codes": [b["code"] for b in blockers_doc["blockers"]],
        "all_19_wave13_blockers_unresolved": True,
        "wave13_blockers_resolved_by_refinement_count": 0,
        "unresolved_donor_modeling_limitations_retained": True,
        "native_redocking_gates_relaxed": False,
        "historical_artifacts_modified": False,
        "unified_wave_accounting": {
            "historical_runs": 14,
            "historical_outputs": 85,
            "historical_tracked_input_pins": 21,
            "additive_wave16_refinement_receipt": True,
            "included_in_unified_numerical_wave_count": False,
            "unified_wave_receipt_counts_modified": False,
            "prior_wave15_additive_lanes_unchanged": True,
        },
        "prior_wave15_refinement_lanes_unchanged": True,
    }
    failure_doc = {
        "schema": "reversible-iris-color-change/bace-esmfold2-refinement-failure-retention/1",
        "date": DATE,
        "raw_failure_retention": {"path": "provenance/failure_retention.json",
                                  "bytes": raw_artifacts["provenance/failure_retention.json"]["bytes"],
                                  "sha256": raw_artifacts["provenance/failure_retention.json"]["sha256"]},
        "attempts_per_slot": 1, "retries_allowed": False, "retry_count": 0,
        "excluded_esmfold_failure_slots": contract["excluded_esmfold_failures"],
        "preflight_failed_attempt_history": failure_raw["preflight_failed_attempt_history"],
        "preflight_failed_checks_count": failure_raw["preflight_failed_attempt_history"]["failed_count"],
        "preflight_failed_check_ids": failure_raw["preflight_failed_attempt_history"]["failed_attempt_ids"],
        "preflight_failed_cause": failure_raw["preflight_failed_attempt_history"]["cause"],
        "refinement_attempt_statuses": failure_raw["refinement_attempt_statuses"],
        "successful_slot_count": 4,
        "technical_failed_attempt_count": 0,
        "not_attempted_total_budget_count": 0,
        "all_attempts_retained": True,
        "partial_outputs_retained": True,
        "nonselected_outputs_retained": True,
        "selection_performed": False,
        "failed_or_partial_artifacts": failure_raw["failed_or_partial_artifacts"],
        "note": failure_raw["preflight_failed_attempt_history"]["note"],
    }
    slot_inventory_doc = {
        "schema": "reversible-iris-color-change/bace-esmfold2-refinement-slot-inventory/1",
        "date": DATE,
        "packet": PACKET,
        "slots_order": [s[0] for s in SLOTS],
        "slots": slot_inventory,
        "paired_validation_file": "paired_validation.json",
        "atom_origin_ledger_file": "atom_origin_ledger.json",
    }
    # contract/input/environment source provenance
    source = {
        "schema": "reversible-iris-color-change/bace-esmfold2-refinement-source-provenance/1",
        "date": DATE,
        "packet": PACKET,
        "authorization": contract["authorization"],
        "contract": {
            "raw_path": "provenance/contract.json", "bytes": raw_artifacts["provenance/contract.json"]["bytes"],
            "sha256": raw_artifacts["provenance/contract.json"]["sha256"],
            "markdown_raw_path": "provenance/CONTRACT.md",
            "markdown_sha256": raw_artifacts["provenance/CONTRACT.md"]["sha256"],
        },
        "external_root": EXTERNAL_ROOT,
        "external_root_untouched_prior_roots": env_doc["prior_external_roots_untouched"],
        "environment": env_doc,
        "inputs": inputs_doc,
        "preflight": {
            "status": preflight["status"],
            "attempt_count": preflight["attempt_count"],
            "passed_count": preflight["passed_count"],
            "failed_count": preflight["failed_count"],
            "attempt_ids": [a["attempt_id"] for a in preflight["attempts"]],
            "tiny_fixture_passed": preflight["checks"]["tiny_fixture"]["status"] == "passed",
            "bace_7D2V_read_score_passed": preflight["checks"]["bace_7D2V_read_score"]["status"] == "passed",
            "bace_7D5B_read_score_passed": preflight["checks"]["bace_7D5B_read_score"]["status"] == "passed",
            "failed_attempt_history_retained": "preflight/attempt1-failed/attempts.json",
            "failed_attempt_history": failure_raw["preflight_failed_attempt_history"],
        },
        "validation_artifacts": {
            "indexed_artifact_count": indexed_validation_artifacts,
            "raw_validation_artifact_count": len(raw_validation_files),
            "complete": True,
            "raw_validation_directories_exact": True,
        },
        "protocol": contract["protocol"],
        "claim_boundary": "Four static bounded restrained-minimization coordinate outputs from four ESMFold2 BACE hypotheses plus paired CCTBX validity evidence only. Not experimental accuracy, not docking-ready, no docking, no eligible receptor state, no candidate promotion, no clinical/affinity/selectivity/PK/safety/reversibility/dosing/human-use claim; all 19 Wave13 blockers retained; native redocking gates not relaxed.",
        "chemistry_caveat": "The 66F ligand uses the neutral CCD protomer (28 heavy + 17 H) and inherited CCD/geostd connectivity; no protonation or tautomer change was sampled; RDKit recomputation proves isomeric identity from coordinates only.",
        "selection": {
            "selection_performed": False,
            "native_rmsd_used": False, "native_contacts_used": False,
            "confidence_used": False, "rosetta_score_used": False,
            "all_four_refined_outputs_retained": True,
        },
        "plddt_pae_note": "Original ESMFold2 pLDDT B-factors are copied to refined.cif and original pLDDT/PAE arrays remain linked via provenance/inputs.json; confidence is not accuracy evidence.",
        "alignment_frame": paired_validation["alignment_frame"],
        "validation_profile": paired_validation["profile"],
        "atom_origin_extension": origin_doc,
        "runtime": {
            "total_trial_wall_seconds": trial_index["total_trial_wall_seconds"],
            "total_driver_seconds": trial_index["total_driver_seconds"],
            "per_trial_wall_seconds": {s: entries_by_slot[s]["wall_seconds"] for s, *_ in SLOTS},
            "limits": contract["resource_limits"],
        },
        "reporting_corrections": {
            "preflight_attempt1_failure": failure_raw["preflight_failed_attempt_history"]["note"],
            "preflight_attempt1_counts": {"attempt_count": 14, "passed_count": 11, "failed_count": 3,
                                           "failed_attempt_ids": failure_raw["preflight_failed_attempt_history"]["failed_attempt_ids"],
                                           "cause": failure_raw["preflight_failed_attempt_history"]["cause"],
                                           "tiny_post_minimization_output": True,
                                           "bace_read_score_minimized": False},
            "ligand_REMAP_fix": "The PyRosetta-emitted REMAP_PDB_ATOM_NAMES directive was removed before freezing because preflight coordinate preservation showed it swapped O11/O12 on load; with the pinned params all 28 ligand heavy atoms preserve input coordinates exactly.",
            "terminal_tail_restraint_truth": "BACE1 unobserved terminal tails label 1-17 and 409-416 were omitted from the executed tighter unresolved-region restraint set; only global backbone N/CA/C/O sd=0.5 A applied; drift is reported separately from loop/declared-unresolved drift.",
            "ligand_geometry_cleanliness": "CCTBX/geostd geometry/chirality and RDKit identity validator execution completed for all states; residual 66F dihedral/planarity outliers remain in refined outputs and geometry is explicitly not clean.",
            "validation_artifact_retention": "All 200 validation-indexed artifacts are committed under raw validation/ with matching bytes/SHA256.",
            "mp_geo_split": "mp_geo outlier lines are split into bond and angle restraint-class counts plus a named combined total.",
            "oxt_records": "Explicit terminal OXT atom records with full-atom-trace coordinates and origin non_input_terminal_atom are in the atom-origin ledger; OXT is excluded from refined.cif.",
        },
        "historical_preservation_file": "historical_preservation.json",
        "failure_retention_file": "failure_retention.json",
    }
    # claim flags and receipt
    flags = {
        "docking_eligible": False, "eligible_states": 0, "docking_executed": False,
        "candidate_promotion_allowed": False, "all_19_wave13_blockers_unresolved": True,
        "wave13_blockers_resolved_count": 0, "synthetic_criterion_owner_approved": False,
        "owner_approved_rmsd_threshold": False, "native_redocking_gates_relaxed": False,
        "geometry_improvement_is_not_experimental_accuracy": True,
        "confidence_is_not_accuracy": True, "no_model_called_docking_ready": True,
        "docking_ready_model_count": 0,
        "affinity_claim": False, "bace_selectivity_claim": False, "pk_claim": False,
        "safety_claim": False, "reversibility_claim": False, "dosing_or_regimen_claim": False,
        "clinical_claim": False, "human_use_claim": False, "iris_efficacy_claim": False,
        "experimental_pose_confirmation_claim": False, "dynamics_claim": False,
        "protonation_change_claim": False, "tautomer_change_claim": False,
        "static_refined_models_only": True,
        "esmfold2_predictions_are_hypotheses_not_observed": True,
        "observed_deposited_atom_origin_used": False,
        "no_ligand_sampling_or_docking": True, "no_repacking_or_fastrelax": True,
        "no_cartesian_ensemble_expansion": True, "no_loop_rebuilding": True,
        "no_deposited_coordinate_restraints": True, "neutral_ccd_protomer_only": True,
        "original_plddt_pae_linked": True,
        "refined_ligand_geometry_clean": False, "ligand_geometry_outliers_remain": True,
        "geometry_cleanliness_blocker": True,
    }
    all_refined_ligand_geometry_clean = all(
        slot_inventory[slot]["geometry_summary"]["refined_ligand_geometry_clean"] for slot in slot_inventory
    )
    if all_refined_ligand_geometry_clean:
        flags["refined_ligand_geometry_clean"] = True
        flags["ligand_geometry_outliers_remain"] = False
        flags["geometry_cleanliness_blocker"] = False
    blockers_retained = []
    for b in blockers_doc["blockers"]:
        row = dict(b)
        row["resolved_by_wave16_refinement"] = False
        row["retained"] = True
        blockers_retained.append(row)
    require(len(blockers_retained) == 19, "retained blocker count drift")

    # receipt assembled after writing docs (outputs pins)
    receipt: dict[str, Any] = {
        "schema": "reversible-iris-color-change/bace-esmfold2-refinement-receipt/1",
        "packet": PACKET,
        "status": STATUS,
        "date": DATE,
        "base_commit": BASE_COMMIT,
        "branch": BRANCH,
        "external_root": EXTERNAL_ROOT,
        "contract_sha256": raw_artifacts["provenance/contract.json"]["sha256"],
        "authorization": contract["authorization"],
        "scope": contract["scope"],
        "inputs": inputs_doc["inputs"],
        "excluded_esmfold_failure_slots": contract["excluded_esmfold_failures"],
        "preflight": {
            "status": preflight["status"],
            "attempt_count": preflight["attempt_count"],
            "passed_count": preflight["passed_count"],
            "failed_count": preflight["failed_count"],
            "attempt_ids": [a["attempt_id"] for a in preflight["attempts"]],
            "tiny_fixture_passed": preflight["checks"]["tiny_fixture"]["status"] == "passed",
            "bace_7D2V_read_score_passed": preflight["checks"]["bace_7D2V_read_score"]["status"] == "passed",
            "bace_7D5B_read_score_passed": preflight["checks"]["bace_7D5B_read_score"]["status"] == "passed",
            "failed_attempt_history_retained": True,
            "failed_attempt_history": failure_raw["preflight_failed_attempt_history"],
        },
        "settings": {
            "protocol_id": contract["protocol"]["protocol_id"],
            "seed": contract["protocol"]["seed"],
            "seed_options": contract["protocol"]["seed_options"],
            "scorefunction": env_doc["scorefunction"],
            "coordinate_constraint_weight": 1.0,
            "restraint_sd_angstrom": contract["protocol"]["restraints"],
            "minimizer": contract["protocol"]["minimizer"],
            "prohibited_operations": contract["protocol"]["prohibited_operations"],
            "attempts_per_slot": 1, "retries_allowed": False, "retry_count": 0,
            "disulfide_pairs_label": contract["protocol"]["disulfide_pairs_label"],
            "unresolved_regions": contract["protocol"]["unresolved_regions"],
            "resource_limits": contract["resource_limits"],
        },
        "refinement_results": {
            "slots": slot_inventory,
            "successful_refined_output_count": 4,
            "maximum_refined_outputs": 4,
            "technical_failed_trial_count": 0,
            "not_attempted_total_budget_count": 0,
            "total_trial_wall_seconds": trial_index["total_trial_wall_seconds"],
            "geometry_findings": geometry_summary,
            "no_selection_by_native_rmsd_contacts_confidence_or_rosetta_score": True,
            "geometry_improvement_is_not_experimental_accuracy": True,
            "geometry_cleanliness": {
                "refined_ligand_geometry_clean": False,
                "geometry_cleanliness_blocker": True,
                "validator_execution_is_not_geometry_cleanliness": True,
                "residual_refined_66F_outlier_counts": {
                    slot: slot_inventory[slot]["geometry_summary"]["ligand_cctbx_outlier_counts_refined"]
                    for slot, *_ in SLOTS
                },
                "paired_66F_outlier_counts": {
                    slot: {
                        "unrefined": slot_inventory[slot]["geometry_summary"]["ligand_cctbx_outlier_counts_unrefined"],
                        "refined": slot_inventory[slot]["geometry_summary"]["ligand_cctbx_outlier_counts_refined"],
                    } for slot, *_ in SLOTS
                },
                "terminal_tail_tight_restraints_executed": False,
                "terminal_tail_drift_summary": {
                    slot: {
                        "max_all_atom_angstrom": slot_inventory[slot]["geometry_summary"]["terminal_tail_max_all_atom_drift_angstrom"],
                        "max_backbone_angstrom": slot_inventory[slot]["geometry_summary"]["terminal_tail_max_backbone_drift_angstrom"],
                        "executed_tighter_unresolved_restraint_included": False,
                    } for slot, *_ in SLOTS
                },
                "loop_drift_summary": {
                    slot: {
                        "max_all_atom_angstrom": slot_inventory[slot]["geometry_summary"]["loop_unresolved_max_all_atom_drift_angstrom"],
                        "max_backbone_angstrom": slot_inventory[slot]["geometry_summary"]["loop_unresolved_max_backbone_drift_angstrom"],
                    } for slot, *_ in SLOTS
                },
            },
        },
        "cap_accounting": {
            "global_model_cap": 30,
            "prior_consumed_model_slots": 6,
            "planned_refinement_slots": 4,
            "attempted_refinement_slots": 4,
            "successful_refinement_slots": 4,
            "consumed_total_if_attempted_formula": "6 + attempted_refinement_slots",
            "consumed_total": 10,
            "remaining_global_cap": 20,
            "max_refined_outputs": 4,
            "attempts_per_slot": 1,
            "retries_allowed": False,
            "retry_count": 0,
            "expected_remaining_if_all_attempted": 20,
            "total_budget_exhaustion_status": "NOT_ATTEMPTED_TOTAL_BUDGET",
        },
        "paired_validation": {
            "file": "paired_validation.json",
            "category_count": 15,
            "categories": CATEGORIES,
            "all_slots_paired_validation_complete": True,
            "reduce2_ignore_missing_restraints": False,
            "legacy_holton_aggregate_gate_used": False,
            "rdkit_isomeric_identity_recomputed": True,
            "ligand_isomeric_inchikey": EXPECTED_ISOMERIC_INCHIKEY,
            "original_plddt_pae_linked_not_accuracy_evidence": True,
            "no_hard_geometry_gate_or_accuracy_claim": True,
        },
        "atom_origin_ledger": {
            "file": "atom_origin_ledger.json",
            "extension_version": "wave16-refinement-origin-extension/2",
            "vocabulary": ["predicted_hypothesis", "relaxed", "H"],
            "never_relabel_observed_deposited": True,
            "observed_deposited_used_for_prediction_atoms": False,
            "per_slot_counts": {
                slot: {
                    "input_heavy_atom_count": ledger_slots[slot]["input_heavy_atom_count"],
                    "output_heavy_atom_count": ledger_slots[slot]["output_heavy_atom_count"],
                    "output_origin_counts": ledger_slots[slot]["output_origin_counts"],
                    "hydrogen_count_full_atom_pose": ledger_slots[slot]["hydrogen_count_full_atom_pose"],
                    "terminal_oxt_excluded_from_refined_cif": True,
                    "terminal_oxt_entries": len(ledger_slots[slot]["terminal_oxt_atoms"]),
                    "drift_region_counts": ledger_slots[slot]["drift_region_counts"],
                } for slot, *_ in SLOTS
            },
        },
        "claim_flags": flags,
        "docking_eligible": False,
        "eligible_states": 0,
        "docking_executed": False,
        "candidate_promotion_allowed": False,
        "all_19_wave13_blockers_unresolved": True,
        "wave13_blockers_resolved_count": 0,
        "synthetic_criterion_owner_approved": False,
        "owner_approved_rmsd_threshold": False,
        "native_redocking_gates_relaxed": False,
        "refined_ligand_geometry_clean": False,
        "ligand_geometry_outliers_remain": True,
        "geometry_cleanliness_blocker": True,
        "unchanged_redocking_gates": UNCHANGED_GATES,
        "wave13_independent_structural_blocker_count": 19,
        "wave13_blockers_retained": blockers_retained,
        "historical_preservation": {
            "file": "historical_preservation.json",
            "historical_artifacts_modified": False,
            "unified_wave_accounting": historical["unified_wave_accounting"],
            "prior_wave15_additive_lanes_unchanged": True,
        },
        "failure_retention": {"file": "failure_retention.json", "successful_slot_count": 4,
                              "technical_failed_attempt_count": 0, "not_attempted_total_budget_count": 0,
                              "all_attempts_retained": True, "selection_performed": False},
        "limitations": [
            "Refinement is restrained Cartesian minimization of four ESMFold2 structural hypotheses, not experimental structure determination.",
            "All four inputs are leakage-prone BACE1/BACE2 homologs relative to the ESMFold2.1 cutoff; geometry change is not accuracy validation.",
            "Original pLDDT/PAE remain linked confidence metadata, not accuracy evidence.",
            "No docking, PDBQT conversion, conformer generation, candidate promotion, affinity/selectivity/PK/safety/reversibility/dosing/clinical/human-use claim was made.",
            "All 19 Wave13 blockers remain unresolved; redocking gates and seeds are unchanged; no model is called docking-ready.",
            "No water atoms exist in the ESMFold2 inputs or refined outputs; water category is a no-waters-modeled check only.",
            "Terminal OXT and Rosetta-added hydrogens are present only in ros_minimized_full.pdb; refined.cif retains the exact input heavy-atom inventory, with explicit OXT records in the ledger labeled non_input_terminal_atom and excluded from refined.cif.",
            "Ligand geometry is not clean: refined 66F outputs retain residual CCTBX dihedral outliers (5,0,6,6) and planarity outliers (0,1,1,1) across the four slots; validator execution and identity/chirality checks are separate from geometry cleanliness and this remains an explicit blocker/limitation.",
            "BACE1 unobserved terminal tails label 1-17 (auth -22..-6) and 409-416 (auth 386..393) were omitted from the executed tighter unresolved-region restraint set; they received only global backbone N/CA/C/O sd=0.5 A restraint (sidechains unrestrained), and their drift is reported separately from loop drift (all-atom maxima 2.0827 and 1.6094 A; backbone maxima 0.2429 and 0.3669 A).",
        ],
        "analysis_sources": {rel: {"bytes": (repo_root / rel).stat().st_size, "sha256": sha(repo_root / rel)}
                             for rel in SOURCE_SCRIPTS if (repo_root / rel).is_file()},
    }
    docs = {
        "source_provenance.json": source,
        "slot_inventory.json": clean_float(slot_inventory_doc),
        "paired_validation.json": clean_float(paired_validation),
        "atom_origin_ledger.json": clean_float(atom_origin_ledger),
        "historical_preservation.json": clean_float(historical),
        "failure_retention.json": clean_float(failure_doc),
    }
    # report generated from receipt/docs
    def fmt_or_na(value, nd):
        return "n/a" if value is None else f"{value:.{nd}f}"
    lines = [
        "# Wave 16 bounded ESMFold2-to-PyRosetta 66F refinement report",
        "",
        f"Date: {DATE}. Branch: `{BRANCH}` from base `{BASE_COMMIT}`. Additive receipt outside unified 14 runs / 85 outputs / 21 input pins.",
        "",
        "## Authorization and boundary",
        contract["authorization"]["statement"] + " Docking is not authorized or executed; no candidate promotion. No clinical, affinity, selectivity, PK, safety, reversibility, dosing, or human-use claim is made. The 19 Wave13 blockers and all redocking gates remain unchanged.",
        "",
        "## Preflight (mandatory, before four BACE trials)",
        f"Final preflight status: `{preflight['status']}` ({preflight['passed_count']}/{preflight['attempt_count']} attempts passed). Retained attempt 1 history under `preflight/attempt1-failed/`: 11 passed / 3 failed checks (tiny_preflight, bace_7D2V_read_score, bace_7D5B_read_score), all three from the same AtomID JSON serialization defect (private `_root` AtomID not serialized); only tiny_preflight was post-minimization/output, while bace_7D2V_read_score and bace_7D5B_read_score failed in read/score-only mode without minimization or coordinate output. Exact cause: {failure_raw['preflight_failed_attempt_history']['cause']} Correction: pop `_root` before JSON serialization; final preflight passed 14/14. Tiny non-BACE 1CRN + 66F fixture passed sequence/heavy-atom inventory, explicit disulfides 3-40/4-32/16-26, 66F 28 heavy + 17 H, scoring, one MinMover/Cartesian minimization, PyRosetta output/readback, CCTBX parse readback and RDKit InChIKey `YHYKUSGACIYRML-KRWDZBQOSA-N`; 7D2V and 7D5B read/score-only inputs passed CCTBX `iotbx.cif_as_pdb` bridge, inventory, explicit disulfides, 66F CCTBX/geostd and RDKit chemistry, and scoring without output.",
        "",
        "## Four bounded trials",
        "Exactly four inputs, one attempt each, `attempts_per_slot=1`, `retries_allowed=false`, `retry_count=0`, fixed seed `20261222`, scorefunction `ref2015_cart.wts` (sha256 `b2105111afb6329c5e47cad04c24b0e33b9e498639befe664c849aaceda5d097`), coordinate_constraint weight 1.0. Protein backbone N/CA/C/O restrained with harmonic sd 0.5 A; all 28 66F heavy atoms sd 0.1 A; declared unresolved-region heavy atoms sd 0.05 A. One MinMover (`cartesian=true`, `lbfgs_armijo_nonmonotone`, tolerance 0.01, max_iter 500). No FastRelax, repacking, docking, ensemble expansion, loop rebuilding, deposited-coordinate restraints, ligand sampling/translation, or protonation/tautomer change. Executed tighter unresolved-region restraint truth: only 7D2V label 180-191 and 7D5B label 164-170/274-275/311-317/386-386; BACE1 unobserved terminal tails label 1-17 and 409-416 were NOT in that tighter set and received only the global backbone N/CA/C/O sd=0.5 A restraint (sidechains unrestrained). Terminals tails drift is reported separately from loop drift; no retroactive restraint claim is made.",
    ]
    for slot, pdb_id, target_name, seed, isha, ibytes in SLOTS:
        inv = slot_inventory[slot]
        geo = inv["geometry_summary"]
        lig_u = geo["ligand_cctbx_outlier_counts_unrefined"]
        lig_r = geo["ligand_cctbx_outlier_counts_refined"]
        tail_all = fmt_or_na(geo["terminal_tail_max_all_atom_drift_angstrom"], 4)
        tail_bb = fmt_or_na(geo["terminal_tail_max_backbone_drift_angstrom"], 4)
        lines.append(
            f"- `{slot}` ({target_name} {pdb_id}): success, wall {inv['resource_usage']['wall_seconds']:.2f} s, "
            f"RssAnon peak {inv['resource_usage']['peak_rss_anon_bytes']} B, VmRSS peak {inv['resource_usage']['peak_vm_rss_bytes']} B; "
            f"input sha256 `{isha}`; refined sha256 `{inv['refined_output_sha256']}`. Score {inv['score_before_minimization']:.3f} -> {inv['score_after_minimization']:.3f}. "
            f"Input-vs-refined heavy-atom RMSD {geo['input_vs_refined_heavy_atom_rmsd_angstrom']:.4f} A; ligand heavy RMSD {geo['ligand_heavy_rmsd_angstrom']:.4f} A, centroid shift {geo['ligand_centroid_shift_angstrom']:.4f} A; "
            f"backbone max drift {geo['protein_backbone_max_drift_angstrom']:.4f} A; loop/declared-unresolved max all-atom drift {geo['loop_unresolved_max_all_atom_drift_angstrom']:.4f} A (backbone max {geo['loop_unresolved_max_backbone_drift_angstrom']:.4f} A); "
            f"terminal-tail max all-atom drift {tail_all} A (backbone max {tail_bb} A; executed tighter unresolved restraint included=false); "
            f"Clashscore2 {geo['clashscore_unrefined']:.3f} -> {geo['clashscore_refined']:.3f}; combined-restraint bonds outliers {geo['combined_restraints_bonds_outliers_unrefined']} -> {geo['combined_restraints_bonds_outliers_refined']}, angles outliers {geo['combined_restraints_angles_outliers_unrefined']} -> {geo['combined_restraints_angles_outliers_refined']}; "
            f"mp_geo outlier lines (bond/angle) {geo['mp_geo_bond_outlier_lines_unrefined']}/{geo['mp_geo_angle_outlier_lines_unrefined']} -> {geo['mp_geo_bond_outlier_lines_refined']}/{geo['mp_geo_angle_outlier_lines_refined']}. "
            f"Ligand CCTBX 66F paired outlier counts (unrefined->refined): bonds {lig_u['bonds']}->{lig_r['bonds']}, angles {lig_u['angles']}->{lig_r['angles']}, dihedrals {lig_u['dihedrals']}->{lig_r['dihedrals']}, chiralities {lig_u['chiralities']}->{lig_r['chiralities']}, planarities {lig_u['planarities']}->{lig_r['planarities']}; refined ligand geometry clean={geo['refined_ligand_geometry_clean']} (geometry cleanliness is distinct from validator execution). "
            f"RDKit InChIKey `{inv['ligand_rdkit_isomeric_inchikey']}`. Deposited-frame receptor CA RMSD {geo['deposited_receptor_ca_rmsd_unrefined']:.3f} -> {geo['deposited_receptor_ca_rmsd_refined']:.3f} A; deposited ligand primary RMSD {geo['deposited_ligand_primary_rmsd_unrefined']:.3f} -> {geo['deposited_ligand_primary_rmsd_refined']:.3f} A; catalytic dyad max |delta| {geo['catalytic_dyad_max_abs_difference_unrefined']:.3f} -> {geo['catalytic_dyad_max_abs_difference_refined']:.3f} A; required catalytic contacts {geo['required_catalytic_contacts_recovered_unrefined']}/{geo['required_catalytic_contacts_total']} -> {geo['required_catalytic_contacts_recovered_refined']}/{geo['required_catalytic_contacts_total']}; pocket heavy-atom clash pairs (<2.2 A) {geo['pocket_clash_pairs_unrefined']} -> {geo['pocket_clash_pairs_refined']}."
        )
        for region_name, region_block in [("loop/declared-unresolved", geo["loop_drift"]), ("terminal-unobserved-tail", geo["terminal_tail_drift"])]:
            for rr in region_block["ranges"]:
                tight_txt = "true" if region_name.startswith("loop") else "false"
                lines.append(
                    f"  - drift `{slot}` {region_name} label {rr['label_range'][0]}-{rr['label_range'][1]} "
                    f"(auth {rr['auth_range'][0]}..{rr['auth_range'][1]}, sequence {rr['sequence']}, atoms {rr['atom_count']}): "
                    f"all-atom mean {rr['all_atom_mean_angstrom']:.4f} / max {rr['all_atom_max_angstrom']:.4f} A; "
                    f"backbone mean {rr['backbone_mean_angstrom']:.4f} / max {rr['backbone_max_angstrom']:.4f} A; tighter-unresolved-restraint-executed={tight_txt}"
                )
    lines += [
        "",
        "## Cap accounting",
        "Global model cap 30; prior consumed 6; four attempted refinement slots consume four more; consumed total 10; remaining global cap 20; at most four refined outputs. Per-trial limits were 900 s wall, RssAnon <=8 GiB, VmRSS <=12 GiB, RLIMIT_AS 32 GiB, 0.25 s polling, 30 s wall grace; total trial wall "
        f"{trial_index['total_trial_wall_seconds']:.2f} s <= 3600 s. All four attempts succeeded; 0 technical failures; 0 NOT_ATTEMPTED_TOTAL_BUDGET.",
        "",
        "## Paired independent validation and geometry cleanliness",
        "Identical paired CCTBX/MMTBX validation was run on each unrefined input and refined output across all 15 categories: topology, continuity, closure, anchors, bonds, angles, chirality, cis-trans/omega, Ramachandran/rama_z, rotamer, Cbeta, all-atom clashes, ligand, water and observed/predicted displacement. Modern ramalyze/rotalyze/cbetadev/chiral_validation/omegalyze/cablam/rama_z/mp_geo/five-class combined restraints and Clashscore2 with `ignore_missing_restraints=False` were used with explicit fail-closed Reduce2 preflight; legacy holton aggregate was not used as a gate. All 15 paired categories completed for all eight states. Independent CCTBX geostd 66F geometry/chirality and mandatory RDKit isomeric identity validators executed for all eight states; topology/chirality identity checks and RDKit InChIKey `YHYKUSGACIYRML-KRWDZBQOSA-N` passed. Geometry is NOT clean: residual refined 66F CCTBX dihedral outliers are 5,0,6,6 and planarity outliers are 0,1,1,1 across the four slots (paired counts above); geometry cleanliness is an explicit blocker/limitation and validator execution is distinct from geometry cleanliness. Per-slot 15-category details, per-residue/loop and terminal-tail drift, ligand RMSD/centroid shift, catalytic dyad/contact descriptors and pocket clashes are in `paired_validation.json`; complete atom-origin ledger with `predicted_hypothesis`/`relaxed`/`H` origins plus explicit non-input terminal OXT records (`non_input_terminal_atom`, excluded from refined.cif) is in `atom_origin_ledger.json`; inputs are never relabeled `observed_deposited`. All geometry changes are descriptive only: no selection by native RMSD, native contacts, confidence or Rosetta score was made, and geometry improvement is not experimental accuracy and cannot clear blockers.",
        "",
        "## Required final flags",
        "`docking_eligible=false`, `eligible_states=0`, `docking_executed=false`, `candidate_promotion_allowed=false`, all 19 Wave13 blockers retained with `wave13_blockers_resolved_count=0`, `synthetic_criterion_owner_approved=false`; unchanged redocking gates: seeds 20261215-20261218, <=2.0 A same-frame symmetry-aware exact-mapped native heavy-atom RMSD plus all required native catalytic contacts on both targets. No model is called docking-ready based only on minimization or confidence. Original pLDDT/PAE remain linked and are not accuracy evidence. `refined_ligand_geometry_clean=false`, `ligand_geometry_outliers_remain=true`, `geometry_cleanliness_blocker=true`.",
        "",
        "## Limitations",
    ]
    lines += [f"- {item}" for item in receipt["limitations"]]
    docs["BACE_ESMFOLD2_REFINEMENT.md"] = "\n".join(lines) + "\n"

    # compute output pins and raw pins inside receipt
    for name, payload in docs.items():
        if name.endswith(".json"):
            require(all(not (isinstance(k, str) and k.startswith("_")) for k in payload.keys()) if isinstance(payload, dict) else True,
                    f"private key in {name}")
    # write receipt uses output pins computed from serialized docs; write docs later
    # We compute serialized bytes deterministically and pin them.
    output_pins = {}
    for name in sorted(docs):
        payload = docs[name]
        if name.endswith(".json"):
            text = json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n"
        else:
            text = str(payload)
        data = text.encode("utf-8")
        output_pins[name] = {"bytes": len(data), "sha256": sha_bytes(data)}
    receipt["raw_artifacts"] = raw_artifacts
    receipt["raw_tree"] = raw_tree
    receipt["outputs"] = output_pins
    return {"receipt": clean_float(receipt), "docs": docs}


PROTECTED_SOURCE_ROOTS = [
    WAVE11, WAVE12, WAVE13, WAVE14, EXPANDED_RAW, EXPANDED_RUN, HUMAN_RAW, HUMAN_RUN,
    WAVE15_RAW, WAVE15_RUN,
]
PROTECTED_EXTERNAL_ROOTS = [
    Path("/tmp/bace-esmfold2-refinement-run-2026-12-17"),
    Path("/tmp/bace-esmfold2-bace-run-2026-12-17"),
    Path("/tmp/bace-esmfold2-provision-2026-12-17"),
    Path("/tmp/bace-provisioning-smoke-20261216T2140Z"),
]
BROAD_PROTECTED_ROOTS = [Path("/"), Path("/tmp"), Path("/workspace"), Path("/home")]


def _overlaps(a: Path, b: Path) -> bool:
    return a == b or a in b.parents or b in a.parents


def validate_out_dir_target(out_dir: Path, raw_dir: Path, repo_root: Path) -> Path:
    out = Path(out_dir).resolve()
    repo = Path(repo_root).resolve()
    raw = Path(raw_dir).resolve()
    require(not (out == repo or out in repo.parents), f"output overlaps repository root: {out}")
    require(not _overlaps(out, raw), f"output overlaps raw packet: {out}")
    for protected in PROTECTED_SOURCE_ROOTS:
        pr = Path(protected).resolve()
        require(not _overlaps(out, pr), f"output overlaps protected historical/source root: {pr}")
    for protected in PROTECTED_EXTERNAL_ROOTS:
        pr = Path(protected).resolve()
        require(not _overlaps(out, pr), f"output overlaps protected live external evidence root: {pr}")
    for broad in BROAD_PROTECTED_ROOTS:
        br = Path(broad).resolve()
        require(not (out == br or out in br.parents), f"output is or contains broad protected system root: {br}")
    for protected_path in [repo / ".git", repo / ".github"]:
        pr = protected_path.resolve()
        require(not _overlaps(out, pr), f"output overlaps protected metadata path: {pr}")
    return out


def validate_stage(stage: Path, expected_outputs: list[str]) -> None:
    actual = sorted(p.relative_to(stage).as_posix() for p in stage.rglob("*") if p.is_file())
    require(actual == sorted(["receipt.json"] + expected_outputs), f"stage file set drift: {actual}")
    receipt = load_strict(stage / "receipt.json")
    require(set(receipt["outputs"]) == set(expected_outputs), "stage output pin set drift")
    for rel, pin in receipt["outputs"].items():
        require(meta(stage / rel) == pin, f"stage output pin mismatch: {rel}")
    for name in expected_outputs:
        if name.endswith(".json"):
            load_strict(stage / name)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw-dir", type=Path, default=RAW_DIR)
    ap.add_argument("--out-dir", type=Path, default=OUT_DIR)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--json", action="store_true")
    args = ap.parse_args(argv)
    out_dir = Path(args.out_dir).resolve()
    validate_out_dir_target(out_dir, args.raw_dir, REPO_ROOT)
    if out_dir.exists() and not out_dir.is_dir():
        raise SystemExit(f"output path exists and is not a directory: {out_dir}")
    if out_dir.exists():
        entries = list(out_dir.iterdir())
        if entries and not args.force:
            raise SystemExit(f"output directory already exists and is non-empty (use --force): {out_dir}")
    data = derive(args.raw_dir, REPO_ROOT)
    docs = data["docs"]
    out_dir.parent.mkdir(parents=True, exist_ok=True)
    stage = out_dir.parent / f".{out_dir.name}.stage-{os.getpid()}"
    if stage.exists():
        shutil.rmtree(stage)
    stage.mkdir(parents=True)
    try:
        for name, payload in docs.items():
            path = stage / name
            if name.endswith(".json"):
                write_json(path, payload)
            else:
                path.write_text(str(payload), encoding="utf-8")
        write_json(stage / "receipt.json", data["receipt"])
        validate_stage(stage, sorted(docs))
        backup = None
        if out_dir.exists():
            backup = out_dir.parent / f".{out_dir.name}.backup-{os.getpid()}"
            if backup.exists():
                shutil.rmtree(backup)
            os.replace(out_dir, backup)
        try:
            os.replace(stage, out_dir)
        except BaseException:
            if backup is not None and backup.exists() and not out_dir.exists():
                os.replace(backup, out_dir)
            raise
        if backup is not None and backup.exists():
            if backup.is_dir():
                shutil.rmtree(backup)
            else:
                backup.unlink()
    finally:
        if stage.exists():
            shutil.rmtree(stage)
    if args.json:
        print(json.dumps({"receipt_sha256": sha(out_dir / "receipt.json"),
                          "output_count": len(docs), "status": data["receipt"]["status"]}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
