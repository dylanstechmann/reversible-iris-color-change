#!/usr/bin/env python3
"""Strict standalone verifier for the additive Wave 16 bounded refinement dossier.

Never imports the generator. Requires a literal --receipt-sha256, verifies
immutable raw-evidence pins, reparses all four input predictions, all four
refined outputs and full-atom traces, recomputes atom origins/displacements,
deposited-frame ligand/dyad/contact/pocket metrics, ligand CCTBX geometry/
chirality checks, mandatory RDKit isomeric identity recomputation, all 15
paired validation categories, cap arithmetic, launch/resources/attempt policy,
claim flags, 19 retained Wave13 blockers, unchanged redocking gates, live
external pins when present, historical preservation, strict JSON, no-clobber
output pins and workflow wiring.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import shlex
import sys
from pathlib import Path
from typing import Any

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_RAW = REPO_ROOT / "analysis" / "bace-esmfold2-refinement-raw-2026-12-17"
DEFAULT_DOSSIER = REPO_ROOT / "analysis" / "bace-esmfold2-refinement-run-2026-12-17"
WORKFLOW = ".github/workflows/bace-esmfold2-refinement.yml"
BASE_COMMIT = "91c6232f70b73dff0900518728f50de70a11be9a"
BRANCH = "wave16-esmfold2-refinement-2026-12-17"
PACKET = "bace-esmfold2-refinement-2026-12-17"
DATE = "2026-12-17"
STATUS = "BOUNDED_REFINEMENT_GEOMETRY_ONLY_NO_ELIGIBLE_STATES"
EXPECTED_ISOMERIC_INCHIKEY = "YHYKUSGACIYRML-KRWDZBQOSA-N"
EXPECTED_RAW_TREE = {'file_count': 288, 'tree_sha256': '31ef6e291131708ec19d598d7a958c5af00935fc9fa08f17dc1f4e35529d9dc2'}
EXPECTED_CONTRACT_PIN = {'bytes': 21021, 'sha256': 'd6714fd7932d1d5e88570cceae6964c1c669ee93d192df16820169c8cd7135bc'}
EXPECTED_CONTRACT_MD_PIN = {'bytes': 10612, 'sha256': 'bfe7298d8b895e68b2af5b2526f232bf73b29e6ca1875e7c867c4a11a2e5a805'}
EXPECTED_PARAMS_PIN = {"bytes": 5634, "sha256": "6ab19b6fa46cb7128c549eb831ecb462440ec1c847f538d24eacfbe47d734446"}
EXPECTED_PYROSETTA_VERSION = "2026.29+releasequarterly.80a0635615"
EXPECTED_PYROSETTA_WHEEL_SHA = "bf5a3efc48386e644b18ec0a02ed172fde6fa62da0a0c933c6ab61ad34b46aa0"
EXPECTED_PYROSETTA_LICENSE_SHA = "41de5b13b7ddb64fab2dda1cb45581b9d4c1ee6be7bd3ad90f562288bcdcffa1"
EXPECTED_PROVISIONING_RECEIPT_SHA = "086db88487a6c093f2b8f4aefde66fd75b9bae6c9ced82e78af3b154e65858a8"
EXPECTED_SCOREFUNCTION_SHA = "b2105111afb6329c5e47cad04c24b0e33b9e498639befe664c849aaceda5d097"
EXPECTED_CCD_ATOM_TABLE_SHA = "abffc71befcfb52db4cdc26381f57b3d42db2e4dcac56a4aa00a562b66d55876"
EXPECTED_GEOSTD_SHA = "340ab63220b4eec4f1bac209f3341cd146c8d2cce3fdc2d62fd5927c9b15eb7b"
EXPECTED_CCD_PICKLE_SHA = None
EXPECTED_BLOCKERS_SHA = "0f9760a1f4260437785ac233a6c0ba008870a8cfab0db4dcd5971d9826294524"
EXPECTED_NATIVE_INVENTORY_SHA = "e920b4bc264bbbf6f0bd7c0cd40fd3ee920481ab60d794ea945ff9b2fb062433"
EXPECTED_WAVE12_7D2V_SHA = "ce8e2fd3cd701287c0ba513ea813a48e9dfba94561589aa1442fb7de2087ccdb"
EXPECTED_WAVE12_7D5B_SHA = "3a9640fadd53692c04955b7e01edaff00a658a0ac28c418f9299a46aaa18ff8a"
EXPECTED_HISTORICAL = {
    "wave11": {"file_count": 203, "tree_sha256": "9d7ba9a30a2ad352303cc697260fed1ea346148ab54f8f4b847f8c73c0c9c913"},
    "wave12": {"file_count": 43, "tree_sha256": "d85345f9dcb16218aba04dc0763ec58ee8ab16db0f7fcd1263ae841c5f3a2843"},
    "wave13": {"file_count": 20, "tree_sha256": "b9637b5a7d992fc6fe394facc45674fedb531e72a6d01f7fd4d481718f95073c"},
    "wave14": {"file_count": 16, "tree_sha256": "4716777fab79a4ddca3b5fa58c8a175f5ee9d635d1134f31d37d6109b6afed29"},
    "expanded_donor_raw": {"file_count": 8, "tree_sha256": "ab916dd5899630591deb8a09ca30ba95437bf0e3423ffec7066d1130140a9679"},
    "expanded_donor_run": {"file_count": 13, "tree_sha256": "724ab8a5e669151f9722aa2261754f56e1a5bdc27d458e344d8519c17ae77ba3"},
    "human_iris_raw": {"file_count": 32, "tree_sha256": "2657c944ee2a0bdc6c23c085e48e49ffad9c89605d9aad7429aaef1e1e77afd1"},
    "human_iris_run": {"file_count": 3, "tree_sha256": "379a60f51785d32c6eff2af598aad98e440effe9ba6da5c3acd1656859b77722"},
    "wave15_esmfold2_raw": {"file_count": 59, "tree_sha256": "2b58d166c687ce199890336b94e671d50a7b90b8e8b0d6374a82f422118cc92a"},
    "wave15_esmfold2_run": {"file_count": 7, "tree_sha256": "07f39400f6dbc5bbd986c43660bf7a5c6c85f2eb67e1c1e1285d00f931e96d9a"},
}
EXPECTED_HISTORICAL_RECEIPTS = {
    "wave13_receipt_sha256": "c6c8476d725a6a58759f976311bcb72aec8d847411cc7889e7eb656ad9cad2fe",
    "wave14_receipt_sha256": "1dd55035fcc2039378de45c08c77f0bd65d803433b95e664e9b5a8240b2dc6c5",
    "expanded_donor_receipt_sha256": "5f747f44c789636ffbd2c8b930d38d6f1bdc9918ff0844413e4a67d052eabfd5",
    "human_iris_receipt_sha256": "95b357d190561deee7625a24cd004072c393445e6472ac3aa9521e94290e6432",
    "wave15_esmfold2_receipt_sha256": "bedc4fec1162d00866fa0f0ffca5b37b3575d663e231af3e0b07f18a46609384",
}
EXPECTED_UNCHANGED_GATES = {
    "same_frame_symmetry_aware_exact_mapped_native_heavy_atom_RMSD_max_angstrom": 2.0,
    "alignment_allowed": False,
    "reference_substitution_allowed": False,
    "seed_relaxation_allowed": False,
    "every_seed": [20261215, 20261216, 20261217, 20261218],
    "all_required_native_catalytic_contacts_both_targets": True,
    "affinity_score_is_pose_validation": False,
    "synthetic_criterion_owner_approved": False,
}
EXPECTED_FLAGS = {
    "docking_eligible": False, "eligible_states": 0, "docking_executed": False,
    "candidate_promotion_allowed": False, "all_19_wave13_blockers_unresolved": True,
    "wave13_blockers_resolved_count": 0, "synthetic_criterion_owner_approved": False,
    "owner_approved_rmsd_threshold": False, "native_redocking_gates_relaxed": False,
    "geometry_improvement_is_not_experimental_accuracy": True,
    "confidence_is_not_accuracy": True, "no_model_called_docking_ready": True,
    "docking_ready_model_count": 0, "affinity_claim": False, "bace_selectivity_claim": False,
    "pk_claim": False, "safety_claim": False, "reversibility_claim": False,
    "dosing_or_regimen_claim": False, "clinical_claim": False, "human_use_claim": False,
    "iris_efficacy_claim": False, "experimental_pose_confirmation_claim": False,
    "dynamics_claim": False, "protonation_change_claim": False, "tautomer_change_claim": False,
    "static_refined_models_only": True, "esmfold2_predictions_are_hypotheses_not_observed": True,
    "observed_deposited_atom_origin_used": False, "no_ligand_sampling_or_docking": True,
    "no_repacking_or_fastrelax": True, "no_cartesian_ensemble_expansion": True,
    "no_loop_rebuilding": True, "no_deposited_coordinate_restraints": True,
    "neutral_ccd_protomer_only": True, "original_plddt_pae_linked": True,
    "refined_ligand_geometry_clean": False, "ligand_geometry_outliers_remain": True,
    "geometry_cleanliness_blocker": True,
}
SLOTS = [
    ("7D2V_seed20261221", "7D2V", "BACE1", 20261221, "b8bdf68abac70379d2b905fc4b5df0ca0718478c246c16126bc071a7c10644a3", 282103),
    ("7D5B_seed20261219", "7D5B", "BACE2", 20261219, "29ce77edc0fd34ee870c89b088b43e7ba9665d0471453c390a70e1b8facfcfad", 256597),
    ("7D5B_seed20261220", "7D5B", "BACE2", 20261220, "b4a58c3a0fa6c9dab69eef4c1ceb5f0a0588a4079ea8b9674f99d4e5573c238c", 256597),
    ("7D5B_seed20261221", "7D5B", "BACE2", 20261221, "8294656072da2ada3b3535fadacdf944d9b7729b66c0d9eb6bb7a902c415b939", 256597),
]
SLOT_IDS = [s[0] for s in SLOTS]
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
EXPECTED_UNRESOLVED = {
    "7D2V": [{"auth_range": [157, 168], "label_range": [180, 191], "sequence": "AGFPLNQSEVLA"}],
    "7D5B": [
        {"auth_range": [176, 182], "label_range": [164, 170], "sequence": "PVAGSGT"},
        {"auth_range": [286, 287], "label_range": [274, 275], "sequence": "SE"},
        {"auth_range": [323, 329], "label_range": [311, 317], "sequence": "MGAGLNY"},
        {"auth_range": [398, 398], "label_range": [386, 386], "sequence": "A", "terminal": True},
    ],
}
EXPECTED_TERMINAL_TAILS = {
    "7D2V": [
        {"auth_range": [-22, -6], "label_range": [1, 17], "sequence": "GSHMLPRETDEEPEEPG"},
        {"auth_range": [386, 393], "label_range": [409, 416], "sequence": "IPQTDEST"},
    ],
    "7D5B": [],
}
EXPECTED_VALIDATION_ARTIFACT_COUNT = 200
EXPECTED_TRIAL_RETAINED_ARTIFACTS = {
    "bounded-run.json", "cif_as_pdb.log", "input.cif", "input.pdb", "refined.cif",
    "ros_minimized_full.pdb", "run.log", "scores.json", "status.json",
}
EXPECTED_VALIDATION_ARTIFACTS = {
    "cctbx-cablam-parsed.json", "cctbx-cablam.log", "cctbx-cbetadev-parsed.json", "cctbx-cbetadev.log",
    "cctbx-chiral_validation-parsed.json", "cctbx-chiral_validation.log", "cctbx-clashscore2-parsed.json",
    "cctbx-clashscore2.log", "cctbx-mp_geo.log", "cctbx-omegalyze-parsed.json", "cctbx-omegalyze.log",
    "cctbx-rama_z.log", "cctbx-ramalyze-parsed.json", "cctbx-ramalyze.log", "cctbx-restraints.log",
    "cctbx-rotalyze-parsed.json", "cctbx-rotalyze.log", "cctbx-summary.json", "driver.log",
    "ligand-cctbx.json", "ligand-rdkit.json", "reduce2-preflight.log", "restraints-five-class.jsonl",
    "validate-ligand-cctbx.log", "validate-ligand-rdkit.log",
}
EXPECTED_VALIDATION_STATE_KEYS = {
    "state", "model", "model_path_kind", "model_bytes", "model_sha256", "summary_path", "summary_sha256",
    "driver_log", "driver_log_sha256", "artifacts", "command", "returncode", "status",
    "started_at_utc", "finished_at_utc", "wall_seconds",
}
EXPECTED_EXTENSION_VERSION = "wave16-refinement-origin-extension/2"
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
THREE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
    "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
    "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}
ONE = {v: k for k, v in THREE.items()}
HEAVY = {
    "ALA": {"N", "CA", "C", "O", "CB"}, "ARG": {"N", "CA", "C", "O", "CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"},
    "ASN": {"N", "CA", "C", "O", "CB", "CG", "OD1", "ND2"}, "ASP": {"N", "CA", "C", "O", "CB", "CG", "OD1", "OD2"},
    "CYS": {"N", "CA", "C", "O", "CB", "SG"}, "GLN": {"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "NE2"},
    "GLU": {"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "OE2"}, "GLY": {"N", "CA", "C", "O"},
    "HIS": {"N", "CA", "C", "O", "CB", "CG", "ND1", "CD2", "CE1", "NE2"},
    "ILE": {"N", "CA", "C", "O", "CB", "CG1", "CG2", "CD1"}, "LEU": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2"},
    "LYS": {"N", "CA", "C", "O", "CB", "CG", "CD", "CE", "NZ"}, "MET": {"N", "CA", "C", "O", "CB", "CG", "SD", "CE"},
    "PHE": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"},
    "PRO": {"N", "CA", "C", "O", "CB", "CG", "CD"}, "SER": {"N", "CA", "C", "O", "CB", "OG"},
    "THR": {"N", "CA", "C", "O", "CB", "OG1", "CG2"},
    "TRP": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"},
    "TYR": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"},
    "VAL": {"N", "CA", "C", "O", "CB", "CG1", "CG2"},
}


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def read_bytes_retry(path: Path, attempts: int = 8) -> bytes:
    last = None
    for _ in range(attempts):
        try:
            return path.read_bytes()
        except FileNotFoundError as exc:
            last = exc
    raise last if last else FileNotFoundError(path)


def sha_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


_SHA_CACHE: dict[tuple[str, int, int], str] = {}
_TREE_CACHE: dict[str, dict[str, Any]] = {}


def sha(path: Path) -> str:
    st = path.stat()
    key = (str(path), st.st_size, st.st_mtime_ns)
    if key in _SHA_CACHE:
        return _SHA_CACHE[key]
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    digest = h.hexdigest()
    _SHA_CACHE[key] = digest
    return digest


def meta(path: Path) -> dict[str, Any]:
    return {"bytes": path.stat().st_size, "sha256": sha(path)}


def tree_record(root: Path) -> dict[str, Any]:
    key = str(root.resolve())
    if key in _TREE_CACHE:
        return _TREE_CACHE[key]
    files = sorted(p for p in root.rglob("*") if p.is_file())
    tree = "".join(f"{p.relative_to(root).as_posix()}\0{sha(p)}\n" for p in files)
    out = {"file_count": len(files), "tree_sha256": sha_bytes(tree.encode())}
    _TREE_CACHE[key] = out
    return out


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
    return json.loads(read_bytes_retry(path).decode("utf-8"), object_pairs_hook=pairs_no_duplicates, parse_constant=no_constant)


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


def range_drift_stats(atoms_in: list[dict[str, Any]], atoms_out: list[dict[str, Any]],
                      label_range: list[int], auth_range: list[int], sequence: str) -> dict[str, Any]:
    lo, hi = label_range
    pairs = [(a0, a1) for a0, a1 in zip(atoms_in, atoms_out)
             if a0["group"] == "ATOM" and a0["chain"] == "A" and lo <= int(a0["label_seq"]) <= hi]
    all_d = [float(np.linalg.norm(a1["xyz"] - a0["xyz"])) for a0, a1 in pairs]
    bb = [float(np.linalg.norm(a1["xyz"] - a0["xyz"])) for a0, a1 in pairs if a0["atom"] in ("N", "CA", "C", "O")]
    sc = [float(np.linalg.norm(a1["xyz"] - a0["xyz"])) for a0, a1 in pairs if a0["atom"] not in ("N", "CA", "C", "O")]
    return {
        "auth_range": auth_range, "label_range": label_range, "sequence": sequence,
        "atom_count": len(pairs),
        "mean_angstrom": float(np.mean(all_d)) if all_d else None,
        "max_angstrom": float(np.max(all_d)) if all_d else None,
        "all_atom_mean_angstrom": float(np.mean(all_d)) if all_d else None,
        "all_atom_max_angstrom": float(np.max(all_d)) if all_d else None,
        "backbone_mean_angstrom": float(np.mean(bb)) if bb else None,
        "backbone_max_angstrom": float(np.max(bb)) if bb else None,
        "sidechain_mean_angstrom": float(np.mean(sc)) if sc else None,
        "sidechain_max_angstrom": float(np.max(sc)) if sc else None,
    }


def expected_anchors(by_res: dict[int, dict[str, dict[str, Any]]], pdb_id: str,
                     target_sequence: str, offset: int) -> list[dict[str, Any]]:
    nres = 416 if pdb_id == "7D2V" else 386
    anchors = []
    for entry in EXPECTED_UNRESOLVED[pdb_id]:
        a, b = entry["label_range"]
        if a - 1 >= 1 and a - 1 in by_res:
            rn = by_res[a - 1][next(iter(by_res[a - 1]))]["comp"]
            expected = ONE[target_sequence[a - 2]]
            anchors.append({"range": f"{a}-{b}", "role": "before", "label_seq": a - 1,
                            "auth_seq": (a - 1) + offset, "expected_resname": expected,
                            "model_resname": rn, "present": True, "matches_expected": rn == expected})
        if b + 1 <= nres and b + 1 in by_res:
            rn = by_res[b + 1][next(iter(by_res[b + 1]))]["comp"]
            expected = ONE[target_sequence[b]]
            anchors.append({"range": f"{a}-{b}", "role": "after", "label_seq": b + 1,
                            "auth_seq": (b + 1) + offset, "expected_resname": expected,
                            "model_resname": rn, "present": True, "matches_expected": rn == expected})
    return anchors


def resolve_safe(base: Path, rel: str) -> Path:
    require(isinstance(rel, str) and rel and not Path(rel).is_absolute(), f"unsafe relative path: {rel}")
    base_res = base.resolve()
    candidate = (base_res / rel).resolve()
    require(candidate == base_res or base_res in candidate.parents, f"path escapes base: {rel}")
    return candidate


def close(a: float, b: float, tol: float = 1e-9) -> bool:
    return abs(float(a) - float(b)) <= tol


def assert_close_struct(a: Any, b: Any, tol: float = 1e-7, label: str = "structure") -> None:
    if isinstance(a, bool) or isinstance(b, bool):
        require(a is b, f"{label} bool drift: {a} != {b}")
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)):
        require(close(a, b, tol), f"{label} numeric drift: {a} != {b}")
    elif isinstance(a, dict) and isinstance(b, dict):
        require(set(a) == set(b), f"{label} key set drift: {sorted(set(a) ^ set(b))}")
        for k in sorted(a):
            assert_close_struct(a[k], b[k], tol, f"{label}.{k}")
    elif isinstance(a, list) and isinstance(b, list):
        require(len(a) == len(b), f"{label} length drift: {len(a)} != {len(b)}")
        for i, (x, y) in enumerate(zip(a, b)):
            assert_close_struct(x, y, tol, f"{label}[{i}]")
    else:
        require(a == b, f"{label} drift: {a!r} != {b!r}")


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
            raw_line = lines[index]
            values = raw_line.split()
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


_CIF_CACHE: dict[tuple[str, int, int], list[dict[str, Any]]] = {}
_PDB_CACHE: dict[tuple[str, int, int], list[dict[str, Any]]] = {}
_RDKIT_LIG_CACHE: dict[tuple, dict[str, Any]] = {}


def parse_cif_atoms(path: Path) -> list[dict[str, Any]]:
    st = path.stat()
    ckey = (str(path), st.st_size, st.st_mtime_ns)
    if ckey in _CIF_CACHE:
        return _CIF_CACHE[ckey]
    out = []
    for row in get_rows(path, "atom_site"):
        def cell(key: str) -> str:
            return blank(row.get("_atom_site." + key))
        out.append({
            "group": cell("group_PDB"), "element": cell("type_symbol").upper(),
            "atom": blank(cell("auth_atom_id") or cell("label_atom_id")),
            "comp": blank(cell("auth_comp_id") or cell("label_comp_id")),
            "chain": cell("auth_asym_id"), "label_chain": cell("label_asym_id"),
            "auth_seq": cell("auth_seq_id"), "label_seq": cell("label_seq_id"),
            "altloc": cell("label_alt_id"), "entity": cell("label_entity_id"),
            "model": cell("pdbx_PDB_model_num") or "1", "occupancy": cell("occupancy"),
            "b_factor_raw": cell("B_iso_or_equiv"),
            "xyz": np.array([float(row["_atom_site.Cartn_x"]), float(row["_atom_site.Cartn_y"]),
                             float(row["_atom_site.Cartn_z"])], dtype=float),
        })
    _CIF_CACHE[ckey] = out
    return out


def atom_signature(a: dict[str, Any]) -> tuple[str, ...]:
    return (a["group"], a["element"], a["atom"], a["comp"], a["chain"], a["label_seq"],
            a["auth_seq"], a["entity"], a["b_factor_raw"], a["occupancy"], a["altloc"], a["model"])


def parse_pdb_atoms(path: Path) -> list[dict[str, Any]]:
    st = path.stat()
    pkey = (str(path), st.st_size, st.st_mtime_ns)
    if pkey in _PDB_CACHE:
        return _PDB_CACHE[pkey]
    out = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        element = line[76:78].strip().upper()
        if not element:
            element = "".join(ch for ch in line[12:16] if ch.isalpha())[:1].upper()
        out.append({
            "group": line[:6].strip(), "element": element, "atom": line[12:16].strip(),
            "comp": line[17:20].strip(), "chain": line[21], "resseq": int(line[22:26]),
            "xyz": np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=float),
        })
    _PDB_CACHE[pkey] = out
    return out


def kabsch(P: np.ndarray, Q: np.ndarray):
    P = np.asarray(P, float); Q = np.asarray(Q, float)
    pc = P.mean(0); qc = Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    return R, qc - pc @ R.T


def rmsd(P, Q) -> float:
    return float(np.sqrt(np.mean(np.sum((np.asarray(P, float) - np.asarray(Q, float)) ** 2, axis=1))))


def dist(a, b) -> float:
    return float(np.linalg.norm(np.asarray(a, float) - np.asarray(b, float)))


def deposited_ca_map(atoms):
    groups = {}
    for a in atoms:
        if a["group"] != "ATOM" or not (a["chain"] == "A" or a["label_chain"] == "A"):
            continue
        if a["atom"] != "CA" or not a["label_seq"]:
            continue
        groups.setdefault(int(a["label_seq"]), []).append(a)
    out = {}
    for k, v in groups.items():
        v.sort(key=lambda a: (-float(a["occupancy"] or 1.0), a["altloc"]))
        out[k] = v[0]["xyz"]
    return out


def deposited_atom(atoms, label_seq, atom_name):
    cand = [a for a in atoms if a["group"] == "ATOM" and (a["chain"] == "A" or a["label_chain"] == "A")
            and a["label_seq"] == str(label_seq) and a["atom"] == atom_name]
    if not cand:
        return None
    cand.sort(key=lambda a: (-float(a["occupancy"] or 1.0), a["altloc"]))
    return cand[0]["xyz"]


def optimal_sulfone_map(mob, ref):
    names = sorted(set(mob) & set(ref))
    best = None
    for swap in (False, True):
        mapped = dict(mob)
        if swap:
            mapped["O11"], mapped["O12"] = mapped["O12"], mapped["O11"]
        P = np.array([mapped[n] for n in names]); Q = np.array([ref[n] for n in names])
        err = rmsd(P, Q)
        mx = float(np.sqrt(np.sum((P - Q) ** 2, axis=1)).max())
        if best is None or err < best[0]:
            best = (err, swap, mx, mapped)
    return best


def state_coords(atoms, pdb_id):
    nres = 416 if pdb_id == "7D2V" else 386
    prot = [a for a in atoms if a["group"] == "ATOM" and a["chain"] == "A"]
    lig = [a for a in atoms if a["group"] == "HETATM" and a["comp"] == "66F" and a["chain"] == "L"]
    by_res = {}
    for a in prot:
        by_res.setdefault(int(a["label_seq"]), {})[a["atom"]] = a
    seq = "".join(THREE[next(iter({x["comp"] for x in by_res[i].values()}))] for i in range(1, nres + 1))
    return prot, lig, by_res, seq, {a["atom"]: a for a in lig}


def compute_reference_metrics(atoms, pdb_id, target, dep_atoms, dep_ca, ref_coords, native_target, required_contacts, offset):
    nres = 416 if pdb_id == "7D2V" else 386
    prot, lig, by_res, seq, lig_map = state_coords(atoms, pdb_id)
    ca_map = {i: by_res[i]["CA"]["xyz"] for i in range(1, nres + 1)}
    common = sorted(set(ca_map) & set(dep_ca))
    P = np.array([ca_map[i] for i in common]); Q = np.array([dep_ca[i] for i in common])
    R, tv = kabsch(P, Q)
    global_ca = rmsd(P @ R.T + tv, Q)
    lig_aligned = {n: lig_map[n]["xyz"] @ R.T + tv for n in lig_map}
    names = sorted(set(lig_aligned) & set(ref_coords))
    P_lig = np.array([lig_aligned[n] for n in names]); Q_lig = np.array([ref_coords[n] for n in names])
    prim_rmsd, prim_swap, prim_max, mapped = optimal_sulfone_map(lig_aligned, ref_coords)
    per_atom = np.sqrt(np.sum((P_lig - Q_lig) ** 2, axis=1))
    dyad = target["catalytic_dyad"]
    ra, rb = int(dyad[0]["label_seq"]), int(dyad[1]["label_seq"])
    def pair(x, y):
        pa, pb = by_res[ra][x]["xyz"], by_res[rb][y]["xyz"]
        da, db = deposited_atom(dep_atoms, ra, x), deposited_atom(dep_atoms, rb, y)
        return dist(pa, pb), dist(da, db)
    cg = pair("CG", "CG"); ca = pair("CA", "CA")
    minp = min((pair(x, y) for x in ("OD1", "OD2") for y in ("OD1", "OD2")), key=lambda z: z[0])
    max_dyad = max(abs(cg[0] - cg[1]), abs(ca[0] - ca[1]), abs(minp[0] - minp[1]))
    prot_al = {i: {nm: a["xyz"] @ R.T + tv for nm, a in by_res[i].items()} for i in range(1, nres + 1)}
    cutoff = float(native_target["contact_cutoff_angstrom"])
    native = {}
    for st, contacts in native_target["state_contact_inventories"].items():
        ev = rec = rec_aux = 0
        for c in contacts:
            recd = c["receptor"]
            label = int(recd["resseq"]) - offset
            pa = prot_al.get(label, {}).get(recd["atom"])
            pl = mapped.get(c["ligand_atom"]); aux = lig_aligned.get(c["ligand_atom"])
            if pa is None or pl is None or aux is None:
                continue
            ev += 1
            if dist(pa, pl) <= cutoff:
                rec += 1
            if dist(pa, aux) <= cutoff:
                rec_aux += 1
        native[st] = {"evaluated_pair_count": ev, "recovered_count": rec,
                      "recovered_fraction": rec / len(contacts) if contacts else None,
                      "recovered_count_same_name_auxiliary": rec_aux,
                      "recovered_fraction_same_name_auxiliary": rec_aux / len(contacts) if contacts else None}
    req_rec = 0
    for c in required_contacts:
        recd = c["receptor"]
        label = int(recd["resseq"]) - offset
        pa = prot_al.get(label, {}).get(recd["atom"])
        pl = mapped[c["ligand_atom"]]
        if dist(pa, pl) <= float(c["recovery_cutoff_angstrom"]):
            req_rec += 1
    rec_coords = np.array([a["xyz"] for a in prot]); lig_coords = np.array([a["xyz"] for a in lig])
    D = np.linalg.norm(rec_coords[:, None, :] - lig_coords[None, :, :], axis=2)
    pocket = {
        "receptor_ligand_atom_pairs_le_4_5A": int((D <= 4.5).sum()),
        "contacting_receptor_residue_count": len({int(prot[i]["label_seq"]) for i in np.where((D <= 4.5).any(axis=1))[0]}),
        "receptor_ligand_clash_pairs_lt_2_2A": int((D < 2.2).sum()),
        "min_receptor_ligand_heavy_atom_distance_angstrom": float(D.min()),
        "ligand_atoms_with_receptor_within_5A": int((D <= 5.0).any(axis=0).sum()),
        "ligand_heavy_atom_count": 28,
    }
    return {
        "sequence": seq, "prot": prot, "lig": lig, "by_res": by_res, "lig_map": lig_map,
        "alignment": {
            "common_ca_count": len(common),
            "receptor_ca_kabsch_rmsd_angstrom": global_ca,
            "ligand_primary_optimal_o11_o12_rmsd_angstrom": prim_rmsd,
            "ligand_primary_optimal_o11_o12_max_deviation_angstrom": prim_max,
            "ligand_primary_swap_o11_o12": prim_swap,
            "ligand_same_name_auxiliary_rmsd_angstrom": rmsd(P_lig, Q_lig),
            "ligand_same_name_auxiliary_max_deviation_angstrom": float(per_atom.max()),
            "ligand_centroid_distance_angstrom": dist(P_lig.mean(0), Q_lig.mean(0)),
            "ligand_atom_count": len(names),
        },
        "catalytic_dyad_max_abs_difference_angstrom": max_dyad,
        "native_contact_recovery": native,
        "required_recovered": req_rec,
        "required_total": len(required_contacts),
        "pocket": pocket,
    }


# ---------- RDKit and ligand checks ----------

_RDKIT_READY: bool | None = None


def rdkit_ready() -> bool:
    global _RDKIT_READY
    if _RDKIT_READY is not None:
        return _RDKIT_READY
    try:
        from rdkit import Chem  # noqa: F401
        from rdkit.Chem import inchi  # noqa: F401
        _RDKIT_READY = True
    except Exception:
        _RDKIT_READY = False
    return _RDKIT_READY


def rdkit_verify_ligand(pdb_id: str, lig_atoms: dict[str, dict[str, Any]]) -> dict[str, Any]:
    if not rdkit_ready():
        raise ValueError(f"RDKit is required for ligand chemistry verification: {pdb_id}")
    ckey = (pdb_id, tuple((n, tuple(float(v) for v in lig_atoms[n]["xyz"])) for n in EXPECTED_LIGAND_HEAVY))
    if ckey in _RDKIT_LIG_CACHE:
        return _RDKIT_LIG_CACHE[ckey]
    from rdkit import Chem
    from rdkit.Chem import inchi, rdMolDescriptors
    from rdkit.Geometry import Point3D
    raw_in = REPO_ROOT / "analysis" / "bace-esmfold2-hypotheses-raw-2026-12-17" / "inputs"
    ref_json = load_strict(raw_in / f"{pdb_id}_66F_reference.json")
    ref_atoms = {a["atom"]: np.array(a["xyz"], dtype=float) for a in ref_json["atoms"]}
    sdf_path = raw_in / f"{pdb_id}_66F_reference.sdf"
    sdf_lines = sdf_path.read_text(encoding="utf-8").splitlines()
    n_atoms = int(sdf_lines[3][0:3])
    atoms_sdf = []
    for idx, line in enumerate(sdf_lines[4:4 + n_atoms]):
        xyz = np.array([float(line[0:10]), float(line[10:20]), float(line[20:30])])
        atoms_sdf.append(xyz)
    mol = Chem.MolFromMolFile(str(sdf_path), removeHs=False, sanitize=True)
    require(mol is not None and mol.GetNumAtoms() == 28, f"RDKit reference SDF parse failed: {pdb_id}")
    index_to_name = {}
    for idx, xyz in enumerate(atoms_sdf):
        nearest = min(ref_atoms, key=lambda name: float(np.linalg.norm(ref_atoms[name] - xyz)))
        index_to_name[idx] = nearest
    require(set(index_to_name.values()) == set(EXPECTED_LIGAND_HEAVY), "reference SDF/JSON mapping drift")
    name_to_idx = {v: k for k, v in index_to_name.items()}
    mol = Chem.Mol(mol)
    mol.RemoveAllConformers()
    conf = Chem.Conformer(mol.GetNumAtoms())
    conf.Set3D(True)
    for name in EXPECTED_LIGAND_HEAVY:
        x, y, z = lig_atoms[name]["xyz"]
        conf.SetAtomPosition(name_to_idx[name], Point3D(float(x), float(y), float(z)))
    mol.AddConformer(conf, assignId=True)
    Chem.AssignStereochemistryFrom3D(mol, confId=0, replaceExistingTags=True)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    key = inchi.MolToInchiKey(mol)
    centers = [
        {"idx": a.GetIdx(), "name": index_to_name[a.GetIdx()],
         "cip": a.GetProp("_CIPCode") if a.HasProp("_CIPCode") else None,
         "chiral_tag": str(a.GetChiralTag())}
        for a in mol.GetAtoms() if str(a.GetChiralTag()) != "CHI_UNSPECIFIED"
    ]
    out = {
        "formula": rdMolDescriptors.CalcMolFormula(mol),
        "smiles": Chem.MolToSmiles(mol),
        "isomeric_inchikey": key,
        "isomeric_inchikey_matches_expected": key == EXPECTED_ISOMERIC_INCHIKEY,
        "chiral_centers": centers,
        "chirality_center_count": len(centers),
        "observed_atom_count": mol.GetNumAtoms(),
    }
    _RDKIT_LIG_CACHE[ckey] = out
    return out


def selected_angle_deg(a, b, c):
    v1 = np.asarray(a, float) - np.asarray(b, float)
    v2 = np.asarray(c, float) - np.asarray(b, float)
    n1, n2 = np.linalg.norm(v1), np.linalg.norm(v2)
    if n1 <= 1e-12 or n2 <= 1e-12:
        return None
    return float(math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(v1, v2) / (n1 * n2)))))))


def triple(center, a, b, c):
    v1 = np.asarray(a, float) - np.asarray(center, float)
    v2 = np.asarray(b, float) - np.asarray(center, float)
    v3 = np.asarray(c, float) - np.asarray(center, float)
    return float(np.dot(v1, np.cross(v2, v3)))


def sgn(x):
    return 1 if x > 1e-9 else (-1 if x < -1e-9 else 0)


def verify_ligand_raw_and_coords(raw_state: Path, model_sha: str, pdb_id: str, lig_map: dict[str, dict], expected_cat: dict[str, Any]) -> dict[str, Any]:
    lig = load_strict(raw_state / "ligand-cctbx.json")
    rd = load_strict(raw_state / "ligand-rdkit.json")
    require(lig["schema"] == "bace-ligand-cctbx-validation/2", "ligand cctbx schema drift")
    require(lig["model_sha256"] == model_sha and rd["model_sha256"] == model_sha, "ligand model hash drift")
    require(lig["atom_count"] == 28 and lig["expected_heavy_atom_count"] == 28, "ligand cctbx atom count drift")
    require(lig["atom_names_match_expected"] is True and lig["elements_match_expected"] is True, "ligand identity drift")
    require(set(lig_map) == set(EXPECTED_LIGAND_HEAVY), "model ligand atom names drift")
    require(all(lig_map[n]["element"] == EXPECTED_LIGAND_ELEMENTS[n] for n in lig_map), "model ligand elements drift")
    require(lig["topology_bond_count_expected_heavy"] == lig["topology_bond_count_evaluated"] == 30, "ligand bond count drift")
    require(lig["all_expected_heavy_bonds_present_unique_pairs"] is True, "ligand bond topology drift")
    # independently recompute bonds/angles from coordinates using preserved geostd ideal values
    for b in lig["bonds"]:
        d = dist(lig_map[b["atom1"]]["xyz"], lig_map[b["atom2"]]["xyz"])
        require(close(d, b["model_dist"], 1e-8), f"ligand bond model distance drift: {b['atom1']}-{b['atom2']}")
        require(close(d - b["ideal_dist"], b["delta"], 1e-8), "ligand bond delta drift")
        z = abs(b["delta"]) / b["esd"] if b["esd"] > 0 else None
        if b.get("z") is not None:
            require(close(z, b["z"], 1e-8), "ligand bond z drift")
    over4 = sum(1 for b in lig["bonds"] if b.get("z") is not None and b["z"] > 4)
    over010 = sum(1 for b in lig["bonds"] if abs(b["delta"]) > 0.10)
    require(over4 == lig["bonds_over_4esd"] == expected_cat["bonds_over_4esd"], "ligand bonds_over_4esd drift/hiding")
    require(over010 == lig["bonds_over_0.10A"] == expected_cat["bonds_over_0.10A"], "ligand bonds_over_0.10A drift/hiding")
    deltas = [abs(b["delta"]) for b in lig["bonds"]]
    require(close(float(np.mean(deltas)), lig["bond_length_mean_abs_deviation_angstrom"], 1e-8), "ligand bond mean drift")
    require(close(float(np.max(deltas)), lig["bond_length_max_abs_deviation_angstrom"], 1e-8), "ligand bond max drift")
    for a in lig["angles"]:
        ang = selected_angle_deg(lig_map[a["atom1"]]["xyz"], lig_map[a["center"]]["xyz"], lig_map[a["atom3"]]["xyz"])
        require(ang is not None and close(ang, a["model_angle"], 1e-7), "ligand angle model drift")
        require(close(ang - a["ideal_angle"], a["delta"], 1e-7), "ligand angle delta drift")
    a_over4 = sum(1 for a in lig["angles"] if a.get("z") is not None and a["z"] > 4)
    a_over10 = sum(1 for a in lig["angles"] if abs(a["delta"]) > 10.0)
    require(a_over4 == lig["angles_over_4esd"] == expected_cat["angles_over_4esd"], "ligand angles_over_4esd drift/hiding")
    require(a_over10 == lig["angles_over_10deg"] == expected_cat["angles_over_10deg"], "ligand angles_over_10deg drift/hiding")
    # independently recompute chirality against reference coordinates and geostd expected sign
    ref = load_strict(REPO_ROOT / "analysis/bace-esmfold2-hypotheses-raw-2026-12-17/inputs" / f"{pdb_id}_66F_reference.json")
    ref_map = {a["atom"]: np.array(a["xyz"], float) for a in ref["atoms"]}
    for c in lig["chirality"]:
        expected_sign = 1 if c["expected_sign"].lower().startswith("pos") else (-1 if c["expected_sign"].lower().startswith("neg") else 0)
        vol_model = triple(lig_map[c["centre"]]["xyz"], lig_map[c["n1"]]["xyz"], lig_map[c["n2"]]["xyz"], lig_map[c["n3"]]["xyz"])
        vol_ref = triple(ref_map[c["centre"]], ref_map[c["n1"]], ref_map[c["n2"]], ref_map[c["n3"]])
        require(sgn(vol_model) == expected_sign == c["predicted_sign"] == c["geostd_expected_volume_sign"], "ligand chirality geostd drift")
        require(sgn(vol_ref) == c["deposited_sign"] and c["matches_geostd"] is True, "ligand chirality deposited drift")
        require(close(vol_model, c["predicted_volume"], 1e-7), "ligand chirality volume drift")
    require(lig["chirality_all_centers_match_geostd"] is True and lig["chirality_all_centers_match_deposited"] is True, "ligand chirality flag drift")
    require(expected_cat["chirality_all_centers_match_geostd"] is True
            and expected_cat["chirality_all_centers_match_deposited"] is True, "ligand category chirality flag drift")
    rd_re = rdkit_verify_ligand(pdb_id, lig_map)
    require(rd_re["isomeric_inchikey"] == EXPECTED_ISOMERIC_INCHIKEY, "recomputed RDKit InChIKey mismatch")
    require(rd_re["isomeric_inchikey_matches_expected"] is True and rd_re["chirality_center_count"] == 1, "recomputed RDKit flags drift")
    require(rd_re["isomeric_inchikey"] == rd["isomeric_inchikey_from_coordinates_3d"] == expected_cat["rdkit"]["isomeric_inchikey"], "RDKit preserved identity drift")
    require(rd_re["formula"] == rd["formula"] == expected_cat["rdkit"]["formula"], "RDKit formula drift")
    require(rd_re["smiles"] == rd["smiles_from_coordinates_3d"] == expected_cat["rdkit"]["smiles"], "RDKit smiles drift")
    require(rd_re["chiral_centers"] == rd["chiral_centers"] == expected_cat["rdkit"]["chiral_centers"], "RDKit chiral centers drift")
    require(rd_re["observed_atom_count"] == 28 == expected_cat["atom_count"], "RDKit atom count drift")
    require(expected_cat["validator_execution_completed"] is True
            and expected_cat["topology_and_chirality_identity_checks_passed"] is True
            and expected_cat["ligand_geometry_clean"] is all(b == 0 for b in expected_cat["cctbx_ligand_outlier_counts"].values())
            and expected_cat["geometry_cleanliness"] == ("clean" if expected_cat["ligand_geometry_clean"] else "not_clean"),
            "ligand validator-execution vs geometry-cleanliness drift")
    for cname in ("bonds", "angles", "dihedrals", "chiralities", "planarities"):
        require(expected_cat["cctbx_ligand_outlier_counts"][cname] == {
            "bonds": expected_cat["cctbx_ligand_bond_outlier_count"],
            "angles": expected_cat["cctbx_ligand_angle_outlier_count"],
            "dihedrals": expected_cat["cctbx_ligand_dihedral_outlier_count"],
            "chiralities": expected_cat["cctbx_ligand_chirality_outlier_count"],
            "planarities": expected_cat["cctbx_ligand_planarity_outlier_count"],
        }[cname], f"ligand outlier count field drift: {cname}")
    return rd_re


def raw_restraint_classes(path: Path) -> dict[str, Any]:
    classes = {}
    expected_classes = {"bonds", "angles", "dihedrals", "chiralities", "planarities"}
    for obj in load_jsonl_strict(path):
        validate_restraint_line(obj, path)
        name = obj["restraint_class"]
        require(name in expected_classes, f"unknown restraint class: {name}")
        require(name not in classes, f"duplicate restraint class: {name}")
        summary = obj["summary_results"][""]
        flats = obj.get("flat_results") or []
        require(int(summary["num_outliers"]) == len(flats), f"restraint flat count drift: {name}")
        lig_flats = [fr for fr in flats if any(ai.get("resname") == "66F" for ai in fr.get("atoms_info", []))]
        classes[name] = {
            "summary_results": summary,
            "num_outliers": len(flats),
            "num_total": int(summary["num_total"]),
            "outlier_percent": (len(flats) / int(summary["num_total"]) * 100.0) if int(summary["num_total"]) else 0.0,
            "ligand_66F_outlier_count": len(lig_flats),
            "max_score": max((abs(float(fr.get("score", 0.0))) for fr in flats), default=None),
            "min_score": min((abs(float(fr.get("score", 0.0))) for fr in flats), default=None),
        }
    require(set(classes) == {"bonds", "angles", "dihedrals", "chiralities", "planarities"}, f"restraint classes drift: {path}")
    return classes


_LIVE_HASH_CACHE: dict[tuple[str, int, int], str] = {}


def _cached_live_sha(path: Path) -> str:
    st = path.stat()
    key = (str(path), st.st_size, st.st_mtime_ns)
    if key not in _LIVE_HASH_CACHE:
        _LIVE_HASH_CACHE[key] = sha(path)
    return _LIVE_HASH_CACHE[key]


def _check_live_pin(path: Path, pin: dict[str, Any], label: str) -> None:
    st = path.stat()
    require(st.st_size == pin["bytes"] and _cached_live_sha(path) == pin["sha256"], f"live external drift: {label} ({path})")


def _check_live_optional(path: Path, pin: dict[str, Any], label: str, require: bool = False) -> bool:
    if path.is_file():
        _check_live_pin(path, pin, label)
        return True
    if require or path.parent.exists():
        raise ValueError(f"missing live external file: {label} ({path})")
    return False


def verify_live_external_evidence(inputs_doc: dict[str, Any], trial_index: dict[str, Any],
                                  validation_index: dict[str, Any], source_prov: dict[str, Any],
                                  env_doc: dict[str, Any], repo_root: Path = REPO_ROOT,
                                  external_root: Path | None = None,
                                  offline: bool = False) -> dict[str, Any]:
    checked = 0
    skipped: list[str] = []
    canonical_ext = Path(source_prov.get("external_root", "/tmp/bace-esmfold2-refinement-run-2026-12-17")).resolve()
    live_ext = Path(external_root).resolve() if external_root is not None else canonical_ext
    external_root_present = live_ext.is_dir()
    live_enabled = (not offline) and external_root_present
    repo = Path(repo_root).resolve()

    def live_or_skip(path: Path, pin: dict[str, Any], label: str) -> None:
        nonlocal checked
        if not live_enabled:
            skipped.append(label)
            return
        if not _check_live_optional(path, pin, label, require=True):
            raise ValueError(f"required live external file skipped/missing: {label}")
        checked += 1

    def committed_check(path: Path, pin: dict[str, Any], label: str) -> None:
        nonlocal checked
        if not path.is_file():
            raise ValueError(f"missing committed repo file pin: {label} ({path})")
        _check_live_pin(path, pin, label)
        checked += 1

    def walk(obj):
        nonlocal checked
        if isinstance(obj, dict):
            for key in ("path", "external_path"):
                if key in obj and "bytes" in obj and "sha256" in obj and isinstance(obj[key], str):
                    p = Path(obj[key])
                    if p.is_absolute():
                        if not live_enabled:
                            skipped.append(key)
                        elif p.is_file():
                            _check_live_pin(p, obj, key)
                            checked += 1
                        elif p.parent.exists():
                            raise ValueError(f"missing live external file: {key} ({p})")
                        else:
                            skipped.append(key)
            if "repo_relative_path" in obj and "bytes" in obj and "sha256" in obj:
                committed_check(resolve_safe(repo, obj["repo_relative_path"]), obj, "repo_relative_path")
            for v in obj.values():
                walk(v)
        elif isinstance(obj, list):
            for v in obj:
                walk(v)

    walk(env_doc)
    walk(source_prov)
    walk(inputs_doc)
    walk(trial_index)
    # Exact confidence-array inventory: all four slots required.
    conf_slots = inputs_doc["confidence_arrays_link"]["slots"]
    require(isinstance(conf_slots, dict) and set(conf_slots) == set(SLOT_IDS) and len(conf_slots) == 4,
            f"confidence slot inventory not exact four slots: {sorted(conf_slots) if isinstance(conf_slots, dict) else conf_slots}")
    for slot in SLOT_IDS:
        pin = conf_slots[slot]
        require({"external_path", "bytes", "sha256"} <= set(pin), f"confidence pin missing keys: {slot}")
        require(isinstance(pin["external_path"], str) and pin["external_path"], f"confidence external_path missing: {slot}")
        live_or_skip(Path(pin["external_path"]), pin, f"confidence_arrays:{slot}")
    # Exact trial_index inventories and artifact keys.
    entries = trial_index.get("entries")
    require(isinstance(entries, list) and len(entries) == 4
            and [e.get("slot_id") for e in entries] == SLOT_IDS, "trial_index entries not exact four slots in order")
    require(isinstance(trial_index.get("params"), dict)
            and {"path", "bytes", "sha256"} <= set(trial_index["params"]),
            "trial_index params pin missing")
    live_or_skip(Path(trial_index["params"]["path"]), trial_index["params"], "trial_index:params")
    for entry in entries:
        slot = entry["slot_id"]
        require({"input_cif", "bridge", "retained_artifacts", "retained_artifact_count"} <= set(entry),
                f"trial_index entry missing required keys: {slot}")
        ic = entry["input_cif"]
        require(isinstance(ic, dict) and {"path", "bytes", "sha256"} <= set(ic)
                and ic["path"] == f"runs/{slot}/input.cif", f"trial_index input_cif pin drift: {slot}")
        bridge = entry.get("bridge")
        require(isinstance(bridge, dict) and isinstance(bridge.get("input_pdb"), dict)
                and {"path", "bytes", "sha256"} <= set(bridge["input_pdb"])
                and bridge["input_pdb"]["path"] == f"runs/{slot}/input.pdb",
                f"trial_index bridge input_pdb pin drift: {slot}")
        arts = entry["retained_artifacts"]
        require(isinstance(arts, dict) and set(arts) == EXPECTED_TRIAL_RETAINED_ARTIFACTS,
                f"trial_index retained_artifacts inventory drift: {slot}: {sorted(arts) if isinstance(arts, dict) else arts}")
        require(entry["retained_artifact_count"] == len(EXPECTED_TRIAL_RETAINED_ARTIFACTS),
                f"trial_index retained_artifact_count drift: {slot}")
        for art in sorted(EXPECTED_TRIAL_RETAINED_ARTIFACTS):
            pin = arts[art]
            require({"bytes", "sha256"} <= set(pin), f"trial artifact pin missing keys: {slot}:{art}")
            path = resolve_safe(live_ext / "runs" / slot, art)
            live_or_skip(path, pin, f"trial_index:{slot}:{art}")
        for label, obj in [("input_cif", ic), ("input_pdb", bridge["input_pdb"])]:
            path = resolve_safe(live_ext, obj["path"])
            live_or_skip(path, obj, f"trial_index:{slot}:{label}")
    # Exact validation_index inventories: model, summary/driver log and all 25 artifacts per state.
    ventries = validation_index.get("entries")
    require(isinstance(ventries, list) and len(ventries) == 4
            and [e.get("slot_id") for e in ventries] == SLOT_IDS,
            "validation_index entries not exact four slots in order")
    for entry in ventries:
        slot = entry["slot_id"]
        states = entry.get("states")
        require(isinstance(states, dict) and set(states) == {"unrefined", "refined"},
                f"validation_index states drift: {slot}")
        for state in ("unrefined", "refined"):
            st = states[state]
            require(isinstance(st, dict) and EXPECTED_VALIDATION_STATE_KEYS <= set(st),
                    f"validation state missing required keys: {slot}:{state}")
            require(st["state"] == state, f"validation state label drift: {slot}:{state}")
            if state == "unrefined":
                canonical_rel = f"analysis/bace-esmfold2-hypotheses-raw-2026-12-17/predictions/{slot}/prediction.cif"
                require(st.get("model_path_kind") == "repo_relative" and st["model"] == canonical_rel,
                        f"unrefined validation model canonical repo-relative identity drift: {slot}: {st.get('model')}")
                committed_check(resolve_safe(repo, st["model"]),
                                {"bytes": st["model_bytes"], "sha256": st["model_sha256"]},
                                f"validation:{slot}:unrefined:model")
            else:
                require(st.get("model_path_kind") == "external_absolute" and Path(st["model"]).is_absolute(),
                        f"refined validation model path kind drift: {slot}")
                expected_abs = (canonical_ext / "runs" / slot / "refined.cif").resolve()
                require(Path(st["model"]).resolve() == expected_abs,
                        f"refined validation model absolute path drift: {slot}: {st['model']} != {expected_abs}")
                live_or_skip(Path(st["model"]), {"bytes": st["model_bytes"], "sha256": st["model_sha256"]},
                             f"validation:{slot}:refined:model")
            expected_summary = f"validation/{slot}/{state}/cctbx-summary.json"
            expected_driver = f"validation/{slot}/{state}/driver.log"
            require(st["summary_path"] == expected_summary and st["driver_log"] == expected_driver,
                    f"validation summary_path/driver_log path drift: {slot}:{state}")
            require(isinstance(st["summary_sha256"], str) and len(st["summary_sha256"]) == 64
                    and isinstance(st["driver_log_sha256"], str) and len(st["driver_log_sha256"]) == 64,
                    f"validation summary/driver sha pin shape drift: {slot}:{state}")
            summary_live = resolve_safe(live_ext, expected_summary)
            driver_live = resolve_safe(live_ext, expected_driver)
            if live_enabled:
                require(summary_live.is_file() and _cached_live_sha(summary_live) == st["summary_sha256"],
                        f"validation summary sha/live drift: {slot}:{state}")
                require(driver_live.is_file() and _cached_live_sha(driver_live) == st["driver_log_sha256"],
                        f"validation driver_log sha/live drift: {slot}:{state}")
                checked += 2
            else:
                skipped.extend([f"validation:{slot}:{state}:summary_path", f"validation:{slot}:{state}:driver_log"])
            arts = st["artifacts"]
            require(isinstance(arts, dict) and set(arts) == EXPECTED_VALIDATION_ARTIFACTS,
                    f"validation artifact inventory drift: {slot}:{state}")
            base = live_ext / "validation" / slot / state
            for art in sorted(EXPECTED_VALIDATION_ARTIFACTS):
                pin = arts[art]
                require({"bytes", "sha256"} <= set(pin), f"validation artifact pin missing keys: {slot}:{state}:{art}")
                path = resolve_safe(base, art)
                live_or_skip(path, pin, f"validation:{slot}:{state}:{art}")
    # Environment/license/provisioning pin literals.
    py = env_doc["pyrosetta"]
    require(py["version"] == EXPECTED_PYROSETTA_VERSION, "PyRosetta version pin drift")
    require(py["wheel"]["sha256"] == EXPECTED_PYROSETTA_WHEEL_SHA, "PyRosetta wheel pin drift")
    require(py["license_snapshot"]["sha256"] == EXPECTED_PYROSETTA_LICENSE_SHA, "PyRosetta license pin drift")
    require(py["provisioning_receipt"]["sha256"] == EXPECTED_PROVISIONING_RECEIPT_SHA, "provisioning receipt pin drift")
    require(env_doc["cctbx_mmtbx"]["cctbx_base_chem_data"] == "2026.11"
            and env_doc["cctbx_mmtbx"]["reduce2"] == "3.25.4" and env_doc["cctbx_mmtbx"]["probe2"] == "4.13.0"
            and env_doc["cctbx_mmtbx"]["independent_of_pyrosetta"] is True
            and env_doc["cctbx_mmtbx"]["reduce2_fail_closed"] is True, "CCTBX/MMTBX pins drift")
    require(env_doc["rdkit"]["version"] == "2026.09.3" and env_doc["rdkit"]["independent_recomputation_mandatory"] is True, "RDKit pin drift")
    require(env_doc["scorefunction"]["name"] == "ref2015_cart.wts"
            and env_doc["scorefunction"]["weight_file"]["sha256"] == EXPECTED_SCOREFUNCTION_SHA
            and env_doc["scorefunction"]["coordinate_constraint_weight"] == 1.0, "scorefunction pin drift")
    require(env_doc["ligand_params"]["source_sdf"]["sha256"] == "4614289193213b63d06d31ccc99dfb17162622f5c3b27ea00b2e7208801fcd89"
            and env_doc["ligand_params"]["ccd_atom_table"]["sha256"] == EXPECTED_CCD_ATOM_TABLE_SHA
            and env_doc["ligand_params"]["geostd_chemistry"]["sha256"] == EXPECTED_GEOSTD_SHA
            and env_doc["ligand_params"]["params_file_raw"]["sha256"] == EXPECTED_PARAMS_PIN["sha256"]
            and env_doc["ligand_params"]["isomeric_inchikey"] == EXPECTED_ISOMERIC_INCHIKEY
            and env_doc["ligand_params"]["neutral_ccd_protomer_only"] is True, "ligand params pins drift")
    require(env_doc["prior_external_roots_untouched"] == [
        "/tmp/bace-esmfold2-bace-run-2026-12-17", "/tmp/bace-esmfold2-provision-2026-12-17",
        "/tmp/bace-provisioning-smoke-20261216T2140Z"], "prior external root list drift")
    return {
        "checked_count": checked,
        "skipped_optional_count": len(skipped),
        "skipped_optional_examples": skipped[:10],
        "external_root_present": external_root_present,
        "offline": bool(offline),
        "live_enabled": live_enabled,
    }


def verify_preflight(raw_dir: Path, preflight: dict[str, Any]) -> None:
    require(preflight["schema"] == "bace-esmfold2-refinement-preflight/1", "preflight schema drift")
    require(preflight["status"] == "PREFLIGHT_PASSED" and preflight["failed_count"] == 0, "preflight not passed")
    require(preflight["attempt_count"] == preflight["passed_count"] == 14 and preflight["failed_count"] == 0, "preflight count drift")
    expected_ids = {
        "env_probe", "params_generation", "tiny_fixture_build", "tiny_preflight",
        "tiny_cctbx_readback", "tiny_rdkit_readback", "bace_7D2V_bridge", "bace_7D2V_read_score",
        "bace_7D2V_rdkit_input", "bace_7D2V_ligand_cctbx_input", "bace_7D5B_bridge",
        "bace_7D5B_read_score", "bace_7D5B_rdkit_input", "bace_7D5B_ligand_cctbx_input",
    }
    require(len(preflight["attempts"]) == 14 and {a["attempt_id"] for a in preflight["attempts"]} == expected_ids, "preflight attempts drift")
    for a in preflight["attempts"]:
        require(a["status"] == "passed", f"preflight attempt not passed: {a['attempt_id']}")
        if "log" in a:
            require((raw_dir / a["log"]).is_file(), f"preflight log missing: {a['attempt_id']}")
            if "log_sha256" in a:
                require(sha(raw_dir / a["log"]) == a["log_sha256"], f"preflight log hash drift: {a['attempt_id']}")
        else:
            probes = [v for k, v in a.items() if isinstance(v, dict) and "log" in v]
            require(probes and all((raw_dir / v["log"]).is_file() and sha(raw_dir / v["log"]) == v["log_sha256"] for v in probes),
                    f"preflight probe logs drift: {a['attempt_id']}")
    checks = preflight["checks"]
    for key in ("params_generation", "tiny_fixture", "tiny_cctbx_readback", "tiny_rdkit_readback",
                "bace_7D2V_read_score", "bace_7D5B_read_score", "bace_7D2V_rdkit_input",
                "bace_7D5B_rdkit_input", "bace_7D2V_ligand_cctbx_input", "bace_7D5B_ligand_cctbx_input"):
        require(checks[key]["status"] == "passed", f"preflight check status drift: {key}")
    tiny = load_strict(raw_dir / "preflight/tiny/out/preflight_result.json")
    require(tiny["status"] == "passed" and tiny["sequence_exact"] is True
            and tiny["protein_heavy_atom_count_input"] == tiny["protein_heavy_atom_count_pose"] == 327
            and tiny["ligand_heavy_atom_count"] == 28 and tiny["ligand_hydrogen_count"] == 17
            and tiny["ligand_heavy_atom_names_exact"] is True and tiny["readback_verified"] is True, "tiny preflight result drift")
    require({tuple(x["label_pair"]) for x in tiny["disulfides"]} == {(3, 40), (4, 32), (16, 26)}, "tiny disulfides drift")
    require((raw_dir / "preflight/attempt1-failed/attempts.json").is_file(), "failed preflight attempt history not retained")
    failed_hist = load_strict(raw_dir / "preflight/attempt1-failed/attempts.json")
    require(failed_hist["attempt_count"] == 14 and failed_hist["passed_count"] == 11 and failed_hist["failed_count"] == 3,
            "failed preflight history count drift")
    failed_ids = sorted(a["attempt_id"] for a in failed_hist["attempts"] if a["status"] == "failed")
    require(failed_ids == ["bace_7D2V_read_score", "bace_7D5B_read_score", "tiny_preflight"],
            "failed preflight history ids drift")
    fr = load_strict(raw_dir / "provenance/failure_retention.json")
    fh = fr["preflight_failed_attempt_history"]
    require(fh["attempt_count"] == 14 and fh["passed_count"] == 11 and fh["failed_count"] == 3
            and sorted(fh["failed_attempt_ids"]) == failed_ids
            and fh["tiny_preflight_post_minimization_output"] is True
            and fh["bace_read_score_minimized"] is False
            and fh["bace_read_score_coordinate_output_written"] is False
            and "AtomID" in fh["cause"] and "JSON" in fh["cause"]
            and "Only tiny_preflight was post-minimization" in fh["cause"]
            and "read/score-only mode (no minimization, no coordinate output)" in fh["cause"],
            "failed preflight wording/counts drift")
    for pdb in ("7D2V", "7D5B"):
        rs = load_strict(raw_dir / "preflight/bace" / pdb / "read_score/preflight_result.json")
        require(rs["status"] == "passed" and rs["minimized"] is False and rs["coordinate_output_written"] is False,
                f"{pdb} read/score preflight drift")
        rd = load_strict(raw_dir / "preflight/bace" / pdb / "ligand-rdkit-preflight.json")
        require(rd["status"] == "passed" and rd["isomeric_inchikey_from_coordinates_3d"] == EXPECTED_ISOMERIC_INCHIKEY,
                f"{pdb} preflight RDKit drift")
        lc = load_strict(raw_dir / "preflight/bace" / pdb / "ligand-cctbx-preflight.json")
        require(lc["atom_names_match_expected"] and lc["elements_match_expected"]
                and lc["all_expected_heavy_bonds_present_unique_pairs"] and lc["chirality_all_centers_match_geostd"],
                f"{pdb} preflight ligand cctbx drift")


def verify_trials_and_caps(raw_dir: Path, trial_index: dict[str, Any], contract: dict[str, Any], receipt: dict[str, Any]) -> None:
    require(trial_index["schema"] == "bace-esmfold2-refinement-runs-index/1", "trial index schema drift")
    require(trial_index["attempts_per_slot"] == 1 and trial_index["retries_allowed"] is False and trial_index["retry_count"] == 0, "trial retry policy drift")
    require(trial_index["planned_slots"] == 4 and trial_index["attempted_slots"] == 4, "trial slot count drift")
    require(trial_index["successful_slot_count"] == 4 and trial_index["technical_failed_attempt_count"] == 0
            and trial_index["not_attempted_total_budget_count"] == 0, "trial outcome counts drift")
    require(trial_index["total_trial_wall_seconds"] <= 3600.0 and trial_index["total_trial_wall_budget_seconds"] == 3600.0,
            "trial total budget drift")
    entries = trial_index["entries"]
    require(len(entries) == 4 and [e["slot_id"] for e in entries] == SLOT_IDS, "trial slot order/set drift")
    require(len({e["slot_id"] for e in entries}) == 4, "duplicate trial slot")
    limits = contract["resource_limits"]
    require(limits["per_trial_wall_seconds"] == 900 and limits["per_trial_rss_anon_bytes"] == 8589934592
            and limits["per_trial_vm_rss_bytes"] == 12884901888 and limits["per_trial_rlimit_as_bytes"] == 34359738368
            and limits["poll_seconds"] == 0.25 and limits["wall_grace_seconds"] == 30
            and limits["total_four_trial_wall_budget_seconds"] == 3600
            and limits["total_budget_exhaustion_status"] == "NOT_ATTEMPTED_TOTAL_BUDGET", "resource limits drift")
    for entry, (slot, pdb_id, target, seed, isha, ibytes) in zip(entries, SLOTS):
        require(entry["pdb_id"] == pdb_id and entry["target"] == target and entry["input_seed"] == seed, f"trial identity drift: {slot}")
        require(entry["attempt_number"] == 1 and entry["attempts_per_slot"] == 1 and entry["retries_allowed"] is False, f"trial attempt field drift: {slot}")
        require(entry["status"] == "success" and entry["technical_failure"] is False and entry["reason"] is None, f"trial status drift: {slot}")
        require(entry["input_cif"]["sha256"] == isha and entry["input_cif"]["bytes"] == ibytes, f"trial input pin drift: {slot}")
        wrapper = entry["wrapper"]
        require(wrapper["returncode"] == 0 and wrapper["timed_out"] is False and wrapper["memory_limit_exceeded"] is False
                and wrapper["terminated_reason"] is None, f"trial wrapper failure drift: {slot}")
        require(entry["wall_seconds"] <= limits["per_trial_wall_seconds"], f"trial wall exceeds limit: {slot}")
        require(wrapper["peak_rss_anon_bytes"] <= limits["per_trial_rss_anon_bytes"]
                and wrapper["peak_vm_rss_bytes"] <= limits["per_trial_vm_rss_bytes"], f"trial memory exceeds limit: {slot}")
        require(wrapper["limits"]["wall_seconds"] == 900.0
                and wrapper["limits"]["rss_anon_bytes"] == 8589934592
                and wrapper["limits"]["rss_total_bytes"] == 12884901888
                and wrapper["limits"]["rlimit_as_bytes"] == 34359738368
                and wrapper["limits"]["poll_seconds"] == 0.25, f"trial wrapper limits drift: {slot}")
        cmd = wrapper["command"]
        require("refine_one.py" in " ".join(cmd) and "/tmp/bace-esmfold2-refinement-run-2026-12-17/preflight/66F.params" in " ".join(cmd), f"trial wrapper command drift: {slot}")
        require(entry["child_status"]["status"] == "success" and entry["child_status"]["readback_verified"] is True, f"child status drift: {slot}")
        require(entry["child_status"]["seed"] == 20261222 and entry["child_status"]["scorefunction"] == "ref2015_cart.wts", f"child settings drift: {slot}")
        require(entry["scores"]["seed"] == 20261222 and entry["scores"]["scorefunction"] == "ref2015_cart.wts", f"scores settings drift: {slot}")
        require(entry["scores"]["coordinate_constraint_weight"] == 1.0 and entry["scores"]["restraint_sd_angstrom"] == {
            "protein_backbone": 0.5, "ligand_heavy": 0.1, "unresolved_heavy": 0.05}, f"restraint settings drift: {slot}")
        require(entry["scores"]["constraint_counts"]["protein_backbone"] == (1664 if pdb_id == "7D2V" else 1544), f"backbone constraint count drift: {slot}")
        require(entry["scores"]["constraint_counts"]["ligand_heavy"] == 28, f"ligand constraint count drift: {slot}")
        require(math.isfinite(entry["scores"]["score_before_minimization"])
                and math.isfinite(entry["scores"]["score_after_minimization"]), f"non-finite trial score: {slot}")
        proto = entry["child_status"]["protocol"]
        require(proto["fastrelax_used"] is False
                and proto["repacking_used"] is False
                and proto["docking_used"] is False
                and proto["cartesian_ensemble_expansion_used"] is False
                and proto["loop_rebuilding_used"] is False
                and proto["ligand_sampling_or_translation_used"] is False
                and proto["deposited_coordinate_restraints_used"] is False
                and proto["protonation_or_tautomer_change_used"] is False, f"prohibited operation flag drift: {slot}")
        require(load_strict(raw_dir / "trials" / slot / "scores.json") == entry["scores"], f"raw trial scores drift: {slot}")
        require(load_strict(raw_dir / "trials" / slot / "status.json") == entry["child_status"], f"raw trial status drift: {slot}")
        require(load_strict(raw_dir / "trials" / slot / "bounded-run.json") == entry["wrapper"], f"raw bounded-run drift: {slot}")
    # cap arithmetic
    attempted = sum(1 for e in entries if e["status"] != "NOT_ATTEMPTED_TOTAL_BUDGET")
    consumed = contract["prior_consumed_model_slots"] + attempted
    remaining = contract["global_model_cap"] - consumed
    require(attempted == 4 and consumed == 10 and remaining == 20, "cap arithmetic drift")
    cap = receipt["cap_accounting"]
    require(cap["global_model_cap"] == 30 and cap["prior_consumed_model_slots"] == 6
            and cap["planned_refinement_slots"] == 4 and cap["attempted_refinement_slots"] == attempted
            and cap["successful_refinement_slots"] == trial_index["successful_slot_count"]
            and cap["consumed_total"] == consumed and cap["remaining_global_cap"] == remaining
            and cap["expected_remaining_if_all_attempted"] == 20 and cap["max_refined_outputs"] == 4
            and cap["attempts_per_slot"] == 1 and cap["retries_allowed"] is False and cap["retry_count"] == 0, "receipt cap accounting drift")
    require(contract["expected_consumed_total_if_all_attempted"] == 10
            and contract["expected_remaining_global_cap_if_all_attempted"] == 20, "contract cap expectation drift")
    require(receipt["settings"]["attempts_per_slot"] == 1 and receipt["settings"]["retries_allowed"] is False
            and receipt["settings"]["retry_count"] == 0, "receipt attempt/retry settings drift")
    require(receipt["settings"]["resource_limits"] == contract["resource_limits"], "receipt resource limits drift")
    require(set(receipt["refinement_results"]["slots"]) == set(SLOT_IDS)
            and len(receipt["refinement_results"]["slots"]) == 4, "receipt refinement slots drift")


def PATH_PARAMS(raw_dir: Path) -> Path:
    return raw_dir / "preflight/66F.params"


def verify_coordinate_analysis(raw_dir: Path, receipt: dict[str, Any], slot_inv: dict[str, Any],
                               paired: dict[str, Any], ledger: dict[str, Any]) -> dict[str, Any]:
    targets = load_strict(REPO_ROOT / "analysis/bace-esmfold2-hypotheses-raw-2026-12-17/inputs/targets.json")
    native_inventory = load_strict(REPO_ROOT / "analysis/bace-receptor-state-policy-run-2026-12-16/native_contact_inventory.json")
    wave12 = {pdb: load_strict(REPO_ROOT / "analysis/bace-verubecestat-redocking-run-2026-12-15/native-contact-reports" / f"{pdb}-native-contact-report.json")
              for pdb in ("7D2V", "7D5B")}
    require(sha(REPO_ROOT / "analysis/bace-receptor-state-policy-run-2026-12-16/native_contact_inventory.json") == EXPECTED_NATIVE_INVENTORY_SHA, "native inventory pin drift")
    require(sha(REPO_ROOT / "analysis/bace-verubecestat-redocking-run-2026-12-15/native-contact-reports/7D2V-native-contact-report.json") == EXPECTED_WAVE12_7D2V_SHA, "7D2V native report pin drift")
    require(sha(REPO_ROOT / "analysis/bace-verubecestat-redocking-run-2026-12-15/native-contact-reports/7D5B-native-contact-report.json") == EXPECTED_WAVE12_7D5B_SHA, "7D5B native report pin drift")
    inputs_doc = load_strict(raw_dir / "provenance/inputs.json")
    validation_index = load_strict(raw_dir / "provenance/validation_index.json")
    val_states = {e["slot_id"]: e["states"] for e in validation_index["entries"]}
    raw_artifacts = receipt["raw_artifacts"]
    raw_val_files = {p.relative_to(raw_dir).as_posix() for p in (raw_dir / "validation").rglob("*") if p.is_file()}
    indexed_raw_val_files = set()
    indexed_count = 0
    for ve in validation_index["entries"]:
        for state, st in ve["states"].items():
            if "artifacts" not in st:
                continue
            for rel, pin in st["artifacts"].items():
                rrel = f"validation/{ve['slot_id']}/{state}/{rel}"
                require(rrel in raw_artifacts and raw_artifacts[rrel] == pin and meta(raw_dir / rrel) == pin,
                        f"raw validation artifact incomplete/drift: {rrel}")
                indexed_raw_val_files.add(rrel)
                indexed_count += 1
    require(indexed_count == EXPECTED_VALIDATION_ARTIFACT_COUNT == len(indexed_raw_val_files),
            "validation artifact count drift")
    require(raw_val_files == indexed_raw_val_files, "raw validation artifact inventory mismatch")
    ref_metrics = {}
    for slot, pdb_id, target_name, seed, isha, ibytes in SLOTS:
        inp = next(x for x in inputs_doc["inputs"] if x["slot_id"] == slot)
        input_path = REPO_ROOT / inp["repo_relative_path"]
        require(meta(input_path) == {"bytes": ibytes, "sha256": isha}, f"input live pin drift: {slot}")
        refined_path = raw_dir / "refined" / slot / "refined.cif"
        require(refined_path.is_file(), f"missing refined output: {slot}")
        in_atoms = parse_cif_atoms(input_path)
        out_atoms = parse_cif_atoms(refined_path)
        require(len(in_atoms) == len(out_atoms), f"atom count drift: {slot}")
        for a, b in zip(in_atoms, out_atoms):
            require(atom_signature(a) == atom_signature(b), f"atom signature/pLDDT drift: {slot}")
            require(math.isfinite(float(np.linalg.norm(b["xyz"]))), f"non-finite refined coordinate: {slot}")
        require(all(a["group"] in ("ATOM", "HETATM") for a in in_atoms), "group drift")
        prot_in = [a for a in in_atoms if a["group"] == "ATOM" and a["chain"] == "A"]
        lig_in_map = {a["atom"]: a for a in in_atoms if a["group"] == "HETATM" and a["comp"] == "66F" and a["chain"] == "L"}
        lig_out_map = {a["atom"]: a for a in out_atoms if a["group"] == "HETATM" and a["comp"] == "66F" and a["chain"] == "L"}
        require(len(in_atoms) == (3267 if pdb_id == "7D2V" else 2968) + 28, f"input model atom inventory drift: {slot}")
        require(set(lig_in_map) == set(lig_out_map) == set(EXPECTED_LIGAND_HEAVY), f"ligand model inventory drift: {slot}")
        require(len(lig_in_map) == 28, f"ligand 28 heavy drift: {slot}")
        # full atom trace + hydrogen ledger
        full_path = raw_dir / "trials" / slot / "ros_minimized_full.pdb"
        require(full_path.is_file(), f"full trace missing: {slot}")
        full_atoms = parse_pdb_atoms(full_path)
        h_groups = {}
        for a in full_atoms:
            if a["element"] == "H":
                h_groups.setdefault((a["chain"], a["resseq"], a["comp"]), []).append(a["atom"])
        full_heavy = {(a["chain"], a["resseq"], a["atom"]): a for a in full_atoms if a["element"] != "H" and a["atom"] != "OXT"}
        require(len(full_heavy) == len(out_atoms), f"full trace heavy count drift: {slot}")
        for a in out_atoms:
            k = (a["chain"], int(a["label_seq"]), a["atom"])
            require(k in full_heavy and float(np.linalg.norm(full_heavy[k]["xyz"] - a["xyz"])) <= 1e-6, f"full trace mismatch: {slot}")
        oxt = [a for a in full_atoms if a["atom"] == "OXT"]
        require(len(oxt) == 1 and oxt[0]["chain"] == "A" and oxt[0]["resseq"] == (416 if pdb_id == "7D2V" else 386), f"OXT trace drift: {slot}")
        lig_h = sorted(a["atom"] for a in full_atoms if a["element"] == "H" and a["comp"] == "66F")
        require(lig_h == sorted(f"H{i}" for i in range(1, 18)), f"ligand H inventory drift: {slot}")
        # atom origin ledger check
        lslot = ledger["slots"][slot]
        require(lslot["pdb_id"] == pdb_id and lslot["target"] == target_name
                and lslot["input_prediction_sha256"] == isha and lslot["refined_output_sha256"] == sha(refined_path),
                f"ledger slot identity drift: {slot}")
        require(lslot["input_heavy_atom_count"] == len(out_atoms) == lslot["output_heavy_atom_count"], f"ledger count drift: {slot}")
        require(lslot["heavy_atom_inventory_exact"] is True and lslot["never_observed_deposited"] is True, f"ledger flags drift: {slot}")
        require(lslot["source_origin_counts"] == {"predicted_hypothesis": len(out_atoms)}, f"ledger source counts drift: {slot}")
        require(lslot["hydrogen_groups"] == [
            {"chain": c, "resseq": r, "resname": rn, "atom_names": sorted(ns), "count": len(ns), "origin": "H",
             "in_refined_heavy_atom_coordinate_output": False, "in_rosetta_full_atom_trace": True}
            for (c, r, rn), ns in sorted(h_groups.items())], f"hydrogen ledger drift: {slot}")
        require(lslot["hydrogen_count_full_atom_pose"] == sum(map(len, h_groups.values())), f"hydrogen count drift: {slot}")
        require(all(e["origin"] == "H" for e in lslot["hydrogen_groups"]), f"hydrogen origin drift: {slot}")
        require(lslot["terminal_oxt_in_full_atom_trace"] == (416 if pdb_id == "7D2V" else 386)
                and lslot["terminal_oxt_excluded_from_refined_cif"] is True, f"OXT ledger drift: {slot}")
        target_offset_oxt = int(targets["targets"][pdb_id]["auth_offset_from_label"])
        expected_oxt = [{
            "chain": oxt[0]["chain"], "label_seq": 416 if pdb_id == "7D2V" else 386,
            "auth_seq": (416 if pdb_id == "7D2V" else 386) + target_offset_oxt,
            "resname": oxt[0]["comp"], "atom": "OXT", "element": "O",
            "xyz": [float(round(float(x), 3)) for x in oxt[0]["xyz"]],
            "origin": "non_input_terminal_atom", "non_input": True,
            "in_full_atom_trace": True, "excluded_from_refined_cif": True,
        }]
        require(lslot.get("terminal_oxt_atoms") == expected_oxt, f"explicit terminal OXT records drift: {slot}")
        require(all(a["atom"] != "OXT" for a in out_atoms), "OXT leaked into refined CIF")
        ledger_atoms = {}
        for e in lslot["output_atoms"]:
            key = (e["group"], e["chain"], int(e["label_seq"]), e["resname"], e["atom"], e["element"])
            require(key not in ledger_atoms, f"duplicate ledger atom: {slot}")
            ledger_atoms[key] = e
        require(len(ledger_atoms) == len(out_atoms), f"ledger atom count drift: {slot}")
        require(set(e["output_origin"] for e in lslot["output_atoms"]) <= {"relaxed", "predicted_hypothesis", "H"}, "origin vocabulary drift")
        require(all(e["source_origin"] == "predicted_hypothesis" and e["never_observed_deposited"] is True for e in lslot["output_atoms"]), "origin source/never-observed drift")
        # recompute heavy displacement / drift
        unresolved_labels = {f"{x['label_range'][0]}-{x['label_range'][1]}": x for x in EXPECTED_UNRESOLVED[pdb_id]}
        tail_labels = {f"{x['label_range'][0]}-{x['label_range'][1]}": x for x in EXPECTED_TERMINAL_TAILS[pdb_id]}
        per_res_max = {}
        drift_all, drift_bb, drift_sc, drift_lig = [], [], [], []
        unres_labels = {k: e for k, e in {f"{x['label_range'][0]}-{x['label_range'][1]}": x for x in EXPECTED_UNRESOLVED[pdb_id]}.items()}
        unres_vals = {k: [] for k in unres_labels}
        resolved_vals = []
        moved_count = 0
        for a0, a1 in zip(in_atoms, out_atoms):
            key = (a1["group"], a1["chain"], int(a1["label_seq"]), a1["comp"], a1["atom"], a1["element"])
            e = ledger_atoms[key]
            d = float(np.linalg.norm(a1["xyz"] - a0["xyz"]))
            moved = (a0["xyz"].tolist() != a1["xyz"].tolist())
            require(close(e["displacement_angstrom"], d, 1e-8), f"ledger displacement drift: {slot} {key}")
            require(e["moved"] is moved, f"ledger moved flag drift: {slot} {key}")
            require(e["output_origin"] == ("relaxed" if moved else "predicted_hypothesis"), f"ledger output origin drift: {slot} {key}")
            label_i = int(a1["label_seq"])
            if a1["group"] != "ATOM":
                exp_region = "ligand_66F"
            elif any(u["label_range"][0] <= label_i <= u["label_range"][1] for u in unresolved_labels.values()):
                exp_region = "unresolved_loop_or_declared_unresolved"
            elif any(t["label_range"][0] <= label_i <= t["label_range"][1] for t in tail_labels.values()):
                exp_region = "terminal_unobserved_tail"
            else:
                exp_region = "resolved_region"
            require(e.get("drift_region") == exp_region, f"ledger drift_region drift: {slot} {key}")
            if moved:
                moved_count += 1
            drift_all.append(d)
            if a1["group"] == "ATOM":
                per_res_max[str(int(a1["label_seq"]))] = max(per_res_max.get(str(int(a1["label_seq"])), 0.0), d)
                if a1["atom"] in ("N", "CA", "C", "O"):
                    drift_bb.append(d)
                else:
                    drift_sc.append(d)
                unres = [k for k, u in unres_labels.items() if u["label_range"][0] <= int(a1["label_seq"]) <= u["label_range"][1]]
                if unres:
                    unres_vals[unres[0]].append(d)
                else:
                    resolved_vals.append(d)
            else:
                drift_lig.append(d)
        lig_rmsd = float(np.sqrt(np.mean(np.square(drift_lig))))
        lig_centroid = dist(
            np.array([lig_out_map[n]["xyz"] for n in EXPECTED_LIGAND_HEAVY]).mean(0),
            np.array([lig_in_map[n]["xyz"] for n in EXPECTED_LIGAND_HEAVY]).mean(0),
        )
        require(moved_count == sum(1 for e in lslot["output_atoms"] if e["output_origin"] == "relaxed")
                == lslot["output_origin_counts"]["relaxed"], f"moved count drift: {slot}")
        require(lslot["output_origin_counts"]["predicted_hypothesis"] == sum(1 for e in lslot["output_atoms"] if e["output_origin"] == "predicted_hypothesis"), f"unmoved count drift: {slot}")
        exp_drift_region_counts = {
            region: sum(1 for e in lslot["output_atoms"] if e["drift_region"] == region)
            for region in ("resolved_region", "unresolved_loop_or_declared_unresolved", "terminal_unobserved_tail", "ligand_66F")
        }
        require(lslot.get("drift_region_counts") == exp_drift_region_counts, f"ledger drift region counts drift: {slot}")
        require(paired["slots"][slot]["slot_id"] == slot and paired["slots"][slot]["pdb_id"] == pdb_id
                and paired["slots"][slot]["target"] == target_name and paired["slots"][slot]["input_seed"] == seed
                and paired["slots"][slot]["input_prediction_sha256"] == isha
                and paired["slots"][slot]["refined_output_sha256"] == sha(refined_path)
                and paired["slots"][slot]["status"] == "paired_validation_complete"
                and paired["slots"][slot]["geometry_improvement_is_not_experimental_accuracy"] is True
                and paired["slots"][slot]["selection_policy"] == "No selection by native RMSD, native contacts, confidence, or Rosetta score; all four refined outputs retained.",
                f"paired identity/field drift: {slot}")
        vsc_expected = {
            "schema": "bace-esmfold2-refinement-paired-slot/1",
            "unrefined": {"model_sha256": isha,
                          "summary_sha256": meta(raw_dir / "validation" / slot / "unrefined/cctbx-summary.json")["sha256"]},
            "refined": {"model_sha256": sha(refined_path),
                        "summary_sha256": meta(raw_dir / "validation" / slot / "refined/cctbx-summary.json")["sha256"]},
        }
        require(paired.get("validation_source_checks", {}).get(slot) == vsc_expected,
                f"paired validation_source_checks path/hash drift: {slot}")
        require(set(paired["slots"][slot]["categories"]) == set(CATEGORIES), f"paired category set drift: {slot}")
        cat = paired["slots"][slot]["categories"]
        disp_ref = cat["observed_predicted_displacement"]["refined"]["input_vs_refined"]
        disp_unref = cat["observed_predicted_displacement"]["unrefined"]["input_vs_refined"]
        inv = slot_inv["slots"][slot]
        require(inv["slot_id"] == slot and inv["pdb_id"] == pdb_id and inv["target"] == target_name
                and inv["input_seed"] == seed and inv["input_prediction_sha256"] == isha
                and inv["refined_output_sha256"] == sha(refined_path) and inv["trial_status"] == "success"
                and inv["ligand_isomeric_inchikey"] == EXPECTED_ISOMERIC_INCHIKEY
                and inv["ligand_rdkit_isomeric_inchikey"] == EXPECTED_ISOMERIC_INCHIKEY
                and inv["input_prediction_path"] == f"analysis/bace-esmfold2-hypotheses-raw-2026-12-17/predictions/{slot}/prediction.cif"
                and inv["refined_output_path"] == f"refined/{slot}/refined.cif"
                and inv["refined_output_bytes"] == refined_path.stat().st_size
                and inv["refined_output_bytes"] == raw_artifacts[f"refined/{slot}/refined.cif"]["bytes"],
                f"slot inventory identity/path/bytes drift: {slot}")
        rslot = receipt["refinement_results"]["slots"][slot]
        require(rslot["input_prediction_path"] == inv["input_prediction_path"]
                and rslot["refined_output_path"] == inv["refined_output_path"]
                and rslot["refined_output_bytes"] == inv["refined_output_bytes"],
                f"receipt duplicated slot path/bytes drift: {slot}")
        require(close(disp_ref["heavy_atom_rmsd_angstrom"], float(np.sqrt(np.mean(np.square(drift_all)))), 1e-9), f"drift heavy rmsd drift: {slot}")
        require(close(disp_ref["heavy_atom_max_displacement_angstrom"], float(np.max(drift_all)), 1e-9), f"drift heavy max drift: {slot}")
        require(close(disp_ref["protein_backbone_max_angstrom"], float(np.max(drift_bb)), 1e-9), f"backbone max drift: {slot}")
        require(close(disp_ref["ligand_heavy_rmsd_angstrom"], lig_rmsd, 1e-9), f"ligand rmsd drift: {slot}")
        require(close(disp_ref["ligand_centroid_shift_angstrom"], lig_centroid, 1e-9), f"ligand centroid drift: {slot}")
        require(close(inv["geometry_summary"]["ligand_heavy_rmsd_angstrom"], lig_rmsd, 1e-9), f"inventory ligand rmsd drift: {slot}")
        require(set(disp_ref["per_residue_max_drift_angstrom"]) == set(per_res_max)
                and all(close(disp_ref["per_residue_max_drift_angstrom"][k], per_res_max[k], 1e-9) for k in per_res_max),
                f"per-residue drift drift: {slot}")
        require(all(close(v, 0.0, 1e-9) for v in disp_unref["per_residue_max_drift_angstrom"].values()), f"unrefined self drift drift: {slot}")
        loop_expected_ranges = [
            range_drift_stats(in_atoms, out_atoms, u["label_range"], u["auth_range"], u["sequence"])
            for u in EXPECTED_UNRESOLVED[pdb_id]
        ]
        tail_expected_ranges = []
        for t in EXPECTED_TERMINAL_TAILS[pdb_id]:
            rr = range_drift_stats(in_atoms, out_atoms, t["label_range"], t["auth_range"], t["sequence"])
            rr["tighter_unresolved_restraint_applied"] = False
            rr["only_global_backbone_restraint_applied"] = True
            tail_expected_ranges.append(rr)
        assert_close_struct(disp_ref["loop_drift"]["ranges"], loop_expected_ranges, 1e-7, f"loop drift ranges:{slot}")
        assert_close_struct(disp_ref["terminal_tail_drift"]["ranges"], tail_expected_ranges, 1e-7, f"terminal tail drift ranges:{slot}")
        loop_max_all = max((r["all_atom_max_angstrom"] for r in loop_expected_ranges), default=None)
        loop_max_bb = max((r["backbone_max_angstrom"] for r in loop_expected_ranges), default=None)
        tail_max_all = max((r["all_atom_max_angstrom"] for r in tail_expected_ranges), default=None)
        tail_max_bb = max((r["backbone_max_angstrom"] for r in tail_expected_ranges), default=None)
        assert_close_struct(disp_ref["loop_drift"]["max_all_atom_angstrom"], loop_max_all, 1e-7, f"loop max all:{slot}")
        assert_close_struct(disp_ref["loop_drift"]["max_backbone_angstrom"], loop_max_bb, 1e-7, f"loop max bb:{slot}")
        assert_close_struct(disp_ref["terminal_tail_drift"]["max_all_atom_angstrom"], tail_max_all, 1e-7, f"tail max all:{slot}")
        assert_close_struct(disp_ref["terminal_tail_drift"]["max_backbone_angstrom"], tail_max_bb, 1e-7, f"tail max bb:{slot}")
        require(disp_ref["terminal_tail_drift"]["executed_tighter_unresolved_restraint_included"] is False,
                f"terminal tail restraint truth drift: {slot}")
        require(disp_ref["unresolved_region_drift"] == disp_ref["loop_drift"]["ranges"], "loop alias drift")
        assert_close_struct(lslot.get("loop_drift"), disp_ref["loop_drift"], 1e-7, f"ledger loop drift:{slot}")
        assert_close_struct(lslot.get("terminal_tail_drift"), disp_ref["terminal_tail_drift"], 1e-7, f"ledger tail drift:{slot}")
        # unrefined zero drift ranges / maxima
        for zr in disp_unref["loop_drift"]["ranges"] + disp_unref["terminal_tail_drift"]["ranges"]:
            require((zr["all_atom_max_angstrom"] == 0.0 and zr["backbone_max_angstrom"] == 0.0
                     and zr["all_atom_mean_angstrom"] == 0.0 and zr["backbone_mean_angstrom"] == 0.0),
                    f"unrefined zero drift range drift: {slot}")
        require(disp_unref["loop_drift"]["max_all_atom_angstrom"] == 0.0
                and disp_unref["terminal_tail_drift"]["max_all_atom_angstrom"] == 0.0, f"unrefined drift maxima drift: {slot}")
        # recompute deposited reference metrics independently
        target = targets["targets"][pdb_id]
        dep_atoms = parse_cif_atoms(REPO_ROOT / "analysis/bace-esmfold2-hypotheses-raw-2026-12-17/inputs" / f"{pdb_id}.cif")
        dep_ca = deposited_ca_map(dep_atoms)
        ref_json = load_strict(REPO_ROOT / "analysis/bace-esmfold2-hypotheses-raw-2026-12-17/inputs" / f"{pdb_id}_66F_reference.json")
        ref_coords = {a["atom"]: np.array(a["xyz"], float) for a in ref_json["atoms"]}
        offset = int(target["auth_offset_from_label"])
        for state, atoms, model_sha in (("unrefined", in_atoms, isha), ("refined", out_atoms, sha(refined_path))):
            m = compute_reference_metrics(atoms, pdb_id, target, dep_atoms, dep_ca, ref_coords,
                                           native_inventory["targets"][pdb_id],
                                           wave12[pdb_id]["required_catalytic_contacts"], offset)
            require(m["sequence"] == target["input_sequence"], f"sequence drift: {slot} {state}")
            c = cat["observed_predicted_displacement"][state]
            require(close(c["deposited_alignment"]["receptor_ca_kabsch_rmsd_angstrom"], m["alignment"]["receptor_ca_kabsch_rmsd_angstrom"], 1e-7), f"CA rmsd drift: {slot} {state}")
            require(close(c["deposited_alignment"]["ligand_primary_optimal_o11_o12_rmsd_angstrom"], m["alignment"]["ligand_primary_optimal_o11_o12_rmsd_angstrom"], 1e-7), f"ligand primary rmsd drift: {slot} {state}")
            require(m["alignment"]["ligand_primary_swap_o11_o12"] is c["deposited_alignment"]["ligand_primary_swap_o11_o12"], f"ligand swap drift: {slot} {state}")
            require(close(c["deposited_alignment"]["ligand_same_name_auxiliary_rmsd_angstrom"], m["alignment"]["ligand_same_name_auxiliary_rmsd_angstrom"], 1e-7), f"ligand aux rmsd drift: {slot} {state}")
            require(close(c["catalytic_dyad"]["max_abs_difference_angstrom"], m["catalytic_dyad_max_abs_difference_angstrom"], 1e-7), f"dyad drift: {slot} {state}")
            require(c["required_catalytic_contacts"]["recovered"] == m["required_recovered"]
                    and c["required_catalytic_contacts"]["total"] == m["required_total"], f"required contacts drift: {slot} {state}")
            for st, rec in m["native_contact_recovery"].items():
                require(c["native_contact_recovery"][st]["recovered_count"] == rec["recovered_count"]
                        and close(c["native_contact_recovery"][st]["recovered_fraction"], rec["recovered_fraction"], 1e-9), f"native contact drift: {slot} {state} {st}")
            require(c["pocket_plausibility"]["receptor_ligand_atom_pairs_le_4_5A"] == m["pocket"]["receptor_ligand_atom_pairs_le_4_5A"]
                    and c["pocket_plausibility"]["receptor_ligand_clash_pairs_lt_2_2A"] == m["pocket"]["receptor_ligand_clash_pairs_lt_2_2A"]
                    and c["pocket_plausibility"]["contacting_receptor_residue_count"] == m["pocket"]["contacting_receptor_residue_count"]
                    and close(c["pocket_plausibility"]["min_receptor_ligand_heavy_atom_distance_angstrom"], m["pocket"]["min_receptor_ligand_heavy_atom_distance_angstrom"], 1e-7),
                    f"pocket drift: {slot} {state}")
            # validation raw + ligand recomputation
            sdir = raw_dir / "validation" / slot / state
            summary = load_strict(sdir / "cctbx-summary.json")
            require(summary["slot_id"] == slot and summary["pdb_id"] == pdb_id and summary["state"] == state, f"validation identity drift: {slot} {state}")
            require(summary["model_sha256"] == model_sha, f"validation model hash drift: {slot} {state}")
            st_raw = val_states[slot][state]
            expected_model_bytes = ibytes if state == "unrefined" else refined_path.stat().st_size
            require(st_raw["model_bytes"] == expected_model_bytes and st_raw["model_sha256"] == model_sha,
                    f"validation committed model bytes/sha drift: {slot} {state}")
            if state == "unrefined":
                require(st_raw["model"] == f"analysis/bace-esmfold2-hypotheses-raw-2026-12-17/predictions/{slot}/prediction.cif"
                        and st_raw.get("model_path_kind") == "repo_relative",
                        f"validation unrefined repo-relative model path drift: {slot}")
            else:
                require(st_raw.get("model_path_kind") == "external_absolute" and Path(st_raw["model"]).is_absolute(),
                        f"validation refined external absolute model path drift: {slot}")
            require(summary["status"] == "cctbx_validators_completed", f"validation status drift: {slot} {state}")
            require(summary["reduce2_preflight"]["returncode"] == 0 and summary["reduce2_preflight"]["status"] == "passed", f"Reduce2 drift: {slot} {state}")
            require(summary["reduce2_ignore_missing_restraints"] is False and summary["legacy_holton_gate_used"] is False, f"validation flags drift: {slot} {state}")
            v = summary["cctbx_validators"]
            for mod in ("ramalyze", "rotalyze", "cbetadev", "chiral_validation", "omegalyze", "cablam", "clashscore2", "rama_z", "mp_geo", "ligand_66F_cctbx", "ligand_66F_rdkit"):
                require(v[mod]["returncode"] == 0 and v[mod]["status"] == "passed", f"{mod} failed: {slot} {state}")
            rc = raw_restraint_classes(sdir / "restraints-five-class.jsonl")
            st_cat = {catname: cat[catname][state] for catname in CATEGORIES}
            for cname in ("bonds", "angles", "dihedrals", "chiralities", "planarities"):
                require(st_cat["ligand"]["cctbx_ligand_outlier_counts"][cname] == rc[cname]["ligand_66F_outlier_count"], f"ligand outlier count drift: {slot} {state} {cname}")
            ram = v["ramalyze"]["summary_results"][""]
            rot = v["rotalyze"]["summary_results"][""]
            cb = v["cbetadev"]["summary_results"][""]
            ch = v["chiral_validation"]["summary_results"][""]
            om = v["omegalyze"]["summary_results"][""]
            cl = v["clashscore2"]["summary_results"][""]
            require(st_cat["topology"]["sequence_exact"] is True and st_cat["topology"]["protein_heavy_atom_count"] == len(prot_in)
                    and st_cat["topology"]["protein_atom_inventory_exact"] is True and st_cat["topology"]["ligand_heavy_atom_count"] == 28
                    and st_cat["topology"]["ligand_rdkit_matches_expected"] is True
                    and st_cat["topology"]["ligand_rdkit_isomeric_inchikey"] == EXPECTED_ISOMERIC_INCHIKEY, f"topology category drift: {slot} {state}")
            require(st_cat["continuity"]["peptide_bonds_complete"] is True and st_cat["continuity"]["peptide_bond_count"] == (415 if pdb_id == "7D2V" else 385), f"continuity category drift: {slot} {state}")
            require(st_cat["closure"]["all_unresolved_ranges_closed"] is True, f"closure category drift: {slot} {state}")
            exp_anchors = expected_anchors(m["by_res"], pdb_id, target["input_sequence"], offset)
            assert_close_struct(st_cat["anchors"]["anchors"], exp_anchors, 0.0, f"anchors list:{slot}:{state}")
            require(st_cat["anchors"]["anchor_count"] == len(exp_anchors)
                    == st_cat["anchors"]["expected_anchor_count"]
                    and st_cat["anchors"]["all_anchor_residues_present"] is True,
                    f"anchors category drift: {slot} {state}")
            exp_loop_keys = {f"{e['label_range'][0]}-{e['label_range'][1]}" for e in EXPECTED_UNRESOLVED[pdb_id]}
            require(set(st_cat["closure"]["unresolved_ranges"]) == exp_loop_keys, f"closure range set drift: {slot} {state}")
            for e in EXPECTED_UNRESOLVED[pdb_id]:
                keyrange = f"{e['label_range'][0]}-{e['label_range'][1]}"
                cr = st_cat["closure"]["unresolved_ranges"][keyrange]
                lo, hi = e["label_range"]
                model_seq = "".join(THREE[next(iter({x["comp"] for x in m["by_res"][i].values()}))] for i in range(lo, hi + 1))
                require(cr["expected_sequence"] == e["sequence"] and cr["model_sequence"] == model_seq
                        and cr["sequence_exact"] is True and cr["closed_to_flanks"] is True,
                        f"closure content drift: {slot} {state} {keyrange}")
            mp_counts = parse_mp_geo_counts(sdir / "cctbx-mp_geo.log", int(v["mp_geo"]["outlier_line_count"]))
            require(st_cat["bonds"]["mp_geo_bond_outlier_line_count"] == mp_counts["bond"]
                    and st_cat["bonds"]["mp_geo_combined_outlier_line_count"] == mp_counts["combined"]
                    and st_cat["angles"]["mp_geo_angle_outlier_line_count"] == mp_counts["angle"]
                    and st_cat["angles"]["mp_geo_combined_outlier_line_count"] == mp_counts["combined"],
                    f"mp_geo split counts drift: {slot} {state}")
            require("mp_geo_outlier_line_count" not in st_cat["bonds"]
                    and "mp_geo_outlier_line_count" not in st_cat["angles"], f"ambiguous mp_geo field remains: {slot} {state}")
            if slot == "7D2V_seed20261221" and state == "refined":
                require(mp_counts["bond"] == 1 and mp_counts["angle"] == 6,
                        "7D2V refined mp_geo split must be 1 bond + 6 angle lines")
            for cname in ("bonds", "angles"):
                require(st_cat[cname]["num_outliers"] == rc[cname]["num_outliers"]
                        and st_cat[cname]["num_total"] == rc[cname]["num_total"]
                        and st_cat[cname]["ligand_66F_outlier_count"] == rc[cname]["ligand_66F_outlier_count"]
                        and close(st_cat[cname]["outlier_percent"], rc[cname]["outlier_percent"], 1e-9), f"{cname} category drift: {slot} {state}")
            require(st_cat["chirality"]["chiral_validation"]["num_outliers"] == ch["num_outliers"]
                    and st_cat["chirality"]["chiral_validation"]["num_chiral_centers"] == ch["num_chiral_centers"]
                    and st_cat["chirality"]["ligand_cctbx_chirality_all_centers_match_geostd"] is True, f"chirality category drift: {slot} {state}")
            require(st_cat["cis_trans_omega"]["omegalyze"]["num_cis_general"] == om["num_cis_general"]
                    and st_cat["cis_trans_omega"]["omegalyze"]["num_twisted_general"] == om["num_twisted_general"]
                    and st_cat["cis_trans_omega"]["restraints_dihedrals_num_outliers"] == rc["dihedrals"]["num_outliers"], f"omega category drift: {slot} {state}")
            require(st_cat["ramachandran"]["ramalyze"]["num_outliers"] == ram["num_outliers"]
                    and close(st_cat["ramachandran"]["ramalyze"]["favored_percentage"], ram["favored_percentage"], 1e-9)
                    and st_cat["ramachandran"]["rama_z"] == v["rama_z"]["parsed"], f"ramachandran category drift: {slot} {state}")
            require(st_cat["rotamer"]["rotalyze"]["num_outliers"] == rot["num_outliers"], f"rotamer category drift: {slot} {state}")
            require(st_cat["cbeta"]["cbetadev"]["num_outliers"] == cb["num_outliers"], f"cbeta category drift: {slot} {state}")
            require(close(st_cat["all_atom_clashes"]["clashscore2"]["clashscore"], cl["clashscore"], 1e-8)
                    and st_cat["all_atom_clashes"]["clashscore2"]["num_clashes"] == cl["num_clashes"]
                    and st_cat["all_atom_clashes"]["reduce2_preflight"]["status"] == "passed", f"clash category drift: {slot} {state}")
            require(st_cat["water"]["water_atom_count"] == 0 and st_cat["water"]["waters_modeled"] is False
                    and st_cat["water"]["status"] == "no_waters_present", f"water category drift: {slot} {state}")
            require(st_cat["observed_predicted_displacement"]["status"] == "checked"
                    and st_cat["observed_predicted_displacement"]["selection_used"] is False, f"displacement category drift: {slot} {state}")
            rd_re = verify_ligand_raw_and_coords(sdir, model_sha, pdb_id, m["lig_map"], st_cat["ligand"])
            require(rd_re["isomeric_inchikey"] == EXPECTED_ISOMERIC_INCHIKEY, f"RDKit category drift: {slot} {state}")
            if state == "refined":
                require(st_cat["observed_predicted_displacement"]["input_vs_refined"]["moved_atom_count"] == moved_count
                        and st_cat["observed_predicted_displacement"]["input_vs_refined"]["hydrogen_count_full_atom_pose"] == sum(map(len, h_groups.values())), f"displacement drift fields: {slot}")
        # paired deltas present and recomputable
        s = paired["slots"][slot]
        require(set(s["categories"]) == set(CATEGORIES), f"category set drift: {slot}")
        for cat in CATEGORIES:
            require(s["categories"][cat]["status"] == "checked" and set(s["categories"][cat]) == {"unrefined", "refined", "delta", "status"}, f"category structure drift: {slot} {cat}")
            require(len(s["categories"][cat]["delta"]) > 0, f"empty category delta: {slot} {cat}")
            alias_paths = {
                "deposited_ca_rmsd_refined_minus_unrefined": ("deposited_alignment", "receptor_ca_kabsch_rmsd_angstrom"),
                "ligand_primary_rmsd_refined_minus_unrefined": ("deposited_alignment", "ligand_primary_optimal_o11_o12_rmsd_angstrom"),
                "ligand_primary_max_deviation_refined_minus_unrefined": ("deposited_alignment", "ligand_primary_optimal_o11_o12_max_deviation_angstrom"),
                "ligand_centroid_distance_refined_minus_unrefined": ("deposited_alignment", "ligand_centroid_distance_angstrom"),
                "catalytic_dyad_max_abs_difference_refined_minus_unrefined": ("catalytic_dyad", "max_abs_difference_angstrom"),
                "required_contacts_recovered_refined_minus_unrefined": ("required_catalytic_contacts", "recovered"),
                "pocket_contact_pairs_refined_minus_unrefined": ("pocket_plausibility", "receptor_ligand_atom_pairs_le_4_5A"),
                "pocket_clash_pairs_refined_minus_unrefined": ("pocket_plausibility", "receptor_ligand_clash_pairs_lt_2_2A"),
                "pocket_min_distance_refined_minus_unrefined": ("pocket_plausibility", "min_receptor_ligand_heavy_atom_distance_angstrom"),
            }
            for key, val in s["categories"][cat]["delta"].items():
                u = s["categories"][cat]["unrefined"]
                r = s["categories"][cat]["refined"]
                if cat == "observed_predicted_displacement" and key in alias_paths:
                    for part in alias_paths[key]:
                        u = u[part]; r = r[part]
                elif cat == "observed_predicted_displacement" and key == "native_contact_min_recovered_fraction_refined_minus_unrefined":
                    u = min(v["recovered_fraction"] for v in u["native_contact_recovery"].values())
                    r = min(v["recovered_fraction"] for v in r["native_contact_recovery"].values())
                else:
                    path = key.split("|")
                    try:
                        for part in path:
                            u = u[part]; r = r[part]
                    except Exception as exc:
                        raise ValueError(f"delta path invalid: {slot} {cat} {key}: {exc}") from exc
                if isinstance(u, (int, float)) and not isinstance(u, bool) and isinstance(r, (int, float)) and not isinstance(r, bool):
                    require(close(val, float(r) - float(u), 1e-8), f"delta mismatch: {slot} {cat} {key}")
        req_alias = {
            "deposited_ca_rmsd_refined_minus_unrefined",
            "ligand_primary_rmsd_refined_minus_unrefined",
            "ligand_centroid_distance_refined_minus_unrefined",
            "catalytic_dyad_max_abs_difference_refined_minus_unrefined",
            "required_contacts_recovered_refined_minus_unrefined",
            "native_contact_min_recovered_fraction_refined_minus_unrefined",
            "pocket_clash_pairs_refined_minus_unrefined",
        }
        dd = s["categories"]["observed_predicted_displacement"]["delta"]
        require(req_alias <= set(dd), f"missing displacement paired delta: {slot}")
        # Full slot_inventory geometry/score validation against paired/raw/trial data.
        cat = paired["slots"][slot]["categories"]
        disp_ref = cat["observed_predicted_displacement"]["refined"]["input_vs_refined"]
        gu, gr = cat["ligand"]["unrefined"], cat["ligand"]["refined"]
        expected_geo = {
            "input_vs_refined_heavy_atom_rmsd_angstrom": disp_ref["heavy_atom_rmsd_angstrom"],
            "input_vs_refined_heavy_atom_max_displacement_angstrom": disp_ref["heavy_atom_max_displacement_angstrom"],
            "protein_backbone_max_drift_angstrom": disp_ref["protein_backbone_max_angstrom"],
            "ligand_heavy_rmsd_angstrom": disp_ref["ligand_heavy_rmsd_angstrom"],
            "ligand_centroid_shift_angstrom": disp_ref["ligand_centroid_shift_angstrom"],
            "unresolved_region_max_drift_angstrom": disp_ref["loop_drift"]["max_all_atom_angstrom"],
            "loop_unresolved_max_all_atom_drift_angstrom": disp_ref["loop_drift"]["max_all_atom_angstrom"],
            "loop_unresolved_max_backbone_drift_angstrom": disp_ref["loop_drift"]["max_backbone_angstrom"],
            "terminal_tail_max_all_atom_drift_angstrom": disp_ref["terminal_tail_drift"]["max_all_atom_angstrom"],
            "terminal_tail_max_backbone_drift_angstrom": disp_ref["terminal_tail_drift"]["max_backbone_angstrom"],
            "terminal_tail_tight_restraints_executed": False,
            "loop_drift": disp_ref["loop_drift"],
            "terminal_tail_drift": disp_ref["terminal_tail_drift"],
            "unresolved_region_drift": disp_ref["unresolved_region_drift"],
            "clashscore_unrefined": cat["all_atom_clashes"]["unrefined"]["clashscore2"]["clashscore"],
            "clashscore_refined": cat["all_atom_clashes"]["refined"]["clashscore2"]["clashscore"],
            "clashscore_delta": cat["all_atom_clashes"]["refined"]["clashscore2"]["clashscore"] - cat["all_atom_clashes"]["unrefined"]["clashscore2"]["clashscore"],
            "combined_restraints_bonds_outliers_unrefined": cat["bonds"]["unrefined"]["num_outliers"],
            "combined_restraints_bonds_outliers_refined": cat["bonds"]["refined"]["num_outliers"],
            "combined_restraints_angles_outliers_unrefined": cat["angles"]["unrefined"]["num_outliers"],
            "combined_restraints_angles_outliers_refined": cat["angles"]["refined"]["num_outliers"],
            "ramachandran_outliers_unrefined": cat["ramachandran"]["unrefined"]["ramalyze"]["num_outliers"],
            "ramachandran_outliers_refined": cat["ramachandran"]["refined"]["ramalyze"]["num_outliers"],
            "mp_geo_bond_outlier_lines_unrefined": cat["bonds"]["unrefined"]["mp_geo_bond_outlier_line_count"],
            "mp_geo_bond_outlier_lines_refined": cat["bonds"]["refined"]["mp_geo_bond_outlier_line_count"],
            "mp_geo_angle_outlier_lines_unrefined": cat["angles"]["unrefined"]["mp_geo_angle_outlier_line_count"],
            "mp_geo_angle_outlier_lines_refined": cat["angles"]["refined"]["mp_geo_angle_outlier_line_count"],
            "mp_geo_combined_outlier_lines_unrefined": cat["bonds"]["unrefined"]["mp_geo_combined_outlier_line_count"],
            "mp_geo_combined_outlier_lines_refined": cat["bonds"]["refined"]["mp_geo_combined_outlier_line_count"],
            "ligand_cctbx_bonds_over_4esd_unrefined": gu["bonds_over_4esd"],
            "ligand_cctbx_bonds_over_4esd_refined": gr["bonds_over_4esd"],
            "ligand_cctbx_outlier_counts_unrefined": gu["cctbx_ligand_outlier_counts"],
            "ligand_cctbx_outlier_counts_refined": gr["cctbx_ligand_outlier_counts"],
            "ligand_cctbx_angles_over_4esd_unrefined": gu["angles_over_4esd"],
            "ligand_cctbx_angles_over_4esd_refined": gr["angles_over_4esd"],
            "refined_ligand_geometry_clean": gr["ligand_geometry_clean"],
            "refined_ligand_geometry_cleanliness": gr["geometry_cleanliness"],
            "residual_refined_ligand_geometry_blocker": not bool(gr["ligand_geometry_clean"]),
            "deposited_receptor_ca_rmsd_unrefined": cat["observed_predicted_displacement"]["unrefined"]["deposited_alignment"]["receptor_ca_kabsch_rmsd_angstrom"],
            "deposited_receptor_ca_rmsd_refined": cat["observed_predicted_displacement"]["refined"]["deposited_alignment"]["receptor_ca_kabsch_rmsd_angstrom"],
            "deposited_ligand_primary_rmsd_unrefined": cat["observed_predicted_displacement"]["unrefined"]["deposited_alignment"]["ligand_primary_optimal_o11_o12_rmsd_angstrom"],
            "deposited_ligand_primary_rmsd_refined": cat["observed_predicted_displacement"]["refined"]["deposited_alignment"]["ligand_primary_optimal_o11_o12_rmsd_angstrom"],
            "catalytic_dyad_max_abs_difference_unrefined": cat["observed_predicted_displacement"]["unrefined"]["catalytic_dyad"]["max_abs_difference_angstrom"],
            "catalytic_dyad_max_abs_difference_refined": cat["observed_predicted_displacement"]["refined"]["catalytic_dyad"]["max_abs_difference_angstrom"],
            "required_catalytic_contacts_recovered_unrefined": cat["observed_predicted_displacement"]["unrefined"]["required_catalytic_contacts"]["recovered"],
            "required_catalytic_contacts_recovered_refined": cat["observed_predicted_displacement"]["refined"]["required_catalytic_contacts"]["recovered"],
            "required_catalytic_contacts_total": cat["observed_predicted_displacement"]["refined"]["required_catalytic_contacts"]["total"],
            "pocket_clash_pairs_unrefined": cat["observed_predicted_displacement"]["unrefined"]["pocket_plausibility"]["receptor_ligand_clash_pairs_lt_2_2A"],
            "pocket_clash_pairs_refined": cat["observed_predicted_displacement"]["refined"]["pocket_plausibility"]["receptor_ligand_clash_pairs_lt_2_2A"],
        }
        assert_close_struct(inv["geometry_summary"], expected_geo, 1e-7, f"slot geometry summary:{slot}")
        raw_scores = load_strict(raw_dir / "trials" / slot / "scores.json")
        raw_status = load_strict(raw_dir / "trials" / slot / "status.json")
        raw_bounded = load_strict(raw_dir / "trials" / slot / "bounded-run.json")
        assert_close_struct(inv["score_before_minimization"], raw_scores["score_before_minimization"], 1e-8, f"score before:{slot}")
        assert_close_struct(inv["score_after_minimization"], raw_scores["score_after_minimization"], 1e-8, f"score after:{slot}")
        assert_close_struct(inv["score_delta"], raw_scores["score_delta"], 1e-8, f"score delta:{slot}")
        require(inv["scorefunction"] == raw_scores["scorefunction"] == "ref2015_cart.wts"
                and inv["scorefunction_sha256"] == raw_scores["scorefunction_sha256"] == EXPECTED_SCOREFUNCTION_SHA
                and inv["constraint_counts"] == raw_scores["constraint_counts"]
                and inv["restraint_sd_angstrom"] == raw_scores["restraint_sd_angstrom"]
                and inv["disulfides"] == raw_scores["disulfides"]
                and inv["ligand_heavy_atom_count"] == raw_scores["ligand_heavy_atom_count"] == 28
                and inv["ligand_hydrogen_count"] == raw_scores["ligand_hydrogen_count"] == 17
                and inv["plddt_b_factor_copied_from_input"] is True
                and inv["pLDDT_PAE_linked_not_accuracy_evidence"] is True
                and inv["attempt_number"] == 1
                and inv["technical_failure"] is False
                and inv["trial_status"] == raw_status["status"] == "success",
                f"slot score/provenance fields drift: {slot}")
        ru = inv["resource_usage"]
        require(close(ru["wall_seconds"], raw_bounded["elapsed_seconds"], 1e-6)
                and ru["limits"] == raw_bounded["limits"]
                and ru["peak_rss_anon_bytes"] == raw_bounded["peak_rss_anon_bytes"]
                and ru["peak_vm_rss_bytes"] == raw_bounded["peak_vm_rss_bytes"]
                and ru["peak_vm_peak_bytes"] == raw_bounded["peak_vm_peak_bytes"]
                and ru["returncode"] == raw_bounded["returncode"]
                and ru["terminated_reason"] == raw_bounded["terminated_reason"]
                and ru["timed_out"] == raw_bounded["timed_out"]
                and ru["memory_limit_exceeded"] == raw_bounded["memory_limit_exceeded"],
                f"slot resource fields drift: {slot}")
        ref_metrics[slot] = {"moved_count": moved_count, "lig_rmsd": lig_rmsd, "lig_centroid": lig_centroid}
    return ref_metrics


def verify_claims_and_historical(receipt: dict[str, Any], hist: dict[str, Any], raw_dir: Path,
                                 contract: dict[str, Any]) -> None:
    flags = receipt["claim_flags"]
    require(flags == EXPECTED_FLAGS, "claim_flags drift")
    for key in ("docking_eligible", "eligible_states", "docking_executed", "candidate_promotion_allowed",
                "all_19_wave13_blockers_unresolved", "wave13_blockers_resolved_count",
                "synthetic_criterion_owner_approved", "owner_approved_rmsd_threshold",
                "native_redocking_gates_relaxed", "refined_ligand_geometry_clean",
                "ligand_geometry_outliers_remain", "geometry_cleanliness_blocker"):
        require(receipt[key] == EXPECTED_FLAGS[key], f"top-level claim flag drift: {key}")
    require(receipt["unchanged_redocking_gates"] == EXPECTED_UNCHANGED_GATES, "unchanged redocking gates drift")
    require(contract["unchanged_redocking_gates"] == EXPECTED_UNCHANGED_GATES, "contract redocking gates drift")
    require(contract["claim_flags_required"]["docking_eligible"] is False
            and contract["claim_flags_required"]["eligible_states"] == 0
            and contract["claim_flags_required"]["candidate_promotion_allowed"] is False
            and contract["claim_flags_required"]["synthetic_criterion_owner_approved"] is False, "contract claim flags drift")
    require(receipt["wave13_independent_structural_blocker_count"] == 19
            and len(receipt["wave13_blockers_retained"]) == 19
            and all(b["retained"] is True and b["resolved_by_wave16_refinement"] is False for b in receipt["wave13_blockers_retained"]),
            "Wave13 blockers retention drift")
    blockers_src = load_strict(REPO_ROOT / "analysis/bace-receptor-state-policy-run-2026-12-16/blockers.json")
    require([b["code"] for b in receipt["wave13_blockers_retained"]] == [b["code"] for b in blockers_src["blockers"]], "blocker codes drift")
    require(receipt["refinement_results"]["successful_refined_output_count"] == 4
            and receipt["refinement_results"]["maximum_refined_outputs"] == 4
            and receipt["refinement_results"]["technical_failed_trial_count"] == 0
            and receipt["refinement_results"]["not_attempted_total_budget_count"] == 0, "refinement result counts drift")
    require(receipt["refinement_results"]["no_selection_by_native_rmsd_contacts_confidence_or_rosetta_score"] is True
            and receipt["refinement_results"]["geometry_improvement_is_not_experimental_accuracy"] is True, "selection boundary drift")
    require(receipt["atom_origin_ledger"]["vocabulary"] == ["predicted_hypothesis", "relaxed", "H"]
            and receipt["atom_origin_ledger"]["never_relabel_observed_deposited"] is True
            and receipt["atom_origin_ledger"]["observed_deposited_used_for_prediction_atoms"] is False, "ledger summary drift")
    # historical live checks
    roots = {
        "wave11": "analysis/bace-pair-readiness-run-2026-12-15",
        "wave12": "analysis/bace-verubecestat-redocking-run-2026-12-15",
        "wave13": "analysis/bace-receptor-state-policy-run-2026-12-16",
        "wave14": "analysis/bace-template-feasibility-run-2026-12-16",
        "expanded_donor_raw": "analysis/bace-expanded-donor-raw-2026-12-16",
        "expanded_donor_run": "analysis/bace-expanded-donor-run-2026-12-16",
        "human_iris_raw": "analysis/bace-human-iris-expression-raw-2026-12-17",
        "human_iris_run": "analysis/bace-human-iris-expression-run-2026-12-17",
        "wave15_esmfold2_raw": "analysis/bace-esmfold2-hypotheses-raw-2026-12-17",
        "wave15_esmfold2_run": "analysis/bace-esmfold2-hypotheses-run-2026-12-17",
    }
    for key, rel in roots.items():
        require(tree_record(REPO_ROOT / rel) == EXPECTED_HISTORICAL[key], f"live historical tree drift: {key}")
        require(hist[key] == EXPECTED_HISTORICAL[key], f"historical doc tree drift: {key}")
    for key, rel in {
        "wave13_receipt_sha256": "analysis/bace-receptor-state-policy-run-2026-12-16/receipt.json",
        "wave14_receipt_sha256": "analysis/bace-template-feasibility-run-2026-12-16/receipt.json",
        "expanded_donor_receipt_sha256": "analysis/bace-expanded-donor-run-2026-12-16/receipt.json",
        "human_iris_receipt_sha256": "analysis/bace-human-iris-expression-run-2026-12-17/receipt.json",
        "wave15_esmfold2_receipt_sha256": "analysis/bace-esmfold2-hypotheses-run-2026-12-17/receipt.json",
    }.items():
        require(sha(REPO_ROOT / rel) == EXPECTED_HISTORICAL_RECEIPTS[key] == hist[key], f"historical receipt drift: {key}")
    require(hist["wave13_blocker_count"] == 19 and hist["all_19_wave13_blockers_unresolved"] is True
            and hist["wave13_blockers_resolved_by_refinement_count"] == 0
            and hist["wave13_blockers_sha256"] == EXPECTED_BLOCKERS_SHA
            and hist["wave13_blocker_codes"] == [b["code"] for b in blockers_src["blockers"]]
            and hist["wave13_blockers_source"] == "analysis/bace-receptor-state-policy-run-2026-12-16/blockers.json"
            and hist["unresolved_donor_modeling_limitations_retained"] is True
            and hist["native_redocking_gates_relaxed"] is False
            and hist["historical_artifacts_modified"] is False
            and hist["prior_wave15_refinement_lanes_unchanged"] is True
            and hist["unified_wave_accounting"] == {
                "historical_runs": 14,
                "historical_outputs": 85,
                "historical_tracked_input_pins": 21,
                "additive_wave16_refinement_receipt": True,
                "included_in_unified_numerical_wave_count": False,
                "unified_wave_receipt_counts_modified": False,
                "prior_wave15_additive_lanes_unchanged": True,
            },
            "historical preservation content drift")


def verify_receipt_crosschecks(receipt: dict[str, Any], contract: dict[str, Any], env_doc: dict[str, Any],
                               inputs_doc: dict[str, Any], preflight: dict[str, Any], trial_index: dict[str, Any],
                               slot_inv: dict[str, Any], paired: dict[str, Any], ledger: dict[str, Any],
                               hist: dict[str, Any], failure_doc: dict[str, Any], source_doc: dict[str, Any],
                               raw_dir: Path) -> None:
    require(receipt["authorization"] == contract["authorization"] and receipt["scope"] == contract["scope"],
            "receipt authorization/scope drift")
    require(receipt["contract_sha256"] == meta(raw_dir / "provenance/contract.json")["sha256"], "receipt contract sha drift")
    settings = receipt["settings"]
    require(settings["protocol_id"] == contract["protocol"]["protocol_id"]
            and settings["seed"] == contract["protocol"]["seed"] == 20261222
            and settings["seed_options"] == contract["protocol"]["seed_options"]
            and settings["scorefunction"] == env_doc["scorefunction"]
            and settings["coordinate_constraint_weight"] == 1.0
            and settings["restraint_sd_angstrom"] == contract["protocol"]["restraints"]
            and settings["minimizer"] == contract["protocol"]["minimizer"]
            and settings["prohibited_operations"] == contract["protocol"]["prohibited_operations"]
            and settings["attempts_per_slot"] == contract["attempts_per_slot"] == 1
            and settings["retries_allowed"] is contract["retries_allowed"] is False
            and settings["retry_count"] == contract["retry_count"] == 0
            and settings["disulfide_pairs_label"] == contract["protocol"]["disulfide_pairs_label"]
            and settings["unresolved_regions"] == contract["protocol"]["unresolved_regions"]
            and settings["resource_limits"] == contract["resource_limits"], "receipt settings vs contract/env drift")
    rr = receipt["refinement_results"]
    assert_close_struct(rr["slots"], slot_inv["slots"], 1e-7, "receipt slots vs slot_inventory")
    expected_geom = {slot: slot_inv["slots"][slot]["geometry_summary"] for slot in SLOT_IDS}
    assert_close_struct(rr["geometry_findings"], expected_geom, 1e-7, "receipt geometry_findings vs slot_inventory")
    require(rr["successful_refined_output_count"] == 4 == trial_index["successful_slot_count"]
            and rr["maximum_refined_outputs"] == 4
            and rr["technical_failed_trial_count"] == trial_index["technical_failed_attempt_count"] == 0
            and rr["not_attempted_total_budget_count"] == trial_index["not_attempted_total_budget_count"] == 0
            and close(rr["total_trial_wall_seconds"], trial_index["total_trial_wall_seconds"], 1e-6)
            and rr["no_selection_by_native_rmsd_contacts_confidence_or_rosetta_score"] is True
            and rr["geometry_improvement_is_not_experimental_accuracy"] is True,
            "receipt refinement_results counts drift")
    gc = rr["geometry_cleanliness"]
    expected_pair_counts = {
        slot: {"unrefined": slot_inv["slots"][slot]["geometry_summary"]["ligand_cctbx_outlier_counts_unrefined"],
               "refined": slot_inv["slots"][slot]["geometry_summary"]["ligand_cctbx_outlier_counts_refined"]}
        for slot in SLOT_IDS
    }
    require(gc["refined_ligand_geometry_clean"] is False and gc["geometry_cleanliness_blocker"] is True
            and gc["validator_execution_is_not_geometry_cleanliness"] is True
            and gc["terminal_tail_tight_restraints_executed"] is False, "receipt geometry cleanliness flags drift")
    assert_close_struct(gc["paired_66F_outlier_counts"], expected_pair_counts, 0.0, "receipt paired 66F counts")
    assert_close_struct(gc["residual_refined_66F_outlier_counts"],
                        {slot: expected_pair_counts[slot]["refined"] for slot in SLOT_IDS}, 0.0,
                        "receipt residual 66F counts")
    require(gc["terminal_tail_drift_summary"] == {
        slot: {"max_all_atom_angstrom": slot_inv["slots"][slot]["geometry_summary"]["terminal_tail_max_all_atom_drift_angstrom"],
               "max_backbone_angstrom": slot_inv["slots"][slot]["geometry_summary"]["terminal_tail_max_backbone_drift_angstrom"],
               "executed_tighter_unresolved_restraint_included": False} for slot in SLOT_IDS},
        "receipt terminal tail summary drift")
    require(gc["loop_drift_summary"] == {
        slot: {"max_all_atom_angstrom": slot_inv["slots"][slot]["geometry_summary"]["loop_unresolved_max_all_atom_drift_angstrom"],
               "max_backbone_angstrom": slot_inv["slots"][slot]["geometry_summary"]["loop_unresolved_max_backbone_drift_angstrom"]}
        for slot in SLOT_IDS}, "receipt loop drift summary drift")
    # cap block vs contract/trial index
    cap = receipt["cap_accounting"]
    attempted = sum(1 for e in trial_index["entries"] if e["status"] != "NOT_ATTEMPTED_TOTAL_BUDGET")
    consumed = contract["prior_consumed_model_slots"] + attempted
    require(cap["global_model_cap"] == contract["global_model_cap"] == 30
            and cap["prior_consumed_model_slots"] == contract["prior_consumed_model_slots"] == 6
            and cap["planned_refinement_slots"] == contract["planned_refinement_slots"] == 4
            and cap["attempted_refinement_slots"] == attempted == 4
            and cap["successful_refinement_slots"] == trial_index["successful_slot_count"] == 4
            and cap["consumed_total"] == consumed == 10
            and cap["remaining_global_cap"] == contract["global_model_cap"] - consumed == 20
            and cap["max_refined_outputs"] == 4 and cap["attempts_per_slot"] == 1
            and cap["retries_allowed"] is False and cap["retry_count"] == 0
            and cap["total_budget_exhaustion_status"] == "NOT_ATTEMPTED_TOTAL_BUDGET", "receipt cap cross-check drift")
    # paired receipt block vs paired doc
    pv = receipt["paired_validation"]
    require(pv["file"] == "paired_validation.json" and pv["category_count"] == paired["category_count"] == 15
            and pv["categories"] == paired["categories"] == CATEGORIES
            and pv["all_slots_paired_validation_complete"] is True
            and pv["reduce2_ignore_missing_restraints"] == paired["reduce2_ignore_missing_restraints"] is False
            and pv["legacy_holton_aggregate_gate_used"] == paired["legacy_holton_aggregate_gate_used"] is False
            and pv["rdkit_isomeric_identity_recomputed"] is True
            and pv["ligand_isomeric_inchikey"] == paired["rdkit_isomeric_inchikey_expected"] == EXPECTED_ISOMERIC_INCHIKEY
            and pv["original_plddt_pae_linked_not_accuracy_evidence"] == paired["original_plddt_pae_linked_not_accuracy_evidence"] is True
            and pv["no_hard_geometry_gate_or_accuracy_claim"] is True,
            "receipt paired_validation block drift")
    require(set(pv) == {"file", "category_count", "categories", "all_slots_paired_validation_complete",
                        "reduce2_ignore_missing_restraints", "legacy_holton_aggregate_gate_used",
                        "rdkit_isomeric_identity_recomputed", "ligand_isomeric_inchikey",
                        "original_plddt_pae_linked_not_accuracy_evidence", "no_hard_geometry_gate_or_accuracy_claim"},
            f"receipt paired_validation block keys drift: {sorted(pv)}")
    # ledger receipt block vs ledger doc
    aol = receipt["atom_origin_ledger"]
    require(aol["file"] == "atom_origin_ledger.json" and aol["extension_version"] == ledger["extension_version"]
            and aol["vocabulary"] == ledger["vocabulary"] == ["predicted_hypothesis", "relaxed", "H"]
            and aol["never_relabel_observed_deposited"] == ledger["never_relabel_observed_deposited"] is True
            and aol["observed_deposited_used_for_prediction_atoms"] == ledger["observed_deposited_used_for_prediction_atoms"] is False,
            "receipt atom_origin_ledger block drift")
    expected_aol_counts = {
        slot: {
            "input_heavy_atom_count": ledger["slots"][slot]["input_heavy_atom_count"],
            "output_heavy_atom_count": ledger["slots"][slot]["output_heavy_atom_count"],
            "output_origin_counts": ledger["slots"][slot]["output_origin_counts"],
            "hydrogen_count_full_atom_pose": ledger["slots"][slot]["hydrogen_count_full_atom_pose"],
            "terminal_oxt_excluded_from_refined_cif": ledger["slots"][slot]["terminal_oxt_excluded_from_refined_cif"],
            "terminal_oxt_entries": len(ledger["slots"][slot]["terminal_oxt_atoms"]),
            "drift_region_counts": ledger["slots"][slot]["drift_region_counts"],
        } for slot in SLOT_IDS
    }
    require(aol["per_slot_counts"] == expected_aol_counts, "receipt atom-origin summary counts drift")
    origin_raw = load_strict(raw_dir / "provenance/atom_origin_extension.json")
    require(ledger["moved_rule"] == origin_raw["moved_rule"]
            and ledger["extension_version"] == origin_raw["extension_version"],
            "ledger moved_rule/extension drift")
    require(paired["date"] == DATE
            and paired["alignment_frame"] == source_doc["alignment_frame"]
            and paired["profile"] == source_doc["validation_profile"]
            and paired["original_plddt_pae_linked_not_accuracy_evidence"] is True
            and paired["selection_policy"] == "No selection by native RMSD, native contacts, confidence, or Rosetta score; all four refined outputs retained; geometry improvement is not experimental accuracy and cannot clear blockers."
            and paired["legacy_holton_aggregate_gate_used"] is False
            and paired["reduce2_ignore_missing_restraints"] is False
            and paired["rdkit_isomeric_inchikey_expected"] == EXPECTED_ISOMERIC_INCHIKEY
            and set(paired["validation_source_checks"]) == set(SLOT_IDS),
            "paired validation top-level duplicated fields drift")
    # historical, failure, preflight blocks vs loaded source docs/raw
    hp = receipt["historical_preservation"]
    require(hp["file"] == "historical_preservation.json"
            and hp["historical_artifacts_modified"] == hist["historical_artifacts_modified"] is False
            and hp["prior_wave15_additive_lanes_unchanged"] == hist["prior_wave15_refinement_lanes_unchanged"] is True
            and hp["unified_wave_accounting"] == hist["unified_wave_accounting"],
            "receipt historical_preservation block drift")
    fb = receipt["failure_retention"]
    require(fb["file"] == "failure_retention.json"
            and fb["successful_slot_count"] == failure_doc["successful_slot_count"] == 4
            and fb["technical_failed_attempt_count"] == failure_doc["technical_failed_attempt_count"] == 0
            and fb["not_attempted_total_budget_count"] == failure_doc["not_attempted_total_budget_count"] == 0
            and fb["all_attempts_retained"] == failure_doc["all_attempts_retained"] is True
            and fb["selection_performed"] == failure_doc["selection_performed"] is False,
            "receipt failure_retention block drift")
    rp = receipt["preflight"]
    require(rp["status"] == preflight["status"] == "PREFLIGHT_PASSED"
            and rp["attempt_count"] == preflight["attempt_count"] == 14
            and rp["passed_count"] == preflight["passed_count"] == 14
            and rp["failed_count"] == preflight["failed_count"] == 0
            and rp["attempt_ids"] == [a["attempt_id"] for a in preflight["attempts"]]
            and rp["tiny_fixture_passed"] is True and rp["bace_7D2V_read_score_passed"] is True
            and rp["bace_7D5B_read_score_passed"] is True
            and rp["failed_attempt_history_retained"] is True
            and rp["failed_attempt_history"] == failure_doc["preflight_failed_attempt_history"],
            "receipt preflight block drift")
    # source_provenance unconditionally cross-checked
    sp = source_doc["preflight"]
    require(sp["status"] == preflight["status"] and sp["attempt_count"] == preflight["attempt_count"] == 14
            and sp["passed_count"] == preflight["passed_count"] == 14 and sp["failed_count"] == 0
            and sp["attempt_ids"] == rp["attempt_ids"]
            and sp["tiny_fixture_passed"] is True and sp["bace_7D2V_read_score_passed"] is True
            and sp["bace_7D5B_read_score_passed"] is True
            and sp["failed_attempt_history_retained"] == "preflight/attempt1-failed/attempts.json"
            and sp["failed_attempt_history"] == failure_doc["preflight_failed_attempt_history"],
            "source provenance preflight fields drift")
    require(source_doc["validation_artifacts"] == {
        "indexed_artifact_count": EXPECTED_VALIDATION_ARTIFACT_COUNT,
        "raw_validation_artifact_count": EXPECTED_VALIDATION_ARTIFACT_COUNT,
        "complete": True,
        "raw_validation_directories_exact": True,
    }, "source provenance validation artifact summary drift")
    require(source_doc["contract"]["sha256"] == receipt["contract_sha256"]
            and source_doc["contract"]["bytes"] == meta(raw_dir / "provenance/contract.json")["bytes"]
            and source_doc["contract"]["markdown_sha256"] == meta(raw_dir / "provenance/CONTRACT.md")["sha256"],
            "source provenance contract drift")
    require(close(source_doc["runtime"]["total_trial_wall_seconds"], trial_index["total_trial_wall_seconds"], 1e-6)
            and source_doc["runtime"]["limits"] == contract["resource_limits"]
            and source_doc["runtime"]["per_trial_wall_seconds"] == {e["slot_id"]: e["wall_seconds"] for e in trial_index["entries"]},
            "source provenance runtime drift")
    require(source_doc["selection"]["selection_performed"] is False
            and source_doc["selection"]["native_rmsd_used"] is False
            and source_doc["selection"]["native_contacts_used"] is False
            and source_doc["selection"]["confidence_used"] is False
            and source_doc["selection"]["rosetta_score_used"] is False,
            "source provenance selection drift")
    require(source_doc["reporting_corrections"]["preflight_attempt1_counts"] == {
        "attempt_count": 14, "passed_count": 11, "failed_count": 3,
        "failed_attempt_ids": failure_doc["preflight_failed_attempt_history"]["failed_attempt_ids"],
        "cause": failure_doc["preflight_failed_attempt_history"]["cause"],
        "tiny_post_minimization_output": True,
        "bace_read_score_minimized": False,
    }, "source provenance reporting corrections drift")
    # Exact verification of failure-retention/preflight attempt-1 summary fields against raw attempts.json.
    raw_attempts_path = raw_dir / "preflight/attempt1-failed/attempts.json"
    raw_attempts = load_strict(raw_attempts_path)
    raw_fr = load_strict(raw_dir / "provenance/failure_retention.json")
    require(raw_attempts["attempt_count"] == len(raw_attempts["attempts"]) == 14
            and raw_attempts["passed_count"] == sum(1 for a in raw_attempts["attempts"] if a["status"] == "passed") == 11
            and raw_attempts["failed_count"] == sum(1 for a in raw_attempts["attempts"] if a["status"] == "failed") == 3,
            "raw attempt1 counts drift vs attempts.json")
    failed_ids = [a["attempt_id"] for a in raw_attempts["attempts"] if a["status"] == "failed"]
    require(failed_ids == ["tiny_preflight", "bace_7D2V_read_score", "bace_7D5B_read_score"],
            f"raw attempt1 failed ids drift: {failed_ids}")
    failed_by_id = {a["attempt_id"]: a for a in raw_attempts["attempts"] if a["status"] == "failed"}
    require(failed_by_id["tiny_preflight"]["error"] == "tiny preflight failed rc=1"
            and failed_by_id["bace_7D2V_read_score"]["error"] == "7D2V read/score preflight failed"
            and failed_by_id["bace_7D5B_read_score"]["error"] == "7D5B read/score preflight failed",
            "raw attempt1 failure errors drift")
    raw_hist = raw_fr["preflight_failed_attempt_history"]
    require(raw_hist["path"] == "preflight/attempt1-failed/attempts.json"
            and raw_hist["sha256"] == meta(raw_attempts_path)["sha256"]
            and raw_hist["attempt_count"] == 14 and raw_hist["passed_count"] == 11 and raw_hist["failed_count"] == 3
            and raw_hist["failed_attempt_ids"] == failed_ids
            and raw_hist["tiny_preflight_post_minimization_output"] is True
            and raw_hist["bace_read_score_minimized"] is False
            and raw_hist["bace_read_score_coordinate_output_written"] is False,
            "raw failure-retention history path/SHA/counts drift")
    require("AtomID" in raw_hist["cause"] and "JSON" in raw_hist["cause"]
            and raw_hist["cause"] == failure_doc["preflight_failed_attempt_history"]["cause"],
            "failure-retention cause drift vs raw")
    require(failure_doc["preflight_failed_checks_count"] == 3
            and failure_doc["preflight_failed_check_ids"] == failed_ids
            and failure_doc["preflight_failed_cause"] == raw_hist["cause"]
            and failure_doc["preflight_failed_attempt_history"] == raw_hist
            and failure_doc["raw_failure_retention"] == {
                "path": "provenance/failure_retention.json",
                **meta(raw_dir / "provenance/failure_retention.json")},
            "derived failure-retention summary fields drift vs raw")
    require(failure_doc["refinement_attempt_statuses"] == raw_fr["refinement_attempt_statuses"]
            and failure_doc["note"] == raw_hist["note"],
            "derived failure-retention duplicate fields drift")
    # Audit other duplicated source-provenance fields.
    require(source_doc["authorization"] == contract["authorization"]
            and source_doc["external_root"] == receipt["external_root"]
            and source_doc["external_root_untouched_prior_roots"] == env_doc["prior_external_roots_untouched"]
            and source_doc["alignment_frame"] == paired["alignment_frame"]
            and source_doc["validation_profile"] == paired["profile"]
            and source_doc["historical_preservation_file"] == "historical_preservation.json"
            and source_doc["failure_retention_file"] == "failure_retention.json"
            and source_doc["contract"]["raw_path"] == "provenance/contract.json"
            and source_doc["contract"]["markdown_raw_path"] == "provenance/CONTRACT.md",
            "source provenance duplicated metadata drift")
    require("neutral CCD protomer" in source_doc["chemistry_caveat"]
            and "28 heavy + 17 H" in source_doc["chemistry_caveat"]
            and "no protonation or tautomer change" in source_doc["chemistry_caveat"],
            "source chemistry caveat drift")
    require("pLDDT" in source_doc["plddt_pae_note"] and "not accuracy evidence" in source_doc["plddt_pae_note"],
            "source pLDDT/PAE note drift")
    for phrase in ("no eligible receptor state", "all 19 Wave13 blockers retained", "no docking"):
        require(phrase in source_doc["claim_boundary"], f"source claim boundary drift: {phrase}")
    require(source_doc["reporting_corrections"]["ligand_REMAP_fix"].startswith("The PyRosetta-emitted REMAP_PDB_ATOM_NAMES directive was removed")
            and "mp_geo" in source_doc["reporting_corrections"]["mp_geo_split"]
            and "200" in source_doc["reporting_corrections"]["validation_artifact_retention"],
            "source reporting corrections drift")


def verify_report_numerics(dossier: Path, slot_inv: dict[str, Any], paired: dict[str, Any],
                           trial_index: dict[str, Any], failure_doc: dict[str, Any],
                           receipt: dict[str, Any]) -> None:
    report = (dossier / "BACE_ESMFOLD2_REFINEMENT.md").read_text(encoding="utf-8")
    fh = failure_doc["preflight_failed_attempt_history"]
    for phrase in (
        "Final preflight status: `PREFLIGHT_PASSED` (14/14 attempts passed)",
        "11 passed / 3 failed checks (tiny_preflight, bace_7D2V_read_score, bace_7D5B_read_score)",
        "only tiny_preflight was post-minimization/output",
        "bace_7D2V_read_score and bace_7D5B_read_score failed in read/score-only mode without minimization or coordinate output",
        "consumed total 10; remaining global cap 20",
        "Geometry is NOT clean: residual refined 66F CCTBX dihedral outliers are 5,0,6,6 and planarity outliers are 0,1,1,1",
        "`refined_ligand_geometry_clean=false`, `ligand_geometry_outliers_remain=true`, `geometry_cleanliness_blocker=true`",
        fh["cause"],
    ):
        require(phrase in report, f"report canonical preflight/geometry text drift: {phrase}")
    for slot, pdb_id, target_name, seed, isha, ibytes in SLOTS:
        inv = slot_inv["slots"][slot]
        geo = inv["geometry_summary"]
        def fo(v, nd):
            return "n/a" if v is None else f"{v:.{nd}f}"
        lig_u = geo["ligand_cctbx_outlier_counts_unrefined"]
        lig_r = geo["ligand_cctbx_outlier_counts_refined"]
        required = [
            f"- `{slot}` ({target_name} {pdb_id}): success, wall {inv['resource_usage']['wall_seconds']:.2f} s",
            f"RssAnon peak {inv['resource_usage']['peak_rss_anon_bytes']} B, VmRSS peak {inv['resource_usage']['peak_vm_rss_bytes']} B",
            f"Score {inv['score_before_minimization']:.3f} -> {inv['score_after_minimization']:.3f}",
            f"Input-vs-refined heavy-atom RMSD {geo['input_vs_refined_heavy_atom_rmsd_angstrom']:.4f} A",
            f"ligand heavy RMSD {geo['ligand_heavy_rmsd_angstrom']:.4f} A, centroid shift {geo['ligand_centroid_shift_angstrom']:.4f} A",
            f"backbone max drift {geo['protein_backbone_max_drift_angstrom']:.4f} A",
            f"loop/declared-unresolved max all-atom drift {geo['loop_unresolved_max_all_atom_drift_angstrom']:.4f} A (backbone max {geo['loop_unresolved_max_backbone_drift_angstrom']:.4f} A)",
            f"terminal-tail max all-atom drift {fo(geo['terminal_tail_max_all_atom_drift_angstrom'], 4)} A (backbone max {fo(geo['terminal_tail_max_backbone_drift_angstrom'], 4)} A; executed tighter unresolved restraint included=false)",
            f"Clashscore2 {geo['clashscore_unrefined']:.3f} -> {geo['clashscore_refined']:.3f}",
            f"combined-restraint bonds outliers {geo['combined_restraints_bonds_outliers_unrefined']} -> {geo['combined_restraints_bonds_outliers_refined']}, angles outliers {geo['combined_restraints_angles_outliers_unrefined']} -> {geo['combined_restraints_angles_outliers_refined']}",
            f"mp_geo outlier lines (bond/angle) {geo['mp_geo_bond_outlier_lines_unrefined']}/{geo['mp_geo_angle_outlier_lines_unrefined']} -> {geo['mp_geo_bond_outlier_lines_refined']}/{geo['mp_geo_angle_outlier_lines_refined']}",
            f"bonds {lig_u['bonds']}->{lig_r['bonds']}, angles {lig_u['angles']}->{lig_r['angles']}, dihedrals {lig_u['dihedrals']}->{lig_r['dihedrals']}, chiralities {lig_u['chiralities']}->{lig_r['chiralities']}, planarities {lig_u['planarities']}->{lig_r['planarities']}",
            f"refined ligand geometry clean={geo['refined_ligand_geometry_clean']}",
            f"RDKit InChIKey `{inv['ligand_rdkit_isomeric_inchikey']}`",
            f"Deposited-frame receptor CA RMSD {geo['deposited_receptor_ca_rmsd_unrefined']:.3f} -> {geo['deposited_receptor_ca_rmsd_refined']:.3f} A",
            f"deposited ligand primary RMSD {geo['deposited_ligand_primary_rmsd_unrefined']:.3f} -> {geo['deposited_ligand_primary_rmsd_refined']:.3f} A",
            f"catalytic dyad max |delta| {geo['catalytic_dyad_max_abs_difference_unrefined']:.3f} -> {geo['catalytic_dyad_max_abs_difference_refined']:.3f} A",
            f"required catalytic contacts {geo['required_catalytic_contacts_recovered_unrefined']}/{geo['required_catalytic_contacts_total']} -> {geo['required_catalytic_contacts_recovered_refined']}/{geo['required_catalytic_contacts_total']}",
            f"pocket heavy-atom clash pairs (<2.2 A) {geo['pocket_clash_pairs_unrefined']} -> {geo['pocket_clash_pairs_refined']}",
        ]
        for text in required:
            require(text in report, f"report canonical numeric drift [{slot}]: {text}")
        for region_name, region_block in [("loop/declared-unresolved", geo["loop_drift"]), ("terminal-unobserved-tail", geo["terminal_tail_drift"])]:
            for rr in region_block["ranges"]:
                tight_txt = "true" if region_name.startswith("loop") else "false"
                text = (f"drift `{slot}` {region_name} label {rr['label_range'][0]}-{rr['label_range'][1]} "
                        f"(auth {rr['auth_range'][0]}..{rr['auth_range'][1]}, sequence {rr['sequence']}, atoms {rr['atom_count']}): "
                        f"all-atom mean {rr['all_atom_mean_angstrom']:.4f} / max {rr['all_atom_max_angstrom']:.4f} A; "
                        f"backbone mean {rr['backbone_mean_angstrom']:.4f} / max {rr['backbone_max_angstrom']:.4f} A; "
                        f"tighter-unresolved-restraint-executed={tight_txt}")
                require(text in report, f"report per-range drift line drift [{slot}]: {text}")


def verify_docs_and_preflight_boundaries(receipt: dict[str, Any], raw_dir: Path, dossier: Path,
                                         contract: dict[str, Any], preflight: dict[str, Any], sources_doc: dict[str, Any],
                                         failure_doc: dict[str, Any], slot_inv: dict[str, Any],
                                         paired: dict[str, Any], ledger: dict[str, Any]) -> None:
    require(receipt["preflight"]["status"] == "PREFLIGHT_PASSED" and receipt["preflight"]["passed_count"] == 14
            and receipt["preflight"]["failed_count"] == 0 and receipt["preflight"]["failed_attempt_history_retained"] is True, "receipt preflight drift")
    require(receipt["preflight"]["tiny_fixture_passed"] is True
            and receipt["preflight"]["bace_7D2V_read_score_passed"] is True
            and receipt["preflight"]["bace_7D5B_read_score_passed"] is True, "receipt preflight check drift")
    require(receipt["contract_sha256"] == EXPECTED_CONTRACT_PIN["sha256"], "receipt contract pin drift")
    require(meta(raw_dir / "provenance/contract.json") == EXPECTED_CONTRACT_PIN, "contract pin drift")
    require(meta(raw_dir / "provenance/CONTRACT.md") == EXPECTED_CONTRACT_MD_PIN, "contract md pin drift")
    require(meta(raw_dir / "preflight/66F.params") == EXPECTED_PARAMS_PIN, "params pin drift")
    require((raw_dir / "provenance/contract.sha256").read_text().strip() == EXPECTED_CONTRACT_PIN["sha256"], "contract sha file drift")
    inputs_doc = load_strict(raw_dir / "provenance/inputs.json")
    require(set(x["slot_id"] for x in inputs_doc["inputs"]) == set(SLOT_IDS), "inputs doc slot drift")
    env_doc = load_strict(raw_dir / "provenance/external_environment.json")
    require(receipt["inputs"] == inputs_doc["inputs"] == contract["inputs"], "receipt/contract/inputs pin drift")
    require(receipt["excluded_esmfold_failure_slots"] == inputs_doc["excluded_esmfold_failures"] == contract["excluded_esmfold_failures"], "excluded failure pin drift")
    require(sources_doc["environment"] == env_doc and sources_doc["inputs"] == inputs_doc
            and sources_doc["protocol"] == contract["protocol"], "source provenance embedded pin drift")
    require(set(inputs_doc["excluded_esmfold_failures"]) == {"7D2V_seed20261219", "7D2V_seed20261220"}, "excluded failure slots drift")
    require(inputs_doc["excluded_esmfold_failures"]["7D2V_seed20261220"]["sha256"] == "5e2a73414f0c6bceba5be030b2091e8e2affff55640ac9458c63a8169b971e6c", "excluded failure CIF pin drift")
    excluded = {"7D2V_seed20261219", "7D2V_seed20261220"}
    slot_collections = {
        "contract inputs": {x["slot_id"] for x in contract["inputs"]},
        "contract slots_order": set(contract["slots_order"]),
        "inputs_doc inputs": {x["slot_id"] for x in inputs_doc["inputs"]},
        "trial_index entries": {e["slot_id"] for e in load_strict(raw_dir / "provenance/trial_index.json")["entries"]},
        "paired slots": set(paired["slots"]),
        "ledger slots": set(ledger["slots"]),
        "slot_inventory slots": set(slot_inv["slots"]),
        "receipt input list": {x["slot_id"] for x in receipt["inputs"]},
        "receipt refinement slots": set(receipt["refinement_results"]["slots"]),
    }
    for name, values in slot_collections.items():
        require(values == set(SLOT_IDS), f"slot collection not exact four-slot set: {name}: {sorted(values)}")
        require(not (values & excluded), f"excluded failed slot admitted in {name}: {sorted(values & excluded)}")
    require(set(receipt["excluded_esmfold_failure_slots"]) == excluded
            and set(failure_doc["excluded_esmfold_failure_slots"]) == excluded, "failed slot exclusion map drift")
    for relroot in ("refined", "trials", "validation"):
        children = sorted(p.name for p in (raw_dir / relroot).iterdir() if p.is_dir())
        require(children == sorted(SLOT_IDS), f"raw {relroot} directory slot set drift: {children}")
        require(not (set(children) & excluded), f"excluded failed slot directory admitted under {relroot}")
        require(len(children) == 4, f"raw {relroot} directory count drift")
    for slot in SLOT_IDS:
        refined_slot_files = sorted(p.relative_to(raw_dir / "refined" / slot).as_posix()
                                    for p in (raw_dir / "refined" / slot).rglob("*") if p.is_file())
        require(refined_slot_files == ["refined.cif"], f"refined directory file set drift: {slot}")
        states = sorted(p.name for p in (raw_dir / "validation" / slot).iterdir() if p.is_dir())
        require(states == ["refined", "unrefined"], f"validation state directories drift: {slot} {states}")
    for slot in excluded:
        require(not (raw_dir / "refined" / slot).exists() and not (raw_dir / "trials" / slot).exists()
                and not (raw_dir / "validation" / slot).exists(), f"excluded failed slot directory exists: {slot}")
    require(inputs_doc["confidence_arrays_link"]["note"].find("not accuracy evidence") >= 0, "confidence link caveat drift")
    require(sources_doc["protocol"]["prohibited_operations"] == contract["protocol"]["prohibited_operations"], "prohibited operations drift")
    require(sources_doc["selection"]["selection_performed"] is False
            and sources_doc["selection"]["native_rmsd_used"] is False
            and sources_doc["selection"]["native_contacts_used"] is False
            and sources_doc["selection"]["confidence_used"] is False
            and sources_doc["selection"]["rosetta_score_used"] is False, "selection provenance drift")
    require(failure_doc["attempts_per_slot"] == 1 and failure_doc["retries_allowed"] is False
            and failure_doc["retry_count"] == 0 and failure_doc["successful_slot_count"] == 4
            and failure_doc["technical_failed_attempt_count"] == 0
            and failure_doc["not_attempted_total_budget_count"] == 0
            and failure_doc["selection_performed"] is False, "failure retention drift")
    require(set(failure_doc["excluded_esmfold_failure_slots"]) == {"7D2V_seed20261219", "7D2V_seed20261220"}, "failure retention excluded slots drift")
    require(slot_inv["slots_order"] == SLOT_IDS and set(slot_inv["slots"]) == set(SLOT_IDS)
            and slot_inv["date"] == DATE and slot_inv["packet"] == PACKET
            and slot_inv["paired_validation_file"] == "paired_validation.json"
            and slot_inv["atom_origin_ledger_file"] == "atom_origin_ledger.json",
            "slot inventory order/metadata drift")
    # explicit limitations / terminology
    lim = " ".join(receipt["limitations"])
    for phrase in ("Ligand geometry is not clean", "dihedral outliers (5,0,6,6) and planarity outliers (0,1,1,1)",
                   "BACE1 unobserved terminal tails label 1-17", "409-416", "not retroactively changed" if False else "omitted from the executed tighter unresolved-region restraint set",
                   "non_input_terminal_atom"):
        require(phrase in lim, f"receipt limitations missing explicit correction: {phrase}")
    require(sources_doc["atom_origin_extension"] == load_strict(raw_dir / "provenance/atom_origin_extension.json"),
            "source atom origin extension drift")
    # report caveats
    report = (dossier / "BACE_ESMFOLD2_REFINEMENT.md").read_text(encoding="utf-8")
    for phrase in ("docking_eligible=false", "eligible_states=0", "docking_executed=false",
                   "candidate_promotion_allowed=false", "19 Wave13 blockers retained",
                   "geometry improvement is not experimental accuracy", "RDKit", "pLDDT/PAE"):
        require(phrase in report, f"report missing required caveat: {phrase}")
    for forbidden in ("docking-ready model", "clinical trial ready", "IC50 =", "Ki ="):
        require(forbidden not in report, f"report unsupported claim phrase: {forbidden}")


def verify_workflow_receipt_pin(expected_receipt_sha256: str) -> None:
    wf = REPO_ROOT / WORKFLOW
    require(wf.is_file(), f"workflow missing: {WORKFLOW}")
    text = wf.read_text(encoding="utf-8")
    required_lines = [
        "python -m pip install numpy rdkit",
        "python -B -c \"import rdkit; from rdkit import Chem; from rdkit.Chem import inchi; print(rdkit.__version__)\"",
        f"python -B analysis/verify_bace_esmfold2_refinement.py --receipt-sha256 {expected_receipt_sha256} --json",
        "python -B -m unittest discover -s analysis -p 'test_bace_esmfold2_refinement.py' -v",
        "python -B analysis/verify_wave_receipts.py --check-explorer --json",
        "python -B -m unittest discover -s analysis -p 'test_verify_wave_receipts.py' -v",
    ]
    for line in required_lines:
        require(text.count(line) == 1, f"workflow required command line missing/duplicated: {line}")


def verify_dossier(dossier: Path = DEFAULT_DOSSIER, raw_dir: Path = DEFAULT_RAW, repo_root: Path = REPO_ROOT,
                   expected_receipt_sha256: str | None = None, validate_docs: bool = False,
                   offline: bool = False) -> dict[str, Any]:
    dossier = Path(dossier).resolve()
    raw_dir = Path(raw_dir).resolve()
    require(expected_receipt_sha256 is not None and len(expected_receipt_sha256) == 64, "literal --receipt-sha256 is required")
    receipt_path = dossier / "receipt.json"
    require(receipt_path.is_file(), "receipt.json missing")
    actual_sha = sha(receipt_path)
    require(actual_sha == expected_receipt_sha256, f"receipt sha256 mismatch: {actual_sha}")
    receipt = load_strict(receipt_path)
    require(receipt["schema"] == "reversible-iris-color-change/bace-esmfold2-refinement-receipt/1", "receipt schema drift")
    require(receipt["packet"] == PACKET and receipt["status"] == STATUS and receipt["date"] == DATE, "receipt header drift")
    require(receipt["base_commit"] == BASE_COMMIT and receipt["branch"] == BRANCH, "receipt base/branch drift")
    require(receipt["external_root"] == "/tmp/bace-esmfold2-refinement-run-2026-12-17", "external root drift")
    # dossier file set + output pins
    actual_dossier_files = sorted(p.relative_to(dossier).as_posix() for p in dossier.rglob("*") if p.is_file())
    expected_dossier_files = sorted(["receipt.json"] + RUN_FILES)
    require(actual_dossier_files == expected_dossier_files, f"dossier file inventory drift: {actual_dossier_files}")
    require(set(receipt["outputs"]) == set(RUN_FILES), "receipt output file set drift")
    for rel, pin in receipt["outputs"].items():
        require(meta(dossier / rel) == pin, f"output pin drift: {rel}")
    # raw pins
    actual_raw = {p.relative_to(raw_dir).as_posix(): meta(p) for p in sorted(raw_dir.rglob("*")) if p.is_file()}
    require(receipt["raw_artifacts"] == actual_raw, "raw_artifacts pin drift")
    require(receipt["raw_tree"] == tree_record(raw_dir) == EXPECTED_RAW_TREE, "raw tree drift")
    require(len(actual_raw) == EXPECTED_RAW_TREE["file_count"], "raw file count drift")
    contract = load_strict(raw_dir / "provenance/contract.json")
    preflight = load_strict(raw_dir / "provenance/preflight.json")
    trial_index = load_strict(raw_dir / "provenance/trial_index.json")
    validation_index = load_strict(raw_dir / "provenance/validation_index.json")
    env_doc = load_strict(raw_dir / "provenance/external_environment.json")
    inputs_doc = load_strict(raw_dir / "provenance/inputs.json")
    source_doc = load_strict(dossier / "source_provenance.json")
    slot_inv = load_strict(dossier / "slot_inventory.json")
    paired = load_strict(dossier / "paired_validation.json")
    ledger = load_strict(dossier / "atom_origin_ledger.json")
    hist = load_strict(dossier / "historical_preservation.json")
    failure_doc = load_strict(dossier / "failure_retention.json")
    require(contract["branch"] == BRANCH and contract["base_commit"] == BASE_COMMIT, "contract header drift")
    require(contract["attempts_per_slot"] == 1 and contract["retries_allowed"] is False and contract["retry_count"] == 0, "contract retry drift")
    require(contract["max_refined_outputs"] == 4 and contract["global_model_cap"] == 30
            and contract["prior_consumed_model_slots"] == 6 and contract["planned_refinement_slots"] == 4, "contract cap drift")
    require(contract["authorization"]["modeling_authorized"] is True and contract["authorization"]["docking_authorized"] is False, "authorization drift")
    require(contract["protocol"]["seed"] == 20261222, "contract seed drift")
    require(contract["protocol"]["minimizer"]["cartesian"] is True
            and contract["protocol"]["minimizer"]["min_type"] == "lbfgs_armijo_nonmonotone"
            and contract["protocol"]["minimizer"]["tolerance"] == 0.01
            and contract["protocol"]["minimizer"]["max_iter"] == 500, "minimizer protocol drift")
    require(contract["protocol"]["disulfide_pairs_label"] == {"7D2V": [[178, 382], [240, 405], [292, 342]],
                                                               "7D5B": [[159, 359], [218, 383], [270, 319]]}, "disulfide contract drift")
    require(contract["protocol"]["unresolved_regions"]["7D2V"][0]["label_range"] == [180, 191]
            and any(x["label_range"] == [164, 170] for x in contract["protocol"]["unresolved_regions"]["7D5B"])
            and any(x["label_range"] == [386, 386] for x in contract["protocol"]["unresolved_regions"]["7D5B"]), "unresolved contract drift")
    require(contract["protocol"]["unobserved_terminal_tails"] == {
        "7D2V": [
            {"auth_range": [-22, -6], "label_range": [1, 17], "sequence": "GSHMLPRETDEEPEEPG",
             "tighter_unresolved_restraint_applied": False, "only_global_backbone_restraint_applied": True,
             "note": "unobserved deposited terminal tail present in ESMFold2 prediction; not in the executed tight unresolved-region set"},
            {"auth_range": [386, 393], "label_range": [409, 416], "sequence": "IPQTDEST",
             "tighter_unresolved_restraint_applied": False, "only_global_backbone_restraint_applied": True,
             "note": "unobserved deposited terminal tail present in ESMFold2 prediction; not in the executed tight unresolved-region set"},
        ], "7D5B": []}, "contract terminal tail truth drift")
    require("terminal tails label 1-17 and 409-416 were NOT included" in contract["protocol"]["unresolved_restraint_execution_truth"]
            and "not retroactively changed" in contract["protocol"]["unresolved_restraint_execution_truth"],
            "contract execution truth wording drift")
    for k in ("fastrelax_used", "repacking_used", "docking_used", "cartesian_ensemble_expansion_used",
              "loop_rebuilding_used", "ligand_sampling_or_translation_used", "protonation_or_tautomer_change_used",
              "deposited_coordinate_restraints_used"):
        require(contract["protocol"]["prohibited_operations"][k] is False, f"prohibited operation drift: {k}")
    live_result = verify_live_external_evidence(
        inputs_doc, trial_index, validation_index, source_doc, env_doc,
        repo_root=repo_root, external_root=Path(contract.get("external_root", receipt["external_root"])),
        offline=offline,
    )
    verify_preflight(raw_dir, preflight)
    verify_trials_and_caps(raw_dir, trial_index, contract, receipt)
    require(paired["schema"] == "reversible-iris-color-change/bace-esmfold2-refinement-paired-validation/1", "paired schema drift")
    require(paired["categories"] == CATEGORIES and paired["category_count"] == 15, "paired categories drift")
    require(paired["legacy_holton_aggregate_gate_used"] is False and paired["reduce2_ignore_missing_restraints"] is False, "paired flags drift")
    require(paired["rdkit_isomeric_inchikey_expected"] == EXPECTED_ISOMERIC_INCHIKEY, "paired RDKit expected drift")
    require(set(paired["slots"]) == set(SLOT_IDS), "paired slot set drift")
    require(ledger["schema"] == "reversible-iris-color-change/bace-esmfold2-refinement-atom-origin-ledger/1"
            and ledger["extension_version"] == EXPECTED_EXTENSION_VERSION
            and ledger["vocabulary"] == ["predicted_hypothesis", "relaxed", "H"]
            and ledger["never_relabel_observed_deposited"] is True
            and ledger["observed_deposited_used_for_prediction_atoms"] is False, "ledger header drift")
    require(set(ledger["slots"]) == set(SLOT_IDS), "ledger slot set drift")
    verify_coordinate_analysis(raw_dir, receipt, slot_inv, paired, ledger)
    verify_claims_and_historical(receipt, hist, raw_dir, contract)
    verify_receipt_crosschecks(receipt, contract, env_doc, inputs_doc, preflight, trial_index,
                               slot_inv, paired, ledger, hist, failure_doc, source_doc, raw_dir)
    verify_docs_and_preflight_boundaries(receipt, raw_dir, dossier, contract, preflight, source_doc,
                                         failure_doc, slot_inv, paired, ledger)
    verify_report_numerics(dossier, slot_inv, paired, trial_index, failure_doc, receipt)
    # analysis sources pin live scripts
    require(set(receipt["analysis_sources"]) == {
        "analysis/run_bace_esmfold2_refinement.py",
        "analysis/verify_bace_esmfold2_refinement.py",
        "analysis/test_bace_esmfold2_refinement.py",
    }, "analysis_sources set drift")
    for rel, pin in receipt["analysis_sources"].items():
        require((repo_root / rel).is_file() and meta(repo_root / rel) == pin, f"analysis source pin drift: {rel}")
    if expected_receipt_sha256:
        verify_workflow_receipt_pin(expected_receipt_sha256)
    require(source_doc["preflight"]["status"] == "PREFLIGHT_PASSED", "source preflight drift")
    return {
        "ok": True,
        "receipt_sha256": actual_sha,
        "status": STATUS,
        "slots": SLOT_IDS,
        "categories": CATEGORIES,
        "raw_file_count": len(actual_raw),
        "dossier_files": actual_dossier_files,
        "rdkit_used": True,
        "offline": bool(offline),
        "live_external_check": live_result,
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--receipt-sha256", required=True)
    ap.add_argument("--dossier", type=Path, default=DEFAULT_DOSSIER)
    ap.add_argument("--raw-dir", type=Path, default=DEFAULT_RAW)
    ap.add_argument("--json", action="store_true")
    ap.add_argument("--offline", action="store_true")
    args = ap.parse_args()
    result = verify_dossier(dossier=args.dossier, raw_dir=args.raw_dir, expected_receipt_sha256=args.receipt_sha256,
                            offline=args.offline)
    if args.json:
        print(json.dumps(result, sort_keys=True))
    else:
        print(f"Verified Wave 16 refinement receipt {result['receipt_sha256']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
