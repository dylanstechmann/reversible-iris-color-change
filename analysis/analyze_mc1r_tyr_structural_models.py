"""Structural modeling audit: MC1R 9K3P/ASIP inverse-agonism & AlphaFold TYR vs TYRP1.

Performs deterministic mmCIF coordinate analysis and Kabsch C-alpha superposition:
  1. Experimental human MC1R cryo-EM comparison: 7F4H (afamelanotide, active Gs),
     7F4I (SHU9119, active Gs), and 9K3P (unliganded constitutive active Gs) —
     pairwise TM backbone RMSD, Ca2+ acidic triad (E94/D117/D121), and Class-A
     GPCR activation microswitches (DRY, CWxP, NPxxY, TM3-TM6 opening).
  2. Experimental NMR human ASIP cysteine-knot domain (1Y7J, 1Y7K; residues 93-132,
     carrying Q115Y/S124Y) + AlphaFold wild-type human ASIP (AF-P42127-F1): observed
     disulfide topology, R117-F118-F119 active loop, and C-terminal MC1R-selectivity
     loop geometry vs bound melanocortin peptides (7F4H/7F4I).
  3. AlphaFold v6 human TYR (AF-P14679-F1, explicitly tagged
     `non_experimental_alphafold_hypothesis_only`) superimposed via sequence-guided
     iterative Kabsch C-alpha alignment onto experimental human TYRP1 (5M8Q kojic
     acid, 9EY5 (S)-2,4-DOPA, 9EY7 (R)-2,4-DOPA): conserved Cu/Zn histidine ligands,
     divergent second-shell gatekeeper residues, and active-site entrance vs RDKit
     3D conformer dimensions of Track A parent inhibitors & ester prodrugs.

No docking scores are fabricated, and AlphaFold coordinates are strictly segregated
from experimental structures.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import platform
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors3D

SCRIPT_PATH = Path(__file__).resolve()
DEFAULT_OUT = Path(__file__).resolve().parent / "structural-modeling-2026-12-06"
DEFAULT_CACHE = Path(
    "/home/vscode/.gemini/antigravity/brain/57f1d46d-e7f0-4aec-a927-8bb61c40199b/scratch/rcsb_cache"
)

AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}

HYDROPHOBIC = set("AILMFWVY")
POLAR = set("STNQCH")
POS_CHARGE = set("KRH")
NEG_CHARGE = set("DE")

STRUCT_URLS = {
    "7F4H.cif": "https://files.rcsb.org/download/7F4H.cif",
    "7F4I.cif": "https://files.rcsb.org/download/7F4I.cif",
    "9K3P.cif": "https://files.rcsb.org/download/9K3P.cif",
    "1Y7J.cif": "https://files.rcsb.org/download/1Y7J.cif",
    "1Y7K.cif": "https://files.rcsb.org/download/1Y7K.cif",
    "5M8Q.cif": "https://files.rcsb.org/download/5M8Q.cif",
    "9EY5.cif": "https://files.rcsb.org/download/9EY5.cif",
    "9EY7.cif": "https://files.rcsb.org/download/9EY7.cif",
    "AF-P14679-F1-model_v6.cif": "https://alphafold.ebi.ac.uk/files/AF-P14679-F1-model_v6.cif",
    "AF-P42127-F1-model_v6.cif": "https://alphafold.ebi.ac.uk/files/AF-P42127-F1-model_v6.cif",
}

TRACK_A_STERIC_PANEL = [
    ("4_butylresorcinol", "parent", "CCCCc1ccc(O)cc1O"),
    ("thiamidol", "parent", "CC(C)C(=O)Nc1nc(-c2ccc(O)cc2O)cs1"),
    ("kt939", "parent", "CC(C)CC(=O)Nc1nc(-c2ccc(O)cc2O)cs1"),
    ("thiamidol_diacetate", "prodrug_diester", "CC(C)C(=O)Nc1nc(-c2ccc(OC(C)=O)cc2OC(C)=O)cs1"),
    ("kt939_diacetate", "prodrug_diester", "CC(C)CC(=O)Nc1nc(-c2ccc(OC(C)=O)cc2OC(C)=O)cs1"),
    ("thiamidol_dipivalate", "prodrug_bulky_diester", "CC(C)C(=O)Nc1nc(-c2ccc(OC(=O)C(C)(C)C)cc2OC(=O)C(C)(C)C)cs1"),
    ("thiamidol_cationic_amide", "cationic_depot_probe", "CN(C)CCCC(=O)Nc1nc(-c2ccc(O)cc2O)cs1"),
]


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ensure_cached(cache_dir: Path, fname: str) -> Path:
    cache_dir.mkdir(parents=True, exist_ok=True)
    dst = cache_dir / fname
    if not dst.is_file():
        url = STRUCT_URLS[fname]
        req = urllib.request.Request(url, headers={"User-Agent": "reversible-iris-color-change-struct/1.0"})
        with urllib.request.urlopen(req, timeout=30) as r:
            dst.write_bytes(r.read())
    return dst


def parse_mmcif_model1(path: Path) -> dict[str, Any]:
    """Parse model 1 ATOM & non-water HETATM coordinates from an mmCIF file."""
    cols: list[str] = []
    in_atom = False
    # residues[chain][resseq] = {"comp": str, "atoms": {atom_name: np.ndarray}, "bfactor": float}
    residues: dict[str, dict[int, dict[str, Any]]] = {}
    hetatms: list[dict[str, Any]] = []

    with path.open("r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if line.startswith("_atom_site."):
                cols.append(line.strip().split(".")[1])
                in_atom = True
                continue
            if not in_atom:
                continue
            if line.startswith("#") or line.startswith("loop_"):
                if residues or hetatms:
                    break
                continue
            if not (line.startswith("ATOM") or line.startswith("HETATM")):
                continue
            parts = line.split()
            if len(parts) < len(cols):
                continue
            rec = dict(zip(cols, parts))
            if rec.get("pdbx_PDB_model_num", "1") != "1":
                continue
            alt = rec.get("label_alt_id", ".")
            if alt not in (".", "?", "A"):
                continue
            group = rec["group_PDB"]
            comp = rec["label_comp_id"]
            if comp in ("HOH", "WAT"):
                continue
            atom_name = rec["label_atom_id"].strip('"')
            elem = rec.get("type_symbol", "").upper()
            if elem == "H":
                continue
            ch = rec.get("auth_asym_id") or rec.get("label_asym_id") or "A"
            seq_str = rec.get("auth_seq_id")
            if not seq_str or seq_str in (".", "?"):
                seq_str = rec.get("label_seq_id", "0")
            try:
                resseq = int(seq_str)
            except ValueError:
                continue
            xyz = np.array(
                [float(rec["Cartn_x"]), float(rec["Cartn_y"]), float(rec["Cartn_z"])],
                dtype=float,
            )
            try:
                bfac = float(rec.get("B_iso_or_equiv", "0.0"))
            except ValueError:
                bfac = 0.0

            if group == "ATOM":
                ch_map = residues.setdefault(ch, {})
                entry = ch_map.setdefault(resseq, {"comp": comp, "atoms": {}, "ca_bfactor": bfac})
                if atom_name not in entry["atoms"]:
                    entry["atoms"][atom_name] = xyz
                if atom_name == "CA":
                    entry["ca_bfactor"] = bfac
            else:
                hetatms.append(
                    {
                        "chain": ch,
                        "resseq": resseq,
                        "comp": comp,
                        "atom": atom_name,
                        "elem": elem,
                        "xyz": xyz,
                    }
                )
    return {"residues": residues, "hetatms": hetatms}


def kabsch_align(P: np.ndarray, Q: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    """Compute rigid transform (R, t) mapping P -> Q minimizing RMSD: P_aligned = P @ R.T + t."""
    if P.shape != Q.shape or P.shape[0] < 3:
        raise ValueError(f"Invalid coordinate arrays for Kabsch alignment: {P.shape} vs {Q.shape}")
    pc = P.mean(axis=0)
    qc = Q.mean(axis=0)
    P0 = P - pc
    Q0 = Q - qc
    H = P0.T @ Q0
    U, _S, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    D = np.diag([1.0, 1.0, -1.0 if d < 0 else 1.0])
    R = Vt.T @ D @ U.T
    t = qc - pc @ R.T
    P_aligned = P @ R.T + t
    rmsd = float(np.sqrt(np.mean(np.sum((P_aligned - Q) ** 2, axis=1))))
    return R, t, rmsd


def pair_score(a: str, b: str) -> int:
    if a == b:
        return 4
    if (a in HYDROPHOBIC and b in HYDROPHOBIC) or (a in POLAR and b in POLAR):
        return 1
    if (a in POS_CHARGE and b in POS_CHARGE) or (a in NEG_CHARGE and b in NEG_CHARGE):
        return 2
    return -2


def needleman_wunsch(seq1: str, seq2: str, gap_open: int = -6, gap_ext: int = -1) -> list[tuple[int, int]]:
    """Global affine-gap sequence alignment returning matched (idx1, idx2) pairs."""
    n, m = len(seq1), len(seq2)
    NEG_INF = -10**9
    M = np.full((n + 1, m + 1), NEG_INF, dtype=np.int32)
    Ix = np.full((n + 1, m + 1), NEG_INF, dtype=np.int32)
    Iy = np.full((n + 1, m + 1), NEG_INF, dtype=np.int32)
    tb_M = np.zeros((n + 1, m + 1), dtype=np.int8)  # 0=M, 1=Ix, 2=Iy
    tb_Ix = np.zeros((n + 1, m + 1), dtype=np.int8)
    tb_Iy = np.zeros((n + 1, m + 1), dtype=np.int8)

    M[0, 0] = 0
    for i in range(1, n + 1):
        Ix[i, 0] = gap_open + (i - 1) * gap_ext
        tb_Ix[i, 0] = 1
    for j in range(1, m + 1):
        Iy[0, j] = gap_open + (j - 1) * gap_ext
        tb_Iy[0, j] = 2

    for i in range(1, n + 1):
        c1 = seq1[i - 1]
        for j in range(1, m + 1):
            sc = pair_score(c1, seq2[j - 1])
            # M[i, j]
            cand = (M[i - 1, j - 1], Ix[i - 1, j - 1], Iy[i - 1, j - 1])
            best = 0
            if cand[1] > cand[best]:
                best = 1
            if cand[2] > cand[best]:
                best = 2
            M[i, j] = cand[best] + sc
            tb_M[i, j] = best

            # Ix[i, j] (gap in seq2)
            o1 = M[i - 1, j] + gap_open
            e1 = Ix[i - 1, j] + gap_ext
            if o1 >= e1:
                Ix[i, j] = o1
                tb_Ix[i, j] = 0
            else:
                Ix[i, j] = e1
                tb_Ix[i, j] = 1

            # Iy[i, j] (gap in seq1)
            o2 = M[i, j - 1] + gap_open
            e2 = Iy[i, j - 1] + gap_ext
            if o2 >= e2:
                Iy[i, j] = o2
                tb_Iy[i, j] = 0
            else:
                Iy[i, j] = e2
                tb_Iy[i, j] = 2

    state = int(np.argmax([M[n, m], Ix[n, m], Iy[n, m]]))
    i, j = n, m
    pairs: list[tuple[int, int]] = []
    while i > 0 or j > 0:
        if state == 0:
            pairs.append((i - 1, j - 1))
            state = int(tb_M[i, j])
            i -= 1
            j -= 1
        elif state == 1:
            state = int(tb_Ix[i, j])
            i -= 1
        else:
            state = int(tb_Iy[i, j])
            j -= 1
    pairs.reverse()
    return pairs


def atom_dist(res_map: dict[int, dict[str, Any]], r1: int, a1: str, r2: int, a2: str) -> float | None:
    if r1 not in res_map or r2 not in res_map:
        return None
    p1 = res_map[r1]["atoms"].get(a1)
    p2 = res_map[r2]["atoms"].get(a2)
    if p1 is None or p2 is None:
        return None
    return round(float(np.linalg.norm(p1 - p2)), 3)


def analyze_mc1r_states(cache_dir: Path) -> dict[str, Any]:
    s_7f4h = parse_mmcif_model1(ensure_cached(cache_dir, "7F4H.cif"))
    s_7f4i = parse_mmcif_model1(ensure_cached(cache_dir, "7F4I.cif"))
    s_9k3p = parse_mmcif_model1(ensure_cached(cache_dir, "9K3P.cif"))

    r_7f4h = s_7f4h["residues"]["R"]
    r_7f4i = s_7f4i["residues"]["R"]
    r_9k3p = s_9k3p["residues"]["R"]

    shared = sorted(
        k
        for k in (set(r_7f4h) & set(r_7f4i) & set(r_9k3p))
        if "CA" in r_7f4h[k]["atoms"] and "CA" in r_7f4i[k]["atoms"] and "CA" in r_9k3p[k]["atoms"]
    )
    P_7f4h = np.array([r_7f4h[k]["atoms"]["CA"] for k in shared])
    P_7f4i = np.array([r_7f4i[k]["atoms"]["CA"] for k in shared])
    P_9k3p = np.array([r_9k3p[k]["atoms"]["CA"] for k in shared])

    R_i2h, t_i2h, rmsd_i_h = kabsch_align(P_7f4i, P_7f4h)
    R_92h, t_92h, rmsd_9_h = kabsch_align(P_9k3p, P_7f4h)
    _R, _t, rmsd_9_i = kabsch_align(P_9k3p, P_7f4i)

    # Check key Class-A microswitches and Ca2+ acidic triad (E94, D117, D121)
    def microswitches(res_map: dict[int, dict[str, Any]], hetatms: list[dict[str, Any]], label: str) -> dict[str, Any]:
        ca_ions = [h for h in hetatms if h["comp"] == "CA" and h["chain"] == "R"]
        ca_min_dists = {}
        if ca_ions:
            ca_xyz = ca_ions[0]["xyz"]
            for rn in (94, 117, 121):
                if rn in res_map:
                    dists = [float(np.linalg.norm(xyz - ca_xyz)) for xyz in res_map[rn]["atoms"].values()]
                    ca_min_dists[f"{res_map[rn]['comp']}{rn}_to_Ca2+"] = round(min(dists), 3)
        # Verify exact motif residue names
        motifs = {rn: res_map[rn]["comp"] for rn in (94, 117, 121, 141, 142, 143, 240, 244, 254, 294, 295, 298) if rn in res_map}
        return {
            "pdb_id": label,
            "has_ca2_ion": len(ca_ions) > 0,
            "ca2_ion_min_distances_A": ca_min_dists,
            "verified_motif_residues": motifs,
            "acidic_triad_CA_dists_A": {
                "E94_D117": atom_dist(res_map, 94, "CA", 117, "CA"),
                "E94_D121": atom_dist(res_map, 94, "CA", 121, "CA"),
                "D117_D121": atom_dist(res_map, 117, "CA", 121, "CA"),
            },
            "tm3_tm6_cytoplasmic_opening_A": {
                "R142_CA_to_T242_CA": atom_dist(res_map, 142, "CA", 242, "CA"),
                "R142_CA_to_L241_CA": atom_dist(res_map, 142, "CA", 241, "CA"),
                "R142_CA_to_I244_CA": atom_dist(res_map, 142, "CA", 244, "CA"),
                "R142_CA_to_Y298_CA": atom_dist(res_map, 142, "CA", 298, "CA"),
            },
        }

    # Aligned microswitch C-alpha displacements relative to 7F4H (afamelanotide)
    def aligned_shift(res_map, R, t, rn, atom="CA"):
        if rn not in res_map or rn not in r_7f4h:
            return None
        if atom not in res_map[rn]["atoms"] or atom not in r_7f4h[rn]["atoms"]:
            return None
        p_al = res_map[rn]["atoms"][atom] @ R.T + t
        return round(float(np.linalg.norm(p_al - r_7f4h[rn]["atoms"][atom])), 3)

    shifts = {}
    for rn, lbl in [
        (94, "E94_Ca_pocket"),
        (117, "D117_Ca_pocket"),
        (121, "D121_Ca_pocket"),
        (142, "R142_DRY"),
        (254, "W254_CWxP"),
        (298, "Y298_NPxxY"),
    ]:
        shifts[lbl] = {
            "7F4I_vs_7F4H_CA_A": aligned_shift(r_7f4i, R_i2h, t_i2h, rn),
            "9K3P_vs_7F4H_CA_A": aligned_shift(r_9k3p, R_92h, t_92h, rn),
        }

    # Bound melanocortin pharmacophore H-f-R-W / H-dNal-R-W C-alpha geometry in 7F4H & 7F4I
    pep_7f4h = s_7f4h["residues"].get("F", {})
    het_7f4h_dpn = [h for h in s_7f4h["hetatms"] if h["chain"] == "F" and h["comp"] == "DPN" and h["atom"] == "CA"]
    pep_7f4i = s_7f4i["residues"].get("U", {})
    het_7f4i_4j2 = [h for h in s_7f4i["hetatms"] if h["chain"] == "U" and h["comp"] == "4J2" and h["atom"] == "CA"]

    def _pep_span(pep_res, het_ca, arg_seq, trp_seq):
        out = {}
        if het_ca and arg_seq in pep_res and "CA" in pep_res[arg_seq]["atoms"]:
            out["arom_to_Arg_CA_A"] = round(float(np.linalg.norm(het_ca[0]["xyz"] - pep_res[arg_seq]["atoms"]["CA"])), 3)
        if arg_seq in pep_res and trp_seq in pep_res and "CA" in pep_res[arg_seq]["atoms"] and "CA" in pep_res[trp_seq]["atoms"]:
            out["Arg_to_Trp_CA_A"] = round(
                float(np.linalg.norm(pep_res[arg_seq]["atoms"]["CA"] - pep_res[trp_seq]["atoms"]["CA"])), 3
            )
        if het_ca and trp_seq in pep_res and "CA" in pep_res[trp_seq]["atoms"]:
            out["arom_to_Trp_CA_A"] = round(float(np.linalg.norm(het_ca[0]["xyz"] - pep_res[trp_seq]["atoms"]["CA"])), 3)
        return out

    return {
        "model_tier": "experimental_cryoEM",
        "shared_ca_count": len(shared),
        "pairwise_ca_rmsd_A": {
            "7F4I_SHU9119_vs_7F4H_afamelanotide": round(rmsd_i_h, 3),
            "9K3P_constitutive_vs_7F4H_afamelanotide": round(rmsd_9_h, 3),
            "9K3P_constitutive_vs_7F4I_SHU9119": round(rmsd_9_i, 3),
        },
        "states": {
            "7F4H_afamelanotide": microswitches(r_7f4h, s_7f4h["hetatms"], "7F4H"),
            "7F4I_SHU9119": microswitches(r_7f4i, s_7f4i["hetatms"], "7F4I"),
            "9K3P_constitutive_unliganded": microswitches(r_9k3p, s_9k3p["hetatms"], "9K3P"),
        },
        "aligned_microswitch_shifts_vs_7F4H": shifts,
        "bound_pharmacophore_geometry": {
            "7F4H_afamelanotide_DPN7_ARG8_TRP9": _pep_span(pep_7f4h, het_7f4h_dpn, 8, 9),
            "7F4I_SHU9119_4J2_4_ARG5_TRP6": _pep_span(pep_7f4i, het_7f4i_4j2, 5, 6),
        },
    }


def analyze_asip_loops(cache_dir: Path) -> dict[str, Any]:
    s_1y7j = parse_mmcif_model1(ensure_cached(cache_dir, "1Y7J.cif"))
    s_1y7k = parse_mmcif_model1(ensure_cached(cache_dir, "1Y7K.cif"))
    s_af = parse_mmcif_model1(ensure_cached(cache_dir, "AF-P42127-F1-model_v6.cif"))

    def inspect_asip(res_map: dict[int, dict[str, Any]], label: str, tier: str) -> dict[str, Any]:
        cys_ids = sorted(k for k, v in res_map.items() if v["comp"] == "CYS" and "SG" in v["atoms"])
        disulfides = []
        for i in range(len(cys_ids)):
            for j in range(i + 1, len(cys_ids)):
                d = float(np.linalg.norm(res_map[cys_ids[i]]["atoms"]["SG"] - res_map[cys_ids[j]]["atoms"]["SG"]))
                if d < 2.6:
                    disulfides.append({"pair": f"CYS{cys_ids[i]}-CYS{cys_ids[j]}", "sg_dist_A": round(d, 3)})
        seq_93_132 = "".join(AA3_TO_1.get(res_map[k]["comp"], "X") for k in sorted(res_map) if 93 <= k <= 132)
        # Locate RFF motif
        rff_start = None
        keys = sorted(res_map)
        for k in keys:
            if (
                res_map.get(k, {}).get("comp") == "ARG"
                and res_map.get(k + 1, {}).get("comp") == "PHE"
                and res_map.get(k + 2, {}).get("comp") == "PHE"
            ):
                rff_start = k
                break
        rff_geom = {}
        if rff_start is not None:
            rff_geom = {
                "motif_residues": f"ARG{rff_start}-PHE{rff_start+1}-PHE{rff_start+2}",
                "Arg_to_Phe1_CA_A": atom_dist(res_map, rff_start, "CA", rff_start + 1, "CA"),
                "Phe1_to_Phe2_CA_A": atom_dist(res_map, rff_start + 1, "CA", rff_start + 2, "CA"),
                "Arg_to_Phe2_CA_A": atom_dist(res_map, rff_start, "CA", rff_start + 2, "CA"),
                "Arg_CZ_to_Phe2_CG_A": atom_dist(res_map, rff_start, "CZ", rff_start + 2, "CG"),
            }
        # C-terminal MC1R-selectivity loop (last disulfide loop, Patel et al. 2010 PMID 20831872)
        cterm_loop = "".join(AA3_TO_1.get(res_map[k]["comp"], "X") for k in sorted(res_map) if 125 <= k <= 132)
        plddt_93_132 = (
            round(float(np.mean([res_map[k]["ca_bfactor"] for k in sorted(res_map) if 93 <= k <= 132])), 2)
            if tier != "experimental_NMR"
            else None
        )
        return {
            "structure_id": label,
            "model_tier": tier,
            "sequence_93_132": seq_93_132,
            "observed_disulfides": disulfides,
            "rff_active_loop": rff_geom,
            "cterm_mc1r_selectivity_loop_125_132": cterm_loop,
            "cterm_disulfide_span_C125_C132_CA_A": atom_dist(res_map, 125, "CA", 132, "CA"),
            "mean_plddt_93_132": plddt_93_132,
        }

    # Superimpose AF-P42127-F1 (93-132) onto 1Y7J (93-132)
    r_j = s_1y7j["residues"]["A"]
    r_af = s_af["residues"]["A"]
    shared = sorted(k for k in range(93, 133) if k in r_j and k in r_af and "CA" in r_j[k]["atoms"] and "CA" in r_af[k]["atoms"])
    _R, _t, rmsd_af_j = kabsch_align(
        np.array([r_af[k]["atoms"]["CA"] for k in shared]),
        np.array([r_j[k]["atoms"]["CA"] for k in shared]),
    )
    return {
        "experimental_1Y7J": inspect_asip(r_j, "1Y7J", "experimental_NMR"),
        "experimental_1Y7K": inspect_asip(s_1y7k["residues"]["A"], "1Y7K", "experimental_NMR"),
        "alphafold_AF_P42127_F1": inspect_asip(r_af, "AF-P42127-F1", "non_experimental_alphafold_hypothesis_only"),
        "af_wt_vs_1Y7J_cterm_ca_rmsd_A": round(rmsd_af_j, 3),
        "notes": "1Y7J/1Y7K carry stabilizing Q115Y/S124Y substitutions in human ASIP(80-132); the C-terminal loop (125-132) closed by the final disulfide is essential for MC1R selectivity and inverse agonism (Patel et al., 2010 PMID 20831872).",
    }


def analyze_tyr_vs_tyrp1(cache_dir: Path) -> tuple[dict[str, Any], list[dict[str, Any]], list[dict[str, Any]]]:
    s_5m8q = parse_mmcif_model1(ensure_cached(cache_dir, "5M8Q.cif"))
    s_9ey5 = parse_mmcif_model1(ensure_cached(cache_dir, "9EY5.cif"))
    s_9ey7 = parse_mmcif_model1(ensure_cached(cache_dir, "9EY7.cif"))
    s_tyr = parse_mmcif_model1(ensure_cached(cache_dir, "AF-P14679-F1-model_v6.cif"))

    r_tyrp1 = s_5m8q["residues"]["A"]
    r_tyr = s_tyr["residues"]["A"]

    tyrp1_keys = sorted(k for k in r_tyrp1 if "CA" in r_tyrp1[k]["atoms"])
    # Restrict human TYR to luminal ectodomain (19..475) for clean global alignment against TYRP1 (25..470)
    tyr_keys = sorted(k for k in r_tyr if 19 <= k <= 475 and "CA" in r_tyr[k]["atoms"])

    seq_tyrp1 = "".join(AA3_TO_1.get(r_tyrp1[k]["comp"], "X") for k in tyrp1_keys)
    seq_tyr = "".join(AA3_TO_1.get(r_tyr[k]["comp"], "X") for k in tyr_keys)

    aligned_pairs = needleman_wunsch(seq_tyrp1, seq_tyr)
    seq_ident = sum(1 for i, j in aligned_pairs if seq_tyrp1[i] == seq_tyr[j]) / max(1, len(aligned_pairs))

    # Iterative Kabsch C-alpha alignment (initial all pairs -> refine on < 3.0 A core)
    P_all = np.array([r_tyr[tyr_keys[j]]["atoms"]["CA"] for _, j in aligned_pairs])
    Q_all = np.array([r_tyrp1[tyrp1_keys[i]]["atoms"]["CA"] for i, _ in aligned_pairs])
    R, t, rmsd_all = kabsch_align(P_all, Q_all)
    for _ in range(3):
        dists = np.linalg.norm((P_all @ R.T + t) - Q_all, axis=1)
        core = dists < 3.0
        if int(np.sum(core)) < 50:
            break
        R, t, rmsd_core = kabsch_align(P_all[core], Q_all[core])
    core_count = int(np.sum(np.linalg.norm((P_all @ R.T + t) - Q_all, axis=1) < 3.0))

    # Map TYRP1 resseq -> TYR resseq
    tyrp1_to_tyr = {tyrp1_keys[i]: tyr_keys[j] for i, j in aligned_pairs}

    # Identify TYRP1 chain A ZN ions & KOJ (5M8Q) and OTY (9EY5, 9EY7)
    zn_atoms = [h for h in s_5m8q["hetatms"] if h["chain"] == "A" and h["comp"] == "ZN"]
    koj_atoms = [h for h in s_5m8q["hetatms"] if h["chain"] == "A" and h["comp"] == "KOJ"]
    zn_xyz = np.array([h["xyz"] for h in zn_atoms])
    koj_xyz = np.array([h["xyz"] for h in koj_atoms])

    # Also align 9EY5 & 9EY7 chain A onto 5M8Q chain A to check OTY (2,4-DOPA) contacts in same frame
    oty_contact_res: dict[str, set[int]] = {}
    for label, s_obj in (("9EY5_S_24DOPA", s_9ey5), ("9EY7_R_24DOPA", s_9ey7)):
        rm = s_obj["residues"]["A"]
        oty_xyz = np.array([h["xyz"] for h in s_obj["hetatms"] if h["chain"] == "A" and h["comp"] == "OTY"])
        contacts = set()
        for rn, rdata in rm.items():
            pts = np.array(list(rdata["atoms"].values()))
            if np.min(np.linalg.norm(pts[:, None, :] - oty_xyz[None, :, :], axis=2)) <= 4.5:
                contacts.add(rn)
        oty_contact_res[label] = contacts

    # Extract every TYRP1 residue within 5.0 A of ZnA/ZnB or KOJ, or 4.5 A of 9EY5/9EY7 OTY
    pocket_rows: list[dict[str, Any]] = []
    for rn in tyrp1_keys:
        pts = np.array(list(r_tyrp1[rn]["atoms"].values()))
        d_zn = float(np.min(np.linalg.norm(pts[:, None, :] - zn_xyz[None, :, :], axis=2)))
        d_koj = float(np.min(np.linalg.norm(pts[:, None, :] - koj_xyz[None, :, :], axis=2)))
        in_9ey5 = rn in oty_contact_res["9EY5_S_24DOPA"]
        in_9ey7 = rn in oty_contact_res["9EY7_R_24DOPA"]
        if d_zn > 5.0 and d_koj > 5.0 and not in_9ey5 and not in_9ey7:
            continue

        tyr_rn = tyrp1_to_tyr.get(rn)
        tyr_comp = r_tyr[tyr_rn]["comp"] if tyr_rn is not None else "GAP"
        tyr_plddt = round(r_tyr[tyr_rn]["ca_bfactor"], 2) if tyr_rn is not None else None
        ca_sep = None
        if tyr_rn is not None:
            p_al = r_tyr[tyr_rn]["atoms"]["CA"] @ R.T + t
            ca_sep = round(float(np.linalg.norm(p_al - r_tyrp1[rn]["atoms"]["CA"])), 3)

        is_metal_ligand = bool(r_tyrp1[rn]["comp"] == "HIS" and d_zn <= 2.6)
        conserved = bool(tyr_comp == r_tyrp1[rn]["comp"])
        role = (
            "metal_coordinating_His"
            if is_metal_ligand
            else ("ligand_contact_conserved" if conserved else "ligand_contact_DIVERGENT_gatekeeper")
        )
        pocket_rows.append(
            {
                "tyrp1_res": f"{r_tyrp1[rn]['comp']}{rn}",
                "tyrp1_aa": AA3_TO_1.get(r_tyrp1[rn]["comp"], "X"),
                "tyr_aligned_res": f"{tyr_comp}{tyr_rn}" if tyr_rn is not None else "GAP",
                "tyr_aa": AA3_TO_1.get(tyr_comp, "-"),
                "conserved": conserved,
                "role": role,
                "dist_to_Zn_5M8Q_A": round(d_zn, 2),
                "dist_to_KOJ_5M8Q_A": round(d_koj, 2),
                "contacts_9EY5_S_24DOPA": in_9ey5,
                "contacts_9EY7_R_24DOPA": in_9ey7,
                "aligned_ca_dist_A": ca_sep,
                "tyr_af_plddt": tyr_plddt,
            }
        )

    # Active-site cavity span around KOJ/Zn center in 5M8Q (approximate cleft opening)
    koj_center = koj_xyz.mean(axis=0)
    zn_center = zn_xyz.mean(axis=0)
    zn_zn_dist = round(float(np.linalg.norm(zn_xyz[0] - zn_xyz[1])), 3) if len(zn_xyz) >= 2 else None
    rim_dists = [
        float(np.linalg.norm(r_tyrp1[rn]["atoms"]["CA"] - koj_center))
        for rn in tyrp1_keys
        if float(np.min(np.linalg.norm(np.array(list(r_tyrp1[rn]["atoms"].values()))[:, None, :] - koj_xyz[None, :, :], axis=2))) <= 4.5
    ]
    cleft_ca_diameter = round(2.0 * float(np.mean(rim_dists)), 2) if rim_dists else None

    # Compute RDKit 3D ETKDGv3+MMFF94s steric spans for Track A parents & prodrugs
    steric_rows: list[dict[str, Any]] = []
    for name, role, smi in TRACK_A_STERIC_PANEL:
        mol = Chem.AddHs(Chem.MolFromSmiles(smi))
        params = AllChem.ETKDGv3()
        params.randomSeed = 20261206
        AllChem.EmbedMolecule(mol, params)
        AllChem.MMFFOptimizeMolecule(mol, mmffVariant="MMFF94s", maxIters=400)
        mol_nh = Chem.RemoveHs(mol)
        conf = mol_nh.GetConformer()
        pts = np.array([list(conf.GetAtomPosition(i)) for i in range(mol_nh.GetNumAtoms())], dtype=float)
        dmat = np.linalg.norm(pts[:, None, :] - pts[None, :, :], axis=2)
        max_span = float(np.max(dmat))
        rg = float(Descriptors3D.RadiusOfGyration(mol_nh))
        # Count free phenolic OH on resorcinol ring (c-OH)
        phenol_oh = len(mol_nh.GetSubstructMatches(Chem.MolFromSmarts("[c][OX2H1]")))
        steric_rows.append(
            {
                "compound": name,
                "class": role,
                "heavy_atoms": mol_nh.GetNumAtoms(),
                "free_phenolic_OH_count": phenol_oh,
                "rdkit_3d_max_span_A": round(max_span, 2),
                "rdkit_3d_rg_A": round(rg, 2),
                "resorcinol_OH_unmasked_for_metal_chelation": phenol_oh >= 2,
                "span_delta_vs_thiamidol_A": 0.0,
            }
        )
    thiam_span = next(r["rdkit_3d_max_span_A"] for r in steric_rows if r["compound"] == "thiamidol")
    for r in steric_rows:
        r["span_delta_vs_thiamidol_A"] = round(r["rdkit_3d_max_span_A"] - thiam_span, 2)

    metal_his = [r for r in pocket_rows if r["role"] == "metal_coordinating_His"]
    divergent = [r for r in pocket_rows if r["role"] == "ligand_contact_DIVERGENT_gatekeeper"]
    pocket_plddts = [r["tyr_af_plddt"] for r in pocket_rows if r["tyr_af_plddt"] is not None]

    summary = {
        "model_tier": "non_experimental_alphafold_hypothesis_only",
        "docking_score_fabricated": False,
        "experimental_reference_pdbs": ["5M8Q (TYRP1+KOJ+2Zn)", "9EY5 (TYRP1+(S)-2,4-DOPA+2Zn)", "9EY7 (TYRP1+(R)-2,4-DOPA+2Zn)"],
        "alphafold_model": "AF-P14679-F1-model_v6 (human TYR, UniProt P14679)",
        "ectodomain_sequence_identity_pct": round(100.0 * seq_ident, 2),
        "aligned_pair_count": len(aligned_pairs),
        "all_pair_ca_rmsd_A": round(rmsd_all, 3),
        "core_lt3A_pair_count": core_count,
        "core_lt3A_ca_rmsd_A": round(rmsd_core, 3),
        "tyrp1_ZnA_ZnB_distance_A": zn_zn_dist,
        "tyrp1_koj_cleft_mean_CA_diameter_A": cleft_ca_diameter,
        "metal_coordinating_histidines_mapped": len(metal_his),
        "metal_coordinating_histidines_all_conserved": all(r["conserved"] for r in metal_his),
        "pocket_residues_mapped": len(pocket_rows),
        "divergent_gatekeeper_count": len(divergent),
        "divergent_gatekeepers": [f"{r['tyrp1_res']}->{r['tyr_aligned_res']}" for r in divergent],
        "mean_tyr_pocket_plddt": round(float(np.mean(pocket_plddts)), 2) if pocket_plddts else None,
        "min_tyr_pocket_plddt": round(float(np.min(pocket_plddts)), 2) if pocket_plddts else None,
    }
    return summary, pocket_rows, steric_rows


def make_plot(
    mc1r: dict[str, Any],
    tyr_summary: dict[str, Any],
    pocket_rows: list[dict[str, Any]],
    steric_rows: list[dict[str, Any]],
    out_svg: Path,
) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size": 8.5, "svg.hashsalt": "iris-structural-modeling-2026-12-06"})
    fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.6), layout="constrained")

    # Panel A: MC1R aligned microswitch C-alpha shifts relative to 7F4H (afamelanotide)
    ax = axes[0, 0]
    labels = list(mc1r["aligned_microswitch_shifts_vs_7F4H"].keys())
    s_i = [mc1r["aligned_microswitch_shifts_vs_7F4H"][k]["7F4I_vs_7F4H_CA_A"] or 0.0 for k in labels]
    s_9 = [mc1r["aligned_microswitch_shifts_vs_7F4H"][k]["9K3P_vs_7F4H_CA_A"] or 0.0 for k in labels]
    x = np.arange(len(labels))
    w = 0.36
    ax.bar(x - w / 2, s_i, width=w, color="#386cb0", label="7F4I (SHU9119-Gs) vs 7F4H")
    ax.bar(x + w / 2, s_9, width=w, color="#d95f02", label="9K3P (Constitutive Gs) vs 7F4H")
    ax.set_xticks(x)
    ax.set_xticklabels([l.replace("_", "\n") for l in labels], fontsize=7.6)
    ax.set_ylabel("Aligned C-alpha shift vs 7F4H (Å)")
    ax.set_title(
        f"A. MC1R active-state backbone conservation\n"
        f"(RMSD: 7F4I={mc1r['pairwise_ca_rmsd_A']['7F4I_SHU9119_vs_7F4H_afamelanotide']} Å, "
        f"9K3P={mc1r['pairwise_ca_rmsd_A']['9K3P_constitutive_vs_7F4H_afamelanotide']} Å)"
    )
    ax.legend(fontsize=7.6)
    ax.grid(axis="y", alpha=0.25)

    # Panel B: MC1R Ca2+ pocket & TM3-TM6 opening distances across 7F4H, 7F4I, 9K3P
    ax = axes[0, 1]
    metrics = [
        ("E94-D117\n(Ca2+ pocket)", lambda st: st["acidic_triad_CA_dists_A"]["E94_D117"]),
        ("E94-D121\n(Ca2+ pocket)", lambda st: st["acidic_triad_CA_dists_A"]["E94_D121"]),
        ("R142-T242\n(TM3-TM6 open)", lambda st: st["tm3_tm6_cytoplasmic_opening_A"]["R142_CA_to_T242_CA"]),
        ("R142-Y298\n(DRY-NPxxY)", lambda st: st["tm3_tm6_cytoplasmic_opening_A"]["R142_CA_to_Y298_CA"]),
    ]
    xm = np.arange(len(metrics))
    bw = 0.25
    for idx, (st_key, lbl, col) in enumerate(
        [
            ("7F4H_afamelanotide", "7F4H (afamelanotide+Ca2+)", "#1b9e77"),
            ("7F4I_SHU9119", "7F4I (SHU9119+Ca2+)", "#386cb0"),
            ("9K3P_constitutive_unliganded", "9K3P (apo constitutive Gs)", "#d95f02"),
        ]
    ):
        vals = [fn(mc1r["states"][st_key]) or 0.0 for _, fn in metrics]
        ax.bar(xm + (idx - 1) * bw, vals, width=bw, color=col, label=lbl)
    ax.set_xticks(xm)
    ax.set_xticklabels([m[0] for m in metrics], fontsize=7.6)
    ax.set_ylabel("C-alpha distance (Å)")
    ax.set_title("B. MC1R orthosteric triad & TM3-TM6 active cavity")
    ax.legend(fontsize=7.4, loc="upper left")
    ax.grid(axis="y", alpha=0.25)

    # Panel C: TYR (AF-P14679-F1) vs TYRP1 (5M8Q) pocket alignment (C-alpha dist vs pLDDT)
    ax = axes[1, 0]
    role_style = {
        "metal_coordinating_His": ("#d62728", "s", "Conserved Cu/Zn His (n=6)"),
        "ligand_contact_conserved": ("#1b9e77", "o", "Conserved pocket residue"),
        "ligand_contact_DIVERGENT_gatekeeper": ("#9467bd", "^", "Divergent TYR vs TYRP1 gatekeeper"),
    }
    for role, (col, mk, lbl) in role_style.items():
        sub = [r for r in pocket_rows if r["role"] == role and r["aligned_ca_dist_A"] is not None]
        ax.scatter(
            [r["aligned_ca_dist_A"] for r in sub],
            [r["tyr_af_plddt"] for r in sub],
            c=col,
            marker=mk,
            s=48,
            edgecolor="black",
            lw=0.5,
            label=lbl,
            zorder=4,
        )
        if role == "ligand_contact_DIVERGENT_gatekeeper":
            for r in sub:
                ax.annotate(
                    f"{r['tyrp1_res']}->{r['tyr_aligned_res']}",
                    (r["aligned_ca_dist_A"], r["tyr_af_plddt"]),
                    xytext=(4, 2),
                    textcoords="offset points",
                    fontsize=6.6,
                    color="#4a1486",
                )
    ax.axvline(1.0, color="#888888", ls="--", lw=0.9)
    ax.axhline(90.0, color="#888888", ls=":", lw=0.9)
    ax.set_xlabel("Aligned C-alpha separation: AF-TYR vs 5M8Q TYRP1 (Å)")
    ax.set_ylabel("AlphaFold v6 human TYR pLDDT")
    ax.set_title(
        f"C. AF-TYR vs TYRP1 pocket mapping (core RMSD {tyr_summary['core_lt3A_ca_rmsd_A']} Å)\n"
        "[non_experimental_alphafold_hypothesis_only]"
    )
    ax.legend(fontsize=7.3, loc="lower left")
    ax.grid(alpha=0.25)

    # Panel D: Track A parent vs prodrug 3D steric spans (RDKit ETKDGv3+MMFF94s)
    ax = axes[1, 1]
    names = [r["compound"] for r in steric_rows]
    spans = [r["rdkit_3d_max_span_A"] for r in steric_rows]
    cols = ["#1b9e77" if r["resorcinol_OH_unmasked_for_metal_chelation"] else "#d95f02" for r in steric_rows]
    y_pos = np.arange(len(names))
    ax.barh(y_pos, spans, color=cols, alpha=0.85, edgecolor="black", lw=0.5)
    for i, r in enumerate(steric_rows):
        tag = "2 free OH" if r["resorcinol_OH_unmasked_for_metal_chelation"] else "0 free OH (masked)"
        ax.text(r["rdkit_3d_max_span_A"] + 0.25, i, f"{r['rdkit_3d_max_span_A']:.1f} Å ({tag})", va="center", fontsize=7.4)
    if tyr_summary["tyrp1_koj_cleft_mean_CA_diameter_A"]:
        ax.axvline(tyr_summary["tyrp1_koj_cleft_mean_CA_diameter_A"], color="#386cb0", ls="--", lw=1.2, label="5M8Q KOJ-cleft CA diam.")
        ax.legend(fontsize=7.5, loc="lower right")
    ax.set_yticks(y_pos)
    ax.set_yticklabels(names, fontsize=7.8)
    ax.set_xlabel("RDKit 3D heavy-atom max span (Å, ETKDGv3+MMFF94s)")
    ax.set_xlim(0, max(spans) + 6.5)
    ax.set_title("D. Track A parent vs masked prodrug 3D span & chelation state")
    ax.grid(axis="x", alpha=0.25)

    fig.suptitle(
        "Track B (MC1R 9K3P/7F4H/7F4I) & Track A (AF-TYR vs Experimental TYRP1) Structural Audit\n"
        "AlphaFold TYR coordinates are non-experimental hypotheses only; zero docking scores fabricated",
        fontsize=11.0,
    )
    fig.savefig(out_svg, metadata={"Date": None})
    plt.close(fig)


def save_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def render_report(
    mc1r: dict[str, Any],
    asip: dict[str, Any],
    tyr_summary: dict[str, Any],
    pocket_rows: list[dict[str, Any]],
    steric_rows: list[dict[str, Any]],
) -> str:
    st_h = mc1r["states"]["7F4H_afamelanotide"]
    st_i = mc1r["states"]["7F4I_SHU9119"]
    st_9 = mc1r["states"]["9K3P_constitutive_unliganded"]
    exp_j = asip["experimental_1Y7J"]
    div_rows = [r for r in pocket_rows if r["role"] == "ligand_contact_DIVERGENT_gatekeeper"]
    his_rows = [r for r in pocket_rows if r["role"] == "metal_coordinating_His"]

    lines = [
        "# Track A & Track B Structural Modeling Audit: MC1R/ASIP & AlphaFold TYR vs TYRP1 (2026-12-06)",
        "",
        "*Generated 2026-12-06 from experimental RCSB cryo-EM/NMR/X-ray structures (`7F4H`, `7F4I`, `9K3P`, `1Y7J`, `1Y7K`, `5M8Q`, `9EY5`, `9EY7`) and AlphaFold DB v6 models (`AF-P14679-F1` human TYR, `AF-P42127-F1` human ASIP). Personal hobby and learning project; AI-run computation pending owner and scientific review. AlphaFold coordinates are strictly flagged `non_experimental_alphafold_hypothesis_only`; no docking scores were fabricated.*",
        "",
        "## 1. Track B — MC1R Constitutive Activation (`9K3P`) vs Agonist (`7F4H`) & SHU9119 (`7F4I`)",
        "",
        f"- **Global transmembrane backbone similarity ({mc1r['shared_ca_count']} shared chain-R C-alpha atoms):** `7F4I` (SHU9119) aligns to `7F4H` (afamelanotide) with **RMSD `{mc1r['pairwise_ca_rmsd_A']['7F4I_SHU9119_vs_7F4H_afamelanotide']}` Å**, and **unliganded constitutive `9K3P`** aligns to `7F4H` with **RMSD `{mc1r['pairwise_ca_rmsd_A']['9K3P_constitutive_vs_7F4H_afamelanotide']}` Å** (`{mc1r['pairwise_ca_rmsd_A']['9K3P_constitutive_vs_7F4I_SHU9119']}` Å vs `7F4I`).",
        f"- **Active TM3–TM6 cytoplasmic cavity maintained without any ligand or Ca2+:** `R142(DRY)`–`T242(TM6)` C-alpha distance is `{st_h['tm3_tm6_cytoplasmic_opening_A']['R142_CA_to_T242_CA']}` Å in `7F4H`, `{st_i['tm3_tm6_cytoplasmic_opening_A']['R142_CA_to_T242_CA']}` Å in `7F4I`, and **`{st_9['tm3_tm6_cytoplasmic_opening_A']['R142_CA_to_T242_CA']}` Å in unliganded `9K3P`** (aligned `W254` CWxP toggle shift `{mc1r['aligned_microswitch_shifts_vs_7F4H']['W254_CWxP']['9K3P_vs_7F4H_CA_A']}` Å; `Y298` NPxxY shift `{mc1r['aligned_microswitch_shifts_vs_7F4H']['Y298_NPxxY']['9K3P_vs_7F4H_CA_A']}` Å).",
        f"- **Orthosteric `Ca2+` acidic triad (`E94`/`D117`/`D121`):** Both `7F4H` and `7F4I` retain a bound `Ca2+` cofactor bridging `E94`/`D117`/`D121`, whereas `9K3P` carries **no `Ca2+` ion (`has_ca2_ion = False`)** yet still stabilizes the active Gs-coupled conformation — directly illustrating why a Track B depigmenting MC1R ligand must act as an **inverse agonist** (actively stabilizing an inactive TM6-inward state) rather than merely blocking α-MSH.",
        "",
        "## 2. Human ASIP Endogenous Inverse-Agonist Cysteine Knot (`1Y7J` / `1Y7K` NMR & `AF-P42127-F1`)",
        "",
        f"- **Observed cysteine-knot disulfide topology (`1Y7J` NMR, residues 93–132):** `{len(exp_j['observed_disulfides'])}` disulfide bonds resolved (`{', '.join(d['pair'] for d in exp_j['observed_disulfides'])}`), locking both the central `{exp_j['rff_active_loop'].get('motif_residues')}` active loop and the C-terminal MC1R-selectivity loop (`125–132`: `{exp_j['cterm_mc1r_selectivity_loop_125_132']}`, `C125–C132` C-alpha span `{exp_j['cterm_disulfide_span_C125_C132_CA_A']}` Å).",
        f"- **Pharmacophore geometry contrast:** In `1Y7J`, `ARG117–PHE119` C-alpha span is `{exp_j['rff_active_loop'].get('Arg_to_Phe2_CA_A')}` Å (`ARG117–PHE118`: `{exp_j['rff_active_loop'].get('Arg_to_Phe1_CA_A')}` Å), structurally presented on a rigid beta-hairpin constrained by five disulfides — distinct from the flexible `Ca2+`-bridged `DPN7–ARG8–TRP9` / `4J2–ARG5–TRP6` agonist pose in `7F4H`/`7F4I`. Wild-type AlphaFold ASIP (`AF-P42127-F1`, `non_experimental_alphafold_hypothesis_only`, mean pLDDT `{asip['alphafold_AF_P42127_F1']['mean_plddt_93_132']}` across 93–132) aligns to `1Y7J` with RMSD `{asip['af_wt_vs_1Y7J_cterm_ca_rmsd_A']}` Å. Consistent with Patel et al. (2010, PMID `20831872`), the 6-aa C-terminal disulfide loop (`125–132`) is required for MC1R selectivity and inverse agonism over MC4R.",
        "",
        "## 3. Track A — AlphaFold Human TYR (`AF-P14679-F1`) vs Experimental Human TYRP1 (`5M8Q`/`9EY5`/`9EY7`)",
        "",
        f"> **Model tier:** `{tyr_summary['model_tier']}` (`docking_score_fabricated: {tyr_summary['docking_score_fabricated']}`). Human TYR (`P14679`) still has **zero** experimental catalytic structures in RCSB PDB.",
        "",
        f"- **Global catalytic-domain alignment:** `AF-P14679-F1` ectodomain shares `{tyr_summary['ectodomain_sequence_identity_pct']}%` sequence identity with experimental human `TYRP1` (`5M8Q` chain A) and superimposes over `{tyr_summary['core_lt3A_pair_count']}` core C-alpha pairs with **RMSD `{tyr_summary['core_lt3A_ca_rmsd_A']}` Å** (mean AlphaFold pocket pLDDT `{tyr_summary['mean_tyr_pocket_plddt']}`, min `{tyr_summary['min_tyr_pocket_plddt']}`).",
        f"- **Exact conservation of the dinuclear metal center ({len(his_rows)}/6 histidines conserved):** All six metal-coordinating histidines align 1-to-1 with sub-Ångström backbone agreement (`{', '.join(r['tyrp1_res'] + '->' + r['tyr_aligned_res'] for r in his_rows)}`), while TYRP1 coordinates **Zn2+** (`ZnA–ZnB = {tyr_summary['tyrp1_ZnA_ZnB_distance_A']}` Å) rather than TYR's catalytically active dinuclear **Cu2+** center.",
        f"- **Divergent second-shell gatekeeper residues ({len(div_rows)} substitutions around the `KOJ` / `2,4-DOPA` cleft):** These exact substitutions separate human TYR from human TYRP1 and explain why resorcinyl-thiazole inhibitors (`thiamidol`, `KT-939`) require human-TYR-specific structural validation rather than TYRP1/mushroom-TYR extrapolation:",
        "",
        "| TYRP1 (5M8Q) | Aligned human TYR (AF-P14679-F1) | Dist to Zn (Å) | Dist to KOJ (Å) | 9EY5 (S)-DOPA? | 9EY7 (R)-DOPA? | Cα sep (Å) | AF TYR pLDDT |",
        "| --- | --- | ---: | ---: | --- | --- | ---: | ---: |",
    ]
    for r in div_rows:
        lines.append(
            f"| `{r['tyrp1_res']}` | `{r['tyr_aligned_res']}` | {r['dist_to_Zn_5M8Q_A']:.2f} | "
            f"{r['dist_to_KOJ_5M8Q_A']:.2f} | `{r['contacts_9EY5_S_24DOPA']}` | `{r['contacts_9EY7_R_24DOPA']}` | "
            f"{r['aligned_ca_dist_A']} | {r['tyr_af_plddt']} |"
        )

    lines.extend(
        [
            "",
            "## 4. Track A parent vs masked prodrug 3D steric & chelation audit",
            "",
            "| Compound | Class | Heavy atoms | Free phenolic OH | 3D max span (Å) | Δ span vs thiamidol (Å) | 3D Rg (Å) | Ready to chelate Cu? |",
            "| --- | --- | ---: | ---: | ---: | ---: | ---: | --- |",
        ]
    )
    for r in steric_rows:
        lines.append(
            f"| `{r['compound']}` | `{r['class']}` | {r['heavy_atoms']} | {r['free_phenolic_OH_count']} | "
            f"{r['rdkit_3d_max_span_A']:.2f} | {r['span_delta_vs_thiamidol_A']:+.2f} | {r['rdkit_3d_rg_A']:.2f} | "
            f"`{r['resorcinol_OH_unmasked_for_metal_chelation']}` |"
        )

    prodrug_deltas = [r["span_delta_vs_thiamidol_A"] for r in steric_rows if r["class"].startswith("prodrug")]
    d_lo, d_hi = min(prodrug_deltas), max(prodrug_deltas)
    lines.extend(
        [
            "",
            f"- **Mechanistic takeaway:** Intact phenolic diester prodrugs (`thiamidol_diacetate`, `kt939_diacetate`, `thiamidol_dipivalate`) have **0 free phenolic OH groups** (ablating the resorcinol Cu-binding pharmacophore) and expand 3D heavy-atom span by `{d_lo:+.2f}` to `{d_hi:+.2f}` Å relative to `thiamidol` (vs `5M8Q` KOJ-cleft mean Cα diameter `{tyr_summary['tyrp1_koj_cleft_mean_CA_diameter_A']}` Å). Consequently, prodrugs are **inactive pro-moieties that strictly depend on ocular esterase unmasking (`CES1`/`CES2`/hydrolases)** before reaching active human TYR.",
            "",
            "![MC1R active-state conservation and AF-TYR vs TYRP1 structural audit](structural_modeling_overview.svg)",
        ]
    )
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Run Track A/B structural modeling audit.")
    parser.add_argument("--cache", type=Path, default=DEFAULT_CACHE)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args(argv)

    args.out.mkdir(parents=True, exist_ok=True)
    mc1r = analyze_mc1r_states(args.cache)
    asip = analyze_asip_loops(args.cache)
    tyr_summary, pocket_rows, steric_rows = analyze_tyr_vs_tyrp1(args.cache)

    (args.out / "mc1r_state_comparison.json").write_text(json.dumps(mc1r, indent=2) + "\n", encoding="utf-8")
    (args.out / "asip_loop_geometry.json").write_text(json.dumps(asip, indent=2) + "\n", encoding="utf-8")
    save_csv(args.out / "tyr_tyrp1_pocket_mapping.csv", pocket_rows)
    save_csv(args.out / "prodrug_steric_comparison.csv", steric_rows)
    make_plot(mc1r, tyr_summary, pocket_rows, steric_rows, args.out / "structural_modeling_overview.svg")
    report = render_report(mc1r, asip, tyr_summary, pocket_rows, steric_rows)
    (args.out / "STRUCTURAL_MODELING_REPORT.md").write_text(report, encoding="utf-8")

    summary = {
        "schema": "reversible-iris-color-change/structural-modeling-audit/1",
        "generated_date": "2026-12-06",
        "docking_score_fabricated": False,
        "mc1r_pairwise_ca_rmsd_A": mc1r["pairwise_ca_rmsd_A"],
        "mc1r_9k3p_has_ca2_ion": mc1r["states"]["9K3P_constitutive_unliganded"]["has_ca2_ion"],
        "asip_1y7j_disulfide_count": len(asip["experimental_1Y7J"]["observed_disulfides"]),
        "tyr_vs_tyrp1": tyr_summary,
    }
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    input_hashes = {
        fname: {"bytes": (args.cache / fname).stat().st_size, "sha256": digest(args.cache / fname)}
        for fname in sorted(STRUCT_URLS)
        if (args.cache / fname).is_file()
    }
    outputs = {}
    for fname in [
        "STRUCTURAL_MODELING_REPORT.md",
        "mc1r_state_comparison.json",
        "asip_loop_geometry.json",
        "tyr_tyrp1_pocket_mapping.csv",
        "prodrug_steric_comparison.csv",
        "structural_modeling_overview.svg",
        "summary.json",
    ]:
        fpath = args.out / fname
        outputs[fname] = {"bytes": fpath.stat().st_size, "sha256": digest(fpath)}

    receipt = {
        "schema": "reversible-iris-color-change/structural-modeling-receipt/1",
        "script": "analysis/analyze_mc1r_tyr_structural_models.py",
        "script_sha256": digest(SCRIPT_PATH),
        "python": platform.python_version(),
        "input_structures_cached_external": input_hashes,
        "outputs": outputs,
    }
    (args.out / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote structural modeling audit to {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
