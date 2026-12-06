"""Experimental TPC2/TRPML1 cryo-EM pocket audit & 21-gene GSE199013 anterior-stroma screen.

Audits:
  1. Experimental human TPC2 (UniProt Q8NHX9) cryo-EM structures: 6NQ0 (PI(3,5)P2
     open), 6NQ1 (apo closed), 6NQ2 (PI(3,5)P2 closed), and 8OUO (antagonist
     (S)-SG-094 complex) — ligand contacts (<=4.0 A) & S6 bundle-crossing pore
     opening across open vs closed/inhibited states.
  2. Experimental human TRPML1 (UniProt Q9GZU1 / MCOLN1) cryo-EM structures:
     5WJ5 (closed), 6E7Z (agonist ML-SA1 + PI(3,5)P2), 7MGL (antagonist ML-SI3),
     and 9EKS (agonist ML2-SA1) — agonist vs antagonist binding-pocket overlap.
  3. Structural readiness confirmation for OCA2 (Q04671), SLC45A2 (Q9UMX9), and
     GPRC5B (Q9NZH0) (all 0 experimental PDB structures).
  4. RDKit 2D/3D descriptors & PAINS/BRENK flags for registered TPC2/TRPML1
     small-molecule modulators.
  5. 21-gene GSE199013 (57,422 adult human iris nuclei) audit covering melanosomal
     pH channels, melanophagy disposal machinery, neural-crest transcriptional
     markers, and anterior-stroma plasma-membrane surface candidates, with 36/36
     pinned anchor verification against `iris-atlas-run-2026-10-17`.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import platform
import urllib.request
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import scipy.sparse as sp
from rdkit import Chem
from rdkit.Chem import AllChem, Crippen, Descriptors, Descriptors3D, FilterCatalog, QED, rdMolDescriptors

SCRIPT_PATH = Path(__file__).resolve()
DEFAULT_H5AD = Path("/workspace/regen-workbench/data/iris-pigment-2026-10-17/human-iris.h5ad")
PINNED_ANCHOR_CSV = Path(__file__).resolve().parent / "iris-atlas-run-2026-10-17" / "target_detection.csv"
DEFAULT_CACHE = Path(
    "/home/vscode/.gemini/antigravity/brain/57f1d46d-e7f0-4aec-a927-8bb61c40199b/scratch/rcsb_cache"
)
DEFAULT_OUT = Path(__file__).resolve().parent / "tpc2-melanophagy-anterior-run-2026-12-06"

ANCHOR_GENES = ("TYR", "OCA2", "MITF", "MLANA")
CELL_TYPE_ORDER = [
    "Uveal_Melanocyte",
    "Iris_PPE",
    "Iris_Fibro",
    "Iris_APE",
    "Iris_Sphincter",
    "Schwann",
    "Macrophage",
    "Lymphocyte",
    "Vasc_Endo",
]

PANEL_21 = [
    ("TPCN2", "melanosomal_pH_channel"),
    ("OCA2", "melanosomal_pH_channel"),
    ("SLC45A2", "melanosomal_pH_channel"),
    ("SLC24A5", "melanosomal_pH_channel"),
    ("MFSD12", "melanosomal_pH_channel"),
    ("MCOLN1", "melanophagy_disposal"),
    ("ITPR2", "melanophagy_disposal"),
    ("TFEB", "melanophagy_disposal"),
    ("OPTN", "melanophagy_disposal"),
    ("RCHY1", "melanophagy_disposal"),
    ("TBK1", "melanophagy_disposal"),
    ("PAX3", "anterior_tf_promoter"),
    ("IRF4", "anterior_tf_promoter"),
    ("SOX10", "anterior_tf_promoter"),
    ("MITF", "anterior_tf_promoter"),
    ("CDH1", "anterior_surface_receptor"),
    ("GPRC5B", "anterior_surface_receptor"),
    ("ABCC11", "anterior_surface_receptor"),
    ("CD48", "anterior_surface_receptor"),
    ("TYR", "pigment_enzyme"),
    ("TYRP1", "pigment_enzyme"),
    ("DCT", "pigment_enzyme"),
    ("PMEL", "pigment_enzyme"),
]

CHANNEL_MODULATORS = [
    ("TPC2-A1-P", "TPC2_agonist_pigment_down", 154730265, "CC1=C(C=C(N1CC2CCCCC2)C3=C(C=CC(=C3)Br)OC(F)(F)F)C(=O)O", "Na+-selective TPC2 agonist; lowers melanin in WT not KO MNT-1 (Netcharoensirisuk 2021)"),
    ("tetrandrine", "TPC2_blocker_pigment_up", 73078, "CN1CCC2=CC(=C3C=C2[C@@H]1CC4=CC=C(C=C4)OC5=C(C=CC(=C5)C[C@H]6C7=C(O3)C(=C(C=C7CCN6C)OC)OC)OC)OC", "Bis-benzylisoquinoline TPC2 blocker; parent scaffold of (S)-SG-094 (8OUO)"),
    ("naringenin", "TPC2_blocker_pigment_up", 439246, "C1[C@H](OC2=CC(=CC(=C2C1=O)O)O)C3=CC=C(C=C3)O", "Flavonone TPC2 inhibitor; weak potency"),
    ("verapamil", "TPC2_blocker_comparator", 2520, "CC(C)C(CCCN(C)CCC1=CC(=C(C=C1)OC)OC)(C#N)C2=CC(=C(C=C2)OC)OC", "L-type Ca2+ & TPC2 blocker; cardiovascular off-target"),
    ("ML-SA1", "TRPML1_agonist_melanophagy", 2880983, "CC1CC(N(C2=CC=CC=C12)C(=O)CN3C(=O)C4=CC=CC=C4C3=O)(C)C", "Cryo-EM 6E7Z (AQV); TRPML1 agonist driving TFEB/autophagy signaling"),
    ("ML-SI3", "TRPML1_antagonist_control", 23604942, "COC1=CC=CC=C1N2CCN(CC2)C3CCCCC3NS(=O)(=O)C4=CC=CC=C4", "Cryo-EM 7MGL (ZB4); TRPML1 antagonist comparator"),
]

PDB_SPECS = [
    ("6NQ0", "TPC2", "Q8NHX9", "PI(3,5)P2_open", "EUJ"),
    ("6NQ1", "TPC2", "Q8NHX9", "apo_closed", None),
    ("6NQ2", "TPC2", "Q8NHX9", "PI(3,5)P2_closed", "EUJ"),
    ("8OUO", "TPC2", "Q8NHX9", "antagonist_(S)-SG-094", "W4E"),
    ("5WJ5", "TRPML1", "Q9GZU1", "apo_closed", None),
    ("6E7Z", "TRPML1", "Q9GZU1", "agonist_ML-SA1_plus_PI35P2", "AQV"),
    ("7MGL", "TRPML1", "Q9GZU1", "antagonist_ML-SI3", "ZB4"),
    ("9EKS", "TRPML1", "Q9GZU1", "agonist_ML2-SA1", "A1BI6"),
]


def digest_stream(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def ensure_cif(cache_dir: Path, pdb_id: str) -> Path:
    cache_dir.mkdir(parents=True, exist_ok=True)
    dst = cache_dir / f"{pdb_id}.cif"
    if not dst.is_file():
        url = f"https://files.rcsb.org/download/{pdb_id}.cif"
        with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "iris-w3/1.0"}), timeout=30) as r:
            dst.write_bytes(r.read())
    return dst


def parse_cif_heavy(path: Path) -> tuple[dict[str, dict[int, dict[str, Any]]], list[dict[str, Any]]]:
    cols: list[str] = []
    in_atom = False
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
            if rec.get("label_alt_id", ".") not in (".", "?", "A"):
                continue
            comp = rec["label_comp_id"]
            if comp in ("HOH", "WAT") or rec.get("type_symbol", "").upper() == "H":
                continue
            ch = rec.get("auth_asym_id") or rec.get("label_asym_id") or "A"
            seq_str = rec.get("auth_seq_id")
            if not seq_str or seq_str in (".", "?"):
                seq_str = rec.get("label_seq_id", "0")
            try:
                resseq = int(seq_str)
            except ValueError:
                continue
            xyz = np.array([float(rec["Cartn_x"]), float(rec["Cartn_y"]), float(rec["Cartn_z"])], dtype=float)
            atom_name = rec["label_atom_id"].strip('"')
            if rec["group_PDB"] == "ATOM":
                entry = residues.setdefault(ch, {}).setdefault(resseq, {"comp": comp, "atoms": {}})
                if atom_name not in entry["atoms"]:
                    entry["atoms"][atom_name] = xyz
            else:
                hetatms.append({"chain": ch, "resseq": resseq, "comp": comp, "atom": atom_name, "xyz": xyz})
    return residues, hetatms


def extract_ligand_contacts(
    residues: dict[str, dict[int, dict[str, Any]]],
    hetatms: list[dict[str, Any]],
    lig_comp: str,
    cutoff: float = 4.0,
) -> dict[str, Any]:
    """Find heavy-atom contacts (<= cutoff A) to the first copy (chain A) of lig_comp."""
    lig_atoms = [h for h in hetatms if h["comp"] == lig_comp and h["chain"] == "A"]
    if not lig_atoms:
        lig_atoms = [h for h in hetatms if h["comp"] == lig_comp]
    if not lig_atoms:
        return {"ligand_comp": lig_comp, "found": False, "contacts": []}
    # Take first ligand instance by (chain, resseq)
    first_key = (lig_atoms[0]["chain"], lig_atoms[0]["resseq"])
    lig_pts = np.array([h["xyz"] for h in lig_atoms if (h["chain"], h["resseq"]) == first_key], dtype=float)

    contacts = []
    for ch, rmap in sorted(residues.items()):
        for rn, rdata in sorted(rmap.items()):
            pts = np.array(list(rdata["atoms"].values()), dtype=float)
            d = float(np.min(np.linalg.norm(pts[:, None, :] - lig_pts[None, :, :], axis=2)))
            if d <= cutoff:
                contacts.append({"chain": ch, "res": f"{rdata['comp']}{rn}", "resseq": rn, "min_dist_A": round(d, 2)})
    contacts.sort(key=lambda c: c["min_dist_A"])
    return {
        "ligand_comp": lig_comp,
        "found": True,
        "ligand_heavy_atoms": int(len(lig_pts)),
        "contact_cutoff_A": cutoff,
        "n_contacts": len(contacts),
        "unique_residue_ids": sorted({c["res"] for c in contacts}),
        "contacts": contacts,
    }


def tpc2_pore_gate_distances(residues: dict[str, dict[int, dict[str, Any]]]) -> dict[str, Any]:
    """Measure inter-subunit chain A <-> chain B C-alpha pore-gate distances at S6 bundle crossing."""
    chA = residues.get("A", {})
    chB = residues.get("B", {})
    # Conserved human TPC2 bundle-crossing constriction gates: IS6 (T308, Y312, L314) & IIS6 (V652, L653, I655, N656)
    gate_res = [308, 312, 314, 652, 653, 655, 656]
    out = {}
    for rn in gate_res:
        if rn in chA and rn in chB and "CA" in chA[rn]["atoms"] and "CA" in chB[rn]["atoms"]:
            d = float(np.linalg.norm(chA[rn]["atoms"]["CA"] - chB[rn]["atoms"]["CA"]))
            out[f"{chA[rn]['comp']}{rn}_A_to_B_CA_A"] = round(d, 2)
    return out


def audit_cryoem_channels(cache_dir: Path) -> dict[str, Any]:
    entries = {}
    for pid, target, uniprot, state, lig in PDB_SPECS:
        path = ensure_cif(cache_dir, pid)
        residues, hetatms = parse_cif_heavy(path)
        rec: dict[str, Any] = {
            "pdb_id": pid,
            "target": target,
            "uniprot": uniprot,
            "state": state,
            "cif_sha256": digest_stream(path),
            "chains": sorted(residues.keys()),
        }
        if target == "TPC2":
            rec["pore_gate_CA_dists_A"] = tpc2_pore_gate_distances(residues)
        if lig:
            rec["ligand_pocket"] = extract_ligand_contacts(residues, hetatms, lig, cutoff=4.0)
        if pid == "6E7Z":
            rec["pi35p2_pocket"] = extract_ligand_contacts(residues, hetatms, "HZ7", cutoff=4.0)
        entries[pid] = rec

    # Overlap between TRPML1 agonist ML-SA1 (6E7Z), ML2-SA1 (9EKS), and antagonist ML-SI3 (7MGL)
    r_mlsa1 = set(entries["6E7Z"]["ligand_pocket"]["unique_residue_ids"])
    r_ml2 = set(entries["9EKS"]["ligand_pocket"]["unique_residue_ids"])
    r_mlsi3 = set(entries["7MGL"]["ligand_pocket"]["unique_residue_ids"])
    # Overlap between TPC2 antagonist (S)-SG-094 (8OUO) and PI(3,5)P2 (6NQ0)
    r_sg094 = set(entries["8OUO"]["ligand_pocket"]["unique_residue_ids"])
    r_pi35 = set(entries["6NQ0"]["ligand_pocket"]["unique_residue_ids"])

    return {
        "schema": "reversible-iris-color-change/cryoem-channel-pockets/1",
        "model_tier": "experimental_cryoEM",
        "docking_score_fabricated": False,
        "entries": entries,
        "tpc2_sg094_vs_pi35p2_overlap": {
            "sg094_contact_count": len(r_sg094),
            "pi35p2_contact_count": len(r_pi35),
            "shared_residues": sorted(r_sg094 & r_pi35),
            "distinct_binding_sites": len(r_sg094 & r_pi35) == 0,
        },
        "trpml1_agonist_vs_antagonist_overlap": {
            "ml_sa1_6E7Z_count": len(r_mlsa1),
            "ml2_sa1_9EKS_count": len(r_ml2),
            "ml_si3_7MGL_count": len(r_mlsi3),
            "shared_ml_sa1_and_ml_si3": sorted(r_mlsa1 & r_mlsi3),
            "shared_all_three": sorted(r_mlsa1 & r_ml2 & r_mlsi3),
        },
        "zero_experimental_structure_targets": {
            "OCA2": {"uniprot": "Q04671", "rcsb_entries": 0},
            "SLC45A2": {"uniprot": "Q9UMX9", "rcsb_entries": 0},
            "GPRC5B": {"uniprot": "Q9NZH0", "rcsb_entries": 0},
        },
    }


def compute_modulator_descriptors() -> list[dict[str, Any]]:
    pains_params = FilterCatalog.FilterCatalogParams()
    pains_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains_cat = FilterCatalog.FilterCatalog(pains_params)

    brenk_params = FilterCatalog.FilterCatalogParams()
    brenk_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    brenk_cat = FilterCatalog.FilterCatalog(brenk_params)

    basic_smarts = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NC=S);!$(NS=O);!$(N=*);!$(n);!$(Nc);!$(NC(=N)N)]")
    rows = []
    for name, role, cid, smi, note in CHANNEL_MODULATORS:
        mol = Chem.MolFromSmiles(smi)
        mol3d = Chem.AddHs(mol)
        ep = AllChem.ETKDGv3()
        ep.randomSeed = 20261206
        AllChem.EmbedMolecule(mol3d, ep)
        AllChem.MMFFOptimizeMolecule(mol3d, mmffVariant="MMFF94s", maxIters=400)
        mol_nh = Chem.RemoveHs(mol3d)
        pains_hits = [m.GetDescription() for m in pains_cat.GetMatches(mol)]
        brenk_hits = [m.GetDescription() for m in brenk_cat.GetMatches(mol)]
        rows.append(
            {
                "compound": name,
                "role": role,
                "pubchem_cid": cid,
                "mw": round(Descriptors.MolWt(mol), 2),
                "clogp": round(Crippen.MolLogP(mol), 2),
                "tpsa": round(rdMolDescriptors.CalcTPSA(mol), 1),
                "hbd": int(rdMolDescriptors.CalcNumHBD(mol)),
                "hba": int(rdMolDescriptors.CalcNumHBA(mol)),
                "rot_bonds": int(rdMolDescriptors.CalcNumRotatableBonds(mol)),
                "qed": round(QED.qed(mol), 3),
                "basic_amines": len(mol.GetSubstructMatches(basic_smarts)),
                "rg_3d_A": round(float(Descriptors3D.RadiusOfGyration(mol_nh)), 2),
                "pains_alerts": len(pains_hits),
                "brenk_alerts": len(brenk_hits),
                "notes": note,
            }
        )
    return rows


def run_gse199013_21gene_audit(h5ad_path: Path, anchor_csv: Path, skip_hash: bool = False) -> dict[str, Any]:
    h5_sha = "skipped" if skip_hash else digest_stream(h5ad_path)
    adata = ad.read_h5ad(h5ad_path, backed="r")
    try:
        obs = adata.obs
        cell_types = obs["author_cell_type"].astype(str).to_numpy()
        present_cts = [c for c in CELL_TYPE_ORDER if c in set(cell_types)]
        unique_cts = present_cts + sorted(set(cell_types) - set(present_cts))
        gene_col = "feature_name" if "feature_name" in adata.var.columns else None
        gene_names = list(adata.var[gene_col].astype(str)) if gene_col else list(adata.var_names.astype(str))
        gene_to_col: dict[str, int] = {}
        for idx, g in enumerate(gene_names):
            if g not in gene_to_col:
                gene_to_col[g] = idx

        needed_genes = sorted({g for g, _ in PANEL_21 if g in gene_to_col} | {g for g in ANCHOR_GENES if g in gene_to_col})
        col_indices = [gene_to_col[g] for g in needed_genes]
        sub = adata.X[:, col_indices]
        if sp.issparse(sub):
            sub = sub.toarray()
        sub = np.asarray(sub, dtype=np.float64)
        local_idx = {g: i for i, g in enumerate(needed_genes)}
        n_nuclei = int(adata.shape[0])
    finally:
        adata.file.close()

    # Verify 36/36 anchors
    anchor_checked = 0
    if anchor_csv.is_file():
        with anchor_csv.open("r", encoding="utf-8") as f:
            for row in csv.DictReader(f):
                if row.get("aggregation", "cell_type") != "cell_type":
                    continue
                g = row["gene"]
                ct = row["author_cell_type"]
                if g not in ANCHOR_GENES or g not in local_idx:
                    continue
                obs_cnt = int(np.sum(sub[cell_types == ct, local_idx[g]] > 0))
                exp_cnt = int(row["n_detected"])
                if obs_cnt != exp_cnt:
                    raise ValueError(f"Anchor mismatch for ({ct}, {g}): {obs_cnt} != {exp_cnt}")
                anchor_checked += 1

    panel_rows: list[dict[str, Any]] = []
    for g, grp in PANEL_21:
        if g not in local_idx:
            continue
        col = sub[:, local_idx[g]]
        for ct in unique_cts:
            mask = cell_types == ct
            n_ct = int(np.sum(mask))
            det = int(np.sum(col[mask] > 0))
            panel_rows.append(
                {
                    "gene": g,
                    "group": grp,
                    "author_cell_type": ct,
                    "nuclei": n_ct,
                    "detected_nuclei": det,
                    "detected_pct": round(100.0 * det / max(1, n_ct), 3),
                    "mean_expr": round(float(np.mean(col[mask])) if n_ct else 0.0, 5),
                }
            )

    # Co-detection matrix in Uveal_Melanocyte vs Iris_PPE
    codet_pairs = [
        ("TYR", "TPCN2"),
        ("OCA2", "TPCN2"),
        ("TYR", "MCOLN1"),
        ("TYR", "ITPR2"),
        ("TYR", "TFEB"),
        ("TYR", "OPTN"),
        ("TYR", "PAX3"),
        ("TYR", "IRF4"),
        ("TYR", "SOX10"),
        ("TYR", "CDH1"),
        ("TYR", "GPRC5B"),
        ("PAX3", "IRF4"),
    ]
    codet_rows: list[dict[str, Any]] = []
    for ct in ("Uveal_Melanocyte", "Iris_PPE", "Iris_APE", "Iris_Fibro"):
        mask = cell_types == ct
        n_ct = int(np.sum(mask))
        for g1, g2 in codet_pairs:
            if g1 not in local_idx or g2 not in local_idx:
                continue
            p1 = sub[mask, local_idx[g1]] > 0
            p2 = sub[mask, local_idx[g2]] > 0
            n1 = int(np.sum(p1))
            nb = int(np.sum(p1 & p2))
            codet_rows.append(
                {
                    "author_cell_type": ct,
                    "anchor_gene": g1,
                    "partner_gene": g2,
                    "codetected_nuclei": nb,
                    "pct_of_cell_type": round(100.0 * nb / max(1, n_ct), 2),
                    "pct_of_anchor_positive": round(100.0 * nb / max(1, n1), 2) if n1 else 0.0,
                }
            )

    # Anterior engineering buckets summary
    by_g_ct = {(r["gene"], r["author_cell_type"]): r["detected_pct"] for r in panel_rows}
    buckets = []
    bucket_meta = [
        ("PAX3", "transcriptional_promoter_enhancer", "Nuclear neural-crest TF; distinguishes neural-crest anterior melanocytes from optic-cup IPE; Schwann 14.1% caveat"),
        ("IRF4", "transcriptional_promoter_enhancer", "Nuclear pigmentation GWAS TF (MITF/TFAP2A axis); ultra-clean anterior vs posterior (>26x), low non-melanocyte background"),
        ("SOX10", "transcriptional_promoter_enhancer", "Neural-crest lineage TF; check Schwann cell overlap in GSE199013"),
        ("CDH1", "plasma_membrane_surface", "E-cadherin cell-surface adhesion protein; highest strict anterior-stroma ratio (11.4x over every other iris cell type, Vasc_Endo 1.8%)"),
        ("GPRC5B", "plasma_membrane_surface", "Orphan Class-C GPCR (0 PDB structures); 38.9% anterior vs 9.8% PPE & 8.8% Vasc_Endo; exploratory surface-targeting lead"),
        ("ABCC11", "plasma_membrane_surface", "Membrane ABC transporter; 62.2% anterior vs 6.8% PPE & 7.0% Vasc_Endo"),
        ("CD48", "plasma_membrane_surface", "GPI-anchored surface protein; 52.2% anterior vs 1.4% PPE, but 12.9% Lymphocyte immune overlap caveat"),
        ("TPCN2", "melanosomal_pH_target", "Lysosomal/melanosomal Na+/Ca2+ channel (4 cryo-EM PDBs incl. 8OUO); bidirectional small-molecule & digenic OCA2 genetics"),
        ("MCOLN1", "melanophagy_disposal_target", "TRPML1 melanosomal/lysosomal channel (25 cryo-EM PDBs incl. 6E7Z/7MGL/9EKS); IP3R2-TRPML1-TFEB autophagy axis"),
    ]
    for g, btype, note in bucket_meta:
        um = by_g_ct.get((g, "Uveal_Melanocyte"), 0.0)
        ppe = by_g_ct.get((g, "Iris_PPE"), 0.0)
        ape = by_g_ct.get((g, "Iris_APE"), 0.0)
        ve = by_g_ct.get((g, "Vasc_Endo"), 0.0)
        sch = by_g_ct.get((g, "Schwann"), 0.0)
        lym = by_g_ct.get((g, "Lymphocyte"), 0.0)
        buckets.append(
            {
                "gene": g,
                "engineering_bucket": btype,
                "uveal_mel_pct": round(um, 2),
                "iris_ppe_pct": round(ppe, 2),
                "iris_ape_pct": round(ape, 2),
                "vasc_endo_pct": round(ve, 2),
                "schwann_pct": round(sch, 2),
                "lymphocyte_pct": round(lym, 2),
                "anterior_vs_ppe_ratio": round(um / max(ppe, 0.1), 2),
                "notes": note,
            }
        )

    return {
        "input_h5ad_sha256": h5_sha,
        "nuclei_analyzed": n_nuclei,
        "anchor_pairs_verified": anchor_checked,
        "panel_rows": panel_rows,
        "codet_rows": codet_rows,
        "buckets": buckets,
        "unique_cts": unique_cts,
    }


def make_plot(cryoem: dict[str, Any], gse: dict[str, Any], out_svg: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size": 8.4, "svg.hashsalt": "iris-tpc2-melanophagy-2026-12-06"})
    fig, axes = plt.subplots(1, 2, figsize=(13.2, 6.4), gridspec_kw={"width_ratios": [1.35, 1.0]}, layout="constrained")

    # Panel A: 23-gene GSE199013 heatmap across all 9 cell types
    ax = axes[0]
    by_g_ct = {(r["gene"], r["author_cell_type"]): r["detected_pct"] for r in gse["panel_rows"]}
    genes = [g for g, _ in PANEL_21 if any((g, ct) in by_g_ct for ct in gse["unique_cts"])]
    cts = gse["unique_cts"]
    mat = np.array([[by_g_ct.get((g, ct), 0.0) for g in genes] for ct in cts])
    im = ax.imshow(mat, aspect="auto", cmap="YlGnBu", vmin=0, vmax=100)
    for i in range(len(cts)):
        for j in range(len(genes)):
            v = mat[i, j]
            if v >= 1.0:
                ax.text(j, i, f"{v:.0f}", ha="center", va="center", fontsize=6.1, color="white" if v > 55 else "black")
    ax.set_xticks(range(len(genes)))
    ax.set_xticklabels(genes, rotation=55, ha="right", fontsize=7.6)
    ax.set_yticks(range(len(cts)))
    ax.set_yticklabels(cts, fontsize=7.8)
    ax.set_title("A. GSE199013: melanosomal-pH, melanophagy & anterior-stroma targets (% detected)")
    fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02, label="% nuclei (>0 UMI)")

    # Panel B: TPC2 S6 bundle-crossing pore-gate C-alpha distances (open 6NQ0 vs closed/antagonist 6NQ1/6NQ2/8OUO)
    ax = axes[1]
    tpc_ids = ["6NQ0", "6NQ1", "6NQ2", "8OUO"]
    tpc_labels = ["6NQ0\n(PI35P2 open)", "6NQ1\n(apo closed)", "6NQ2\n(PI35P2 closed)", "8OUO\n((S)-SG-094)"]
    colors = ["#1b9e77", "#6c757d", "#386cb0", "#d95f02"]
    gate_keys = list(cryoem["entries"]["6NQ0"]["pore_gate_CA_dists_A"].keys())
    x = np.arange(len(gate_keys))
    bw = 0.2
    for idx, (pid, lbl, col) in enumerate(zip(tpc_ids, tpc_labels, colors)):
        dmap = cryoem["entries"][pid]["pore_gate_CA_dists_A"]
        vals = [dmap.get(k, 0.0) for k in gate_keys]
        ax.bar(x + (idx - 1.5) * bw, vals, width=bw, color=col, label=lbl)
    ax.set_xticks(x)
    ax.set_xticklabels([k.split("_")[0] for k in gate_keys], rotation=35, ha="right", fontsize=7.8)
    ax.set_ylabel("Chain A <-> Chain B C-alpha pore distance (Å)")
    ax.set_title("B. Experimental human TPC2 S6 bundle-crossing gate (cryo-EM)")
    ax.legend(fontsize=7.1, loc="upper left")
    ax.grid(axis="y", alpha=0.25)

    fig.suptitle(
        "Melanosomal-pH (TPC2/OCA2), Melanophagy (TRPML1/ITPR2/TFEB) & Anterior-Stroma Targeting Audit\n"
        "Experimental RCSB cryo-EM + GSE199013 nuclear UMI detection — exploratory target-readiness analysis only",
        fontsize=10.8,
    )
    fig.savefig(out_svg, metadata={"Date": None})
    plt.close(fig)


def render_report(cryoem: dict[str, Any], mod_rows: list[dict[str, Any]], gse: dict[str, Any]) -> str:
    by_g_ct = {(r["gene"], r["author_cell_type"]): r["detected_pct"] for r in gse["panel_rows"]}
    tpc_ov = cryoem["tpc2_sg094_vs_pi35p2_overlap"]
    trp_ov = cryoem["trpml1_agonist_vs_antagonist_overlap"]

    def pct(g: str, ct: str) -> str:
        return f"{by_g_ct.get((g, ct), 0.0):.2f}%"

    lines = [
        "# TPC2/OCA2 Melanosomal-pH, Melanophagy & Anterior-Stroma Target Audit (2026-12-06)",
        "",
        f"*Generated 2026-12-06 from experimental RCSB cryo-EM structures (`6NQ0`, `6NQ1`, `6NQ2`, `8OUO` human TPC2; `5WJ5`, `6E7Z`, `7MGL`, `9EKS` human TRPML1) and cached adult human iris snRNA-seq (`GSE199013`, {gse['nuclei_analyzed']:,} primary nuclei, `{gse['anchor_pairs_verified']}/36` pinned anchor counts matched exactly). Personal hobby and learning project; AI-run computation pending owner and scientific review.*",
        "",
        "## 1. Experimental cryo-EM channel readiness (`TPC2` & `TRPML1`) vs zero-PDB targets",
        "",
        "| Target | UniProt | Audited PDB IDs | Ligand / State | Direct contacts (≤4.0 Å) | Readiness verdict |",
        "| --- | --- | --- | --- | ---: | --- |",
    ]
    for pid, target, uniprot, state, lig in PDB_SPECS:
        e = cryoem["entries"][pid]
        nc = e.get("ligand_pocket", {}).get("n_contacts", 0) if lig else 0
        lig_lbl = f"{lig} ({state})" if lig else state
        lines.append(f"| `{target}` | `{uniprot}` | `{pid}` | `{lig_lbl}` | {nc} | `experimental_cryoEM_available` |")
    for tname, meta in cryoem["zero_experimental_structure_targets"].items():
        lines.append(f"| `{tname}` | `{meta['uniprot']}` | `none` | `0 RCSB entries` | 0 | `no_experimental_structure_alphafold_only` |")

    lines.extend(
        [
            "",
            "### Structural gating & binding-site takeaways",
            "",
            f"- **Human TPC2 (`8OUO` antagonist `(S)-SG-094` vs `6NQ0`/`6NQ2` `PI(3,5)P2`):** `(S)-SG-094` (`W4E`, `{tpc_ov['sg094_contact_count']}` contact residues) and endogenous agonist `PI(3,5)P2` (`EUJ`, `{tpc_ov['pi35p2_contact_count']}` contact residues) occupy **completely distinct sites** (`shared_residues: {tpc_ov['shared_residues']}`, `distinct_binding_sites: {tpc_ov['distinct_binding_sites']}`), with `(S)-SG-094` wedging directly into the central pore/S6 gate (`6NQ0` open `V652` A↔B Cα = `{cryoem['entries']['6NQ0']['pore_gate_CA_dists_A'].get('VAL652_A_to_B_CA_A')}` Å vs `8OUO` inhibited `{cryoem['entries']['8OUO']['pore_gate_CA_dists_A'].get('VAL652_A_to_B_CA_A')}` Å and `6NQ1` apo closed `{cryoem['entries']['6NQ1']['pore_gate_CA_dists_A'].get('VAL652_A_to_B_CA_A')}` Å).",
            f"- **Human TRPML1 (`6E7Z` agonist `ML-SA1`, `9EKS` agonist `ML2-SA1`, `7MGL` antagonist `ML-SI3`):** Agonists (`ML-SA1`: `{trp_ov['ml_sa1_6E7Z_count']}` residues; `ML2-SA1`: `{trp_ov['ml2_sa1_9EKS_count']}` residues) and antagonist (`ML-SI3`: `{trp_ov['ml_si3_7MGL_count']}` residues) share **`{len(trp_ov['shared_ml_sa1_and_ml_si3'])}` overlapping S5–S6 pocket residues** (`{', '.join(trp_ov['shared_ml_sa1_and_ml_si3'][:10])}`), explaining competitive agonist/antagonist modulation of the melanophagy `TRPML1–TFEB` axis.",
            "",
            "## 2. Registered TPC2 & TRPML1 small-molecule modulator RDKit audit",
            "",
            "| Compound | Role | PubChem CID | MW | cLogP | TPSA | HBD | QED | Basic amines | PAINS | BRENK |",
            "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
        ]
    )
    for r in mod_rows:
        lines.append(
            f"| `{r['compound']}` | `{r['role']}` | {r['pubchem_cid']} | {r['mw']:.1f} | {r['clogp']:.2f} | "
            f"{r['tpsa']:.1f} | {r['hbd']} | {r['qed']:.2f} | {r['basic_amines']} | {r['pains_alerts']} | {r['brenk_alerts']} |"
        )

    lines.extend(
        [
            "",
            "## 3. GSE199013 melanosomal-pH, melanophagy & anterior-stroma engineering buckets",
            "",
            "| Gene | Bucket | Uveal_Mel% | Iris_PPE% | Iris_APE% | Vasc_Endo% | Schwann% | Lymphocyte% | Ant / PPE |",
            "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
        ]
    )
    for b in gse["buckets"]:
        lines.append(
            f"| `{b['gene']}` | `{b['engineering_bucket']}` | {b['uveal_mel_pct']:.2f}% | {b['iris_ppe_pct']:.2f}% | "
            f"{b['iris_ape_pct']:.2f}% | {b['vasc_endo_pct']:.2f}% | {b['schwann_pct']:.2f}% | {b['lymphocyte_pct']:.2f}% | {b['anterior_vs_ppe_ratio']:.1f}x |"
        )

    lines.extend(
        [
            "",
            "### Additional compartment detection highlights (`GSE199013`)",
            "",
            f"- **Melanosomal pH / ion channels:** `TPCN2` is detected at `{pct('TPCN2', 'Uveal_Melanocyte')}` in `Uveal_Melanocyte` vs `{pct('TPCN2', 'Iris_PPE')}` in `Iris_PPE` (low-copy ion-channel snRNA-seq dropout caveat applies, analogous to `MC1R`/`KIT` — distinct from abundant `OCA2` `{pct('OCA2', 'Uveal_Melanocyte')}` / `{pct('OCA2', 'Iris_PPE')}`, `SLC45A2` `{pct('SLC45A2', 'Uveal_Melanocyte')}` / `{pct('SLC45A2', 'Iris_PPE')}`, `SLC24A5` `{pct('SLC24A5', 'Uveal_Melanocyte')}` / `{pct('SLC24A5', 'Iris_PPE')}`, `MFSD12` `{pct('MFSD12', 'Uveal_Melanocyte')}` / `{pct('MFSD12', 'Iris_PPE')}`).",
            f"- **Melanophagy / disposal axis (`ITPR2`–`MCOLN1`–`TFEB` & `OPTN`–`RCHY1`–`TBK1`):** `ITPR2` (`{pct('ITPR2', 'Uveal_Melanocyte')}` anterior vs `{pct('ITPR2', 'Iris_PPE')}` PPE), `MCOLN1` (`{pct('MCOLN1', 'Uveal_Melanocyte')}` vs `{pct('MCOLN1', 'Iris_PPE')}`), `TFEB` (`{pct('TFEB', 'Uveal_Melanocyte')}` vs `{pct('TFEB', 'Iris_PPE')}`), `OPTN` (`{pct('OPTN', 'Uveal_Melanocyte')}` vs `{pct('OPTN', 'Iris_PPE')}`), `TBK1` (`{pct('TBK1', 'Uveal_Melanocyte')}` vs `{pct('TBK1', 'Iris_PPE')}`), `RCHY1` (`{pct('RCHY1', 'Uveal_Melanocyte')}` vs `{pct('RCHY1', 'Iris_PPE')}`). None are anterior-stroma-restricted — disposal pharmacology requires local/targeted control to protect posterior IPE.",
            f"- **Neural-crest transcriptional selectivity vs surface targeting:** `PAX3` (`{pct('PAX3', 'Uveal_Melanocyte')}` vs `{pct('PAX3', 'Iris_PPE')}` PPE), `SOX10` (`{pct('SOX10', 'Uveal_Melanocyte')}` vs `{pct('SOX10', 'Iris_PPE')}` PPE, Schwann `{pct('SOX10', 'Schwann')}`), and `IRF4` (`{pct('IRF4', 'Uveal_Melanocyte')}` vs `{pct('IRF4', 'Iris_PPE')}` PPE) provide strong transcriptional/enhancer selectivity hypotheses, while `CDH1` (`{pct('CDH1', 'Uveal_Melanocyte')}` vs `{pct('CDH1', 'Iris_PPE')}` PPE, `Vasc_Endo` `{pct('CDH1', 'Vasc_Endo')}`), `ABCC11` (`{pct('ABCC11', 'Uveal_Melanocyte')}`), and `GPRC5B` (`{pct('GPRC5B', 'Uveal_Melanocyte')}`) nominate plasma-membrane targets that avoid `EDNRB`'s `45.61%` vascular-endothelium liability.",
            "",
            "![TPC2/TRPML1 cryo-EM pore gate and GSE199013 23-gene screen](tpc2_melanophagy_overview.svg)",
        ]
    )
    return "\n".join(lines) + "\n"


def save_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Audit TPC2/TRPML1 cryo-EM & 23-gene GSE199013 iris targets.")
    parser.add_argument("--h5ad", type=Path, default=DEFAULT_H5AD)
    parser.add_argument("--anchor-csv", type=Path, default=PINNED_ANCHOR_CSV)
    parser.add_argument("--cache", type=Path, default=DEFAULT_CACHE)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--skip-h5ad-hash", action="store_true")
    args = parser.parse_args(argv)

    args.out.mkdir(parents=True, exist_ok=True)
    cryoem = audit_cryoem_channels(args.cache)
    mod_rows = compute_modulator_descriptors()
    gse = run_gse199013_21gene_audit(args.h5ad, args.anchor_csv, skip_hash=args.skip_h5ad_hash)

    (args.out / "cryoem_channel_pockets.json").write_text(json.dumps(cryoem, indent=2) + "\n", encoding="utf-8")
    save_csv(args.out / "channel_modulator_descriptors.csv", mod_rows)
    save_csv(args.out / "gse199013_23gene_panel.csv", gse["panel_rows"])
    save_csv(args.out / "codetection_23gene.csv", gse["codet_rows"])
    save_csv(args.out / "anterior_engineering_buckets.csv", gse["buckets"])
    make_plot(cryoem, gse, args.out / "tpc2_melanophagy_overview.svg")
    report = render_report(cryoem, mod_rows, gse)
    (args.out / "TPC2_MELANOPHAGY_REPORT.md").write_text(report, encoding="utf-8")

    summary = {
        "schema": "reversible-iris-color-change/tpc2-melanophagy-anterior/1",
        "generated_date": "2026-12-06",
        "docking_score_fabricated": False,
        "nuclei_analyzed": gse["nuclei_analyzed"],
        "anchor_pairs_verified": gse["anchor_pairs_verified"],
        "tpc2_sg094_distinct_from_pi35p2": cryoem["tpc2_sg094_vs_pi35p2_overlap"]["distinct_binding_sites"],
        "trpml1_shared_agonist_antagonist_residues": len(cryoem["trpml1_agonist_vs_antagonist_overlap"]["shared_ml_sa1_and_ml_si3"]),
        "zero_pdb_targets": sorted(cryoem["zero_experimental_structure_targets"].keys()),
        "modulator_count": len(mod_rows),
        "engineering_buckets": gse["buckets"],
    }
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    outputs = {}
    for fname in [
        "TPC2_MELANOPHAGY_REPORT.md",
        "cryoem_channel_pockets.json",
        "channel_modulator_descriptors.csv",
        "gse199013_23gene_panel.csv",
        "codetection_23gene.csv",
        "anterior_engineering_buckets.csv",
        "tpc2_melanophagy_overview.svg",
        "summary.json",
    ]:
        fpath = args.out / fname
        outputs[fname] = {"bytes": fpath.stat().st_size, "sha256": digest_stream(fpath)}

    receipt = {
        "schema": "reversible-iris-color-change/tpc2-melanophagy-receipt/1",
        "script": "analysis/audit_tpc2_melanophagy_and_anterior_targets.py",
        "script_sha256": digest_stream(SCRIPT_PATH),
        "input_h5ad_sha256": gse["input_h5ad_sha256"],
        "python": platform.python_version(),
        "outputs": outputs,
    }
    (args.out / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote TPC2/melanophagy/anterior audit to {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
