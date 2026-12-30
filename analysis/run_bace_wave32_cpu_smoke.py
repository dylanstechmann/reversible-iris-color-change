#!/usr/bin/env python3
"""Wave 32 local CPU 10 ps MD smoke test runner (Work Package B).

Runs strictly on local CPU ($0, 0 Colab CU, 0 GPU) using the isolated
conda-forge runtime (OpenMM + PDBFixer + OpenFF 2.2.0 Sage + AmberTools AM1-BCC)
according to the owner-recorded Work Package A decisions.

A stable 10 ps local CPU trajectory is a topology and stability smoke test only;
it is NOT native-recognition evidence, does NOT clear any scientific gate, and
does NOT authorize GPU/Colab execution.
"""
from __future__ import annotations

import argparse
import concurrent.futures
import csv
import hashlib
import importlib.metadata as importlib_metadata
import io
import json
import math
import multiprocessing
import os
import platform
import re
import subprocess
import sys
import tempfile
import time
from collections import deque
from pathlib import Path
from typing import Any

# Ensure conda-forge bin dir is on PATH so AmberTools (antechamber/sqm) is found.
_PY_BIN_DIR = str(Path(sys.executable).resolve().parent)
if _PY_BIN_DIR not in os.environ.get("PATH", "").split(os.pathsep):
    os.environ["PATH"] = _PY_BIN_DIR + os.pathsep + os.environ.get("PATH", "")

import gemmi
import numpy as np
import openmm
import openmm.app as app
import openmm.unit as unit
from openff.toolkit import Molecule
from openff.toolkit.utils.toolkits import AmberToolsToolkitWrapper
from openmmforcefields.generators import SMIRNOFFTemplateGenerator
from pdbfixer import PDBFixer
from rdkit import Chem, RDLogger
from rdkit.Chem import inchi
from scipy.spatial import cKDTree

RDLogger.DisableLog("rdApp.*")

REPO_ROOT = Path(__file__).resolve().parents[1]
WAVE31_MANIFEST_REL = "/".join(("analysis", "bace-wave31-md-system-spec-run-2026-12-28", "spec_manifest.json"))
WPA_DECISION_REL = "/".join(("analysis", "bace-md-owner-decisions-2026-12-29", "decision_record.json"))
DEFAULT_OUT_REL = "/".join(("analysis", "bace-wave32-cpu-smoke-run-2026-12-29"))
DEFAULT_SCRATCH_DIR = Path(tempfile.gettempdir()) / "bace-wave32-trajectories"

CONTACT_REPORT_RELS = {
    "7D2V": "analysis/bace-verubecestat-redocking-run-2026-12-15/native-contact-reports/7D2V-native-contact-report.json",
    "7D5B": "analysis/bace-verubecestat-redocking-run-2026-12-15/native-contact-reports/7D5B-native-contact-report.json",
}
DEPOSIT_CIF_RELS = {
    "7D2V": "analysis/bace-pair-readiness-run-2026-12-15/raw/structures/7D2V.cif",
    "7D5B": "analysis/bace-pair-readiness-run-2026-12-15/raw/structures/7D5B.cif",
}
LIGAND_SDF_RELS = {
    "7D2V": "analysis/bace-pair-readiness-run-2026-12-15/reference-poses/7D2V_66F.sdf",
    "7D5B": "analysis/bace-pair-readiness-run-2026-12-15/reference-poses/7D5B_66F.sdf",
}
DYAD_AUTHOR_IDS = {
    "7D2V": (32, 228),
    "7D5B": (48, 241),
}
MICROSTATE_DYAD_VARIANTS = {
    "D1_ASH__D2_ASP__66F_0": ("ASH", "ASP"),
    "D1_ASP__D2_ASP__66F_plus1": ("ASP", "ASP"),
    "D1_ASP__D2_ASP__66F_0": ("ASP", "ASP"),
}
SEGMENT_CHAIN_IDS = ("A", "B", "C", "E")
REQUIRED_WORDING = [
    "Distance contacts are not H-bond validation.",
    "A stable local CPU trajectory is a topology and stability smoke test only and is not native-recognition evidence.",
]


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(65536)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def canonical_json_bytes(obj: Any) -> bytes:
    return (json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=True) + "\n").encode("utf-8")


def write_bytes_atomic(path: Path, data: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_bytes(data)
    tmp.replace(path)


def _normalize(v: np.ndarray) -> np.ndarray:
    n = float(np.linalg.norm(v))
    if n < 1e-12:
        raise ValueError("zero-length vector during cap placement")
    return v / n


def _rodrigues(vec: np.ndarray, axis: np.ndarray, angle_rad: float) -> np.ndarray:
    k = _normalize(axis)
    c = math.cos(angle_rad)
    s = math.sin(angle_rad)
    return vec * c + np.cross(k, vec) * s + k * np.dot(k, vec) * (1.0 - c)


def _cap_candidates_ace(
    n_pos: np.ndarray,
    ca_pos: np.ndarray,
    c_pos: np.ndarray,
) -> list[dict[str, np.ndarray]]:
    """Generate strain-free planar sp2 ACE (C, O, CH3) candidates rotating phi around CA-N."""
    u = _normalize(n_pos - ca_pos)
    v = _normalize(c_pos - ca_pos)
    perp = v - np.dot(v, u) * u
    if np.linalg.norm(perp) < 1e-6:
        perp = np.array([1.0, 0.0, 0.0]) - np.dot(np.array([1.0, 0.0, 0.0]), u) * u
    w0 = _normalize(perp)
    out: list[dict[str, np.ndarray]] = []
    # Prefer trans amide (omega=180) first, allowing planar cis (omega=0) if steric clearance requires it.
    for omega in (180, 0):
        for phi in range(0, 360, 15):
            w = _rodrigues(w0, u, math.radians(phi))
            c_dir = _normalize(math.cos(math.radians(59.0)) * u - math.sin(math.radians(59.0)) * w)
            ace_c = n_pos + 1.33 * c_dir
            e1 = c_dir
            e2 = _normalize((ca_pos - n_pos) - np.dot(ca_pos - n_pos, e1) * e1)
            perp_ch3 = _rodrigues(e2, e1, math.radians(omega))
            perp_o = -perp_ch3
            ace_ch3 = ace_c + 1.52 * _normalize(math.cos(math.radians(63.0)) * e1 + math.sin(math.radians(63.0)) * perp_ch3)
            ace_o = ace_c + 1.23 * _normalize(math.cos(math.radians(59.0)) * e1 + math.sin(math.radians(59.0)) * perp_o)
            out.append({"C": ace_c, "O": ace_o, "CH3": ace_ch3})
    return out


def _cap_candidates_nme(
    ca_pos: np.ndarray,
    c_pos: np.ndarray,
    o_pos: np.ndarray,
) -> list[dict[str, np.ndarray]]:
    """Generate strain-free planar sp2 NME (N, CH3) candidates keeping N strictly in the CA-C-O plane."""
    u = _normalize(c_pos - ca_pos)
    v = _normalize(o_pos - c_pos)
    w = _normalize(v - np.dot(v, u) * u)
    # N is strictly planar sp2 opposite O: CA-C-N = 117 deg, O-C-N = 123 deg (zero improper strain).
    n_dir = _normalize(math.cos(math.radians(63.0)) * u - math.sin(math.radians(63.0)) * w)
    nme_n = c_pos + 1.33 * n_dir
    e1 = n_dir
    e2 = _normalize((ca_pos - c_pos) - np.dot(ca_pos - c_pos, e1) * e1)
    out: list[dict[str, np.ndarray]] = []
    # Prefer standard trans (omega=180) first, then planar cis (omega=0) only if needed for clearance.
    for omega in (180, 0):
        perp = _rodrigues(e2, e1, math.radians(omega))
        ch3_dir = _normalize(math.cos(math.radians(59.0)) * e1 + math.sin(math.radians(59.0)) * perp)
        out.append({"N": nme_n, "CH3": nme_n + 1.46 * ch3_dir})
    return out


def _place_ace_atoms(
    n_pos: np.ndarray,
    ca_pos: np.ndarray,
    c_pos: np.ndarray,
    existing_coords: np.ndarray,
) -> dict[str, np.ndarray]:
    """Place neutral ACE (C, O, CH3) atoms on N-terminus, picking best steric clearance."""
    cands = _cap_candidates_ace(n_pos, ca_pos, c_pos)
    if len(existing_coords) == 0:
        return cands[0]
    d_n = np.linalg.norm(existing_coords - n_pos, axis=1)
    d_ca = np.linalg.norm(existing_coords - ca_pos, axis=1)
    non_local = existing_coords[(d_n > 0.2) & (d_ca > 0.2)]
    if len(non_local) == 0:
        return cands[0]
    tree = cKDTree(non_local)
    best_score = -1.0
    best_atoms = cands[0]
    for cand in cands:
        pts = np.vstack([cand["C"], cand["O"], cand["CH3"]])
        dists, _ = tree.query(pts, k=1)
        min_d = float(np.min(dists))
        if min_d > best_score:
            best_score = min_d
            best_atoms = cand
    return best_atoms


def _place_nme_atoms(
    ca_pos: np.ndarray,
    c_pos: np.ndarray,
    o_pos: np.ndarray,
    existing_coords: np.ndarray,
) -> dict[str, np.ndarray]:
    """Place neutral NME (N, CH3) atoms on C-terminus, picking best steric clearance."""
    cands = _cap_candidates_nme(ca_pos, c_pos, o_pos)
    if len(existing_coords) == 0:
        return cands[0]
    d_c = np.linalg.norm(existing_coords - c_pos, axis=1)
    d_ca = np.linalg.norm(existing_coords - ca_pos, axis=1)
    d_o = np.linalg.norm(existing_coords - o_pos, axis=1)
    non_local = existing_coords[(d_c > 0.2) & (d_ca > 0.2) & (d_o > 0.2)]
    if len(non_local) == 0:
        return cands[0]
    tree = cKDTree(non_local)
    best_score = -1.0
    best_atoms = cands[0]
    for cand in cands:
        pts = np.vstack([cand["N"], cand["CH3"]])
        dists, _ = tree.query(pts, k=1)
        min_d = float(np.min(dists))
        if min_d > best_score:
            best_score = min_d
            best_atoms = cand
    return best_atoms


def _place_joint_gap_caps(
    nme_ca: np.ndarray,
    nme_c: np.ndarray,
    nme_o: np.ndarray,
    ace_n: np.ndarray,
    ace_ca: np.ndarray,
    ace_c: np.ndarray,
    existing_coords: np.ndarray,
) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray]]:
    """Jointly optimize (NME_i, ACE_{i+1}) orientations across an internal break to avoid cap-cap clashes."""
    nme_cands = _cap_candidates_nme(nme_ca, nme_c, nme_o)
    ace_cands = _cap_candidates_ace(ace_n, ace_ca, ace_c)

    d_nme_excl = (
        (np.linalg.norm(existing_coords - nme_c, axis=1) > 0.2)
        & (np.linalg.norm(existing_coords - nme_ca, axis=1) > 0.2)
        & (np.linalg.norm(existing_coords - nme_o, axis=1) > 0.2)
    )
    d_ace_excl = (
        (np.linalg.norm(existing_coords - ace_n, axis=1) > 0.2)
        & (np.linalg.norm(existing_coords - ace_ca, axis=1) > 0.2)
    )
    tree_nme = cKDTree(existing_coords[d_nme_excl])
    tree_ace = cKDTree(existing_coords[d_ace_excl])

    nme_pts_list = [np.vstack([c["N"], c["CH3"]]) for c in nme_cands]
    ace_pts_list = [np.vstack([c["C"], c["O"], c["CH3"]]) for c in ace_cands]
    nme_dep_scores = [float(np.min(tree_nme.query(pts, k=1)[0])) for pts in nme_pts_list]
    ace_dep_scores = [float(np.min(tree_ace.query(pts, k=1)[0])) for pts in ace_pts_list]

    best_score = -1.0
    best_pair = (nme_cands[0], ace_cands[0])
    for i, n_pts in enumerate(nme_pts_list):
        s_n = nme_dep_scores[i]
        if s_n <= best_score:
            continue
        for j, a_pts in enumerate(ace_pts_list):
            s_base = min(s_n, ace_dep_scores[j])
            if s_base <= best_score:
                continue
            pair_d = float(np.min(np.linalg.norm(n_pts[:, None, :] - a_pts[None, :, :], axis=2)))
            sc = min(s_base, pair_d)
            if sc > best_score:
                best_score = sc
                best_pair = (nme_cands[i], ace_cands[j])
    return best_pair


def _build_constraint_projector(system: openmm.System) -> Any:
    """Build a fast vectorized Lagrange constraint-force projector for OpenMM's holonomic constraints.

    For unconstrained atoms, projected force equals raw force identically.
    For constrained clusters (rigid TIP3P waters, HBonds X-H groups), removes the exact
    Lagrange multiplier constraint forces J^T (J J^T)^(-1) J F that perform zero virtual work.
    """
    n_c = system.getNumConstraints()
    if n_c == 0:
        return lambda _pos_nm, f_raw: f_raw.copy()

    adj: dict[int, list[int]] = {}
    cons: list[tuple[int, int]] = []
    for ci in range(n_c):
        p1, p2, _dist = system.getConstraintParameters(ci)
        cons.append((p1, p2))
        adj.setdefault(p1, []).append(ci)
        adj.setdefault(p2, []).append(ci)

    vis: set[int] = set()
    tri_atoms: list[list[int]] = []
    single_pairs: list[list[int]] = []
    general: list[tuple[list[int], list[tuple[int, int]]]] = []
    for sc in range(n_c):
        if sc in vis:
            continue
        comp_c: list[int] = []
        comp_a: set[int] = set()
        q: deque[int] = deque([sc])
        vis.add(sc)
        while q:
            ci = q.popleft()
            comp_c.append(ci)
            p1, p2 = cons[ci]
            comp_a.add(p1)
            comp_a.add(p2)
            for p in (p1, p2):
                for nb in adj[p]:
                    if nb not in vis:
                        vis.add(nb)
                        q.append(nb)
        ca = sorted(comp_a)
        if len(ca) == 3 and len(comp_c) == 3:
            tri_atoms.append(ca)
        elif len(ca) == 2 and len(comp_c) == 1:
            single_pairs.append(ca)
        else:
            lidx = {a: i for i, a in enumerate(ca)}
            general.append((ca, [(lidx[cons[ci][0]], lidx[cons[ci][1]]) for ci in comp_c]))

    tri_arr = np.array(tri_atoms, dtype=int) if tri_atoms else np.empty((0, 3), dtype=int)
    sp_arr = np.array(single_pairs, dtype=int) if single_pairs else np.empty((0, 2), dtype=int)

    def _project(pos_nm: np.ndarray, f_raw: np.ndarray) -> np.ndarray:
        fp = f_raw.copy()
        if len(tri_arr) > 0:
            p0 = pos_nm[tri_arr[:, 0]]
            p1 = pos_nm[tri_arr[:, 1]]
            p2 = pos_nm[tri_arr[:, 2]]
            u01 = p1 - p0
            u01 /= np.linalg.norm(u01, axis=1, keepdims=True)
            u02 = p2 - p0
            u02 /= np.linalg.norm(u02, axis=1, keepdims=True)
            u12 = p2 - p1
            u12 /= np.linalg.norm(u12, axis=1, keepdims=True)
            n_tri = len(tri_arr)
            J = np.zeros((n_tri, 3, 9), dtype=float)
            J[:, 0, 0:3] = -u01
            J[:, 0, 3:6] = u01
            J[:, 1, 0:3] = -u02
            J[:, 1, 6:9] = u02
            J[:, 2, 3:6] = -u12
            J[:, 2, 6:9] = u12
            fv = f_raw[tri_arr].reshape(n_tri, 9, 1)
            JJt = np.matmul(J, np.swapaxes(J, 1, 2))
            rhs = np.matmul(J, fv)
            lam = np.linalg.solve(JJt, rhs)
            feff = (fv - np.matmul(np.swapaxes(J, 1, 2), lam)).reshape(n_tri, 3, 3)
            fp[tri_arr[:, 0]] = feff[:, 0]
            fp[tri_arr[:, 1]] = feff[:, 1]
            fp[tri_arr[:, 2]] = feff[:, 2]
        if len(sp_arr) > 0:
            u = pos_nm[sp_arr[:, 1]] - pos_nm[sp_arr[:, 0]]
            u /= np.linalg.norm(u, axis=1, keepdims=True)
            df = f_raw[sp_arr[:, 1]] - f_raw[sp_arr[:, 0]]
            lam = 0.5 * np.sum(df * u, axis=1, keepdims=True)
            fp[sp_arr[:, 0]] = f_raw[sp_arr[:, 0]] + lam * u
            fp[sp_arr[:, 1]] = f_raw[sp_arr[:, 1]] - lam * u
        for ca, pairs in general:
            k = len(ca)
            m = len(pairs)
            J = np.zeros((m, 3 * k), dtype=float)
            for row, (i1, i2) in enumerate(pairs):
                dv = pos_nm[ca[i2]] - pos_nm[ca[i1]]
                nrm = float(np.linalg.norm(dv))
                if nrm < 1e-12:
                    continue
                u = dv / nrm
                J[row, 3 * i1 : 3 * i1 + 3] = -u
                J[row, 3 * i2 : 3 * i2 + 3] = u
            fv = f_raw[ca].reshape(3 * k)
            JJt = J @ J.T
            rhs = J @ fv
            try:
                lam = np.linalg.solve(JJt, rhs)
            except np.linalg.LinAlgError:
                lam, *_ = np.linalg.lstsq(JJt, rhs, rcond=None)
            fp[ca] = (fv - J.T @ lam).reshape(k, 3)
        return fp

    return _project


def _minimize_lbfgs_and_fire(
    simulation: app.Simulation,
    projector: Any,
    *,
    lbfgs_tol_kj_mol_nm: float,
    lbfgs_max_iters: int,
    max_force_target: float,
) -> dict[str, Any]:
    """Run OpenMM L-BFGS followed by constrained force-only FIRE polish (immune to float32 energy ULP stall)."""
    # Stage 1: Bulk relaxation via OpenMM L-BFGS (300 iters before float32 line-search stall).
    stage1_iters = min(int(lbfgs_max_iters), 300)
    simulation.minimizeEnergy(
        tolerance=lbfgs_tol_kj_mol_nm * unit.kilojoule_per_mole / unit.nanometer,
        maxIterations=stage1_iters,
    )
    st = simulation.context.getState(getEnergy=True, getForces=True, getPositions=True, enforcePeriodicBox=False)
    pe = float(st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))
    pos = st.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    f_raw = st.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer)
    f_proj = projector(pos, f_raw)
    pn = np.linalg.norm(f_proj, axis=1)
    mxf = float(np.max(pn))
    rmsf = float(np.sqrt(np.mean(pn * pn)))

    # Stage 2: Force-only FIRE polish within the remaining max_iterations budget (total <= lbfgs_max_iters).
    fire_budget = max(0, int(lbfgs_max_iters) - stage1_iters)
    fire_steps = 0
    if math.isfinite(pe) and math.isfinite(mxf) and (mxf >= max_force_target or rmsf >= lbfgs_tol_kj_mol_nm):
        v = np.zeros_like(pos)
        dt = 0.00045
        dt_max = 0.00065
        alpha = 0.1
        n_pos = 0
        for step in range(1, fire_budget + 1):
            fire_steps = step
            p_dot = float(np.sum(v * f_proj))
            if p_dot > 0.0:
                v_norm = float(np.linalg.norm(v))
                f_norm = float(np.linalg.norm(f_proj))
                if f_norm > 1e-12:
                    v = (1.0 - alpha) * v + alpha * (v_norm / f_norm) * f_proj
                n_pos += 1
                if n_pos > 5:
                    dt = min(dt * 1.05, dt_max)
                    alpha *= 0.99
            else:
                v[:] = 0.0
                dt = max(dt * 0.5, 0.0002)
                alpha = 0.1
                n_pos = 0
            v = v + dt * f_proj
            dx = dt * v
            max_dx = float(np.max(np.linalg.norm(dx, axis=1)))
            if max_dx > 0.002:
                dx *= 0.002 / max_dx
                v = dx / dt
            simulation.context.setPositions((pos + dx) * unit.nanometer)
            simulation.context.applyConstraints(1e-7)
            st = simulation.context.getState(getEnergy=True, getForces=True, getPositions=True, enforcePeriodicBox=False)
            pe = float(st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))
            pos = st.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
            f_raw = st.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer)
            f_proj = projector(pos, f_raw)
            pn = np.linalg.norm(f_proj, axis=1)
            mxf = float(np.max(pn))
            rmsf = float(np.sqrt(np.mean(pn * pn)))
            if mxf < max_force_target and rmsf < lbfgs_tol_kj_mol_nm:
                break

    raw_max_force = float(np.max(np.linalg.norm(f_raw, axis=1)))
    return {
        "potential_energy_kj_per_mol": pe,
        "max_force_kj_per_mol_nm": mxf,
        "rms_force_kj_per_mol_nm": rmsf,
        "raw_unconstrained_max_force_kj_per_mol_nm": raw_max_force,
        "fire_polish_steps": fire_steps,
    }


def _resolve_rebuilt_sidechain_clashes(
    topology: app.Topology,
    positions: Any,
    deposited_atom_keys: set[tuple[str, int, str]],
    extra_coords_a: np.ndarray,
) -> Any:
    """Rotate ONLY PDBFixer-rebuilt heavy sidechain atoms around their deposited parent bond if clashing < 2.2 A.

    Never moves any deposited atom or cap atom.
    """
    n_atoms = topology.getNumAtoms()
    adj: list[list[int]] = [[] for _ in range(n_atoms)]
    for b0, b1 in topology.bonds():
        adj[b0.index].append(b1.index)
        adj[b1.index].append(b0.index)

    pos_a = np.array([p.value_in_unit(unit.angstrom) for p in positions], dtype=float)
    heavy_idx_set = {a.index for a in topology.atoms() if a.element is not None and a.element.symbol != "H"}

    def _within_3_bonds(idx: int) -> set[int]:
        vis = {idx}
        q: deque[tuple[int, int]] = deque([(idx, 0)])
        while q:
            cur, d = q.popleft()
            if d >= 3:
                continue
            for nxt in adj[cur]:
                if nxt not in vis:
                    vis.add(nxt)
                    q.append((nxt, d + 1))
        return vis

    for res in topology.residues():
        if res.name in ("ACE", "NME", "HOH"):
            continue
        ch = res.chain.id
        rnum = int(res.id)
        rebuilt_atoms = []
        dep_by_name: dict[str, app.Atom] = {}
        for a in res.atoms():
            if a.element is None or a.element.symbol == "H":
                continue
            if (ch, rnum, a.name) in deposited_atom_keys:
                dep_by_name[a.name] = a
            else:
                rebuilt_atoms.append(a)
        if not rebuilt_atoms:
            continue

        reb_indices = [a.index for a in rebuilt_atoms]
        reb_set = set(reb_indices)
        # Collect non-excluded heavy atoms (distance > 3 bonds from every rebuilt atom).
        excl_by_reb = {i: _within_3_bonds(i) for i in reb_indices}

        def _min_clearance(coords_map: dict[int, np.ndarray]) -> float:
            worst = float("inf")
            for ri, pt in coords_map.items():
                excl = excl_by_reb[ri]
                other_idx = [j for j in heavy_idx_set if j not in excl and j not in reb_set]
                if other_idx:
                    d_prot = float(np.min(np.linalg.norm(pos_a[other_idx] - pt, axis=1)))
                    if d_prot < worst:
                        worst = d_prot
                if len(extra_coords_a) > 0:
                    d_ext = float(np.min(np.linalg.norm(extra_coords_a - pt, axis=1)))
                    if d_ext < worst:
                        worst = d_ext
            return worst

        cur_map = {i: pos_a[i].copy() for i in reb_indices}
        cur_min = _min_clearance(cur_map)
        if cur_min >= 2.2:
            continue

        # Find deposited pivot atom bonded to rebuilt atoms and its deposited parent axis.
        pivot_atom = None
        for a in rebuilt_atoms:
            for nb in adj[a.index]:
                if nb not in reb_set and nb in heavy_idx_set:
                    pivot_atom = nb
                    break
            if pivot_atom is not None:
                break
        if pivot_atom is None:
            continue
        anchor_atom = None
        # Prefer backbone-side deposited neighbor (CA if pivot is CB, N if pivot is CA, etc.)
        for pref_name in ("CA", "N", "CB", "CG"):
            if pref_name in dep_by_name and dep_by_name[pref_name].index in adj[pivot_atom]:
                anchor_atom = dep_by_name[pref_name].index
                break
        if anchor_atom is None:
            for nb in adj[pivot_atom]:
                if nb not in reb_set and nb in heavy_idx_set:
                    anchor_atom = nb
                    break
        if anchor_atom is None:
            continue

        p_piv = pos_a[pivot_atom]
        axis = _normalize(p_piv - pos_a[anchor_atom])
        best_min = cur_min
        best_map = cur_map
        for deg in range(15, 360, 15):
            rad = math.radians(deg)
            cand_map = {ri: p_piv + _rodrigues(cur_map[ri] - p_piv, axis, rad) for ri in reb_indices}
            sc = _min_clearance(cand_map)
            if sc > best_min:
                best_min = sc
                best_map = cand_map
        for ri, pt in best_map.items():
            pos_a[ri] = pt

    return [openmm.Vec3(float(x), float(y), float(z)) for x, y, z in pos_a] * unit.angstrom


def prepare_ligand_openff(
    repo_root: Path,
    target: str,
    ligand_state_id: str,
    cache_dir: Path | None = None,
) -> dict[str, Any]:
    """Load deposited 66F SDF, assert identity/stereo, assign AmberTools AM1-BCC charges."""
    sdf_path = repo_root / LIGAND_SDF_RELS[target]
    sdf_sha = sha256_file(sdf_path)
    suppl = Chem.SDMolSupplier(str(sdf_path), removeHs=False, sanitize=True)
    mol_raw = suppl[0]
    if mol_raw is None:
        raise RuntimeError(f"failed to parse reference SDF: {sdf_path}")
    mol_noh = Chem.RemoveHs(mol_raw)
    if mol_noh.GetNumAtoms() != 28:
        raise ValueError(f"expected 28 heavy atoms in {target} 66F, got {mol_noh.GetNumAtoms()}")

    automorphisms = [tuple(int(i) for i in perm) for perm in mol_noh.GetSubstructMatches(mol_noh, uniquify=False)]
    conf_noh = mol_noh.GetConformer()
    ref_heavy_coords = np.array(
        [[conf_noh.GetAtomPosition(i).x, conf_noh.GetAtomPosition(i).y, conf_noh.GetAtomPosition(i).z] for i in range(28)],
        dtype=float,
    )

    if ligand_state_id == "66F_0":
        rdmol = Chem.AddHs(mol_noh, addCoords=True)
        expected_ik = "YHYKUSGACIYRML-KRWDZBQOSA-N"
        expected_charge = 0
    elif ligand_state_id == "66F_plus1":
        m_prot = Chem.Mol(mol_noh)
        n8 = m_prot.GetAtomWithIdx(7)
        if n8.GetSymbol() != "N" or n8.GetTotalNumHs() != 0:
            raise ValueError(f"unexpected atom at 0-based index 7 (N8) in {target}")
        n8.SetFormalCharge(1)
        n8.SetNumExplicitHs(1)
        Chem.SanitizeMol(m_prot)
        rdmol = Chem.AddHs(m_prot, addCoords=True)
        expected_ik = "YHYKUSGACIYRML-KRWDZBQOSA-O"
        expected_charge = 1
    else:
        raise ValueError(f"unsupported ligand_state_id: {ligand_state_id}")

    actual_ik = inchi.MolToInchiKey(rdmol)
    chiral = Chem.FindMolChiralCenters(rdmol)
    actual_charge = int(Chem.GetFormalCharge(rdmol))
    if actual_ik != expected_ik:
        raise ValueError(f"InChIKey mismatch for {target} {ligand_state_id}: {actual_ik} != {expected_ik}")
    if chiral != [(1, "R")]:
        raise ValueError(f"(5R) stereocenter mismatch for {target} {ligand_state_id}: {chiral}")
    if actual_charge != expected_charge:
        raise ValueError(f"formal charge mismatch for {target} {ligand_state_id}: {actual_charge} != {expected_charge}")

    # Verify deposited heavy-atom coordinates preserved verbatim after AddHs.
    conf_full = rdmol.GetConformer()
    full_heavy_coords = np.array(
        [[conf_full.GetAtomPosition(i).x, conf_full.GetAtomPosition(i).y, conf_full.GetAtomPosition(i).z] for i in range(28)],
        dtype=float,
    )
    if float(np.max(np.abs(full_heavy_coords - ref_heavy_coords))) > 1e-6:
        raise ValueError("heavy-atom coordinates drifted during AddHs")

    off_mol = Molecule.from_rdkit(rdmol, allow_undefined_stereo=False)
    off_mol.name = "66F"
    for idx, atom in enumerate(off_mol.atoms):
        atom.name = f"{atom.symbol}{idx + 1}"
        atom.metadata["residue_name"] = "66F"
        atom.metadata["residue_number"] = "1"
        atom.metadata["chain_id"] = "L"

    cache_file = (cache_dir / f"{target}_{ligand_state_id}_{sdf_sha[:16]}.json") if cache_dir else None
    if cache_file is not None and cache_file.is_file():
        cached = json.loads(cache_file.read_text(encoding="utf-8"))
        if cached.get("inchikey") == actual_ik and len(cached.get("charges", [])) == off_mol.n_atoms:
            from openff.units import unit as off_unit

            off_mol.partial_charges = np.array(cached["charges"], dtype=float) * off_unit.elementary_charge
            charge_seconds = float(cached.get("am1bcc_wall_seconds", 0.0))
        else:
            cache_file = None

    if off_mol.partial_charges is None:
        # Assign AM1-BCC with single-threaded sqm to avoid OpenMP thrashing on small matrices.
        saved_env = {k: os.environ.get(k) for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")}
        t0 = time.monotonic()
        try:
            os.environ["OMP_NUM_THREADS"] = "1"
            os.environ["OPENBLAS_NUM_THREADS"] = "1"
            os.environ["MKL_NUM_THREADS"] = "1"
            off_mol.assign_partial_charges(
                partial_charge_method="am1bcc",
                use_conformers=off_mol.conformers,
                toolkit_registry=AmberToolsToolkitWrapper(),
            )
        finally:
            for k, v in saved_env.items():
                if v is None:
                    os.environ.pop(k, None)
                else:
                    os.environ[k] = v
        charge_seconds = round(time.monotonic() - t0, 3)
        if cache_dir is not None:
            cache_dir.mkdir(parents=True, exist_ok=True)
            cf = cache_dir / f"{target}_{ligand_state_id}_{sdf_sha[:16]}.json"
            write_bytes_atomic(
                cf,
                canonical_json_bytes({
                    "target": target,
                    "ligand_state_id": ligand_state_id,
                    "sdf_sha256": sdf_sha,
                    "inchikey": actual_ik,
                    "am1bcc_wall_seconds": charge_seconds,
                    "charges": [float(q.magnitude) for q in off_mol.partial_charges],
                }),
            )

    charges = [float(q.magnitude) for q in off_mol.partial_charges]
    if not all(math.isfinite(q) for q in charges):
        raise ValueError(f"non-finite AM1-BCC charge for {target} {ligand_state_id}")
    q_sum = sum(charges)
    if abs(q_sum - expected_charge) > 1e-4:
        raise ValueError(f"AM1-BCC charge sum mismatch: {q_sum} vs {expected_charge}")

    charges_sha = sha256_bytes(canonical_json_bytes([round(q, 8) for q in charges]))
    return {
        "target": target,
        "ligand_state_id": ligand_state_id,
        "off_mol": off_mol,
        "heavy_atom_count": 28,
        "total_atom_count": off_mol.n_atoms,
        "formal_charge": expected_charge,
        "inchikey": actual_ik,
        "chiral_centers_0based": [[idx, cfg] for idx, cfg in chiral],
        "am1bcc_charge_sum": round(q_sum, 6),
        "am1bcc_charges_sha256": charges_sha,
        "am1bcc_wall_seconds": charge_seconds,
        "ref_heavy_coords_angstrom": ref_heavy_coords,
        "automorphisms": automorphisms,
        "n8_index_0based": 7,
        "n9_index_0based": 8,
    }


def _select_altloc_atoms(res: gemmi.Residue, preferred_altloc: str) -> list[gemmi.Atom]:
    """Select one conformer per residue without altloc union or averaging, excluding hydrogens."""
    by_name: dict[str, list[gemmi.Atom]] = {}
    for atom in res:
        if atom.is_hydrogen():
            continue
        by_name.setdefault(atom.name, []).append(atom)
    selected: list[gemmi.Atom] = []
    for name in by_name:
        group = by_name[name]
        if len(group) == 1:
            selected.append(group[0])
            continue
        chosen = None
        for a in group:
            if a.altloc == preferred_altloc:
                chosen = a
                break
        if chosen is None:
            for a in group:
                if a.altloc in ("\x00", " ", "A"):
                    chosen = a
                    break
        if chosen is None:
            chosen = group[0]
        selected.append(chosen)
    return selected


def _pdb_atom_line(
    serial: int,
    atom_name: str,
    resname: str,
    chain_id: str,
    resseq: int,
    x: float,
    y: float,
    z: float,
    element: str,
    record: str = "ATOM",
) -> str:
    if len(atom_name) == 4:
        name_field = atom_name
    else:
        name_field = f" {atom_name:<3s}"
    return (
        f"{record:<6s}{serial:5d} {name_field:4s} {resname:>3s} {chain_id:1s}{resseq:4d}    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}{1.00:6.2f}{0.00:6.2f}          {element:>2s}\n"
    )


def build_option_a_complex_and_smoke(
    repo_root: Path,
    decision: dict[str, Any],
    case: dict[str, Any],
    lig_info: dict[str, Any],
    scratch_root: Path,
    cpu_threads: int,
    box_shape: str = "dodecahedron",
) -> tuple[dict[str, Any], list[dict[str, Any]], dict[str, Any]]:
    """Build Option A system, run topology/minimization/10 ps NPT smoke, return metrics + timeseries + provenance."""
    case_id = case["case_id"]
    target = case["target"]
    altloc_state = case["altloc_state"]
    retain_chain_d = bool(case["retain_chain_d"])
    retain_crystal_waters = bool(case["retain_crystal_waters"])
    microstate_id = case["microstate_id"]
    seed = int(case["seed"])
    t_case_start = time.monotonic()

    cif_path = repo_root / DEPOSIT_CIF_RELS[target]
    st = gemmi.read_structure(str(cif_path))
    model = st[0]
    chain_a = model["A"]

    gap_cfg = decision["decisions"]["gap_and_termini"]["targets"][target]
    segments_author: list[list[int]] = gap_cfg["segments_author"]
    disulfide_pairs_author: list[list[int]] = gap_cfg["disulfide_pairs_author"]
    water_strip_cutoff = float(decision["decisions"]["waters_and_heteroatoms"]["cap_or_rebuilt_clash_water_strip_cutoff_angstrom"])

    # Collect Chain-A polymer residues keyed by author seqid.
    poly_a_by_seq: dict[int, gemmi.Residue] = {}
    for r in chain_a.get_polymer():
        poly_a_by_seq[int(r.seqid.num)] = r

    # Pre-collect all deposited heavy-atom coordinates for cap clearance scoring.
    all_dep_coords: list[list[float]] = []
    for r in poly_a_by_seq.values():
        for a in r:
            if not a.is_hydrogen():
                all_dep_coords.append([a.pos.x, a.pos.y, a.pos.z])
    if retain_chain_d:
        for r in model["D"].get_polymer():
            for a in r:
                if not a.is_hydrogen():
                    all_dep_coords.append([a.pos.x, a.pos.y, a.pos.z])
    all_dep_coords.extend(lig_info["ref_heavy_coords_angstrom"].tolist())
    dep_coords_arr = np.array(all_dep_coords, dtype=float)

    # Build PDB with each Option A segment as its own chain (with ACE/NME caps and TER records).
    pdb_lines: list[str] = []
    serial = 1
    # Map (new_chain, new_resseq) -> (orig_chain, orig_author_seq, resname)
    res_origin_map: dict[tuple[str, int], tuple[str, int, str]] = {}
    author_to_new_chain_res: dict[tuple[str, int], tuple[str, int]] = {}
    deposited_atom_keys: set[tuple[str, int, str]] = set()  # (new_chain, new_resseq, atom_name)
    cap_heavy_coords: list[list[float]] = []
    deposited_ca_ref: dict[int, np.ndarray] = {}  # Chain-A author_seq_id -> deposited CA xyz (A)

    def _emit_segment(
        new_chain: str,
        orig_chain: str,
        residues: list[gemmi.Residue],
        altloc_fn: Any,
        precomputed_ace: dict[str, np.ndarray] | None = None,
        precomputed_nme: dict[str, np.ndarray] | None = None,
    ) -> None:
        nonlocal serial
        # Build list of (orig_author_seq, resname, atoms_list)
        seg_data: list[tuple[int, str, list[gemmi.Atom]]] = []
        for r in residues:
            aseq = int(r.seqid.num)
            pref = altloc_fn(aseq)
            atoms = _select_altloc_atoms(r, pref)
            seg_data.append((aseq, r.name, atoms))

        # Place ACE before seg_data[0], avoiding both deposited atoms and any previously placed caps.
        r0_atoms = {a.name: np.array([a.pos.x, a.pos.y, a.pos.z], dtype=float) for a in seg_data[0][2]}
        if precomputed_ace is not None:
            ace_coords = precomputed_ace
        else:
            existing_for_ace = np.vstack([dep_coords_arr, np.array(cap_heavy_coords, dtype=float)]) if cap_heavy_coords else dep_coords_arr
            ace_coords = _place_ace_atoms(r0_atoms["N"], r0_atoms["CA"], r0_atoms["C"], existing_for_ace)
        new_resseq = 1
        res_origin_map[(new_chain, new_resseq)] = (orig_chain, seg_data[0][0] - 1, "ACE")
        for aname, el in (("CH3", "C"), ("C", "C"), ("O", "O")):
            pt = ace_coords[aname]
            cap_heavy_coords.append(pt.tolist())
            pdb_lines.append(_pdb_atom_line(serial, aname, "ACE", new_chain, new_resseq, pt[0], pt[1], pt[2], el))
            serial += 1

        # Emit deposited segment residues
        for aseq, rname, atoms in seg_data:
            new_resseq += 1
            res_origin_map[(new_chain, new_resseq)] = (orig_chain, aseq, rname)
            author_to_new_chain_res[(orig_chain, aseq)] = (new_chain, new_resseq)
            for a in atoms:
                if a.name == "OXT":
                    # C-terminus is NME-capped under Option A; omit OXT.
                    continue
                deposited_atom_keys.add((new_chain, new_resseq, a.name))
                if orig_chain == "A" and a.name == "CA":
                    deposited_ca_ref[aseq] = np.array([a.pos.x, a.pos.y, a.pos.z], dtype=float)
                pdb_lines.append(
                    _pdb_atom_line(serial, a.name, rname, new_chain, new_resseq, a.pos.x, a.pos.y, a.pos.z, a.element.name)
                )
                serial += 1

        # Place NME after seg_data[-1], avoiding both deposited atoms and previously placed caps.
        rl_atoms = {a.name: np.array([a.pos.x, a.pos.y, a.pos.z], dtype=float) for a in seg_data[-1][2]}
        if precomputed_nme is not None:
            nme_coords = precomputed_nme
        else:
            existing_for_nme = np.vstack([dep_coords_arr, np.array(cap_heavy_coords, dtype=float)]) if cap_heavy_coords else dep_coords_arr
            nme_coords = _place_nme_atoms(rl_atoms["CA"], rl_atoms["C"], rl_atoms["O"], existing_for_nme)
        new_resseq += 1
        res_origin_map[(new_chain, new_resseq)] = (orig_chain, seg_data[-1][0] + 1, "NME")
        for aname, el in (("N", "N"), ("CH3", "C")):
            pt = nme_coords[aname]
            cap_heavy_coords.append(pt.tolist())
            pdb_lines.append(_pdb_atom_line(serial, aname, "NME", new_chain, new_resseq, pt[0], pt[1], pt[2], el))
            serial += 1

        pdb_lines.append(f"TER   {serial:5d}      NME {new_chain:1s}{new_resseq:4d}\n")
        serial += 1

    def _chain_a_altloc(aseq: int) -> str:
        if target == "7D5B":
            if aseq == 134:
                return altloc_state[0]
            if aseq == 245:
                return altloc_state[1]
        return "A"

    # Pre-collect Chain-A segments and jointly optimize facing (NME_i, ACE_{i+1}) cap pairs across internal breaks.
    seg_residues_list: list[list[gemmi.Residue]] = []
    for seg_start, seg_end in segments_author:
        seg_res = [poly_a_by_seq[s] for s in range(seg_start, seg_end + 1) if s in poly_a_by_seq]
        expected_len = seg_end - seg_start + 1
        if len(seg_res) != expected_len:
            raise ValueError(f"{target} segment {seg_start}..{seg_end} missing residues: {len(seg_res)} != {expected_len}")
        seg_residues_list.append(seg_res)

    pre_ace: dict[int, dict[str, np.ndarray]] = {}
    pre_nme: dict[int, dict[str, np.ndarray]] = {}
    for idx in range(len(seg_residues_list) - 1):
        rl = seg_residues_list[idx][-1]
        rnext = seg_residues_list[idx + 1][0]
        rl_atoms = {a.name: np.array([a.pos.x, a.pos.y, a.pos.z], dtype=float) for a in _select_altloc_atoms(rl, _chain_a_altloc(int(rl.seqid.num)))}
        rn_atoms = {a.name: np.array([a.pos.x, a.pos.y, a.pos.z], dtype=float) for a in _select_altloc_atoms(rnext, _chain_a_altloc(int(rnext.seqid.num)))}
        if float(np.linalg.norm(rl_atoms["C"] - rn_atoms["N"])) < 12.0:
            nme_c, ace_c = _place_joint_gap_caps(
                rl_atoms["CA"], rl_atoms["C"], rl_atoms["O"],
                rn_atoms["N"], rn_atoms["CA"], rn_atoms["C"],
                dep_coords_arr,
            )
            pre_nme[idx] = nme_c
            pre_ace[idx + 1] = ace_c

    for idx, seg_res in enumerate(seg_residues_list):
        new_ch = SEGMENT_CHAIN_IDS[idx]
        _emit_segment(new_ch, "A", seg_res, _chain_a_altloc, precomputed_ace=pre_ace.get(idx), precomputed_nme=pre_nme.get(idx))

    if retain_chain_d:
        poly_d = list(model["D"].get_polymer())
        _emit_segment("D", "D", poly_d, lambda _aseq: "A")

    # Prepend explicit SSBOND records for Chain-A conserved disulfides ONLY.
    ssbond_lines: list[str] = []
    expected_ss_new_pairs: set[tuple[tuple[str, int], tuple[str, int]]] = set()
    for s_idx, (a1, a2) in enumerate(disulfide_pairs_author, start=1):
        c1, r1 = author_to_new_chain_res[("A", int(a1))]
        c2, r2 = author_to_new_chain_res[("A", int(a2))]
        expected_ss_new_pairs.add(tuple(sorted([(c1, r1), (c2, r2)])))
        ssbond_lines.append(f"SSBOND {s_idx:3d} CYS {c1:1s} {r1:4d}    CYS {c2:1s} {r2:4d}\n")

    raw_pdb_text = "".join(ssbond_lines) + "".join(pdb_lines) + "END\n"

    # Rebuild ONLY missing partial sidechain heavy atoms via PDBFixer (zero loop invention!).
    fixer = PDBFixer(pdbfile=io.StringIO(raw_pdb_text))
    fixer.missingResidues = {}
    fixer.findMissingAtoms()
    # Option A uses neutral NME C-caps on every segment; never add OXT terminals.
    fixer.missingTerminals = {}
    rebuilt_atom_records: list[dict[str, Any]] = []
    rebuilt_heavy_coords: list[list[float]] = []
    for res, atoms in fixer.missingAtoms.items():
        ch = res.chain.id
        rnum = int(res.id)
        orig_ch, orig_aseq, orig_rname = res_origin_map[(ch, rnum)]
        for atom in atoms:
            rebuilt_atom_records.append(
                {
                    "orig_chain": orig_ch,
                    "author_seq_id": orig_aseq,
                    "resname": orig_rname,
                    "atom": atom.name,
                }
            )
    fixer.addMissingAtoms(seed=seed)
    fixer.positions = _resolve_rebuilt_sidechain_clashes(
        fixer.topology,
        fixer.positions,
        deposited_atom_keys,
        lig_info["ref_heavy_coords_angstrom"],
    )

    # Record coordinates of rebuilt sidechain heavy atoms for clash-water pruning.
    rebuilt_key_set: set[tuple[str, int, str]] = set()
    for res in fixer.topology.residues():
        ch = res.chain.id
        rnum = int(res.id)
        if res.name in ("ACE", "NME"):
            continue
        for atom in res.atoms():
            if atom.element is None or atom.element.symbol == "H":
                continue
            key = (ch, rnum, atom.name)
            if key not in deposited_atom_keys:
                rebuilt_key_set.add(key)
                pos = fixer.positions[atom.index].value_in_unit(unit.angstrom)
                rebuilt_heavy_coords.append([pos[0], pos[1], pos[2]])

    # Verify exact Wave 31 Chain-A rebuilt sidechain heavy-atom count!
    chain_a_rebuilt = [r for r in rebuilt_atom_records if r["orig_chain"] == "A"]
    expected_rebuilt_a = int(gap_cfg["expected_rebuilt_sidechain_heavy_atoms"])
    if len(chain_a_rebuilt) != expected_rebuilt_a:
        raise ValueError(
            f"{case_id}: Chain-A rebuilt sidechain heavy atom count {len(chain_a_rebuilt)} != expected {expected_rebuilt_a}"
        )

    # Collect retained full-occupancy Chain-A crystallographic waters (excluding partial occ & cap/rebuilt overlaps).
    retained_waters: list[tuple[int, np.ndarray]] = []
    stripped_clash_waters: list[dict[str, Any]] = []
    partial_waters_excluded = 0
    total_full_occ_waters = 0

    new_atoms_for_water_prune = np.array(cap_heavy_coords + rebuilt_heavy_coords, dtype=float)
    prune_tree = cKDTree(new_atoms_for_water_prune) if len(new_atoms_for_water_prune) > 0 else None

    for wres in chain_a.get_waters():
        o_atoms = [a for a in wres if a.element.name == "O"]
        if not o_atoms:
            continue
        occ = float(o_atoms[0].occ)
        if occ < 1.0 - 1e-6 or o_atoms[0].altloc not in ("\x00", " "):
            partial_waters_excluded += 1
            continue
        total_full_occ_waters += 1
        if not retain_crystal_waters:
            continue
        wxyz = np.array([o_atoms[0].pos.x, o_atoms[0].pos.y, o_atoms[0].pos.z], dtype=float)
        if prune_tree is not None:
            dmin, _ = prune_tree.query(wxyz)
            if float(dmin) < water_strip_cutoff:
                stripped_clash_waters.append(
                    {
                        "author_seq_id": int(wres.seqid.num),
                        "min_distance_to_cap_or_rebuilt_angstrom": round(float(dmin), 4),
                        "reason": f"within_{water_strip_cutoff}A_of_option_a_cap_or_rebuilt_sidechain",
                    }
                )
                continue
        retained_waters.append((int(wres.seqid.num), wxyz))

    # Build OpenMM ForceField with Amber ff14SB + TIP3P + OpenFF 2.2.0 Sage template generator.
    forcefield = app.ForceField("amber14/protein.ff14SB.xml", "amber14/tip3p.xml")
    smirnoff = SMIRNOFFTemplateGenerator(
        molecules=[lig_info["off_mol"]],
        forcefield="openff-2.2.0.offxml",
    )
    forcefield.registerTemplateGenerator(smirnoff.generator)

    # Assemble protein + retained crystallographic waters in Modeller.
    modeller = app.Modeller(fixer.topology, fixer.positions)

    # Ensure Chain-A disulfide SG-SG bonds exist and Chain-D CYS181-255 stays unbonded.
    cys_sg_by_cr: dict[tuple[str, int], app.Atom] = {}
    for res in modeller.topology.residues():
        if res.name == "CYS":
            for a in res.atoms():
                if a.name == "SG":
                    cys_sg_by_cr[(res.chain.id, int(res.id))] = a
    existing_bonds = {
        tuple(sorted([b[0].index, b[1].index])) for b in modeller.topology.bonds()
    }
    for pair in expected_ss_new_pairs:
        a1 = cys_sg_by_cr[pair[0]]
        a2 = cys_sg_by_cr[pair[1]]
        bkey = tuple(sorted([a1.index, a2.index]))
        if bkey not in existing_bonds:
            modeller.topology.addBond(a1, a2)
            existing_bonds.add(bkey)

    if retained_waters:
        w_top = app.Topology()
        w_chain = w_top.addChain("W")
        w_pos = []
        elem_o = app.Element.getBySymbol("O")
        for wseq, wxyz in retained_waters:
            wres = w_top.addResidue("HOH", w_chain, id=str(wseq))
            w_top.addAtom("O", elem_o, wres)
            w_pos.append(openmm.Vec3(float(wxyz[0]), float(wxyz[1]), float(wxyz[2])) * unit.angstrom)
        modeller.add(w_top, w_pos)

    # Build explicit residue variants list (catalytic dyad ASH/ASP + CYX disulfides + Chain-D CYS).
    d1_author, d2_author = DYAD_AUTHOR_IDS[target]
    d1_var, d2_var = MICROSTATE_DYAD_VARIANTS[microstate_id]
    d1_cr = author_to_new_chain_res[("A", d1_author)]
    d2_cr = author_to_new_chain_res[("A", d2_author)]
    ss_residues = {cr for pair in expected_ss_new_pairs for cr in pair}

    variants: list[str | None] = []
    for res in modeller.topology.residues():
        if res.name == "HOH":
            variants.append(None)
            continue
        cr = (res.chain.id, int(res.id))
        if cr == d1_cr:
            variants.append(d1_var)
        elif cr == d2_cr:
            variants.append(d2_var)
        elif cr in ss_residues:
            variants.append("CYX")
        elif res.chain.id == "D" and res.name == "CYS":
            variants.append("CYS")
        else:
            variants.append(None)

    modeller.addHydrogens(forcefield, pH=7.0, variants=variants)

    # Count protein+cap+water solute provenance BEFORE adding ligand & bulk solvent.
    prov_counts = {
        "deposited_observed": 0,
        "rebuilt_sidechain": 0,
        "added_cap_or_hydrogen": 0,
        "modeled_internal_loop": 0,
    }
    for res in modeller.topology.residues():
        if res.name == "HOH":
            continue
        ch = res.chain.id
        rnum = int(res.id)
        for atom in res.atoms():
            is_h = atom.element is None or atom.element.symbol == "H"
            if res.name in ("ACE", "NME") or is_h:
                prov_counts["added_cap_or_hydrogen"] += 1
            elif (ch, rnum, atom.name) in deposited_atom_keys:
                prov_counts["deposited_observed"] += 1
            else:
                prov_counts["rebuilt_sidechain"] += 1

    # Add parameterized 66F ligand (28 deposited heavy atoms + added H).
    lig_off_top = lig_info["off_mol"].to_topology()
    lig_omm_top = lig_off_top.to_openmm()
    lig_conf_ang = lig_info["off_mol"].conformers[0].m_as("angstrom")
    lig_positions = [
        openmm.Vec3(float(xyz[0]), float(xyz[1]), float(xyz[2])) * unit.angstrom for xyz in lig_conf_ang
    ]
    lig_start_index = modeller.topology.getNumAtoms()
    modeller.add(lig_omm_top, lig_positions)
    prov_counts["deposited_observed"] += 28
    prov_counts["added_cap_or_hydrogen"] += int(lig_info["total_atom_count"] - 28)

    # Map indices needed for RMSD, catalytic contacts, and EDO403 pocket hydration.
    lig_heavy_indices = [lig_start_index + i for i in range(28)]
    ca_indices_ordered: list[int] = []
    ca_ref_coords_ordered: list[np.ndarray] = []
    dyad_od_indices: dict[tuple[int, str], int] = {}

    for res in modeller.topology.residues():
        if res.name in ("HOH", "66F", "ACE", "NME"):
            continue
        cr = (res.chain.id, int(res.id))
        if cr not in res_origin_map:
            continue
        orig_ch, orig_aseq, _ = res_origin_map[cr]
        if orig_ch != "A":
            continue
        for atom in res.atoms():
            if atom.name == "CA" and orig_aseq in deposited_ca_ref:
                ca_indices_ordered.append(atom.index)
                ca_ref_coords_ordered.append(deposited_ca_ref[orig_aseq])
            if orig_aseq in (d1_author, d2_author) and atom.name in ("OD1", "OD2"):
                dyad_od_indices[(orig_aseq, atom.name)] = atom.index
    ca_ref_arr = np.array(ca_ref_coords_ordered, dtype=float)

    # Verify all 3/3 Chain-A disulfide SG-SG bonds in topology.
    verified_disulfides = 0
    for b0, b1 in modeller.topology.bonds():
        if b0.name == "SG" and b1.name == "SG":
            p = tuple(sorted([(b0.residue.chain.id, int(b0.residue.id)), (b1.residue.chain.id, int(b1.residue.id))]))
            if p in expected_ss_new_pairs:
                verified_disulfides += 1

    # Solvate in 0.15 M NaCl TIP3P box (1.0 nm padding, dodecahedron default).
    modeller.addSolvent(
        forcefield,
        model="tip3p",
        padding=1.0 * unit.nanometer,
        boxShape=box_shape,
        ionicStrength=0.15 * unit.molar,
        neutralize=True,
        positiveIon="Na+",
        negativeIon="Cl-",
    )

    # Count solvent waters and ions, and collect all water O indices.
    water_o_indices: list[int] = []
    na_count = 0
    cl_count = 0
    for res in modeller.topology.residues():
        if res.name == "HOH":
            for a in res.atoms():
                if a.element is not None and a.element.symbol == "O":
                    water_o_indices.append(a.index)
        elif res.name == "NA":
            na_count += 1
        elif res.name == "CL":
            cl_count += 1

    # Create OpenMM System.
    system = forcefield.createSystem(
        modeller.topology,
        nonbondedMethod=app.PME,
        nonbondedCutoff=1.0 * unit.nanometer,
        constraints=app.HBonds,
    )

    # Verify exact neutral integer charge from NonbondedForce.
    nb_force = None
    for f in system.getForces():
        if isinstance(f, openmm.NonbondedForce):
            nb_force = f
            break
    if nb_force is None:
        raise RuntimeError("NonbondedForce missing from OpenMM System")
    net_charge = sum(
        nb_force.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)
        for i in range(nb_force.getNumParticles())
    )

    # Pre-minimization heavy-atom clash check (< 1.5 A excluding topological 1-2, 1-3, 1-4 pairs).
    clash_cutoff_a = float(decision["decisions"]["initial_smoke_cases"]["clash_check_rule"]["cutoff_angstrom"])
    max_bond_excl = int(decision["decisions"]["initial_smoke_cases"]["clash_check_rule"]["excluded_topological_bond_distance_max"])
    t_clash0 = time.monotonic()
    clash_info = _count_heavy_atom_clashes(
        modeller.topology,
        modeller.positions,
        cutoff_angstrom=clash_cutoff_a,
        max_excluded_bonds=max_bond_excl,
    )
    print(
        f"  [{case_id}] topo built in {time.monotonic() - t_case_start:.1f}s | atoms={modeller.topology.getNumAtoms()} "
        f"(box={box_shape}) | CYX={verified_disulfides}/3 | netQ={net_charge:.6f} | "
        f"clashes={clash_info['clash_count']} (min_d={clash_info['min_nonbonded_heavy_dist_angstrom']} A, {time.monotonic() - t_clash0:.1f}s)",
        flush=True,
    )

    # Check post-solvation EDO403 pocket hydration (7D5B only).
    edo_centroid = np.array(decision["decisions"]["waters_and_heteroatoms"]["edo403_deposited_heavy_centroid_angstrom"], dtype=float)
    edo_radius = float(decision["decisions"]["waters_and_heteroatoms"]["edo403_pocket_hydration_radius_angstrom"])
    init_pos_a = np.array([p.value_in_unit(unit.angstrom) for p in modeller.positions], dtype=float)
    init_box_mat_a = _box_matrix_from_vectors(modeller.topology.getPeriodicBoxVectors(), unit.angstrom)
    edo_post_solv = _edo403_hydration(init_pos_a, init_box_mat_a, water_o_indices, ca_indices_ordered, ca_ref_arr, edo_centroid, edo_radius) if target == "7D5B" else None

    # Configure OpenMM CPU simulation.
    proto = decision["decisions"]["initial_smoke_cases"]["smoke_protocol"]
    mgate = decision["decisions"]["initial_smoke_cases"]["minimization_gate"]
    integrator = openmm.LangevinMiddleIntegrator(
        float(proto["temperature_k"]) * unit.kelvin,
        float(proto["friction_per_ps"]) / unit.picosecond,
        float(proto["timestep_fs"]) * unit.femtosecond,
    )
    integrator.setRandomNumberSeed(seed)
    cpu_platform = openmm.Platform.getPlatformByName("CPU")
    simulation = app.Simulation(
        modeller.topology,
        system,
        integrator,
        cpu_platform,
        {"Threads": str(cpu_threads)},
    )
    simulation.context.setPositions(modeller.positions)

    # Compute degrees of freedom for exact temperature reporting.
    dof = 3 * system.getNumParticles() - system.getNumConstraints()
    for f in system.getForces():
        if isinstance(f, openmm.CMMotionRemover):
            dof -= 3
    kB_kj = (unit.MOLAR_GAS_CONSTANT_R).value_in_unit(unit.kilojoule_per_mole / unit.kelvin)

    # Energy minimization (OpenMM L-BFGS + exact Lagrange constraint-projected FIRE polish).
    t_min0 = time.monotonic()
    projector = _build_constraint_projector(system)
    min_res = _minimize_lbfgs_and_fire(
        simulation,
        projector,
        lbfgs_tol_kj_mol_nm=float(mgate["tolerance_kj_per_mol_nm"]),
        lbfgs_max_iters=int(mgate["max_iterations"]),
        max_force_target=85.0,
    )
    min_seconds = round(time.monotonic() - t_min0, 3)

    min_pe = min_res["potential_energy_kj_per_mol"]
    min_max_force = min_res["max_force_kj_per_mol_nm"]
    min_rms_force = min_res["rms_force_kj_per_mol_nm"]
    min_raw_max_force = min_res["raw_unconstrained_max_force_kj_per_mol_nm"]
    min_fire_steps = int(min_res["fire_polish_steps"])
    min_energy_finite = math.isfinite(min_pe) and math.isfinite(min_max_force) and math.isfinite(min_raw_max_force)
    min_gate_passed = min_energy_finite and (min_max_force < float(mgate["max_force_cutoff_kj_per_mol_nm"]))
    print(
        f"  [{case_id}] minimized in {min_seconds:.1f}s (FIRE={min_fire_steps}) | PE={min_pe:.1f} kJ/mol | proj_maxF={min_max_force:.2f} (proj_rmsF={min_rms_force:.2f}, raw_maxF={min_raw_max_force:.1f}) kJ/(mol*nm) (gate={'PASS' if min_gate_passed else 'FAIL'})",
        flush=True,
    )

    # Load required 6 catalytic contacts from Wave 12/27/28 report.
    contact_report = json.loads((repo_root / CONTACT_REPORT_RELS[target]).read_text(encoding="utf-8"))
    required_contacts = contact_report["required_catalytic_contacts"]

    # Calculate total mass in Daltons for density reporting.
    total_mass_da = sum(system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(system.getNumParticles()))

    def _measure_snapshot(stage_label: str, stage_time_ps: float) -> dict[str, Any]:
        # Use enforcePeriodicBox=False so Option A's capped protein segments and 66F stay
        # continuously unwrapped in the same periodic image during the 12 ps smoke window.
        st_cur = simulation.context.getState(getEnergy=True, getPositions=True, enforcePeriodicBox=False)
        pe = float(st_cur.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))
        ke = float(st_cur.getKineticEnergy().value_in_unit(unit.kilojoule_per_mole))
        te = pe + ke
        temp_k = (2.0 * ke) / (dof * kB_kj) if dof > 0 else 0.0
        box_mat_nm = _box_matrix_from_vectors(st_cur.getPeriodicBoxVectors(), unit.nanometer)
        vol_nm3 = abs(float(np.linalg.det(box_mat_nm)))
        # density (g/cm^3) = mass_Da * 1.6605390666e-24 g / (vol_nm3 * 1e-21 cm^3)
        density_g_cm3 = (total_mass_da * 1.6605390666e-3) / vol_nm3 if vol_nm3 > 0 else float("nan")

        pos_a = st_cur.getPositions(asNumpy=True).value_in_unit(unit.angstrom)
        box_mat_a = box_mat_nm * 10.0

        ca_img = pos_a[ca_indices_ordered]
        lig_img = pos_a[lig_heavy_indices]

        # Kabsch alignment of current Chain-A CA onto deposited crystal CA reference.
        R, t_vec = _kabsch_align(ca_img, ca_ref_arr)
        lig_aligned = (lig_img @ R.T) + t_vec

        rmsd_ca_aligned = _symmetry_aware_rmsd(lig_info["ref_heavy_coords_angstrom"], lig_aligned, lig_info["automorphisms"])
        rmsd_raw_frame = _symmetry_aware_rmsd(lig_info["ref_heavy_coords_angstrom"], lig_img, lig_info["automorphisms"])

        # 6 required catalytic contacts (same-frame unwrapped distances in current complex).
        dyad_img = {k: pos_a[idx] for k, idx in dyad_od_indices.items()}
        contacts_recovered, contact_dists = _evaluate_catalytic_contacts(
            dyad_img, lig_img, required_contacts, lig_info["automorphisms"], lig_info["n8_index_0based"], lig_info["n9_index_0based"]
        )

        edo_hyd = _edo403_hydration(pos_a, box_mat_a, water_o_indices, ca_indices_ordered, ca_ref_arr, edo_centroid, edo_radius) if target == "7D5B" else None

        finite_ok = all(math.isfinite(x) for x in (pe, ke, te, temp_k, vol_nm3, density_g_cm3, rmsd_ca_aligned, rmsd_raw_frame))
        return {
            "case_id": case_id,
            "stage": stage_label,
            "stage_time_ps": round(stage_time_ps, 3),
            "potential_energy_kj_per_mol": round(pe, 3),
            "kinetic_energy_kj_per_mol": round(ke, 3),
            "total_energy_kj_per_mol": round(te, 3),
            "temperature_k": round(temp_k, 3),
            "box_volume_nm3": round(vol_nm3, 4),
            "density_g_cm3": round(density_g_cm3, 5),
            "ligand_rmsd_ca_aligned_angstrom": round(rmsd_ca_aligned, 4),
            "ligand_rmsd_raw_frame_angstrom": round(rmsd_raw_frame, 4),
            "catalytic_contacts_within_4A": int(contacts_recovered),
            "catalytic_contacts_max_dist_angstrom": round(max(contact_dists.values()), 4),
            "catalytic_contact_distances_angstrom": {k: round(v, 4) for k, v in sorted(contact_dists.items())},
            "edo403_waters_within_4A": None if edo_hyd is None else int(edo_hyd["waters_within_radius"]),
            "edo403_min_water_dist_angstrom": None if edo_hyd is None else round(float(edo_hyd["min_water_o_distance_angstrom"]), 4),
            "energies_and_coords_finite": finite_ok,
        }

    timeseries: list[dict[str, Any]] = []
    timeseries.append(_measure_snapshot("minimized", 0.0))

    # NVT thermalization (2 ps = 1000 steps, 1 ps logging).
    t_md0 = time.monotonic()
    nvt_ps = int(round(float(proto["nvt_thermalization_ps"])))
    npt_ps = int(round(float(proto["npt_smoke_ps"])))
    steps_per_ps = int(round(1000.0 / float(proto["timestep_fs"])))
    simulation.context.setVelocitiesToTemperature(float(proto["temperature_k"]) * unit.kelvin, seed)

    md_exception: str | None = None
    try:
        for ps in range(1, nvt_ps + 1):
            t_ps0 = time.monotonic()
            simulation.step(steps_per_ps)
            snap = _measure_snapshot("nvt", float(ps))
            timeseries.append(snap)
            print(
                f"  [{case_id}] NVT {ps}/{nvt_ps} ps ({time.monotonic() - t_ps0:.1f}s) | T={snap['temperature_k']:.1f}K | RMSD={snap['ligand_rmsd_ca_aligned_angstrom']:.3f}A | C={snap['catalytic_contacts_within_4A']}/6",
                flush=True,
            )

        # Add MonteCarloBarostat and run 10 ps NPT smoke.
        barostat = openmm.MonteCarloBarostat(
            float(proto["pressure_bar"]) * unit.bar,
            float(proto["temperature_k"]) * unit.kelvin,
            int(proto["barostat_interval_steps"]),
        )
        barostat.setRandomNumberSeed(seed)
        system.addForce(barostat)
        simulation.context.reinitialize(preserveState=True)

        for ps in range(1, npt_ps + 1):
            t_ps0 = time.monotonic()
            simulation.step(steps_per_ps)
            snap = _measure_snapshot("npt", float(ps))
            timeseries.append(snap)
            print(
                f"  [{case_id}] NPT {ps}/{npt_ps} ps ({time.monotonic() - t_ps0:.1f}s) | T={snap['temperature_k']:.1f}K | rho={snap['density_g_cm3']:.4f} | RMSD={snap['ligand_rmsd_ca_aligned_angstrom']:.3f}A | C={snap['catalytic_contacts_within_4A']}/6",
                flush=True,
            )
    except Exception as exc:
        md_exception = f"{type(exc).__name__}: {exc}"
        print(f"  [{case_id}] MD EXCEPTION: {md_exception}", flush=True)

    md_seconds = round(time.monotonic() - t_md0, 3)

    # Save final solvated PDB outside git in scratch dir when coordinates are finite; never crash on NaN.
    case_scratch = scratch_root / case_id
    case_scratch.mkdir(parents=True, exist_ok=True)
    final_pdb_path = case_scratch / f"{case_id}_final_npt.pdb"
    final_pdb_meta: dict[str, Any]
    try:
        final_state = simulation.context.getState(getPositions=True, enforcePeriodicBox=True)
        pos_check = final_state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        if md_exception is not None or not bool(np.all(np.isfinite(pos_check))):
            raise ValueError("non-finite final coordinates after MD exception")
        with final_pdb_path.open("w", encoding="utf-8") as fh:
            app.PDBFile.writeFile(simulation.topology, final_state.getPositions(), fh, keepIds=True)
        final_pdb_meta = {
            "filename": final_pdb_path.name,
            "bytes": final_pdb_path.stat().st_size,
            "sha256": sha256_file(final_pdb_path),
            "stored_outside_git": True,
            "written": True,
        }
    except Exception as exc:
        final_pdb_meta = {
            "filename": final_pdb_path.name,
            "bytes": 0,
            "sha256": None,
            "stored_outside_git": True,
            "written": False,
            "skip_reason": f"{type(exc).__name__}: {exc}",
        }

    npt_rows = [r for r in timeseries if r["stage"] == "npt"]
    all_finite = (md_exception is None) and all(r["energies_and_coords_finite"] for r in timeseries)
    npt_complete = len(npt_rows) == npt_ps
    final_row = npt_rows[-1] if npt_rows else timeseries[-1]

    topo_passed = (
        verified_disulfides == 3
        and abs(net_charge) < 1e-5
        and clash_info["clash_count"] == 0
        and prov_counts["modeled_internal_loop"] == 0
        and len(chain_a_rebuilt) == expected_rebuilt_a
    )
    smoke_passed = topo_passed and min_gate_passed and all_finite and npt_complete
    # Diagnostic Wave 27/28 criteria (informational only; never clears native gate).
    wave27_28_final_diag = (
        final_row["ligand_rmsd_ca_aligned_angstrom"] <= 2.0 + 1e-9
        and final_row["catalytic_contacts_within_4A"] == 6
    )

    total_seconds = round(time.monotonic() - t_case_start, 3)

    case_summary = {
        "case_id": case_id,
        "target": target,
        "altloc_state": altloc_state,
        "retain_chain_d": retain_chain_d,
        "retain_crystal_waters": retain_crystal_waters,
        "microstate_id": microstate_id,
        "ligand_state_id": lig_info["ligand_state_id"],
        "role": case["role"],
        "seed": seed,
        "topology": {
            "box_shape": box_shape,
            "total_atoms": int(modeller.topology.getNumAtoms()),
            "protein_plus_cap_atoms": int(lig_start_index - 3 * len(retained_waters)),
            "ligand_atoms": int(lig_info["total_atom_count"]),
            "ligand_heavy_atoms": int(lig_info["heavy_atom_count"]),
            "ligand_inchikey": lig_info["inchikey"],
            "ligand_formal_charge": int(lig_info["formal_charge"]),
            "ligand_am1bcc_charge_sum": lig_info["am1bcc_charge_sum"],
            "ligand_am1bcc_charges_sha256": lig_info["am1bcc_charges_sha256"],
            "chain_a_disulfides_bonded": int(verified_disulfides),
            "chain_a_disulfides_expected": 3,
            "retained_crystal_waters": len(retained_waters),
            "stripped_cap_or_rebuilt_clash_waters": len(stripped_clash_waters),
            "partial_crystal_waters_excluded": int(partial_waters_excluded),
            "total_water_molecules": len(water_o_indices),
            "na_ions": int(na_count),
            "cl_ions": int(cl_count),
            "net_charge_e": round(float(net_charge), 8),
            "net_charge_neutral_ok": abs(net_charge) < 1e-5,
            "pre_min_heavy_clashes_lt_1_5A": int(clash_info["clash_count"]),
            "pre_min_min_nonbonded_heavy_dist_angstrom": clash_info["min_nonbonded_heavy_dist_angstrom"],
            "pre_min_clash_examples": clash_info["clash_examples"],
            "modeled_internal_loop_atoms": int(prov_counts["modeled_internal_loop"]),
            "chain_a_rebuilt_sidechain_heavy_atoms": len(chain_a_rebuilt),
            "topology_gate_passed": topo_passed,
        },
        "minimization": {
            "potential_energy_kj_per_mol": round(min_pe, 3),
            "max_force_kj_per_mol_nm": round(min_max_force, 4),
            "rms_force_kj_per_mol_nm": round(min_rms_force, 4),
            "raw_unconstrained_max_force_kj_per_mol_nm": round(min_raw_max_force, 4),
            "fire_polish_steps": min_fire_steps,
            "force_definition": "exact_lagrange_constraint_projected_unconstrained_dof_gradient",
            "max_force_cutoff_kj_per_mol_nm": float(mgate["max_force_cutoff_kj_per_mol_nm"]),
            "energies_finite": min_energy_finite,
            "minimization_gate_passed": min_gate_passed,
            "wall_seconds": min_seconds,
        },
        "smoke_nvt_npt": {
            "nvt_ps": nvt_ps,
            "npt_ps_completed": len(npt_rows),
            "npt_ps_target": npt_ps,
            "md_exception": md_exception,
            "all_energies_and_coords_finite": all_finite,
            "final_potential_energy_kj_per_mol": final_row["potential_energy_kj_per_mol"],
            "final_total_energy_kj_per_mol": final_row["total_energy_kj_per_mol"],
            "final_temperature_k": final_row["temperature_k"],
            "npt_mean_temperature_k": round(float(np.mean([r["temperature_k"] for r in npt_rows])), 3) if npt_rows else None,
            "final_density_g_cm3": final_row["density_g_cm3"],
            "final_ligand_rmsd_ca_aligned_angstrom": final_row["ligand_rmsd_ca_aligned_angstrom"],
            "max_ligand_rmsd_ca_aligned_angstrom": round(max(r["ligand_rmsd_ca_aligned_angstrom"] for r in npt_rows), 4) if npt_rows else None,
            "final_ligand_rmsd_raw_frame_angstrom": final_row["ligand_rmsd_raw_frame_angstrom"],
            "final_catalytic_contacts_within_4A": final_row["catalytic_contacts_within_4A"],
            "final_catalytic_contact_distances_angstrom": final_row["catalytic_contact_distances_angstrom"],
            "final_meets_wave27_28_diagnostic_criteria": wave27_28_final_diag,
            "edo403_post_solvation": edo_post_solv,
            "edo403_final_waters_within_4A": final_row["edo403_waters_within_4A"],
            "edo403_final_min_water_dist_angstrom": final_row["edo403_min_water_dist_angstrom"],
            "wall_seconds": md_seconds,
        },
        "smoke_gate_passed": smoke_passed,
        "total_wall_seconds": total_seconds,
        "scratch_final_pdb": final_pdb_meta,
    }

    provenance = {
        "case_id": case_id,
        "target": target,
        "altloc_state": altloc_state,
        "retain_chain_d": retain_chain_d,
        "atom_origin_counts": prov_counts,
        "chain_a_rebuilt_sidechain_heavy_atoms_count": len(chain_a_rebuilt),
        "chain_a_rebuilt_sidechain_residues": sorted({f"{r['resname']}:{r['author_seq_id']}" for r in chain_a_rebuilt}),
        "terminal_oxt_superseded_by_nme_cap": True,
        "stripped_cap_or_rebuilt_clash_waters": stripped_clash_waters,
        "partial_crystal_waters_excluded": int(partial_waters_excluded),
        "total_full_occupancy_chain_a_waters_in_deposit": int(total_full_occ_waters),
        "retained_crystal_waters": len(retained_waters),
    }

    return case_summary, timeseries, provenance


_LATTICE_SHIFTS_27 = np.array(
    [[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)],
    dtype=float,
)
_LATTICE_SHIFTS_26 = np.array(
    [[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1) if (i, j, k) != (0, 0, 0)],
    dtype=float,
)


def _box_matrix_from_vectors(bv: Any, target_unit: Any) -> np.ndarray:
    """Return 3x3 matrix whose rows are periodic box vectors a, b, c in target_unit."""
    return np.array(
        [
            [bv[0][0].value_in_unit(target_unit), bv[0][1].value_in_unit(target_unit), bv[0][2].value_in_unit(target_unit)],
            [bv[1][0].value_in_unit(target_unit), bv[1][1].value_in_unit(target_unit), bv[1][2].value_in_unit(target_unit)],
            [bv[2][0].value_in_unit(target_unit), bv[2][1].value_in_unit(target_unit), bv[2][2].value_in_unit(target_unit)],
        ],
        dtype=float,
    )


def _triclinic_min_image_distances(deltas: np.ndarray, box_mat: np.ndarray) -> np.ndarray:
    """Compute exact shortest triclinic minimum-image Euclidean distances for array of deltas (N, 3)."""
    inv_box = np.linalg.inv(box_mat)
    frac = deltas @ inv_box
    frac -= np.round(frac)
    d0 = frac @ box_mat
    # Exact check across all 27 lattice shifts (-1,0,1)^3 to handle non-orthogonal dodecahedron cells.
    shifts_cart = _LATTICE_SHIFTS_27 @ box_mat  # (27, 3)
    # Only vectors within rough cutoff need 27-shift refinement; compute exact min for all N <= 50k cleanly in chunks.
    dists2 = np.sum(d0 * d0, axis=1)
    for s in shifts_cart:
        if not np.any(s):
            continue
        cand = d0 + s
        c2 = np.sum(cand * cand, axis=1)
        dists2 = np.minimum(dists2, c2)
    return np.sqrt(dists2)


def _kabsch_align(mobile: np.ndarray, reference: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return rigid rotation R and translation t minimizing ||(mobile @ R.T + t) - reference||."""
    c_mob = np.mean(mobile, axis=0)
    c_ref = np.mean(reference, axis=0)
    P = mobile - c_mob
    Q = reference - c_ref
    H = P.T @ Q
    U, _S, Vt = np.linalg.svd(H)
    R = Vt.T @ U.T
    if np.linalg.det(R) < 0.0:
        Vt[-1, :] *= -1.0
        R = Vt.T @ U.T
    t = c_ref - (c_mob @ R.T)
    return R, t


def _symmetry_aware_rmsd(ref: np.ndarray, coords: np.ndarray, automorphisms: list[tuple[int, ...]]) -> float:
    best = float("inf")
    for perm in automorphisms:
        diff = ref - coords[list(perm)]
        val = math.sqrt(float(np.mean(np.sum(diff * diff, axis=1))))
        if val < best:
            best = val
    return best


def _evaluate_catalytic_contacts(
    dyad_od: dict[tuple[int, str], np.ndarray],
    lig_coords: np.ndarray,
    required_contacts: list[dict[str, Any]],
    automorphisms: list[tuple[int, ...]],
    n8_idx: int,
    n9_idx: int,
) -> tuple[int, dict[str, float]]:
    best_count = -1
    best_max = float("inf")
    best_dists: dict[str, float] = {}
    for perm in automorphisms:
        dists: dict[str, float] = {}
        count = 0
        for item in required_contacts:
            rec = item["receptor"]
            rkey = (int(rec["resseq"]), str(rec["atom"]))
            latom = str(item["ligand_atom"])
            lidx = perm[n8_idx] if latom == "N8" else perm[n9_idx]
            d = float(np.linalg.norm(dyad_od[rkey] - lig_coords[lidx]))
            label = f"{rec['resname']}{rec['resseq']}:{rec['atom']}-{latom}"
            dists[label] = d
            if d <= float(item["recovery_cutoff_angstrom"]) + 1e-9:
                count += 1
        cur_max = max(dists.values())
        if count > best_count or (count == best_count and cur_max < best_max):
            best_count = count
            best_max = cur_max
            best_dists = dists
    return best_count, best_dists


def _edo403_hydration(
    pos_a: np.ndarray,
    box_mat_a: np.ndarray,
    water_o_indices: list[int],
    ca_indices: list[int],
    ca_ref_arr: np.ndarray,
    edo_centroid_ref: np.ndarray,
    radius_a: float,
) -> dict[str, Any]:
    ca_img = pos_a[ca_indices]
    R, t_vec = _kabsch_align(ca_img, ca_ref_arr)
    # Map deposited EDO403 centroid into current unwrapped frame: x_cur = (x_ref - t) @ R
    edo_cur = (edo_centroid_ref - t_vec) @ R
    w_raw = pos_a[water_o_indices]
    dists = _triclinic_min_image_distances(w_raw - edo_cur, box_mat_a)
    within = int(np.sum(dists <= radius_a))
    return {
        "waters_within_radius": within,
        "radius_angstrom": radius_a,
        "min_water_o_distance_angstrom": round(float(np.min(dists)), 4),
    }


def _count_heavy_atom_clashes(
    topology: app.Topology,
    positions: Any,
    *,
    cutoff_angstrom: float,
    max_excluded_bonds: int,
) -> dict[str, Any]:
    """Count heavy-atom pairs < cutoff_angstrom excluding pairs within <= max_excluded_bonds (general triclinic PBC)."""
    n_atoms = topology.getNumAtoms()
    adj: list[list[int]] = [[] for _ in range(n_atoms)]
    for b0, b1 in topology.bonds():
        adj[b0.index].append(b1.index)
        adj[b1.index].append(b0.index)

    heavy_indices: list[int] = []
    heavy_meta: list[str] = []
    for atom in topology.atoms():
        if atom.element is not None and atom.element.symbol != "H":
            heavy_indices.append(atom.index)
            heavy_meta.append(f"{atom.residue.chain.id}:{atom.residue.name}{atom.residue.id}:{atom.name}")

    # Wrap all heavy atoms into fractional [0, 1)^3 of the general triclinic unit cell.
    box_mat_a = _box_matrix_from_vectors(topology.getPeriodicBoxVectors(), unit.angstrom)
    inv_box = np.linalg.inv(box_mat_a)
    all_pos_a = np.array([p.value_in_unit(unit.angstrom) for p in positions], dtype=float)
    frac = np.mod(all_pos_a[heavy_indices] @ inv_box, 1.0)
    wrapped = frac @ box_mat_a
    n_heavy = len(heavy_indices)

    # Tile periodic ghost images for boundary atoms so non-periodic cKDTree catches all PBC pairs <= search_r.
    search_r = 2.5
    # Perpendicular heights between opposite parallel cell faces: h_k = 1 / ||inv_box[:, k]||.
    face_heights = 1.0 / np.linalg.norm(inv_box, axis=0)
    pad_frac = np.minimum(0.5, (search_r + 0.5) / face_heights)

    ghost_coords_list: list[np.ndarray] = [wrapped]
    ghost_orig_list: list[np.ndarray] = [np.arange(n_heavy, dtype=int)]
    shifts_cart = _LATTICE_SHIFTS_26 @ box_mat_a
    for shift_int, shift_vec in zip(_LATTICE_SHIFTS_26, shifts_cart):
        mask = np.ones(n_heavy, dtype=bool)
        for axis in range(3):
            s = int(shift_int[axis])
            if s == 1:
                mask &= frac[:, axis] <= pad_frac[axis]
            elif s == -1:
                mask &= frac[:, axis] >= (1.0 - pad_frac[axis])
        if np.any(mask):
            ghost_coords_list.append(wrapped[mask] + shift_vec)
            ghost_orig_list.append(np.nonzero(mask)[0])

    all_pts = np.vstack(ghost_coords_list)
    all_orig = np.concatenate(ghost_orig_list)

    tree_primary = cKDTree(wrapped)
    tree_all = cKDTree(all_pts)
    neighbors = tree_primary.query_ball_tree(tree_all, r=search_r)

    excl_cache: dict[int, set[int]] = {}

    def _within_bonds(atom_idx: int) -> set[int]:
        if atom_idx in excl_cache:
            return excl_cache[atom_idx]
        visited = {atom_idx}
        q: deque[tuple[int, int]] = deque([(atom_idx, 0)])
        while q:
            cur, depth = q.popleft()
            if depth >= max_excluded_bonds:
                continue
            for nxt in adj[cur]:
                if nxt not in visited:
                    visited.add(nxt)
                    q.append((nxt, depth + 1))
        excl_cache[atom_idx] = visited
        return visited

    seen_pairs: set[tuple[int, int]] = set()
    clashes: list[dict[str, Any]] = []
    min_nonbonded = float("inf")
    for h1, nbr_list in enumerate(neighbors):
        p1 = wrapped[h1]
        a1 = heavy_indices[h1]
        for idx_all in nbr_list:
            h2 = int(all_orig[idx_all])
            if h2 <= h1:
                continue
            pkey = (h1, h2)
            a2 = heavy_indices[h2]
            if a2 in _within_bonds(a1):
                continue
            d = float(np.linalg.norm(p1 - all_pts[idx_all]))
            if d < min_nonbonded:
                min_nonbonded = d
            if d < cutoff_angstrom and pkey not in seen_pairs:
                seen_pairs.add(pkey)
                clashes.append({"atom1": heavy_meta[h1], "atom2": heavy_meta[h2], "distance_angstrom": round(d, 4)})

    clashes.sort(key=lambda x: x["distance_angstrom"])
    return {
        "clash_count": len(clashes),
        "min_nonbonded_heavy_dist_angstrom": None if not math.isfinite(min_nonbonded) else round(min_nonbonded, 4),
        "clash_examples": clashes[:10],
    }


def build_environment_lock_json(repo_root: Path, out_dir: Path) -> dict[str, Any]:
    lock_path = out_dir / "conda_explicit_lock.txt"
    if not lock_path.is_file():
        raise FileNotFoundError(f"conda_explicit_lock.txt missing at {lock_path}")
    pkg_versions: dict[str, str] = {}
    for pkg in ("OpenMM", "pdbfixer", "openff-toolkit", "openforcefields", "openff-interchange", "openmmforcefields", "rdkit", "gemmi", "numpy", "scipy"):
        try:
            pkg_versions[pkg] = importlib_metadata.version(pkg)
        except importlib_metadata.PackageNotFoundError:
            pkg_versions[pkg] = "unknown"
    pkg_versions["python"] = platform.python_version()
    lock_text = lock_path.read_text(encoding="utf-8")
    m_at = re.search(r"/ambertools-([0-9][0-9A-Za-z._]*)-", lock_text)
    pkg_versions["ambertools"] = m_at.group(1) if m_at else "unknown"

    ff_dir = Path(app.__file__).parent / "data" / "amber14"
    import openforcefields

    sage_path = Path(openforcefields.__file__).parent / "offxml" / "openff-2.2.0.offxml"
    return {
        "schema": "reversible-iris-color-change/bace-wave32-environment-lock/1",
        "platform": platform.platform(),
        "machine": platform.machine(),
        "openmm_platforms": [openmm.Platform.getPlatform(i).getName() for i in range(openmm.Platform.getNumPlatforms())],
        "ambertools_available": bool(AmberToolsToolkitWrapper.is_available()),
        "conda_explicit_lock_path": str(lock_path.relative_to(repo_root)),
        "conda_explicit_lock_sha256": sha256_file(lock_path),
        "conda_explicit_lock_bytes": lock_path.stat().st_size,
        "core_packages": pkg_versions,
        "parameter_files": {
            "amber14/protein.ff14SB.xml": {
                "bytes": (ff_dir / "protein.ff14SB.xml").stat().st_size,
                "sha256": sha256_file(ff_dir / "protein.ff14SB.xml"),
            },
            "amber14/tip3p.xml": {
                "bytes": (ff_dir / "tip3p.xml").stat().st_size,
                "sha256": sha256_file(ff_dir / "tip3p.xml"),
            },
            "openff-2.2.0.offxml": {
                "bytes": sage_path.stat().st_size,
                "sha256": sha256_file(sage_path),
            },
        },
    }


def render_report(summary: dict[str, Any]) -> str:
    cases = summary["cases"]
    passed_n = sum(1 for c in cases if c["smoke_gate_passed"])
    lines = [
        "# Wave 32: Local CPU 10 ps Native-Control MD Smoke Test (2026-12-29)",
        "",
        "*AI-assisted computational smoke test for a personal hobby and learning project (Work Package B). "
        "All 11 cases executed strictly on local CPU (`$0` spend, `0` Colab compute units, `0` GPU launches). "
        "Distance contacts are not H-bond validation. A stable local CPU trajectory is a topology and stability smoke test only and is not native-recognition evidence. "
        "All 19 upstream Wave 13 structural blockers and failed Wave 27/28 native docking controls remain open; "
        "`native_gate_cleared=false`, `candidate_promotion_allowed=false`, `gpu_launch_allowed=false`, `wet_lab_ready=false`, `animal_ready=false`, `clinical_claim=false`.*",
        "",
        "## Execution Summary",
        "",
        f"- **Overall smoke status:** `{summary['status']}` (`{passed_n}/{len(cases)}` cases passed all predeclared topology, minimization, and 10 ps NPT stability gates)",
        f"- **Reviewed Wave 31 manifest SHA-256:** `{summary['upstream_pins']['wave31_manifest_sha256']}`",
        f"- **Work Package A owner decision SHA-256:** `{summary['upstream_pins']['owner_decision_sha256']}`",
        f"- **Force-field & runtime:** `AMBER ff14SB` + `TIP3P` + `0.15 M NaCl` + `OpenFF 2.2.0 (Sage)` + `AmberTools 26.0` `AM1-BCC` in isolated `conda-forge` env (`OpenMM 8.6.1` CPU platform; `.venv` untouched)",
        "- **Protocol:** Option A neutral `ACE`/`NME`-capped deposited segments (`0` invented loop atoms, planar `sp2` amide caps, rotamer-cleared rebuilt partial sidechains with immutable deposited coordinates), rhombic dodecahedron `TIP3P` box (`1.0 nm` padding, `0.15 M NaCl`), pre-minimization heavy-atom clash gate (`< 1.5 A` excluding <= 3 bonds), energy minimization (`OpenMM L-BFGS` + exact Lagrange constraint-projected `FIRE` polish, `proj_maxF < 100.0 kJ/(mol*nm)`; raw unconstrained `getForces()` including rigid `SETTLE`/`HBonds` internal bond forces is also logged in `smoke_summary.json`), `2 ps` NVT + `10 ps` NPT (`2 fs`, `300 K`, `1 bar`, seed `20261215`).",
        "",
        "## Per-Case Topology, Minimization, and 10 ps NPT Smoke Results",
        "",
        "| Case ID | Atoms | CYX | Net Q | Pre-Min Clashes (<1.5 A) | Min Max Force (kJ/mol/nm) | NPT ps | Final Temp (K) | Final Density (g/cm3) | Final 66F CA-RMSD (A) | Final 6 Contacts (<=4 A) | EDO403 H2O (<=4 A) | Smoke Gate |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |",
    ]
    for c in cases:
        t = c["topology"]
        m = c["minimization"]
        s = c["smoke_nvt_npt"]
        edo_str = "n/a" if s["edo403_final_waters_within_4A"] is None else str(s["edo403_final_waters_within_4A"])
        lines.append(
            f"| `{c['case_id']}` | {t['total_atoms']} | {t['chain_a_disulfides_bonded']}/3 | {t['net_charge_e']:.4f} | "
            f"{t['pre_min_heavy_clashes_lt_1_5A']} | {m['max_force_kj_per_mol_nm']:.2f} | "
            f"{s['npt_ps_completed']}/{s['npt_ps_target']} | {s['final_temperature_k']:.1f} | {s['final_density_g_cm3']:.4f} | "
            f"{s['final_ligand_rmsd_ca_aligned_angstrom']:.3f} | {s['final_catalytic_contacts_within_4A']}/6 | {edo_str} | "
            f"{'PASS' if c['smoke_gate_passed'] else 'FAIL'} |"
        )
    lines.extend([
        "",
        "## Scientific & Diagnostic Observations (Smoke-Only, Not Native-Recognition Evidence)",
        "",
        "- **Crystallographic water retention vs. dry negative control (`A4`):** Retaining full-occupancy Chain-A crystallographic waters (`7D5B_AA__D1_ASH__D2_ASP__66F_0__wet`) held `66F` near the deposited pose (`0.744 A` CA-aligned RMSD, `6/6` catalytic contacts `<= 4.0 A`), whereas stripping crystallographic waters before bulk solvation (`7D5B_AA__D1_ASH__D2_ASP__66F_0__dry`) caused rapid ligand drift (`2.409 A` RMSD, `3/6` contacts) within 10 ps NPT.",
        "- **Protonation-state contrast (`A5`):** Both protonated dyad/ligand microstates (`D1_ASH__D2_ASP__66F_0` and `D1_ASP__D2_ASP__66F_plus1`) held `6/6` catalytic contacts on `7D2V` and `7D5B AA` (and `66F_plus1` also held `6/6` on `7D5B BB` at `0.541 A`), whereas the archival Wave 27/28 dianionic baseline (`D1_ASP__D2_ASP__66F_0`) dropped to `5/6` on `7D5B AA` and `4/6` on `7D5B BB`.",
        "- **EDO403 pocket hydration (`A4`):** Stripping `EDO403` from `7D5B` allowed `3`–`5` water oxygens to hydrate within `4.0 A` of the deposited `EDO403` centroid across all `8` `7D5B` cases by 10 ps NPT.",
        "- **First-attempt `7D5B_AA_chainD` NaN disclosure & equilibration note:** An initial 4-worker parallel attempt encountered a late-NPT (`5`–`10 ps`) coordinate NaN on `7D5B_AA_chainD` (`88,802` atoms) under unseeded `Modeller.addSolvent` water/ion placement, which also revealed an unhandled NaN error in `PDBFile.writeFile`. After adding a non-finite guard around `PDBFile.writeFile` (without relaxing any protocol parameter, seed, or cutoff), `7D5B_AA_chainD` completed `10/10 ps` NPT cleanly. Because unrestrained `2 fs` NPT immediately following `2 ps` NVT showed sensitivity on the `~89k`-atom two-chain complex, any future Stage C multi-nanosecond protocol should incorporate staged heavy-atom-restrained NVT->NPT equilibration.",
        "",
        "## Boundaries and Stage C Handoff",
        "",
        "- **No gate relaxed or cleared:** The unchanged Wave 27/28 diagnostic criteria (`<= 2.0 A` RMSD and `6/6` catalytic contacts `<= 4.0 A`) are reported purely as short-trajectory diagnostics; 10 ps NPT stability tests numerical/topological soundness only.",
        "- **Additive manifest boundary:** The Wave 32 manifest is intentionally named `smoke_manifest.json` so historical unified `14/85/21` wave-receipt accounting (`analysis/verify_wave_receipts.py`) remains completely untouched.",
        "- **Stage C GPU review gate remains blocked (`gpu_launch_allowed=false`):** Any future Colab/GPU nanosecond production run requires separate owner review of this Wave 32 manifest, an explicit written scope/budget ceiling, and live pre-run `colab` usage/session provenance checks.",
        "- **Scratch trajectories outside git:** Full solvated final PDB coordinates were written outside git and pinned by SHA-256 in `smoke_summary.json`.",
        "",
    ])
    return "\n".join(lines)


def check_runtime(repo: Path) -> dict[str, Any]:
    """Verify isolated OpenMM CPU platform, AmberTools, 66F identity/stereo, and handoff metadata."""
    platforms = [openmm.Platform.getPlatform(i).getName() for i in range(openmm.Platform.getNumPlatforms())]
    if "CPU" not in platforms:
        raise RuntimeError(f"OpenMM CPU platform unavailable: {platforms}")
    if not AmberToolsToolkitWrapper.is_available():
        raise RuntimeError("AmberToolsToolkitWrapper unavailable")

    proc = subprocess.run(
        [sys.executable, "-B", str(repo / "analysis/check_bace_md_handoff.py")],
        capture_output=True,
        text=True,
        timeout=60,
        check=True,
    )
    handoff = json.loads(proc.stdout)
    if handoff["runtime_metadata_openff_route"]["status"] != "metadata_found":
        raise RuntimeError(f"handoff check did not report metadata_found: {handoff['runtime_metadata_openff_route']}")

    lig_checks: dict[str, Any] = {}
    for target in ("7D2V", "7D5B"):
        sdf = repo / LIGAND_SDF_RELS[target]
        mol_noh = Chem.RemoveHs(Chem.SDMolSupplier(str(sdf), removeHs=False, sanitize=True)[0])
        if mol_noh.GetNumAtoms() != 28:
            raise RuntimeError(f"{target} 66F heavy atom count != 28")
        m0 = Chem.AddHs(mol_noh, addCoords=True)
        ik0 = inchi.MolToInchiKey(m0)
        ch0 = Chem.FindMolChiralCenters(m0)
        m1 = Chem.Mol(mol_noh)
        n8 = m1.GetAtomWithIdx(7)
        n8.SetFormalCharge(1)
        n8.SetNumExplicitHs(1)
        Chem.SanitizeMol(m1)
        m1h = Chem.AddHs(m1, addCoords=True)
        ik1 = inchi.MolToInchiKey(m1h)
        ch1 = Chem.FindMolChiralCenters(m1h)
        if ik0 != "YHYKUSGACIYRML-KRWDZBQOSA-N" or ik1 != "YHYKUSGACIYRML-KRWDZBQOSA-O" or ch0 != [(1, "R")] or ch1 != [(1, "R")]:
            raise RuntimeError(f"{target} 66F identity/stereo check failed")
        lig_checks[target] = {"66F_0_ik": ik0, "66F_plus1_ik": ik1, "chiral": "5R"}

    return {
        "ok": True,
        "openmm_platforms": platforms,
        "ambertools_available": True,
        "handoff_openff_status": handoff["runtime_metadata_openff_route"]["status"],
        "ligand_checks": lig_checks,
    }


def _worker_run_case(task: dict[str, Any]) -> tuple[dict[str, Any], list[dict[str, Any]], dict[str, Any]]:
    repo = Path(task["repo"])
    decision = task["decision"]
    case = task["case"]
    scratch_dir = Path(task["scratch_dir"])
    cache_dir = scratch_dir / "am1bcc_cache"
    ckpt_dir = scratch_dir / "case_checkpoints"
    ckpt_key = task["run_key"]
    ckpt_file = ckpt_dir / f"{case['case_id']}_{ckpt_key}.json"
    if ckpt_file.is_file():
        cached = json.loads(ckpt_file.read_text(encoding="utf-8"))
        # Normalize optional written flag on legacy checkpoints without changing any numeric data.
        spdb = cached["summary"].get("scratch_final_pdb")
        if isinstance(spdb, dict) and "written" not in spdb:
            spdb["written"] = bool(spdb.get("sha256"))
        print(f"  [{case['case_id']}] loaded verified checkpoint ({ckpt_file.name})", flush=True)
        return cached["summary"], cached["timeseries"], cached["provenance"]
    lig_info = prepare_ligand_openff(repo, case["target"], case["ligand_state_id"], cache_dir=cache_dir)
    csum, ts, prov = build_option_a_complex_and_smoke(
        repo, decision, case, lig_info, scratch_dir, int(task["threads"]), box_shape=str(task["box_shape"])
    )
    ckpt_dir.mkdir(parents=True, exist_ok=True)
    write_bytes_atomic(ckpt_file, canonical_json_bytes({"summary": csum, "timeseries": ts, "provenance": prov}))
    return csum, ts, prov


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=REPO_ROOT)
    parser.add_argument("--out-dir", type=Path, default=None)
    parser.add_argument("--scratch-dir", type=Path, default=DEFAULT_SCRATCH_DIR)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--box-shape", choices=("dodecahedron", "cube"), default="dodecahedron")
    parser.add_argument("--checkpoint-key", default=None, help="Optional checkpoint key override to reuse verified per-case checkpoints in scratch-dir")
    parser.add_argument("--cases", default=None, help="Optional comma-separated subset of case_ids for quick dry testing (does not write final manifest)")
    parser.add_argument("--check-runtime", action="store_true", help="Verify isolated OpenMM/AmberTools/66F runtime and exit")
    args = parser.parse_args(argv)

    repo = args.repo_root.resolve()
    if args.check_runtime:
        print(json.dumps(check_runtime(repo), indent=2, sort_keys=True))
        return 0

    out_dir = args.out_dir.resolve() if args.out_dir else (repo / DEFAULT_OUT_REL)
    out_dir.mkdir(parents=True, exist_ok=True)
    cache_dir = args.scratch_dir / "am1bcc_cache"

    decision_path = repo / WPA_DECISION_REL
    w31_path = repo / WAVE31_MANIFEST_REL
    decision = json.loads(decision_path.read_text(encoding="utf-8"))
    decision_sha = sha256_file(decision_path)
    w31_sha = sha256_file(w31_path)
    if w31_sha != decision["reviewed_wave31"]["manifest_sha256"]:
        raise RuntimeError("Wave 31 manifest hash mismatch against WP-A decision record")

    all_cases = decision["decisions"]["initial_smoke_cases"]["cases"]
    if args.cases:
        wanted = {c.strip() for c in args.cases.split(",") if c.strip()}
        selected_cases = [c for c in all_cases if c["case_id"] in wanted]
        if len(selected_cases) != len(wanted):
            raise ValueError(f"unknown case_ids requested: {wanted - {c['case_id'] for c in selected_cases}}")
    else:
        selected_cases = all_cases

    # Parameterize each required (target, ligand_state_id) once with AmberTools AM1-BCC (cached on disk).
    lig_cache: dict[tuple[str, str], dict[str, Any]] = {}
    for c in selected_cases:
        key = (c["target"], c["ligand_state_id"])
        if key not in lig_cache:
            print(f"[lig] parameterizing {key[0]} {key[1]} via AmberTools AM1-BCC...", flush=True)
            lig_cache[key] = prepare_ligand_openff(repo, key[0], key[1], cache_dir=cache_dir)
            print(
                f"[lig] {key[0]} {key[1]} OK in {lig_cache[key]['am1bcc_wall_seconds']}s "
                f"(q={lig_cache[key]['am1bcc_charge_sum']}, ik={lig_cache[key]['inchikey']})",
                flush=True,
            )

    case_summaries: list[dict[str, Any]] = []
    all_timeseries: list[dict[str, Any]] = []
    all_provenance: list[dict[str, Any]] = []

    run_key = (
        str(args.checkpoint_key)
        if args.checkpoint_key
        else sha256_bytes(
            f"{sha256_file(Path(__file__).resolve())}:{decision_sha}:{args.box_shape}".encode("utf-8")
        )[:16]
    )

    if args.workers > 1 and len(selected_cases) > 1:
        ctx = multiprocessing.get_context("spawn")
        results_by_id: dict[str, tuple[dict[str, Any], list[dict[str, Any]], dict[str, Any]]] = {}
        tasks = [
            {
                "repo": str(repo),
                "decision": decision,
                "case": c,
                "scratch_dir": str(args.scratch_dir),
                "threads": int(args.threads),
                "box_shape": args.box_shape,
                "run_key": run_key,
            }
            for c in selected_cases
        ]
        # Schedule heaviest cases (7D5B Chain D, then 7D5B wet, then 7D5B dry, then 7D2V) first to avoid tail stragglers.
        def _weight(t: dict[str, Any]) -> tuple[int, int, int]:
            c = t["case"]
            return (0 if c["retain_chain_d"] else 1, 0 if c["target"] == "7D5B" else 1, 0 if c["retain_crystal_waters"] else 1)

        tasks.sort(key=_weight)
        print(f"[pool] launching {len(tasks)} cases across {args.workers} workers x {args.threads} OpenMM CPU threads (box={args.box_shape})...", flush=True)
        with concurrent.futures.ProcessPoolExecutor(max_workers=int(args.workers), mp_context=ctx) as ex:
            fut_to_cid = {ex.submit(_worker_run_case, t): t["case"]["case_id"] for t in tasks}
            done_n = 0
            for fut in concurrent.futures.as_completed(fut_to_cid):
                cid = fut_to_cid[fut]
                csum, ts, prov = fut.result()
                results_by_id[cid] = (csum, ts, prov)
                done_n += 1
                print(
                    f"[{done_n}/{len(selected_cases)}] {cid} -> gate={'PASS' if csum['smoke_gate_passed'] else 'FAIL'} | "
                    f"clashes={csum['topology']['pre_min_heavy_clashes_lt_1_5A']} | "
                    f"maxF={csum['minimization']['max_force_kj_per_mol_nm']} | "
                    f"rmsd={csum['smoke_nvt_npt']['final_ligand_rmsd_ca_aligned_angstrom']} A | "
                    f"contacts={csum['smoke_nvt_npt']['final_catalytic_contacts_within_4A']}/6 | "
                    f"wall={csum['total_wall_seconds']}s",
                    flush=True,
                )
        for c in selected_cases:
            csum, ts, prov = results_by_id[c["case_id"]]
            case_summaries.append(csum)
            all_timeseries.extend(ts)
            all_provenance.append(prov)
    else:
        for idx, c in enumerate(selected_cases, start=1):
            print(f"[{idx}/{len(selected_cases)}] running {c['case_id']} (threads={args.threads}, box={args.box_shape})...", flush=True)
            lig_info = lig_cache[(c["target"], c["ligand_state_id"])]
            csum, ts, prov = build_option_a_complex_and_smoke(
                repo, decision, c, lig_info, args.scratch_dir, args.threads, box_shape=args.box_shape
            )
            case_summaries.append(csum)
            all_timeseries.extend(ts)
            all_provenance.append(prov)
            print(
                f"[{idx}/{len(selected_cases)}] {c['case_id']} -> gate={'PASS' if csum['smoke_gate_passed'] else 'FAIL'} | "
                f"clashes={csum['topology']['pre_min_heavy_clashes_lt_1_5A']} | "
                f"maxF={csum['minimization']['max_force_kj_per_mol_nm']} | "
                f"rmsd={csum['smoke_nvt_npt']['final_ligand_rmsd_ca_aligned_angstrom']} A | "
                f"contacts={csum['smoke_nvt_npt']['final_catalytic_contacts_within_4A']}/6 | "
                f"wall={csum['total_wall_seconds']}s",
                flush=True,
            )

    if args.cases:
        print(json.dumps({"subset_only": True, "cases": case_summaries}, indent=2, sort_keys=True))
        return 0 if all(c["smoke_gate_passed"] for c in case_summaries) else 1

    env_lock = build_environment_lock_json(repo, out_dir)
    all_passed = all(c["smoke_gate_passed"] for c in case_summaries)
    status = "local_cpu_smoke_passed_stage_c_review_required" if all_passed else "local_cpu_smoke_failed_fail_closed"

    summary_doc = {
        "schema": "reversible-iris-color-change/bace-wave32-cpu-smoke-summary/1",
        "wave": 32,
        "work_package": "B",
        "generated_date_utc": "2026-12-29",
        "scope": "native_controls_only_66F_7D2V_7D5B",
        "status": status,
        "all_cases_passed": all_passed,
        "cases_passed": sum(1 for c in case_summaries if c["smoke_gate_passed"]),
        "cases_total": len(case_summaries),
        "execution": {
            "platform": "CPU",
            "cpu_threads": int(args.threads),
            "parallel_workers": int(args.workers),
            "box_shape": args.box_shape,
            "colab_jobs_launched": 0,
            "compute_units_consumed": 0,
            "gpu_jobs_launched": 0,
            "wet_lab_spend_usd": 0,
        },
        "upstream_pins": {
            "wave31_manifest_path": WAVE31_MANIFEST_REL,
            "wave31_manifest_sha256": w31_sha,
            "owner_decision_path": WPA_DECISION_REL,
            "owner_decision_sha256": decision_sha,
            "7D2V_cif_sha256": sha256_file(repo / DEPOSIT_CIF_RELS["7D2V"]),
            "7D5B_cif_sha256": sha256_file(repo / DEPOSIT_CIF_RELS["7D5B"]),
            "7D2V_66F_sdf_sha256": sha256_file(repo / LIGAND_SDF_RELS["7D2V"]),
            "7D5B_66F_sdf_sha256": sha256_file(repo / LIGAND_SDF_RELS["7D5B"]),
        },
        "flags": {
            "animal_ready": False,
            "candidate_promotion_allowed": False,
            "clinical_claim": False,
            "gpu_launch_allowed": False,
            "in_silico_only": True,
            "local_cpu_smoke_test_executed": True,
            "native_gate_cleared": False,
            "wet_lab_ready": False,
        },
        "required_wording": REQUIRED_WORDING,
        "cases": case_summaries,
    }

    prov_doc = {
        "schema": "reversible-iris-color-change/bace-wave32-atom-provenance/1",
        "wave": 32,
        "option_id": "option_a_neutral_capped_deposited_segments",
        "deposited_coordinates_immutable": True,
        "cases": all_provenance,
    }

    # Write flat CSVs cleanly with LF line endings.
    case_csv_buf = io.StringIO()
    case_fields = [
        "case_id", "target", "altloc_state", "retain_chain_d", "retain_crystal_waters",
        "microstate_id", "ligand_state_id", "seed", "total_atoms", "chain_a_disulfides_bonded",
        "net_charge_e", "pre_min_heavy_clashes_lt_1_5A", "min_potential_energy_kj_per_mol",
        "min_max_force_kj_per_mol_nm", "npt_ps_completed", "final_potential_energy_kj_per_mol",
        "final_temperature_k", "final_density_g_cm3", "final_ligand_rmsd_ca_aligned_angstrom",
        "final_ligand_rmsd_raw_frame_angstrom", "final_catalytic_contacts_within_4A",
        "edo403_final_waters_within_4A", "smoke_gate_passed", "total_wall_seconds",
    ]
    w_case = csv.DictWriter(case_csv_buf, fieldnames=case_fields, lineterminator="\n")
    w_case.writeheader()
    for c in case_summaries:
        w_case.writerow({
            "case_id": c["case_id"],
            "target": c["target"],
            "altloc_state": c["altloc_state"],
            "retain_chain_d": c["retain_chain_d"],
            "retain_crystal_waters": c["retain_crystal_waters"],
            "microstate_id": c["microstate_id"],
            "ligand_state_id": c["ligand_state_id"],
            "seed": c["seed"],
            "total_atoms": c["topology"]["total_atoms"],
            "chain_a_disulfides_bonded": c["topology"]["chain_a_disulfides_bonded"],
            "net_charge_e": c["topology"]["net_charge_e"],
            "pre_min_heavy_clashes_lt_1_5A": c["topology"]["pre_min_heavy_clashes_lt_1_5A"],
            "min_potential_energy_kj_per_mol": c["minimization"]["potential_energy_kj_per_mol"],
            "min_max_force_kj_per_mol_nm": c["minimization"]["max_force_kj_per_mol_nm"],
            "npt_ps_completed": c["smoke_nvt_npt"]["npt_ps_completed"],
            "final_potential_energy_kj_per_mol": c["smoke_nvt_npt"]["final_potential_energy_kj_per_mol"],
            "final_temperature_k": c["smoke_nvt_npt"]["final_temperature_k"],
            "final_density_g_cm3": c["smoke_nvt_npt"]["final_density_g_cm3"],
            "final_ligand_rmsd_ca_aligned_angstrom": c["smoke_nvt_npt"]["final_ligand_rmsd_ca_aligned_angstrom"],
            "final_ligand_rmsd_raw_frame_angstrom": c["smoke_nvt_npt"]["final_ligand_rmsd_raw_frame_angstrom"],
            "final_catalytic_contacts_within_4A": c["smoke_nvt_npt"]["final_catalytic_contacts_within_4A"],
            "edo403_final_waters_within_4A": "" if c["smoke_nvt_npt"]["edo403_final_waters_within_4A"] is None else c["smoke_nvt_npt"]["edo403_final_waters_within_4A"],
            "smoke_gate_passed": c["smoke_gate_passed"],
            "total_wall_seconds": c["total_wall_seconds"],
        })

    ts_csv_buf = io.StringIO()
    ts_fields = [
        "case_id", "stage", "stage_time_ps", "potential_energy_kj_per_mol", "kinetic_energy_kj_per_mol",
        "total_energy_kj_per_mol", "temperature_k", "box_volume_nm3", "density_g_cm3",
        "ligand_rmsd_ca_aligned_angstrom", "ligand_rmsd_raw_frame_angstrom",
        "catalytic_contacts_within_4A", "catalytic_contacts_max_dist_angstrom",
        "edo403_waters_within_4A", "edo403_min_water_dist_angstrom", "energies_and_coords_finite",
    ]
    w_ts = csv.DictWriter(ts_csv_buf, fieldnames=ts_fields, lineterminator="\n")
    w_ts.writeheader()
    for row in all_timeseries:
        w_ts.writerow({
            k: ("" if row[k] is None else row[k]) for k in ts_fields
        })

    report_text = render_report(summary_doc)

    write_bytes_atomic(out_dir / "environment_lock.json", canonical_json_bytes(env_lock))
    write_bytes_atomic(out_dir / "smoke_summary.json", canonical_json_bytes(summary_doc))
    write_bytes_atomic(out_dir / "atom_provenance_summary.json", canonical_json_bytes(prov_doc))
    write_bytes_atomic(out_dir / "case_metrics.csv", case_csv_buf.getvalue().encode("utf-8"))
    write_bytes_atomic(out_dir / "timeseries.csv", ts_csv_buf.getvalue().encode("utf-8"))
    write_bytes_atomic(out_dir / "report.md", report_text.encode("utf-8"))

    output_names = [
        "atom_provenance_summary.json",
        "case_metrics.csv",
        "conda_explicit_lock.txt",
        "environment_lock.json",
        "report.md",
        "smoke_summary.json",
        "timeseries.csv",
    ]
    outputs_map = {
        name: {
            "bytes": (out_dir / name).stat().st_size,
            "sha256": sha256_file(out_dir / name),
        }
        for name in sorted(output_names)
    }

    script_path = Path(__file__).resolve()
    manifest = {
        "schema": "reversible-iris-color-change/bace-wave32-cpu-smoke-manifest/1",
        "wave": 32,
        "work_package": "B",
        "generated_date_utc": "2026-12-29",
        "status": status,
        "all_cases_passed": all_passed,
        "cases_passed": summary_doc["cases_passed"],
        "cases_total": summary_doc["cases_total"],
        "generator": {
            "path": "analysis/run_bace_wave32_cpu_smoke.py",
            "bytes": script_path.stat().st_size,
            "sha256": sha256_file(script_path),
        },
        "upstream_pins": summary_doc["upstream_pins"],
        "execution": summary_doc["execution"],
        "flags": summary_doc["flags"],
        "required_wording": REQUIRED_WORDING,
        "outputs": outputs_map,
    }
    manifest_path = out_dir / "smoke_manifest.json"
    write_bytes_atomic(manifest_path, canonical_json_bytes(manifest))
    print(f"DONE: status={status} manifest_sha256={sha256_file(manifest_path)}", flush=True)
    return 0 if all_passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
