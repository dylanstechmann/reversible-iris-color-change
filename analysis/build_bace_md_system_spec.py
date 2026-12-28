#!/usr/bin/env python3
"""Offline Wave 31 draft native-control MD system specification and protonation audit."""
from __future__ import annotations

import argparse
import hashlib
import io
import json
import logging
import math
import os
import re
import sys
import tempfile
from pathlib import Path
from typing import Any

if __package__:
    from .wave_common import offline_guard, safe_relative_path
else:
    from wave_common import offline_guard, safe_relative_path


SPEC_SCHEMA_ID = "reversible-iris-color-change/bace-md-system-spec/1"
MAPS_SCHEMA_ID = "reversible-iris-color-change/bace-md-residue-maps/1"
PROTONATION_SCHEMA_ID = "reversible-iris-color-change/bace-md-protonation-audit/1"
MANIFEST_SCHEMA_ID = "reversible-iris-color-change/bace-md-system-spec-manifest/1"

default_out_rel = "analysis/bace-wave31-md-system-spec-run-2026-12-28"
script_rel = "analysis/build_bace_md_system_spec.py"

PINNED_INPUTS: tuple[dict[str, Any], ...] = (
    {
        "role": "wave29_receipt",
        "path": "analysis/bace-wave29-native-recognition-audit-run-2026-12-25/receipt.json",
        "bytes": 3129,
        "sha256": "f55eab20d4a4b15e71e9671fc2d59acf5d5ea086c44291a04f2a26bae6d823ae",
    },
    {
        "role": "wave30_preflight",
        "path": "analysis/bace-wave30-md-preflight-run-2026-12-28/preflight.json",
        "bytes": 3351,
        "sha256": "17d7b85d38436f687bce5a9245ac3df8eb707df17b9b95c92645b405c74fba26",
    },
    {
        "role": "bace1_deposit",
        "path": "analysis/bace-pair-readiness-run-2026-12-15/raw/structures/7D2V.cif",
        "bytes": 393421,
        "sha256": "2ae0b06b2f2f787eb5e6e1c1daea7b858e239c47c68c5179e345d6b17ae9735c",
    },
    {
        "role": "bace2_deposit",
        "path": "analysis/bace-pair-readiness-run-2026-12-15/raw/structures/7D5B.cif",
        "bytes": 522054,
        "sha256": "0e65b557e095a3b19adcee48d97f87897c329ea953090bcba555d30331098f6f",
    },
    {
        "role": "bace1_native_ligand_sdf",
        "path": "analysis/bace-pair-readiness-run-2026-12-15/reference-poses/7D2V_66F.sdf",
        "bytes": 2447,
        "sha256": "ff026450faa07cba75e3541347a2061e70ca757ec009939c1e5ed33dee3dc946",
    },
    {
        "role": "bace2_native_ligand_sdf",
        "path": "analysis/bace-pair-readiness-run-2026-12-15/reference-poses/7D5B_66F.sdf",
        "bytes": 2447,
        "sha256": "43670fc866441d40e64bc415c68ebfb4837d641dedd8c2b23652b537115dc037",
    },
    {
        "role": "wave28_aa_pdb2pqr_log",
        "path": "analysis/bace-wave28-four-state-control-run-2026-12-25/native_controls/smoke/7D5B_AA_pdb2pqr.log",
        "bytes": 13653,
        "sha256": "2a3e5a30d624404d4a6c83edbe5ac64d35131bc835024a09c051bd5c49fb150a",
    },
)

TARGETS: dict[str, dict[str, Any]] = {
    "7D2V": {
        "protein": "BACE1",
        "uniprot_accession": "P56817",
        "dyad_author": (32, 228),
        "cif_role": "bace1_deposit",
        "sdf_role": "bace1_native_ligand_sdf",
        "rcsb_url": "https://www.rcsb.org/structure/7D2V",
        "uniprot_url": "https://www.uniprot.org/uniprotkb/P56817",
        "binding_site_altlocs": (),
        "second_shell_altlocs": (),
    },
    "7D5B": {
        "protein": "BACE2",
        "uniprot_accession": "Q9Y5Z0",
        "dyad_author": (48, 241),
        "cif_role": "bace2_deposit",
        "sdf_role": "bace2_native_ligand_sdf",
        "rcsb_url": "https://www.rcsb.org/structure/7D5B",
        "uniprot_url": "https://www.uniprot.org/uniprotkb/Q9Y5Z0",
        "binding_site_altlocs": (134, 245),
        "second_shell_altlocs": (168, 320),
    },
}

STD_HEAVY_ATOMS: dict[str, frozenset[str]] = {
    "ALA": frozenset({"N", "CA", "C", "O", "CB"}),
    "ARG": frozenset({"N", "CA", "C", "O", "CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"}),
    "ASN": frozenset({"N", "CA", "C", "O", "CB", "CG", "OD1", "ND2"}),
    "ASP": frozenset({"N", "CA", "C", "O", "CB", "CG", "OD1", "OD2"}),
    "CYS": frozenset({"N", "CA", "C", "O", "CB", "SG"}),
    "GLN": frozenset({"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "NE2"}),
    "GLU": frozenset({"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "OE2"}),
    "GLY": frozenset({"N", "CA", "C", "O"}),
    "HIS": frozenset({"N", "CA", "C", "O", "CB", "CG", "ND1", "CD2", "CE1", "NE2"}),
    "ILE": frozenset({"N", "CA", "C", "O", "CB", "CG1", "CG2", "CD1"}),
    "LEU": frozenset({"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2"}),
    "LYS": frozenset({"N", "CA", "C", "O", "CB", "CG", "CD", "CE", "NZ"}),
    "MET": frozenset({"N", "CA", "C", "O", "CB", "CG", "SD", "CE"}),
    "PHE": frozenset({"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"}),
    "PRO": frozenset({"N", "CA", "C", "O", "CB", "CG", "CD"}),
    "SER": frozenset({"N", "CA", "C", "O", "CB", "OG"}),
    "THR": frozenset({"N", "CA", "C", "O", "CB", "OG1", "CG2"}),
    "TRP": frozenset({"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"}),
    "TYR": frozenset({"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"}),
    "VAL": frozenset({"N", "CA", "C", "O", "CB", "CG1", "CG2"}),
}

ABSENT_INS = frozenset({".", "?"})
REQUIRED_REPORT_SENTENCE = "Distance contacts are not H-bond validation."
BBN_WARN_RE = re.compile(r"Missing atoms or failed protonation for ([A-Z]{3})\s+(-?\d+)\s+([A-Z])\s+\(BBN\)")
MISSING_ATOM_RE = re.compile(r"WARNING:Missing atom ([A-Z0-9]+) in residue ([A-Z]{3}) A (-?\d+)")


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def canonical_json_bytes(obj: Any) -> bytes:
    return (json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=True, allow_nan=False) + "\n").encode("ascii")


def _unique_object_pairs(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for key, value in pairs:
        if key in out:
            raise ValueError(f"duplicate JSON key: {key!r}")
        out[key] = value
    return out


def parse_strict_json(data: bytes) -> Any:
    def _reject_constant(token: str) -> Any:
        raise ValueError(f"non-finite JSON constant rejected: {token!r}")

    return json.loads(
        data.decode("utf-8"),
        object_pairs_hook=_unique_object_pairs,
        parse_constant=_reject_constant,
    )


def archive_path(root: Path, rel: str) -> Path:
    resolved = safe_relative_path(root, rel, label="wave31 input")
    if resolved != root.resolve() / rel:
        raise ValueError(f"{rel}: symlinked paths are not accepted")
    return resolved


def read_bounded(root: Path, rel: str, byte_limit: int) -> bytes:
    path = archive_path(root, rel)
    if not path.is_file():
        raise ValueError(f"{rel}: expected a regular file")
    with path.open("rb") as stream:
        data = stream.read(byte_limit + 1)
    if len(data) > byte_limit:
        raise ValueError(f"{rel}: exceeds byte limit {byte_limit}")
    return data


def stage_pinned_inputs(repo: Path, staging: Path) -> dict[str, tuple[Path, bytes, dict[str, Any]]]:
    staged: dict[str, tuple[Path, bytes, dict[str, Any]]] = {}
    for pin in PINNED_INPUTS:
        rel, size, expected_sha = pin["path"], pin["bytes"], pin["sha256"]
        data = read_bounded(repo, rel, size)
        if len(data) != size or sha256_bytes(data) != expected_sha:
            raise ValueError(f"{rel}: size or SHA-256 differs from pinned expectation")
        dest = staging / rel
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(data)
        staged[pin["role"]] = (dest, data, dict(pin))
    return staged


def min_atom_distance(
    atoms_a: list[tuple[str, Any]],
    atoms_b: list[tuple[str, Any]],
) -> tuple[float, list[str]]:
    best = float("inf")
    pair = ["", ""]
    for name_a, pos_a in atoms_a:
        for name_b, pos_b in atoms_b:
            dist = pos_a.dist(pos_b)
            if dist < best:
                best = dist
                pair = [name_a, name_b]
    if not math.isfinite(best):
        raise ValueError("empty atom set in distance computation")
    return round(best, 4), pair


def _only(rows: list[Any], label: str) -> Any:
    if len(rows) != 1:
        raise ValueError(f"expected exactly one {label}, found {len(rows)}")
    return rows[0]


def inspect_target_structure(
    cif_path: Path,
    cif_bytes: bytes,
    pdb_id: str,
    preflight_target: dict[str, Any],
) -> tuple[dict[str, Any], dict[str, Any]]:
    import gemmi

    cfg = TARGETS[pdb_id]
    doc = gemmi.cif.read_string(cif_bytes)
    block = doc.sole_block()
    if block.name.upper() != pdb_id:
        raise ValueError(f"{pdb_id}: unexpected mmCIF block name {block.name!r}")

    scheme: dict[int, tuple[int, str]] = {}
    for chain, label, mon_id, auth, strand, ins in block.find(
        "_pdbx_poly_seq_scheme.",
        ["asym_id", "seq_id", "mon_id", "pdb_seq_num", "pdb_strand_id", "pdb_ins_code"],
    ):
        if chain != "A":
            continue
        pos = int(label)
        if strand != "A" or ins not in ABSENT_INS or pos in scheme:
            raise ValueError(f"{pdb_id}: unsupported chain-A residue numbering at {label}")
        scheme[pos] = (int(auth), mon_id)
    if (
        not scheme
        or set(scheme) != set(range(1, len(scheme) + 1))
        or any(scheme[i + 1][0] != scheme[i][0] + 1 for i in range(1, len(scheme)))
    ):
        raise ValueError(f"{pdb_id}: invalid chain-A polymer sequence scheme")

    _, ref_id, ref_acc, first, last, db_first, db_last, auth_first, auth_last = _only(
        [
            list(row)
            for row in block.find(
                "_struct_ref_seq.",
                [
                    "pdbx_strand_id", "ref_id", "pdbx_db_accession",
                    "seq_align_beg", "seq_align_end", "db_align_beg", "db_align_end",
                    "pdbx_auth_seq_align_beg", "pdbx_auth_seq_align_end",
                ],
            )
            if row[0] == "A"
        ],
        f"{pdb_id} chain-A UniProt alignment",
    )
    _, ref_db, ref_db_acc, ref_begin = _only(
        [
            list(row)
            for row in block.find(
                "_struct_ref.",
                ["id", "db_name", "pdbx_db_accession", "pdbx_align_begin"],
            )
            if row[0] == ref_id
        ],
        f"{pdb_id} _struct_ref record",
    )
    start, end, db_start, db_end = map(int, (first, last, db_first, db_last))
    if (
        ref_db != "UNP"
        or ref_acc != cfg["uniprot_accession"]
        or ref_db_acc != cfg["uniprot_accession"]
        or int(ref_begin) != db_start
        or db_end - db_start != end - start
        or (int(auth_first), int(auth_last)) != (scheme[start][0], scheme[end][0])
    ):
        raise ValueError(f"{pdb_id}: reference alignment inconsistent with scheme")

    res_high_vals = list(block.find_values("_refine.ls_d_res_high"))
    ph_vals = list(block.find_values("_exptl_crystal_grow.pH"))
    resolution_angstrom = round(float(res_high_vals[0]), 4) if res_high_vals and res_high_vals[0] not in ABSENT_INS else None
    crystallization_ph = round(float(ph_vals[0]), 2) if ph_vals and ph_vals[0] not in ABSENT_INS else None

    st = gemmi.read_structure(str(cif_path))
    model = st[0]
    ch_a = model["A"]
    polymer_by_auth = {res.seqid.num: res for res in ch_a.get_polymer()}
    lig_66f = _only([r for r in ch_a.get_ligands() if r.name == "66F"], f"{pdb_id} chain-A 66F")
    lig_atoms = [(f"66F:{a.name}", a.pos) for a in lig_66f if a.occ > 0 and not a.is_hydrogen()]
    if len(lig_atoms) != 28:
        raise ValueError(f"{pdb_id}: expected 28 heavy atoms in 66F, found {len(lig_atoms)}")

    dyad_atoms: list[tuple[str, Any]] = []
    for auth in cfg["dyad_author"]:
        res = polymer_by_auth[auth]
        for atom in res:
            if atom.occ > 0 and not atom.is_hydrogen():
                dyad_atoms.append((f"{res.name}{auth}:{atom.name}", atom.pos))

    # Disulfide and metal coordination bonds from _struct_conn
    disulfides: list[dict[str, Any]] = []
    disulfide_partner: dict[int, int] = {}
    metal_coordinations: list[dict[str, Any]] = []
    for row in block.find(
        "_struct_conn.",
        [
            "conn_type_id",
            "ptnr1_auth_asym_id", "ptnr1_auth_comp_id", "ptnr1_auth_seq_id", "ptnr1_label_atom_id",
            "ptnr2_auth_asym_id", "ptnr2_auth_comp_id", "ptnr2_auth_seq_id", "ptnr2_label_atom_id",
        ],
    ):
        conn_type, c1, r1, s1, a1, c2, r2, s2, a2 = list(row)
        if conn_type == "disulf" and c1 == "A" and c2 == "A":
            seq1, seq2 = int(s1), int(s2)
            atom1 = _only([a for a in polymer_by_auth[seq1] if a.name == a1 and a.occ > 0], f"{pdb_id} {r1}{seq1}:{a1}")
            atom2 = _only([a for a in polymer_by_auth[seq2] if a.name == a2 and a.occ > 0], f"{pdb_id} {r2}{seq2}:{a2}")
            disulfides.append({
                "chain": "A",
                "res1_author": seq1,
                "res1_name": r1,
                "atom1": a1,
                "res2_author": seq2,
                "res2_name": r2,
                "atom2": a2,
                "sg_sg_distance_angstrom": round(atom1.pos.dist(atom2.pos), 4),
                "md_residue_type": "CYX",
            })
            disulfide_partner[seq1] = seq2
            disulfide_partner[seq2] = seq1
        elif conn_type == "metalc" and ("A" in (c1, c2)):
            metal_coordinations.append({
                "partner1": f"{c1}:{r1}{s1}:{a1}",
                "partner2": f"{c2}:{r2}{s2}:{a2}",
            })
    disulfides.sort(key=lambda d: (d["res1_author"], d["res2_author"]))
    if len(disulfides) != 3:
        raise ValueError(f"{pdb_id}: expected 3 conserved chain-A disulfides, found {len(disulfides)}")

    # Unobserved ranges from Wave 30 preflight for cross-check
    preflight_gaps = preflight_target["unobserved_residue_ranges"]
    unobs_kind_by_auth: dict[int, str] = {}
    for gap in preflight_gaps:
        for auth_num in range(gap["author_start"], gap["author_end"] + 1):
            unobs_kind_by_auth[auth_num] = gap["kind"]

    # Build full construct residue map (Option A segmented + Option B full construct)
    residues_map: list[dict[str, Any]] = []
    partial_residues: list[dict[str, Any]] = []
    altloc_residues: list[dict[str, Any]] = []
    segments: list[dict[str, Any]] = []
    current_seg: dict[str, Any] | None = None
    option_a_idx = 0
    total_missing_heavy = 0

    for label_pos in range(1, len(scheme) + 1):
        auth_num, mon_id = scheme[label_pos]
        uniprot_pos = (db_start + label_pos - start) if start <= label_pos <= end else None
        res_obj = polymer_by_auth.get(auth_num)
        if res_obj is None:
            kind = unobs_kind_by_auth.get(auth_num)
            if kind is None:
                raise ValueError(f"{pdb_id}: unobserved residue {auth_num} absent from Wave 30 preflight")
            if current_seg is not None:
                segments.append(current_seg)
                current_seg = None
            residues_map.append({
                "label_seq_id": label_pos,
                "author_seq_id": auth_num,
                "uniprot_position": uniprot_pos,
                "mon_id": mon_id,
                "status": f"unobserved_{kind}",
                "missing_heavy_atoms": [],
                "altlocs": [],
                "disulfide_partner_author": disulfide_partner.get(auth_num),
                "option_a_segment_index": None,
                "option_a_model_index": None,
                "option_b_model_index": label_pos,
            })
            continue

        if auth_num in unobs_kind_by_auth:
            raise ValueError(f"{pdb_id}: observed residue {auth_num} marked unobserved in Wave 30 preflight")

        if current_seg is None:
            seg_index = len(segments) + 1
            current_seg = {
                "segment_index": seg_index,
                "author_start": auth_num,
                "author_end": auth_num,
                "label_start": label_pos,
                "label_end": label_pos,
                "residue_count": 0,
            }
        option_a_idx += 1
        current_seg["author_end"] = auth_num
        current_seg["label_end"] = label_pos
        current_seg["residue_count"] += 1

        present_heavy = {a.name for a in res_obj if a.occ > 0 and not a.is_hydrogen()} - {"OXT"}
        expected_heavy = STD_HEAVY_ATOMS.get(mon_id)
        if expected_heavy is None:
            raise ValueError(f"{pdb_id}: non-standard polymer residue {mon_id} at {auth_num}")
        missing_heavy = sorted(expected_heavy - present_heavy)
        alts = sorted({a.altloc for a in res_obj if a.altloc != "\x00"})

        if missing_heavy:
            total_missing_heavy += len(missing_heavy)
            res_atoms = [(f"{mon_id}{auth_num}:{a.name}", a.pos) for a in res_obj if a.occ > 0 and not a.is_hydrogen()]
            d_lig, _ = min_atom_distance(res_atoms, lig_atoms)
            d_dyad, _ = min_atom_distance(res_atoms, dyad_atoms)
            partial_residues.append({
                "author_seq_id": auth_num,
                "label_seq_id": label_pos,
                "uniprot_position": uniprot_pos,
                "mon_id": mon_id,
                "observed_heavy_count": len(present_heavy),
                "expected_heavy_count": len(expected_heavy),
                "missing_heavy_atoms": missing_heavy,
                "min_distance_to_66f_angstrom": d_lig,
                "min_distance_to_dyad_angstrom": d_dyad,
            })

        if alts:
            res_atoms = [
                (f"{mon_id}{auth_num}:{a.name}:{a.altloc or '.'}", a.pos)
                for a in res_obj
                if a.occ > 0 and not a.is_hydrogen()
            ]
            d_lig, _ = min_atom_distance(res_atoms, lig_atoms)
            d_dyad, _ = min_atom_distance(res_atoms, dyad_atoms)
            occs = {
                alt: sorted({round(a.occ, 4) for a in res_obj if a.altloc == alt})
                for alt in alts
            }
            tier = (
                "direct_binding_site"
                if auth_num in cfg["binding_site_altlocs"]
                else "second_shell"
                if auth_num in cfg["second_shell_altlocs"]
                else "distal"
            )
            altloc_residues.append({
                "author_seq_id": auth_num,
                "label_seq_id": label_pos,
                "uniprot_position": uniprot_pos,
                "mon_id": mon_id,
                "altlocs": alts,
                "occupancies_by_altloc": occs,
                "tier": tier,
                "min_distance_to_66f_angstrom": d_lig,
                "min_distance_to_dyad_angstrom": d_dyad,
            })

        residues_map.append({
            "label_seq_id": label_pos,
            "author_seq_id": auth_num,
            "uniprot_position": uniprot_pos,
            "mon_id": mon_id,
            "status": "observed_partial_heavy" if missing_heavy else "observed_complete",
            "missing_heavy_atoms": missing_heavy,
            "altlocs": alts,
            "disulfide_partner_author": disulfide_partner.get(auth_num),
            "option_a_segment_index": current_seg["segment_index"],
            "option_a_model_index": option_a_idx,
            "option_b_model_index": label_pos,
        })

    if current_seg is not None:
        segments.append(current_seg)

    if len(residues_map) != preflight_target["construct_residue_count"]:
        raise ValueError(f"{pdb_id}: construct residue count disagrees with Wave 30 preflight")
    if option_a_idx != preflight_target["observed_ca_count"]:
        raise ValueError(f"{pdb_id}: observed residue count disagrees with Wave 30 preflight")

    # Assign Option A cap policies on each contiguous observed segment
    for idx, seg in enumerate(segments):
        seg["n_cap_option_a"] = "ACE" if (idx > 0 or scheme[seg["label_start"]][0] != scheme[1][0]) else "NH3_plus_or_ACE"
        seg["c_cap_option_a"] = "NME" if (idx < len(segments) - 1 or seg["label_end"] < len(scheme)) else "COO_minus_or_NME"

    # Internal gap flank geometry
    internal_gaps_detail: list[dict[str, Any]] = []
    partial_auths = {row["author_seq_id"] for row in partial_residues}
    for gap in preflight_gaps:
        if gap["kind"] != "internal":
            continue
        n_flank_auth = gap["author_start"] - 1
        c_flank_auth = gap["author_end"] + 1
        rn, rc = polymer_by_auth[n_flank_auth], polymer_by_auth[c_flank_auth]
        atom_c = _only([a for a in rn if a.name == "C" and a.occ > 0], f"{pdb_id} {n_flank_auth}:C")
        atom_n = _only([a for a in rc if a.name == "N" and a.occ > 0], f"{pdb_id} {c_flank_auth}:N")
        atom_can = _only([a for a in rn if a.name == "CA" and a.occ > 0], f"{pdb_id} {n_flank_auth}:CA")
        atom_cac = _only([a for a in rc if a.name == "CA" and a.occ > 0], f"{pdb_id} {c_flank_auth}:CA")
        flank_atoms = [
            (f"{r.name}{r.seqid.num}:{a.name}", a.pos)
            for r in (rn, rc)
            for a in r
            if a.occ > 0 and not a.is_hydrogen()
        ]
        d_lig, pair_lig = min_atom_distance(flank_atoms, lig_atoms)
        d_dyad, pair_dyad = min_atom_distance(flank_atoms, dyad_atoms)
        nearby_disulfides = [
            f"CYS{d['res1_author']}-CYS{d['res2_author']}"
            for d in disulfides
            if min(
                abs(d["res1_author"] - n_flank_auth),
                abs(d["res1_author"] - c_flank_auth),
                abs(d["res2_author"] - n_flank_auth),
                abs(d["res2_author"] - c_flank_auth),
            ) <= 6
        ]
        internal_gaps_detail.append({
            "range": f"A{gap['author_start']}-{gap['author_end']}",
            "author_start": gap["author_start"],
            "author_end": gap["author_end"],
            "residue_count": gap["residue_count"],
            "sequence": gap["sequence"],
            "n_flank_author": n_flank_auth,
            "n_flank_resname": rn.name,
            "n_flank_partial_heavy": n_flank_auth in partial_auths,
            "c_flank_author": c_flank_auth,
            "c_flank_resname": rc.name,
            "c_flank_partial_heavy": c_flank_auth in partial_auths,
            "flank_c_to_n_distance_angstrom": round(atom_c.pos.dist(atom_n.pos), 4),
            "flank_ca_to_ca_distance_angstrom": round(atom_can.pos.dist(atom_cac.pos), 4),
            "min_flank_distance_to_66f_angstrom": d_lig,
            "closest_flank_to_66f_pair": pair_lig,
            "min_flank_distance_to_dyad_angstrom": d_dyad,
            "closest_flank_to_dyad_pair": pair_dyad,
            "nearby_disulfides_within_6_residues": nearby_disulfides,
        })

    # Non-66F heteroatoms on Chain A
    heteroatoms: list[dict[str, Any]] = []
    for lig in ch_a.get_ligands():
        if lig.name == "66F":
            continue
        atoms = [(f"{lig.name}{lig.seqid.num}:{a.name}", a.pos) for a in lig if a.occ > 0 and not a.is_hydrogen()]
        d_lig, _ = min_atom_distance(atoms, lig_atoms)
        d_dyad, _ = min_atom_distance(atoms, dyad_atoms)
        action = "strip_and_verify_pocket_hydration" if d_lig <= 5.0 else "strip_replace_with_bulk_0_15M_NaCl"
        if lig.name == "NA" and any(
            partner.startswith(f"A:NA{lig.seqid.num}:")
            for mc in metal_coordinations
            for partner in (mc["partner1"], mc["partner2"])
        ):
            action = "strip_default_with_retention_sensitivity_option"
        heteroatoms.append({
            "comp_id": lig.name,
            "author_seq_id": lig.seqid.num,
            "heavy_atom_count": len(atoms),
            "min_distance_to_66f_angstrom": d_lig,
            "min_distance_to_dyad_angstrom": d_dyad,
            "recommended_policy": action,
        })
    heteroatoms.sort(key=lambda h: (h["min_distance_to_66f_angstrom"], h["author_seq_id"]))

    # Crystallographic waters on Chain A
    waters_all = list(ch_a.get_waters())
    full_occ_waters = [w for w in waters_all if all(a.occ >= 0.9999 for a in w)]
    partial_occ_waters = [w for w in waters_all if any(0.0 < a.occ < 0.9999 for a in w)]
    pocket_waters: list[dict[str, Any]] = []
    for wat in full_occ_waters:
        atom = wat[0]
        w_atoms = [(f"HOH{wat.seqid.num}:{atom.name}", atom.pos)]
        d_lig, pair_lig = min_atom_distance(w_atoms, lig_atoms)
        d_dyad, pair_dyad = min_atom_distance(w_atoms, dyad_atoms)
        if d_lig <= 5.0 or d_dyad <= 5.0:
            pocket_waters.append({
                "author_seq_id": wat.seqid.num,
                "occupancy": round(atom.occ, 4),
                "b_factor_angstrom2": round(atom.b_iso, 2),
                "min_distance_to_66f_angstrom": d_lig,
                "closest_66f_atom": pair_lig[1],
                "min_distance_to_dyad_angstrom": d_dyad,
                "closest_dyad_atom": pair_dyad[1],
                "within_5a_of_66f": d_lig <= 5.0,
                "catalytic_or_direct_hbond_candidate": d_dyad <= 3.2 or d_lig <= 3.2,
            })
    pocket_waters.sort(key=lambda w: (min(w["min_distance_to_66f_angstrom"], w["min_distance_to_dyad_angstrom"]), w["author_seq_id"]))

    # Crystallographic partner chains (Chain D Xaperone in 7D5B)
    partner_chains: list[dict[str, Any]] = []
    for chain in model:
        if chain.name == "A":
            continue
        p_poly = list(chain.get_polymer())
        p_atoms = [(f"{chain.name}:{r.name}{r.seqid.num}:{a.name}", a.pos) for r in p_poly for a in r if a.occ > 0 and not a.is_hydrogen()]
        a_atoms = [(f"A:{r.name}{r.seqid.num}:{a.name}", a.pos) for r in ch_a.get_polymer() for a in r if a.occ > 0 and not a.is_hydrogen()]
        d_a, pair_a = min_atom_distance(p_atoms, a_atoms)
        d_lig, pair_lig = min_atom_distance(p_atoms, lig_atoms)
        d_dyad, pair_dyad = min_atom_distance(p_atoms, dyad_atoms)
        interface_a = sorted({
            r.seqid.num
            for r in ch_a.get_polymer()
            if min_atom_distance([(a.name, a.pos) for a in r if a.occ > 0 and not a.is_hydrogen()], p_atoms)[0] <= 4.0
        })
        partner_chains.append({
            "chain_id": chain.name,
            "role": "crystallographic_xaperone_nanobody" if pdb_id == "7D5B" and chain.name == "D" else "crystallographic_partner",
            "observed_polymer_residues": len(p_poly),
            "heteroatom_count": len(chain.get_ligands()),
            "water_count": len(chain.get_waters()),
            "min_distance_to_chain_a_angstrom": d_a,
            "closest_chain_a_contact_pair": pair_a,
            "min_distance_to_66f_angstrom": d_lig,
            "closest_66f_pair": pair_lig,
            "min_distance_to_dyad_angstrom": d_dyad,
            "closest_dyad_pair": pair_dyad,
            "chain_a_interface_residues_within_4a": interface_a,
            "chain_a_interface_residue_count_within_4a": len(interface_a),
            "policy_options": [
                "strip_chain_D_monomeric_default_with_A75_163_restraint_ablation",
                "retain_chain_D_interface_control",
            ],
        })

    altloc_residues.sort(key=lambda r: (r["min_distance_to_66f_angstrom"], r["author_seq_id"]))
    partial_residues.sort(key=lambda r: r["author_seq_id"])

    target_spec = {
        "pdb_id": pdb_id,
        "protein": cfg["protein"],
        "uniprot_accession": cfg["uniprot_accession"],
        "rcsb_url": cfg["rcsb_url"],
        "uniprot_url": cfg["uniprot_url"],
        "chain": "A",
        "model": 1,
        "resolution_angstrom": resolution_angstrom,
        "crystallization_ph": crystallization_ph,
        "construct_residue_count": len(scheme),
        "observed_residue_count": option_a_idx,
        "unobserved_residue_count": len(scheme) - option_a_idx,
        "catalytic_aspartates": preflight_target["catalytic_aspartates"],
        "contiguous_observed_segments_option_a": segments,
        "internal_gaps": internal_gaps_detail,
        "terminal_gaps": [g for g in preflight_gaps if g["kind"] != "internal"],
        "partial_heavy_residue_count": len(partial_residues),
        "missing_heavy_atom_total": total_missing_heavy,
        "partial_heavy_residues": partial_residues,
        "disulfide_bonds": disulfides,
        "metal_coordinations": metal_coordinations,
        "altloc_policy": {
            "polymer_altloc_residue_count": len(altloc_residues),
            "ligand_altloc_count": 0,
            "binding_site_states": ["AA", "AB", "BA", "BB"] if pdb_id == "7D5B" else ["A"],
            "binding_site_altloc_author_ids": list(cfg["binding_site_altlocs"]),
            "second_shell_altloc_author_ids": list(cfg["second_shell_altlocs"]),
            "non_binding_site_default": "select_A_with_second_shell_sensitivity_check" if altloc_residues else "not_applicable",
            "residues": altloc_residues,
        },
        "crystallographic_partners": partner_chains,
        "non_66f_chain_a_heteroatoms": heteroatoms,
        "chain_a_waters": {
            "total_deposited": len(waters_all),
            "full_occupancy_count": len(full_occ_waters),
            "partial_occupancy_excluded_count": len(partial_occ_waters),
            "full_occupancy_within_5a_of_66f_count": sum(1 for w in pocket_waters if w["within_5a_of_66f"]),
            "recommended_policy": "retain_full_occupancy_pocket_and_buried_waters_exclude_partial_with_dry_control",
            "pocket_and_dyad_waters_within_5a": pocket_waters,
        },
    }
    target_map = {
        "pdb_id": pdb_id,
        "protein": cfg["protein"],
        "uniprot_accession": cfg["uniprot_accession"],
        "construct_residue_count": len(scheme),
        "observed_residue_count": option_a_idx,
        "partial_heavy_residue_count": len(partial_residues),
        "missing_heavy_atom_total": total_missing_heavy,
        "option_a_segment_count": len(segments),
        "residues": residues_map,
    }
    return target_spec, target_map


def run_propka_case(
    cif_path: Path,
    pdb_id: str,
    state_label: str,
    *,
    holo: bool,
    keep_chain_d: bool,
    alt_overrides: dict[int, str],
    work_dir: Path,
) -> dict[str, Any]:
    import gemmi
    import propka.run as pk_run

    st = gemmi.read_structure(str(cif_path))
    model = st[0]
    keep_chains = {"A", "D"} if keep_chain_d else {"A"}
    for name in [c.name for c in model if c.name not in keep_chains]:
        model.remove_chain(name)
    st.remove_waters()
    for ch in model:
        for idx in range(len(ch) - 1, -1, -1):
            res = ch[idx]
            if res.het_flag == "H":
                if not (ch.name == "A" and holo and res.name == "66F"):
                    del ch[idx]
        for res in ch:
            chosen = alt_overrides.get(res.seqid.num, "A") if ch.name == "A" else "A"
            for idx in range(len(res) - 1, -1, -1):
                if res[idx].altloc not in ("\x00", chosen):
                    del res[idx]
                else:
                    res[idx].altloc = "\x00"

    pdb_file = work_dir / f"{pdb_id}_{state_label}_{'holo' if holo else 'apo'}_{'withD' if keep_chain_d else 'noD'}.pdb"
    st.write_pdb(str(pdb_file))

    log_buf = io.StringIO()
    handler = logging.StreamHandler(log_buf)
    pk_logger = logging.getLogger("propka")
    old_handlers = list(pk_logger.handlers)
    old_prop = pk_logger.propagate
    old_level = pk_logger.level
    pk_logger.handlers = [handler]
    pk_logger.propagate = False
    pk_logger.setLevel(logging.WARNING)
    try:
        mol = pk_run.single(str(pdb_file), optargs=["--quiet"], write_pka=False)
    finally:
        pk_logger.handlers = old_handlers
        pk_logger.propagate = old_prop
        pk_logger.setLevel(old_level)

    conf = mol.conformations["AVR"]
    dyad_ids = TARGETS[pdb_id]["dyad_author"]
    dyad_rows: list[dict[str, Any]] = []
    for auth in dyad_ids:
        matches = [
            g for g in conf.groups
            if g.atom.chain_id == "A" and g.atom.res_name == "ASP" and g.atom.res_num == auth
        ]
        group = _only(matches, f"{pdb_id} PROPKA ASP {auth}")
        dyad_rows.append({
            "author_seq_id": auth,
            "resname": "ASP",
            "predicted_pka": round(float(group.pka_value), 2),
            "model_pka": round(float(group.model_pka), 2),
            "buried_fraction": round(float(group.buried), 2),
            "protonated_at_ph_4_5": bool(group.pka_value > 4.5),
            "protonated_at_ph_6_5": bool(group.pka_value > 6.5),
            "protonated_at_ph_7_0": bool(group.pka_value > 7.0),
            "protonated_at_ph_7_4": bool(group.pka_value > 7.4),
        })

    bbn_warnings = sorted({
        f"{m.group(3)}:{m.group(1)}{m.group(2)}"
        for m in BBN_WARN_RE.finditer(log_buf.getvalue())
    })
    d1, d2 = dyad_rows[0], dyad_rows[1]
    higher_pka_asp = (
        d1["author_seq_id"]
        if d1["predicted_pka"] > d2["predicted_pka"]
        else d2["author_seq_id"]
    )
    return {
        "pdb_id": pdb_id,
        "protein": TARGETS[pdb_id]["protein"],
        "altloc_state": state_label,
        "ligand_66f_present": holo,
        "chain_d_present": keep_chain_d,
        "catalytic_dyad": dyad_rows,
        "higher_pka_aspartate_author": higher_pka_asp,
        "dyad_pka_delta": round(abs(d1["predicted_pka"] - d2["predicted_pka"]), 2),
        "exposed_break_bbn_warnings": bbn_warnings,
    }


def inspect_ligand_66f_variants(sdf_7d2v: Path, sdf_7d5b: Path) -> dict[str, Any]:
    from rdkit import Chem
    from rdkit.Chem import inchi, rdMolDescriptors

    if not inchi.INCHI_AVAILABLE:
        raise RuntimeError("RDKit InChI support is required")

    mols = {}
    for pdb_id, path in (("7D2V", sdf_7d2v), ("7D5B", sdf_7d5b)):
        mol = Chem.MolFromMolFile(str(path), removeHs=False)
        if mol is None:
            raise ValueError(f"{pdb_id}: failed to parse pinned 66F SDF")
        if mol.GetNumHeavyAtoms() != 28 or Chem.GetFormalCharge(mol) != 0:
            raise ValueError(f"{pdb_id}: unexpected 66F heavy-atom count or formal charge")
        mols[pdb_id] = mol

    # Verify both deposited 66F SDFs share identical connectivity, stereo, and InChIKey
    ik_7d2v = inchi.MolToInchiKey(mols["7D2V"])
    ik_7d5b = inchi.MolToInchiKey(mols["7D5B"])
    if ik_7d2v != ik_7d5b or ik_7d2v != "YHYKUSGACIYRML-KRWDZBQOSA-N":
        raise ValueError(f"unexpected neutral 66F InChIKeys: {ik_7d2v}, {ik_7d5b}")

    mol0 = mols["7D5B"]
    chiral0 = [[idx + 1, label] for idx, label in Chem.FindMolChiralCenters(mol0, includeUnassigned=True)]
    if chiral0 != [[2, "R"]]:
        raise ValueError(f"unexpected neutral 66F stereochemistry: {chiral0}")

    # Build N8-protonated amidinium (+1) on exact 0-based atom index 7 (1-based SDF atom 8 = N8)
    rw = Chem.RWMol(mol0)
    n8 = rw.GetAtomWithIdx(7)
    n9 = rw.GetAtomWithIdx(8)
    if (
        n8.GetSymbol() != "N" or n8.GetDegree() != 2 or n8.GetTotalNumHs() != 0
        or n9.GetSymbol() != "N" or n9.GetDegree() != 1 or n9.GetTotalNumHs() != 2
    ):
        raise ValueError("deposited 66F atom ordering for N8/N9 disagrees with Wave 29 recognition")
    n8.SetFormalCharge(1)
    n8.SetNumExplicitHs(1)
    mol1 = rw.GetMol()
    Chem.SanitizeMol(mol1)
    ik_plus1 = inchi.MolToInchiKey(mol1)
    chiral1 = [[idx + 1, label] for idx, label in Chem.FindMolChiralCenters(mol1, includeUnassigned=True)]
    if ik_plus1 != "YHYKUSGACIYRML-KRWDZBQOSA-O" or chiral1 != [[2, "R"]] or mol1.GetNumHeavyAtoms() != 28:
        raise ValueError(f"unexpected 66F(+1) verification result: {ik_plus1}, {chiral1}")

    return {
        "ccd_id": "66F",
        "common_name": "verubecestat",
        "heavy_atom_count": 28,
        "reference_sdf_7d2v_inchikey": ik_7d2v,
        "reference_sdf_7d5b_inchikey": ik_7d5b,
        "key_catalytic_atoms": {
            "n8_sdf_1based": 8,
            "n8_neutral_role": "imino_nitrogen_sp2_0H",
            "n8_protonated_role": "amidinium_NH_plus_1",
            "n9_sdf_1based": 9,
            "n9_role": "exocyclic_amino_NH2",
        },
        "states": [
            {
                "state_id": "66F_0",
                "formal_charge": 0,
                "formula": rdMolDescriptors.CalcMolFormula(mol0),
                "isomeric_smiles": Chem.MolToSmiles(mol0, isomericSmiles=True),
                "inchikey": ik_7d2v,
                "chiral_centers_1based": chiral0,
                "heavy_atom_count": mol0.GetNumHeavyAtoms(),
                "matches_wave27_28_29_ligand_charge": True,
            },
            {
                "state_id": "66F_plus1",
                "formal_charge": 1,
                "protonation_site_sdf_1based": 8,
                "formula": rdMolDescriptors.CalcMolFormula(mol1),
                "isomeric_smiles": Chem.MolToSmiles(mol1, isomericSmiles=True),
                "inchikey": ik_plus1,
                "chiral_centers_1based": chiral1,
                "heavy_atom_count": mol1.GetNumHeavyAtoms(),
                "matches_wave27_28_29_ligand_charge": False,
            },
        ],
    }


def inspect_wave28_pdb2pqr_log(log_text: str) -> dict[str, Any]:
    lines = log_text.splitlines()
    cmd_line = next((ln for ln in lines if ln.startswith("COMMAND:")), "")
    if not cmd_line:
        raise ValueError("Wave 28 pdb2pqr log missing COMMAND header")
    cmd_list = json.loads(cmd_line.split("COMMAND:", 1)[1].strip())
    has_titration_propka = any("propka" in str(arg).lower() for arg in cmd_list)
    propka_invoked_in_stderr = any("propka" in ln.lower() for ln in lines[1:])
    missing_pairs = sorted({(m.group(2), int(m.group(3)), m.group(1)) for m in MISSING_ATOM_RE.finditer(log_text)})
    non_oxt_missing = [item for item in missing_pairs if item[2] != "OXT"]
    oxt_missing = [item for item in missing_pairs if item[2] == "OXT"]
    gap_warnings = sorted({ln.strip() for ln in lines if "Gap in backbone detected" in ln})
    if has_titration_propka or propka_invoked_in_stderr:
        raise ValueError("Wave 28 pdb2pqr log unexpectedly shows PROPKA execution")
    if len(non_oxt_missing) != 55 or len(oxt_missing) != 1:
        raise ValueError(f"Wave 28 log missing-atom counts disagree with 55+1: {len(non_oxt_missing)}+{len(oxt_missing)}")
    return {
        "source_path": "analysis/bace-wave28-four-state-control-run-2026-12-25/native_controls/smoke/7D5B_AA_pdb2pqr.log",
        "forcefield_flag": next((arg for arg in cmd_list if str(arg).startswith("--ff=")), None),
        "ph_flag": next((arg for arg in cmd_list if str(arg).startswith("--with-ph=")), None),
        "titration_state_method_propka_passed": has_titration_propka,
        "propka_executed_in_log": propka_invoked_in_stderr,
        "rebuilt_non_oxt_heavy_atom_count": len(non_oxt_missing),
        "added_oxt_count": len(oxt_missing),
        "backbone_gap_warnings": gap_warnings,
        "attribution_summary": (
            "Wave 28 executed pdb2pqr30 --ff=PARSE --with-ph=7.0 without --titration-state-method=propka; "
            "both catalytic aspartates received static deprotonated ASP-/ASP- states (0 attached H) while 66F was neutral (net -2)."
        ),
    }


def build_protonation_matrix() -> list[dict[str, Any]]:
    rows = [
        ("D1_ASH__D2_ASP__66F_0", "ASH", "ASP", "66F_0", -1, "priority_charge_balanced",
         "N-terminal catalytic Asp protonated (7D2V ASH32 / 7D5B ASH48), C-terminal Asp deprotonated, neutral 66F; directly aligned with holo PROPKA."),
        ("D1_ASP__D2_ASH__66F_0", "ASP", "ASH", "66F_0", -1, "priority_charge_balanced",
         "C-terminal catalytic Asp protonated (7D2V ASH228 / 7D5B ASH241), N-terminal Asp deprotonated, neutral 66F; dyad tautomer control aligned with apo BA/BB PROPKA."),
        ("D1_ASP__D2_ASP__66F_plus1", "ASP", "ASP", "66F_plus1", -1, "priority_charge_balanced",
         "Dianionic catalytic dyad paired with N8-protonated 66F(+1) amidinium; canonical acylguanidine/aminothiazine inhibitor charge state."),
        ("D1_ASP__D2_ASP__66F_0", "ASP", "ASP", "66F_0", -2, "archival_wave27_28_baseline_control",
         "Exact archival Wave 27/28 protonation state (dianionic dyad + neutral 66F); included as negative/attribution control."),
        ("D1_ASH__D2_ASP__66F_plus1", "ASH", "ASP", "66F_plus1", 0, "secondary_completeness",
         "Monoprotonated N-terminal Asp + protonated 66F(+1); tests low-pH acidic-endosome/melanosome hypothesis."),
        ("D1_ASP__D2_ASH__66F_plus1", "ASP", "ASH", "66F_plus1", 0, "secondary_completeness",
         "Monoprotonated C-terminal Asp + protonated 66F(+1); complementary low-pH tautomer."),
        ("D1_ASH__D2_ASH__66F_0", "ASH", "ASH", "66F_0", 0, "secondary_completeness",
         "Diprotonated neutral dyad + neutral 66F; boundary stress control."),
        ("D1_ASH__D2_ASH__66F_plus1", "ASH", "ASH", "66F_plus1", 1, "secondary_completeness",
         "Diprotonated dyad + protonated 66F(+1); high-protonation boundary stress control."),
    ]
    out = []
    for mid, d1, d2, lig, net, tier, rationale in rows:
        out.append({
            "microstate_id": mid,
            "bace1_7d2v_dyad": {"ASP32": d1, "ASP228": d2},
            "bace2_7d5b_dyad": {"ASP48": d1, "ASP241": d2},
            "ligand_state_id": lig,
            "dyad_plus_ligand_net_charge": net,
            "tier": tier,
            "rationale": rationale,
        })
    return out


def check_local_md_runtime() -> dict[str, Any]:
    packages: dict[str, Any] = {}
    for pkg in ("openmm", "pdbfixer", "openff"):
        try:
            mod = __import__(pkg)
            packages[pkg] = getattr(mod, "__version__", "installed")
        except ImportError:
            packages[pkg] = None
    installed = all(val is not None for val in packages.values())
    return {
        "local_md_runtime_installed": installed,
        "packages": packages,
        "local_cpu_smoke_test_executed": False,
    }


def render_report(spec: dict[str, Any], prot: dict[str, Any]) -> str:
    t_by_id = {t["pdb_id"]: t for t in spec["targets"]}
    t1, t2 = t_by_id["7D2V"], t_by_id["7D5B"]
    min_het_7d2v = min(h["min_distance_to_66f_angstrom"] for h in t1["non_66f_chain_a_heteroatoms"])
    na404 = next(
        h for h in t2["non_66f_chain_a_heteroatoms"]
        if h["comp_id"] == "NA" and h["author_seq_id"] == 404
    )
    edo403 = next(
        h for h in t2["non_66f_chain_a_heteroatoms"]
        if h["comp_id"] == "EDO" and h["author_seq_id"] == 403
    )
    lines = [
        "# Wave 31: Draft native-control BACE1/BACE2 MD system specification and protonation audit",
        "",
        "**Status: draft pending owner review; GPU launch remains blocked (`gpu_launch_allowed=false`, `owner_reviewed=false`).** "
        "This offline dossier fulfills the Wave 30 specification checklist for the native verubecestat (`66F`) controls only. "
        "No coordinates, topologies, trajectories, docking scores, or candidate results were generated; no Colab job ran and zero compute units were used. "
        f"{REQUIRED_REPORT_SENTENCE}",
        "",
        "## Deposited structural inventory and reconciliation",
        "",
        "| Target (Model 1, Chain A) | Resolution / pH | Observed / construct | Internal gaps (author) | Partial-heavy residues (missing heavy atoms) | Conserved disulfides (`CYX`) | Chain-A altlocs | Partner chains | Chain-A waters (full / partial) |",
        "| --- | --- | ---: | --- | ---: | --- | ---: | --- | ---: |",
        f"| BACE1 ([RCSB 7D2V]({t1['rcsb_url']}), [UniProt P56817]({t1['uniprot_url']})) | {t1['resolution_angstrom']:.2f} A / pH {t1['crystallization_ph']} | {t1['observed_residue_count']} / {t1['construct_residue_count']} | A157-168 (12) | {t1['partial_heavy_residue_count']} ({t1['missing_heavy_atom_total']}) | CYS155-359, CYS217-382, CYS269-319 | {t1['altloc_policy']['polymer_altloc_residue_count']} | None | {t1['chain_a_waters']['full_occupancy_count']} / {t1['chain_a_waters']['partial_occupancy_excluded_count']} |",
        f"| BACE2 ([RCSB 7D5B]({t2['rcsb_url']}), [UniProt Q9Y5Z0]({t2['uniprot_url']})) | {t2['resolution_angstrom']:.2f} A / pH unspecified | {t2['observed_residue_count']} / {t2['construct_residue_count']} | A176-182, A286-287, A323-329 (16) | {t2['partial_heavy_residue_count']} ({t2['missing_heavy_atom_total']}) | CYS171-371, CYS230-395, CYS282-331 | {t2['altloc_policy']['polymer_altloc_residue_count']} | Chain D Xaperone (112 res, 17 contacts <=4.0 A) | {t2['chain_a_waters']['full_occupancy_count']} / {t2['chain_a_waters']['partial_occupancy_excluded_count']} |",
        "",
        "In `7D5B`, raw-deposit accounting finds exactly `18` partial-heavy polymer residues totaling `55` missing heavy atoms, matching the Wave 28/29 `55` rebuilt heavy atoms (+ `1` terminal `PRO397:OXT`) to the single atom. "
        "All six intramolecular disulfides have canonical crystal S-S distances (`2.0437-2.1342 A`) and must be explicitly bonded as `CYX` in any MD topology.",
        "",
        "## Internal gap geometry and candidate representation policies",
        "",
        "| Target | Gap (author) | Length | Flanks | C-N / CA-CA (A) | Min dist to `66F` / dyad (A) | Nearby disulfide / partial flank |",
        "| --- | --- | ---: | --- | --- | --- | --- |",
    ]
    for tgt in (t1, t2):
        for g in tgt["internal_gaps"]:
            notes = []
            if g["nearby_disulfides_within_6_residues"]:
                notes.append(", ".join(g["nearby_disulfides_within_6_residues"]))
            if g["n_flank_partial_heavy"]:
                notes.append(f"{g['n_flank_resname']}{g['n_flank_author']} partial")
            if g["c_flank_partial_heavy"]:
                notes.append(f"{g['c_flank_resname']}{g['c_flank_author']} partial")
            lines.append(
                f"| {tgt['pdb_id']} | `{g['range']}` | {g['residue_count']} | "
                f"`{g['n_flank_resname']}{g['n_flank_author']}..{g['c_flank_resname']}{g['c_flank_author']}` | "
                f"{g['flank_c_to_n_distance_angstrom']} / {g['flank_ca_to_ca_distance_angstrom']} | "
                f"{g['min_flank_distance_to_66f_angstrom']} / {g['min_flank_distance_to_dyad_angstrom']} | "
                f"{'; '.join(notes) or 'none'} |"
            )
    lines.extend([
        "",
        "Two strictly segregated representation options are specified in `system_spec.json` and `residue_maps.json` for owner selection:",
        "",
        "1. **Option A (`neutral_capped_deposited_segments`)**: retain only deposited observed polymer segments (`2` segments in `7D2V`, `4` in `7D5B`) with neutral `ACE`/`NME` caps at every internal break and terminal truncation. Zero loop coordinates are invented, but `7D2V:GLY156` sits one residue from `CYS155-CYS359` and `7D5B:A286-287`/`A323-329` straddle `CYS282-CYS331` with partial-heavy flanking residues `ASN285` and `GLU330`.",
        "2. **Option B (`segregated_loop_modeled_full_construct`)**: model internal gaps (`12` residues in `7D2V`, `16` in `7D5B`) and missing sidechain heavy atoms (`52` / `55`) strictly inside a separate `modeled_coordinates/` tree with per-atom origin tags (`deposited_observed`, `rebuilt_sidechain`, `modeled_internal_loop`). Modeled coordinates are never mixed with deposited coordinates.",
        "",
        "## Partner chain, alternate sites, heteroatoms, and waters",
        "",
        "- **Alternate conformations (`7D5B`):** all `15` split-occupancy (`0.50/0.50`) polymer residues are catalogued in `system_spec.json`. Binding-site `THR245` (`3.3141 A` to `66F`) and `ILE134` (`3.6606 A`) define the four primary states (`AA`, `AB`, `BA`, `BB`); second-shell `MET168` (`7.7596 A`) and `GLN320` (`8.2960 A`, two residues before gap `A323-329`) are flagged for sensitivity checks; the `11` distal altlocs default to `A`.",
        "- **Crystallographic partner (`7D5B` Chain D Xaperone):** `19.5816 A` from `66F` and `16.0392 A` from the dyad, yet forms `17` direct `<= 4.0 A` contacts with `A:75..163` behind the flap (closest `D:SER212:OG - A:GLU98:OE2` = `2.5294 A`). The spec pairs a monomeric stripped-Chain-D default (with optional weak restraint ablation on `A:75-163`) against a retained-Chain-D interface control.",
        (
            f"- **Heteroatoms and cryoprotectants:** strip `7D2V` `IOD501-503` and `GOL504-505` (`>= {min_het_7d2v} A` from `66F`) "
            f"and `7D5B` `CL402` (`strip_replace_with_bulk_0_15M_NaCl`); `NA404` (`{na404['min_distance_to_66f_angstrom']} A` from `66F`, "
            f"policy `{na404['recommended_policy']}`) is metal-coordinated to `PRO39:O`/`ARG72:O` and documented for optional retention sensitivity. "
            f"Crucially, `7D5B` `EDO403` sits `{edo403['min_distance_to_66f_angstrom']} A` from `66F` "
            f"(`{edo403['min_distance_to_dyad_angstrom']} A` from the dyad, policy `{edo403['recommended_policy']}`) "
            "and must be stripped with explicit verification of pocket water replacement during equilibration."
        ),
        "- **Crystallographic waters:** retain full-occupancy active-site/buried waters (`7D2V`: `231` full-occ, highlighting `HOH722` `2.8665 A` to `ASP228:OD2` and `HOH682` `2.788 A` to `66F:O11`; `7D5B`: `342` full-occ with `13` partial-occ excluded, highlighting `HOH571` `2.6908 A` to `ASP241:OD2`, `HOH579` `2.6983 A` to `66F:O27`, and `HOH727` `2.9687 A` to `66F:O11`), paired against a stripped-water negative control.",
        "",
        "## PROPKA 3.5.1 protonation diagnostic and Wave 28 attribution",
        "",
        "| Target / state | `66F` | Chain D | N-term dyad Asp pKa | C-term dyad Asp pKa | Higher-pKa Asp | Exposed-break `BBN` warnings |",
        "| --- | --- | --- | ---: | ---: | --- | --- |",
    ])
    for row in prot["propka_diagnostics"]:
        d1, d2 = row["catalytic_dyad"]
        lines.append(
            f"| `{row['pdb_id']} {row['altloc_state']}` | {'holo' if row['ligand_66f_present'] else 'apo'} | "
            f"{'yes' if row['chain_d_present'] else 'no'} | "
            f"ASP{d1['author_seq_id']} = {d1['predicted_pka']:.2f} | "
            f"ASP{d2['author_seq_id']} = {d2['predicted_pka']:.2f} | "
            f"ASP{row['higher_pka_aspartate_author']} | "
            f"{', '.join(row['exposed_break_bbn_warnings']) or 'none'} |"
        )
    lines.extend([
        "",
        "All `12` diagnostic cases strip crystallographic waters and every non-`66F` heteroatom, retain only Chain A except the two `AA` controls that also retain Chain D, and force all `7D5B` altlocs other than varied `ILE134`/`THR245` to conformer `A`. These static PROPKA estimates are state-selection hypotheses, not experimental pKa measurements or free-energy results.",
        "",
        "Three diagnostic findings motivate the protonation matrix in `protonation_audit.json`:",
        "",
        "1. **Apo `ILE134` altloc inversion vs holo convergence (`7D5B`):** in apo `AA`/`AB`, PROPKA assigns elevated pKa to `ASP48` (`7.54`/`7.53`) over `ASP241` (`4.53`/`4.52`); switching `ILE134` to altloc `B` (`BA`/`BB`) inverts the assignment to `ASP48 = 4.50` and `ASP241 = 7.49`. With `66F` bound (holo), all four states converge to `ASP48 = 8.68-8.74` and `ASP241 = 5.28` (`0.00` pKa shift from Chain D in `AA`).",
        "2. **Wave 28 dianionic attribution:** the pinned Wave 28 log (`7D5B_AA_pdb2pqr.log`) ran `pdb2pqr30 --ff=PARSE --with-ph=7.0` without `--titration-state-method=propka`, assigning static `ASP48(-)/ASP241(-)` alongside neutral `66F(0)` (net `-2`).",
        "3. **RDKit-verified `66F` microstates:** neutral `66F(0)` (`C17H17F2N5O3S`, InChIKey `YHYKUSGACIYRML-KRWDZBQOSA-N`) and N8-protonated amidinium `66F(+1)` (`C17H18F2N5O3S+`, InChIKey `YHYKUSGACIYRML-KRWDZBQOSA-O`) both preserve `(5R)` stereochemistry and exact 28-heavy-atom correspondence. The spec declares `8` dyad x ligand microstates led by the `3` charge-balanced `-1` states (`D1_ASH__D2_ASP__66F_0`, `D1_ASP__D2_ASH__66F_0`, `D1_ASP__D2_ASP__66F_plus1`) plus the archival `-2` control.",
        "",
        "## Parameter sources and prerequisites still blocking GPU launch",
        "",
        "- **Proposed parameters (draft, unreviewed):** `AMBER ff14SB` protein (`CYX` disulfides, `ACE`/`NME` caps if Option A) + `TIP3P` or `OPC3` water + Joung-Cheatham `0.15 M NaCl`; native `66F(0)` and `66F(+1)` parameterized separately with `OpenFF 2.2.0 (Sage)` + `AM1-BCC` (fallback `GAFF2` + `AM1-BCC`), asserting exact 28-heavy-atom and `(5R)` stereo retention.",
        "- **Still blocked before any Colab GPU run:** (1) `OWNER_REVIEW_PENDING` on gap Option A vs Option B, Chain D policy, water policy, and force-field pins; (2) `LOCAL_MD_RUNTIME_UNINSTALLED` (`openmm`, `pdbfixer`, and `openff` are not installed in `.venv`, so topology verification and the local CPU smoke test have not executed); (3) all `19` Wave 13/29 structural blockers and failed native controls remain unchanged (`native_gate_cleared=false`, `candidate_promotion_allowed=false`).",
        "",
        "## Reproduce and verify offline",
        "",
        "```bash",
        ".venv/bin/python -B analysis/build_bace_md_system_spec.py --check",
        ".venv/bin/python -B analysis/verify_bace_md_system_spec.py --offline --manifest-sha256 <manifest-sha256> --json",
        ".venv/bin/python -B analysis/verify_bace_md_system_spec.py --offline --self-test --json",
        ".venv/bin/python -B -m unittest analysis.test_bace_md_system_spec -v",
        "```",
        "",
        "This AI-assisted computational specification is part of a personal hobby and learning project and provides no treatment, efficacy, safety, wet-lab, or clinical authorization.",
        "",
    ])
    return "\n".join(lines)


def build_artifacts(repo: Path) -> dict[str, bytes]:
    with offline_guard(), tempfile.TemporaryDirectory(prefix="bace-md-spec-") as tmp:
        staging = Path(tmp)
        staged = stage_pinned_inputs(repo, staging)
        preflight = parse_strict_json(staged["wave30_preflight"][1])
        if (
            preflight.get("status") != "blocked"
            or preflight.get("gpu_launch_allowed") is not False
            or preflight.get("archived_control", {}).get("wave29_receipt_sha256") != staged["wave29_receipt"][2]["sha256"]
        ):
            raise ValueError("Wave 30 preflight disagrees with expected blocked Wave 29 control")
        preflight_by_id = {t["pdb_id"]: t for t in preflight["targets"]}

        target_specs: list[dict[str, Any]] = []
        target_maps: list[dict[str, Any]] = []
        for pdb_id in ("7D2V", "7D5B"):
            cif_path, cif_bytes, _ = staged[TARGETS[pdb_id]["cif_role"]]
            t_spec, t_map = inspect_target_structure(cif_path, cif_bytes, pdb_id, preflight_by_id[pdb_id])
            target_specs.append(t_spec)
            target_maps.append(t_map)

        # Deterministic PROPKA 3.5.1 matrix
        propka_dir = staging / "propka_work"
        propka_dir.mkdir(parents=True, exist_ok=True)
        propka_rows: list[dict[str, Any]] = []
        cif_7d2v = staged["bace1_deposit"][0]
        cif_7d5b = staged["bace2_deposit"][0]
        for holo in (False, True):
            propka_rows.append(
                run_propka_case(cif_7d2v, "7D2V", "A", holo=holo, keep_chain_d=False, alt_overrides={}, work_dir=propka_dir)
            )
        for state_label, alt134, alt245 in (("AA", "A", "A"), ("AB", "A", "B"), ("BA", "B", "A"), ("BB", "B", "B")):
            overrides = {134: alt134, 245: alt245}
            for holo in (False, True):
                propka_rows.append(
                    run_propka_case(cif_7d5b, "7D5B", state_label, holo=holo, keep_chain_d=False, alt_overrides=overrides, work_dir=propka_dir)
                )
                if state_label == "AA":
                    propka_rows.append(
                        run_propka_case(cif_7d5b, "7D5B", state_label, holo=holo, keep_chain_d=True, alt_overrides=overrides, work_dir=propka_dir)
                    )

        ligand_info = inspect_ligand_66f_variants(
            staged["bace1_native_ligand_sdf"][0],
            staged["bace2_native_ligand_sdf"][0],
        )
        wave28_log_info = inspect_wave28_pdb2pqr_log(staged["wave28_aa_pdb2pqr_log"][1].decode("utf-8"))
        runtime_info = check_local_md_runtime()

        # Verify scientific PROPKA invariants computed from the deposits
        apo_7d5b = {r["altloc_state"]: r["higher_pka_aspartate_author"] for r in propka_rows if r["pdb_id"] == "7D5B" and not r["ligand_66f_present"] and not r["chain_d_present"]}
        holo_7d5b = {r["altloc_state"]: r["higher_pka_aspartate_author"] for r in propka_rows if r["pdb_id"] == "7D5B" and r["ligand_66f_present"] and not r["chain_d_present"]}

        protonation_audit = {
            "schema": PROTONATION_SCHEMA_ID,
            "wave": 31,
            "in_silico_only": True,
            "required_wording": REQUIRED_REPORT_SENTENCE,
            "propka_diagnostic_conditions": {
                "waters": "stripped_all",
                "non_66f_heteroatoms": "stripped_all",
                "chains": "chain_A_only_except_AA_apo_and_holo_controls_include_chain_D",
                "altlocs": "background_altlocs_forced_to_A_7D5B_varied_ILE134_THR245",
                "interpretation": "static_structure_propka_diagnostic_not_experimental_pka_or_free_energy",
            },
            "propka_diagnostics": propka_rows,
            "key_findings": {
                "bace2_apo_ile134_dyad_inversion_observed": (
                    apo_7d5b.get("AA") == 48 and apo_7d5b.get("AB") == 48
                    and apo_7d5b.get("BA") == 241 and apo_7d5b.get("BB") == 241
                ),
                "bace2_holo_all_four_states_converge_to_asp48_elevated": (
                    all(val == 48 for val in holo_7d5b.values()) and len(holo_7d5b) == 4
                ),
                "wave28_ran_without_propka_titration": not wave28_log_info["propka_executed_in_log"],
            },
            "wave28_preparation_attribution": wave28_log_info,
            "native_ligand_66f_states": ligand_info,
            "protonation_hypothesis_matrix": build_protonation_matrix(),
            "flags": {
                "owner_reviewed": False,
                "gpu_launch_allowed": False,
                "native_gate_cleared": False,
                "candidate_promotion_allowed": False,
                "clinical_claim": False,
                "animal_ready": False,
                "wet_lab_ready": False,
            },
        }

        residue_maps = {
            "schema": MAPS_SCHEMA_ID,
            "wave": 31,
            "in_silico_only": True,
            "targets": target_maps,
        }

        blocking_reasons = ["OWNER_REVIEW_PENDING", "LOCAL_CPU_SMOKE_TEST_PENDING"]
        if not runtime_info["local_md_runtime_installed"]:
            blocking_reasons.insert(1, "LOCAL_MD_RUNTIME_UNINSTALLED")

        system_spec = {
            "schema": SPEC_SCHEMA_ID,
            "wave": 31,
            "scope": "native_controls_only_66F_7D2V_7D5B",
            "review_status": "draft_pending_owner_review",
            "status": "blocked_pending_owner_review_and_local_smoke_test",
            "owner_reviewed": False,
            "gpu_launch_allowed": False,
            "in_silico_only": True,
            "native_gate_cleared": False,
            "candidate_promotion_allowed": False,
            "clinical_claim": False,
            "animal_ready": False,
            "wet_lab_ready": False,
            "blocking_reasons": blocking_reasons,
            "required_wording": REQUIRED_REPORT_SENTENCE,
            "upstream_pins": {
                "wave29_receipt_sha256": staged["wave29_receipt"][2]["sha256"],
                "wave30_preflight_sha256": staged["wave30_preflight"][2]["sha256"],
                "structural_blocker_count": preflight["archived_control"]["structural_blocker_count"],
                "receptor_state_status": preflight["archived_control"]["receptor_state_status"],
            },
            "coordinate_segregation_policy": {
                "deposited_coordinates_immutable": True,
                "modeled_coordinates_directory": "modeled_coordinates/",
                "atom_origin_labels_required": [
                    "deposited_observed",
                    "rebuilt_sidechain",
                    "modeled_internal_loop",
                    "added_cap_or_hydrogen",
                ],
                "new_coordinates_written_in_wave31": False,
                "new_structures_written_in_wave31": False,
            },
            "gap_and_termini_policy_options": [
                {
                    "option_id": "option_a_neutral_capped_deposited_segments",
                    "selected": False,
                    "requires_owner_selection": True,
                    "description": (
                        "Retain only deposited observed polymer segments (2 in 7D2V, 4 in 7D5B) capped with neutral ACE/NME groups "
                        "at every internal break and truncated terminus; zero invented loop coordinates."
                    ),
                    "caveats": [
                        "7D2V GLY156 N-flank sits 1 residue from disulfide CYS155-CYS359 and 8.7932 A from 66F.",
                        "7D5B gaps A286-287 and A323-329 straddle disulfide CYS282-CYS331 and have partial-heavy flanking residues ASN285 and GLU330.",
                    ],
                },
                {
                    "option_id": "option_b_segregated_loop_modeled_full_construct",
                    "selected": False,
                    "requires_owner_selection": True,
                    "description": (
                        "Reconstruct internal loops (12 residues in 7D2V, 16 in 7D5B) and partial sidechains (52/55 heavy atoms) "
                        "into a strictly segregated modeled_coordinates/ lane with per-atom provenance and restraint-guided minimization."
                    ),
                    "caveats": [
                        "All 3 BACE2 internal gaps remain classified UNKNOWN from Wave 18/29 until validated.",
                        "Modeled loop coordinates must be excluded from any deposited-frame contact claims.",
                    ],
                },
            ],
            "parameter_sources": {
                "protein_forcefield_primary": "AMBER ff14SB (explicit CYX disulfides; ACE/NME caps if Option A)",
                "protein_forcefield_alternative": "AMBER ff19SB (paired exclusively with OPC water)",
                "water_model_primary": "TIP3P (or OPC3; must match chosen protein forcefield)",
                "electrolyte": "0.15 M NaCl using Joung-Cheatham monovalent ion parameters plus neutralizing counterions",
                "ligand_66f_forcefield_primary": "OpenFF 2.2.0 (Sage) with AM1-BCC partial charges, parameterized separately for 66F(0) and 66F(+1)",
                "ligand_66f_forcefield_fallback": "GAFF2 with AM1-BCC partial charges",
                "ligand_identity_assertions": {
                    "heavy_atom_count": 28,
                    "stereocenter_required": "5R",
                    "neutral_inchikey": "YHYKUSGACIYRML-KRWDZBQOSA-N",
                    "protonated_n8_inchikey": "YHYKUSGACIYRML-KRWDZBQOSA-O",
                },
            },
            "predeclared_topology_and_cpu_smoke_gates": {
                "local_runtime_check": runtime_info,
                "required_before_any_gpu_provisioning": [
                    "Owner approves gap Option A vs Option B, Chain D policy, water policy, and hashed OpenMM/PDBFixer/OpenFF versions.",
                    "Topology build verifies 0 missing atoms, 3/3 bonded CYX disulfides per target, exact 0 integer net charge after counterions, and 0 heavy-atom clashes < 1.5 A.",
                    "Energy minimization converges with finite potential energy and max force < 100 kJ/(mol*nm).",
                    "Local CPU NVT/NPT smoke test (10 ps, 2 fs timestep, 300 K, 1 bar) completes with finite energies, zero NaN/explosion, and logged 66F heavy-atom RMSD without relaxing the Wave 27/28 2.0 A / 4.0 A diagnostic criteria.",
                ],
            },
            "targets": target_specs,
            "execution": {
                "colab_jobs_launched": 0,
                "compute_units_consumed": 0,
                "trajectories_generated": 0,
                "coordinates_written": 0,
            },
        }

        report_bytes = render_report(system_spec, protonation_audit).encode("ascii")
        spec_bytes = canonical_json_bytes(system_spec)
        maps_bytes = canonical_json_bytes(residue_maps)
        prot_bytes = canonical_json_bytes(protonation_audit)

        generator_path = archive_path(repo, script_rel)
        generator_bytes = generator_path.read_bytes()

        outputs = {
            "system_spec.json": spec_bytes,
            "residue_maps.json": maps_bytes,
            "protonation_audit.json": prot_bytes,
            "report.md": report_bytes,
        }
        manifest = {
            "schema": MANIFEST_SCHEMA_ID,
            "wave": 31,
            "in_silico_only": True,
            "owner_reviewed": False,
            "gpu_launch_allowed": False,
            "native_gate_cleared": False,
            "candidate_promotion_allowed": False,
            "clinical_claim": False,
            "animal_ready": False,
            "wet_lab_ready": False,
            "required_paths": sorted([*outputs.keys(), "spec_manifest.json"]),
            "generator": {
                "path": script_rel,
                "bytes": len(generator_bytes),
                "sha256": sha256_bytes(generator_bytes),
            },
            "inputs": [dict(pin) for pin in PINNED_INPUTS],
            "outputs": [
                {"path": name, "bytes": len(blob), "sha256": sha256_bytes(blob)}
                for name, blob in sorted(outputs.items())
            ],
        }
        outputs["spec_manifest.json"] = canonical_json_bytes(manifest)
        return outputs


def write_dossier(out_dir: Path, artifacts: dict[str, bytes]) -> None:
    if out_dir.is_symlink():
        raise ValueError(f"{out_dir}: symlinked output directory not accepted")
    out_dir.mkdir(parents=True, exist_ok=True)
    for name, data in sorted(artifacts.items()):
        if not name or "/" in name or "\\" in name or "\x00" in name or name in {".", ".."}:
            raise ValueError(f"unsafe artifact filename: {name!r}")
        target = out_dir / name
        tmp_path = out_dir / f".{name}.tmp"
        if target.is_symlink() or tmp_path.is_symlink():
            raise ValueError(f"{out_dir}/{name}: symlinked target or temp path rejected")
        fd = os.open(
            tmp_path,
            os.O_WRONLY | os.O_CREAT | os.O_TRUNC | getattr(os, "O_NOFOLLOW", 0),
            0o644,
        )
        with os.fdopen(fd, "wb") as stream:
            stream.write(data)
        os.replace(tmp_path, target)


def check_dossier(repo: Path, out_rel: str, artifacts: dict[str, bytes]) -> None:
    out_dir = archive_path(repo, out_rel)
    if not out_dir.is_dir():
        raise ValueError(f"{out_rel}: dossier directory missing")
    present = {entry.name for entry in out_dir.iterdir()}
    expected = set(artifacts.keys())
    if present != expected:
        raise ValueError(f"{out_rel}: directory inventory {sorted(present)} differs from expected {sorted(expected)}")
    for name, expected_bytes in sorted(artifacts.items()):
        actual = read_bounded(out_dir, name, len(expected_bytes))
        if actual != expected_bytes:
            raise ValueError(f"{out_rel}/{name}: saved bytes differ from verified deterministic output")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--out", default=default_out_rel, help=f"relative output dossier directory (default: {default_out_rel})")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true", help="generate and write the dossier artifacts")
    mode.add_argument("--check", action="store_true", help="recompute and verify byte identity against saved dossier")
    try:
        args = parser.parse_args(argv)
    except SystemExit as exc:
        return 0 if exc.code == 0 else 1

    try:
        repo = args.repo_root.resolve()
        artifacts = build_artifacts(repo)
        if args.write:
            out_dir = archive_path(repo, args.out)
            write_dossier(out_dir, artifacts)
        else:
            check_dossier(repo, args.out, artifacts)
    except (ImportError, OSError, RuntimeError, ValueError) as exc:
        print(f"wave31 system spec failed: {exc}", file=sys.stderr)
        return 1

    manifest_sha = sha256_bytes(artifacts["spec_manifest.json"])
    print(json.dumps({
        "ok": True,
        "mode": "write" if args.write else "check",
        "dossier": args.out,
        "spec_manifest_sha256": manifest_sha,
        "files": {name: {"bytes": len(blob), "sha256": sha256_bytes(blob)} for name, blob in sorted(artifacts.items())},
    }, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
