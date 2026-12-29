#!/usr/bin/env python3
"""Offline Wave 30 preflight for the archived BACE molecular-dynamics proposal."""
from __future__ import annotations

import argparse
import json
import math
import sys
import tempfile
from pathlib import Path
from typing import Any

if __package__:
    from . import verify_bace_wave29_native_recognition_audit as wave29
    from .wave_common import offline_guard, safe_relative_path
else:
    import verify_bace_wave29_native_recognition_audit as wave29
    from wave_common import offline_guard, safe_relative_path


WAVE29_RECEIPT_SHA256 = "f55eab20d4a4b15e71e9671fc2d59acf5d5ea086c44291a04f2a26bae6d823ae"
WAVE29_RECEIPT_BYTE_LIMIT = 16 * 1024
RAW_CIF_DIR = Path("analysis") / "bace-pair-readiness-run-2026-12-15" / "raw" / "structures"
SNAPSHOT = Path("analysis") / "bace-wave30-md-preflight-run-2026-12-28" / "preflight.json"
TARGETS = {
    "7D2V": ("BACE1", "P56817", (32, 228)),
    "7D5B": ("BACE2", "Q9Y5Z0", (48, 241)),
}
ABSENT_INSERTION = {".", "?"}
CATALYTIC_ATOMS = ("CA", "OD1", "OD2")


def archive_path(root: Path, rel: str) -> Path:
    path = safe_relative_path(root, rel, label="preflight input")
    if path != root.resolve() / rel:
        raise ValueError(f"{rel}: symlinked paths are not accepted")
    return path


def read_bounded(root: Path, rel: str, byte_limit: int) -> bytes:
    path = archive_path(root, rel)
    if not path.is_file():
        raise ValueError(f"{rel}: expected a regular file")
    with path.open("rb") as stream:
        data = stream.read(byte_limit + 1)
    if len(data) > byte_limit:
        raise ValueError(f"{rel}: exceeds its byte limit")
    return data


def stage_pinned(source: Path, destination: Path, pin: dict[str, Any]) -> bytes:
    rel, size = pin["path"], pin["bytes"]
    data = read_bounded(source, rel, size)
    if len(data) != size or wave29.sha256_bytes(data) != pin["sha256"]:
        raise ValueError(f"{rel}: does not match the Wave 29 size or digest pin")
    target = destination / rel
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_bytes(data)
    return data


def stage_wave29(repo: Path, checked_repo: Path) -> tuple[dict[str, Any], dict[str, tuple[bytes, str]]]:
    """Stage exact receipted bytes for the verifier, which reopens files by path."""
    dossier = archive_path(repo, wave29.DEFAULT_DOSSIER_REL)
    receipt_bytes = read_bounded(dossier, "receipt.json", WAVE29_RECEIPT_BYTE_LIMIT)
    if wave29.sha256_bytes(receipt_bytes) != WAVE29_RECEIPT_SHA256:
        raise ValueError("Wave 29 receipt differs from the trusted pin")
    receipt = json.loads(receipt_bytes)
    if {entry.name for entry in dossier.iterdir()} != set(receipt["required_paths"]):
        raise ValueError("Wave 29 dossier files differ from the pinned receipt inventory")

    checked_dossier = checked_repo / wave29.DEFAULT_DOSSIER_REL
    evidence = {}
    for pin in receipt["outputs"]:
        data = stage_pinned(dossier, checked_dossier, pin)
        if pin["path"] in {"audit.json", "input_manifest.json"}:
            evidence[pin["path"]] = json.loads(data)
    (checked_dossier / "receipt.json").write_bytes(receipt_bytes)

    manifest = evidence["input_manifest.json"]
    wanted = {(RAW_CIF_DIR / f"{pdb_id}.cif").as_posix() for pdb_id in TARGETS}
    depositions = {}
    for pin in (manifest["policy"], receipt["generator"], *manifest["inputs"]):
        data = stage_pinned(repo, checked_repo, pin)
        if pin["path"] in wanted:
            depositions[pin["path"]] = (data, pin["sha256"])
    if depositions.keys() != wanted:
        raise ValueError("Wave 29 input manifest does not pin both deposits")
    return evidence["audit.json"], depositions


def only(rows: list[Any], label: str) -> Any:
    if len(rows) != 1:
        raise ValueError(f"expected exactly one {label}, found {len(rows)}")
    return rows[0]


def consecutive_ranges(positions: set[int]) -> list[list[int]]:
    result: list[list[int]] = []
    for pos in sorted(positions):
        if not result or pos != result[-1][-1] + 1:
            result.append([])
        result[-1].append(pos)
    return result


def complete_catalytic_site(sites: dict[str, set[str]]) -> bool:
    # A "." site is shared; do not combine atoms from mutually exclusive or unknown alternates.
    alternates = {alt for atom in CATALYTIC_ATOMS for alt in sites.get(atom, ()) if alt != "?"}
    return any(all({".", alt} & sites.get(atom, set()) for atom in CATALYTIC_ATOMS) for alt in alternates)


def inspect_deposition(cif_bytes: bytes, pdb_id: str) -> dict[str, Any]:
    import gemmi

    protein, accession, dyad = TARGETS[pdb_id]
    block = gemmi.cif.read_string(cif_bytes).sole_block()
    if block.name.upper() != pdb_id:
        raise ValueError(f"{pdb_id}: unexpected mmCIF block name")

    # Construct order is label_seq_id, not a presumed offset in author numbering.
    scheme: dict[int, tuple[int, str]] = {}
    for chain, label, name, auth, strand, ins in block.find(
        "_pdbx_poly_seq_scheme.",
        ["asym_id", "seq_id", "mon_id", "pdb_seq_num", "pdb_strand_id", "pdb_ins_code"],
    ):
        if chain != "A":
            continue
        pos = int(label)
        if strand != "A" or ins not in ABSENT_INSERTION or pos in scheme:
            raise ValueError(f"{pdb_id}: unsupported or ambiguous chain-A residue numbering")
        scheme[pos] = (int(auth), name)
    if (not scheme or set(scheme) != set(range(1, len(scheme) + 1))
            or any(scheme[i + 1][0] != scheme[i][0] + 1 for i in range(1, len(scheme)))):
        raise ValueError(f"{pdb_id}: invalid chain-A polymer sequence scheme")
    author_to_label = {auth: label for label, (auth, _) in scheme.items()}

    def sequence(labels: list[int] | range) -> str:
        return "".join(gemmi.find_tabulated_residue(scheme[label][1]).one_letter_code for label in labels)

    _, ref, ref_acc, first, last, db_first, db_last, auth_first, auth_last, *ins_codes = only(
        [list(row) for row in block.find(
            "_struct_ref_seq.",
            ["pdbx_strand_id", "ref_id", "pdbx_db_accession", "seq_align_beg", "seq_align_end",
             "db_align_beg", "db_align_end", "pdbx_auth_seq_align_beg", "pdbx_auth_seq_align_end",
             "pdbx_seq_align_beg_ins_code", "pdbx_seq_align_end_ins_code",
             "pdbx_db_align_beg_ins_code", "pdbx_db_align_end_ins_code"],
        ) if row[0] == "A"], f"{pdb_id} chain-A reference alignment",
    )
    _, db, db_accession, ref_begin, raw_ref_sequence = only(
        [list(row) for row in block.find(
            "_struct_ref.", ["id", "db_name", "pdbx_db_accession", "pdbx_align_begin", "pdbx_seq_one_letter_code"],
        ) if row[0] == ref], f"{pdb_id} aligned reference",
    )
    start, end, db_start, db_end = map(int, (first, last, db_first, db_last))
    ref_sequence = "".join(gemmi.cif.as_string(raw_ref_sequence).split())
    if (db != "UNP" or ref_acc != accession or db_accession != accession
            or not 1 <= start <= end <= len(scheme) or not 1 <= db_start <= db_end
            or db_end - db_start != end - start or ref_sequence != sequence(range(start, end + 1))
            or int(ref_begin) != db_start or (int(auth_first), int(auth_last)) != (scheme[start][0], scheme[end][0])
            or any(code not in ABSENT_INSERTION for code in ins_codes)):
        raise ValueError(f"{pdb_id}: not a sequence-verified contiguous UniProt alignment")

    # The deposited unseen-residue table must agree with the model-1 positive-occupancy C-alpha inventory.
    seen_atoms: dict[int, dict[str, set[str]]] = {}
    for label_chain, auth_chain, model, label, auth, name, atom, alt, occ, ins in block.find(
        "_atom_site.", ["label_asym_id", "auth_asym_id", "pdbx_PDB_model_num", "label_seq_id",
                        "auth_seq_id", "label_comp_id", "label_atom_id", "label_alt_id",
                        "occupancy", "pdbx_PDB_ins_code"],
    ):
        if label_chain != "A" or model != "1":
            continue
        pos, occupancy = int(label), float(occ)
        if (auth_chain != "A" or ins not in ABSENT_INSERTION or scheme.get(pos) != (int(auth), name)
                or not math.isfinite(occupancy) or not 0 <= occupancy <= 1):
            raise ValueError(f"{pdb_id}: invalid chain-A atom-site record")
        if occupancy > 0:
            seen_atoms.setdefault(pos, {}).setdefault(atom, set()).add(alt)

    missing: set[int] = set()
    for label_chain, auth_chain, model, polymer, label, auth, name, ins in block.find(
        "_pdbx_unobs_or_zero_occ_residues.",
        ["label_asym_id", "auth_asym_id", "PDB_model_num", "polymer_flag", "label_seq_id",
         "auth_seq_id", "label_comp_id", "PDB_ins_code"],
    ):
        if label_chain != "A" or model != "1" or polymer != "Y":
            continue
        pos = int(label)
        if (auth_chain != "A" or ins not in ABSENT_INSERTION or pos in missing
                or scheme.get(pos) != (int(auth), name)):
            raise ValueError(f"{pdb_id}: invalid chain-A unobserved-residue record")
        missing.add(pos)

    seen_ca = {label for label, atoms in seen_atoms.items() if "CA" in atoms}
    if not seen_ca or set(scheme) - seen_ca != missing or set(seen_atoms) != seen_ca:
        raise ValueError(f"{pdb_id}: unobserved residues disagree with atom-site coverage")

    gaps = []
    for labels in consecutive_ranges(missing):
        lo, hi = labels[0], labels[-1]
        gaps.append({
            "kind": "n_terminal" if lo == 1 else "c_terminal" if hi == len(scheme) else "internal",
            "author_start": scheme[lo][0], "author_end": scheme[hi][0],
            "residue_count": len(labels), "sequence": sequence(labels),
        })

    catalytic_aspartates = []
    for auth in dyad:
        label = author_to_label.get(auth, 0)
        if (not start <= label <= end or scheme[label][1] != "ASP"
                or not complete_catalytic_site(seen_atoms.get(label, {}))):
            raise ValueError(f"{pdb_id}: catalytic ASP {auth} has no compatible observed atom set")
        catalytic_aspartates.append({
            "author_seq_id": auth, "label_seq_id": label, "uniprot_position": db_start + label - start,
        })
    return {
        "pdb_id": pdb_id, "protein": protein, "chain": "A", "model": 1,
        "uniprot_accession": accession, "catalytic_aspartates": catalytic_aspartates,
        "construct_residue_count": len(scheme), "observed_ca_count": len(seen_ca),
        "unobserved_residue_ranges": gaps,
    }


def check_archived_gaps(targets: list[dict[str, Any]], old_audit: dict[str, Any]) -> None:
    by_id = {
        row["pdb_id"]: {f"A{gap['author_start']}-{gap['author_end']}": gap["sequence"]
                        for gap in row["unobserved_residue_ranges"] if gap["kind"] == "internal"}
        for row in targets
    }
    bace1 = {row["range"] for row in old_audit["blockers"]["blockers"]
             if row["pdb_id"] == "7D2V" and row["code"] == "INTERNAL_CHAIN_GAP_NO_CONSERVATIVE_ENVELOPE"}
    bace2 = {row["range"]: row["sequence"] for row in old_audit["gap_noninterference"]["gaps"]
             if row["classification"] == "UNKNOWN"}
    if not bace1 or not bace2 or set(by_id["7D2V"]) != bace1 or by_id["7D5B"] != bace2:
        raise ValueError("deposited internal gaps disagree with the verified Wave 29 audit")


def build_report(repo: Path) -> dict[str, Any]:
    with offline_guard(), tempfile.TemporaryDirectory(prefix="bace-md-preflight-") as tmp:
        checked_repo = Path(tmp)
        old_audit, depositions = stage_wave29(repo, checked_repo)
        verification = wave29.verify_dossier(
            checked_repo, checked_repo / wave29.DEFAULT_DOSSIER_REL, WAVE29_RECEIPT_SHA256,
        )
        if verification["ok"] is not True:
            raise ValueError(f"Wave 29 verification failed: {', '.join(verification['error_codes'])}")
        targets = []
        for pdb_id in TARGETS:
            rel = (RAW_CIF_DIR / f"{pdb_id}.cif").as_posix()
            raw, digest = depositions[rel]
            targets.append({**inspect_deposition(raw, pdb_id), "source": {"path": rel, "sha256": digest}})
        check_archived_gaps(targets, old_audit)

    blockers, flags = old_audit["blockers"], old_audit["flags"]
    return {
        "schema": "reversible-iris-color-change/bace-md-preflight/1", "wave": 30,
        "status": "blocked", "gpu_launch_allowed": False, "in_silico_only": True,
        "blocking_reasons": ["DEPOSITED_INTERNAL_GAPS", "NO_REVIEWED_MD_SYSTEM_SPEC"],
        "targets": targets,
        "archived_control": {
            "wave29_receipt_sha256": WAVE29_RECEIPT_SHA256,
            "receptor_state_status": blockers["status"], "structural_blocker_count": blockers["blocker_count"],
            "native_gate_cleared": flags["native_gate_cleared"],
            "candidate_promotion_allowed": flags["candidate_promotion_allowed"],
        },
        "execution": {"colab_jobs_launched": 0, "compute_units_consumed": 0, "trajectories_generated": 0},
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=Path(__file__).resolve().parents[1])
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true", help="compare with the saved preflight snapshot")
    mode.add_argument("--require-ready", action="store_true", help="exit 2 for a verified no-go")
    try:
        args = parser.parse_args(argv)
    except SystemExit as exc:
        # argparse normally also exits 2 for bad usage; reserve 2 for a verified no-go.
        return 0 if exc.code == 0 else 1
    try:
        report = build_report(args.repo_root)
        payload = wave29.json_bytes(report)
        if args.check and read_bounded(args.repo_root, SNAPSHOT.as_posix(), len(payload)) != payload:
            raise ValueError("preflight snapshot differs from the verified report")
    except (ImportError, OSError, RuntimeError, ValueError) as exc:
        print(f"preflight verification failed: {exc}", file=sys.stderr)
        return 1
    print(payload.decode("ascii"), end="")
    return 2 if args.require_ready and not report["gpu_launch_allowed"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
