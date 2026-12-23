#!/usr/bin/env python3
"""Generate the additive, offline Wave 15 expanded-donor evidence dossier.

Raw RCSB mmCIF bytes were downloaded once on 2026-12-16 into the separate dated
input directory. This driver never uses the network, builds models, transfers
coordinates, repairs receptors, or docks. Every generated claim remains blocked.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import shlex
import shutil
import subprocess
import sys
import tempfile
from functools import lru_cache
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
WAVE11 = REPO_ROOT / "analysis" / "bace-pair-readiness-run-2026-12-15"
WAVE12 = REPO_ROOT / "analysis" / "bace-verubecestat-redocking-run-2026-12-15"
WAVE13 = REPO_ROOT / "analysis" / "bace-receptor-state-policy-run-2026-12-16"
WAVE14 = REPO_ROOT / "analysis" / "bace-template-feasibility-run-2026-12-16"
RAW_ROOT = REPO_ROOT / "analysis" / "bace-expanded-donor-raw-2026-12-16"
OUT = REPO_ROOT / "analysis" / "bace-expanded-donor-run-2026-12-16"
BASE_COMMIT = "ad691a189db3b41de5e232889cb6ba9983837065"
BRANCH = "wave15-expanded-donor-modeling-2026-12-16"  # SECRETS-GUARD-IGNORE: public wave branch label
STATUS = "EXPANDED_DONOR_MODELING_BLOCKED"
WAVE13_MANIFEST_SHA256 = "ebee50c05ae8a4a3cc28970372daf2d0d46e07bf8754aa19270b857937c0a43c"
WAVE13_RECEIPT_SHA256 = "c6c8476d725a6a58759f976311bcb72aec8d847411cc7889e7eb656ad9cad2fe"
WAVE14_MANIFEST_SHA256 = "f3ca7a31ea7c648ce2bfa38e2dfadde0337bb445c9d0d598453a171f27b05873"
WAVE14_RECEIPT_SHA256 = "1dd55035fcc2039378de45c08c77f0bd65d803433b95e664e9b5a8240b2dc6c5"
SEEDS = [20261215, 20261216, 20261217, 20261218]
HIGH_B = 80.0
PDBS = ["7MYI", "7MYR", "1FKN", "3ZKM", "3ZKN", "4BFB", "7N4N", "5HU1"]
BACE1 = ["7MYI", "7MYR", "1FKN", "5HU1"]
BACE2 = ["3ZKM", "3ZKN", "4BFB", "7N4N"]
TARGET_OF = {pdb: "BACE1" for pdb in BACE1} | {pdb: "BACE2" for pdb in BACE2}
UNIPROT = {"BACE1": "P56817", "BACE2": "Q9Y5Z0"}
TARGET_RAW_SHA256 = {
    "7D2V": "2ae0b06b2f2f787eb5e6e1c1daea7b858e239c47c68c5179e345d6b17ae9735c",
    "7D5B": "0e65b557e095a3b19adcee48d97f87897c329ea953090bcba555d30331098f6f",
}
RAW_SHA256 = {
    "7MYI": "895988d9d0698a6465384011a40bdc3ded142f6a70b0b2a5a9239a60ad1530a3",
    "7MYR": "fbdf36109522637eff885a21e65d9128e96bf88b7284bdf5ad3c99c9e83d7c65",
    "1FKN": "1b80aa683a0bf2186996d2a8f571196edba5305015e7e57faed966b98da1f626",
    "3ZKM": "378f41516db31b995d8b9d89563e66bac2fa31978fea93215b5b0a10ee97cccf",
    "3ZKN": "10d1825da22428d61e4c42f7e167afdc62c80a7fd7722ff68d638636db57e24c",
    "4BFB": "435c6199c5e5a1c2fa402bc4a94d7cb14f317ef6686356793bcda543189bea54",
    "7N4N": "3e2a93e4bb5c621a720aa403630547a46b5c2d27b96b2cd2bf55d42e18ea1be0",
    "5HU1": "fc6d2c93f1ef3805ec4f079895f9e7cecce7efeab264614ab0d02033e1fdb066",
}
RETRIEVED_AT = {
    "7MYI": "2026-12-16T21:41:11Z", "7MYR": "2026-12-16T21:41:11Z",
    "1FKN": "2026-12-16T21:41:12Z", "3ZKM": "2026-12-16T21:41:13Z",
    "3ZKN": "2026-12-16T21:41:14Z", "4BFB": "2026-12-16T21:41:14Z",
    "7N4N": "2026-12-16T21:41:15Z", "5HU1": "2026-12-16T21:41:15Z",
}
RAW_BYTES = {
    "7MYI": 1389352, "7MYR": 794050, "1FKN": 726747, "3ZKM": 1418009,
    "3ZKN": 1417006, "4BFB": 842429, "7N4N": 1577037, "5HU1": 778819,
}
HEAVY = {
    "ALA": {"N", "CA", "C", "O", "CB"}, "ARG": {"N", "CA", "C", "O", "CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"},
    "ASN": {"N", "CA", "C", "O", "CB", "CG", "OD1", "ND2"}, "ASP": {"N", "CA", "C", "O", "CB", "CG", "OD1", "OD2"},
    "CYS": {"N", "CA", "C", "O", "CB", "SG"}, "GLN": {"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "NE2"},
    "GLU": {"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "OE2"}, "GLY": {"N", "CA", "C", "O"},
    "HIS": {"N", "CA", "C", "O", "CB", "CG", "ND1", "CD2", "CE1", "NE2"}, "ILE": {"N", "CA", "C", "O", "CB", "CG1", "CG2", "CD1"},
    "LEU": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2"}, "LYS": {"N", "CA", "C", "O", "CB", "CG", "CD", "CE", "NZ"},
    "MET": {"N", "CA", "C", "O", "CB", "CG", "SD", "CE"}, "PHE": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"},
    "PRO": {"N", "CA", "C", "O", "CB", "CG", "CD"}, "SER": {"N", "CA", "C", "O", "CB", "OG"},
    "THR": {"N", "CA", "C", "O", "CB", "OG1", "CG2"}, "TRP": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"},
    "TYR": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"}, "VAL": {"N", "CA", "C", "O", "CB", "CG1", "CG2"},
}
REGIONS = {
    "7D2V_A157-168": {"target_pdb_id": "7D2V", "target": "BACE1", "start": 157, "end": 168, "donors": BACE1},
    "7D5B_A176-182": {"target_pdb_id": "7D5B", "target": "BACE2", "start": 176, "end": 182, "donors": BACE2},
    "7D5B_A286-287": {"target_pdb_id": "7D5B", "target": "BACE2", "start": 286, "end": 287, "donors": BACE2},
    "7D5B_A323-329": {"target_pdb_id": "7D5B", "target": "BACE2", "start": 323, "end": 329, "donors": BACE2},
}
EXPRESSION_TAG = [{"seq_num": "1", "db_seq_num": "", "mon_id": "MET", "db_mon_id": "", "details": "expression tag"}]
SPECS = {
    "7MYI": {"chains": ["A", "B"], "polymer": {"A": "1", "B": "1"}, "sequence_length": 442, "title": "BACE-1 in complex with compound #6", "resolution": 1.25, "mutations": EXPRESSION_TAG * 2, "mutation_summary": "WT human BACE1; two struct_ref_seq_dif records identify only the N-terminal MET expression tag, not an engineered amino-acid substitution", "ligands": [{"ccd_id": "ZQS", "chains": ["A", "B"], "context": "compound #6 inhibitor"}], "helper": {"class": "none", "chains": []}},
    "7MYR": {"chains": ["A", "B"], "polymer": {"A": "1", "B": "1"}, "sequence_length": 442, "title": "BACE-1 in complex with compound #18", "resolution": 1.72, "mutations": EXPRESSION_TAG * 2, "mutation_summary": "WT human BACE1; two struct_ref_seq_dif records identify only the N-terminal MET expression tag, not an engineered amino-acid substitution", "ligands": [{"ccd_id": "ZRD", "chains": ["A", "B"], "context": "compound #18 inhibitor"}], "helper": {"class": "none", "chains": []}},
    "1FKN": {"chains": ["A", "B"], "polymer": {"A": "1", "B": "1", "C": "2", "D": "2"}, "sequence_length": 391, "title": "Structure of Beta-Secretase Complexed with Inhibitor", "resolution": 1.90, "mutations": [], "mutation_summary": "WT human BACE1; no struct_ref_seq_dif mutation or expression-tag record", "ligands": [{"ccd_id": "1OL", "chains": ["C", "D"], "context": "deposited peptide inhibitor chains"}], "helper": {"class": "none", "chains": []}},
    "3ZKM": {"chains": ["A", "B"], "polymer": {"A": "1", "B": "1", "C": "2", "D": "3", "H": "2", "L": "3"}, "sequence_length": 386, "title": "BACE2 FAB COMPLEX", "resolution": 1.85, "mutations": [], "mutation_summary": "WT human BACE2; no struct_ref_seq_dif mutation record", "ligands": [], "helper": {"class": "Fab", "chains": ["C", "D", "H", "L"]}},
    "3ZKN": {"chains": ["A", "B"], "polymer": {"A": "1", "B": "1", "C": "2", "D": "3", "H": "2", "L": "3"}, "sequence_length": 386, "title": "BACE2 FAB INHIBITOR COMPLEX", "resolution": 2.00, "mutations": [], "mutation_summary": "WT human BACE2; no struct_ref_seq_dif mutation record", "ligands": [{"ccd_id": "WZV", "chains": ["A", "B"], "context": "deposited inhibitor"}], "helper": {"class": "Fab", "chains": ["C", "D", "H", "L"]}},
    "4BFB": {"chains": ["A", "B"], "polymer": {"A": "1", "B": "1", "D": "2", "E": "2"}, "sequence_length": 386, "title": "BACE2 XAPERONE COMPLEX", "resolution": 2.21, "mutations": [], "mutation_summary": "WT human BACE2; no struct_ref_seq_dif mutation record", "ligands": [{"ccd_id": "B3P", "chains": ["B"], "context": "chain-B ligand; chain A has no B3P copy"}], "helper": {"class": "Xaperone; same helper class as 7D5B", "chains": ["D", "E"]}},
    "7N4N": {"chains": ["A"], "polymer": {"A": "1", "D": "2"}, "sequence_length": 386, "title": "BACE-2 in complex with ligand 36", "resolution": 1.41, "mutations": [], "mutation_summary": "WT human BACE2; no struct_ref_seq_dif mutation record", "ligands": [{"ccd_id": "0BK", "chains": ["A"], "context": "ligand 36"}], "helper": {"class": "Xaperone", "chains": ["D"]}},
    "5HU1": {"chains": ["A", "B"], "polymer": {"A": "1", "B": "1"}, "sequence_length": 412, "title": "BACE1 in complex with (R)-N-(3-(3-amino-2,5-dimethyl-1,1-dioxido-5,6-dihydro-2H-1,2,4-thiadiazin-5-yl)-4-fluorophenyl)-5-fluoropicolinamide", "resolution": 1.50, "mutations": [], "mutation_summary": "WT human BACE1; no struct_ref_seq_dif mutation record", "ligands": [{"ccd_id": "66F", "chains": ["A", "B"], "context": "verubecestat / MK-8931"}], "helper": {"class": "none", "chains": []}},
}


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sha_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def meta(path: Path) -> dict[str, Any]:
    return {"bytes": path.stat().st_size, "sha256": sha(path)}


def write_bytes(path: Path, data: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)


def write_json(path: Path, payload: Any) -> None:
    write_bytes(path, (json.dumps(payload, indent=2, allow_nan=False) + "\n").encode())


def load_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def rel(path: Path, root: Path) -> str:
    return path.relative_to(root).as_posix()


def loop_rows(text: str, category: str) -> list[dict[str, str]]:
    lines = text.splitlines()
    prefix = "_" + category + "."
    for index, line in enumerate(lines):
        if line.strip() != "loop_":
            continue
        cursor = index + 1
        columns = []
        while cursor < len(lines) and lines[cursor].startswith(prefix):
            columns.append(lines[cursor].strip())
            cursor += 1
        if not columns:
            continue
        rows = []
        while cursor < len(lines) and lines[cursor].strip() and not lines[cursor].startswith(("_", "#", "loop_")):
            values = shlex.split(lines[cursor], posix=True)
            require(len(values) == len(columns), f"malformed mmCIF {category}")
            rows.append({column.split(".", 1)[1]: value for column, value in zip(columns, values)})
            cursor += 1
        return rows
    return []


def scalar_rows(text: str, category: str) -> list[dict[str, str]]:
    prefix = "_" + category + "."
    values = {}
    for line in text.splitlines():
        if line.startswith(prefix):
            fields = shlex.split(line, posix=True)
            require(len(fields) == 2, f"malformed scalar mmCIF {category}")
            values[fields[0].split(".", 1)[1]] = fields[1]
    return [values] if values else []


def scalar(text: str, key: str) -> str:
    lines = text.splitlines()
    for index, line in enumerate(lines):
        if not line.startswith(key):
            continue
        fields = shlex.split(line, posix=True)
        require(1 <= len(fields) <= 2, f"malformed mmCIF scalar {key}")
        if len(fields) == 2:
            return fields[1]
        require(index + 1 < len(lines) and lines[index + 1].startswith(";"), f"missing mmCIF scalar {key}")
        values = []
        for value in lines[index + 1:]:
            if value == ";":
                return "\n".join(values)
            values.append(value[1:] if value.startswith(";") else value)
    raise ValueError(f"missing mmCIF scalar: {key}")


def clean(value: str | None) -> str:
    return "" if value in {None, "", ".", "?"} else value


def atom_record(row: dict[str, str]) -> dict[str, Any]:
    return {
        "chain": row["auth_asym_id"], "label_chain": row["label_asym_id"], "resname": row["auth_comp_id"],
        "resseq": row["auth_seq_id"], "label_seq": clean(row.get("label_seq_id")), "atom": row["auth_atom_id"],
        "element": row["type_symbol"].upper(), "altloc": clean(row.get("label_alt_id")),
        "occupancy": float(row["occupancy"]), "b_factor": float(row["B_iso_or_equiv"]),
        "xyz": [float(row["Cartn_x"]), float(row["Cartn_y"]), float(row["Cartn_z"])],
        "entity_id": row.get("label_entity_id", ""), "group": row.get("group_PDB", ""),
    }


def distance(left: list[float], right: list[float]) -> float:
    return math.sqrt(sum((a - b) ** 2 for a, b in zip(left, right)))


def tree_record(root: Path) -> dict[str, Any]:
    files = sorted(path for path in root.rglob("*") if path.is_file())
    digest = sha_bytes("".join(f"{path.relative_to(root).as_posix()}\0{sha(path)}\n" for path in files).encode())
    return {"file_count": len(files), "tree_sha256": digest}


def mutation_records(text: str) -> list[dict[str, str]]:
    return [{"seq_num": row.get("seq_num", ""), "db_seq_num": clean(row.get("db_seq_num")), "mon_id": row.get("mon_id", ""), "db_mon_id": clean(row.get("db_mon_id")), "details": row.get("details", "")} for row in loop_rows(text, "struct_ref_seq_dif")]


def revision_records(text: str) -> list[dict[str, str]]:
    return [{"ordinal": row.get("ordinal", ""), "data_content_type": row.get("data_content_type", ""), "major_revision": row.get("major_revision", ""), "minor_revision": row.get("minor_revision", ""), "revision_date": row.get("revision_date", "")} for row in loop_rows(text, "pdbx_audit_revision_history")]


@lru_cache(maxsize=None)
def target_data(pdb: str) -> dict[str, Any]:
    path = WAVE11 / "raw" / "structures" / f"{pdb}.cif"
    require(sha(path) == TARGET_RAW_SHA256[pdb], f"{pdb}: target raw mmCIF hash drift")
    text = path.read_text(encoding="utf-8")
    sequence = [row["mon_id"] for row in loop_rows(text, "entity_poly_seq") if row.get("entity_id") == "1" and row.get("hetero", "n").lower() == "n"]
    expected = 416 if pdb == "7D2V" else 386
    require(len(sequence) == expected and all(name in HEAVY for name in sequence), f"{pdb}: target sequence drift")
    refs = [row for row in (loop_rows(text, "struct_ref_seq") or scalar_rows(text, "struct_ref_seq")) if row.get("pdbx_strand_id") == "A"]
    require(len(refs) == 1 and refs[0].get("pdbx_db_accession") == UNIPROT["BACE1" if pdb == "7D2V" else "BACE2"], f"{pdb}: target UniProt drift")
    return {"pdb_id": pdb, "sequence": sequence, "sequence_sha256": sha_bytes(",".join(sequence).encode())}


@lru_cache(maxsize=None)
def source_data(pdb: str) -> dict[str, Any]:
    spec = SPECS[pdb]
    path = RAW_ROOT / f"{pdb}.cif"
    require(path.stat().st_size == RAW_BYTES[pdb] and sha(path) == RAW_SHA256[pdb], f"{pdb}: raw donor byte/hash drift")
    text = path.read_text(encoding="utf-8")
    require(scalar(text, "_entry.id") == pdb and scalar(text, "_struct.entry_id") == pdb and scalar(text, "_struct.title") == spec["title"], f"{pdb}: accession/title drift")
    require(float(scalar(text, "_refine.ls_d_res_high")) == spec["resolution"] and scalar(text, "_exptl.method") == "X-RAY DIFFRACTION", f"{pdb}: method/resolution drift")
    revisions = revision_records(text)
    require(revisions and [int(row["ordinal"]) for row in revisions] == list(range(1, len(revisions) + 1)) and all(row["data_content_type"] == "Structure model" and row["revision_date"] for row in revisions), f"{pdb}: mmCIF revision history drift")
    deposition_date = scalar(text, "_pdbx_database_status.recvd_initial_deposition_date")
    atoms = [atom_record(row) for row in loop_rows(text, "atom_site") if row.get("pdbx_PDB_model_num", "1") == "1"]
    sequence = [row["mon_id"] for row in loop_rows(text, "entity_poly_seq") if row.get("entity_id") == "1" and row.get("hetero", "n").lower() == "n"]
    require(len(sequence) == spec["sequence_length"] and all(name in HEAVY for name in sequence), f"{pdb}: receptor sequence identity/length drift")
    polymer = {}
    for atom in atoms:
        if atom["group"] == "ATOM":
            require(atom["chain"] not in polymer or polymer[atom["chain"]] == atom["entity_id"], f"{pdb}: polymer chain/entity substitution")
            polymer[atom["chain"]] = atom["entity_id"]
    require(polymer == spec["polymer"], f"{pdb}: polymer/helper chain inventory drift")
    refs = loop_rows(text, "struct_ref_seq")
    for chain in spec["chains"]:
        selected = [row for row in refs if row.get("pdbx_strand_id") == chain]
        require(len(selected) == 1 and selected[0].get("pdbx_db_accession") == UNIPROT[TARGET_OF[pdb]] and selected[0].get("pdbx_PDB_id_code", pdb).upper() == pdb, f"{pdb} {chain}: receptor UniProt/accession drift")
    mutations = mutation_records(text)
    require(mutations == spec["mutations"], f"{pdb}: mutation/expression-tag context drift")
    hetero = {}
    for atom in atoms:
        if atom["group"] != "HETATM" or atom["resname"] == "HOH" or atom["element"] == "H":
            continue
        key = (atom["chain"], atom["entity_id"], atom["resname"], atom["resseq"])
        hetero[key] = hetero.get(key, 0) + 1
    hetero_inventory = [{"chain": chain, "entity_id": entity, "ccd_id": resname, "resseq": resseq, "heavy_atom_record_count": count} for (chain, entity, resname, resseq), count in sorted(hetero.items())]
    return {"pdb_id": pdb, "entry_id": pdb, "deposition_date": deposition_date, "revision_history": revisions, "current_revision": revisions[-1], "atoms": atoms, "sequence": sequence, "sequence_sha256": sha_bytes(",".join(sequence).encode()), "polymer_chain_entities": polymer, "mutation_records": mutations, "hetero_inventory": hetero_inventory}


@lru_cache(maxsize=None)
def label_auth(pdb: str, chain: str) -> dict[int, set[int]]:
    result: dict[int, set[int]] = {}
    for atom in source_data(pdb)["atoms"]:
        if atom["chain"] == chain and atom["entity_id"] == "1" and atom["group"] == "ATOM" and atom["label_seq"]:
            result.setdefault(int(atom["label_seq"]), set()).add(int(atom["resseq"]))
    return result


def alignment_map(target: list[str], donor: list[str]) -> dict[int, int | None]:
    """Deterministic full-construct Needleman-Wunsch map of one-based labels."""
    n, m = len(target), len(donor)
    scores = [[0] * (m + 1) for _ in range(n + 1)]
    moves = [[""] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        scores[i][0], moves[i][0] = -2 * i, "U"
    for j in range(1, m + 1):
        scores[0][j], moves[0][j] = -2 * j, "L"
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            options = [(scores[i - 1][j - 1] + (2 if target[i - 1] == donor[j - 1] else -1), "D"), (scores[i - 1][j] - 2, "U"), (scores[i][j - 1] - 2, "L")]
            scores[i][j], moves[i][j] = max(options, key=lambda item: (item[0], {"D": 0, "U": 1, "L": 2}[item[1]]))
    result: dict[int, int | None] = {}
    i, j = n, m
    while i or j:
        move = moves[i][j]
        if move == "D":
            result[i] = j
            i, j = i - 1, j - 1
        elif move == "U":
            result[i] = None
            i -= 1
        else:
            j -= 1
    return result


@lru_cache(maxsize=None)
def cached_alignment(target_pdb: str, pdb: str) -> dict[int, int | None]:
    return alignment_map(target_data(target_pdb)["sequence"], source_data(pdb)["sequence"])


def target_label(target_pdb: str, number: int) -> int:
    if target_pdb == "7D2V":
        require(156 <= number <= 169, f"unmapped 7D2V target residue {number}")
        return number + 23
    require(175 <= number <= 183 or 285 <= number <= 288 or 322 <= number <= 330, f"unmapped 7D5B target residue {number}")
    return number - 12


def mapped_label(target_pdb: str, pdb: str, number: int) -> int:
    label = target_label(target_pdb, number)
    donor_label = cached_alignment(target_pdb, pdb).get(label)
    require(donor_label is not None and target_data(target_pdb)["sequence"][label - 1] == source_data(pdb)["sequence"][donor_label - 1], f"{target_pdb}->{pdb} {number}: full-sequence mapping failure")
    return donor_label


def donor_auth(pdb: str, target_number: int) -> int:
    return target_number + 61 if pdb == "5HU1" else target_number


def residue_atoms(data: dict[str, Any], chain: str, auth_number: int) -> list[dict[str, Any]]:
    return [atom for atom in data["atoms"] if atom["chain"] == chain and atom["entity_id"] == "1" and atom["group"] == "ATOM" and atom["resname"] in HEAVY and atom["element"] != "H" and int(atom["resseq"]) == auth_number]


def state_completeness(atoms: list[dict[str, Any]], resname: str) -> dict[str, Any]:
    states = {}
    for state in sorted({atom["altloc"] for atom in atoms}):
        selected = [atom for atom in atoms if atom["altloc"] == state]
        positive = {atom["atom"] for atom in selected if atom["occupancy"] > 0}
        states[state or "blank"] = {
            "deposited_atom_names": sorted({atom["atom"] for atom in selected}),
            "positive_occupancy_atom_names": sorted(positive),
            "zero_occupancy_atom_names": sorted({atom["atom"] for atom in selected if atom["occupancy"] <= 0}),
            "missing_standard_heavy_atoms": sorted(HEAVY[resname] - positive),
            "occupancies": sorted({atom["occupancy"] for atom in selected}),
            "complete_standard_heavy_atoms": positive == HEAVY[resname] and len(selected) == len(HEAVY[resname]),
        }
    return states


def quality(atoms: list[dict[str, Any]]) -> dict[str, Any]:
    positive = [atom for atom in atoms if atom["occupancy"] > 0]
    factors = [atom["b_factor"] for atom in positive]
    return {
        "deposited_heavy_atom_record_count": len(atoms), "positive_occupancy_heavy_atom_count": len(positive),
        "zero_occupancy_heavy_atom_count": len(atoms) - len(positive),
        "altlocs": sorted({atom["altloc"] for atom in atoms if atom["altloc"]}),
        "occupancy_min": min((atom["occupancy"] for atom in positive), default=None),
        "occupancy_max": max((atom["occupancy"] for atom in positive), default=None),
        "B_factor_min": min(factors) if factors else None, "B_factor_max": max(factors) if factors else None,
        "B_factor_mean": sum(factors) / len(factors) if factors else None,
        "atoms_with_B_ge_80": sum(value >= HIGH_B for value in factors),
        "very_high_B_factor_flag": any(value >= HIGH_B for value in factors),
        "B_factor_flag_is_not_a_validation_cutoff": True,
    }


def flank_record(data: dict[str, Any], pdb: str, chain: str, target_pdb: str, target_number: int, segment: list[dict[str, Any]]) -> dict[str, Any]:
    donor_label = mapped_label(target_pdb, pdb, target_number)
    auth = donor_auth(pdb, target_number)
    atoms = residue_atoms(data, chain, auth)
    resname = target_data(target_pdb)["sequence"][target_label(target_pdb, target_number) - 1]
    require(data["sequence"][donor_label - 1] == resname and (not atoms or all(atom["resname"] == resname for atom in atoms)), f"{pdb} {chain} {target_number}: flank identity drift")
    observed = label_auth(pdb, chain).get(donor_label, set())
    require(not observed or observed == {auth}, f"{pdb} {chain} {target_number}: flank author/label drift")
    states = state_completeness(atoms, resname)
    distances = [distance(atom["xyz"], other["xyz"]) for atom in segment for other in atoms if atom["occupancy"] > 0 and other["occupancy"] > 0]
    return {
        "target_resseq": target_number, "donor_label_seq": donor_label, "donor_auth_seq": auth, "resname": resname,
        "deposited": bool(atoms), "complete_altloc_states": [state for state, row in states.items() if row["complete_standard_heavy_atoms"]],
        "per_altloc_completeness": states, "quality": quality(atoms),
        "minimum_segment_distance_angstrom": min(distances) if distances else None,
        "segment_contacts_4_5A": sum(value <= 4.5 for value in distances),
    }


def coverage_record(raw: dict[str, Any], region_id: str, region: dict[str, Any], pdb: str, chain: str) -> dict[str, Any]:
    data = raw[pdb]
    target_pdb = region["target_pdb_id"]
    numbers = list(range(region["start"], region["end"] + 1))
    maps, states_by_residue, quality_by_residue, all_atoms = {}, {}, {}, []
    for number in numbers:
        target_label_seq = target_label(target_pdb, number)
        donor_label = mapped_label(target_pdb, pdb, number)
        auth = donor_auth(pdb, number)
        atoms = residue_atoms(data, chain, auth)
        resname = target_data(target_pdb)["sequence"][target_label_seq - 1]
        require(data["sequence"][donor_label - 1] == resname and (not atoms or all(atom["resname"] == resname for atom in atoms)), f"{pdb} {chain} {number}: donor identity drift")
        observed = label_auth(pdb, chain).get(donor_label, set())
        require(not observed or observed == {auth}, f"{pdb} {chain} {number}: author/label mapping drift")
        maps[str(number)] = {"target_label_seq": target_label_seq, "donor_label_seq": donor_label, "donor_auth_seq": auth, "resname": resname}
        states_by_residue[str(number)] = state_completeness(atoms, resname)
        quality_by_residue[str(number)] = quality(atoms)
        all_atoms.extend(atoms)
    deposited = [number for number in numbers if states_by_residue[str(number)]]
    positive = [number for number in numbers if any(state["positive_occupancy_atom_names"] for state in states_by_residue[str(number)].values())]
    complete = [number for number in numbers if any(state["complete_standard_heavy_atoms"] for state in states_by_residue[str(number)].values())]
    positive_atoms = [atom for atom in all_atoms if atom["occupancy"] > 0]
    flanks = {label: flank_record(data, pdb, chain, target_pdb, number, positive_atoms) for label, number in [("before", region["start"] - 1), ("after", region["end"] + 1)]}
    full_complete = len(complete) == len(numbers)
    return {
        "pdb_id": pdb, "target": region["target"], "target_pdb_id": target_pdb, "target_range": f"A{region['start']}-{region['end']}",
        "target_residue_count": len(numbers), "target_entity_id": "1", "donor_entity_id": "1", "chain": chain,
        "target_template_residue_map": maps, "per_residue_altloc_completeness": states_by_residue, "per_residue_quality": quality_by_residue,
        "deposited_fragment_residues": deposited, "positive_occupancy_fragment_residues": positive, "atom_complete_fragment_residues": complete,
        "deposited_fragment_count": len(deposited), "positive_occupancy_fragment_count": len(positive), "atom_complete_fragment_count": len(complete),
        "complete_local_donor_for_full_segment": full_complete,
        "atom_complete_segment_coordinate_source": full_complete, "validated_native_like_template": False,
        "native_loop_or_target_segment_claim_allowed": False, "template_coordinates_are_target_native": False,
        "donor_atoms_copied_to_target": False, "native_contact_recovery_inferred": False,
        "validation_status": "atom_complete_coordinates_require_modeling_and_independent_validation" if full_complete else "partial_or_absent_fragment_not_a_native_segment",
        "observed_flanks": flanks, **quality(all_atoms),
    }


def mapping_document(raw: dict[str, Any]) -> dict[str, Any]:
    structures = {}
    mappings = []
    for pdb in PDBS:
        data = raw[pdb]
        structures[pdb] = {"target": TARGET_OF[pdb], "receptor_chains": SPECS[pdb]["chains"], "entity_id": "1", "uniprot": UNIPROT[TARGET_OF[pdb]], "entity_sequence_length": len(data["sequence"]), "entity_sequence_sha256": data["sequence_sha256"], "raw_mmcif_sha256": RAW_SHA256[pdb], "polymer_chain_entities": data["polymer_chain_entities"]}
    for target_pdb, donors in [("7D2V", BACE1), ("7D5B", BACE2)]:
        target = target_data(target_pdb)
        for pdb in donors:
            aligned = cached_alignment(target_pdb, pdb)
            aligned_pairs = sum(value is not None for value in aligned.values())
            identical_pairs = sum(value is not None and target["sequence"][label - 1] == raw[pdb]["sequence"][value - 1] for label, value in aligned.items())
            chain_maps = {}
            for chain in SPECS[pdb]["chains"]:
                maps = {}
                region_numbers = range(156, 170) if target_pdb == "7D2V" else list(range(175, 184)) + list(range(285, 289)) + list(range(322, 331))
                for number in region_numbers:
                    maps[str(number)] = {"target_label_seq": target_label(target_pdb, number), "donor_label_seq": mapped_label(target_pdb, pdb, number), "donor_auth_seq": donor_auth(pdb, number), "resname": target["sequence"][target_label(target_pdb, number) - 1]}
                chain_maps[chain] = maps
            mappings.append({"target_pdb_id": target_pdb, "donor_pdb_id": pdb, "target": TARGET_OF[pdb], "full_construct_alignment": "Needleman-Wunsch; match=2 mismatch=-1 gap=-2; deterministic diagonal/up/left tie order; label and author identifiers separately checked per chain", "aligned_label_pair_count": aligned_pairs, "identical_label_pair_count": identical_pairs, "full_label_map_sha256": sha_bytes(json.dumps(aligned, sort_keys=True, separators=(",", ":")).encode()), "explicit_chain_residue_mappings": chain_maps, "author_number_or_short_motif_alone_sufficient": False})
    return {
        "schema": "reversible-iris-color-change/bace-expanded-target-template-mappings/1",
        "mapping_policy": "full entity-1 construct sequence alignment plus explicit target-label/donor-label/donor-author residue maps for every deposited receptor chain; never author number or short motif alone",
        "targets": {pdb: {"entity_id": "1", "chain": "A", "entity_sequence_length": len(target_data(pdb)["sequence"]), "entity_sequence_sha256": target_data(pdb)["sequence_sha256"], "raw_mmcif_sha256": TARGET_RAW_SHA256[pdb]} for pdb in ["7D2V", "7D5B"]},
        "structures": structures, "mappings": mappings,
    }


def expected_complete(region_id: str, pdb: str, chain: str) -> list[int]:
    if region_id == "7D2V_A157-168":
        return list(range(157, 169)) if pdb != "5HU1" else [157, 158, 159, 160, 161, 162, 164, 165, 166, 167, 168]
    if region_id == "7D5B_A176-182":
        return [176, 177, 178] if pdb == "4BFB" else []
    if region_id == "7D5B_A286-287":
        return [286, 287] if pdb != "7N4N" else []
    if region_id == "7D5B_A323-329":
        return [329] if pdb == "7N4N" else list(range(323, 330))
    raise AssertionError(region_id)


def expected_deposited(region_id: str, pdb: str, chain: str) -> list[int]:
    if region_id == "7D2V_A157-168" and pdb == "5HU1":
        return list(range(157, 169))
    return expected_complete(region_id, pdb, chain)


def assert_scientific_findings(coverage: dict[str, Any]) -> None:
    rows = {(region["region_id"], row["pdb_id"], row["chain"]): row for region in coverage["regions"] for row in region["donors"]}
    require(len(rows) == 29, "expanded donor chain-row inventory drift")
    for (region_id, pdb, chain), row in rows.items():
        expected = expected_complete(region_id, pdb, chain)
        require(row["atom_complete_fragment_residues"] == expected, f"atom-complete partition drift: {region_id} {pdb} {chain}")
        require(row["deposited_fragment_residues"] == expected_deposited(region_id, pdb, chain), f"deposited partition drift: {region_id} {pdb} {chain}")
        require(not row["validated_native_like_template"] and not row["template_coordinates_are_target_native"] and not row["donor_atoms_copied_to_target"] and not row["native_contact_recovery_inferred"], "donor/native claim boundary drift")
    for pdb in BACE2:
        for chain in SPECS[pdb]["chains"]:
            row = rows[("7D5B_A176-182", pdb, chain)]
            require(all(number not in row["deposited_fragment_residues"] for number in range(179, 183)), f"BACE2 A179-182 unexpectedly observed: {pdb} {chain}")
    for chain in ["A", "B"]:
        state = rows[("7D2V_A157-168", "5HU1", chain)]["per_residue_altloc_completeness"]["163"]["blank"]
        require(state["missing_standard_heavy_atoms"] == ["CD", "CG", "NE2", "OE1"] and not state["complete_standard_heavy_atoms"], f"5HU1 {chain} GLN163-equivalent sidechain partition drift")
        glu = rows[("7D5B_A286-287", "3ZKM", chain)]["per_residue_altloc_completeness"]["287"]
        require(set(glu) == {"A", "B"} and all(glu[state]["complete_standard_heavy_atoms"] and glu[state]["occupancies"] == [0.5] for state in ["A", "B"]), f"3ZKM {chain} GLU287 altloc/occupancy drift")
    require(all(rows[("7D2V_A157-168", pdb, chain)]["complete_local_donor_for_full_segment"] for pdb in ["7MYI", "7MYR", "1FKN"] for chain in ["A", "B"]), "complete BACE1 donor partition drift")
    require(not rows[("7D2V_A157-168", "5HU1", "A")]["complete_local_donor_for_full_segment"] and not rows[("7D2V_A157-168", "5HU1", "B")]["complete_local_donor_for_full_segment"], "5HU1 was promoted to complete segment")


def source_provenance(raw: dict[str, Any]) -> dict[str, Any]:
    structures = {}
    for pdb in PDBS:
        spec, data = SPECS[pdb], raw[pdb]
        structures[pdb] = {
            "target": TARGET_OF[pdb], "accession_title": spec["title"], "experimental_method": "X-RAY DIFFRACTION", "resolution_angstrom": spec["resolution"],
            "uniprot": UNIPROT[TARGET_OF[pdb]], "receptor_entity_id": "1", "receptor_chains": spec["chains"], "polymer_chain_entities": data["polymer_chain_entities"],
            "mutation_context": spec["mutation_summary"], "struct_ref_seq_dif": data["mutation_records"], "ligand_context": spec["ligands"], "helper_context": spec["helper"],
            "receptor_chain_nonwater_hetero_inventory": data["hetero_inventory"],
            "entry_id": data["entry_id"], "deposition_date": data["deposition_date"], "current_mmcif_revision": data["current_revision"], "mmcif_revision_history": data["revision_history"],
            "raw_mmcif": f"analysis/bace-expanded-donor-raw-2026-12-16/{pdb}.cif", "download_url": f"https://files.rcsb.org/download/{pdb}.cif",
            "retrieved_at_utc": RETRIEVED_AT[pdb], "retrieval_method": "HTTPS GET with curl --fail --location from files.rcsb.org", "retrieval_succeeded": True, "retrieval_failure": None,
            "raw_mmcif_bytes": RAW_BYTES[pdb], "raw_mmcif_sha256": RAW_SHA256[pdb], "entity_sequence_sha256": data["sequence_sha256"],
            "coordinates_modeled": False, "donor_atoms_copied_to_target": False, "validated_native_like_template": False,
        }
    return {
        "schema": "reversible-iris-color-change/bace-expanded-source-provenance/1", "raw_directory": "analysis/bace-expanded-donor-raw-2026-12-16",
        "raw_file_count": 8, "raw_tree": tree_record(RAW_ROOT), "structures": structures,
        "source_revision_policy": "per-structure current mmCIF major/minor revision, revision date and full history parsed from raw _pdbx_audit_revision_history; exact download URL, byte count and SHA-256 are pinned",
        "raw_acquisition": {"attempted_file_count": 8, "successful_file_count": 8, "failed_file_count": 0, "failed_retrievals": [], "failure_retention_policy": "every failed or partial retrieval is retained in failed_retrievals; no failed or substituted source may be silently omitted"},
        "wave13_manifest_sha256": WAVE13_MANIFEST_SHA256, "wave13_receipt_sha256": WAVE13_RECEIPT_SHA256,
        "wave14_manifest_sha256": WAVE14_MANIFEST_SHA256, "wave14_receipt_sha256": WAVE14_RECEIPT_SHA256,
        "historical_artifacts_modified": False, "raw_structure_modifications_after_retrieval": False,
        "generation_network_access": False, "software_installed": False, "coordinate_modeling_invoked": False,
        "donor_coordinate_transfer_invoked": False, "receptor_repair_or_conversion_invoked": False, "docking_engine_invoked": False,
    }


@lru_cache(maxsize=1)
def verify_historical_semantics() -> dict[str, Any]:
    require(sha(WAVE13 / "run_manifest.json") == WAVE13_MANIFEST_SHA256 and sha(WAVE13 / "receipt.json") == WAVE13_RECEIPT_SHA256, "Wave 13 historical pins drift")
    require(sha(WAVE14 / "run_manifest.json") == WAVE14_MANIFEST_SHA256 and sha(WAVE14 / "receipt.json") == WAVE14_RECEIPT_SHA256, "Wave 14 historical pins drift")
    commands = [
        ("wave13", "verify_bace_receptor_state_policy.py", WAVE13, WAVE13_RECEIPT_SHA256, {"status": "PREPARATION_BLOCKED", "candidate_states": 4, "eligible_states": 0, "executable_planned_runs": 0, "actual_runs": 0, "blockers_verified": 19}),
        ("wave14", "verify_bace_template_feasibility.py", WAVE14, WAVE14_RECEIPT_SHA256, {"status": "TEMPLATE_FEASIBILITY_BLOCKED", "generated_models": 0, "eligible_states": 0, "executable_planned_docking_runs": 0, "actual_docking_runs": 0, "wave13_blockers_verified": 19, "raw_structures_reparsed": 11}),
    ]
    results = {}
    for wave, script, dossier, pin, expected in commands:
        command = [sys.executable, "-B", "-S", str(REPO_ROOT / "analysis" / script), "--dossier", str(dossier), "--receipt-sha256", pin, "--json"]
        completed = subprocess.run(command, capture_output=True, text=True, check=False)
        require(completed.returncode == 0, f"pinned {wave} semantic verification failed: {completed.stderr.strip()}")
        result = json.loads(completed.stdout)
        require(result.get("ok") is True and all(result.get(key) == value for key, value in expected.items()), f"pinned {wave} verifier semantics drift")
        results[wave] = {"verifier": f"analysis/{script}", "receipt_sha256": pin, "status": expected["status"], "semantics": expected}
    return results


def historical_preservation() -> dict[str, Any]:
    blockers = load_json(WAVE13 / "blockers.json")
    manifest13 = load_json(WAVE13 / "run_manifest.json")
    manifest14 = load_json(WAVE14 / "run_manifest.json")
    require(blockers["independent_structural_blocker_count"] == len(blockers["blockers"]) == 19 and manifest13["status"] == "PREPARATION_BLOCKED" and manifest13["actual_run_count"] == 0, "Wave 13 blocker/no-run semantics drift")
    require(manifest14["status"] == "TEMPLATE_FEASIBILITY_BLOCKED" and manifest14["generated_model_count"] == manifest14["actual_docking_run_count"] == 0, "Wave 14 blocked/no-model semantics drift")
    return {
        "schema": "reversible-iris-color-change/bace-expanded-historical-preservation/1",
        "wave11": tree_record(WAVE11), "wave12": tree_record(WAVE12), "wave13": tree_record(WAVE13), "wave14": tree_record(WAVE14),
        "wave13_manifest_sha256": WAVE13_MANIFEST_SHA256, "wave13_receipt_sha256": WAVE13_RECEIPT_SHA256,
        "wave14_manifest_sha256": WAVE14_MANIFEST_SHA256, "wave14_receipt_sha256": WAVE14_RECEIPT_SHA256,
        "pinned_semantic_verification": verify_historical_semantics(),
        "historical_artifacts_modified": False, "wave13_independent_blocker_count": 19,
        "wave13_blockers": blockers["blockers"], "all_19_blockers_independently_unresolved": True,
        "wave14_sidechain_modeling_and_activation_policy_unchanged": True,
    }


def model_policy() -> dict[str, Any]:
    policy = load_json(WAVE14 / "model_uncertainty_policy.json")
    require(policy["status"] == "TEMPLATE_FEASIBILITY_BLOCKED" and not policy["executed"] and policy["generated_model_count"] == 0 and policy["eligible_state_count"] == 0, "Wave 14 modeling policy drift")
    return dict(policy, schema="reversible-iris-color-change/bace-expanded-model-uncertainty-policy/1", status=STATUS, wave14_policy_sha256=sha(WAVE14 / "model_uncertainty_policy.json"), atom_complete_donor_coordinates_are_validated_native_like_templates=False, donor_atoms_copied_to_target_models=False, native_contact_recovery_inferred=False)


def redocking_gates() -> dict[str, Any]:
    return {"same_frame_symmetry_aware_exact_mapped_native_heavy_atom_RMSD_max_angstrom": 2.0, "alignment_allowed": False, "reference_substitution_allowed": False, "seed_relaxation_allowed": False, "all_required_native_catalytic_contacts_both_targets": True, "every_seed": SEEDS, "affinity_score_is_pose_validation": False}


def run_manifest_document() -> dict[str, Any]:
    model = model_policy()
    return {
        "schema": "reversible-iris-color-change/bace-expanded-donor-run-manifest/1", "wave": 15, "date": "2026-12-16", "base_commit": BASE_COMMIT, "branch": BRANCH, "status": STATUS,
        "generated_model_count": 0, "generated_models": [], "eligible_state_count": 0,
        "conditional_future_model_cap": 30, "conditional_future_model_counts": model["conditional_future_model_contract"]["model_counts"],
        "executable_planned_docking_run_count": 0, "planned_docking_runs": [], "actual_docking_run_count": 0,
        "completed_docking_run_count": 0, "failed_docking_run_count": 0, "docking_executed": False, "docking_engine_invoked": False,
        "scores": [], "rmsd_values": [], "candidate_promotion_allowed": False, "donor_atoms_copied_to_target_count": 0, "native_contact_recovery_claimed": False,
        "acceptance": redocking_gates() | {"passed": False},
        "historical_wave13": {"manifest_sha256": WAVE13_MANIFEST_SHA256, "receipt_sha256": WAVE13_RECEIPT_SHA256, "independent_structural_blocker_count": 19, "manifest_unchanged": True},
        "historical_wave14": {"manifest_sha256": WAVE14_MANIFEST_SHA256, "receipt_sha256": WAVE14_RECEIPT_SHA256, "generated_model_count": 0, "actual_docking_run_count": 0, "manifest_unchanged": True},
        "validated_modeler_and_independent_validator_activation_gate_satisfied": False, "next_scope_permitted": False,
    }


def report_text(coverage: dict[str, Any], historical: dict[str, Any]) -> str:
    rows = {(region["region_id"], row["pdb_id"], row["chain"]): row for region in coverage["regions"] for row in region["donors"]}
    gln_b = max(rows[("7D2V_A157-168", "5HU1", chain)]["per_residue_quality"]["163"]["B_factor_max"] for chain in ["A", "B"])
    return f"""# Wave 15 — Expanded BACE donor evidence

## Status: {STATUS}

This additive AI-assisted hobby-research packet inventories eight additional public raw mmCIF deposits outside the prior 11-structure corpus. **Generated models: 0; eligible states: 0; executable planned docking runs: 0; actual docking runs: 0; candidate promotion: false; donor atoms copied into target models: 0.** No coordinate generation, receptor repair, donor-coordinate transfer, native-contact recovery inference, or docking occurred.

All **{historical['wave13_independent_blocker_count']} Wave 13 blockers remain independently unresolved**. Wave 13/14 manifests, receipts, artifact trees and modeling gates are pinned and unchanged. Atom-complete deposited coordinates are evidence of local atom coverage only, **not validated native-like templates**.

## 7D2V A157-168 expanded coverage

- **7MYI (1.25 A, ZQS/compound #6):** A/B157-168 each contain all standard heavy atoms for all 12 residues, including complete GLN163, at unit occupancy and with observed immediate flanks. This does not validate loop geometry in 7D2V.
- **7MYR (1.72 A, ZRD/compound #18) and 1FKN (1.90 A, 1OL inhibitor):** each independently contains complete A/B157-168 copies. Exact label/author maps, occupancies, altlocs, B factors and flanks are recomputed in `expanded_donor_coverage.json`.
- **5HU1 (1.50 A, 66F/verubecestat):** A/B author-numbered 218-229 map to target A157-168 by full-construct alignment. Both copies retain 11 atom-complete residues but GLN163-equivalent author GLN224 contains only N/CA/C/O/CB; **CD, CG, OE1 and NE2 remain unobserved**. Its GLN maximum deposited-heavy-atom B factor is {gln_b:.2f} A^2. It is not a complete 66F-complex loop donor and no newer complete 66F complex is claimed.

## 7D5B expanded coverage

- **A176-182:** 4BFB A/B contain complete P176/V177/A178 only; G179/S180/G181/T182 are absent. 3ZKM, 3ZKN and 7N4N have no mapped segment residues. **A179-182 remain unobserved across every inspected expanded donor chain.**
- **A286-287:** 3ZKM and 3ZKN each contain complete A/B S286-E287. In 3ZKM, GLU287 has complete A and B alternate states at 0.50 occupancy each; no cross-altloc union is used. 4BFB also contains complete A/B copies (chain A deposited at 0.50 occupancy); 7N4N has neither residue. Half occupancy is recorded exactly and is neither promoted nor interpreted as validation. 4BFB chain-B S286/E287 are high-B donor-quality limited (SER286 Bmax 86.34 A^2, GLU287 Bmax 79.40 A^2; five atoms with B >= 80 A^2), which does not change the atom-completeness inventory.
- **A323-329:** 3ZKM, 3ZKN and 4BFB each contain complete A/B323-329. 7N4N contains only complete A Y329; M323/G324/A325/G326/L327/N328 remain absent. These coordinates remain donor-state-specific.

## Metadata, helper and state context

The eight hash-pinned RCSB files, exact URLs, UTC retrieval records, current mmCIF revision histories, accession titles, resolutions, mutation/expression-tag records, ligand inventories, helper chains and raw hashes are in `source_provenance.json`; no retrieval failed and the failure-retention policy records any future failed or partial retrieval rather than omitting it. Fab contexts (3ZKM/3ZKN), Xaperone contexts (4BFB/7N4N), inhibitor/apo and chain asymmetry are retained rather than normalized away. Waters, ligand poses, helper-induced conformational effects and alternate states remain unresolved blockers; no donor water or contact is target-native.

## Modeling and activation remain blocked

The Wave 14 atom-origin ledger and conditional contract are retained without expansion: serious loop and sidechain modeling plus independent MolProbity/PHENIX-class validation remain mandatory for topology, continuity, closure, anchors, bonds, angles, chirality, cis-trans, Ramachandran, rotamer, Cbeta, all-atom clashes, ligand, water and observed-displacement checks. **The validated modeler + independent-validator activation gate is not satisfied.** Package availability alone cannot activate modeling. The conditional cap remains 30 models, with all failures and model spread retained and no docking Cartesian expansion.

## Dossier and verification

`target_template_mappings.json` records full-construct Needleman-Wunsch maps and per-chain label/author identities. `expanded_donor_coverage.json` independently enumerates 29 donor-chain/region records with per-residue altloc completeness, zero occupancy, exact B-factor summaries and observed flanks. `model_uncertainty_policy.json`, `blockers.json`, `run_manifest.json` and `raw_outputs/no_models_or_docking.json` preserve every modeling, water/state and no-run boundary. `historical-preservation.json` carries Wave 11-14 tree pins and pinned Wave 13/14 semantic verification.

The standard-library generator is offline and deterministic; the standalone verifier independently reparses every target and expanded raw mmCIF, recomputes all mappings and coverage, requires an external receipt SHA-256, and rejects accession/hash/context/coverage substitutions, raw or metadata tampering, truncated outputs and contradictory success/model/docking claims. Focused adversarial tests include clean no-site-packages regeneration and immutable-history checks.

**Claim boundary:** expanded donor modeling is blocked. No donor atoms were copied, no native contacts were recovered, and no models, eligible states, docking, pose recovery, affinity, selectivity, iris efficacy, safety, reversibility, PK, clinical readiness, dose/regimen or human/animal-use recommendation is established.
"""


def claim_flags() -> dict[str, Any]:
    return {"expanded_donor_evidence_inventory_defined": True, "validated_native_like_templates": False, "models": False, "generated_models": False, "eligible_states": False, "candidate_promotion": False, "model_geometry_validation": False, "donor_atoms_copied_to_target": False, "native_contact_recovery": False, "docking": False, "executable_planned_docking_runs": False, "actual_docking_runs": False, "pose_recovery": False, "affinity": False, "selectivity": False, "iris_efficacy": False, "safety": False, "reversibility": False, "pharmacokinetics": False, "clinical_readiness": False, "dose_or_regimen": False, "human_or_animal_use_recommendation": False}


def expected_commands() -> dict[str, Any]:
    return {
        "schema": "reversible-iris-color-change/bace-expanded-commands/1",
        "raw_acquisition": "One-time 2026-12-16 HTTPS retrieval of eight files.rcsb.org mmCIFs; immutable bytes and retrieval metadata are pinned in source_provenance.json; generation never downloads",
        "scientific_driver": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -S analysis/run_bace_expanded_donor.py --execute",
        "receipt_regeneration": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -S analysis/run_bace_expanded_donor.py --finalize",
        "standalone_verifier": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B analysis/verify_bace_expanded_donor.py --receipt-sha256 <release-receipt-sha256> --json",
        "focused_tests": "PYTHONDONTWRITEBYTECODE=1 .venv/bin/python3 -B -m unittest analysis.test_bace_expanded_donor -v",
        "historical_wave14_verifier": f"python -B -S analysis/verify_bace_template_feasibility.py --receipt-sha256 {WAVE14_RECEIPT_SHA256} --json",
        "historical_wave13_verifier": f"python -B -S analysis/verify_bace_receptor_state_policy.py --receipt-sha256 {WAVE13_RECEIPT_SHA256} --json",
        "unified_receipt_verifier": "python -B analysis/verify_wave_receipts.py --check-explorer --json",
        "external_pin": ".github/workflows/bace-expanded-donor.yml contains the final literal receipt SHA-256",
        "mutation_test_pin_policy": "in-process no-pin calls are temporary mutation tests only; production CLI always requires --receipt-sha256",
    }


def _generate_dossier(out: Path) -> None:
    raw = {pdb: source_data(pdb) for pdb in PDBS}
    mappings = mapping_document(raw)
    coverage = {"schema": "reversible-iris-color-change/bace-expanded-donor-coverage/1", "status": STATUS, "completeness_policy": "model 1; standard deposited amino-acid heavy atoms; hydrogens excluded; zero occupancy unobserved; each altloc separate; no altloc union, averaging or occupancy promotion", "B_factor_policy": f"record exact positive-occupancy heavy-atom values and flag any B >= {HIGH_B:.1f}; flag is contextual and not a validation cutoff", "flank_policy": "immediate mapped before/after residues on the same donor chain; deposited identity, per-altloc completeness, B factors and positive-occupancy segment distances are recorded without inferring target geometry", "regions": []}
    for region_id, region in REGIONS.items():
        donors = [coverage_record(raw, region_id, region, pdb, chain) for pdb in region["donors"] for chain in SPECS[pdb]["chains"]]
        coverage["regions"].append({"region_id": region_id, "target_range": f"A{region['start']}-{region['end']}", "target_pdb_id": region["target_pdb_id"], "target": region["target"], "donors": donors})
    assert_scientific_findings(coverage)
    historical = historical_preservation()
    model = model_policy()
    manifest = run_manifest_document()
    blockers = {
        "schema": "reversible-iris-color-change/bace-expanded-donor-blockers/1", "status": STATUS, "acceptance_passed": False,
        "wave13_independent_structural_blocker_count": 19, "all_19_blockers_independently_unresolved": True, "wave13_blockers": historical["wave13_blockers"],
        "expanded_donor_findings": ["ATOM_COMPLETE_COORDINATES_ARE_NOT_VALIDATED_NATIVE_LIKE_TEMPLATES", "BACE2_A179_182_UNOBSERVED_ACROSS_ALL_INSPECTED_EXPANDED_DONOR_CHAINS", "5HU1_GLN163_EQUIVALENT_SIDECHAIN_INCOMPLETE", "3ZKM_GLU287_HALF_OCCUPANCY_A_B_ALTLOCS_REQUIRE_EXPLICIT_HANDLING", "LIGAND_WATER_HELPER_AND_ALTERNATE_STATE_CONTEXT_REMAINS_UNRESOLVED", "NO_VALIDATED_MODELER_AND_INDEPENDENT_VALIDATOR_ACTIVATION", "NO_DONOR_ATOM_TRANSFER_OR_NATIVE_CONTACT_RECOVERY"],
        "limitations": ["BACE2 A179-182 remain unobserved across every inspected expanded donor chain", "5HU1 GLN163-equivalent sidechain lacks CD/CG/OE1/NE2 and is not a complete 66F/verubecestat loop donor", "3ZKM GLU287 A/B alternate conformers are 0.50 occupancy each and require explicit state handling without union or promotion", "4BFB chain-A S286/E287 coordinates are deposited at 0.50 occupancy", "4BFB chain-B A286-287 coordinates are high-B quality-limited (SER286 Bmax 86.34 A^2, GLU287 Bmax 79.40 A^2, five atoms with B >= 80 A^2) and remain unvalidated donor coordinates", "7N4N lacks mapped A176-182 and A286-287 residues and has only complete Y329 in A323-329", "atom-complete coordinates are not validated native-like templates and no donor atoms were copied", "waters, ligand poses and helper-induced conformations remain unresolved", "no validated modeler and independent validator activation gate is satisfied"],
        "all_sidechain_modeling_requirements_retained": True, "altloc_water_and_state_blockers_retained": True,
        "validated_modeler_and_independent_validator_activation_gate_satisfied": False,
        "generated_model_count": 0, "eligible_state_count": 0, "candidate_promotion_allowed": False, "donor_atoms_copied_to_target_count": 0, "native_contact_recovery_claimed": False,
    }
    no_runs = {"schema": "reversible-iris-color-change/bace-expanded-no-models-or-docking/1", "status": STATUS, "generated_model_count": 0, "eligible_state_count": 0, "executable_planned_docking_run_count": 0, "actual_docking_run_count": 0, "docking_executed": False, "models": [], "scores": [], "rmsd_values": [], "candidate_promotion_allowed": False, "donor_atoms_copied_to_target_count": 0, "native_contact_recovery_claimed": False, "reason": "atom coverage does not validate native-like templates; all 19 Wave 13 blockers, sidechain/altloc/water/state requirements and the missing modeler+independent-validator activation gate remain unresolved"}
    provenance = source_provenance(raw)
    environment = {"schema": "reversible-iris-color-change/bace-expanded-environment/1", "runtime_contract": "Python standard library with site-packages disabled; host packages and Python patch versions are non-semantic", "third_party_packages_required": False, "raw_acquisition_network_access": True, "generation_network_access": False, "software_installed": False, "coordinate_modeling_invoked": False, "donor_coordinate_transfer_invoked": False, "receptor_repair_or_conversion_invoked": False, "docking_engine_invoked": False, "other_repositories_modified": False}
    execution = {"status": STATUS, "generated_models": 0, "eligible_states": 0, "executable_planned_docking_runs": 0, "actual_docking_runs": 0, "candidate_promotion": False, "donor_atoms_copied_to_target": 0, "native_contact_recovery_claimed": False, "coordinate_modeling_invoked": False, "receptor_repair_or_conversion_invoked": False, "docking_executed": False, "software_installed": False, "generation_network_access": False, "wave13_blockers_retained": 19}
    for relative, document in [("target_template_mappings.json", mappings), ("expanded_donor_coverage.json", coverage), ("model_uncertainty_policy.json", model), ("historical-preservation.json", historical), ("blockers.json", blockers), ("run_manifest.json", manifest), ("raw_outputs/no_models_or_docking.json", no_runs), ("source_provenance.json", provenance), ("provenance/environment.json", environment), ("provenance/commands.json", expected_commands())]:
        write_json(out / relative, document)
    write_bytes(out / "provenance" / "scientific-driver-execution.log", (json.dumps(execution, sort_keys=True) + "\n").encode())
    write_bytes(out / "BACE_EXPANDED_DONOR.md", report_text(coverage, historical).encode())
    print(json.dumps(execution, sort_keys=True))


GENERATED_FILES = {
    "BACE_EXPANDED_DONOR.md", "blockers.json", "expanded_donor_coverage.json", "historical-preservation.json",
    "model_uncertainty_policy.json", "provenance/commands.json", "provenance/environment.json",
    "provenance/scientific-driver-execution.log", "raw_outputs/no_models_or_docking.json", "run_manifest.json",
    "source_provenance.json", "target_template_mappings.json",
}


def validate_output_path(out: Path) -> Path:
    out = out.resolve()
    require(out != REPO_ROOT and not REPO_ROOT.is_relative_to(out), "output must not equal or contain the repository")
    for input_root in [WAVE11, WAVE12, WAVE13, WAVE14, RAW_ROOT]:
        input_root = input_root.resolve()
        require(out != input_root and not out.is_relative_to(input_root) and not input_root.is_relative_to(out), f"output must be disjoint from input/history: {input_root}")
    return out


def validate_existing_output(out: Path, check_analysis_sources: bool = True) -> None:
    if not out.exists():
        return
    require(out.is_dir(), "existing output is not a directory")
    actual_files = {path.relative_to(out).as_posix() for path in out.rglob("*") if path.is_file()}
    actual_directories = {path.relative_to(out).as_posix() for path in out.rglob("*") if path.is_dir()}
    receipt_path = out / "receipt.json"
    require(actual_files == GENERATED_FILES | ({"receipt.json"} if receipt_path.exists() else set()), "existing Wave 15 exact file inventory drift")
    require(actual_directories == {"provenance", "raw_outputs"}, "existing Wave 15 directory inventory drift")
    require(load_json(out / "run_manifest.json") == run_manifest_document(), "existing complete Wave 15 manifest/source identity drift")
    require(load_json(out / "source_provenance.json") == source_provenance({pdb: source_data(pdb) for pdb in PDBS}), "existing complete Wave 15 provenance drift")
    if not receipt_path.exists():
        return
    receipt = load_json(receipt_path)
    require(isinstance(receipt, dict) and receipt.get("schema") == "reversible-iris-color-change/bace-expanded-donor-receipt/1" and receipt.get("wave") == 15 and receipt.get("date") == "2026-12-16" and receipt.get("base_commit") == BASE_COMMIT and receipt.get("branch") == BRANCH and receipt.get("status") == STATUS, "existing receipt identity drift")
    require(receipt.get("acceptance_passed") is False and receipt.get("claim_flags") == claim_flags() and receipt.get("candidate_promotion_allowed") is False, "existing receipt acceptance/claim semantics drift")
    require([receipt.get(key) for key in ["generated_model_count", "eligible_state_count", "executable_planned_docking_run_count", "actual_docking_run_count", "donor_atoms_copied_to_target_count"]] == [0, 0, 0, 0, 0], "existing receipt model/docking/transfer counts drift")
    require(receipt.get("structure_identity_pins") == {pdb: {"raw_mmcif_sha256": RAW_SHA256[pdb]} for pdb in PDBS} and receipt.get("raw_tree") == tree_record(RAW_ROOT), "existing receipt raw identity drift")
    require(receipt.get("expected_file_inventory") == sorted(GENERATED_FILES) and set(receipt.get("outputs", {})) == GENERATED_FILES, "existing receipt file inventory drift")
    for relative, expected in receipt["outputs"].items():
        path = (out / relative).resolve()
        require(not Path(relative).is_absolute() and ".." not in Path(relative).parts and path.is_relative_to(out) and path.is_file() and expected == meta(path), f"existing receipt-bound output hash drift: {relative}")
    source_names = {"analysis/run_bace_expanded_donor.py", "analysis/verify_bace_expanded_donor.py", "analysis/test_bace_expanded_donor.py"}
    require(set(receipt.get("analysis_sources", {})) == source_names, "existing receipt analysis-source inventory drift")
    if check_analysis_sources:
        for relative, digest in receipt["analysis_sources"].items():
            require(sha(REPO_ROOT / relative) == digest, f"existing receipt analysis-source hash drift: {relative}")


def validate_generated_stage(stage: Path) -> None:
    actual = {path.relative_to(stage).as_posix() for path in stage.rglob("*") if path.is_file() and path != stage / "receipt.json"}
    require(actual == GENERATED_FILES, "generated stage file inventory drift")
    require(load_json(stage / "run_manifest.json") == run_manifest_document(), "generated stage complete manifest/source identity drift")


def scientific_run(out: Path = OUT) -> None:
    out = validate_output_path(out)
    validate_existing_output(out)
    existed = out.exists()
    if existed:
        for name in ["receipt.json", "BACE_EXPANDED_DONOR.md"]:
            path = out / name
            if path.exists():
                path.unlink()
    out.parent.mkdir(parents=True, exist_ok=True)
    stage = Path(tempfile.mkdtemp(prefix=f".{out.name}.stage-", dir=out.parent))
    backup = None
    try:
        _generate_dossier(stage)
        validate_generated_stage(stage)
        if existed:
            backup = Path(tempfile.mkdtemp(prefix=f".{out.name}.backup-", dir=out.parent))
            backup.rmdir()
            os.replace(out, backup)
        try:
            os.replace(stage, out)
        except Exception:
            if backup is not None and backup.exists() and not out.exists():
                os.replace(backup, out)
                backup = None
            raise
        if backup is not None:
            shutil.rmtree(backup)
            backup = None
    finally:
        if stage.exists():
            shutil.rmtree(stage)
        if backup is not None and backup.exists() and not out.exists():
            os.replace(backup, out)


def finalize(out: Path = OUT) -> None:
    out = validate_output_path(out)
    validate_existing_output(out, check_analysis_sources=False)
    receipt_path = out / "receipt.json"
    manifest = load_json(out / "run_manifest.json")
    historical = load_json(out / "historical-preservation.json")
    validate_generated_stage(out)
    files = sorted(path for path in out.rglob("*") if path.is_file() and path != receipt_path)
    sources = {f"analysis/{name}": sha(REPO_ROOT / "analysis" / name) for name in ["run_bace_expanded_donor.py", "verify_bace_expanded_donor.py", "test_bace_expanded_donor.py"]}
    receipt = {
        "schema": "reversible-iris-color-change/bace-expanded-donor-receipt/1", "wave": 15, "date": "2026-12-16", "base_commit": BASE_COMMIT, "branch": BRANCH, "status": STATUS,
        "generated_model_count": 0, "eligible_state_count": 0, "executable_planned_docking_run_count": 0, "actual_docking_run_count": 0,
        "docking_executed": False, "candidate_promotion_allowed": False, "acceptance_passed": False, "conditional_future_model_cap": 30,
        "donor_atoms_copied_to_target_count": 0, "native_contact_recovery_claimed": False,
        "historical_wave13": {"manifest_sha256": WAVE13_MANIFEST_SHA256, "receipt_sha256": WAVE13_RECEIPT_SHA256, "independent_structural_blocker_count": 19, "manifest_unchanged": True},
        "historical_wave14": {"manifest_sha256": WAVE14_MANIFEST_SHA256, "receipt_sha256": WAVE14_RECEIPT_SHA256, "generated_model_count": 0, "actual_docking_run_count": 0, "manifest_unchanged": True},
        "structure_identity_pins": {pdb: {"raw_mmcif_sha256": RAW_SHA256[pdb]} for pdb in PDBS}, "raw_tree": tree_record(RAW_ROOT),
        "historical_preservation": {wave: historical[wave] for wave in ["wave11", "wave12", "wave13", "wave14"]},
        "claim_flags": claim_flags(), "unified_wave_accounting": {"additive_expanded_donor_receipt": True, "included_in_unified_numerical_wave_count": False, "existing_unified_counts_expected": {"runs": 14, "outputs": 85, "tracked_input_pins": 21}, "unified_wave_receipt_counts_modified": False},
        "wave13_independent_structural_blocker_count": 19, "analysis_sources": sources,
        "expected_file_inventory": [rel(path, out) for path in files], "outputs": {rel(path, out): meta(path) for path in files},
    }
    require(manifest["generated_model_count"] == manifest["eligible_state_count"] == manifest["executable_planned_docking_run_count"] == manifest["actual_docking_run_count"] == manifest["donor_atoms_copied_to_target_count"] == 0 and historical["all_19_blockers_independently_unresolved"], "finalization manifest/historical semantics drift")
    descriptor, temporary_name = tempfile.mkstemp(prefix=".receipt-", dir=out)
    os.close(descriptor)
    temporary = Path(temporary_name)
    try:
        write_json(temporary, receipt)
        os.replace(temporary, receipt_path)
    finally:
        if temporary.exists():
            temporary.unlink()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--execute", action="store_true")
    parser.add_argument("--finalize", action="store_true")
    args = parser.parse_args()
    require(args.execute != args.finalize, "choose exactly one of --execute or --finalize")
    if args.execute:
        scientific_run(args.out.resolve())
    else:
        finalize(args.out.resolve())


if __name__ == "__main__":
    main()
