#!/usr/bin/env python3
"""Wire22 compound triage: deterministic RDKit registry + exploratory proxy docking lane.

The offline triage lane uses only the Python standard library and RDKit. The
separately labeled proxy docking lane uses an existing disposable Vina/Meeko/
PDB2PQR toolchain when explicitly requested, and never clears the historical
BACE2 native receptor gate.
"""
from __future__ import annotations

import argparse
import concurrent.futures
import csv
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import (
    AllChem,
    Crippen,
    Descriptors,
    Descriptors3D,
    FilterCatalog,
    QED,
    rdFingerprintGenerator,
    rdMolDescriptors,
)

RDLogger.DisableLog("rdApp.*")

REPO_ROOT = Path(__file__).resolve().parent.parent
ANALYSIS_DIR = Path(__file__).resolve().parent
POLICY_REL = "analysis/bace-compound-triage-policy.json"
OUT_REL = "analysis/bace-compound-triage-run-2026-12-22"
DATE = "2026-12-22"
WAVE = 22
BASE_COMMIT = "8889e355ce1e55d92967ab8caaf021784126d915"
BRANCH = "wave22-compound-triage-colab-2026-12-22"
SCHEMA = "reversible-iris-color-change/bace-compound-triage"
PYTHON_SERIES_PIN = "3.12"
ORIGINAL_TOOLCHAIN_VERSIONS = {
    "vina": "1.2.7",
    "meeko": "0.8.0",
    "pdb2pqr": "3.8.0",
    "gemmi": "0.7.5",
    "rdkit": "2026.9.3",
}
DIAGNOSTIC_AFTER_FAILED_PROXY_CONTROL = "diagnostic_after_failed_proxy_control"
LITERATURE_ROLES = {
    "NB-360": {
        "role": "literature dual BACE1/BACE2 inhibitor and PMEL/hair-depigmentation positive control",
        "citations": ["https://doi.org/10.1038/srep21917"],
    },
    "CNP520": {
        "role": "BACE1-selective pigmentation-sparing comparator (umibecestat)",
        "citations": ["https://doi.org/10.15252/emmm.201809316", "https://doi.org/10.1021/acs.jmedchem.1c01300"],
    },
    "compound6": {
        "role": "exact paired BACE1/BACE2 structural control; no pigmentation role inferred",
        "citations": [],
    },
    "verubecestat": {
        "role": "exact paired structural control; no selectivity inference from proxy scores",
        "citations": [],
    },
}
LAB_HANDOFF_CITATIONS = [
    ("Rochin 2013", "https://doi.org/10.1073/pnas.1220748110"),
    ("Shimshek 2016", "https://doi.org/10.1038/srep21917"),
    ("Cebers 2016", "https://doi.org/10.14283/jpad.2016.119"),
    ("Neumann 2018", "https://doi.org/10.15252/emmm.201809316"),
    ("J. Med. Chem. discovery paper", "https://doi.org/10.1021/acs.jmedchem.1c01300"),
    ("Pigmentation methods", "https://pmc.ncbi.nlm.nih.gov/articles/PMC6986772/"),
    ("Human iris organ culture", "https://doi.org/10.1001/archopht.119.6.853"),
    ("OECD TG437", "https://doi.org/10.1787/9789264203846-en"),
    ("OECD TG438", "https://doi.org/10.1787/9789264203860-en"),
    ("ARRIVE guidelines", "https://arriveguidelines.org/"),
    ("NC3Rs 3Rs", "https://nc3rs.org.uk/who-we-are/3rs"),
    ("NIH OLAW protocol review", "https://grants.nih.gov/policy-and-compliance/policy-topics/animal-welfare/compliance-topics/protocol-review"),
]

SOURCE_SPECS = [
    {
        "key": "bace_pair_ligand_identities",
        "path": "analysis/bace-pair-readiness-run-2026-12-15/ligand_identities.csv",
        "smiles_column": "isomeric_smiles",
        "name_column": "ligand_name",
        "identifier_column": "pubchem_cid",
        "role_column": "role",
        "context_columns": ["status", "ccd_id", "structure_linkage", "blocker", "selection_rationale"],
    },
    {
        "key": "systemic_neighbor_inventory",
        "path": "research/systemic-candidate-scout-2026-12-15/neighbor_inventory.csv",
        "smiles_column": "canonical_smiles",
        "name_column": "name",
        "identifier_column": "cid",
        "role_column": "identity_classification",
        "context_columns": ["parent_name", "parent_cid", "screening_status", "biological_inheritance"],
    },
    {
        "key": "ocular_prodrug_library",
        "path": "analysis/ocular-prodrug-library-2026-12-06/prodrug_library.csv",
        "smiles_column": "canonical_smiles",
        "name_column": "id",
        "identifier_column": "id",
        "role_column": "promoiety_class",
        "context_columns": ["parent", "substitution", "note"],
    },
    {
        "key": "melanin_inhibition_candidates",
        "path": "research/melanin-inhibition-theory-2026-12-06/candidates.csv",
        "smiles_column": "smiles",
        "name_column": "id",
        "identifier_column": "id",
        "role_column": "role",
        "context_columns": ["route", "note"],
    },
]

LIBRARY_FIELDS = [
    "registry_id",
    "parse_status",
    "docking_eligible",
    "docking_exclusion_reason",
    "full_inchikey",
    "canonical_isomeric_smiles",
    "original_smiles",
    "source_inventory",
    "source_path",
    "source_row",
    "source_name",
    "source_identifier",
    "source_role",
    "source_context",
    "stereo_status",
    "stereo_unspecified_count",
    "stereo_unspecified_details",
    "protonation_status",
    "formal_charge",
    "charged_atom_count",
    "tautomer_status",
    "component_count",
    "is_single_component",
    "heavy_atom_count",
    "mw",
    "clogp",
    "tpsa",
    "hbd",
    "hba",
    "rotatable_bonds",
    "fsp3",
    "qed",
    "aromatic_ring_count",
    "ring_count",
    "basic_amines",
    "free_phenolic_oh",
    "pains_alerts",
    "pains_reasons",
    "brenk_alerts",
    "brenk_reasons",
    "ophthalmic_envelope_dist",
    "ophthalmic_ester_envelope_like",
    "span_3d_A",
    "rg_3d_A",
    "shape_3d_status",
    "bace_ref_max_tanimoto",
    "bace_ref_nearest",
    "lipinski_veber_like_pass",
    "property_triage_score",
    "triage_rank",
    "docking_screening_selected",
]

BACE_REFERENCE_NAMES = (
    "AM-6494",
    "CNP520",
    "NB-360",
    "compound22",
    "compound6",
    "compound7",
    "verubecestat",
)
BASIC_AMINE_SMARTS = Chem.MolFromSmarts(
    "[NX3;H2,H1,H0;!$(NC=O);!$(NC=S);!$(NS=O);!$(N=*);!$([n]);!$(Nc);!$(NC(=N)N)]"
)
PHENOL_OH_SMARTS = Chem.MolFromSmarts("[c][OX2H1]")
INCHIKEY_RE = re.compile(r"^[A-Z]{14}-[A-Z]{10}-[A-Z]$")

PROXY_BOX_SOURCE = "analysis/bace-verubecestat-redocking-run-2026-12-15/box_definitions.json"
PROXY_NATIVE_PDBQT = {
    "7D2V": "analysis/bace-verubecestat-redocking-run-2026-12-15/prepared_ligand/7D2V_66F_native.pdbqt",
    "7D5B": "analysis/bace-verubecestat-redocking-run-2026-12-15/prepared_ligand/7D5B_66F_native.pdbqt",
}
NATIVE_CONTACT_REPORTS = {
    "7D2V": "analysis/bace-verubecestat-redocking-run-2026-12-15/native-contact-reports/7D2V-native-contact-report.json",
    "7D5B": "analysis/bace-verubecestat-redocking-run-2026-12-15/native-contact-reports/7D5B-native-contact-report.json",
}
REFERENCE_POSES = {
    "7D2V": (
        "analysis/bace-pair-readiness-run-2026-12-15/reference-poses/7D2V_66F.sdf",
        "analysis/bace-pair-readiness-run-2026-12-15/reference-poses/7D2V_66F.json",
    ),
    "7D5B": (
        "analysis/bace-pair-readiness-run-2026-12-15/reference-poses/7D5B_66F.sdf",
        "analysis/bace-pair-readiness-run-2026-12-15/reference-poses/7D5B_66F.json",
    ),
}
WAVE12_RECEPTOR_PREP = "analysis/bace-verubecestat-redocking-run-2026-12-15/receptor_preparation.json"


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def json_bytes(obj: Any) -> bytes:
    return (json.dumps(obj, indent=2, sort_keys=True) + "\n").encode("utf-8")


def strict_json_load(path: Path) -> Any:
    def reject_constant(token: str) -> Any:
        raise ValueError(f"non-finite JSON constant: {token!r}")

    def unique_pairs(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for key, value in pairs:
            if key in out:
                raise ValueError(f"duplicate JSON key: {key!r}")
            out[key] = value
        return out

    return json.loads(
        path.read_text(encoding="utf-8"),
        object_pairs_hook=unique_pairs,
        parse_constant=reject_constant,
    )


def fmt_float(value: float | None, digits: int = 6) -> str:
    if value is None:
        return ""
    return f"{float(value):.{digits}f}"


def fmt_bool(value: bool) -> str:
    return "true" if value else "false"


def csv_bytes(fieldnames: list[str], rows: list[dict[str, Any]]) -> bytes:
    from io import StringIO

    buffer = StringIO()
    writer = csv.DictWriter(buffer, fieldnames=fieldnames, lineterminator="\n", extrasaction="ignore")
    writer.writeheader()
    for row in rows:
        writer.writerow({key: row.get(key, "") for key in fieldnames})
    return buffer.getvalue().encode("utf-8")


def build_alert_catalogs() -> tuple[Any, Any]:
    params = FilterCatalog.FilterCatalogParams()
    params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains_catalog = FilterCatalog.FilterCatalog(params)
    params = FilterCatalog.FilterCatalogParams()
    params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    brenk_catalog = FilterCatalog.FilterCatalog(params)
    return pains_catalog, brenk_catalog


def load_policy(repo_root: Path = REPO_ROOT) -> dict[str, Any]:
    policy_path = repo_root / POLICY_REL
    policy = strict_json_load(policy_path)
    if policy.get("schema") != f"{SCHEMA}-policy/1":
        raise ValueError("unexpected triage policy schema")
    for source in policy["source_inventories"]:
        source_path = repo_root / source["path"]
        if not source_path.is_file():
            raise ValueError(f"missing source inventory: {source['path']}")
        actual_sha = sha256_file(source_path)
        if actual_sha != source["sha256"]:
            raise ValueError(f"source inventory SHA-256 drift: {source['path']}")
        with source_path.open("r", encoding="utf-8-sig", newline="") as handle:
            row_count = sum(1 for _ in csv.DictReader(handle))
        if row_count != int(source["row_count"]):
            raise ValueError(f"source inventory row count drift: {source['path']}")
    return policy


def load_bace_reference_fingerprints(repo_root: Path = REPO_ROOT) -> list[tuple[str, Any]]:
    path = repo_root / SOURCE_SPECS[0]["path"]
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle))
    by_name = {row["ligand_name"]: row["isomeric_smiles"] for row in rows}
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    refs: list[tuple[str, Any]] = []
    for name in sorted(BACE_REFERENCE_NAMES):
        if name not in by_name:
            raise ValueError(f"missing BACE reference identity: {name}")
        mol = Chem.MolFromSmiles(by_name[name])
        if mol is None:
            raise ValueError(f"invalid BACE reference SMILES: {name}")
        refs.append((name, generator.GetFingerprint(mol)))
    return refs


def shape_descriptors(mol: Chem.Mol, seed: int = 20261222) -> tuple[float | None, float | None, str]:
    try:
        mol3 = Chem.AddHs(mol)
        params = AllChem.ETKDGv3()
        params.randomSeed = int(seed)
        try:
            params.numThreads = 1
        except Exception:
            pass
        rc = AllChem.EmbedMolecule(mol3, params)
        if rc != 0:
            return None, None, "embed_failed"
        try:
            opt = AllChem.MMFFOptimizeMolecule(mol3, mmffVariant="MMFF94s", maxIters=400)
            opt_code = int(opt)
        except Exception:
            opt_code = -1
        mol_no_h = Chem.RemoveHs(mol3)
        conf = mol_no_h.GetConformer()
        points = [
            (conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z)
            for i in range(mol_no_h.GetNumAtoms())
        ]
        span = 0.0
        for i in range(len(points)):
            for j in range(i + 1, len(points)):
                span = max(span, math.dist(points[i], points[j]))
        try:
            rg = float(Descriptors3D.RadiusOfGyration(mol_no_h))
        except Exception:
            rg = None
        return round(span, 2), (round(rg, 2) if rg is not None else None), f"embedded_mmff94s_code_{opt_code}"
    except Exception:
        return None, None, "embed_failed"


def decorate_molecule(
    mol: Chem.Mol,
    refs: list[tuple[str, Any]],
    mgen: Any,
    pains_catalog: Any,
    brenk_catalog: Any,
) -> dict[str, Any]:
    canonical_smiles = Chem.MolToSmiles(mol, isomericSmiles=True)
    inchikey = Chem.MolToInchiKey(mol)
    if not inchikey or not INCHIKEY_RE.match(inchikey.upper()):
        raise ValueError("full InChIKey unavailable")
    inchikey = inchikey.upper()
    potential = Chem.FindPotentialStereo(mol)
    unspecified = [info for info in potential if info.specified == Chem.StereoSpecified.Unspecified]
    if unspecified:
        stereo_status = "unspecified_present"
    elif len(potential) == 0:
        stereo_status = "no_potential_stereocenters"
    else:
        stereo_status = "fully_specified"
    details = ";".join(
        f"{info.type}:{info.centeredOn}" for info in sorted(unspecified, key=lambda x: (str(x.type), int(x.centeredOn)))
    )
    mw = float(Descriptors.MolWt(mol))
    clogp = float(Crippen.MolLogP(mol))
    tpsa = float(rdMolDescriptors.CalcTPSA(mol))
    hbd = int(rdMolDescriptors.CalcNumHBD(mol))
    hba = int(rdMolDescriptors.CalcNumHBA(mol))
    rot = int(rdMolDescriptors.CalcNumRotatableBonds(mol))
    fsp3 = float(rdMolDescriptors.CalcFractionCSP3(mol))
    qed = float(QED.qed(mol))
    heavy_atoms = int(mol.GetNumHeavyAtoms())
    formal_charge = int(Chem.GetFormalCharge(mol))
    charged_atoms = sum(1 for atom in mol.GetAtoms() if atom.GetFormalCharge() != 0)
    component_count = len(Chem.GetMolFrags(mol))
    basic_amines = len(mol.GetSubstructMatches(BASIC_AMINE_SMARTS))
    free_phenolic_oh = len(mol.GetSubstructMatches(PHENOL_OH_SMARTS))
    pains_hits = sorted({entry.GetDescription() for entry in pains_catalog.GetMatches(mol)})
    brenk_hits = sorted({entry.GetDescription() for entry in brenk_catalog.GetMatches(mol)})
    env_dist = math.sqrt(
        ((mw - 392.0) / 80.0) ** 2
        + ((clogp - 3.5) / 1.0) ** 2
        + ((tpsa - 86.0) / 25.0) ** 2
    )
    envelope_like = bool(
        mw <= 460.0
        and 2.0 <= clogp <= 4.3
        and tpsa <= 115.0
        and hbd <= 3
        and len(pains_hits) == 0
        and basic_amines == 0
    )
    fp = mgen.GetFingerprint(mol)
    best_sim = 0.0
    best_ref = "none"
    for ref_name, ref_fp in refs:
        similarity = float(DataStructs.TanimotoSimilarity(fp, ref_fp))
        if similarity > best_sim:
            best_sim = similarity
            best_ref = ref_name
    span_3d, rg_3d, shape_status = shape_descriptors(mol)
    lipinski_veber_like = bool(
        mw <= 500.0
        and clogp <= 5.0
        and tpsa <= 140.0
        and hbd <= 5
        and hba <= 10
        and rot <= 10
    )
    score = round(
        len(pains_hits) * 1.0
        + len(brenk_hits) * 0.25
        + (1.0 - best_sim) * 0.75
        + env_dist * 0.20
        + (0.0 if lipinski_veber_like else 1.0) * 0.15
        + max(0, rot - 8) * 0.10
        + max(0, heavy_atoms - 35) * 0.05
        + abs(formal_charge) * 0.10,
        6,
    )
    reasons: list[str] = []
    if component_count != 1:
        reasons.append("multicomponent_salt_no_silent_desalting")
    if unspecified:
        reasons.append("unspecified_stereochemistry")
    if heavy_atoms < 5:
        reasons.append("too_few_heavy_atoms")
    return {
        "parse_status": "ok",
        "docking_eligible": fmt_bool(not reasons),
        "docking_exclusion_reason": ";".join(reasons),
        "full_inchikey": inchikey,
        "canonical_isomeric_smiles": canonical_smiles,
        "stereo_status": stereo_status,
        "stereo_unspecified_count": str(len(unspecified)),
        "stereo_unspecified_details": details,
        "protonation_status": "source_form_preserved_no_ph_correction",
        "formal_charge": str(formal_charge),
        "charged_atom_count": str(charged_atoms),
        "tautomer_status": "source_form_preserved_no_tautomer_enumeration",
        "component_count": str(component_count),
        "is_single_component": fmt_bool(component_count == 1),
        "heavy_atom_count": str(heavy_atoms),
        "mw": fmt_float(mw, 3),
        "clogp": fmt_float(clogp, 3),
        "tpsa": fmt_float(tpsa, 3),
        "hbd": str(hbd),
        "hba": str(hba),
        "rotatable_bonds": str(rot),
        "fsp3": fmt_float(fsp3, 4),
        "qed": fmt_float(qed, 4),
        "aromatic_ring_count": str(int(rdMolDescriptors.CalcNumAromaticRings(mol))),
        "ring_count": str(int(rdMolDescriptors.CalcNumRings(mol))),
        "basic_amines": str(basic_amines),
        "free_phenolic_oh": str(free_phenolic_oh),
        "pains_alerts": str(len(pains_hits)),
        "pains_reasons": ";".join(pains_hits),
        "brenk_alerts": str(len(brenk_hits)),
        "brenk_reasons": ";".join(brenk_hits),
        "ophthalmic_envelope_dist": fmt_float(env_dist, 4),
        "ophthalmic_ester_envelope_like": fmt_bool(envelope_like),
        "span_3d_A": fmt_float(span_3d, 2) if span_3d is not None else "",
        "rg_3d_A": fmt_float(rg_3d, 2) if rg_3d is not None else "",
        "shape_3d_status": shape_status,
        "bace_ref_max_tanimoto": fmt_float(best_sim, 4),
        "bace_ref_nearest": best_ref,
        "lipinski_veber_like_pass": fmt_bool(lipinski_veber_like),
        "property_triage_score": fmt_float(score, 6),
        "_property_score_value": score,
    }


def blank_library_row(registry_id: str, parse_status: str) -> dict[str, Any]:
    row = {field: "" for field in LIBRARY_FIELDS}
    row["registry_id"] = registry_id
    row["parse_status"] = parse_status
    row["docking_eligible"] = "false"
    row["docking_exclusion_reason"] = parse_status
    return row


def source_context(spec: dict[str, Any], source_row: dict[str, str]) -> str:
    parts = []
    for key in spec["context_columns"]:
        value = source_row.get(key)
        if value not in (None, ""):
            parts.append(f"{key}={value}")
    return " | ".join(parts)


def build_registry(
    repo_root: Path = REPO_ROOT,
    policy: dict[str, Any] | None = None,
    source_specs: list[dict[str, Any]] | None = None,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], dict[str, Any]]:
    if policy is None:
        policy = load_policy(repo_root)
    specs = source_specs if source_specs is not None else SOURCE_SPECS
    refs = load_bace_reference_fingerprints(repo_root)
    mgen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    pains_catalog, brenk_catalog = build_alert_catalogs()
    library: list[dict[str, Any]] = []
    duplicates: list[dict[str, Any]] = []
    seen: dict[str, dict[str, Any]] = {}
    counters = {
        "source_rows_total": 0,
        "source_rows_missing_smiles": 0,
        "source_rows_invalid_smiles": 0,
        "source_rows_valid": 0,
        "duplicate_rows": 0,
        "unique_valid_structures": 0,
        "candidate_library_rows": 0,
        "missing_or_invalid_rows": 0,
        "docking_eligible_structures": 0,
        "docking_excluded_structures": 0,
    }
    source_counts: dict[str, dict[str, int]] = {}
    exclusion_reason_counts: dict[str, int] = {}
    threshold_cap = int(policy["ranking_policy"]["screening_cap"])

    for spec in specs:
        if spec is SOURCE_SPECS:
            policy_source = next(item for item in policy["source_inventories"] if item["key"] == spec["key"])
            expected_sha = policy_source["sha256"]
        else:
            expected_sha = None
        path = repo_root / spec["path"] if not Path(spec["path"]).is_absolute() else Path(spec["path"])
        if not path.is_file():
            raise ValueError(f"source inventory missing: {path}")
        actual_sha = sha256_file(path)
        if expected_sha is not None and actual_sha != expected_sha:
            raise ValueError(f"source inventory SHA-256 drift: {spec['path']}")
        with path.open("r", encoding="utf-8-sig", newline="") as handle:
            rows = list(csv.DictReader(handle))
        source_counts[spec["key"]] = {"rows": len(rows), "valid": 0, "duplicates": 0, "missing_or_invalid": 0}
        for row_index, source_row in enumerate(rows, start=2):
            counters["source_rows_total"] += 1
            raw_smiles = source_row.get(spec["smiles_column"])
            if raw_smiles is None:
                raw_smiles = ""
            original_smiles = raw_smiles
            source_name = source_row.get(spec["name_column"], "")
            source_identifier = source_row.get(spec["identifier_column"], "")
            source_role = source_row.get(spec["role_column"], "")
            context = source_context(spec, source_row)
            stripped = raw_smiles.strip()
            if not stripped:
                counters["source_rows_missing_smiles"] += 1
                counters["missing_or_invalid_rows"] += 1
                source_counts[spec["key"]]["missing_or_invalid"] += 1
                entry = blank_library_row(f"BCT{len(library) + 1:04d}", "missing_structure")
                entry.update(
                    {
                        "original_smiles": original_smiles,
                        "source_inventory": spec["key"],
                        "source_path": spec["path"],
                        "source_row": str(row_index),
                        "source_name": source_name,
                        "source_identifier": source_identifier,
                        "source_role": source_role,
                        "source_context": context,
                        "docking_screening_selected": "false",
                        "triage_rank": "",
                    }
                )
                library.append(entry)
                continue
            mol = Chem.MolFromSmiles(stripped)
            if mol is None:
                counters["source_rows_invalid_smiles"] += 1
                counters["missing_or_invalid_rows"] += 1
                source_counts[spec["key"]]["missing_or_invalid"] += 1
                entry = blank_library_row(f"BCT{len(library) + 1:04d}", "invalid_smiles")
                entry.update(
                    {
                        "original_smiles": original_smiles,
                        "source_inventory": spec["key"],
                        "source_path": spec["path"],
                        "source_row": str(row_index),
                        "source_name": source_name,
                        "source_identifier": source_identifier,
                        "source_role": source_role,
                        "source_context": context,
                        "docking_screening_selected": "false",
                        "triage_rank": "",
                    }
                )
                library.append(entry)
                continue
            try:
                properties = decorate_molecule(mol, refs, mgen, pains_catalog, brenk_catalog)
            except ValueError:
                counters["source_rows_invalid_smiles"] += 1
                counters["missing_or_invalid_rows"] += 1
                source_counts[spec["key"]]["missing_or_invalid"] += 1
                entry = blank_library_row(f"BCT{len(library) + 1:04d}", "inchikey_unavailable")
                entry.update(
                    {
                        "original_smiles": original_smiles,
                        "source_inventory": spec["key"],
                        "source_path": spec["path"],
                        "source_row": str(row_index),
                        "source_name": source_name,
                        "source_identifier": source_identifier,
                        "source_role": source_role,
                        "source_context": context,
                        "docking_screening_selected": "false",
                        "triage_rank": "",
                    }
                )
                library.append(entry)
                continue
            counters["source_rows_valid"] += 1
            source_counts[spec["key"]]["valid"] += 1
            inchikey = properties["full_inchikey"]
            if inchikey in seen:
                counters["duplicate_rows"] += 1
                source_counts[spec["key"]]["duplicates"] += 1
                kept = seen[inchikey]
                duplicates.append(
                    {
                        "duplicate_source_inventory": spec["key"],
                        "duplicate_source_path": spec["path"],
                        "duplicate_source_row": str(row_index),
                        "duplicate_source_name": source_name,
                        "duplicate_original_smiles": original_smiles,
                        "full_inchikey": inchikey,
                        "kept_registry_id": kept["registry_id"],
                        "kept_source_inventory": kept["source_inventory"],
                        "kept_source_path": kept["source_path"],
                        "kept_source_row": kept["source_row"],
                        "kept_source_name": kept["source_name"],
                        "reason": "duplicate_full_inchikey_first_occurrence_kept",
                    }
                )
                continue
            registry_id = f"BCT{len(library) + 1:04d}"
            entry = {
                "registry_id": registry_id,
                "parse_status": "ok",
                "original_smiles": original_smiles,
                "source_inventory": spec["key"],
                "source_path": spec["path"],
                "source_row": str(row_index),
                "source_name": source_name,
                "source_identifier": source_identifier,
                "source_role": source_role,
                "source_context": context,
                "triage_rank": "",
                "docking_screening_selected": "false",
            }
            entry.update(properties)
            library.append(entry)
            seen[inchikey] = entry
            if entry["docking_eligible"] == "true":
                counters["docking_eligible_structures"] += 1
            else:
                counters["docking_excluded_structures"] += 1
                for reason in entry["docking_exclusion_reason"].split(";"):
                    if reason:
                        exclusion_reason_counts[reason] = exclusion_reason_counts.get(reason, 0) + 1
    counters["unique_valid_structures"] = len(seen)
    counters["candidate_library_rows"] = len(library)
    counters["screening_cap"] = threshold_cap
    counters["exclusion_reason_counts"] = dict(sorted(exclusion_reason_counts.items()))

    valid_entries = [entry for entry in library if entry["parse_status"] == "ok"]
    valid_entries.sort(key=lambda e: (float(e["property_triage_score"]), e["full_inchikey"], e["registry_id"]))
    eligible_entries = [entry for entry in valid_entries if entry["docking_eligible"] == "true"]
    selected_ids = {entry["registry_id"] for entry in eligible_entries[:threshold_cap]}
    for rank, entry in enumerate(valid_entries, start=1):
        entry["triage_rank"] = str(rank)
        entry["docking_screening_selected"] = fmt_bool(entry["registry_id"] in selected_ids)
    for entry in library:
        if entry["parse_status"] != "ok":
            entry["triage_rank"] = ""
            entry["docking_screening_selected"] = "false"
    ranked = sorted(
        library,
        key=lambda e: (
            0 if e["parse_status"] == "ok" else 1,
            float(e["property_triage_score"]) if e["parse_status"] == "ok" else float("inf"),
            e["full_inchikey"] if e["parse_status"] == "ok" else "",
            e["registry_id"],
        ),
    )
    return ranked, duplicates, {"counts": counters, "source_counts": source_counts}


def clean_library_row(row: dict[str, Any]) -> dict[str, Any]:
    return {key: row.get(key, "") for key in LIBRARY_FIELDS}


def eligible_screening_entries(ranked_rows: list[dict[str, Any]], policy: dict[str, Any]) -> list[dict[str, Any]]:
    cap = int(policy["ranking_policy"]["screening_cap"])
    return [row for row in ranked_rows if row.get("docking_eligible") == "true"][:cap]


def parse_mmcif_atom_site(path: Path) -> list[dict[str, str]]:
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


def select_proxy_atoms(cif_path: Path) -> dict[str, Any]:
    rows = parse_mmcif_atom_site(cif_path)
    chain_rows = [
        row
        for row in rows
        if row.get("auth_asym_id") == "A"
        and row.get("group_PDB") == "ATOM"
        and row.get("label_entity_id") == "1"
        and row.get("pdbx_PDB_model_num") == "1"
    ]
    altloc_residue_map: dict[tuple[int, str], set[str]] = {}
    for row in chain_rows:
        alt = row.get("label_alt_id", ".")
        if alt in (".", "?", ""):
            continue
        key = (int(row["auth_seq_id"]), row["auth_comp_id"])
        altloc_residue_map.setdefault(key, set()).add(alt)
    altloc_records: list[dict[str, Any]] = []
    for (resseq, resname), states in sorted(altloc_residue_map.items()):
        altloc_records.append({"resseq": resseq, "resname": resname, "states": sorted(states), "selected": "A" if "A" in states else sorted(states)[0]})
    selected_rows = []
    dropped_rows = 0
    for row in chain_rows:
        alt = row.get("label_alt_id", ".")
        if alt in (".", "?", ""):
            selected_rows.append(row)
        elif alt == "A":
            selected_rows.append(row)
        else:
            dropped_rows += 1
    atoms: list[dict[str, Any]] = []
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
        "altloc_residues": altloc_records,
        "selected_rows": len(selected_rows),
        "dropped_altloc_rows": dropped_rows,
        "chain_rows": len(chain_rows),
    }


def write_proxy_pdb(atoms: list[dict[str, Any]], path: Path) -> None:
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


def parse_pdb_atom_lines(path: Path) -> list[dict[str, Any]]:
    atoms: list[dict[str, Any]] = []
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
        atoms.append(
            {
                "name": name,
                "resname": resname,
                "chain": chain,
                "resseq": resseq,
                "x": float(line[30:38]),
                "y": float(line[38:46]),
                "z": float(line[46:54]),
                "element": element.upper(),
            }
        )
    return atoms


def parse_pdbqt_models(path: Path) -> list[dict[str, Any]]:
    text = path.read_text(encoding="utf-8", errors="replace")
    lines = text.splitlines()
    index_map: dict[int, int] = {}
    for line in lines:
        if line.startswith("REMARK INDEX MAP"):
            values = [int(token) for token in line.split()[3:]]
            for input_idx, pdbqt_idx in zip(values[0::2], values[1::2]):
                index_map[pdbqt_idx] = input_idx
    models: list[dict[str, Any]] = []
    current: dict[str, Any] | None = None
    for line in lines:
        if line.startswith("MODEL"):
            if current is not None:
                models.append(current)
            current = {"score": None, "atoms": []}
        elif line.startswith("REMARK VINA RESULT:"):
            if current is None:
                current = {"score": None, "atoms": []}
            match = re.search(r"REMARK VINA RESULT:\s+(-?\d+(?:\.\d+)?)\s+(-?\d+(?:\.\d+)?)\s+(-?\d+(?:\.\d+)?)", line)
            if match:
                current["score"] = float(match.group(1))
                current["rmsd_lb"] = float(match.group(2))
                current["rmsd_ub"] = float(match.group(3))
        elif line.startswith("ATOM"):
            if current is None:
                current = {"score": None, "atoms": []}
            tokens = line.split()
            if len(tokens) >= 12:
                current["atoms"].append(
                    {
                        "serial": int(tokens[1]),
                        "name": tokens[2],
                        "x": float(tokens[5]),
                        "y": float(tokens[6]),
                        "z": float(tokens[7]),
                        "charge": tokens[10],
                        "ad_type": tokens[11],
                    }
                )
        elif line.startswith("ENDMDL"):
            if current is not None:
                models.append(current)
                current = None
    if current is not None:
        models.append(current)
    if not models and text.strip():
        raise ValueError(f"no pose models parsed from {path}")
    for model in models:
        model["index_map"] = dict(index_map)
    return models


def pose_heavy_coordinates(model: dict[str, Any], heavy_count: int) -> dict[int, tuple[float, float, float]]:
    coords: dict[int, tuple[float, float, float]] = {}
    index_map = model["index_map"]
    for atom in model["atoms"]:
        serial = atom["serial"]
        input_idx = index_map.get(serial, serial)
        if input_idx <= heavy_count:
            if (input_idx - 1) in coords:
                raise ValueError("duplicate pose heavy atom mapping")
            coords[input_idx - 1] = (atom["x"], atom["y"], atom["z"])
    if len(coords) != heavy_count:
        raise ValueError(f"pose heavy atom count mismatch: {len(coords)} vs {heavy_count}")
    return coords


def load_reference_geometry(pid: str) -> dict[str, Any]:
    sdf_rel, json_rel = REFERENCE_POSES[pid]
    sdf_path = REPO_ROOT / sdf_rel
    meta_path = REPO_ROOT / json_rel
    mol = Chem.SDMolSupplier(str(sdf_path), removeHs=False)[0]
    if mol is None:
        raise ValueError(f"cannot read reference pose SDF: {sdf_path}")
    conf = mol.GetConformer()
    coords = [(conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z) for i in range(mol.GetNumAtoms())]
    meta = strict_json_load(meta_path)
    atom_names: dict[int, str] = {}
    for index, point in enumerate(coords):
        matches = [item["atom"] for item in meta["atoms"] if math.dist(point, item["xyz"]) < 1e-4]
        if len(matches) != 1:
            raise ValueError(f"reference atom name mapping failed for {pid} atom {index}")
        atom_names[index] = matches[0]
    automorphisms = [tuple(match) for match in mol.GetSubstructMatches(mol, uniquify=False, useChirality=True)]
    atom_name_to_index = {name: index for index, name in atom_names.items()}
    return {
        "mol": mol,
        "coords": coords,
        "atom_names": atom_names,
        "atom_name_to_index": atom_name_to_index,
        "automorphisms": automorphisms,
        "sdf_sha256": sha256_file(sdf_path),
        "json_sha256": sha256_file(meta_path),
        "heavy_atom_count": mol.GetNumAtoms(),
        "elements": [atom.GetSymbol() for atom in mol.GetAtoms()],
    }


def symmetry_aware_rmsd(
    ref_coords: list[tuple[float, float, float]],
    pose_coords: dict[int, tuple[float, float, float]],
    automorphisms: list[tuple[int, ...]],
) -> float:
    best = float("inf")
    for perm in automorphisms:
        total = 0.0
        for index, ref_point in enumerate(ref_coords):
            pose_point = pose_coords[perm[index]]
            total += (ref_point[0] - pose_point[0]) ** 2 + (ref_point[1] - pose_point[1]) ** 2 + (ref_point[2] - pose_point[2]) ** 2
        value = math.sqrt(total / len(ref_coords))
        if value < best:
            best = value
    return best


def load_proxy_receptor_coordinates(pdbqt_path: Path) -> dict[tuple[int, str, str], tuple[float, float, float]]:
    coords: dict[tuple[int, str, str], tuple[float, float, float]] = {}
    for line in pdbqt_path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.startswith("ATOM"):
            continue
        tokens = line.split()
        if len(tokens) < 13:
            continue
        atom_name = tokens[2]
        resname = tokens[3]
        chain = tokens[4]
        if chain != "A":
            continue
        ad_type = tokens[12].strip().upper()
        if ad_type.startswith("H"):
            continue
        resseq = int(tokens[5])
        key = (resseq, resname, atom_name)
        coords[key] = (float(tokens[6]), float(tokens[7]), float(tokens[8]))
    return coords


def symmetry_contact_recovery(
    ref: dict[str, Any],
    receptor_coords: dict[tuple[int, str, str], tuple[float, float, float]],
    pose_coords: dict[int, tuple[float, float, float]],
    required_contacts: list[dict[str, Any]],
    native_contacts: list[dict[str, Any]],
) -> tuple[int, list[dict[str, Any]], int, int]:
    best_required = -1
    best_required_details: list[dict[str, Any]] = []
    best_native = -1
    best_native_automorphism = 0
    for automorphism_index, perm in enumerate(ref["automorphisms"]):
        required_distances: list[dict[str, Any]] = []
        required_count = 0
        for contact in required_contacts:
            rec = contact["receptor"]
            key = (int(rec["resseq"]), rec["resname"], rec["atom"])
            if key not in receptor_coords:
                raise ValueError(f"required receptor atom missing from proxy structure: {rec}")
            ref_index = ref["atom_name_to_index"][contact["ligand_atom"]]
            pose_index = perm[ref_index]
            distance = math.dist(receptor_coords[key], pose_coords[pose_index])
            cutoff = float(contact["recovery_cutoff_angstrom"])
            ok = distance <= cutoff + 1e-9
            required_count += int(ok)
            required_distances.append(
                {
                    "receptor": f"{rec['resname']}:{rec['resseq']}:{rec['atom']}",
                    "ligand_atom": contact["ligand_atom"],
                    "distance_angstrom": round(distance, 4),
                    "cutoff_angstrom": cutoff,
                    "recovered": ok,
                }
            )
        if required_count > best_required:
            best_required = required_count
            best_required_details = required_distances
        native_count = 0
        for contact in native_contacts:
            rec = contact["receptor"]
            key = (int(rec["resseq"]), rec["resname"], rec["atom"])
            if key not in receptor_coords:
                continue
            ref_index = ref["atom_name_to_index"][contact["ligand_atom"]]
            pose_index = perm[ref_index]
            distance = math.dist(receptor_coords[key], pose_coords[pose_index])
            if distance <= 4.5 + 1e-9:
                native_count += 1
        if native_count > best_native:
            best_native = native_count
            best_native_automorphism = automorphism_index
    return best_required, best_required_details, best_native, best_native_automorphism


def compute_native_pose_metrics(
    pid: str,
    pose_model: dict[str, Any],
    ref: dict[str, Any],
    receptor_coords: dict[tuple[int, str, str], tuple[float, float, float]],
    native_contact_report: dict[str, Any],
    altloc_key: str,
) -> dict[str, Any]:
    heavy_coords = pose_heavy_coordinates(pose_model, ref["heavy_atom_count"])
    rmsd = symmetry_aware_rmsd(ref["coords"], heavy_coords, ref["automorphisms"])
    required = native_contact_report["required_catalytic_contacts"]
    contact_set = native_contact_report.get("native_contact_sets", {}).get(altloc_key)
    if contact_set is None:
        raise ValueError(f"native contact set {altloc_key!r} missing for {pid}")
    recovered_required, required_distances, recovered_native, best_auto = symmetry_contact_recovery(
        ref, receptor_coords, heavy_coords, required, contact_set
    )
    total_native = len(contact_set)
    passing = bool(rmsd <= 2.0 + 1e-9 and recovered_required == len(required))
    return {
        "vina_score_kcal_per_mol": round(float(pose_model["score"]), 3) if pose_model.get("score") is not None else None,
        "rmsd_heavy_symmetry_aware_angstrom": round(rmsd, 4),
        "required_contacts_recovered": recovered_required,
        "required_contacts_total": len(required),
        "required_contact_details": required_distances,
        "native_contacts_recovered": recovered_native,
        "native_contacts_total": total_native,
        "native_contact_recovery_fraction": round(recovered_native / total_native, 4) if total_native else None,
        "native_contact_recovery_automorphism_index": best_auto,
        "passes_proxy_redocking_criteria": passing,
    }


def run_subprocess_logged(cmd: list[str], cwd: Path, log_path: Path) -> int:
    log_path.parent.mkdir(parents=True, exist_ok=True)
    completed = subprocess.run(cmd, cwd=str(cwd), capture_output=True, text=True, check=False)
    log_path.write_text(
        "COMMAND: " + json.dumps(cmd) + "\nEXIT_CODE: " + str(completed.returncode) + "\nSTDOUT:\n" + completed.stdout + "\nSTDERR:\n" + completed.stderr,
        encoding="utf-8",
    )
    return int(completed.returncode)


def parse_heavy_atom_keys_from_pdb(path: Path) -> dict[tuple[int, str, str], int]:
    out: dict[tuple[int, str, str], int] = {}
    for atom in parse_pdb_atom_lines(path):
        if atom["element"].strip().upper() == "H":
            continue
        key = (atom["resseq"], atom["resname"], atom["name"])
        out[key] = out.get(key, 0) + 1
    return out


def prepare_proxy_receptor(pid: str, out_dir: Path, tool_bin: Path, raw_cif: Path) -> dict[str, Any]:
    receptor_dir = out_dir / "proxy_docking" / "receptors"
    receptor_dir.mkdir(parents=True, exist_ok=True)
    selected = select_proxy_atoms(raw_cif)
    proxy_input = receptor_dir / f"{pid}_proxy_input.pdb"
    write_proxy_pdb(selected["atoms"], proxy_input)
    hydrogenated_pdb = receptor_dir / f"{pid}_proxy_h.pdb"
    pqr_path = receptor_dir / f"{pid}_proxy.pqr"
    pdbqt_path = receptor_dir / f"{pid}_proxy.pdbqt"
    pdb2pqr_log = receptor_dir / f"{pid}_pdb2pqr.log"
    meeko_log = receptor_dir / f"{pid}_meeko.log"
    pdb2pqr_cmd = [
        str(tool_bin / "pdb2pqr30"),
        "--ff=PARSE",
        "--with-ph=7.0",
        "--keep-chain",
        "--pdb-output",
        str(hydrogenated_pdb),
        str(proxy_input),
        str(pqr_path),
    ]
    rc1 = run_subprocess_logged(pdb2pqr_cmd, out_dir, pdb2pqr_log)
    meeko_cmd = [str(tool_bin / "mk_prepare_receptor.py"), "--read_pdb", str(hydrogenated_pdb), "-o", str(receptor_dir / f"{pid}_proxy"), "-p"]
    rc2 = run_subprocess_logged(meeko_cmd, out_dir, meeko_log)
    status = "completed" if rc1 == 0 and rc2 == 0 and pdbqt_path.is_file() and pqr_path.is_file() and hydrogenated_pdb.is_file() else "failed"
    added_heavy: list[dict[str, Any]] = []
    added_oxt: list[str] = []
    hydrogen_count = 0
    retained_moved_atoms: list[dict[str, Any]] = []
    retained_compared = 0
    if hydrogenated_pdb.is_file() and proxy_input.is_file():
        input_heavy = parse_heavy_atom_keys_from_pdb(proxy_input)
        input_positions = {
            (atom["resseq"], atom["resname"], atom["name"]): (atom["x"], atom["y"], atom["z"])
            for atom in parse_pdb_atom_lines(proxy_input)
            if atom["element"].strip().upper() != "H"
        }
        out_atoms = parse_pdb_atom_lines(hydrogenated_pdb)
        out_heavy: dict[tuple[int, str, str], int] = {}
        out_positions: dict[tuple[int, str, str], tuple[float, float, float]] = {}
        for atom in out_atoms:
            if atom["element"].strip().upper() == "H":
                hydrogen_count += 1
                continue
            key = (atom["resseq"], atom["resname"], atom["name"])
            out_heavy[key] = out_heavy.get(key, 0) + 1
            out_positions[key] = (atom["x"], atom["y"], atom["z"])
        for key, count in sorted(out_heavy.items()):
            extra = max(0, count - input_heavy.get(key, 0))
            if extra:
                if key[2] == "OXT":
                    added_oxt.append(f"{key[1]}:{key[0]}:{key[2]}")
                else:
                    added_heavy.append({"resname": key[1], "resseq": key[0], "atom": key[2], "count": extra})
        for key, before in sorted(input_positions.items()):
            if key not in out_positions:
                continue
            retained_compared += 1
            after = out_positions[key]
            distance = math.dist(before, after)
            if distance > 0.001:
                retained_moved_atoms.append(
                    {
                        "resname": key[1],
                        "resseq": key[0],
                        "atom": key[2],
                        "displacement_angstrom": round(distance, 4),
                        "proxy_input_xyz": [round(value, 3) for value in before],
                        "pdb2pqr_xyz": [round(value, 3) for value in after],
                    }
                )
        retained_moved_atoms.sort(key=lambda item: (-item["displacement_angstrom"], item["resseq"], item["atom"]))
    receptor_atom_count = None
    if pdbqt_path.is_file():
        receptor_atom_count = sum(1 for line in pdbqt_path.read_text(encoding="utf-8").splitlines() if line.startswith("ATOM"))
    wave12 = strict_json_load(REPO_ROOT / WAVE12_RECEPTOR_PREP)
    wave12_target = wave12["targets"][pid]
    result = {
        "pdb_id": pid,
        "target": "BACE1" if pid == "7D2V" else "BACE2",
        "label": "proxy_redocking_not_validated_native_redocking",
        "status": status,
        "origin": {
            "raw_mmcif": str(raw_cif.relative_to(REPO_ROOT)),
            "raw_mmcif_sha256": sha256_file(raw_cif),
            "selection": "model 1, chain A, entity 1 polymer atoms only; heteroatoms/ligand/waters/chain D excluded",
            "altloc_rule": "blank altloc retained; complete A/B altloc residues select altloc A and drop B as a proxy choice, not a validated native-state resolution",
            "altloc_residues": selected["altloc_residues"],
            "chain_rows": selected["chain_rows"],
            "selected_heavy_atom_rows": selected["selected_rows"],
            "dropped_altloc_rows": selected["dropped_altloc_rows"],
        },
        "files": {
            "proxy_input_pdb": str(proxy_input.relative_to(out_dir)),
            "proxy_input_pdb_sha256": sha256_file(proxy_input) if proxy_input.is_file() else None,
            "pdb2pqr_pdb": str(hydrogenated_pdb.relative_to(out_dir)),
            "pdb2pqr_pdb_sha256": sha256_file(hydrogenated_pdb) if hydrogenated_pdb.is_file() else None,
            "pdb2pqr_pqr": str(pqr_path.relative_to(out_dir)),
            "pdb2pqr_pqr_sha256": sha256_file(pqr_path) if pqr_path.is_file() else None,
            "proxy_pdbqt": str(pdbqt_path.relative_to(out_dir)),
            "proxy_pdbqt_sha256": sha256_file(pdbqt_path) if pdbqt_path.is_file() else None,
            "pdb2pqr_log": str(pdb2pqr_log.relative_to(out_dir)),
            "meeko_log": str(meeko_log.relative_to(out_dir)),
        },
        "commands": [
            {"cmd": pdb2pqr_cmd, "exit_code": rc1, "log": str(pdb2pqr_log.relative_to(out_dir))},
            {"cmd": meeko_cmd, "exit_code": rc2, "log": str(meeko_log.relative_to(out_dir))},
        ],
        "repairs": {
            "rebuilt_missing_heavy_atoms": added_heavy,
            "rebuilt_missing_heavy_atom_count_excluding_oxt": sum(item["count"] for item in added_heavy),
            "added_oxt": added_oxt,
            "added_oxt_count": len(added_oxt),
            "hydrogen_count": hydrogen_count,
            "waters_included": False,
            "waters_policy": "all deposited/structural waters excluded from the proxy Vina receptor; water-mediated contacts are not evaluated",
            "gaps_remaining_unmodeled": wave12_target.get("chain_gap_audit", []),
            "missing_residues_from_deposit": wave12_target.get("missing_residues_from_deposit", []),
            "pdb2pqr_rebuilt_atoms_are_proxy_repairs_only": True,
            "retained_heavy_atom_displacements": {
                "compared_heavy_atoms": retained_compared,
                "moved_gt_0.001A_count": len(retained_moved_atoms),
                "moved_gt_0.01A_count": sum(1 for item in retained_moved_atoms if item["displacement_angstrom"] > 0.01),
                "moved_gt_0.1A_count": sum(1 for item in retained_moved_atoms if item["displacement_angstrom"] > 0.1),
                "max_displacement_angstrom": max((item["displacement_angstrom"] for item in retained_moved_atoms), default=0.0),
                "threshold_angstrom": 0.001,
                "moved_atoms": retained_moved_atoms,
                "note": "PDB2PQR moved/flipped these retained heavy atoms (e.g., GLN/ASN/HIS) during proxy preparation; contact metrics use the actual prepared proxy receptor coordinates, not raw mmCIF coordinates",
            },
        },
        "receptor_pdbqt_atom_count": receptor_atom_count,
        "limitations": [
            "explicitly repaired/proxy receptor; not an accepted native receptor state",
            "all 19 Wave13 blockers remain unresolved",
            "PDB2PQR may rebuild missing heavy atoms; recorded as proxy repairs only",
            "7D5B altloc A selection is a proxy choice, not owner-approved native-state resolution",
            "unmodeled internal chain gaps remain gaps; no loop modeling",
            "protein-only proxy; deposited waters excluded",
            "proxy docking never clears the historical native gate",
        ],
    }
    return result


def prepare_candidate_ligand(entry: dict[str, Any], out_dir: Path, tool_bin: Path) -> dict[str, Any]:
    ligand_dir = out_dir / "proxy_docking" / "ligands"
    ligand_dir.mkdir(parents=True, exist_ok=True)
    registry_id = entry["registry_id"]
    sdf_path = ligand_dir / f"{registry_id}.sdf"
    pdbqt_path = ligand_dir / f"{registry_id}.pdbqt"
    log_path = ligand_dir / f"{registry_id}_meeko.log"
    status = "completed"
    error = None
    embed_code = None
    opt_code = None
    try:
        mol = Chem.MolFromSmiles(entry["original_smiles"])
        if mol is None:
            raise ValueError("source SMILES did not parse")
        mol3 = Chem.AddHs(mol)
        params = AllChem.ETKDGv3()
        params.randomSeed = 20261222
        try:
            params.numThreads = 1
        except Exception:
            pass
        embed_code = int(AllChem.EmbedMolecule(mol3, params))
        if embed_code != 0:
            raise ValueError("ETKDGv3 embedding failed")
        opt_code = int(AllChem.MMFFOptimizeMolecule(mol3, mmffVariant="MMFF94s", maxIters=400))
        Chem.MolToMolFile(mol3, str(sdf_path))
        roundtrip = Chem.SDMolSupplier(str(sdf_path), removeHs=True)[0]
        if roundtrip is None:
            raise ValueError("written ligand SDF could not be read back")
        roundtrip_inchikey = Chem.MolToInchiKey(roundtrip).upper()
        if roundtrip_inchikey != entry["full_inchikey"]:
            raise ValueError("ligand SDF InChIKey roundtrip mismatch")
        cmd = [str(tool_bin / "mk_prepare_ligand.py"), "-i", str(sdf_path), "-o", str(pdbqt_path)]
        rc = run_subprocess_logged(cmd, out_dir, log_path)
        if rc != 0 or not pdbqt_path.is_file():
            raise ValueError(f"Meeko ligand preparation failed with exit code {rc}")
    except Exception as exc:
        status = "failed"
        error = str(exc)
        rc = None
    return {
        "registry_id": registry_id,
        "source_name": entry["source_name"],
        "full_inchikey": entry["full_inchikey"],
        "status": status,
        "error": error,
        "conformer_protocol": "ETKDGv3 seed 20261222 single conformer + MMFF94s max 400 iterations",
        "embed_code": embed_code,
        "mmff_code": opt_code,
        "sdf": str(sdf_path.relative_to(out_dir)) if sdf_path.is_file() else None,
        "sdf_sha256": sha256_file(sdf_path) if sdf_path.is_file() else None,
        "ligand_pdbqt": str(pdbqt_path.relative_to(out_dir)) if pdbqt_path.is_file() else None,
        "ligand_pdbqt_sha256": sha256_file(pdbqt_path) if pdbqt_path.is_file() else None,
        "meeko_log": str(log_path.relative_to(out_dir)) if log_path.is_file() else None,
        "meeko_exit_code": rc,
        "meeko_command": cmd if status == "completed" else None,
    }


def _vina_worker(task: dict[str, Any]) -> dict[str, Any]:
    try:
        from vina import Vina

        vina = Vina(sf_name="vina", cpu=int(task["cpu"]), seed=int(task["seed"]), verbosity=0)
        vina.set_receptor(task["receptor"])
        vina.set_ligand_from_file(task["ligand"])
        vina.compute_vina_maps(center=list(task["center"]), box_size=list(task["box_size"]))
        vina.dock(
            exhaustiveness=int(task["exhaustiveness"]),
            n_poses=int(task["n_poses"]),
            min_rmsd=float(task["min_rmsd"]),
        )
        energies = vina.energies(n_poses=int(task["n_poses"]))
        energy_rows = [[float(value) for value in row] for row in energies]
        vina.write_poses(task["pose_path"], n_poses=len(energy_rows), overwrite=True, energy_range=1000.0)
        return {
            "task_id": task["task_id"],
            "status": "completed",
            "exit_code": 0,
            "error": None,
            "energies": energy_rows,
        }
    except Exception as exc:
        return {
            "task_id": task["task_id"],
            "status": "failed",
            "exit_code": 1,
            "error": str(exc),
            "energies": [],
        }


def run_vina_tasks(tasks: list[dict[str, Any]], max_workers: int) -> list[dict[str, Any]]:
    results: list[dict[str, Any]] = []
    if max_workers <= 1:
        for task in tasks:
            results.append(_vina_worker(task))
    else:
        with concurrent.futures.ProcessPoolExecutor(max_workers=max_workers) as pool:
            futures = [pool.submit(_vina_worker, task) for task in tasks]
            for future in concurrent.futures.as_completed(futures):
                results.append(future.result())
    by_id = {item["task_id"]: item for item in results}
    return [by_id[task["task_id"]] for task in tasks]


def run_or_reuse_tasks(tasks: list[dict[str, Any]], max_workers: int, reuse_existing: bool) -> list[dict[str, Any]]:
    results: list[dict[str, Any]] = []
    pending: list[dict[str, Any]] = []
    for task in tasks:
        pose_path = Path(task["pose_path"])
        if reuse_existing and pose_path.is_file() and pose_path.stat().st_size > 0:
            results.append(
                {
                    "task_id": task["task_id"],
                    "status": "completed",
                    "exit_code": 0,
                    "error": None,
                    "energies": [],
                    "reused_existing_pose": True,
                }
            )
        else:
            pending.append(task)
    if pending:
        results.extend(run_vina_tasks(pending, max_workers))
    by_id = {item["task_id"]: item for item in results}
    return [by_id[task["task_id"]] for task in tasks]


def vina_command_description(task: dict[str, Any], receptor_rel: str, ligand_rel: str, pose_rel: str) -> dict[str, Any]:
    return {
        "engine": "AutoDock Vina Python API 1.2.7",
        "python_api_call": (
            "Vina(sf_name='vina', cpu=1, seed=%(seed)s, verbosity=0); "
            "set_receptor(%(receptor)s); set_ligand_from_file(%(ligand)s); "
            "compute_vina_maps(center=%(center)s, box_size=%(box_size)s); "
            "dock(exhaustiveness=%(exhaustiveness)s, n_poses=%(n_poses)s, min_rmsd=%(min_rmsd)s); "
            "write_poses(%(pose)s, energy_range=1000.0)"
        )
        % {
            "seed": task["seed"],
            "receptor": receptor_rel,
            "ligand": ligand_rel,
            "center": task["center"],
            "box_size": task["box_size"],
            "exhaustiveness": task["exhaustiveness"],
            "n_poses": task["n_poses"],
            "min_rmsd": task["min_rmsd"],
            "pose": pose_rel,
        },
        "receptor": receptor_rel,
        "ligand": ligand_rel,
        "pose_path": pose_rel,
        "seed": task["seed"],
        "exhaustiveness": task["exhaustiveness"],
        "n_poses": task["n_poses"],
        "min_rmsd": task["min_rmsd"],
        "cpu": task["cpu"],
        "center": task["center"],
        "box_size": task["box_size"],
    }


def run_proxy_docking(
    out_dir: Path,
    tool_bin: Path,
    ranked_rows: list[dict[str, Any]],
    policy: dict[str, Any],
    max_workers: int = 8,
    run_native: bool = True,
    run_screening: bool = True,
    run_confirmation: bool = True,
    reuse_existing: bool = False,
) -> dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    proxy_dir = out_dir / "proxy_docking"
    proxy_dir.mkdir(parents=True, exist_ok=True)
    box_source = REPO_ROOT / PROXY_BOX_SOURCE
    boxes = strict_json_load(box_source)
    raw_cifs = {
        "7D2V": REPO_ROOT / "analysis/bace-pair-readiness-run-2026-12-15/raw/structures/7D2V.cif",
        "7D5B": REPO_ROOT / "analysis/bace-pair-readiness-run-2026-12-15/raw/structures/7D5B.cif",
    }
    receptor_records: dict[str, Any] = {}
    for pid in ("7D2V", "7D5B"):
        receptor_records[pid] = prepare_proxy_receptor(pid, out_dir, tool_bin, raw_cifs[pid])
    receptors_ready = all(record["status"] == "completed" for record in receptor_records.values())

    native_runs: list[dict[str, Any]] = []
    native_summary: dict[str, Any] = {}
    proxy_acceptance = False
    if receptors_ready and run_native:
        native_contact_reports = {pid: strict_json_load(REPO_ROOT / NATIVE_CONTACT_REPORTS[pid]) for pid in ("7D2V", "7D5B")}
        receptor_coords = {
            pid: load_proxy_receptor_coordinates(out_dir / receptor_records[pid]["files"]["proxy_pdbqt"])
            for pid in ("7D2V", "7D5B")
        }
        references = {pid: load_reference_geometry(pid) for pid in ("7D2V", "7D5B")}
        native_tasks = []
        for pid in ("7D2V", "7D5B"):
            for seed in policy["proxy_docking"]["native_redocking"]["seeds"]:
                pose_rel = f"proxy_docking/native_redocking/{pid}_seed{seed}_poses.pdbqt"
                task = {
                    "task_id": f"native_{pid}_{seed}",
                    "pdb_id": pid,
                    "seed": int(seed),
                    "receptor": str(out_dir / receptor_records[pid]["files"]["proxy_pdbqt"]),
                    "ligand": str(REPO_ROOT / PROXY_NATIVE_PDBQT[pid]),
                    "center": boxes["targets"][pid]["center_angstrom"],
                    "box_size": boxes["targets"][pid]["size_angstrom"],
                    "exhaustiveness": int(policy["proxy_docking"]["native_redocking"]["exhaustiveness"]),
                    "n_poses": int(policy["proxy_docking"]["native_redocking"]["n_poses"]),
                    "min_rmsd": float(policy["proxy_docking"]["native_redocking"]["min_rmsd"]),
                    "cpu": int(policy["proxy_docking"]["native_redocking"]["cpu_per_run"]),
                    "pose_path": str(out_dir / pose_rel),
                }
                native_tasks.append(task)
        (proxy_dir / "native_redocking").mkdir(parents=True, exist_ok=True)
        native_results = run_or_reuse_tasks(native_tasks, max_workers, reuse_existing)
        for task, result in zip(native_tasks, native_results):
            pid = task["pdb_id"]
            record: dict[str, Any] = {
                "pdb_id": pid,
                "target": "BACE1" if pid == "7D2V" else "BACE2",
                "seed": task["seed"],
                "status": result["status"],
                "exit_code": result["exit_code"],
                "error": result["error"],
                "pose_path": f"proxy_docking/native_redocking/{pid}_seed{task['seed']}_poses.pdbqt",
                "pose_sha256": sha256_file(Path(task["pose_path"])) if Path(task["pose_path"]).is_file() else None,
                "reused_existing_pose": bool(result.get("reused_existing_pose", False)),
                "command": vina_command_description(
                    task,
                    receptor_records[pid]["files"]["proxy_pdbqt"],
                    PROXY_NATIVE_PDBQT[pid],
                    f"proxy_docking/native_redocking/{pid}_seed{task['seed']}_poses.pdbqt",
                ),
                "energies": [[round(value, 6) for value in row] for row in result.get("energies", [])],
                "energies_unavailable_on_reuse": bool(result.get("reused_existing_pose", False) and not result.get("energies")),
                "modes": [],
            }
            metrics_summary = None
            if result["status"] == "completed" and Path(task["pose_path"]).is_file():
                models = parse_pdbqt_models(Path(task["pose_path"]))
                altloc_key = "blank" if pid == "7D2V" else "A"
                per_mode = []
                for mode_index, model in enumerate(models, start=1):
                    metrics = compute_native_pose_metrics(
                        pid,
                        model,
                        references[pid],
                        receptor_coords[pid],
                        native_contact_reports[pid],
                        altloc_key,
                    )
                    metrics["mode_index"] = mode_index
                    per_mode.append(metrics)
                record["mode_count"] = len(per_mode)
                record["modes"] = per_mode
                record["pose_scores_kcal_per_mol"] = [item["vina_score_kcal_per_mol"] for item in per_mode]
                best_rmsd = min(item["rmsd_heavy_symmetry_aware_angstrom"] for item in per_mode) if per_mode else None
                passing_modes = [item["mode_index"] for item in per_mode if item["passes_proxy_redocking_criteria"]]
                top_mode = per_mode[0] if per_mode else None
                best_rmsd_mode = min(per_mode, key=lambda item: item["rmsd_heavy_symmetry_aware_angstrom"]) if per_mode else None
                record["summary"] = {
                    "mode_count": len(per_mode),
                    "best_rmsd_angstrom": best_rmsd,
                    "best_rmsd_mode": best_rmsd_mode,
                    "passing_mode_indices": passing_modes,
                    "seed_passed": bool(passing_modes),
                    "top_score_mode": top_mode,
                }
                metrics_summary = record["summary"]
            else:
                record["mode_count"] = 0
                record["summary"] = {"mode_count": 0, "best_rmsd_angstrom": None, "best_rmsd_mode": None, "passing_mode_indices": [], "seed_passed": False, "top_score_mode": None}
            native_runs.append(record)
        for pid in ("7D2V", "7D5B"):
            runs_pid = [run for run in native_runs if run["pdb_id"] == pid]
            all_completed = all(run["status"] == "completed" and run["mode_count"] > 0 for run in runs_pid)
            all_seeds_passed = all(bool(run["summary"]["seed_passed"]) for run in runs_pid)
            best_rmsds = [run["summary"]["best_rmsd_angstrom"] for run in runs_pid if run["summary"]["best_rmsd_angstrom"] is not None]
            native_summary[pid] = {
                "target": "BACE1" if pid == "7D2V" else "BACE2",
                "runs_attempted": len(runs_pid),
                "runs_completed": sum(1 for run in runs_pid if run["status"] == "completed"),
                "runs_failed": sum(1 for run in runs_pid if run["status"] != "completed"),
                "all_runs_completed": all_completed,
                "all_seeds_passed_proxy_criteria": all_seeds_passed,
                "best_rmsd_angstrom_across_runs": round(min(best_rmsds), 4) if best_rmsds else None,
                "proxy_redocking_criteria": "same-frame symmetry-aware heavy-atom RMSD <= 2.0 A and all 6 required catalytic contacts <= 4.0 A in at least one retained mode per seed",
                "acceptance_label_if_true": "proxy_redocking_acceptance_under_existing_criteria_not_validated_native_redocking",
                "native_gate_cleared": False,
            }
        proxy_acceptance = all(
            native_summary[pid]["all_seeds_passed_proxy_criteria"] for pid in ("7D2V", "7D5B")
        )
    elif not receptors_ready:
        native_summary = {
            "status": "failed_closed_receptor_preparation_failed",
            "runs_attempted": 0,
            "runs_completed": 0,
            "runs_failed": 0,
        }

    screening_entries = eligible_screening_entries(ranked_rows, policy)
    screening_runs: list[dict[str, Any]] = []
    screening_summary: dict[str, Any] = {}
    screening_performed = False
    confirmation_runs: list[dict[str, Any]] = []
    confirmation_summary: list[dict[str, Any]] = []
    confirmation_performed = False
    procurement_summary: list[dict[str, Any]] = []

    def score_from_pose_file(path: Path) -> tuple[int, float | None, list[float]]:
        models = parse_pdbqt_models(path)
        scores = [float(model["score"]) for model in models if model.get("score") is not None]
        return len(models), (min(scores) if scores else None), scores

    native_yielded_poses = bool(
        receptors_ready
        and native_runs
        and any(run["status"] == "completed" and run["mode_count"] > 0 and run["pdb_id"] == "7D2V" for run in native_runs)
        and any(run["status"] == "completed" and run["mode_count"] > 0 and run["pdb_id"] == "7D5B" for run in native_runs)
    )

    if receptors_ready and run_screening and (not run_native or native_yielded_poses):
        screening_performed = True
        ligand_records: list[dict[str, Any]] = []
        for entry in screening_entries:
            ligand_records.append(prepare_candidate_ligand(entry, out_dir, tool_bin))
        (proxy_dir / "screening").mkdir(parents=True, exist_ok=True)
        (proxy_dir / "confirmation").mkdir(parents=True, exist_ok=True)
        ligand_ok = {record["registry_id"]: record["status"] == "completed" for record in ligand_records}
        screening_tasks = []
        for entry in screening_entries:
            if not ligand_ok.get(entry["registry_id"]):
                continue
            ligand_rel = f"proxy_docking/ligands/{entry['registry_id']}.pdbqt"
            for pid, target_label in (("7D2V", "BACE1"), ("7D5B", "BACE2")):
                pose_rel = f"proxy_docking/screening/{entry['registry_id']}_{pid}_seed{policy['proxy_docking']['screening']['seed']}_poses.pdbqt"
                task = {
                    "task_id": f"screen_{entry['registry_id']}_{pid}",
                    "registry_id": entry["registry_id"],
                    "pdb_id": pid,
                    "target": target_label,
                    "seed": int(policy["proxy_docking"]["screening"]["seed"]),
                    "receptor": str(out_dir / receptor_records[pid]["files"]["proxy_pdbqt"]),
                    "ligand": str(out_dir / ligand_rel),
                    "center": boxes["targets"][pid]["center_angstrom"],
                    "box_size": boxes["targets"][pid]["size_angstrom"],
                    "exhaustiveness": int(policy["proxy_docking"]["screening"]["exhaustiveness"]),
                    "n_poses": int(policy["proxy_docking"]["screening"]["n_poses"]),
                    "min_rmsd": float(policy["proxy_docking"]["screening"]["min_rmsd"]),
                    "cpu": int(policy["proxy_docking"]["screening"]["cpu_per_run"]),
                    "pose_path": str(out_dir / pose_rel),
                }
                screening_tasks.append(task)
        screening_results = run_or_reuse_tasks(screening_tasks, max_workers, reuse_existing)
        for task, result in zip(screening_tasks, screening_results):
            pose_path = Path(task["pose_path"])
            mode_count = 0
            best_score = None
            all_scores: list[float] = []
            if result["status"] == "completed" and pose_path.is_file():
                mode_count, best_score, all_scores = score_from_pose_file(pose_path)
            screening_runs.append(
                {
                    "registry_id": task["registry_id"],
                    "pdb_id": task["pdb_id"],
                    "target": task["target"],
                    "seed": task["seed"],
                    "status": result["status"],
                    "exit_code": result["exit_code"],
                    "error": result["error"],
                    "pose_path": f"proxy_docking/screening/{task['registry_id']}_{task['pdb_id']}_seed{task['seed']}_poses.pdbqt",
                    "pose_sha256": sha256_file(pose_path) if pose_path.is_file() else None,
                    "reused_existing_pose": bool(result.get("reused_existing_pose", False)),
                    "mode_count": mode_count,
                    "best_vina_score_kcal_per_mol": round(best_score, 3) if best_score is not None else None,
                    "all_mode_scores_kcal_per_mol": [round(value, 3) for value in all_scores],
                    "energies": [[round(value, 6) for value in row] for row in result.get("energies", [])],
                    "energies_unavailable_on_reuse": bool(result.get("reused_existing_pose", False) and not result.get("energies")),
                    "command": vina_command_description(
                        task,
                        receptor_records[task["pdb_id"]]["files"]["proxy_pdbqt"],
                        f"proxy_docking/ligands/{task['registry_id']}.pdbqt",
                        f"proxy_docking/screening/{task['registry_id']}_{task['pdb_id']}_seed{task['seed']}_poses.pdbqt",
                    ),
                }
            )
        scoring_by_id: dict[str, dict[str, Any]] = {}
        for run in screening_runs:
            if run["status"] == "completed":
                scoring_by_id.setdefault(run["registry_id"], {})[run["pdb_id"]] = run
        screening_best: dict[str, dict[str, Any]] = {}
        for entry in screening_entries:
            rid = entry["registry_id"]
            target_runs = scoring_by_id.get(rid, {})
            bace1_run = target_runs.get("7D2V")
            bace2_run = target_runs.get("7D5B")
            complete = bool(bace1_run and bace2_run and bace1_run["best_vina_score_kcal_per_mol"] is not None and bace2_run["best_vina_score_kcal_per_mol"] is not None)
            if complete:
                b1 = float(bace1_run["best_vina_score_kcal_per_mol"])
                b2 = float(bace2_run["best_vina_score_kcal_per_mol"])
                delta = round(b2 - b1, 3)
                priority = round(
                    float(entry["property_triage_score"])
                    + 0.30 * ((b2 + 12.0) / 2.0)
                    + 0.15 * max(0.0, b2 - b1),
                    6,
                )
                screening_best[rid] = {
                    "registry_id": rid,
                    "source_name": entry["source_name"],
                    "full_inchikey": entry["full_inchikey"],
                    "property_triage_score": float(entry["property_triage_score"]),
                    "bace1_best_vina_score_kcal_per_mol": b1,
                    "bace2_best_vina_score_kcal_per_mol": b2,
                    "bace2_minus_bace1_delta": delta,
                    "confirmation_priority_score": priority,
                    "completed_both_targets": True,
                }
            else:
                screening_best[rid] = {
                    "registry_id": rid,
                    "source_name": entry["source_name"],
                    "full_inchikey": entry["full_inchikey"],
                    "property_triage_score": float(entry["property_triage_score"]),
                    "bace1_best_vina_score_kcal_per_mol": bace1_run["best_vina_score_kcal_per_mol"] if bace1_run else None,
                    "bace2_best_vina_score_kcal_per_mol": bace2_run["best_vina_score_kcal_per_mol"] if bace2_run else None,
                    "bace2_minus_bace1_delta": None,
                    "confirmation_priority_score": None,
                    "completed_both_targets": False,
                }
        screening_summary = {
            "performed": True,
            "runs_attempted": len(screening_runs),
            "runs_completed": sum(1 for run in screening_runs if run["status"] == "completed" and run["mode_count"] > 0),
            "runs_failed": sum(1 for run in screening_runs if run["status"] != "completed" or run["mode_count"] == 0),
            "compound_count": len(screening_entries),
            "ligand_preparation": ligand_records,
            "per_compound": screening_best,
        }
        eligible_confirmation = sorted(
            [item for item in screening_best.values() if item["completed_both_targets"]],
            key=lambda item: (item["confirmation_priority_score"], item["property_triage_score"], item["full_inchikey"]),
        )[: int(policy["ranking_policy"]["confirmation_cap"])]
        if run_confirmation and eligible_confirmation and eligible_confirmation:
            confirmation_performed = True
            confirmation_tasks = []
            for item in eligible_confirmation:
                rid = item["registry_id"]
                for pid, target_label in (("7D2V", "BACE1"), ("7D5B", "BACE2")):
                    for seed in policy["proxy_docking"]["confirmation"]["seeds"]:
                        pose_rel = f"proxy_docking/confirmation/{rid}_{pid}_seed{seed}_poses.pdbqt"
                        task = {
                            "task_id": f"confirmation_{rid}_{pid}_{seed}",
                            "registry_id": rid,
                            "pdb_id": pid,
                            "target": target_label,
                            "seed": int(seed),
                            "receptor": str(out_dir / receptor_records[pid]["files"]["proxy_pdbqt"]),
                            "ligand": str(out_dir / f"proxy_docking/ligands/{rid}.pdbqt"),
                            "center": boxes["targets"][pid]["center_angstrom"],
                            "box_size": boxes["targets"][pid]["size_angstrom"],
                            "exhaustiveness": int(policy["proxy_docking"]["confirmation"]["exhaustiveness"]),
                            "n_poses": int(policy["proxy_docking"]["confirmation"]["n_poses"]),
                            "min_rmsd": float(policy["proxy_docking"]["confirmation"]["min_rmsd"]),
                            "cpu": int(policy["proxy_docking"]["confirmation"]["cpu_per_run"]),
                            "pose_path": str(out_dir / pose_rel),
                        }
                        confirmation_tasks.append(task)
            confirmation_results = run_or_reuse_tasks(confirmation_tasks, max_workers, reuse_existing)
            for task, result in zip(confirmation_tasks, confirmation_results):
                pose_path = Path(task["pose_path"])
                mode_count = 0
                best_score = None
                all_scores: list[float] = []
                if result["status"] == "completed" and pose_path.is_file():
                    mode_count, best_score, all_scores = score_from_pose_file(pose_path)
                confirmation_runs.append(
                    {
                        "registry_id": task["registry_id"],
                        "pdb_id": task["pdb_id"],
                        "target": task["target"],
                        "seed": task["seed"],
                        "status": result["status"],
                        "exit_code": result["exit_code"],
                        "error": result["error"],
                        "pose_path": f"proxy_docking/confirmation/{task['registry_id']}_{task['pdb_id']}_seed{task['seed']}_poses.pdbqt",
                        "pose_sha256": sha256_file(pose_path) if pose_path.is_file() else None,
                        "reused_existing_pose": bool(result.get("reused_existing_pose", False)),
                        "mode_count": mode_count,
                        "best_vina_score_kcal_per_mol": round(best_score, 3) if best_score is not None else None,
                        "all_mode_scores_kcal_per_mol": [round(value, 3) for value in all_scores],
                        "energies": [[round(value, 6) for value in row] for row in result.get("energies", [])],
                        "energies_unavailable_on_reuse": bool(result.get("reused_existing_pose", False) and not result.get("energies")),
                        "command": vina_command_description(
                            task,
                            receptor_records[task["pdb_id"]]["files"]["proxy_pdbqt"],
                            f"proxy_docking/ligands/{task['registry_id']}.pdbqt",
                            f"proxy_docking/confirmation/{task['registry_id']}_{task['pdb_id']}_seed{task['seed']}_poses.pdbqt",
                        ),
                    }
                )
            for item in eligible_confirmation:
                rid = item["registry_id"]
                entry = next(e for e in screening_entries if e["registry_id"] == rid)
                by_target: dict[str, list[float]] = {"7D2V": [], "7D5B": []}
                for run in confirmation_runs:
                    if run["registry_id"] == rid and run["status"] == "completed" and run["best_vina_score_kcal_per_mol"] is not None:
                        by_target[run["pdb_id"]].append(float(run["best_vina_score_kcal_per_mol"]))
                all_complete = len(by_target["7D2V"]) == len(policy["proxy_docking"]["confirmation"]["seeds"]) and len(by_target["7D5B"]) == len(policy["proxy_docking"]["confirmation"]["seeds"])
                med = {}
                for pid in ("7D2V", "7D5B"):
                    vals = sorted(by_target[pid])
                    if vals:
                        n = len(vals)
                        med[pid] = vals[n // 2] if n % 2 else (vals[n // 2 - 1] + vals[n // 2]) / 2.0
                    else:
                        med[pid] = None
                priority = None
                if med["7D2V"] is not None and med["7D5B"] is not None:
                    b2_vals = sorted(by_target["7D5B"])
                    score_range = (max(b2_vals) - min(b2_vals)) if len(b2_vals) > 1 else 0.0
                    priority = round(
                        float(entry["property_triage_score"])
                        + 0.30 * ((med["7D5B"] + 12.0) / 2.0)
                        + 0.15 * max(0.0, med["7D5B"] - med["7D2V"])
                        + 0.10 * score_range,
                        6,
                    )
                confirmation_summary.append(
                    {
                        "registry_id": rid,
                        "source_name": entry["source_name"],
                        "full_inchikey": entry["full_inchikey"],
                        "property_triage_score": float(entry["property_triage_score"]),
                        "seeds_completed_bace1": len(by_target["7D2V"]),
                        "seeds_completed_bace2": len(by_target["7D5B"]),
                        "all_seeds_complete_both_targets": all_complete,
                        "median_bace1_vina_score_kcal_per_mol": round(med["7D2V"], 3) if med["7D2V"] is not None else None,
                        "median_bace2_vina_score_kcal_per_mol": round(med["7D5B"], 3) if med["7D5B"] is not None else None,
                        "bace2_minus_bace1_median_delta": round(med["7D5B"] - med["7D2V"], 3) if med["7D5B"] is not None and med["7D2V"] is not None else None,
                        "bace2_seed_score_range": round(score_range, 3) if med["7D5B"] is not None else None,
                        "procurement_priority_score": priority,
                    }
                )
            entry_by_id = {entry["registry_id"]: entry for entry in screening_entries}
            procurement_summary = sorted(
                [
                    item
                    for item in confirmation_summary
                    if item["procurement_priority_score"] is not None
                    and int(entry_by_id[item["registry_id"]]["pains_alerts"]) == 0
                ],
                key=lambda item: (item["procurement_priority_score"], item["property_triage_score"], item["full_inchikey"]),
            )[: int(policy["ranking_policy"]["procurement_cap"])]
        elif eligible_confirmation:
            confirmation_summary = []
    else:
        screening_summary = {
            "performed": False,
            "reason": "receptor preparation failed or proxy redocking did not yield poses on both targets; fail closed",
            "runs_attempted": 0,
            "runs_completed": 0,
            "runs_failed": 0,
        }

    proxy_actual_runs = (
        (len(native_runs) if native_runs else 0)
        + len(screening_runs)
        + len(confirmation_runs)
    )
    proxy_completed_runs = sum(
        1
        for run in list(native_runs) + list(screening_runs) + list(confirmation_runs)
        if run["status"] == "completed" and run.get("mode_count", 1) > 0
    )
    proxy_failed_runs = proxy_actual_runs - proxy_completed_runs
    all_run_records = list(native_runs) + list(screening_runs) + list(confirmation_runs)
    reused_pose_runs = sum(1 for run in all_run_records if bool(run.get("reused_existing_pose", False)))
    fresh_vina_runs = len(all_run_records) - reused_pose_runs
    proxy_control_passed = bool(proxy_acceptance)
    diagnostic_status = (
        DIAGNOSTIC_AFTER_FAILED_PROXY_CONTROL
        if not proxy_control_passed
        else "proxy_control_passed_native_gate_unresolved"
    )
    panel_flags = {
        "panel_type": "assay_calibration_panel",
        "commercial_availability_verified": False,
        "vendor_quote_and_identity_purity_review_required": True,
        "animal_ready": False,
        "diagnostic_status": diagnostic_status,
        "decision_grade": False,
        "candidate_promotion_allowed": False,
        "proxy_control_passed": proxy_control_passed,
        "historical_native_execution_rule_satisfied": False,
        "candidate_proxy_results_decision_grade": False,
    }
    if isinstance(screening_summary, dict):
        screening_summary["diagnostic_status"] = diagnostic_status
        screening_summary["decision_grade"] = False
        screening_summary["candidate_promotion_allowed"] = False
        screening_summary["proxy_control_passed"] = proxy_control_passed
    confirmation_summary = [
        {**item, "diagnostic_status": diagnostic_status, "decision_grade": False, "candidate_promotion_allowed": False}
        for item in confirmation_summary
    ]
    procurement_summary = [
        {
            **item,
            "panel_type": "assay_calibration_panel",
            "diagnostic_status": diagnostic_status,
            "decision_grade": False,
            "candidate_promotion_allowed": False,
            "commercial_availability_verified": False,
            "vendor_quote_and_identity_purity_review_required": True,
            "animal_ready": False,
        }
        for item in procurement_summary
    ]
    result = {
        "schema": f"{SCHEMA}-proxy-docking-results/1",
        "date": DATE,
        "wave": WAVE,
        "lane_name": "exploratory_proxy_docking_not_validated_native_redocking",
        "explicit_label": "proxy_redocking",
        "status": "proxy_redocking_completed_not_native_gate_cleared" if receptors_ready and native_runs else "proxy_redocking_failed_closed",
        "diagnostic_status": diagnostic_status,
        "decision_grade": False,
        "candidate_promotion_allowed": False,
        "proxy_control_passed": proxy_control_passed,
        "historical_native_execution_rule_satisfied": False,
        "candidate_proxy_results_decision_grade": False,
        "historical_native_execution_rule": "either-side failure on either target => stop and do not interpret or promote candidates; completed exploratory candidate outputs after a failed proxy control are retained only as diagnostic_after_failed_proxy_control",
        "native_gate_cleared": False,
        "native_gate_status": "BACE2_EXPERIMENTAL_STATE_GEOMETRY_COMPLETE_PREPARATION_BLOCKED; 19 blockers remain unresolved; 0 eligible native states",
        "claim_flags": {
            "proxy_redocking_is_validated_native_redocking": False,
            "native_gate_cleared": False,
            "proxy_control_passed": proxy_control_passed,
            "historical_native_execution_rule_satisfied": False,
            "decision_grade": False,
            "candidate_promotion_allowed": False,
            "candidate_proxy_results_decision_grade": False,
            "vina_score_is_measured_affinity": False,
            "docking_score_is_experimental_affinity": False,
            "docking_score_alone_promotes_candidate": False,
            "biological_efficacy_claimed": False,
            "animal_dosing_readiness_claimed": False,
        },
        "toolchain_versions": {
            "original_observed_docking_toolchain": dict(ORIGINAL_TOOLCHAIN_VERSIONS),
            "original_observed_note": "versions observed during initial Wave22 proxy-docking pose generation; committed pose files were retained and Vina was not executed in the final reuse rebuild",
            "current_rebuild_observation": {
                "python_series_pin": PYTHON_SERIES_PIN,
                "receptor_preparation_tools_executed_in_this_rebuild": bool(receptors_ready),
                "vina_executed_for_pose_generation_in_this_rebuild": fresh_vina_runs > 0,
                "vina_runs_executed_in_this_rebuild": fresh_vina_runs,
                "reused_pose_runs_in_this_rebuild": reused_pose_runs,
                "actual_interpreter_patch_version_recorded_in": "noncanonical adjacent <dossier>.observed_runtime.json",
            },
        },
        "receptor_origin_and_repairs": receptor_records,
        "receptors_ready": receptors_ready,
        "boxes": boxes,
        "box_source_sha256": sha256_file(box_source),
        "native_ligand_inputs": {
            pid: {
                "path": PROXY_NATIVE_PDBQT[pid],
                "sha256": sha256_file(REPO_ROOT / PROXY_NATIVE_PDBQT[pid]),
            }
            for pid in ("7D2V", "7D5B")
        },
        "native_redocking": {
            "label": "proxy_redocking_not_validated_native_redocking",
            "runs_attempted": len(native_runs),
            "runs_completed": sum(1 for run in native_runs if run["status"] == "completed" and run.get("mode_count", 0) > 0),
            "runs_failed": sum(1 for run in native_runs if run["status"] != "completed" or run.get("mode_count", 0) == 0),
            "seeds": policy["proxy_docking"]["native_redocking"]["seeds"],
            "exhaustiveness": policy["proxy_docking"]["native_redocking"]["exhaustiveness"],
            "n_poses": policy["proxy_docking"]["native_redocking"]["n_poses"],
            "min_rmsd": policy["proxy_docking"]["native_redocking"]["min_rmsd"],
            "per_target_summary": native_summary,
            "proxy_redocking_acceptance_under_existing_criteria": proxy_acceptance,
            "acceptance_label_if_true": "proxy_redocking_acceptance_under_existing_criteria_not_validated_native_redocking",
            "runs": native_runs,
        },
        "candidate_screening": {
            "label": "exploratory_proxy_screening_diagnostic_after_failed_proxy_control_not_measured_affinity",
            "diagnostic_status": diagnostic_status,
            "decision_grade": False,
            "candidate_promotion_allowed": False,
            "proxy_control_passed": proxy_control_passed,
            "screening_cap": int(policy["ranking_policy"]["screening_cap"]),
            "screening_seed": int(policy["proxy_docking"]["screening"]["seed"]),
            "exhaustiveness": int(policy["proxy_docking"]["screening"]["exhaustiveness"]),
            "n_poses": int(policy["proxy_docking"]["screening"]["n_poses"]),
            "min_rmsd": float(policy["proxy_docking"]["screening"]["min_rmsd"]),
            "summary": screening_summary,
            "runs": screening_runs,
        },
        "candidate_confirmation": {
            "label": "exploratory_proxy_four_seed_diagnostic_repeatability_after_failed_proxy_control_not_measured_affinity",
            "diagnostic_status": diagnostic_status,
            "decision_grade": False,
            "candidate_promotion_allowed": False,
            "proxy_control_passed": proxy_control_passed,
            "prose_name": "four-seed diagnostic repeatability (not validated confirmation)",
            "confirmation_cap": int(policy["ranking_policy"]["confirmation_cap"]),
            "seeds": policy["proxy_docking"]["confirmation"]["seeds"],
            "exhaustiveness": int(policy["proxy_docking"]["confirmation"]["exhaustiveness"]),
            "n_poses": int(policy["proxy_docking"]["confirmation"]["n_poses"]),
            "min_rmsd": float(policy["proxy_docking"]["confirmation"]["min_rmsd"]),
            "performed": confirmation_performed,
            "summary": confirmation_summary,
            "runs": confirmation_runs,
        },
        "procurement_ranking": procurement_summary,
        "assay_calibration_panel": {
            **panel_flags,
            "no_purchase_made": True,
            "not_validated_eye_drug_candidates": True,
            "note": "Reframed as an assay calibration/control panel after failed proxy control; never animal-ready and not new validated eye-drug candidates",
        },
        "actual_proxy_docking_runs": proxy_actual_runs,
        "completed_proxy_docking_runs": proxy_completed_runs,
        "failed_proxy_docking_runs": proxy_failed_runs,
        "reused_existing_pose_runs_in_this_rebuild": reused_pose_runs,
        "vina_runs_executed_in_this_rebuild": fresh_vina_runs,
        "historical_wave12_planned_native_runs": 80,
        "historical_wave12_actual_native_runs": 0,
        "run_count_semantics": "proxy-lane counts are separate from the historical Wave12 80 planned verubecestat native configurations and 0 actual runs",
    }
    return result


def load_or_copy_docking_results(
    out_dir: Path,
    docking_results_path: Path | None,
    policy: dict[str, Any],
) -> dict[str, Any] | None:
    canonical = REPO_ROOT / OUT_REL / "proxy_docking_results.json"
    path = docking_results_path
    if path is None:
        candidate = out_dir / "proxy_docking_results.json"
        if candidate.is_file():
            path = candidate
        elif out_dir.resolve() != (REPO_ROOT / OUT_REL).resolve() and canonical.is_file():
            path = canonical
        else:
            path = None
    if path is None or not Path(path).is_file():
        return None
    path = Path(path)
    result = strict_json_load(path)
    source_root = path.parent
    if source_root.resolve() != out_dir.resolve():
        source_proxy = source_root / "proxy_docking"
        target_proxy = out_dir / "proxy_docking"
        if source_proxy.is_dir():
            if target_proxy.exists():
                shutil.rmtree(target_proxy)
            shutil.copytree(source_proxy, target_proxy)
        target_file = out_dir / "proxy_docking_results.json"
        shutil.copy2(path, target_file)
    return result


def procurement_literature_fields(entry: dict[str, Any]) -> dict[str, str]:
    info = LITERATURE_ROLES.get(entry["source_name"], {"role": "no curated literature role asserted here; requires future assay", "citations": []})
    return {
        "literature_role": info["role"],
        "literature_citations": ";".join(info["citations"]),
        "measured_activity_claim_status": "requires_future_assay",
    }


def procurement_panel_fields(docking_results: dict[str, Any] | None) -> dict[str, str]:
    if docking_results:
        diagnostic_status = docking_results.get("diagnostic_status", DIAGNOSTIC_AFTER_FAILED_PROXY_CONTROL)
        proxy_control_passed = bool(docking_results.get("proxy_control_passed", False))
    else:
        diagnostic_status = "property_only_lower_confidence_no_proxy_control"
        proxy_control_passed = False
    return {
        "panel_type": "assay_calibration_panel",
        "diagnostic_status": diagnostic_status,
        "decision_grade": "false",
        "proxy_control_passed": fmt_bool(proxy_control_passed),
        "historical_native_execution_rule_satisfied": "false",
        "candidate_proxy_results_decision_grade": "false",
        "candidate_promotion_allowed": "false",
        "commercial_availability_verified": "false",
        "vendor_quote_and_identity_purity_review_required": "true",
        "animal_ready": "false",
    }


def build_procurement_rows(
    ranked_rows: list[dict[str, Any]],
    docking_results: dict[str, Any] | None,
    policy: dict[str, Any],
) -> tuple[list[dict[str, Any]], str]:
    cap = int(policy["ranking_policy"]["procurement_cap"])
    ranked_by_id = {row["registry_id"]: row for row in ranked_rows}
    rows: list[dict[str, Any]] = []
    panel_fields = procurement_panel_fields(docking_results)
    purchase_hypothesis = "commercial purchase hypothesis for an inexpensive biochemical assay calibration/control panel (recombinant BACE2 concentration-response with BACE1 counter-screen); not animal-ready; not a validated eye-drug candidate"
    if docking_results and docking_results.get("procurement_ranking"):
        tier = docking_results.get("diagnostic_status", DIAGNOSTIC_AFTER_FAILED_PROXY_CONTROL)
        screening_per_compound = docking_results.get("candidate_screening", {}).get("summary", {}).get("per_compound", {})
        selected = []
        for item in docking_results["procurement_ranking"]:
            entry = ranked_by_id.get(item["registry_id"])
            if entry is None:
                continue
            if int(entry["pains_alerts"]) != 0:
                continue
            selected.append((item, entry))
            if len(selected) >= cap:
                break
        for rank, (item, entry) in enumerate(selected, start=1):
            screening_item = screening_per_compound.get(item["registry_id"], {})
            rows.append(
                {
                    **panel_fields,
                    **procurement_literature_fields(entry),
                    "procurement_rank": rank,
                    "registry_id": entry["registry_id"],
                    "source_name": entry["source_name"],
                    "source_inventory": entry["source_inventory"],
                    "source_role": entry["source_role"],
                    "full_inchikey": entry["full_inchikey"],
                    "original_smiles": entry["original_smiles"],
                    "canonical_isomeric_smiles": entry["canonical_isomeric_smiles"],
                    "stereo_status": entry["stereo_status"],
                    "protonation_status": entry["protonation_status"],
                    "tautomer_status": entry["tautomer_status"],
                    "mw": entry["mw"],
                    "clogp": entry["clogp"],
                    "tpsa": entry["tpsa"],
                    "hbd": entry["hbd"],
                    "hba": entry["hba"],
                    "rotatable_bonds": entry["rotatable_bonds"],
                    "pains_alerts": entry["pains_alerts"],
                    "brenk_alerts": entry["brenk_alerts"],
                    "bace_ref_max_tanimoto": entry["bace_ref_max_tanimoto"],
                    "bace_ref_nearest": entry["bace_ref_nearest"],
                    "ophthalmic_envelope_dist": entry["ophthalmic_envelope_dist"],
                    "property_triage_score": entry["property_triage_score"],
                    "triage_rank": entry["triage_rank"],
                    "docking_evidence_tier": tier,
                    "proxy_screening_bace1_best_vina_score_kcal_per_mol": screening_item.get("bace1_best_vina_score_kcal_per_mol"),
                    "proxy_screening_bace2_best_vina_score_kcal_per_mol": screening_item.get("bace2_best_vina_score_kcal_per_mol"),
                    "proxy_confirmation_bace1_median_vina_score_kcal_per_mol": item.get("median_bace1_vina_score_kcal_per_mol"),
                    "proxy_confirmation_bace2_median_vina_score_kcal_per_mol": item.get("median_bace2_vina_score_kcal_per_mol"),
                    "proxy_confirmation_bace2_minus_bace1_median_delta": item.get("bace2_minus_bace1_median_delta"),
                    "bace2_seed_score_range": item.get("bace2_seed_score_range"),
                    "procurement_priority_score": item.get("procurement_priority_score"),
                    "purchase_hypothesis": purchase_hypothesis,
                    "allowed_claim_scope": "in_silico_triage_and_assay_calibration_panel_hypothesis_only_not_animal_ready",
                }
            )
    else:
        tier = "property_only_lower_confidence"
        eligible = [row for row in ranked_rows if row["docking_eligible"] == "true" and int(row["pains_alerts"]) == 0]
        for rank, entry in enumerate(eligible[:cap], start=1):
            rows.append(
                {
                    **panel_fields,
                    **procurement_literature_fields(entry),
                    "procurement_rank": rank,
                    "registry_id": entry["registry_id"],
                    "source_name": entry["source_name"],
                    "source_inventory": entry["source_inventory"],
                    "source_role": entry["source_role"],
                    "full_inchikey": entry["full_inchikey"],
                    "original_smiles": entry["original_smiles"],
                    "canonical_isomeric_smiles": entry["canonical_isomeric_smiles"],
                    "stereo_status": entry["stereo_status"],
                    "protonation_status": entry["protonation_status"],
                    "tautomer_status": entry["tautomer_status"],
                    "mw": entry["mw"],
                    "clogp": entry["clogp"],
                    "tpsa": entry["tpsa"],
                    "hbd": entry["hbd"],
                    "hba": entry["hba"],
                    "rotatable_bonds": entry["rotatable_bonds"],
                    "pains_alerts": entry["pains_alerts"],
                    "brenk_alerts": entry["brenk_alerts"],
                    "bace_ref_max_tanimoto": entry["bace_ref_max_tanimoto"],
                    "bace_ref_nearest": entry["bace_ref_nearest"],
                    "ophthalmic_envelope_dist": entry["ophthalmic_envelope_dist"],
                    "property_triage_score": entry["property_triage_score"],
                    "triage_rank": entry["triage_rank"],
                    "docking_evidence_tier": tier,
                    "proxy_screening_bace1_best_vina_score_kcal_per_mol": "",
                    "proxy_screening_bace2_best_vina_score_kcal_per_mol": "",
                    "proxy_confirmation_bace1_median_vina_score_kcal_per_mol": "",
                    "proxy_confirmation_bace2_median_vina_score_kcal_per_mol": "",
                    "proxy_confirmation_bace2_minus_bace1_median_delta": "",
                    "bace2_seed_score_range": "",
                    "procurement_priority_score": entry["property_triage_score"],
                    "purchase_hypothesis": purchase_hypothesis,
                    "allowed_claim_scope": "in_silico_triage_and_assay_calibration_panel_hypothesis_only_not_animal_ready",
                }
            )
    return rows, tier


PROCUREMENT_FIELDS = [
    "procurement_rank",
    "registry_id",
    "source_name",
    "source_inventory",
    "source_role",
    "full_inchikey",
    "original_smiles",
    "canonical_isomeric_smiles",
    "stereo_status",
    "protonation_status",
    "tautomer_status",
    "mw",
    "clogp",
    "tpsa",
    "hbd",
    "hba",
    "rotatable_bonds",
    "pains_alerts",
    "brenk_alerts",
    "bace_ref_max_tanimoto",
    "bace_ref_nearest",
    "ophthalmic_envelope_dist",
    "property_triage_score",
    "triage_rank",
    "docking_evidence_tier",
    "proxy_screening_bace1_best_vina_score_kcal_per_mol",
    "proxy_screening_bace2_best_vina_score_kcal_per_mol",
    "proxy_confirmation_bace1_median_vina_score_kcal_per_mol",
    "proxy_confirmation_bace2_median_vina_score_kcal_per_mol",
    "proxy_confirmation_bace2_minus_bace1_median_delta",
    "bace2_seed_score_range",
    "procurement_priority_score",
    "purchase_hypothesis",
    "allowed_claim_scope",
    "panel_type",
    "diagnostic_status",
    "decision_grade",
    "proxy_control_passed",
    "historical_native_execution_rule_satisfied",
    "candidate_proxy_results_decision_grade",
    "candidate_promotion_allowed",
    "commercial_availability_verified",
    "vendor_quote_and_identity_purity_review_required",
    "animal_ready",
    "literature_role",
    "literature_citations",
    "measured_activity_claim_status",
]


def external_resources_document(policy: dict[str, Any]) -> dict[str, Any]:
    return {
        "schema": f"{SCHEMA}-external-resources/1",
        "date": DATE,
        "wave": WAVE,
        "actual_state": policy["external_model_status"],
        "claim_flags": {
            "hosted_inference_executed_in_this_wave": False,
            "predicted_affinity_is_measured_affinity": False,
            "biohub_esmfold2_hypotheses_are_unvalidated": True,
            "sibling_repo_files_copied": False,
            "credentials_or_repo_secrets_required": False,
        },
        "optional_colab_intake_export": {
            "manual_opt_in": True,
            "nvidia_boltz2": "optional external output intake only; no saved live inference for this campaign; not executed by this wave",
            "omtx": "optional external output intake only; no saved live inference for this campaign; not executed by this wave",
            "automatic_retries": False,
            "unexpected_cost_guard": "user-triggered cells only; no paid endpoints are called by the committed pipeline",
        },
    }


def build_laboratory_handoff(policy: dict[str, Any]) -> str:
    roles = [
        ("NB-360", "literature dual BACE1/BACE2 inhibitor and PMEL/hair-depigmentation positive control", "https://doi.org/10.1038/srep21917"),
        ("CNP520 / umibecestat", "BACE1-selective pigmentation-sparing comparator", "https://doi.org/10.15252/emmm.201809316 ; https://doi.org/10.1021/acs.jmedchem.1c01300"),
        ("compound6", "exact paired BACE1/BACE2 structural control; no pigmentation role inferred", "no pigmentation role inferred here; measured activity requires future assay"),
        ("verubecestat", "exact paired structural control; no selectivity inference from proxy scores", "measured activity/selectivity requires future assay"),
    ]
    lines = [
        "# Wave 22 laboratory handoff — assay calibration/control panel and staged ocular path",
        "",
        "**Status: `diagnostic_after_failed_proxy_control` — diagnostic only after a failed proxy control.** The historical native receptor gate remains UNSATISFIED and all 19 Wave13 blockers remain unresolved. Candidate screening, four-seed diagnostic repeatability and the panel below were retained as exploratory artifacts; `decision_grade=false`, `candidate_promotion_allowed=false`. No compound was purchased. No animal dose or animal-ready claim is made.",
        "",
        "## Assay calibration/control panel",
        "",
        "This is an **assay_calibration_panel**, not a set of new validated eye-drug candidates. `commercial_availability_verified=false`; `vendor_quote_and_identity_purity_review_required=true`; `animal_ready=false`. Literature roles are context only; measured activity and selectivity must come from future assays.",
        "",
        "| Compound | Literature context / control role | Citations |",
        "|---|---|---|",
    ]
    for name, role, cites in roles:
        lines.append(f"| {name} | {role} | {cites} |")
    lines += [
        "",
        "## Low-budget staged sequence",
        "",
        "1. **Vendor/QC:** verify identity, purity and certificates for the panel; obtain quotes before purchase (no purchase has been made).",
        "2. **Recombinant BACE2/BACE1 concentration-response:** run recombinant enzyme concentration-response assays with BACE1 counter-screen and include interference, aggregation/detergent-sensitivity and aspartyl-protease control checks. A computational score is not measured affinity.",
        "3. **Pigmented-cell PMEL/melanin/viability/washout:** use pigmented cells with PMEL, melanin content, viability and washout readouts, plus BACE2-dependence controls. Do not treat a proxy score or literature role as demonstrated pigmentation activity.",
        "4. **Primary adult human iris stromal melanocytes or human iris organ culture:** only after biochemical and pigmented-cell signal; use qualified providers and appropriate donor consent/ethics for human tissue.",
        "5. **Formulation/exposure/melanin-binding/ocular tolerance:** evaluate formulation compatibility, exposure, melanin binding and ocular tolerance. OECD TG437 (BCOP) and TG438 (ICE) are acute corneal irritation assays, **not iris efficacy assays**.",
        "6. **IACUC-approved in vivo study with ARRIVE/3Rs:** only after earlier gates; use species-appropriate ocular plan, IACUC/ethics approval, ARRIVE reporting and NC3Rs 3Rs. No animal dose is derived from this computation; require qualified providers for tissue/animal work.",
        "",
        "## Interpretation cautions",
        "",
        "- Species differences matter; rodent, rabbit, non-human primate and human ocular responses are not interchangeable.",
        "- Reversibility may be slow or uncertain; washout and durability require direct measurement.",
        "- Gross iris color is not an adequate early endpoint by itself; use molecular, cellular and pigment readouts before relying on appearance.",
        "- BCOP OECD TG437 and ICE TG438 are acute corneal irritation tests, not iris efficacy or pigmentation assays.",
        "- No direct animal dosing, animal-ready status, efficacy, safety, selectivity, clinical or human-use claim follows from the computation.",
        "",
        "## Authoritative citations",
        "",
    ]
    for label, url in LAB_HANDOFF_CITATIONS:
        lines.append(f"- {label}: {url}")
    handoff_cfg = policy.get("proxy_docking", {}).get("laboratory_handoff", {})
    if handoff_cfg.get("required_citations"):
        for url in handoff_cfg["required_citations"]:
            if url not in [item[1] for item in LAB_HANDOFF_CITATIONS]:
                lines.append(f"- Required citation: {url}")
    lines.append("")
    return "\n".join(lines)


def build_report(
    count_info: dict[str, Any],
    ranked_rows: list[dict[str, Any]],
    duplicates: list[dict[str, Any]],
    procurement_rows: list[dict[str, Any]],
    procurement_tier: str,
    docking_results: dict[str, Any] | None,
    policy: dict[str, Any],
) -> str:
    counts = count_info["counts"]
    source_counts = count_info["source_counts"]
    selected = [row for row in ranked_rows if row["docking_screening_selected"] == "true"]
    diagnostic_status = (
        docking_results.get("diagnostic_status", DIAGNOSTIC_AFTER_FAILED_PROXY_CONTROL)
        if docking_results
        else "property_only_lower_confidence_no_proxy_control"
    )
    proxy_control_passed = bool(docking_results.get("proxy_control_passed", False)) if docking_results else False
    lines = [
        "# Wave 22 — BACE compound triage and Colab route",
        "",
        "> **Historical native gate remains UNSATISFIED; the proxy redocking control failed.** The historical execution rule requires both targets and all seeds to pass; proxy redocking acceptance is `false`. All candidate screening, four-seed diagnostic repeatability and the assay calibration/control panel below were produced after this failed proxy control and are **`diagnostic_after_failed_proxy_control`**: `decision_grade=false`, `candidate_promotion_allowed=false`, `proxy_control_passed=false`, `historical_native_execution_rule_satisfied=false`, `candidate_proxy_results_decision_grade=false`. All 19 Wave13 blockers remain unresolved; no native gate was cleared. Vina scores are diagnostic scoring-function values, never measured affinity.",
        "",
        "AI-assisted computational triage of existing SMILES-bearing inventories. No compound was purchased, no wet-lab assay was run, and no animal was used. Computation prioritizes compounds; it does not establish biological efficacy or animal dosing readiness.",
        "",
        f"**Registry counts:** {counts['source_rows_total']} source rows -> {counts['unique_valid_structures']} unique valid structures by full InChIKey; {counts['duplicate_rows']} duplicate rows; {counts['missing_or_invalid_rows']} missing/invalid rows; {counts['docking_eligible_structures']} docking-eligible; {counts['docking_excluded_structures']} excluded from docking. Library rows: {counts['candidate_library_rows']}.",
        f"**Docking-eligibility exclusions:** {json.dumps(counts['exclusion_reason_counts'], sort_keys=True)}.",
        f"**Historical Wave 12 count preserved unchanged:** {policy['scope']['historical_wave12_planned_run_count']} planned verubecestat native configurations / {policy['scope']['historical_wave12_actual_run_count']} actual native runs. New proxy-lane runs are counted separately.",
        "",
        "## Source inventories and preservation",
        "",
    ]
    for key, info in source_counts.items():
        spec = next(item for item in policy["source_inventories"] if item["key"] == key)
        lines.append(
            f"- `{spec['path']}`: {info['rows']} rows, {info['valid']} valid rows, {info['duplicates']} duplicates, {info['missing_or_invalid']} missing/invalid; SHA-256 `{spec['sha256']}`."
        )
    lines += [
        "",
        "Original SMILES, source row numbers and source names are preserved in `candidate_library.csv`. No silent desalting, protonation/tautomer enumeration, stereo assignment, or biological-activity inheritance between structural neighbors was performed. Multi-component salts and unspecified-stereo structures are retained in the library but excluded from docking with explicit reasons.",
        "",
        "## Ranking policy (predeclared before docking outcomes)",
        "",
        f"Property triage score: `{policy['ranking_policy']['property_triage_score_formula']}`. Ties: property score, full InChIKey, registry id. Screening cap `{policy['ranking_policy']['screening_cap']}`, four-seed diagnostic repeatability cap `{policy['ranking_policy']['confirmation_cap']}`, calibration-panel cap `{policy['ranking_policy']['procurement_cap']}`. Screening selection requires `docking_eligible=true`; procurement/panel selection requires `pains_alerts=0` on both docked and fallback paths.",
        "",
        "The BACE-reference Tanimoto term is a structural-context heuristic only and never an activity inheritance claim. Vina scoring-function values in the proxy lane are not measured affinity and are never used alone for promotion.",
        "",
        "## Duplicates excluded",
        "",
    ]
    if duplicates:
        lines.append("| Duplicate source row | Name | Kept registry id | Kept source | InChIKey |")
        lines.append("|---|---|---|---|---|")
        for item in duplicates:
            lines.append(
                f"| {item['duplicate_source_inventory']}:{item['duplicate_source_row']} | {item['duplicate_source_name']} | {item['kept_registry_id']} | {item['kept_source_inventory']}:{item['kept_source_row']} | `{item['full_inchikey']}` |"
            )
    else:
        lines.append("None.")
    lines += [
        "",
        "## Property-ranked library and docking screening selection",
        "",
        "Top 15 valid structures in property-triage order:",
        "",
        "| Rank | Registry | Source name | Inventory | Score | MW | cLogP | TPSA | PAINS | BRENK | BACE-ref Tanimoto | Docking eligible | Screening selected |",
        "|---:|---|---|---|---:|---:|---:|---:|---:|---:|---:|---|---|",
    ]
    valid_ranked = [row for row in ranked_rows if row["parse_status"] == "ok"]
    for row in valid_ranked[:15]:
        lines.append(
            f"| {row['triage_rank']} | {row['registry_id']} | {row['source_name']} | {row['source_inventory']} | {row['property_triage_score']} | {row['mw']} | {row['clogp']} | {row['tpsa']} | {row['pains_alerts']} | {row['brenk_alerts']} | {row['bace_ref_max_tanimoto']} ({row['bace_ref_nearest']}) | {row['docking_eligible']} | {row['docking_screening_selected']} |"
        )
    lines += [
        "",
        f"Screening selection ({len(selected)} of cap {policy['ranking_policy']['screening_cap']}): " + ", ".join(f"{row['source_name']} ({row['registry_id']})" for row in selected) + ".",
        "",
        "## Exploratory proxy docking lane (not validated native redocking)",
        "",
        "The proxy lane explicitly uses repaired/proxy 7D2V/7D5B chain-A receptor states. All 19 Wave13 blockers, unmodeled gaps, 7D5B altloc A/B resolution and water choices remain limitations; `native_gate_cleared=false`. The lane is named `proxy_redocking` and is not `validated_native_redocking`. Required and native contact metrics are computed against the actual prepared proxy receptor heavy-atom coordinates (not raw mmCIF coordinates), with symmetry-aware maximization over the same ligand automorphisms used for RMSD.",
        "",
    ]
    if docking_results is None:
        lines.append("**Proxy docking was not executed in this dossier.** The panel below is property-only and labeled lower confidence.")
    else:
        rec = docking_results["receptor_origin_and_repairs"]
        lines.append("### Proxy receptor preparation")
        for pid, record in rec.items():
            repairs = record["repairs"]
            disp = repairs["retained_heavy_atom_displacements"]
            lines.append(
                f"- `{pid}` ({record['target']}): {record['status']}; raw `{record['origin']['raw_mmcif']}` SHA-256 `{record['origin']['raw_mmcif_sha256']}`; selected heavy-atom rows {record['origin']['selected_heavy_atom_rows']}; altloc residues {len(record['origin']['altloc_residues'])}; PDB2PQR rebuilt heavy atoms (excluding OXT) {repairs['rebuilt_missing_heavy_atom_count_excluding_oxt']}; OXT added {repairs['added_oxt_count']}; hydrogens {repairs['hydrogen_count']}; retained heavy atoms compared {disp['compared_heavy_atoms']}; moved >0.001 A {disp['moved_gt_0.001A_count']} (max {disp['max_displacement_angstrom']} A); receptor PDBQT atoms {record['receptor_pdbqt_atom_count']}. Waters excluded; gaps remain unmodeled; proxy repairs only."
            )
        native = docking_results["native_redocking"]
        lines += [
            "",
            "### Native-ligand proxy redocking control (66F)",
            "",
            f"Historical native execution rule: either-side failure => stop and do not interpret or promote candidates. Proxy control passed: `{str(proxy_control_passed).lower()}`. Runs attempted/completed/failed: {native['runs_attempted']}/{native['runs_completed']}/{native['runs_failed']} (2 targets x 4 seeds; exhaustiveness {native['exhaustiveness']}, n_poses {native['n_poses']}). Same-frame symmetry-aware heavy-atom RMSD cutoff 2.0 A; required catalytic contacts 6 per target at 4.0 A. Proxy acceptance under existing criteria: `{str(native['proxy_redocking_acceptance_under_existing_criteria']).lower()}`; `historical_native_execution_rule_satisfied=false`; this never clears the native gate.",
            "",
            "| Target | Runs completed | All seeds passed proxy criteria | Best RMSD (A) |",
            "|---|---:|---|---:|",
        ]
        for pid, summary in native["per_target_summary"].items():
            lines.append(
                f"| {pid} {summary['target']} | {summary['runs_completed']}/{summary['runs_attempted']} | {str(summary['all_seeds_passed_proxy_criteria']).lower()} | {summary['best_rmsd_angstrom_across_runs']} |"
            )
        lines += [
            "",
            "| Target | Seed | Modes | Best RMSD (A) | Required contacts (best-RMSD mode) | Passing modes | Proxy seed pass |",
            "|---|---:|---:|---:|---:|---:|---|",
        ]
        for run in native["runs"]:
            summary = run.get("summary", {})
            best_mode = summary.get("best_rmsd_mode") or {}
            lines.append(
                f"| {run['pdb_id']} | {run['seed']} | {summary.get('mode_count', 0)} | {summary.get('best_rmsd_angstrom')} | {best_mode.get('required_contacts_recovered')}/{best_mode.get('required_contacts_total')} | {len(summary.get('passing_mode_indices', []))} | {str(summary.get('seed_passed', False)).lower()} |"
            )
        lines += [
            "",
            "Per-seed detail is retained in `proxy_docking_results.json` with every mode, score, symmetry-aware RMSD, required-contact distance, native-contact recovery, reuse flag and pose SHA-256. All 64 retained pose sets were reused for this dossier rebuild; Vina was not executed during reuse, and per-run `reused_existing_pose=true` / `energies_unavailable_on_reuse=true` flags record that pose-total scores are derived from retained poses without inventing force-field components.",
            "",
        ]
        screening = docking_results["candidate_screening"]
        screening_summary = screening.get("summary", {})
        lines += [
            "### Candidate proxy screening — DIAGNOSTIC ONLY after failed proxy control",
            "",
            f"Label: `{screening.get('label')}`; diagnostic status `{screening.get('diagnostic_status')}`; `decision_grade=false`; `candidate_promotion_allowed=false`; `proxy_control_passed=false`; `historical_native_execution_rule_satisfied=false`; `candidate_proxy_results_decision_grade=false`.",
            "",
            f"Screening runs attempted/completed/failed: {screening_summary.get('runs_attempted', len(screening.get('runs', [])))}/{screening_summary.get('runs_completed', 0)}/{screening_summary.get('runs_failed', 0)}; compound count {screening_summary.get('compound_count', screening.get('screening_cap'))}; seed {screening.get('screening_seed', policy['proxy_docking']['screening']['seed'])}.",
            "",
        ]
        per_compound = screening_summary.get("per_compound", {})
        if per_compound:
            lines += [
                "| Registry | Name | BACE1 proxy Vina score | BACE2 proxy Vina score | BACE2-BACE1 delta | Diagnostic ranking score |",
                "|---|---|---:|---:|---:|---:|",
            ]
            for rid, item in sorted(per_compound.items(), key=lambda kv: (kv[1]["confirmation_priority_score"] is None, kv[1]["confirmation_priority_score"] or 0.0, kv[1]["full_inchikey"])):
                lines.append(
                    f"| {rid} | {item['source_name']} | {item['bace1_best_vina_score_kcal_per_mol']} | {item['bace2_best_vina_score_kcal_per_mol']} | {item['bace2_minus_bace1_delta']} | {item['confirmation_priority_score']} |"
                )
        confirmation = docking_results["candidate_confirmation"]
        lines += [
            "",
            f"### Four-seed diagnostic repeatability (cap {confirmation['confirmation_cap']}; not validated confirmation)",
            "",
            f"Label: `{confirmation.get('label')}`; prose name: four-seed diagnostic repeatability (not validated confirmation). Performed: `{str(confirmation['performed']).lower()}`; runs attempted {len(confirmation['runs'])}; diagnostic only after failed proxy control (`decision_grade=false`, `candidate_promotion_allowed=false`).",
            "",
        ]
        if confirmation["summary"]:
            lines += [
                "| Registry | Name | Seeds BACE1/BACE2 | Median BACE1 | Median BACE2 | Delta | Range | Diagnostic ranking score |",
                "|---|---|---:|---:|---:|---:|---:|---:|",
            ]
            for item in sorted(confirmation["summary"], key=lambda x: (x["procurement_priority_score"] is None, x["procurement_priority_score"] or 0.0, x["full_inchikey"])):
                lines.append(
                    f"| {item['registry_id']} | {item['source_name']} | {item['seeds_completed_bace1']}/{item['seeds_completed_bace2']} | {item['median_bace1_vina_score_kcal_per_mol']} | {item['median_bace2_vina_score_kcal_per_mol']} | {item['bace2_minus_bace1_median_delta']} | {item['bace2_seed_score_range']} | {item['procurement_priority_score']} |"
                )
        tool = docking_results.get("toolchain_versions", {})
        orig = tool.get("original_observed_docking_toolchain", {})
        cur = tool.get("current_rebuild_observation", {})
        lines += [
            "",
            f"New proxy-lane actual runs total: {docking_results['actual_proxy_docking_runs']} attempted ({docking_results['completed_proxy_docking_runs']} completed, {docking_results['failed_proxy_docking_runs']} failed); runs reused in final rebuild: {docking_results.get('reused_existing_pose_runs_in_this_rebuild')}; Vina runs executed in final rebuild: {docking_results.get('vina_runs_executed_in_this_rebuild')}. Original observed toolchain: {json.dumps(orig, sort_keys=True)}; current rebuild: {json.dumps(cur, sort_keys=True)}. Separate from historical Wave12 80 planned / 0 actual native runs.",
        ]
    lines += [
        "",
        "## Assay calibration/control panel (previously procurement shortlist)",
        "",
        f"Evidence tier: `{procurement_tier}`. **No purchase was made.** This table is a **`assay_calibration_panel`** limited to purchase hypotheses for inexpensive biochemical assay calibration/controls; `commercial_availability_verified=false`, `vendor_quote_and_identity_purity_review_required=true`, `animal_ready=false`. It is not a set of new validated eye-drug candidates. All rows carry `diagnostic_status={diagnostic_status}`, `decision_grade=false`, `candidate_promotion_allowed=false`, `proxy_control_passed=false`, `historical_native_execution_rule_satisfied=false`, `candidate_proxy_results_decision_grade=false`.",
        "",
        "| Rank | Registry | Name | Inventory | InChIKey | Score | Tier | Literature role | Purchase hypothesis |",
        "|---:|---|---|---|---|---:|---|---|---|",
    ]
    for row in procurement_rows:
        lines.append(
            f"| {row['procurement_rank']} | {row['registry_id']} | {row['source_name']} | {row['source_inventory']} | `{row['full_inchikey']}` | {row['procurement_priority_score']} | {row['docking_evidence_tier']} | {row.get('literature_role', '')} | {row['purchase_hypothesis']} |"
        )
    lines += [
        "",
        "## Laboratory handoff (separate receipted file)",
        "",
        "See [`laboratory_handoff.md`](laboratory_handoff.md) for the low-budget staged sequence, literature roles, interpretation cautions and authoritative citations. No direct animal dosing is derived from computation. BCOP OECD TG437 and ICE TG438 are acute corneal irritation assays, not iris efficacy. Require qualified providers for human tissue and animal work.",
        "",
        "## Staged handoff summary",
        "",
        "1. **Vendor/QC:** identity, purity, certificates and quotes; no purchase made.",
        "2. **Recombinant BACE2/BACE1 concentration-response:** plus interference/aggregation/aspartyl-protease controls; measured activity requires future assay.",
        "3. **Pigmented-cell PMEL/melanin/viability/washout:** plus BACE2-dependence controls.",
        "4. **Primary adult human iris stromal melanocytes or iris organ culture:** only after biochemical and cell signal; qualified providers/ethics required.",
        "5. **Formulation/exposure/melanin-binding/ocular tolerance:** BCOP OECD TG437 and ICE TG438 are acute corneal irritation assays, not iris efficacy.",
        "6. **IACUC-approved in vivo study with ARRIVE/3Rs:** only after earlier gates; species differences, slow/uncertain reversibility and gross iris color limitations apply. No animal dose or animal-ready claim.",
        "",
        "## External model/resource state",
        "",
        "- BioHub/CELLxGENE human iris expression evidence is reused only as committed transcript evidence (`analysis/bace-human-iris-expression-run-2026-12-17`); no new query was executed.",
        "- Prior local BioHub ESMFold2 BACE hypotheses (`analysis/bace-esmfold2-hypotheses-run-2026-12-17`) are reused only as unvalidated structural hypotheses (4/6 successful models, 0 eligible receptor states); confidence is not accuracy.",
        "- NVIDIA Boltz-2 and OMTx adapters exist in the sibling repository, but there is no saved live inference for this campaign and neither was executed by this wave. Predicted affinity is not measured. No credentials or sibling files were copied into this repository.",
        "",
        "## Claim boundaries",
        "",
        "No claim is made for biological efficacy, measured BACE inhibition/selectivity, PMEL, pigmentation, iris activity, reversibility, safety, animal dosing readiness, or clinical use. See `laboratory_handoff.md`, `external_resources.json`, `proxy_docking_results.json` and `receipt.json` for machine-readable claim flags and provenance.",
        "",
    ]
    return "\n".join(lines)


def provenance_documents(out_dir: Path, docking_results: dict[str, Any] | None, policy_sha: str) -> dict[str, bytes]:
    environment = {
        "schema": f"{SCHEMA}-environment/1",
        "date": DATE,
        "wave": WAVE,
        "python_series_pin": PYTHON_SERIES_PIN,
        "python_patch_version_in_canonical_outputs": False,
        "observed_runtime_note": "exact interpreter patch/platform is recorded only in the noncanonical adjacent <dossier>.observed_runtime.json; it is intentionally excluded from hashed canonical outputs for cross-patch byte-identical regeneration",
        "rdkit": ORIGINAL_TOOLCHAIN_VERSIONS["rdkit"],
        "toolchain_pins": dict(ORIGINAL_TOOLCHAIN_VERSIONS),
        "toolchain_note": "pinned versions observed during the original Wave22 proxy-docking pose generation; final dossier rebuild reused committed Vina poses and reran receptor preparation only",
        "docking_results_present": bool(docking_results),
        "credentials_used": False,
        "hosted_inference_used": False,
        "network_used_by_driver": False,
    }
    commands = {
        "schema": f"{SCHEMA}-commands/1",
        "date": DATE,
        "wave": WAVE,
        "offline_triage_generation": "python analysis/run_bace_compound_triage.py --execute",
        "proxy_docking_execution": "python analysis/run_bace_compound_triage.py --execute --run-proxy-docking --tool-bin <docking-tool-venv-bin>",
        "final_reuse_rebuild": "python analysis/run_bace_compound_triage.py --execute --run-proxy-docking --reuse-existing-docking --tool-bin <docking-tool-venv-bin> --max-workers 4",
        "offline_verification": "python analysis/verify_bace_compound_triage.py --offline --receipt-sha256 <release-receipt-sha256> --mutation-tests --json",
        "focused_tests": "python -B -m unittest analysis.test_bace_compound_triage -v",
        "policy_path": POLICY_REL,
        "policy_sha256": policy_sha,
        "docking_commands_recorded_in": "proxy_docking_results.json receptor_origin_and_repairs[*].commands, per-run command blocks, and reuse flags",
        "no_automatic_hosted_endpoint_retries": True,
    }
    return {
        "provenance/environment.json": json_bytes(environment),
        "provenance/commands.json": json_bytes(commands),
    }


def observed_runtime_document(docking_results: dict[str, Any] | None) -> dict[str, Any]:
    import importlib.metadata
    import platform

    def installed(distribution: str) -> str | None:
        try:
            return importlib.metadata.version(distribution)
        except Exception:
            return None

    try:
        import rdkit

        rdkit_version = rdkit.__version__
    except Exception:
        rdkit_version = None
    return {
        "schema": f"{SCHEMA}-observed-runtime/1",
        "canonical": False,
        "note": "Noncanonical observed runtime for this execution; excluded from dossier receipt and canonical byte-identical comparison. Exact interpreter patch is allowed to vary here.",
        "python_version": platform.python_version(),
        "python_implementation": platform.python_implementation(),
        "python_series": ".".join(platform.python_version_tuple()[:2]),
        "platform": platform.platform(),
        "rdkit": rdkit_version,
        "installed_docking_tool_distributions": {
            "vina": installed("vina"),
            "meeko": installed("meeko"),
            "pdb2pqr": installed("pdb2pqr"),
            "gemmi": installed("gemmi"),
        },
        "docking_results_present": bool(docking_results),
    }


def write_observed_runtime(out_dir: Path, docking_results: dict[str, Any] | None) -> Path:
    note_path = out_dir.parent / f"{out_dir.name}.observed_runtime.json"
    note_path.write_bytes(json_bytes(observed_runtime_document(docking_results)))
    return note_path


def build_receipt(
    out_dir: Path,
    policy: dict[str, Any],
    policy_sha: str,
    count_info: dict[str, Any],
    docking_results: dict[str, Any] | None,
    procurement_rows: list[dict[str, Any]],
    procurement_tier: str,
) -> dict[str, Any]:
    outputs: dict[str, Any] = {}
    for path in sorted(out_dir.rglob("*")):
        if not path.is_file():
            continue
        rel = path.relative_to(out_dir).as_posix()
        if rel == "receipt.json":
            continue
        outputs[rel] = {"bytes": path.stat().st_size, "sha256": sha256_file(path)}
    counts = count_info["counts"]
    source_hashes = {
        "analysis/run_bace_compound_triage.py": sha256_file(ANALYSIS_DIR / "run_bace_compound_triage.py"),
        "analysis/verify_bace_compound_triage.py": sha256_file(ANALYSIS_DIR / "verify_bace_compound_triage.py")
        if (ANALYSIS_DIR / "verify_bace_compound_triage.py").is_file()
        else None,
        "analysis/test_bace_compound_triage.py": sha256_file(ANALYSIS_DIR / "test_bace_compound_triage.py")
        if (ANALYSIS_DIR / "test_bace_compound_triage.py").is_file()
        else None,
        "analysis/bace-compound-triage-policy.json": policy_sha,
    }
    proxy_runs = docking_results["actual_proxy_docking_runs"] if docking_results else 0
    proxy_completed = docking_results["completed_proxy_docking_runs"] if docking_results else 0
    proxy_failed = docking_results["failed_proxy_docking_runs"] if docking_results else 0
    proxy_control_passed = bool(docking_results.get("proxy_control_passed", False)) if docking_results else False
    diagnostic_status = (
        docking_results.get("diagnostic_status", DIAGNOSTIC_AFTER_FAILED_PROXY_CONTROL)
        if docking_results
        else "property_only_lower_confidence_no_proxy_control"
    )
    status = (
        "BACE_COMPOUND_TRIAGE_DIAGNOSTIC_AFTER_FAILED_PROXY_CONTROL"
        if docking_results and docking_results.get("actual_proxy_docking_runs", 0) > 0 and not proxy_control_passed
        else "BACE_COMPOUND_TRIAGE_PROPERTY_ONLY_LOWER_CONFIDENCE"
    )
    receipt = {
        "schema": f"{SCHEMA}-receipt/1",
        "date": DATE,
        "wave": WAVE,
        "base_commit": BASE_COMMIT,
        "branch": BRANCH,
        "status": status,
        "script": "analysis/run_bace_compound_triage.py",
        "policy": POLICY_REL,
        "policy_sha256": policy_sha,
        "analysis_sources": source_hashes,
        "counts": counts,
        "source_counts": count_info["source_counts"],
        "source_inventory_sha256": {item["key"]: item["sha256"] for item in policy["source_inventories"]},
        "diagnostic_status": diagnostic_status,
        "decision_grade": False,
        "candidate_promotion_allowed": False,
        "proxy_control_passed": proxy_control_passed,
        "historical_native_execution_rule_satisfied": False,
        "candidate_proxy_results_decision_grade": False,
        "historical_native_execution_rule": "either-side failure on either target => stop and do not interpret or promote candidates",
        "assay_calibration_panel": {
            "panel_type": "assay_calibration_panel",
            "commercial_availability_verified": False,
            "vendor_quote_and_identity_purity_review_required": True,
            "animal_ready": False,
            "no_purchase_made": True,
            "not_validated_eye_drug_candidates": True,
            "diagnostic_status": diagnostic_status,
            "decision_grade": False,
            "candidate_promotion_allowed": False,
            "panel_rows": len(procurement_rows),
        },
        "laboratory_handoff": {
            "path": "laboratory_handoff.md",
            "generated_and_receipted": True,
            "citations_required": True,
        },
        "procurement_candidate_count": len(procurement_rows),
        "procurement_evidence_tier": procurement_tier,
        "procurement_panel_is_assay_calibration_panel": True,
        "docking": {
            "proxy_lane_name": "exploratory_proxy_docking_not_validated_native_redocking",
            "proxy_docking_executed": bool(docking_results and docking_results.get("actual_proxy_docking_runs", 0) > 0),
            "new_proxy_actual_docking_runs": proxy_runs,
            "new_proxy_completed_docking_runs": proxy_completed,
            "new_proxy_failed_docking_runs": proxy_failed,
            "native_redocking_runs_attempted": docking_results["native_redocking"]["runs_attempted"] if docking_results else 0,
            "candidate_screening_runs_attempted": docking_results["candidate_screening"]["summary"].get("runs_attempted", 0) if docking_results else 0,
            "candidate_confirmation_runs_attempted": len(docking_results["candidate_confirmation"]["runs"]) if docking_results else 0,
            "proxy_redocking_acceptance_under_existing_criteria": bool(docking_results and docking_results["native_redocking"]["proxy_redocking_acceptance_under_existing_criteria"]),
            "proxy_control_passed": proxy_control_passed,
            "historical_native_execution_rule_satisfied": False,
            "candidate_proxy_results_decision_grade": False,
            "decision_grade": False,
            "candidate_promotion_allowed": False,
            "diagnostic_status": diagnostic_status,
            "reused_existing_pose_runs_in_this_rebuild": docking_results.get("reused_existing_pose_runs_in_this_rebuild", 0) if docking_results else 0,
            "vina_runs_executed_in_this_rebuild": docking_results.get("vina_runs_executed_in_this_rebuild", 0) if docking_results else 0,
            "native_gate_cleared": False,
            "actual_runs_are_separate_from_historical_wave12": True,
            "proxy_results_path": "proxy_docking_results.json" if docking_results else None,
        },
        "historical_wave12": {
            "planned_native_configurations": 80,
            "actual_native_runs": 0,
            "meaning": "80 configurations for verubecestat alone: 2 targets x 5 protonation states x 2 water variants x 4 seeds; not 80 compounds",
            "preserved_unchanged": True,
        },
        "historical_preservation": {
            "historical_receipts": policy["historical_preservation"]["historical_receipts"],
            "all_historical_receipts_pinned_unchanged_by_verifier": True,
            "unified_historical_counts": {"runs": 14, "outputs": 85, "tracked_input_pins": 21},
        },
        "unified_wave_accounting": {
            "additive_compound_triage_receipt": True,
            "included_in_unified_numerical_wave_count": False,
            "existing_unified_counts_expected": {"runs": 14, "outputs": 85, "tracked_input_pins": 21},
            "unified_wave_receipt_counts_modified": False,
        },
        "claim_flags": {
            **policy["claim_flags"],
            "proxy_control_passed": proxy_control_passed,
            "historical_native_execution_rule_satisfied": False,
            "decision_grade": False,
            "candidate_promotion_allowed": False,
            "candidate_proxy_results_decision_grade": False,
        },
        "external_model_status": policy["external_model_status"],
        "expected_file_inventory": sorted(outputs.keys()),
        "outputs": outputs,
    }
    return receipt


def execute(out_dir: Path, run_docking: bool, tool_bin: Path | None, max_workers: int, docking_results_path: Path | None, no_docking: bool, reuse_existing: bool = False) -> dict[str, Any]:
    policy = load_policy(REPO_ROOT)
    policy_sha = sha256_file(REPO_ROOT / POLICY_REL)
    ranked_rows, duplicates, count_info = build_registry(REPO_ROOT, policy)
    out_dir.mkdir(parents=True, exist_ok=True)
    if run_docking:
        if tool_bin is None:
            raise ValueError("--run-proxy-docking requires --tool-bin pointing at the disposable docking venv bin directory")
        docking_results = run_proxy_docking(out_dir, tool_bin, ranked_rows, policy, max_workers=max_workers, reuse_existing=reuse_existing)
        (out_dir / "proxy_docking_results.json").write_bytes(json_bytes(docking_results))
    elif no_docking:
        if (out_dir / "proxy_docking_results.json").exists():
            (out_dir / "proxy_docking_results.json").unlink()
        if (out_dir / "proxy_docking").exists():
            shutil.rmtree(out_dir / "proxy_docking")
        docking_results = None
    else:
        docking_results = load_or_copy_docking_results(out_dir, docking_results_path, policy)

    library_rows = [clean_library_row(row) for row in sorted(ranked_rows, key=lambda item: item["registry_id"])]
    triage_rows = [clean_library_row(row) for row in ranked_rows]
    procurement_rows, procurement_tier = build_procurement_rows(ranked_rows, docking_results, policy)
    (out_dir / "candidate_library.csv").write_bytes(csv_bytes(LIBRARY_FIELDS, library_rows))
    (out_dir / "triage_ranked.csv").write_bytes(csv_bytes(LIBRARY_FIELDS, triage_rows))
    (out_dir / "procurement_candidates.csv").write_bytes(csv_bytes(PROCUREMENT_FIELDS, procurement_rows))
    duplicate_fields = [
        "duplicate_source_inventory",
        "duplicate_source_path",
        "duplicate_source_row",
        "duplicate_source_name",
        "duplicate_original_smiles",
        "full_inchikey",
        "kept_registry_id",
        "kept_source_inventory",
        "kept_source_path",
        "kept_source_row",
        "kept_source_name",
        "reason",
    ]
    (out_dir / "duplicates_excluded.csv").write_bytes(csv_bytes(duplicate_fields, duplicates))
    (out_dir / "external_resources.json").write_bytes(json_bytes(external_resources_document(policy)))
    (out_dir / "laboratory_handoff.md").write_text(build_laboratory_handoff(policy), encoding="utf-8")
    report_text = build_report(count_info, ranked_rows, duplicates, procurement_rows, procurement_tier, docking_results, policy)
    (out_dir / "report.md").write_text(report_text, encoding="utf-8")
    provenance = provenance_documents(out_dir, docking_results, policy_sha)
    for rel, data in provenance.items():
        target = out_dir / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(data)
    receipt = build_receipt(out_dir, policy, policy_sha, count_info, docking_results, procurement_rows, procurement_tier)
    (out_dir / "receipt.json").write_bytes(json_bytes(receipt))
    write_observed_runtime(out_dir, docking_results)
    return receipt


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--execute", action="store_true", help="generate the dossier")
    parser.add_argument("--out-dir", type=Path, default=REPO_ROOT / OUT_REL)
    parser.add_argument("--run-proxy-docking", action="store_true")
    parser.add_argument("--tool-bin", type=Path, default=None)
    parser.add_argument("--max-workers", type=int, default=8)
    parser.add_argument("--docking-results", type=Path, default=None)
    parser.add_argument("--no-docking", action="store_true")
    parser.add_argument("--reuse-existing-docking", action="store_true")
    args = parser.parse_args(argv)
    if not args.execute:
        parser.error("--execute is required")
    receipt = execute(
        out_dir=args.out_dir,
        run_docking=args.run_proxy_docking,
        tool_bin=args.tool_bin,
        max_workers=args.max_workers,
        docking_results_path=args.docking_results,
        no_docking=args.no_docking,
        reuse_existing=args.reuse_existing_docking,
    )
    print(json.dumps({"status": receipt["status"], "outputs": len(receipt["outputs"]), "counts": receipt["counts"]}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
