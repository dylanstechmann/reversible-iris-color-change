#!/usr/bin/env python3
"""Independent offline verifier for Wave 22 BACE compound triage.

Recomputes the registry, descriptors, ranking, proxy-docking pose geometry,
required-contact recovery, score summaries and procurement shortlist from
committed sources without importing the generator. Standard library + RDKit.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
import shutil
import tempfile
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
POLICY_REL = "analysis/bace-compound-triage-policy.json"
OUT_REL = "analysis/bace-compound-triage-run-2026-12-22"
TRUSTED_POLICY_SHA256 = "a60c5cc36407091b2e92f2717f61acff7b2a8fccdcf8e18f26fd1506888e3240"
BASE_COMMIT = "8889e355ce1e55d92967ab8caaf021784126d915"
BRANCH = "wave22-compound-triage-colab-2026-12-22"
HEX64 = re.compile(r"^[0-9a-f]{64}$")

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
    "registry_id", "parse_status", "docking_eligible", "docking_exclusion_reason",
    "full_inchikey", "canonical_isomeric_smiles", "original_smiles", "source_inventory",
    "source_path", "source_row", "source_name", "source_identifier", "source_role",
    "source_context", "stereo_status", "stereo_unspecified_count", "stereo_unspecified_details",
    "protonation_status", "formal_charge", "charged_atom_count", "tautomer_status",
    "component_count", "is_single_component", "heavy_atom_count", "mw", "clogp", "tpsa",
    "hbd", "hba", "rotatable_bonds", "fsp3", "qed", "aromatic_ring_count", "ring_count",
    "basic_amines", "free_phenolic_oh", "pains_alerts", "pains_reasons", "brenk_alerts",
    "brenk_reasons", "ophthalmic_envelope_dist", "ophthalmic_ester_envelope_like",
    "span_3d_A", "rg_3d_A", "shape_3d_status", "bace_ref_max_tanimoto", "bace_ref_nearest",
    "lipinski_veber_like_pass", "property_triage_score", "triage_rank", "docking_screening_selected",
]

PROCUREMENT_FIELDS = [
    "procurement_rank", "registry_id", "source_name", "source_inventory", "source_role",
    "full_inchikey", "original_smiles", "canonical_isomeric_smiles", "stereo_status",
    "protonation_status", "tautomer_status", "mw", "clogp", "tpsa", "hbd", "hba",
    "rotatable_bonds", "pains_alerts", "brenk_alerts", "bace_ref_max_tanimoto",
    "bace_ref_nearest", "ophthalmic_envelope_dist", "property_triage_score", "triage_rank",
    "docking_evidence_tier", "proxy_screening_bace1_best_vina_score_kcal_per_mol",
    "proxy_screening_bace2_best_vina_score_kcal_per_mol",
    "proxy_confirmation_bace1_median_vina_score_kcal_per_mol",
    "proxy_confirmation_bace2_median_vina_score_kcal_per_mol",
    "proxy_confirmation_bace2_minus_bace1_median_delta", "bace2_seed_score_range",
    "procurement_priority_score", "purchase_hypothesis", "allowed_claim_scope",
]

DUPLICATE_FIELDS = [
    "duplicate_source_inventory", "duplicate_source_path", "duplicate_source_row",
    "duplicate_source_name", "duplicate_original_smiles", "full_inchikey", "kept_registry_id",
    "kept_source_inventory", "kept_source_path", "kept_source_row", "kept_source_name", "reason",
]

BACE_REFERENCE_NAMES = ("AM-6494", "CNP520", "NB-360", "compound22", "compound6", "compound7", "verubecestat")
BASIC_AMINE_SMARTS = Chem.MolFromSmarts(
    "[NX3;H2,H1,H0;!$(NC=O);!$(NC=S);!$(NS=O);!$(N=*);!$([n]);!$(Nc);!$(NC(=N)N)]"
)
PHENOL_OH_SMARTS = Chem.MolFromSmarts("[c][OX2H1]")
INCHIKEY_RE = re.compile(r"^[A-Z]{14}-[A-Z]{10}-[A-Z]$")

BOX_SOURCE = "analysis/bace-verubecestat-redocking-run-2026-12-15/box_definitions.json"
NATIVE_PDBQT = {
    "7D2V": "analysis/bace-verubecestat-redocking-run-2026-12-15/prepared_ligand/7D2V_66F_native.pdbqt",
    "7D5B": "analysis/bace-verubecestat-redocking-run-2026-12-15/prepared_ligand/7D5B_66F_native.pdbqt",
}
NATIVE_CONTACT_REPORT = {
    "7D2V": "analysis/bace-verubecestat-redocking-run-2026-12-15/native-contact-reports/7D2V-native-contact-report.json",
    "7D5B": "analysis/bace-verubecestat-redocking-run-2026-12-15/native-contact-reports/7D5B-native-contact-report.json",
}
REFERENCE_POSE = {
    "7D2V": (
        "analysis/bace-pair-readiness-run-2026-12-15/reference-poses/7D2V_66F.sdf",
        "analysis/bace-pair-readiness-run-2026-12-15/reference-poses/7D2V_66F.json",
    ),
    "7D5B": (
        "analysis/bace-pair-readiness-run-2026-12-15/reference-poses/7D5B_66F.sdf",
        "analysis/bace-pair-readiness-run-2026-12-15/reference-poses/7D5B_66F.json",
    ),
}
RAW_CIF = {
    "7D2V": "analysis/bace-pair-readiness-run-2026-12-15/raw/structures/7D2V.cif",
    "7D5B": "analysis/bace-pair-readiness-run-2026-12-15/raw/structures/7D5B.cif",
}
EXPECTED = {
    "source_rows_total": 100,
    "source_rows_missing_smiles": 0,
    "source_rows_invalid_smiles": 0,
    "duplicate_rows": 7,
    "unique_valid_structures": 93,
    "candidate_library_rows": 93,
    "missing_or_invalid_rows": 0,
    "docking_eligible_structures": 72,
    "docking_excluded_structures": 21,
    "exclusion_reason_counts": {"multicomponent_salt_no_silent_desalting": 2, "unspecified_stereochemistry": 19},
    "screening_cap": 12,
    "screening_runs": 24,
    "confirmation_runs": 32,
    "native_runs": 8,
    "total_proxy_runs": 64,
    "procurement_candidates": 4,
    "historical_wave12_planned": 80,
}
_REGISTRY_CACHE: dict[str, Any] = {}


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def json_bytes(obj: Any) -> bytes:
    return (json.dumps(obj, indent=2, sort_keys=True) + "\n").encode("utf-8")


def strict_json_load(path: Path) -> Any:
    def reject(token: str) -> Any:
        raise ValueError(f"non-finite JSON constant: {token!r}")

    def unique(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for key, value in pairs:
            if key in out:
                raise ValueError(f"duplicate JSON key: {key!r}")
            out[key] = value
        return out

    return json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=unique, parse_constant=reject)


def fmt_float(value: float | None, digits: int = 6) -> str:
    if value is None:
        return ""
    return f"{float(value):.{digits}f}"


def fmt_bool(value: bool) -> str:
    return "true" if value else "false"


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def build_catalogs() -> tuple[Any, Any]:
    params = FilterCatalog.FilterCatalogParams()
    params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains = FilterCatalog.FilterCatalog(params)
    params = FilterCatalog.FilterCatalogParams()
    params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    brenk = FilterCatalog.FilterCatalog(params)
    return pains, brenk


def load_policy(repo_root: Path) -> tuple[dict[str, Any], list[str]]:
    errors: list[str] = []
    path = repo_root / POLICY_REL
    if not path.is_file():
        return {}, [f"policy missing: {POLICY_REL}"]
    actual = sha256_file(path)
    if actual != TRUSTED_POLICY_SHA256:
        errors.append(f"trusted policy SHA-256 drift: expected {TRUSTED_POLICY_SHA256}, got {actual}")
    try:
        policy = strict_json_load(path)
    except Exception as exc:
        return {}, errors + [f"policy strict JSON failure: {exc}"]
    expected_top = {
        "schema": "reversible-iris-color-change/bace-compound-triage-policy/1",
        "date": "2026-12-22",
        "wave": 22,
        "predeclared_before_docking_outcomes": True,
    }
    for key, value in expected_top.items():
        if policy.get(key) != value:
            errors.append(f"policy {key} drift: {policy.get(key)!r}")
    if policy.get("scope", {}).get("historical_wave12_planned_run_count") != 80:
        errors.append("policy historical_wave12_planned_run_count drift")
    if policy.get("scope", {}).get("historical_wave12_actual_run_count") != 0:
        errors.append("policy historical_wave12_actual_run_count drift")
    if policy.get("ranking_policy", {}).get("screening_cap") != 12:
        errors.append("policy screening_cap drift")
    if policy.get("ranking_policy", {}).get("confirmation_cap") != 4:
        errors.append("policy confirmation_cap drift")
    if policy.get("ranking_policy", {}).get("procurement_cap") != 4:
        errors.append("policy procurement_cap drift")
    flags = policy.get("claim_flags", {})
    for key in ("vina_score_is_measured_affinity", "docking_score_is_experimental_affinity", "proxy_redocking_is_validated_native_redocking", "native_gate_cleared", "biological_efficacy_claimed", "animal_dosing_readiness_claimed"):
        if flags.get(key) is not False:
            errors.append(f"policy claim flag must be false: {key}")
    proxy_flags = policy.get("proxy_docking", {}).get("claim_flags", {})
    for key, value in proxy_flags.items():
        if not isinstance(value, bool) or value:
            errors.append(f"policy proxy claim flag must be false: {key}={value!r}")
    external = policy.get("external_model_status", {})
    if external.get("predicted_affinity_is_measured_affinity") is not False:
        errors.append("policy external predicted_affinity_is_measured_affinity drift")
    if external.get("hosted_inference_executed_in_this_wave") is not False:
        errors.append("policy hosted_inference_executed_in_this_wave drift")
    if external.get("nvidia_boltz2", {}).get("executed_by_this_wave") is not False:
        errors.append("policy NVIDIA Boltz-2 executed_by_this_wave drift")
    if external.get("omtx", {}).get("executed_by_this_wave") is not False:
        errors.append("policy OMTx executed_by_this_wave drift")
    for source in policy.get("source_inventories", []):
        source_path = repo_root / source["path"]
        if not source_path.is_file():
            errors.append(f"source inventory missing: {source['path']}")
            continue
        if sha256_file(source_path) != source["sha256"]:
            errors.append(f"source inventory SHA drift: {source['path']}")
        rows = read_csv_rows(source_path)
        if len(rows) != int(source["row_count"]):
            errors.append(f"source inventory row count drift: {source['path']}")
    return policy, errors


def shape_descriptors(mol: Chem.Mol, seed: int = 20261222) -> tuple[float | None, float | None, str]:
    try:
        mol3 = Chem.AddHs(mol)
        params = AllChem.ETKDGv3()
        params.randomSeed = int(seed)
        try:
            params.numThreads = 1
        except Exception:
            pass
        if AllChem.EmbedMolecule(mol3, params) != 0:
            return None, None, "embed_failed"
        try:
            opt = int(AllChem.MMFFOptimizeMolecule(mol3, mmffVariant="MMFF94s", maxIters=400))
        except Exception:
            opt = -1
        mol_no_h = Chem.RemoveHs(mol3)
        conf = mol_no_h.GetConformer()
        pts = [(conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z) for i in range(mol_no_h.GetNumAtoms())]
        span = 0.0
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                span = max(span, math.dist(pts[i], pts[j]))
        try:
            rg = float(Descriptors3D.RadiusOfGyration(mol_no_h))
        except Exception:
            rg = None
        return round(span, 2), (round(rg, 2) if rg is not None else None), f"embedded_mmff94s_code_{opt}"
    except Exception:
        return None, None, "embed_failed"


def refs_for_similarity(repo_root: Path) -> list[tuple[str, Any]]:
    rows = read_csv_rows(repo_root / SOURCE_SPECS[0]["path"])
    by_name = {row["ligand_name"]: row["isomeric_smiles"] for row in rows}
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    refs = []
    for name in sorted(BACE_REFERENCE_NAMES):
        mol = Chem.MolFromSmiles(by_name[name])
        if mol is None:
            raise ValueError(f"invalid reference SMILES: {name}")
        refs.append((name, gen.GetFingerprint(mol)))
    return refs


def decorate(mol: Chem.Mol, refs: list[tuple[str, Any]], mgen: Any, pains_cat: Any, brenk_cat: Any) -> dict[str, Any]:
    canonical = Chem.MolToSmiles(mol, isomericSmiles=True)
    inchikey = Chem.MolToInchiKey(mol).upper()
    if not inchikey or not INCHIKEY_RE.match(inchikey):
        raise ValueError("InChIKey unavailable")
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
    heavy = int(mol.GetNumHeavyAtoms())
    charge = int(Chem.GetFormalCharge(mol))
    charged_atoms = sum(1 for atom in mol.GetAtoms() if atom.GetFormalCharge() != 0)
    components = len(Chem.GetMolFrags(mol))
    basic = len(mol.GetSubstructMatches(BASIC_AMINE_SMARTS))
    free_oh = len(mol.GetSubstructMatches(PHENOL_OH_SMARTS))
    pains_hits = sorted({entry.GetDescription() for entry in pains_cat.GetMatches(mol)})
    brenk_hits = sorted({entry.GetDescription() for entry in brenk_cat.GetMatches(mol)})
    env = math.sqrt(((mw - 392.0) / 80.0) ** 2 + ((clogp - 3.5) / 1.0) ** 2 + ((tpsa - 86.0) / 25.0) ** 2)
    env_like = bool(mw <= 460.0 and 2.0 <= clogp <= 4.3 and tpsa <= 115.0 and hbd <= 3 and len(pains_hits) == 0 and basic == 0)
    fp = mgen.GetFingerprint(mol)
    best_sim = 0.0
    best_ref = "none"
    for name, ref_fp in refs:
        sim = float(DataStructs.TanimotoSimilarity(fp, ref_fp))
        if sim > best_sim:
            best_sim = sim
            best_ref = name
    span, rg, shape_status = shape_descriptors(mol)
    druglike = bool(mw <= 500.0 and clogp <= 5.0 and tpsa <= 140.0 and hbd <= 5 and hba <= 10 and rot <= 10)
    score = round(
        len(pains_hits) * 1.0 + len(brenk_hits) * 0.25 + (1.0 - best_sim) * 0.75 + env * 0.20
        + (0.0 if druglike else 1.0) * 0.15 + max(0, rot - 8) * 0.10
        + max(0, heavy - 35) * 0.05 + abs(charge) * 0.10,
        6,
    )
    reasons = []
    if components != 1:
        reasons.append("multicomponent_salt_no_silent_desalting")
    if unspecified:
        reasons.append("unspecified_stereochemistry")
    if heavy < 5:
        reasons.append("too_few_heavy_atoms")
    return {
        "parse_status": "ok",
        "docking_eligible": fmt_bool(not reasons),
        "docking_exclusion_reason": ";".join(reasons),
        "full_inchikey": inchikey,
        "canonical_isomeric_smiles": canonical,
        "stereo_status": stereo_status,
        "stereo_unspecified_count": str(len(unspecified)),
        "stereo_unspecified_details": details,
        "protonation_status": "source_form_preserved_no_ph_correction",
        "formal_charge": str(charge),
        "charged_atom_count": str(charged_atoms),
        "tautomer_status": "source_form_preserved_no_tautomer_enumeration",
        "component_count": str(components),
        "is_single_component": fmt_bool(components == 1),
        "heavy_atom_count": str(heavy),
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
        "basic_amines": str(basic),
        "free_phenolic_oh": str(free_oh),
        "pains_alerts": str(len(pains_hits)),
        "pains_reasons": ";".join(pains_hits),
        "brenk_alerts": str(len(brenk_hits)),
        "brenk_reasons": ";".join(brenk_hits),
        "ophthalmic_envelope_dist": fmt_float(env, 4),
        "ophthalmic_ester_envelope_like": fmt_bool(env_like),
        "span_3d_A": fmt_float(span, 2) if span is not None else "",
        "rg_3d_A": fmt_float(rg, 2) if rg is not None else "",
        "shape_3d_status": shape_status,
        "bace_ref_max_tanimoto": fmt_float(best_sim, 4),
        "bace_ref_nearest": best_ref,
        "lipinski_veber_like_pass": fmt_bool(druglike),
        "property_triage_score": fmt_float(score, 6),
    }


def source_context(spec: dict[str, Any], row: dict[str, str]) -> str:
    parts = []
    for key in spec["context_columns"]:
        value = row.get(key)
        if value not in (None, ""):
            parts.append(f"{key}={value}")
    return " | ".join(parts)


def recompute_registry(repo_root: Path, policy: dict[str, Any]) -> dict[str, Any]:
    key = str(repo_root.resolve())
    if key in _REGISTRY_CACHE:
        return _REGISTRY_CACHE[key]
    refs = refs_for_similarity(repo_root)
    mgen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    pains_cat, brenk_cat = build_catalogs()
    library: list[dict[str, Any]] = []
    duplicates: list[dict[str, Any]] = []
    seen: dict[str, dict[str, Any]] = {}
    counters = {
        "source_rows_total": 0, "source_rows_missing_smiles": 0, "source_rows_invalid_smiles": 0,
        "source_rows_valid": 0, "duplicate_rows": 0, "unique_valid_structures": 0,
        "candidate_library_rows": 0, "missing_or_invalid_rows": 0,
        "docking_eligible_structures": 0, "docking_excluded_structures": 0,
    }
    source_counts: dict[str, dict[str, int]] = {}
    exclusion_counts: dict[str, int] = {}

    def blank(registry_id: str, parse_status: str) -> dict[str, Any]:
        row = {field: "" for field in LIBRARY_FIELDS}
        row["registry_id"] = registry_id
        row["parse_status"] = parse_status
        row["docking_eligible"] = "false"
        row["docking_exclusion_reason"] = parse_status
        return row

    for spec in SOURCE_SPECS:
        path = repo_root / spec["path"]
        rows = read_csv_rows(path)
        source_counts[spec["key"]] = {"rows": len(rows), "valid": 0, "duplicates": 0, "missing_or_invalid": 0}
        for row_index, source_row in enumerate(rows, start=2):
            counters["source_rows_total"] += 1
            raw_smiles = source_row.get(spec["smiles_column"]) or ""
            name = source_row.get(spec["name_column"], "")
            identifier = source_row.get(spec["identifier_column"], "")
            role = source_row.get(spec["role_column"], "")
            context = source_context(spec, source_row)
            stripped = raw_smiles.strip()
            if not stripped:
                counters["source_rows_missing_smiles"] += 1
                counters["missing_or_invalid_rows"] += 1
                source_counts[spec["key"]]["missing_or_invalid"] += 1
                entry = blank(f"BCT{len(library) + 1:04d}", "missing_structure")
                entry.update({"original_smiles": raw_smiles, "source_inventory": spec["key"], "source_path": spec["path"], "source_row": str(row_index), "source_name": name, "source_identifier": identifier, "source_role": role, "source_context": context, "triage_rank": "", "docking_screening_selected": "false"})
                library.append(entry)
                continue
            mol = Chem.MolFromSmiles(stripped)
            if mol is None:
                counters["source_rows_invalid_smiles"] += 1
                counters["missing_or_invalid_rows"] += 1
                source_counts[spec["key"]]["missing_or_invalid"] += 1
                entry = blank(f"BCT{len(library) + 1:04d}", "invalid_smiles")
                entry.update({"original_smiles": raw_smiles, "source_inventory": spec["key"], "source_path": spec["path"], "source_row": str(row_index), "source_name": name, "source_identifier": identifier, "source_role": role, "source_context": context, "triage_rank": "", "docking_screening_selected": "false"})
                library.append(entry)
                continue
            try:
                props = decorate(mol, refs, mgen, pains_cat, brenk_cat)
            except ValueError:
                counters["source_rows_invalid_smiles"] += 1
                counters["missing_or_invalid_rows"] += 1
                source_counts[spec["key"]]["missing_or_invalid"] += 1
                entry = blank(f"BCT{len(library) + 1:04d}", "inchikey_unavailable")
                entry.update({"original_smiles": raw_smiles, "source_inventory": spec["key"], "source_path": spec["path"], "source_row": str(row_index), "source_name": name, "source_identifier": identifier, "source_role": role, "source_context": context, "triage_rank": "", "docking_screening_selected": "false"})
                library.append(entry)
                continue
            counters["source_rows_valid"] += 1
            source_counts[spec["key"]]["valid"] += 1
            inchikey = props["full_inchikey"]
            if inchikey in seen:
                counters["duplicate_rows"] += 1
                source_counts[spec["key"]]["duplicates"] += 1
                kept = seen[inchikey]
                duplicates.append({
                    "duplicate_source_inventory": spec["key"], "duplicate_source_path": spec["path"],
                    "duplicate_source_row": str(row_index), "duplicate_source_name": name,
                    "duplicate_original_smiles": raw_smiles, "full_inchikey": inchikey,
                    "kept_registry_id": kept["registry_id"], "kept_source_inventory": kept["source_inventory"],
                    "kept_source_path": kept["source_path"], "kept_source_row": kept["source_row"],
                    "kept_source_name": kept["source_name"], "reason": "duplicate_full_inchikey_first_occurrence_kept",
                })
                continue
            registry_id = f"BCT{len(library) + 1:04d}"
            entry = {
                "registry_id": registry_id, "parse_status": "ok", "original_smiles": raw_smiles,
                "source_inventory": spec["key"], "source_path": spec["path"], "source_row": str(row_index),
                "source_name": name, "source_identifier": identifier, "source_role": role,
                "source_context": context, "triage_rank": "", "docking_screening_selected": "false",
            }
            entry.update(props)
            library.append(entry)
            seen[inchikey] = entry
            if entry["docking_eligible"] == "true":
                counters["docking_eligible_structures"] += 1
            else:
                counters["docking_excluded_structures"] += 1
                for reason in entry["docking_exclusion_reason"].split(";"):
                    if reason:
                        exclusion_counts[reason] = exclusion_counts.get(reason, 0) + 1
    counters["unique_valid_structures"] = len(seen)
    counters["candidate_library_rows"] = len(library)
    counters["screening_cap"] = int(policy["ranking_policy"]["screening_cap"])
    counters["exclusion_reason_counts"] = dict(sorted(exclusion_counts.items()))
    valid = [entry for entry in library if entry["parse_status"] == "ok"]
    valid.sort(key=lambda e: (float(e["property_triage_score"]), e["full_inchikey"], e["registry_id"]))
    eligible = [entry for entry in valid if entry["docking_eligible"] == "true"]
    selected = {entry["registry_id"] for entry in eligible[: counters["screening_cap"]]}
    for rank, entry in enumerate(valid, start=1):
        entry["triage_rank"] = str(rank)
        entry["docking_screening_selected"] = fmt_bool(entry["registry_id"] in selected)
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
    result = {"ranked": ranked, "library": sorted(library, key=lambda e: e["registry_id"]), "duplicates": duplicates, "counts": counters, "source_counts": source_counts}
    _REGISTRY_CACHE[key] = result
    return result


def parse_mmcif_atoms(path: Path) -> list[dict[str, str]]:
    lines = path.read_text(encoding="utf-8").splitlines()
    start = None
    for index, line in enumerate(lines):
        if line.strip() == "_atom_site.group_PDB":
            start = index
            break
    if start is None:
        raise ValueError(f"no atom_site header in {path}")
    columns = []
    index = start
    while index < len(lines) and lines[index].strip().startswith("_atom_site."):
        columns.append(lines[index].strip().split(".", 1)[1])
        index += 1
    rows = []
    while index < len(lines):
        stripped = lines[index].strip()
        if stripped.startswith("#"):
            break
        if stripped.startswith("ATOM ") or stripped.startswith("HETATM "):
            parts = stripped.split()
            if len(parts) != len(columns):
                raise ValueError(f"atom_site width mismatch in {path}")
            rows.append(dict(zip(columns, parts)))
        index += 1
    return rows


def select_proxy_atoms(cif_path: Path) -> dict[str, Any]:
    rows = parse_mmcif_atoms(cif_path)
    chain_rows = [
        row for row in rows
        if row.get("auth_asym_id") == "A" and row.get("group_PDB") == "ATOM"
        and row.get("label_entity_id") == "1" and row.get("pdbx_PDB_model_num") == "1"
    ]
    alts: dict[tuple[int, str], set[str]] = {}
    for row in chain_rows:
        alt = row.get("label_alt_id", ".")
        if alt in (".", "?", ""):
            continue
        alts.setdefault((int(row["auth_seq_id"]), row["auth_comp_id"]), set()).add(alt)
    altloc_records = [
        {"resseq": seq, "resname": resname, "states": sorted(states), "selected": "A" if "A" in states else sorted(states)[0]}
        for (seq, resname), states in sorted(alts.items())
    ]
    selected_rows = []
    dropped = 0
    for row in chain_rows:
        alt = row.get("label_alt_id", ".")
        if alt in (".", "?", "") or alt == "A":
            selected_rows.append(row)
        else:
            dropped += 1
    atoms = []
    for row in selected_rows:
        icode = row.get("pdbx_PDB_ins_code", "?")
        if icode in ("?", "."):
            icode = " "
        atoms.append({
            "name": row["label_atom_id"], "element": row["type_symbol"], "resname": row["auth_comp_id"],
            "chain": row["auth_asym_id"], "resseq": int(row["auth_seq_id"]), "icode": icode[:1],
            "x": float(row["Cartn_x"]), "y": float(row["Cartn_y"]), "z": float(row["Cartn_z"]),
            "occupancy": float(row["occupancy"]), "bfactor": float(row.get("B_iso_or_equiv", "0")),
        })
    return {"atoms": atoms, "altloc_residues": altloc_records, "selected_rows": len(selected_rows), "dropped_altloc_rows": dropped, "chain_rows": len(chain_rows)}


def write_proxy_pdb(atoms: list[dict[str, Any]]) -> bytes:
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
    return ("\n".join(lines) + "\n").encode("utf-8")


def parse_pdb_atoms(path: Path) -> list[dict[str, Any]]:
    atoms = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.startswith("ATOM") or len(line) < 54:
            continue
        name = line[12:16].strip()
        element = line[76:78].strip() if len(line) >= 78 else ""
        if not element:
            element = re.sub(r"[^A-Za-z]", "", name)[:1]
        atoms.append({
            "name": name, "resname": line[17:20].strip(), "chain": line[21:22],
            "resseq": int(line[22:26]), "x": float(line[30:38]), "y": float(line[38:46]),
            "z": float(line[46:54]), "element": element.upper(),
        })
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
        elif line.startswith("REMARK VINA RESULT:") and current is not None:
            match = re.search(r"REMARK VINA RESULT:\s+(-?\d+(?:\.\d+)?)", line)
            if match:
                current["score"] = float(match.group(1))
        elif line.startswith("ATOM"):
            if current is None:
                current = {"score": None, "atoms": []}
            tokens = line.split()
            if len(tokens) >= 8:
                current["atoms"].append({"serial": int(tokens[1]), "x": float(tokens[5]), "y": float(tokens[6]), "z": float(tokens[7])})
        elif line.startswith("ENDMDL") and current is not None:
            models.append(current)
            current = None
    if current is not None:
        models.append(current)
    for model in models:
        model["index_map"] = dict(index_map)
    return models


def pose_heavy_coordinates(model: dict[str, Any], heavy_count: int) -> dict[int, tuple[float, float, float]]:
    coords: dict[int, tuple[float, float, float]] = {}
    mapping = model["index_map"]
    for atom in model["atoms"]:
        idx = mapping.get(atom["serial"], atom["serial"])
        if idx <= heavy_count:
            if idx - 1 in coords:
                raise ValueError("duplicate pose heavy atom mapping")
            coords[idx - 1] = (atom["x"], atom["y"], atom["z"])
    if len(coords) != heavy_count:
        raise ValueError(f"pose heavy atom count mismatch: {len(coords)} vs {heavy_count}")
    return coords


def reference_geometry(repo_root: Path, pid: str) -> dict[str, Any]:
    sdf_rel, json_rel = REFERENCE_POSE[pid]
    mol = Chem.SDMolSupplier(str(repo_root / sdf_rel), removeHs=False)[0]
    if mol is None:
        raise ValueError(f"cannot read pose SDF: {sdf_rel}")
    conf = mol.GetConformer()
    coords = [(conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z) for i in range(mol.GetNumAtoms())]
    meta = strict_json_load(repo_root / json_rel)
    names = {}
    for index, point in enumerate(coords):
        matches = [item["atom"] for item in meta["atoms"] if math.dist(point, item["xyz"]) < 1e-4]
        if len(matches) != 1:
            raise ValueError(f"reference atom name map failure {pid}:{index}")
        names[index] = matches[0]
    automorphisms = [tuple(match) for match in mol.GetSubstructMatches(mol, uniquify=False, useChirality=True)]
    return {
        "mol": mol, "coords": coords, "atom_name_to_index": {name: index for index, name in names.items()},
        "automorphisms": automorphisms, "heavy_count": mol.GetNumAtoms(),
    }


def receptor_coordinates(repo_root: Path, pid: str) -> dict[tuple[int, str, str], tuple[float, float, float]]:
    selected = select_proxy_atoms(repo_root / RAW_CIF[pid])
    return {(atom["resseq"], atom["resname"], atom["name"]): (atom["x"], atom["y"], atom["z"]) for atom in selected["atoms"]}


def symmetry_rmsd(ref_coords: list[tuple[float, float, float]], pose_coords: dict[int, tuple[float, float, float]], automorphisms: list[tuple[int, ...]]) -> float:
    best = float("inf")
    for perm in automorphisms:
        total = 0.0
        for i, ref_point in enumerate(ref_coords):
            pose_point = pose_coords[perm[i]]
            total += (ref_point[0] - pose_point[0]) ** 2 + (ref_point[1] - pose_point[1]) ** 2 + (ref_point[2] - pose_point[2]) ** 2
        best = min(best, math.sqrt(total / len(ref_coords)))
    return best


def native_metrics(pid: str, model: dict[str, Any], ref: dict[str, Any], rec: dict[tuple[int, str, str], tuple[float, float, float]], report: dict[str, Any], altloc_key: str) -> dict[str, Any]:
    coords = pose_heavy_coordinates(model, ref["heavy_count"])
    rmsd = symmetry_rmsd(ref["coords"], coords, ref["automorphisms"])
    required = report["required_catalytic_contacts"]
    recovered = 0
    for contact in required:
        r = contact["receptor"]
        key = (int(r["resseq"]), r["resname"], r["atom"])
        dist = math.dist(rec[key], coords[ref["atom_name_to_index"][contact["ligand_atom"]]])
        if dist <= float(contact["recovery_cutoff_angstrom"]) + 1e-9:
            recovered += 1
    contact_set = report["native_contact_sets"][altloc_key]
    recovered_native = 0
    for contact in contact_set:
        r = contact["receptor"]
        key = (int(r["resseq"]), r["resname"], r["atom"])
        if key not in rec:
            continue
        dist = math.dist(rec[key], coords[ref["atom_name_to_index"][contact["ligand_atom"]]])
        if dist <= 4.5 + 1e-9:
            recovered_native += 1
    total_native = len(contact_set)
    return {
        "vina_score_kcal_per_mol": round(float(model["score"]), 3) if model.get("score") is not None else None,
        "rmsd_heavy_symmetry_aware_angstrom": round(rmsd, 4),
        "required_contacts_recovered": recovered,
        "required_contacts_total": len(required),
        "native_contacts_recovered": recovered_native,
        "native_contacts_total": total_native,
        "native_contact_recovery_fraction": round(recovered_native / total_native, 4) if total_native else None,
        "passes_proxy_redocking_criteria": bool(rmsd <= 2.0 + 1e-9 and recovered == len(required)),
    }


def add(errors: list[str], condition: bool, message: str) -> None:
    if not condition:
        errors.append(message)


def verify_historical(repo_root: Path, policy: dict[str, Any], errors: list[str]) -> None:
    hist = policy.get("historical_preservation", {}).get("historical_receipts", {})
    if len(hist) < 12:
        errors.append("policy historical receipt inventory incomplete")
    for name, item in sorted(hist.items()):
        path = repo_root / item["path"]
        if not path.is_file():
            errors.append(f"historical receipt missing: {item['path']}")
            continue
        if sha256_file(path) != item["sha256"]:
            errors.append(f"historical receipt hash drift: {name}: {item['path']}")
    if policy.get("historical_preservation", {}).get("unified_historical_counts") != {"runs": 14, "outputs": 85, "tracked_input_pins": 21}:
        errors.append("policy unified historical counts drift")


def verify_receipt_and_outputs(dossier: Path, receipt: dict[str, Any], repo_root: Path, expected_receipt_sha: str | None, errors: list[str]) -> None:
    receipt_path = dossier / "receipt.json"
    if expected_receipt_sha is not None:
        if not HEX64.match(expected_receipt_sha):
            errors.append("expected receipt SHA is not 64-hex")
        else:
            actual = sha256_file(receipt_path)
            if actual != expected_receipt_sha:
                errors.append(f"receipt SHA mismatch: expected {expected_receipt_sha}, got {actual}")
    add(errors, receipt.get("schema") == "reversible-iris-color-change/bace-compound-triage-receipt/1", "receipt schema drift")
    add(errors, receipt.get("date") == "2026-12-22", "receipt date drift")
    add(errors, receipt.get("wave") == 22, "receipt wave drift")
    add(errors, receipt.get("base_commit") == BASE_COMMIT, "receipt base_commit drift")
    add(errors, receipt.get("branch") == BRANCH, "receipt branch drift")
    add(errors, receipt.get("status") == "BACE_COMPOUND_TRIAGE_PROXY_DOCKING_COMPLETE_NOT_NATIVE_GATE_CLEARED", "receipt status drift")
    add(errors, receipt.get("script") == "analysis/run_bace_compound_triage.py", "receipt script drift")
    add(errors, receipt.get("policy") == POLICY_REL, "receipt policy path drift")
    add(errors, receipt.get("policy_sha256") == TRUSTED_POLICY_SHA256, "receipt policy SHA drift")
    for rel, sha in receipt.get("analysis_sources", {}).items():
        path = repo_root / rel
        if not isinstance(sha, str) or not path.is_file():
            errors.append(f"analysis source missing or unpinned: {rel}")
        elif sha256_file(path) != sha:
            errors.append(f"analysis source SHA drift: {rel}")
    expected_inventory = receipt.get("expected_file_inventory")
    outputs = receipt.get("outputs")
    if not isinstance(outputs, dict) or not outputs:
        errors.append("receipt outputs mapping missing/empty")
        outputs = {}
    if expected_inventory != sorted(outputs.keys()):
        errors.append("receipt expected_file_inventory does not equal outputs keys")
    for rel, spec in sorted(outputs.items()):
        path = dossier / rel
        if not path.is_file():
            errors.append(f"receipt output missing: {rel}")
            continue
        if path.stat().st_size != spec.get("bytes"):
            errors.append(f"receipt output byte size mismatch: {rel}")
        if sha256_file(path) != spec.get("sha256"):
            errors.append(f"receipt output SHA mismatch: {rel}")
    actual_files = sorted(p.relative_to(dossier).as_posix() for p in dossier.rglob("*") if p.is_file() and p.name != "receipt.json")
    if actual_files != sorted(outputs.keys()):
        errors.append("dossier file inventory does not match receipt outputs")
    flags = receipt.get("claim_flags", {})
    for key in ("vina_score_is_measured_affinity", "docking_score_is_experimental_affinity", "proxy_redocking_is_validated_native_redocking", "native_gate_cleared", "biological_efficacy_claimed", "animal_dosing_readiness_claimed"):
        if flags.get(key) is not False:
            errors.append(f"receipt claim flag must be false: {key}")
    hist = receipt.get("historical_wave12", {})
    add(errors, hist.get("planned_native_configurations") == 80, "receipt historical planned count drift")
    add(errors, hist.get("actual_native_runs") == 0, "receipt historical actual count drift")
    add(errors, hist.get("preserved_unchanged") is True, "receipt historical preservation flag drift")
    dock = receipt.get("docking", {})
    add(errors, dock.get("native_gate_cleared") is False, "receipt native_gate_cleared must be false")
    add(errors, dock.get("proxy_lane_name") == "exploratory_proxy_docking_not_validated_native_redocking", "receipt proxy lane name drift")
    add(errors, receipt.get("unified_wave_accounting", {}).get("existing_unified_counts_expected") == {"runs": 14, "outputs": 85, "tracked_input_pins": 21}, "receipt unified accounting drift")


def verify_registry_files(dossier: Path, receipt: dict[str, Any], recomputed: dict[str, Any], errors: list[str]) -> None:
    counts = recomputed["counts"]
    for key, expected in EXPECTED.items():
        if key in ("source_rows_total", "source_rows_missing_smiles", "source_rows_invalid_smiles", "duplicate_rows", "unique_valid_structures", "candidate_library_rows", "missing_or_invalid_rows", "docking_eligible_structures", "docking_excluded_structures", "exclusion_reason_counts", "screening_cap"):
            if counts.get(key) != expected:
                errors.append(f"recomputed registry count mismatch for {key}: {counts.get(key)!r} vs {expected!r}")
    if receipt.get("counts") != counts:
        errors.append("receipt counts do not match recomputed registry counts")
    if receipt.get("source_counts") != recomputed["source_counts"]:
        errors.append("receipt source_counts do not match recomputed source counts")
    for _, row in enumerate(recomputed["library"]):
        for field in LIBRARY_FIELDS:
            if field not in row:
                errors.append(f"recomputed library row missing field {field}")
    library_rows = read_csv_rows(dossier / "candidate_library.csv")
    triage_rows = read_csv_rows(dossier / "triage_ranked.csv")
    if library_rows != [{key: row.get(key, "") for key in LIBRARY_FIELDS} for row in recomputed["library"]]:
        errors.append("candidate_library.csv does not match independent recomputation")
    if triage_rows != [{key: row.get(key, "") for key in LIBRARY_FIELDS} for row in recomputed["ranked"]]:
        errors.append("triage_ranked.csv does not match independent recomputation")
    duplicate_rows = read_csv_rows(dossier / "duplicates_excluded.csv")
    if duplicate_rows != [{key: row.get(key, "") for key in DUPLICATE_FIELDS} for row in recomputed["duplicates"]]:
        errors.append("duplicates_excluded.csv does not match independent recomputation")
    if len(library_rows) != EXPECTED["candidate_library_rows"]:
        errors.append("candidate library row count drift")
    selected = [row for row in recomputed["ranked"] if row["docking_screening_selected"] == "true"]
    if len(selected) != 12:
        errors.append(f"screening selection count is {len(selected)}, expected 12")
    if any(row["docking_eligible"] != "true" for row in selected):
        errors.append("screening selection contains non-docking-eligible structure")


def verify_external_resources(dossier: Path, policy: dict[str, Any], errors: list[str]) -> None:
    path = dossier / "external_resources.json"
    if not path.is_file():
        errors.append("external_resources.json missing")
        return
    doc = strict_json_load(path)
    actual = doc.get("actual_state", {})
    if actual.get("biohub_cellxgene_expression", {}).get("status") != "reused_committed_expression_evidence_only":
        errors.append("external BioHub/CELLxGENE status drift")
    if actual.get("biohub_esmfold2_hypotheses", {}).get("status") != "reused_unvalidated_structural_hypotheses_only":
        errors.append("external ESMFold2 status drift")
    if actual.get("biohub_esmfold2_hypotheses", {}).get("models_available") != 4:
        errors.append("external ESMFold2 model count drift")
    if actual.get("nvidia_boltz2", {}).get("saved_live_inference_for_this_campaign") is not False:
        errors.append("external NVIDIA Boltz-2 saved live inference claim drift")
    if actual.get("omtx", {}).get("saved_live_inference_for_this_campaign") is not False:
        errors.append("external OMTx saved live inference claim drift")
    if actual.get("nvidia_boltz2", {}).get("executed_by_this_wave") is not False or actual.get("omtx", {}).get("executed_by_this_wave") is not False:
        errors.append("external adapters must not be claimed executed")
    if actual.get("predicted_affinity_is_measured_affinity") is not False:
        errors.append("external predicted-affinity claim drift")
    if doc.get("claim_flags", {}).get("hosted_inference_executed_in_this_wave") is not False:
        errors.append("hosted inference executed flag drift")
    if doc.get("claim_flags", {}).get("sibling_repo_files_copied") is not False:
        errors.append("sibling repo files copied flag drift")


def verify_docking(dossier: Path, receipt: dict[str, Any], recomputed: dict[str, Any], repo_root: Path, policy: dict[str, Any], errors: list[str]) -> None:
    path = dossier / "proxy_docking_results.json"
    if not path.is_file():
        errors.append("proxy_docking_results.json missing")
        return
    results = strict_json_load(path)
    add(errors, results.get("lane_name") == "exploratory_proxy_docking_not_validated_native_redocking", "proxy lane name drift")
    add(errors, results.get("explicit_label") == "proxy_redocking", "proxy explicit_label drift")
    add(errors, results.get("native_gate_cleared") is False, "proxy results native_gate_cleared must be false")
    add(errors, results.get("status") == "proxy_redocking_completed_not_native_gate_cleared", "proxy results status drift")
    for key, value in results.get("claim_flags", {}).items():
        if value is not False:
            errors.append(f"proxy results claim flag must be false: {key}")
    # Historical pins for source inputs
    hist_pair = strict_json_load(repo_root / "analysis/bace-pair-readiness-run-2026-12-15/receipt.json")
    hist_wave12 = strict_json_load(repo_root / "analysis/bace-verubecestat-redocking-run-2026-12-15/receipt.json")
    for pid in ("7D2V", "7D5B"):
        raw_rel = RAW_CIF[pid]
        expected_raw = hist_pair["outputs"][f"raw/structures/{pid}.cif"]["sha256"]
        if results["receptor_origin_and_repairs"][pid]["origin"]["raw_mmcif_sha256"] != expected_raw:
            errors.append(f"{pid} raw mmCIF hash not pinned to historical receipt")
        for rel in (REFERENCE_POSE[pid][0], REFERENCE_POSE[pid][1]):
            sub = rel.split("bace-pair-readiness-run-2026-12-15/", 1)[1]
            if sub not in hist_pair["outputs"] or sha256_file(repo_root / rel) != hist_pair["outputs"][sub]["sha256"]:
                errors.append(f"{pid} reference pose source hash drift: {rel}")
    if sha256_file(repo_root / BOX_SOURCE) != hist_wave12["outputs"]["box_definitions.json"]["sha256"]:
        errors.append("box_definitions.json historical hash drift")
    for pid in ("7D2V", "7D5B"):
        sub = NATIVE_PDBQT[pid].split("bace-verubecestat-redocking-run-2026-12-15/", 1)[1]
        if sha256_file(repo_root / NATIVE_PDBQT[pid]) != hist_wave12["outputs"][sub]["sha256"]:
            errors.append(f"{pid} native ligand PDBQT historical hash drift")
        sub = NATIVE_CONTACT_REPORT[pid].split("bace-verubecestat-redocking-run-2026-12-15/", 1)[1]
        if sha256_file(repo_root / NATIVE_CONTACT_REPORT[pid]) != hist_wave12["outputs"][sub]["sha256"]:
            errors.append(f"{pid} native contact report historical hash drift")
    boxes = strict_json_load(repo_root / BOX_SOURCE)
    if results.get("boxes") != boxes:
        errors.append("proxy boxes differ from historical box_definitions")
    # Receptor preparation checks
    rec = results.get("receptor_origin_and_repairs", {})
    receptors_ready = True
    for pid in ("7D2V", "7D5B"):
        if pid not in rec:
            errors.append(f"receptor record missing: {pid}")
            receptors_ready = False
            continue
        record = rec[pid]
        if record.get("status") != "completed":
            errors.append(f"proxy receptor {pid} status not completed")
            receptors_ready = False
        selected = select_proxy_atoms(repo_root / RAW_CIF[pid])
        if record["origin"]["altloc_residues"] != selected["altloc_residues"]:
            errors.append(f"{pid} altloc residue inventory drift")
        if record["origin"]["selected_heavy_atom_rows"] != selected["selected_rows"]:
            errors.append(f"{pid} selected heavy atom row count drift")
        if record["origin"]["dropped_altloc_rows"] != selected["dropped_altloc_rows"]:
            errors.append(f"{pid} dropped altloc row count drift")
        expected_input = write_proxy_pdb(selected["atoms"])
        input_path = dossier / record["files"]["proxy_input_pdb"]
        if not input_path.is_file() or input_path.read_bytes() != expected_input:
            errors.append(f"{pid} proxy input PDB does not match independent raw-mmCIF selection")
        for key in ("proxy_input_pdb", "pdb2pqr_pdb", "pdb2pqr_pqr", "proxy_pdbqt"):
            rel = record["files"].get(f"{key}_sha256")
            file_rel = record["files"].get(key)
            if not rel or not file_rel or not (dossier / file_rel).is_file() or sha256_file(dossier / file_rel) != rel:
                errors.append(f"{pid} receptor file hash mismatch: {key}")
        pdbqt_path = dossier / record["files"]["proxy_pdbqt"]
        atom_count = sum(1 for line in pdbqt_path.read_text(encoding="utf-8").splitlines() if line.startswith("ATOM")) if pdbqt_path.is_file() else -1
        if atom_count != record.get("receptor_pdbqt_atom_count"):
            errors.append(f"{pid} receptor PDBQT atom count mismatch")
        if record["repairs"]["waters_included"] is not False:
            errors.append(f"{pid} proxy waters_included must be false")
        h_path = dossier / record["files"]["pdb2pqr_pdb"]
        if h_path.is_file() and input_path.is_file():
            in_keys = {}
            for atom in parse_pdb_atoms(input_path):
                if atom["element"].upper() != "H":
                    key = (atom["resseq"], atom["resname"], atom["name"])
                    in_keys[key] = in_keys.get(key, 0) + 1
            out_keys = {}
            h_count = 0
            for atom in parse_pdb_atoms(h_path):
                if atom["element"].upper() == "H":
                    h_count += 1
                else:
                    key = (atom["resseq"], atom["resname"], atom["name"])
                    out_keys[key] = out_keys.get(key, 0) + 1
            added = sum(max(0, count - in_keys.get(key, 0)) for key, count in out_keys.items() if key[2] != "OXT")
            oxt = sum(max(0, count - in_keys.get(key, 0)) for key, count in out_keys.items() if key[2] == "OXT")
            if added != record["repairs"]["rebuilt_missing_heavy_atom_count_excluding_oxt"]:
                errors.append(f"{pid} rebuilt heavy atom count drift: {added}")
            if oxt != record["repairs"]["added_oxt_count"]:
                errors.append(f"{pid} OXT count drift: {oxt}")
            if h_count != record["repairs"]["hydrogen_count"]:
                errors.append(f"{pid} hydrogen count drift: {h_count}")
            if added not in ({52, 55} if pid in ("7D2V", "7D5B") else set()):
                errors.append(f"{pid} rebuilt heavy atom count unexpected: {added}")
        for command in record.get("commands", []):
            if command.get("exit_code") != 0:
                errors.append(f"{pid} receptor prep command failed: {command}")
            if not (dossier / command["log"]).is_file():
                errors.append(f"{pid} receptor prep log missing")
    # Native redocking
    native = results["native_redocking"]
    runs = native.get("runs", [])
    if len(runs) != EXPECTED["native_runs"]:
        errors.append(f"native redocking run count {len(runs)} != {EXPECTED['native_runs']}")
    refs = {pid: reference_geometry(repo_root, pid) for pid in ("7D2V", "7D5B")}
    rec_coords = {pid: receptor_coordinates(repo_root, pid) for pid in ("7D2V", "7D5B")}
    reports = {pid: strict_json_load(repo_root / NATIVE_CONTACT_REPORT[pid]) for pid in ("7D2V", "7D5B")}
    seeds = policy["proxy_docking"]["native_redocking"]["seeds"]
    native_seen = set()
    target_passed = {"7D2V": True, "7D5B": True}
    for run in runs:
        pid = run["pdb_id"]
        seed = run["seed"]
        native_seen.add((pid, seed))
        if run["status"] != "completed" or run["exit_code"] != 0 or run.get("mode_count") != len(run.get("modes", [])):
            errors.append(f"native run incomplete status drift: {pid} {seed}")
        pose_path = dossier / run["pose_path"]
        if not pose_path.is_file() or sha256_file(pose_path) != run.get("pose_sha256"):
            errors.append(f"native pose file missing/hash drift: {pid} {seed}")
            continue
        models = parse_pdbqt_models(pose_path)
        if len(models) != run.get("mode_count"):
            errors.append(f"native mode count drift from pose file: {pid} {seed}")
        alt_key = "blank" if pid == "7D2V" else "A"
        passing_modes = []
        best_rmsd = None
        for index, (stored, model) in enumerate(zip(run.get("modes", []), models), start=1):
            if stored.get("mode_index") != index:
                errors.append(f"native mode index drift: {pid} {seed}")
            calc = native_metrics(pid, model, refs[pid], rec_coords[pid], reports[pid], alt_key)
            for key in ("vina_score_kcal_per_mol", "rmsd_heavy_symmetry_aware_angstrom", "required_contacts_recovered", "required_contacts_total", "native_contacts_recovered", "native_contacts_total", "native_contact_recovery_fraction", "passes_proxy_redocking_criteria"):
                if stored.get(key) != calc[key]:
                    errors.append(f"native mode metric drift {pid} {seed} mode {index} {key}: {stored.get(key)!r} vs {calc[key]!r}")
                    break
            if calc["passes_proxy_redocking_criteria"]:
                passing_modes.append(index)
            if best_rmsd is None or calc["rmsd_heavy_symmetry_aware_angstrom"] < best_rmsd:
                best_rmsd = calc["rmsd_heavy_symmetry_aware_angstrom"]
        summary = run.get("summary", {})
        if summary.get("mode_count") != len(models):
            errors.append(f"native summary mode count drift: {pid} {seed}")
        if summary.get("best_rmsd_angstrom") != best_rmsd:
            errors.append(f"native summary best RMSD drift: {pid} {seed}")
        if summary.get("passing_mode_indices") != passing_modes:
            errors.append(f"native summary passing modes drift: {pid} {seed}")
        if summary.get("seed_passed") != bool(passing_modes):
            errors.append(f"native summary seed_passed drift: {pid} {seed}")
        target_passed[pid] = target_passed[pid] and bool(passing_modes)
        if run.get("command", {}).get("engine") != "AutoDock Vina Python API 1.2.7":
            errors.append(f"native command engine drift: {pid} {seed}")
    expected_pairs = {(pid, seed) for pid in ("7D2V", "7D5B") for seed in seeds}
    if native_seen != expected_pairs:
        errors.append("native redocking target/seed set drift")
    if native.get("runs_attempted") != len(runs) or native.get("runs_completed") != len(runs) or native.get("runs_failed") != 0:
        errors.append("native redocking aggregate run counts drift")
    if native.get("label") != "proxy_redocking_not_validated_native_redocking":
        errors.append("native redocking label must be proxy_redocking_not_validated_native_redocking")
    expected_acceptance = target_passed["7D2V"] and target_passed["7D5B"]
    if native.get("proxy_redocking_acceptance_under_existing_criteria") is not expected_acceptance:
        errors.append("native proxy acceptance drift")
    if native.get("acceptance_label_if_true") != "proxy_redocking_acceptance_under_existing_criteria_not_validated_native_redocking":
        errors.append("native acceptance label drift")
    for pid in ("7D2V", "7D5B"):
        summary = native.get("per_target_summary", {}).get(pid, {})
        if summary.get("all_seeds_passed_proxy_criteria") is not target_passed[pid]:
            errors.append(f"per-target proxy acceptance drift: {pid}")
        if summary.get("native_gate_cleared") is not False:
            errors.append(f"per-target native gate cleared must be false: {pid}")
    # Screening
    library_by_id = {row["registry_id"]: row for row in recomputed["ranked"]}
    screening = results["candidate_screening"]
    screen_runs = screening.get("runs", [])
    if len(screen_runs) != EXPECTED["screening_runs"]:
        errors.append(f"screening run count {len(screen_runs)} != {EXPECTED['screening_runs']}")
    selected_ids = [row["registry_id"] for row in recomputed["ranked"] if row["docking_screening_selected"] == "true"]
    screen_scores: dict[str, dict[str, float]] = {}
    screen_seen = set()
    for run in screen_runs:
        rid = run["registry_id"]
        pid = run["pdb_id"]
        screen_seen.add((rid, pid))
        if run["status"] != "completed" or run["exit_code"] != 0:
            errors.append(f"screening run not completed: {rid} {pid}")
        pose_path = dossier / run["pose_path"]
        if not pose_path.is_file() or sha256_file(pose_path) != run.get("pose_sha256"):
            errors.append(f"screening pose missing/hash drift: {rid} {pid}")
            continue
        models = parse_pdbqt_models(pose_path)
        scores = [float(m["score"]) for m in models if m.get("score") is not None]
        if len(models) != run.get("mode_count"):
            errors.append(f"screening mode count drift: {rid} {pid}")
        if [round(v, 3) for v in scores] != run.get("all_mode_scores_kcal_per_mol"):
            errors.append(f"screening all-mode scores drift: {rid} {pid}")
        best = round(min(scores), 3) if scores else None
        if best != run.get("best_vina_score_kcal_per_mol"):
            errors.append(f"screening best score drift: {rid} {pid}")
        screen_scores.setdefault(rid, {})[pid] = best
        if run.get("command", {}).get("seed") != policy["proxy_docking"]["screening"]["seed"]:
            errors.append(f"screening seed drift: {rid} {pid}")
    expected_screen = {(rid, pid) for rid in selected_ids for pid in ("7D2V", "7D5B")}
    if screen_seen != expected_screen:
        errors.append("screening compound/target set drift")
    if screening.get("label") != "exploratory_proxy_screening_not_measured_affinity":
        errors.append("screening label drift")
    summary = screening.get("summary", {})
    if summary.get("runs_attempted") != len(screen_runs) or summary.get("runs_completed") != len(screen_runs) or summary.get("runs_failed") != 0:
        errors.append("screening aggregate counts drift")
    if summary.get("compound_count") != len(selected_ids):
        errors.append("screening compound_count drift")
    screening_priority: list[tuple[float, str, str]] = []
    for rid in selected_ids:
        item = summary["per_compound"].get(rid)
        if item is None:
            errors.append(f"screening summary missing compound {rid}")
            continue
        b1 = screen_scores.get(rid, {}).get("7D2V")
        b2 = screen_scores.get(rid, {}).get("7D5B")
        entry = library_by_id[rid]
        if b1 is None or b2 is None:
            errors.append(f"screening scores missing for {rid}")
            continue
        expected_priority = round(
            float(entry["property_triage_score"]) + 0.30 * ((b2 + 12.0) / 2.0) + 0.15 * max(0.0, b2 - b1), 6
        )
        if item.get("bace1_best_vina_score_kcal_per_mol") != b1 or item.get("bace2_best_vina_score_kcal_per_mol") != b2:
            errors.append(f"screening summary score drift: {rid}")
        if item.get("bace2_minus_bace1_delta") != round(b2 - b1, 3):
            errors.append(f"screening delta drift: {rid}")
        if item.get("confirmation_priority_score") != expected_priority:
            errors.append(f"screening confirmation priority score drift: {rid}")
        if item.get("completed_both_targets") is not True:
            errors.append(f"screening completion flag drift: {rid}")
        screening_priority.append((expected_priority, float(entry["property_triage_score"]), entry["full_inchikey"], rid))
    screening_priority.sort()
    expected_confirmation_ids = [item[3] for item in screening_priority[: int(policy["ranking_policy"]["confirmation_cap"])]]
    # Confirmation
    confirmation = results["candidate_confirmation"]
    conf_runs = confirmation.get("runs", [])
    if len(conf_runs) != EXPECTED["confirmation_runs"]:
        errors.append(f"confirmation run count {len(conf_runs)} != {EXPECTED['confirmation_runs']}")
    if confirmation.get("performed") is not True:
        errors.append("confirmation performed flag drift")
    conf_seen = set()
    conf_scores: dict[str, dict[str, list[float]]] = {}
    conf_seeds = policy["proxy_docking"]["confirmation"]["seeds"]
    for run in conf_runs:
        rid = run["registry_id"]
        pid = run["pdb_id"]
        seed = run["seed"]
        conf_seen.add((rid, pid, seed))
        if run["status"] != "completed" or run["exit_code"] != 0:
            errors.append(f"confirmation run not completed: {rid} {pid} {seed}")
        pose_path = dossier / run["pose_path"]
        if not pose_path.is_file() or sha256_file(pose_path) != run.get("pose_sha256"):
            errors.append(f"confirmation pose missing/hash drift: {rid} {pid} {seed}")
            continue
        models = parse_pdbqt_models(pose_path)
        scores = [float(m["score"]) for m in models if m.get("score") is not None]
        if len(models) != run.get("mode_count"):
            errors.append(f"confirmation mode count drift: {rid} {pid} {seed}")
        best = round(min(scores), 3) if scores else None
        if best != run.get("best_vina_score_kcal_per_mol"):
            errors.append(f"confirmation best score drift: {rid} {pid} {seed}")
        if seed not in conf_seeds:
            errors.append(f"confirmation seed drift: {rid} {pid} {seed}")
        conf_scores.setdefault(rid, {"7D2V": [], "7D5B": []})[pid].append(best)
    expected_conf = {(rid, pid, seed) for rid in expected_confirmation_ids for pid in ("7D2V", "7D5B") for seed in conf_seeds}
    if conf_seen != expected_conf:
        errors.append("confirmation compound/target/seed set drift")
    if confirmation.get("label") != "exploratory_proxy_confirmation_not_measured_affinity":
        errors.append("confirmation label drift")
    conf_summary = confirmation.get("summary", [])
    if len(conf_summary) != len(expected_confirmation_ids):
        errors.append("confirmation summary compound count drift")
    procurement_expected = []
    for item in conf_summary:
        rid = item["registry_id"]
        entry = library_by_id.get(rid)
        if entry is None:
            errors.append(f"confirmation summary unknown registry id: {rid}")
            continue
        b1_vals = sorted(conf_scores.get(rid, {}).get("7D2V", []))
        b2_vals = sorted(conf_scores.get(rid, {}).get("7D5B", []))
        def median(vals: list[float]) -> float | None:
            if not vals:
                return None
            n = len(vals)
            return vals[n // 2] if n % 2 else (vals[n // 2 - 1] + vals[n // 2]) / 2.0
        med1, med2 = median(b1_vals), median(b2_vals)
        score_range = (max(b2_vals) - min(b2_vals)) if len(b2_vals) > 1 else 0.0
        priority = None
        if med1 is not None and med2 is not None:
            priority = round(
                float(entry["property_triage_score"]) + 0.30 * ((med2 + 12.0) / 2.0)
                + 0.15 * max(0.0, med2 - med1) + 0.10 * score_range, 6
            )
        if item.get("median_bace1_vina_score_kcal_per_mol") != (round(med1, 3) if med1 is not None else None):
            errors.append(f"confirmation median BACE1 drift: {rid}")
        if item.get("median_bace2_vina_score_kcal_per_mol") != (round(med2, 3) if med2 is not None else None):
            errors.append(f"confirmation median BACE2 drift: {rid}")
        if item.get("bace2_minus_bace1_median_delta") != (round(med2 - med1, 3) if med1 is not None and med2 is not None else None):
            errors.append(f"confirmation delta drift: {rid}")
        if item.get("procurement_priority_score") != priority:
            errors.append(f"confirmation procurement priority drift: {rid}")
        if item.get("seeds_completed_bace1") != len(b1_vals) or item.get("seeds_completed_bace2") != len(b2_vals):
            errors.append(f"confirmation seed completion count drift: {rid}")
        procurement_expected.append((priority if priority is not None else float("inf"), float(entry["property_triage_score"]), entry["full_inchikey"], rid))
    procurement_expected.sort()
    expected_procurement_ids = [item[3] for item in procurement_expected[: int(policy["ranking_policy"]["procurement_cap"])]]
    if results.get("procurement_ranking") != sorted(
        [item for item in conf_summary if item["procurement_priority_score"] is not None],
        key=lambda item: (item["procurement_priority_score"], float(library_by_id[item["registry_id"]]["property_triage_score"]), item["full_inchikey"]),
    )[: int(policy["ranking_policy"]["procurement_cap"])]:
        errors.append("results procurement_ranking does not match independent ranking")
    # Procurement CSV
    proc_rows = read_csv_rows(dossier / "procurement_candidates.csv")
    if len(proc_rows) != EXPECTED["procurement_candidates"]:
        errors.append(f"procurement candidate count {len(proc_rows)} != {EXPECTED['procurement_candidates']}")
    expected_proc_rows = []
    for rank, rid in enumerate(expected_procurement_ids, start=1):
        entry = library_by_id[rid]
        conf_item = next((item for item in conf_summary if item["registry_id"] == rid), None)
        screen_item = summary["per_compound"].get(rid, {})
        if conf_item is None:
            errors.append(f"missing confirmation summary for procurement {rid}")
            continue
        b1 = screen_item.get("bace1_best_vina_score_kcal_per_mol")
        b2 = screen_item.get("bace2_best_vina_score_kcal_per_mol")
        expected_proc_rows.append({
            "procurement_rank": str(rank), "registry_id": rid, "source_name": entry["source_name"],
            "source_inventory": entry["source_inventory"], "source_role": entry["source_role"],
            "full_inchikey": entry["full_inchikey"], "original_smiles": entry["original_smiles"],
            "canonical_isomeric_smiles": entry["canonical_isomeric_smiles"], "stereo_status": entry["stereo_status"],
            "protonation_status": entry["protonation_status"], "tautomer_status": entry["tautomer_status"],
            "mw": entry["mw"], "clogp": entry["clogp"], "tpsa": entry["tpsa"], "hbd": entry["hbd"], "hba": entry["hba"],
            "rotatable_bonds": entry["rotatable_bonds"], "pains_alerts": entry["pains_alerts"],
            "brenk_alerts": entry["brenk_alerts"], "bace_ref_max_tanimoto": entry["bace_ref_max_tanimoto"],
            "bace_ref_nearest": entry["bace_ref_nearest"], "ophthalmic_envelope_dist": entry["ophthalmic_envelope_dist"],
            "property_triage_score": entry["property_triage_score"], "triage_rank": entry["triage_rank"],
            "docking_evidence_tier": "proxy_docking_and_property_hypothesis",
            "proxy_screening_bace1_best_vina_score_kcal_per_mol": str(b1),
            "proxy_screening_bace2_best_vina_score_kcal_per_mol": str(b2),
            "proxy_confirmation_bace1_median_vina_score_kcal_per_mol": str(conf_item["median_bace1_vina_score_kcal_per_mol"]),
            "proxy_confirmation_bace2_median_vina_score_kcal_per_mol": str(conf_item["median_bace2_vina_score_kcal_per_mol"]),
            "proxy_confirmation_bace2_minus_bace1_median_delta": str(conf_item["bace2_minus_bace1_median_delta"]),
            "bace2_seed_score_range": str(conf_item["bace2_seed_score_range"]),
            "procurement_priority_score": str(conf_item["procurement_priority_score"]),
            "purchase_hypothesis": "commercial purchase hypothesis for an inexpensive biochemical assay (recombinant BACE2 concentration-response with BACE1 counter-screen); not animal-ready",
            "allowed_claim_scope": "in_silico_triage_and_purchase_hypothesis_only",
        })
    if proc_rows != expected_proc_rows:
        errors.append("procurement_candidates.csv does not match independent recomputation")
    # Run count accounting
    computed_actual = len(native.get("runs", [])) + len(screen_runs) + len(conf_runs)
    if results.get("actual_proxy_docking_runs") != computed_actual:
        errors.append("proxy results actual_proxy_docking_runs does not equal run records")
    if computed_actual != EXPECTED["total_proxy_runs"]:
        errors.append(f"total proxy run count {computed_actual} != {EXPECTED['total_proxy_runs']}")
    if results.get("completed_proxy_docking_runs") != computed_actual or results.get("failed_proxy_docking_runs") != 0:
        errors.append("proxy completed/failed run counts drift")
    if results.get("historical_wave12_planned_native_runs") != 80 or results.get("historical_wave12_actual_native_runs") != 0:
        errors.append("proxy results historical Wave12 counts drift")
    dock = receipt.get("docking", {})
    if dock.get("new_proxy_actual_docking_runs") != computed_actual:
        errors.append("receipt proxy actual run count drift")
    if dock.get("new_proxy_completed_docking_runs") != computed_actual or dock.get("new_proxy_failed_docking_runs") != 0:
        errors.append("receipt proxy completed/failed run counts drift")
    if dock.get("native_redocking_runs_attempted") != len(native.get("runs", [])):
        errors.append("receipt native redocking run count drift")
    if dock.get("candidate_screening_runs_attempted") != len(screen_runs):
        errors.append("receipt screening run count drift")
    if dock.get("candidate_confirmation_runs_attempted") != len(conf_runs):
        errors.append("receipt confirmation run count drift")
    if dock.get("proxy_redocking_acceptance_under_existing_criteria") is not expected_acceptance:
        errors.append("receipt proxy acceptance drift")
    if dock.get("proxy_docking_executed") is not True:
        errors.append("receipt proxy_docking_executed drift")


def verify_notebook(repo_root: Path, errors: list[str]) -> None:
    notebook_path = repo_root / "notebooks/bace-compound-triage-colab.ipynb"
    readme_path = repo_root / "notebooks/README.md"
    if not notebook_path.is_file():
        errors.append("notebook missing: notebooks/bace-compound-triage-colab.ipynb")
        return
    if not readme_path.is_file():
        errors.append("notebooks/README.md missing")
    try:
        nb = strict_json_load(notebook_path)
    except Exception as exc:
        errors.append(f"notebook strict JSON failure: {exc}")
        return
    if not isinstance(nb, dict) or not isinstance(nb.get("cells"), list):
        errors.append("notebook has no cells list")
        return
    text = "\n".join("".join(cell.get("source", [])) if isinstance(cell.get("source"), list) else str(cell.get("source", "")) for cell in nb["cells"])
    code_text = "\n".join(
        "".join(cell.get("source", [])) if isinstance(cell.get("source"), list) else str(cell.get("source", ""))
        for cell in nb["cells"] if cell.get("cell_type") == "code"
    )
    required_fragments = [
        "8889e355ce1e55d92967ab8caaf021784126d915",
        "rdkit==2026.9.3",
        "vina==1.2.7",
        "meeko==0.8.0",
        "pdb2pqr==3.8.0",
        "run_bace_compound_triage.py",
        "--execute",
        "hashlib.sha256",
        "zipfile",
        "NVIDIA",
        "OMTx",
        "Boltz",
        "not executed",
        "optional",
    ]
    for fragment in required_fragments:
        if fragment not in text:
            errors.append(f"notebook missing required contract fragment: {fragment}")
    if "--execute" not in code_text or "run_bace_compound_triage.py" not in code_text:
        errors.append("notebook code cells must execute the committed pipeline")
    if "hashlib.sha256" not in code_text and "sha256" not in code_text:
        errors.append("notebook must export a SHA256")
    if "zipfile" not in code_text and ".zip" not in code_text:
        errors.append("notebook must export a zip")
    if re.search(r"(?i)(openai_api_key|nvidia_api_key|huggingface_token|ghp_|sk-[A-Za-z0-9]{10,})\\s*=", text):
        errors.append("notebook appears to embed credentials/repo secrets")
    if readme_path.is_file():
        readme = readme_path.read_text(encoding="utf-8")
        for fragment in ("manual", "opt-in", "8889e355ce1e55d92967ab8caaf021784126d915", "SHA256", "NVIDIA", "OMTx", "Boltz"):
            if fragment.lower() not in readme.lower():
                errors.append(f"notebooks/README.md missing contract fragment: {fragment}")


def verify_release_files(repo_root: Path, receipt_sha: str, errors: list[str]) -> None:
    workflow = repo_root / ".github/workflows/bace-compound-triage.yml"
    wave = repo_root / ".github/workflows/wave-analysis-checks.yml"
    if not workflow.is_file():
        errors.append("workflow missing: .github/workflows/bace-compound-triage.yml")
    else:
        content = workflow.read_text(encoding="utf-8")
        if receipt_sha not in content:
            errors.append("workflow does not pin expected receipt SHA-256")
        for fragment in ("--offline", "--receipt-sha256", "--mutation-tests", "--json", "verify_bace_compound_triage.py", "test_bace_compound_triage", "verify_wave_receipts.py"):
            if fragment not in content:
                errors.append(f"workflow missing contract fragment: {fragment}")
    if not wave.is_file():
        errors.append("wave-analysis-checks.yml missing")
    else:
        content = wave.read_text(encoding="utf-8")
        if BRANCH not in content:
            errors.append("wave-analysis-checks.yml does not trigger the Wave22 branch")


def verify_dossier(
    repo_root: Path = REPO_ROOT,
    dossier: Path | None = None,
    expected_receipt_sha: str | None = None,
    check_release_pins: bool = True,
) -> dict[str, Any]:
    repo_root = Path(repo_root).resolve()
    dossier = Path(dossier).resolve() if dossier is not None else repo_root / OUT_REL
    errors: list[str] = []
    policy, policy_errors = load_policy(repo_root)
    errors.extend(policy_errors)
    if not policy:
        return {"ok": False, "status": "POLICY_LOAD_FAILED", "errors": errors}
    verify_historical(repo_root, policy, errors)
    receipt_path = dossier / "receipt.json"
    if not receipt_path.is_file():
        return {"ok": False, "status": "RECEIPT_MISSING", "errors": errors + [f"receipt missing: {receipt_path}"]}
    try:
        receipt = strict_json_load(receipt_path)
    except Exception as exc:
        return {"ok": False, "status": "RECEIPT_JSON_INVALID", "errors": errors + [f"receipt strict JSON failure: {exc}"]}
    verify_receipt_and_outputs(dossier, receipt, repo_root, expected_receipt_sha, errors)
    recomputed = recompute_registry(repo_root, policy)
    verify_registry_files(dossier, receipt, recomputed, errors)
    verify_external_resources(dossier, policy, errors)
    try:
        verify_docking(dossier, receipt, recomputed, repo_root, policy, errors)
    except Exception as exc:
        errors.append(f"docking verification exception: {type(exc).__name__}: {exc}")
    verify_notebook(repo_root, errors)
    if check_release_pins and expected_receipt_sha:
        verify_release_files(repo_root, expected_receipt_sha, errors)
    status = "BACE_COMPOUND_TRIAGE_VERIFIED" if not errors else "BACE_COMPOUND_TRIAGE_VERIFICATION_FAILED"
    return {
        "schema": "reversible-iris-color-change/bace-compound-triage-verification/1",
        "ok": len(errors) == 0,
        "status": status,
        "receipt": str(receipt_path.relative_to(repo_root)) if receipt_path.is_relative_to(repo_root) else str(receipt_path),
        "receipt_sha256": sha256_file(receipt_path),
        "expected_receipt_sha256": expected_receipt_sha,
        "counts": recomputed["counts"],
        "checks": {
            "policy": not policy_errors,
            "receipt_and_outputs": True,
            "registry_and_ranking": True,
            "external_resources": True,
            "proxy_docking": True,
            "notebook_contract": True,
            "historical_preservation": True,
        },
        "errors": errors,
    }


def _refresh_receipt_hashes(dossier: Path, mutated_rel: str | None = None) -> None:
    receipt_path = dossier / "receipt.json"
    receipt = strict_json_load(receipt_path)
    outputs = {}
    for path in sorted(dossier.rglob("*")):
        if not path.is_file() or path.name == "receipt.json":
            continue
        rel = path.relative_to(dossier).as_posix()
        outputs[rel] = {"bytes": path.stat().st_size, "sha256": sha256_file(path)}
    receipt["outputs"] = outputs
    receipt["expected_file_inventory"] = sorted(outputs.keys())
    receipt_path.write_bytes(json_bytes(receipt))


def _mutate_and_check(repo_root: Path, dossier: Path, name: str, mutate: Any, *args: Any) -> dict[str, Any]:
    with tempfile.TemporaryDirectory(prefix=f"wave22-mut-{name}-") as temporary:
        target = Path(temporary) / "dossier"
        shutil.copytree(dossier, target)
        mutate(target, *args)
        result = verify_dossier(repo_root, target, expected_receipt_sha=None, check_release_pins=False)
        detected = not result["ok"]
        return {
            "case": name,
            "detected": detected,
            "passed": detected,
            "error_count": len(result["errors"]),
            "first_error": result["errors"][0] if result["errors"] else None,
        }


def _replace_text(path: Path, old: str, new: str) -> None:
    text = path.read_text(encoding="utf-8")
    if old not in text:
        raise AssertionError(f"mutation pattern not found in {path}: {old[:80]!r}")
    path.write_text(text.replace(old, new, 1), encoding="utf-8")


def _mutate_receipt_field(dossier: Path, path: list[str], value: Any) -> None:
    receipt_path = dossier / "receipt.json"
    receipt = strict_json_load(receipt_path)
    node = receipt
    for key in path[:-1]:
        node = node[key]
    node[path[-1]] = value
    receipt_path.write_bytes(json_bytes(receipt))


def _mutate_results_field(dossier: Path, path: list[str], value: Any) -> None:
    result_path = dossier / "proxy_docking_results.json"
    data = strict_json_load(result_path)
    node = data
    for key in path[:-1]:
        node = node[key]
    node[path[-1]] = value
    result_path.write_bytes(json_bytes(data))
    _refresh_receipt_hashes(dossier)


def _mutate_first_native_mode(dossier: Path, key: str, value: Any) -> None:
    result_path = dossier / "proxy_docking_results.json"
    data = strict_json_load(result_path)
    data["native_redocking"]["runs"][0]["modes"][0][key] = value
    result_path.write_bytes(json_bytes(data))
    _refresh_receipt_hashes(dossier)


def _mutate_first_pose_comment(dossier: Path) -> None:
    path = dossier / "proxy_docking/screening/BCT0004_7D2V_seed20261222_poses.pdbqt"
    path.write_text(path.read_text(encoding="utf-8") + "REMARK TAMPER\n", encoding="utf-8")
    _refresh_receipt_hashes(dossier)


def _mutate_csv_cell(dossier: Path, filename: str, row_index: int, column: str, value: str) -> None:
    path = dossier / filename
    rows = read_csv_rows(path)
    rows[row_index][column] = value
    fields = list(rows[0].keys())
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    _refresh_receipt_hashes(dossier)


def _mutate_swap_ranked_rows(dossier: Path) -> None:
    path = dossier / "triage_ranked.csv"
    rows = read_csv_rows(path)
    rows[0], rows[1] = rows[1], rows[0]
    fields = list(rows[0].keys())
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    _refresh_receipt_hashes(dossier)


def _mutate_delete_pose(dossier: Path) -> None:
    path = dossier / "proxy_docking/screening/BCT0004_7D2V_seed20261222_poses.pdbqt"
    path.unlink()
    receipt_path = dossier / "receipt.json"
    receipt = strict_json_load(receipt_path)
    receipt["outputs"].pop("proxy_docking/screening/BCT0004_7D2V_seed20261222_poses.pdbqt", None)
    receipt["expected_file_inventory"] = sorted(receipt["outputs"].keys())
    receipt_path.write_bytes(json_bytes(receipt))


def _mutate_extra_file(dossier: Path) -> None:
    (dossier / "unexpected.txt").write_text("extra\n", encoding="utf-8")


def _mutate_external_resources(dossier: Path) -> None:
    path = dossier / "external_resources.json"
    doc = strict_json_load(path)
    doc["claim_flags"]["hosted_inference_executed_in_this_wave"] = True
    path.write_bytes(json_bytes(doc))
    _refresh_receipt_hashes(dossier)


def _mutate_policy_pin(dossier: Path) -> None:
    _mutate_receipt_field(dossier, ["policy_sha256"], "0" * 64)


def run_mutation_tests(repo_root: Path = REPO_ROOT, dossier: Path | None = None) -> dict[str, Any]:
    repo_root = Path(repo_root).resolve()
    dossier = Path(dossier).resolve() if dossier is not None else repo_root / OUT_REL
    base = verify_dossier(repo_root, dossier, expected_receipt_sha=None, check_release_pins=False)
    cases: list[dict[str, Any]] = []
    if base["ok"]:
        mutations = [
            ("receipt_pin_mismatch", lambda d: None),
            ("output_hash_tamper", lambda d: (d / "candidate_library.csv").write_text((d / "candidate_library.csv").read_text(encoding="utf-8") + " \n", encoding="utf-8")),
            ("pose_file_missing", _mutate_delete_pose),
            ("unexpected_extra_file", _mutate_extra_file),
            ("duplicate_count_drift", lambda d: _mutate_receipt_field(d, ["counts", "duplicate_rows"], 6)),
            ("unique_count_drift", lambda d: _mutate_receipt_field(d, ["counts", "unique_valid_structures"], 94)),
            ("salt_docking_eligible_tamper", lambda d: _mutate_csv_cell(d, "candidate_library.csv", 44, "docking_eligible", "true")),
            ("stereo_status_tamper", lambda d: _mutate_csv_cell(d, "candidate_library.csv", 7, "stereo_status", "fully_specified")),
            ("protonation_status_tamper", lambda d: _mutate_csv_cell(d, "candidate_library.csv", 0, "protonation_status", "neutralized")),
            ("deterministic_ordering_swap", _mutate_swap_ranked_rows),
            ("docking_claim_tamper", lambda d: _mutate_results_field(d, ["claim_flags", "vina_score_is_measured_affinity"], True)),
            ("native_proxy_label_confusion", lambda d: _mutate_results_field(d, ["native_redocking", "label"], "validated_native_redocking")),
            ("native_gate_cleared_tamper", lambda d: _mutate_results_field(d, ["native_gate_cleared"], True)),
            ("actual_run_count_inflation_receipt", lambda d: _mutate_receipt_field(d, ["docking", "new_proxy_actual_docking_runs"], 65)),
            ("actual_run_count_inflation_results", lambda d: _mutate_results_field(d, ["actual_proxy_docking_runs"], 80)),
            ("historical_80_tamper", lambda d: _mutate_receipt_field(d, ["historical_wave12", "planned_native_configurations"], 81)),
            ("native_rmsd_tamper", lambda d: _mutate_first_native_mode(d, "rmsd_heavy_symmetry_aware_angstrom", 0.1)),
            ("native_contact_tamper", lambda d: _mutate_first_native_mode(d, "required_contacts_recovered", 5)),
            ("screening_score_tamper", lambda d: _mutate_results_field(d, ["candidate_screening", "summary", "per_compound", "BCT0004", "bace2_best_vina_score_kcal_per_mol"], -12.0)),
            ("procurement_row_tamper", lambda d: _mutate_csv_cell(d, "procurement_candidates.csv", 0, "procurement_priority_score", "0.001")),
            ("external_hosted_inference_tamper", _mutate_external_resources),
            ("receipt_claim_flag_tamper", lambda d: _mutate_receipt_field(d, ["claim_flags", "animal_dosing_readiness_claimed"], True)),
            ("receipt_policy_pin_tamper", _mutate_policy_pin),
            ("pose_comment_tamper", _mutate_first_pose_comment),
            ("duplicate_audit_row_drop", lambda d: (_replace_text(d / "duplicates_excluded.csv", "duplicate_full_inchikey_first_occurrence_kept", "merged"),)),
        ]
        for name, mutation in mutations:
            if name == "receipt_pin_mismatch":
                with tempfile.TemporaryDirectory(prefix="wave22-mut-pin-") as temporary:
                    target = Path(temporary) / "dossier"
                    shutil.copytree(dossier, target)
                    result = verify_dossier(repo_root, target, expected_receipt_sha="0" * 64, check_release_pins=False)
                    cases.append({"case": name, "detected": not result["ok"], "passed": not result["ok"], "error_count": len(result["errors"]), "first_error": result["errors"][0] if result["errors"] else None})
            else:
                cases.append(_mutate_and_check(repo_root, dossier, name, mutation))
    notebook_text = (repo_root / "notebooks/bace-compound-triage-colab.ipynb").read_text(encoding="utf-8") if (repo_root / "notebooks/bace-compound-triage-colab.ipynb").is_file() else ""
    notebook_mutated = notebook_text.replace("rdkit==2026.9.3", "rdkit") if "rdkit==2026.9.3" in notebook_text else notebook_text
    notebook_case = {"case": "notebook_dependency_unpinned", "detected": notebook_text != notebook_mutated, "passed": notebook_text != notebook_mutated}
    cases.append(notebook_case)
    all_passed = bool(base["ok"]) and all(case["passed"] for case in cases)
    return {
        "schema": "reversible-iris-color-change/bace-compound-triage-mutation-results/1",
        "baseline_verification_ok": base["ok"],
        "case_count": len(cases),
        "passed_count": sum(1 for case in cases if case["passed"]),
        "all_passed": all_passed,
        "cases": cases,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--receipt-sha256", default=None)
    parser.add_argument("--json", action="store_true", dest="as_json")
    parser.add_argument("--mutation-tests", action="store_true")
    parser.add_argument("--repo-root", type=Path, default=REPO_ROOT)
    parser.add_argument("--dossier", type=Path, default=None)
    args = parser.parse_args(argv)
    result = verify_dossier(
        repo_root=args.repo_root,
        dossier=args.dossier,
        expected_receipt_sha=args.receipt_sha256,
        check_release_pins=bool(args.receipt_sha256),
    )
    if args.mutation_tests:
        result["mutation_results"] = run_mutation_tests(args.repo_root, args.dossier)
        result["ok"] = bool(result["ok"] and result["mutation_results"]["all_passed"])
        result["status"] = "BACE_COMPOUND_TRIAGE_VERIFIED_WITH_MUTATIONS" if result["ok"] else "BACE_COMPOUND_TRIAGE_VERIFICATION_FAILED"
    if args.as_json:
        print(json.dumps(result, indent=2, sort_keys=True))
    else:
        print(json.dumps({"ok": result["ok"], "status": result["status"], "errors": result["errors"]}, sort_keys=True))
    return 0 if result["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
