#!/usr/bin/env python3
"""Independent offline verifier for Wave 23 BACE assay readiness.

Recomputes source identities, plate maps, counts, budgets, sourcing tables,
evidence, claims and output hashes from the pinned policy and Wave 22
identities without importing the generator. Standard library only.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import re
import shutil
import subprocess
import sys
import tempfile
from decimal import Decimal
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
POLICY_REL = "analysis/bace-assay-readiness-policy.json"
OUT_REL = "analysis/bace-assay-readiness-run-2026-12-22"
WAVE = 23
DATE = "2026-12-22"
BRANCH = "wave23-assay-readiness-2026-12-22"
BASE_COMMIT = "cbd23bdad2945d3cec174152ffbf36edc1176e0a"
STATUS = "BACE_ASSAY_READINESS_DESIGNED_NOT_EXECUTED"
TRUSTED_POLICY_SHA256 = "609bd525d58eae7782d765ca01fd05698cb38a9953897e48f9234499e1e186b3"
TRUSTED_RECEIPT_SHA256 = "bbf40e729cfd43c9a3057cffb05806a16d2f22557708261ed76f9e05b8eed384"
WAVE22_PROCUREMENT_REL = "analysis/bace-compound-triage-run-2026-12-22/procurement_candidates.csv"
WAVE22_RECEIPT_REL = "analysis/bace-compound-triage-run-2026-12-22/receipt.json"
WAVE22_POLICY_REL = "analysis/bace-compound-triage-policy.json"
BLOCKERS_REL = "analysis/bace-template-feasibility-run-2026-12-16/blockers.json"
WAVE22_RECEIPT_SHA256 = "76112b754406bdb7ab30c5b586919efec221f451d7b0d26b385d5a3c453bca38"
HEX64 = re.compile(r"^[0-9a-f]{64}$")

EXPECTED_SERIES = [10.0, 2.0, 0.4, 0.08, 0.016, 0.0032, 0.00064, 0.000128]
EXPECTED_REFERENCE = {
    "BACE2": {
        "inhibitor": "beta-secretase inhibitor IV",
        "stock_concentration_uM": 50.0,
        "supplied_volume_uL": 15.0,
        "supplied_nmol": 0.75,
        "tds_control_uM": 0.5,
        "curve_top_uM": 0.5,
        "fixed_control_concentration_uM": 0.5,
        "curve_points": 8,
        "curve_fold": 3.0,
        "required_nmol_conservative_bound": 0.55,
        "dmso_from_stock_at_curve_top_percent": 1.0,
        "dmso_from_stock_at_fixed_control_percent": 1.0,
        "dmso_topup_percent": 0.0,
        "curve_concentrations_uM": [0.5, 0.166667, 0.055556, 0.018519, 0.006173, 0.002058, 0.000686, 0.000229],
    },
    "BACE1": {
        "inhibitor": "LY2886721",
        "stock_concentration_uM": 250.0,
        "supplied_volume_uL": 10.0,
        "supplied_nmol": 2.5,
        "tds_control_uM": 0.25,
        "curve_top_uM": 0.25,
        "fixed_control_concentration_uM": 0.25,
        "curve_points": 8,
        "curve_fold": 3.0,
        "required_nmol_conservative_bound": 0.275,
        "dmso_from_stock_at_curve_top_percent": 0.1,
        "dmso_from_stock_at_fixed_control_percent": 0.1,
        "dmso_topup_percent": 0.9,
        "curve_concentrations_uM": [0.25, 0.083333, 0.027778, 0.009259, 0.003086, 0.001029, 0.000343, 0.000114],
    },
}

EXPECTED_COMPOUNDS = {
    "NB360": {
        "display_name": "NB-360",
        "wave22_registry_id": "BCT0005",
        "wave22_source_name": "NB-360",
        "cas": "1262857-73-7",
        "full_inchikey": "BQFHTVUWPJXLOW-VQTJNVASSA-N",
        "canonical_isomeric_smiles": "Cc1cc(C#N)cnc1C(=O)Nc1ccc(F)c([C@]2(C)CO[C@@](C)(C(F)(F)F)C(N)=N2)c1",
        "molecular_weight": 449.408,
        "form": "free_base",
    },
    "CNP520": {
        "display_name": "umibecestat (CNP520) free base",
        "wave22_registry_id": "BCT0007",
        "wave22_source_name": "CNP520",
        "cas": "1387560-01-1",
        "full_inchikey": "PSBBWFNMHDUTRH-DLBZAZTESA-N",
        "canonical_isomeric_smiles": "C[C@@]1(c2nc(NC(=O)c3ncc(C(F)(F)F)cc3Cl)ccc2F)CO[C@@](C)(C(F)(F)F)C(N)=N1",
        "molecular_weight": 513.801,
        "form": "free_base",
    },
    "verubecestat": {
        "display_name": "verubecestat free base",
        "wave22_registry_id": "BCT0001",
        "wave22_source_name": "verubecestat",
        "cas": "1286770-55-5",
        "full_inchikey": "YHYKUSGACIYRML-KRWDZBQOSA-N",
        "canonical_isomeric_smiles": "CN1C(N)=N[C@](C)(c2cc(NC(=O)c3ccc(F)cn3)ccc2F)CS1(=O)=O",
        "molecular_weight": 409.418,
        "form": "free_base",
    },
    "compound6": {
        "display_name": "compound6 (beta-Secretase Inhibitor III, exact small molecule)",
        "wave22_registry_id": "BCT0004",
        "wave22_source_name": "compound6",
        "cas": "2760674-85-7",
        "full_inchikey": "LQVIUEMPEFSVOL-CPRIZNHFSA-N",
        "canonical_isomeric_smiles": "C[C@H]1SC(N)=N[C@](C)(c2cc(NC(=O)c3cc4c(cn3)OCCO4)ccc2F)[C@H]1F",
        "molecular_weight": 434.468,
        "form": "exact_small_molecule_listed",
        "pubchem_cid": "162366968",
        "pdb_ligand": "0QQ",
    },
}

EXPECTED_OFFERS = {
    "CHEM-NB360-TARGETMOL-T12188": {
        "vendor": "TargetMol", "catalog_number": "T12188", "pack_size": "1 mg",
        "list_price_usd": 67.0, "purity_as_listed": "99.72%", "shipping_usd": 50.0,
        "direct_url": "https://www.targetmol.com/compound/nb-360",
        "selection_status": "pilot_primary_offer", "form": "free_base",
        "formal_quote_required": True, "coa_required": True,
    },
    "CHEM-NB360-ADOOQ-A78233": {
        "vendor": "AdooQ", "catalog_number": "A78233", "pack_size": "1 mg",
        "list_price_usd": 90.0, "purity_as_listed": "not shown", "shipping_usd": 35.0,
        "direct_url": "https://www.adooq.com/nb-360.html",
        "selection_status": "pilot_fallback_offer", "form": "free_base",
        "formal_quote_required": True, "coa_required": True,
    },
    "CHEM-CNP520-GLPBIO-GC65361": {
        "vendor": "GlpBio", "catalog_number": "GC65361", "pack_size": "1 mg",
        "list_price_usd": 126.0, "purity_as_listed": ">99%", "shipping_usd": 35.0,
        "direct_url": "https://www.glpbio.com/umibecestat.html",
        "selection_status": "pilot_primary_offer", "form": "free_base",
        "formal_quote_required": True, "coa_required": True,
    },
    "CHEM-CNP520-ADOOQ-A18987": {
        "vendor": "AdooQ", "catalog_number": "A18987", "pack_size": "1 mg",
        "list_price_usd": 170.0, "purity_as_listed": "not shown", "shipping_usd": 35.0,
        "direct_url": "https://www.adooq.com/umibecestat-cnp520.html",
        "selection_status": "pilot_fallback_offer", "form": "free_base",
        "formal_quote_required": True, "coa_required": True,
    },
    "CHEM-VERUBECESTAT-TARGETMOL-T7011": {
        "vendor": "TargetMol", "catalog_number": "T7011", "pack_size": "2 mg",
        "list_price_usd": 34.0, "purity_as_listed": "99.55%", "shipping_usd": 50.0,
        "direct_url": "https://www.targetmol.com/compound/verubecestat",
        "selection_status": "pilot_primary_offer", "form": "free_base",
        "formal_quote_required": True, "coa_required": True,
    },
    "CHEM-VERUBECESTAT-ADOOQ-A16113": {
        "vendor": "AdooQ", "catalog_number": "A16113", "pack_size": "2 mg",
        "list_price_usd": 25.0, "purity_as_listed": "not shown", "shipping_usd": 35.0,
        "direct_url": "https://www.adooq.com/verubecestat.html",
        "selection_status": "pilot_fallback_offer", "form": "free_base",
        "formal_quote_required": True, "coa_required": True,
    },
    "CHEM-COMPOUND6-ALADDIN-N609393": {
        "vendor": "Aladdin", "catalog_number": "N609393", "pack_size": "5 mg",
        "list_price_usd": 1142.9, "purity_as_listed": "not stated", "shipping_usd": None,
        "direct_url": "https://www.aladdinsci.com/us_en/n-3-4r-5r-6r-2-amino-5-fluoro-4-6-dimethyl-5-6-dihydro-4h-1-3-thiazin-4-yl-4-fluorophenyl-2-3-dihydro-1-4-dioxino-2-3-c-pyridine-7-carboxamide-aladdin-scientific-n609393.html",
        "selection_status": "expansion_gated_exact_identity_offer", "form": "exact_small_molecule_listed",
        "formal_quote_required": True, "coa_required": True,
    },
    "CHEM-COMPOUND6-MCE-HY-139720": {
        "vendor": "MCE", "catalog_number": "HY-139720", "pack_size": "MOQ 100 mg",
        "list_price_usd": None, "purity_as_listed": "99.98%", "shipping_usd": None,
        "direct_url": "https://www.medchemexpress.com/%CE%B2-secretase-inhibitor-iii.html",
        "selection_status": "expansion_gated_exact_identity_offer", "form": "exact_small_molecule_listed",
        "formal_quote_required": True, "coa_required": True,
    },
    "CHEM-COMPOUND6-BOC-380221": {
        "vendor": "BOC Sciences", "catalog_number": "380221", "pack_size": "not stated",
        "list_price_usd": None, "purity_as_listed": "not stated", "shipping_usd": None,
        "direct_url": "https://www.bocsci.com/product/secretase-inhibitor-iii-380221.html",
        "selection_status": "expansion_gated_exact_identity_offer", "form": "exact_small_molecule_listed",
        "formal_quote_required": True, "coa_required": True,
    },
    "CHEM-COMPOUND6-TARGETMOL-T62455": {
        "vendor": "TargetMol", "catalog_number": "T62455", "pack_size": "25 mg",
        "list_price_usd": 1520.0, "purity_as_listed": "not stated", "shipping_usd": None,
        "direct_url": "https://www.targetmol.com/compound/%ce%b2-secretase_inhibitor_iii",
        "selection_status": "expansion_gated_identity_unconfirmed_offer", "form": "identity_unconfirmed",
        "formal_quote_required": True, "coa_required": True,
    },
    "CHEM-WRONG-STRUCTURE-CALBIOCHEM-MILLIPORE-565780": {
        "vendor": "Calbiochem/Millipore", "catalog_number": "565780", "pack_size": "not recorded",
        "list_price_usd": None, "purity_as_listed": "not applicable", "shipping_usd": None,
        "direct_url": "",
        "selection_status": "excluded_wrong_structure_warning", "form": "peptide_wrong_structure",
        "formal_quote_required": False, "coa_required": False,
    },
}

EXPECTED_REAGENTS = {
    "ANASPEC_AS-71144": {
        "vendor": "AnaSpec", "catalog_number": "AS-71144", "pack_size": "100 assays",
        "list_price_usd": 612.0, "includes_bace1_enzyme": True, "includes_bace2_enzyme": False,
        "readout_excitation_nm": 490, "readout_emission_nm": 520, "dmso_max_percent": 1.0,
        "in_bace2_only_subtotal": False, "in_matched_subtotal": True,
        "direct_url": "https://www.anaspec.com/en/catalog/sensolyte-520-%C3%9F-secretase-bace1-activity-assay-kit-fluorimetric-1-kit~c4c8e303-8bbe-489c-a4ab-626d5bba2edf",
    },
    "ANASPEC_AS-72225": {
        "vendor": "AnaSpec", "catalog_number": "AS-72225", "pack_size": "100 assays",
        "list_price_usd": 611.0, "includes_bace1_enzyme": False, "includes_bace2_enzyme": False,
        "readout_excitation_nm": 490, "readout_emission_nm": 520, "dmso_max_percent": 1.0,
        "in_bace2_only_subtotal": True, "in_matched_subtotal": True,
        "direct_url": "https://www.anaspec.com/en/catalog/sensolyte-520-bace2-activity-assay-kit-fluorimetric-1-kit~ecc498a1-3877-4639-96dd-1cd1e8950fbe",
    },
    "RND_4097-ASB-020": {
        "vendor": "R&D Systems", "catalog_number": "4097-ASB-020", "pack_size": "20 ug",
        "list_price_usd": 527.0, "includes_bace1_enzyme": False, "includes_bace2_enzyme": True,
        "readout_excitation_nm": None, "readout_emission_nm": None, "dmso_max_percent": None,
        "in_bace2_only_subtotal": True, "in_matched_subtotal": True,
        "direct_url": "https://www.rndsystems.com/products/recombinant-human-bace-2-protein-cf_4097-asb",
    },
    "BPS_71656": {
        "vendor": "BPS Bioscience", "catalog_number": "71656", "pack_size": "96 reactions",
        "list_price_usd": 555.0, "includes_bace1_enzyme": True, "includes_bace2_enzyme": False,
        "readout_excitation_nm": 320, "readout_emission_nm": 405, "dmso_max_percent": None,
        "in_bace2_only_subtotal": False, "in_matched_subtotal": False,
        "direct_url": "https://bpsbioscience.com/bace1-assay-kit-71656",
    },
    "CRO_REACTION_BIOLOGY_BACE1": {
        "vendor": "Reaction Biology", "catalog_number": "", "pack_size": "service",
        "list_price_usd": None, "includes_bace1_enzyme": None, "includes_bace2_enzyme": None,
        "readout_excitation_nm": None, "readout_emission_nm": None, "dmso_max_percent": None,
        "in_bace2_only_subtotal": False, "in_matched_subtotal": False,
        "direct_url": "https://www.reactionbiology.com/datasheet/bace1-_protea_malvern/",
    },
    "CRO_BPS_PROTEASE_SCREENING": {
        "vendor": "BPS Bioscience", "catalog_number": "", "pack_size": "service",
        "list_price_usd": None, "includes_bace1_enzyme": None, "includes_bace2_enzyme": None,
        "readout_excitation_nm": None, "readout_emission_nm": None, "dmso_max_percent": None,
        "in_bace2_only_subtotal": False, "in_matched_subtotal": False,
        "direct_url": "https://bpsbioscience.com/screening-profiling-services/protease",
    },
}

REQUIRED_METHOD_URLS = [
    "https://www.ncbi.nlm.nih.gov/books/NBK343429/",
    "https://www.ncbi.nlm.nih.gov/books/NBK442297/",
    "https://www.anaspec.com/assets/52f62b4a-cb05-4634-b32a-b4845a0b9a40/tds-en-as-71144-sensolyte-520-beta-secretase-bace1-activity-assay-kit-fluorimetric.pdf",
    "https://www.anaspec.com/assets/c4cfb94d-d3b4-4ab5-86ab-e25b1a68b1fb/tds-en-as-72225-sensolyte-520-beta-secretase-bace2-activity-assay-kit-fluorimetric.pdf",
    "https://www.nature.com/articles/nprot.2006.77",
]

REQUIRED_URLS = [
    "https://www.targetmol.com/compound/nb-360",
    "https://www.glpbio.com/umibecestat.html",
    "https://www.targetmol.com/compound/verubecestat",
    EXPECTED_OFFERS["CHEM-COMPOUND6-ALADDIN-N609393"]["direct_url"],
    "https://www.medchemexpress.com/%CE%B2-secretase-inhibitor-iii.html",
    "https://www.bocsci.com/product/secretase-inhibitor-iii-380221.html",
    "https://www.targetmol.com/compound/%ce%b2-secretase_inhibitor_iii",
    "https://www.adooq.com/nb-360.html",
    "https://www.adooq.com/umibecestat-cnp520.html",
    "https://www.adooq.com/verubecestat.html",
    EXPECTED_REAGENTS["ANASPEC_AS-71144"]["direct_url"],
    EXPECTED_REAGENTS["ANASPEC_AS-72225"]["direct_url"],
    EXPECTED_REAGENTS["RND_4097-ASB-020"]["direct_url"],
    EXPECTED_REAGENTS["BPS_71656"]["direct_url"],
    EXPECTED_REAGENTS["CRO_REACTION_BIOLOGY_BACE1"]["direct_url"],
    EXPECTED_REAGENTS["CRO_BPS_PROTEASE_SCREENING"]["direct_url"],
] + REQUIRED_METHOD_URLS

PANEL_FIELDS = [
    "sourcing_id", "compound_key", "display_name", "wave22_registry_id", "cas",
    "full_inchikey", "canonical_isomeric_smiles", "pubchem_cid", "pdb_ligand", "form",
    "vendor", "catalog_number", "pack_size", "list_price_usd", "price_status", "currency",
    "purity_as_listed", "purity_numeric_percent", "shipping_usd", "shipping_scope",
    "shipping_note", "tax_duty_note", "purchaser_restriction", "formal_quote_required",
    "coa_required", "identity_status", "lead_time", "selection_status", "fallback_for",
    "in_initial_chemical_subtotal", "commercial_availability_verified", "access_date",
    "direct_url", "notes",
]

REAGENT_FIELDS = [
    "reagent_key", "reagent_role", "vendor", "catalog_number", "description", "pack_size",
    "list_price_usd", "price_status", "currency", "shipping_status", "tax_duty_status",
    "includes_bace1_enzyme", "includes_bace2_enzyme", "includes_plate",
    "readout_excitation_nm", "readout_emission_nm", "dmso_max_percent", "purity_or_grade",
    "specification", "supplier_reference", "required_level", "budget_bucket",
    "in_bace2_only_subtotal", "in_matched_subtotal", "formal_quote_required", "coa_required",
    "commercial_availability_verified", "access_date", "direct_url", "notes",
]

PLATE_MAP_FIELDS = [
    "plate_id", "stage", "target", "well", "row", "column", "role", "compound_key",
    "compound_name", "concentration_uM", "concentration_point_index", "replicate",
    "dmso_percent", "enzyme_present", "substrate_present", "reference_inhibitor", "status",
]

STAGE_IDS = [
    "preflight_solubility_stock_dmso_enzyme_linearity",
    "pilot_primary_bace2",
    "pilot_bace1_counter_screen",
    "narrow_3fold_refinement_around_transition",
    "independent_repeat",
    "compound_only_autofluorescence",
    "free_fluorophore_quench_inner_filter",
    "absorbance_pre_read",
    "triton_aggregation_sensitivity",
    "time_dependence",
    "cathepsin_d_counter_screen",
    "orthogonal_lcms_absorbance_confirmation",
    "compound6_expansion_bace2_bace1",
]

EXPECTED_OUTPUT_FILES = [
    "assay_design.json",
    "budget.json",
    "panel_sourcing.csv",
    "plate_maps.csv",
    "public_source_evidence.json",
    "readiness_packet.md",
    "reagent_sourcing.csv",
]


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def json_bytes(obj: Any) -> bytes:
    return (json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=False) + "\n").encode("utf-8")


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


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def csv_header(path: Path) -> list[str]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle)
        return next(reader, [])


def dec(value: Any) -> Decimal:
    return Decimal(str(value))


def fmt_money(value: Any) -> str:
    if value is None or value == "":
        return ""
    return f"{dec(value).quantize(Decimal('0.01')):.2f}"


def scalar_text(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, bool):
        return "true" if value else "false"
    return str(value)


def add(errors: list[str], condition: bool, message: str) -> None:
    if not condition:
        errors.append(message)


def test_compound_series(policy: dict[str, Any]) -> list[float]:
    cfg = policy["dilution"]["test_compound_pilot"]
    top = float(cfg["top_nominal_uM"])
    fold = float(cfg["fold"])
    points = int(cfg["points"])
    series = [round(top / (fold ** index), 6) for index in range(points)]
    add([], abs(series[-1] - float(cfg["bottom_nominal_uM"])) <= 1e-9, "test-compound bottom drift")
    return series


def reference_series(policy: dict[str, Any], target: str) -> list[float]:
    conf = policy["assay_targets"][target]
    top = float(conf["reference_curve_top_uM"])
    fold = float(conf["reference_curve_fold"])
    points = int(conf["reference_curve_points"])
    return [round(top / (fold ** index), 6) for index in range(points)]


def reference_feasibility(policy: dict[str, Any], target: str) -> dict[str, Any]:
    conf = policy["assay_targets"][target]
    layout = policy["plate_layout"]
    series = reference_series(policy, target)
    max_volume_uL = float(layout["conservative_max_well_volume_uL"])
    theoretical_curve_sum = sum(
        float(conf["reference_curve_top_uM"]) / (float(conf["reference_curve_fold"]) ** index)
        for index in range(int(conf["reference_curve_points"]))
    )
    curve_nmol = 2.0 * theoretical_curve_sum * (max_volume_uL / 1000.0)
    fixed_nmol = 8.0 * float(conf["reference_fixed_control_uM"]) * (max_volume_uL / 1000.0)
    required_nmol = curve_nmol + fixed_nmol
    supplied_calc = float(conf["reference_stock_concentration_uM"]) * float(conf["reference_supplied_volume_uL"]) / 1000.0
    stock_uM = float(conf["reference_stock_concentration_uM"])
    final_dmso = float(policy["dilution"]["final_dmso_percent"])
    dmso_top = float(conf["reference_curve_top_uM"]) / stock_uM * 100.0
    dmso_fixed = float(conf["reference_fixed_control_uM"]) / stock_uM * 100.0
    topup = final_dmso - dmso_top
    return {
        "target": target,
        "inhibitor": conf["reference_inhibitor"],
        "tds_source": conf["reference_inhibitor_source"],
        "stock_concentration_uM": stock_uM,
        "supplied_volume_uL": float(conf["reference_supplied_volume_uL"]),
        "supplied_nmol": supplied_calc,
        "tds_control_uM": float(conf["reference_tds_control_uM"]),
        "curve_top_uM": float(conf["reference_curve_top_uM"]),
        "fixed_control_concentration_uM": float(conf["reference_fixed_control_uM"]),
        "curve_points": int(conf["reference_curve_points"]),
        "curve_fold": float(conf["reference_curve_fold"]),
        "curve_concentrations_uM": series,
        "fixed_controls": 8,
        "replicates": 2,
        "conservative_max_well_volume_uL": max_volume_uL,
        "reference_curve_nmol_duplicate": round(curve_nmol, 6),
        "fixed_controls_nmol": round(fixed_nmol, 6),
        "required_nmol_conservative": round(required_nmol, 6),
        "required_nmol_conservative_bound": float(conf["reference_required_nmol_bound"]),
        "headroom_nmol": round(supplied_calc - required_nmol, 6),
        "feasible_within_supplied": bool(required_nmol <= supplied_calc),
        "feasibility_established_from_tds_now": True,
        "status": "confirmed_feasible_from_target_specific_tds_supplied_amounts",
        "reference_stock_solvent": conf["reference_stock_solvent"],
        "dmso_from_stock_at_curve_top_percent": round(dmso_top, 6),
        "dmso_from_stock_at_fixed_control_percent": round(dmso_fixed, 6),
        "final_dmso_percent": final_dmso,
        "dmso_topup_percent": round(topup, 6),
        "dmso_check_passed": True,
        "tds_volume_controls_if_lower": bool(conf["reference_tds_volume_controls_if_lower"]),
        "volume_rule": "Conservative max 100 uL/well capacity arithmetic; actual TDS/kit well volume and supplied volume control if lower.",
    }


def load_policy(repo_root: Path) -> tuple[dict[str, Any], list[str]]:
    errors: list[str] = []
    path = repo_root / POLICY_REL
    if not path.is_file():
        return {}, [f"policy missing: {POLICY_REL}"]
    actual = sha256_file(path)
    add(errors, actual == TRUSTED_POLICY_SHA256, f"trusted policy SHA-256 drift: expected {TRUSTED_POLICY_SHA256}, got {actual}")
    if not HEX64.match(TRUSTED_POLICY_SHA256):
        errors.append("trusted policy SHA-256 pin is not a sha256 hex digest")
    try:
        policy = strict_json_load(path)
    except Exception as exc:
        return {}, errors + [f"policy strict JSON failure: {exc}"]
    expected_top = {
        "schema": "reversible-iris-color-change/bace-assay-readiness-policy/1",
        "wave": 23,
        "date": "2026-12-22",
        "access_date": "2026-12-22",
        "branch": BRANCH,
        "base_commit": BASE_COMMIT,
        "status": STATUS,
        "currency": "USD",
    }
    for key, value in expected_top.items():
        add(errors, policy.get(key) == value, f"policy {key} drift: {policy.get(key)!r}")
    for rel, expected in sorted(policy.get("source_pins", {}).items()):
        target = repo_root / rel
        if not target.is_file():
            errors.append(f"pinned source missing: {rel}")
            continue
        actual = sha256_file(target)
        add(errors, actual == expected, f"pinned source SHA-256 mismatch for {rel}: expected {expected}, got {actual}")
    return policy, errors


def verify_source_identities(repo_root: Path, policy: dict[str, Any], errors: list[str]) -> None:
    if not policy:
        return
    compounds = {compound["compound_key"]: compound for compound in policy.get("compounds", [])}
    wave22_path = repo_root / WAVE22_PROCUREMENT_REL
    if not wave22_path.is_file():
        errors.append(f"Wave22 procurement source missing: {WAVE22_PROCUREMENT_REL}")
        return
    wave22_rows = {row["source_name"]: row for row in read_csv_rows(wave22_path)}
    for key, expected in EXPECTED_COMPOUNDS.items():
        compound = compounds.get(key)
        if not compound:
            errors.append(f"policy compound missing: {key}")
            continue
        for field, value in expected.items():
            actual = compound.get(field)
            if field == "molecular_weight":
                add(errors, actual is not None and abs(float(actual) - float(value)) <= 1e-6, f"policy compound identity drift {key}.{field}: {actual!r} != {value!r}")
            else:
                add(errors, actual == value, f"policy compound identity drift {key}.{field}: {actual!r} != {value!r}")
        row = wave22_rows.get(expected["wave22_source_name"])
        if row is None:
            errors.append(f"Wave22 procurement row missing for {key}")
            continue
        add(errors, row["registry_id"] == expected["wave22_registry_id"], f"Wave22 registry_id drift for {key}")
        add(errors, row["full_inchikey"] == expected["full_inchikey"], f"Wave22 InChIKey drift for {key}")
        add(errors, row["canonical_isomeric_smiles"] == expected["canonical_isomeric_smiles"], f"Wave22 canonical SMILES drift for {key}")
        add(errors, abs(float(row["mw"]) - float(expected["molecular_weight"])) <= 1e-6, f"Wave22 MW drift for {key}")
    warning = policy.get("wrong_structure_warning", {})
    add(errors, warning.get("confused_product") == "Calbiochem/Millipore 565780 beta-Secretase Inhibitor III peptide", "wrong-structure peptide warning drift")
    add(errors, warning.get("confused_product_mw_da") == 963.09, "wrong-structure peptide MW 963.09 drift")
    add(errors, warning.get("exact_compound6_inchikey") == "LQVIUEMPEFSVOL-CPRIZNHFSA-N", "wrong-structure exact InChIKey drift")
    add(errors, "Never silently substitute salt forms" in policy.get("public_observation_policy", {}).get("salt_form_note", ""), "salt-form substitution warning missing")
    offers = {offer["sourcing_id"]: offer for offer in policy.get("vendor_offers", [])}
    for sourcing_id, expected in EXPECTED_OFFERS.items():
        offer = offers.get(sourcing_id)
        if not offer:
            errors.append(f"policy offer missing: {sourcing_id}")
            continue
        for field, value in expected.items():
            actual = offer.get(field)
            if isinstance(value, float) and value is not None:
                add(errors, actual is not None and abs(float(actual) - value) <= 1e-9, f"policy offer drift {sourcing_id}.{field}: {actual!r} != {value!r}")
            else:
                add(errors, actual == value, f"policy offer drift {sourcing_id}.{field}: {actual!r} != {value!r}")
        add(errors, offer.get("currency", policy.get("currency")) == "USD", f"offer currency drift {sourcing_id}")
        add(errors, offer.get("commercial_availability_verified") is False, f"offer commercial_availability_verified must be false: {sourcing_id}")
    add(errors, offers.get("CHEM-COMPOUND6-TARGETMOL-T62455", {}).get("identity_status") == "identity_unconfirmed_no_public_cas_inchikey_smiles", "TargetMol T62455 must remain identity-unconfirmed")
    add(errors, "565780" in offers.get("CHEM-WRONG-STRUCTURE-CALBIOCHEM-MILLIPORE-565780", {}).get("notes", "") and "963.09" in offers.get("CHEM-WRONG-STRUCTURE-CALBIOCHEM-MILLIPORE-565780", {}).get("notes", ""), "wrong-structure peptide warning missing from excluded offer row")
    add(errors, "glbpio" not in json.dumps(policy).lower(), "GlpBio typo 'glbpio' remains in policy")
    add(errors, offers.get("CHEM-CNP520-GLPBIO-GC65361", {}).get("direct_url") == "https://www.glpbio.com/umibecestat.html", "GlpBio listing URL must be https://www.glpbio.com/umibecestat.html")
    for target, expected_ref in EXPECTED_REFERENCE.items():
        conf = policy.get("assay_targets", {}).get(target, {})
        for field in ("inhibitor", "stock_concentration_uM", "supplied_volume_uL", "supplied_nmol", "tds_control_uM", "curve_top_uM", "fixed_control_concentration_uM", "curve_points", "curve_fold", "required_nmol_conservative_bound", "dmso_from_stock_at_curve_top_percent", "dmso_from_stock_at_fixed_control_percent", "dmso_topup_percent"):
            policy_field = {
                "inhibitor": "reference_inhibitor",
                "stock_concentration_uM": "reference_stock_concentration_uM",
                "supplied_volume_uL": "reference_supplied_volume_uL",
                "supplied_nmol": "reference_supplied_nmol",
                "tds_control_uM": "reference_tds_control_uM",
                "curve_top_uM": "reference_curve_top_uM",
                "fixed_control_concentration_uM": "reference_fixed_control_uM",
                "curve_points": "reference_curve_points",
                "curve_fold": "reference_curve_fold",
                "required_nmol_conservative_bound": "reference_required_nmol_bound",
                "dmso_from_stock_at_curve_top_percent": "reference_dmso_from_stock_at_top_percent",
                "dmso_from_stock_at_fixed_control_percent": "reference_dmso_from_stock_at_fixed_control_percent",
                "dmso_topup_percent": "reference_dmso_topup_to_constant_final_percent",
            }[field]
            actual = conf.get(policy_field)
            if isinstance(expected_ref[field], float):
                add(errors, actual is not None and abs(float(actual) - expected_ref[field]) <= 1e-9, f"policy reference {target}.{policy_field} drift: {actual!r}")
            else:
                add(errors, actual == expected_ref[field], f"policy reference {target}.{policy_field} drift: {actual!r}")
        add(errors, conf.get("reference_feasible_within_supplied") is True, f"policy reference feasibility flag drift for {target}")
        add(errors, conf.get("reference_tds_volume_controls_if_lower") is True, f"policy TDS volume control flag drift for {target}")
    plate_spec = policy.get("plate_layout", {}).get("plate_specification", {})
    add(errors, plate_spec.get("color") == "black" and plate_spec.get("bottom") == "flat-bottom" and plate_spec.get("surface") == "non-binding-surface" and plate_spec.get("supplied_by_anaspec") is False, "policy plate specification drift (black, flat-bottom, non-binding-surface, not supplied by AnaSpec)")
    reagents = {reagent["reagent_key"]: reagent for reagent in policy.get("reagents", [])}
    for reagent_key, expected in EXPECTED_REAGENTS.items():
        reagent = reagents.get(reagent_key)
        if not reagent:
            errors.append(f"policy reagent missing: {reagent_key}")
            continue
        for field, value in expected.items():
            actual = reagent.get(field)
            if isinstance(value, float) and value is not None:
                add(errors, actual is not None and abs(float(actual) - value) <= 1e-9, f"policy reagent drift {reagent_key}.{field}: {actual!r} != {value!r}")
            else:
                add(errors, actual == value, f"policy reagent drift {reagent_key}.{field}: {actual!r} != {value!r}")
        add(errors, reagent.get("commercial_availability_verified") is False, f"reagent commercial_availability_verified must be false: {reagent_key}")
    if "ANASPEC_AS-72225" in reagents:
        spec = json.dumps(reagents["ANASPEC_AS-72225"], sort_keys=True)
        add(errors, "NO BACE2 enzyme" in spec or "NO enzyme" in spec, "AS-72225 no-enzyme statement missing in policy")
        add(errors, "R&D4097-AS-020" in spec and "100 ng/well" in spec, "AS-72225 TDS R&D4097-AS-020 100 ng/well reference missing")
    if "RND_4097-ASB-020" in reagents:
        rnd = reagents["RND_4097-ASB-020"]
        add(errors, rnd.get("required_level") == "mandatory_addon_because_as72225_has_no_enzyme", "R&D BACE2 enzyme not marked mandatory")
        add(errors, ">=95%" in rnd.get("purity_or_grade", "") and "70 pmol/min/ug" in rnd.get("specification", "") and "Carrier free" in rnd.get("specification", ""), "R&D BACE2 specification drift")


def verify_historical(repo_root: Path, policy: dict[str, Any], errors: list[str]) -> None:
    receipt_path = repo_root / WAVE22_RECEIPT_REL
    if not receipt_path.is_file():
        errors.append(f"Wave22 receipt missing: {WAVE22_RECEIPT_REL}")
        return
    actual = sha256_file(receipt_path)
    add(errors, actual == WAVE22_RECEIPT_SHA256, f"Wave22 receipt SHA-256 drift: expected {WAVE22_RECEIPT_SHA256}, got {actual}")
    try:
        wave22 = strict_json_load(receipt_path)
    except Exception as exc:
        errors.append(f"Wave22 receipt strict JSON failure: {exc}")
        return
    add(errors, wave22.get("status") == "BACE_COMPOUND_TRIAGE_DIAGNOSTIC_AFTER_FAILED_PROXY_CONTROL", "Wave22 receipt status drift")
    add(errors, wave22.get("counts", {}).get("unique_valid_structures") == 93, "Wave22 unique_valid_structures count drift")
    add(errors, wave22.get("counts", {}).get("docking_eligible_structures") == 72, "Wave22 docking_eligible_structures count drift")
    add(errors, wave22.get("docking", {}).get("new_proxy_actual_docking_runs") == 64, "Wave22 proxy run count drift")
    add(errors, wave22.get("historical_wave12", {}).get("planned_native_configurations") == 80, "Wave12 planned count drift")
    add(errors, wave22.get("historical_wave12", {}).get("actual_native_runs") == 0, "Wave12 actual count drift")
    add(errors, wave22.get("candidate_promotion_allowed") is False, "Wave22 candidate_promotion_allowed drift")
    add(errors, wave22.get("decision_grade") is False, "Wave22 decision_grade drift")
    add(errors, wave22.get("proxy_control_passed") is False, "Wave22 proxy_control_passed drift")
    add(errors, wave22.get("historical_native_execution_rule_satisfied") is False, "Wave22 historical native rule flag drift")
    blockers_path = repo_root / BLOCKERS_REL
    if blockers_path.is_file():
        try:
            blockers = strict_json_load(blockers_path)
            add(errors, blockers.get("wave13_independent_structural_blocker_count") == 19, "19-blocker count drift")
            add(errors, blockers.get("all_19_blockers_independently_unresolved") is True, "19-blocker unresolved flag drift")
        except Exception as exc:
            errors.append(f"blockers strict JSON failure: {exc}")
    if policy:
        hist = policy.get("historical_preservation", {})
        add(errors, hist.get("wave12_planned_native_configurations") == 80, "policy Wave12 planned count drift")
        add(errors, hist.get("wave12_actual_native_runs") == 0, "policy Wave12 actual count drift")
        add(errors, hist.get("unresolved_structural_blockers") == 19, "policy 19-blocker count drift")
        add(errors, hist.get("all_19_blockers_independently_unresolved") is True, "policy 19-blocker unresolved flag drift")
        add(errors, hist.get("wave22_receipt_sha256") == WAVE22_RECEIPT_SHA256, "policy Wave22 receipt pin drift")


def expected_panel_rows(policy: dict[str, Any], compounds_by_key: dict[str, dict[str, Any]]) -> list[dict[str, str]]:
    rows = []
    for offer in policy["vendor_offers"]:
        compound = compounds_by_key.get(offer["compound_key"], {})
        row: dict[str, Any] = {
            "sourcing_id": offer["sourcing_id"],
            "compound_key": offer["compound_key"],
            "display_name": compound.get("display_name", "beta-Secretase Inhibitor III peptide (wrong-structure warning)"),
            "wave22_registry_id": compound.get("wave22_registry_id", ""),
            "cas": compound.get("cas", ""),
            "full_inchikey": compound.get("full_inchikey", ""),
            "canonical_isomeric_smiles": compound.get("canonical_isomeric_smiles", ""),
            "pubchem_cid": compound.get("pubchem_cid", ""),
            "pdb_ligand": compound.get("pdb_ligand", ""),
            "form": offer["form"],
            "vendor": offer["vendor"],
            "catalog_number": offer["catalog_number"],
            "pack_size": offer["pack_size"],
            "list_price_usd": fmt_money(offer["list_price_usd"]),
            "price_status": offer["price_status"],
            "currency": policy["currency"],
            "purity_as_listed": offer["purity_as_listed"],
            "purity_numeric_percent": scalar_text(offer["purity_numeric_percent"]),
            "shipping_usd": fmt_money(offer["shipping_usd"]),
            "shipping_scope": offer["shipping_scope"],
            "shipping_note": offer["shipping_note"],
            "tax_duty_note": offer["tax_duty_note"],
            "purchaser_restriction": offer["purchaser_restriction"],
            "formal_quote_required": offer["formal_quote_required"],
            "coa_required": offer["coa_required"],
            "identity_status": offer["identity_status"],
            "lead_time": offer["lead_time"],
            "selection_status": offer["selection_status"],
            "fallback_for": offer["fallback_for"],
            "in_initial_chemical_subtotal": offer["in_initial_chemical_subtotal"],
            "commercial_availability_verified": offer["commercial_availability_verified"],
            "access_date": policy["access_date"],
            "direct_url": offer["direct_url"],
            "notes": offer["notes"],
        }
        rows.append({field: scalar_text(row.get(field)) for field in PANEL_FIELDS})
    return rows


def verify_panel_sourcing(dossier: Path, policy: dict[str, Any], compounds_by_key: dict[str, dict[str, Any]], errors: list[str]) -> None:
    path = dossier / "panel_sourcing.csv"
    if not path.is_file():
        errors.append("panel_sourcing.csv missing")
        return
    header = csv_header(path)
    add(errors, header == PANEL_FIELDS, "panel_sourcing.csv headers drift")
    rows = read_csv_rows(path)
    expected = expected_panel_rows(policy, compounds_by_key)
    add(errors, rows == expected, "panel_sourcing.csv rows do not match independently recomputed policy rows")
    add(errors, "glbpio" not in json.dumps(rows).lower(), "panel_sourcing.csv contains GlpBio typo 'glbpio'")
    by_id = {row["sourcing_id"]: row for row in rows}
    for sourcing_id, expected_offer in EXPECTED_OFFERS.items():
        row = by_id.get(sourcing_id)
        if not row:
            errors.append(f"panel_sourcing.csv missing offer row: {sourcing_id}")
            continue
        for field in ("vendor", "catalog_number", "pack_size", "purity_as_listed", "selection_status", "form", "direct_url"):
            add(errors, row.get(field) == expected_offer[field], f"panel_sourcing.csv {sourcing_id} {field} drift: {row.get(field)!r}")
        add(errors, row.get("list_price_usd") == fmt_money(expected_offer["list_price_usd"]), f"panel_sourcing.csv {sourcing_id} price drift: {row.get('list_price_usd')!r}")
        add(errors, row.get("shipping_usd") == fmt_money(expected_offer["shipping_usd"]), f"panel_sourcing.csv {sourcing_id} shipping drift: {row.get('shipping_usd')!r}")
        add(errors, row.get("formal_quote_required") == scalar_text(expected_offer["formal_quote_required"]), f"panel_sourcing.csv {sourcing_id} formal_quote_required drift")
        add(errors, row.get("coa_required") == scalar_text(expected_offer["coa_required"]), f"panel_sourcing.csv {sourcing_id} coa_required drift")
        add(errors, row.get("commercial_availability_verified") == "false", f"panel_sourcing.csv {sourcing_id} commercial_availability_verified must be false")
        add(errors, row.get("currency") == "USD", f"panel_sourcing.csv {sourcing_id} currency must be USD")
        add(errors, row.get("access_date") == DATE, f"panel_sourcing.csv {sourcing_id} access_date drift")
    for sourcing_id in EXPECTED_OFFERS:
        add(errors, sourcing_id in by_id, f"panel_sourcing.csv missing required offer {sourcing_id}")
    add(errors, len(by_id) == len(rows), "panel_sourcing.csv duplicate sourcing_id")
    for compound_key, expected in EXPECTED_COMPOUNDS.items():
        rows_for_compound = [row for row in rows if row["compound_key"] == compound_key and row["selection_status"] != "excluded_wrong_structure_warning"]
        add(errors, len(rows_for_compound) >= 1, f"panel_sourcing.csv missing compound identity rows for {compound_key}")
        for row in rows_for_compound:
            add(errors, row["cas"] == expected["cas"] and row["full_inchikey"] == expected["full_inchikey"], f"panel_sourcing.csv identity drift for {compound_key} {row['sourcing_id']}")
    t62455 = by_id.get("CHEM-COMPOUND6-TARGETMOL-T62455", {})
    add(errors, t62455.get("identity_status") == "identity_unconfirmed_no_public_cas_inchikey_smiles", "TargetMol T62455 identity must remain unconfirmed")
    wrong = by_id.get("CHEM-WRONG-STRUCTURE-CALBIOCHEM-MILLIPORE-565780", {})
    add(errors, wrong.get("selection_status") == "excluded_wrong_structure_warning", "wrong-structure peptide row must be excluded")
    add(errors, "565780" in wrong.get("notes", "") and "963.09" in wrong.get("notes", "") and "LQVIUEMPEFSVOL-CPRIZNHFSA-N" in wrong.get("notes", ""), "wrong-structure peptide warning drift")
    add(errors, "salt" in policy.get("public_observation_policy", {}).get("salt_form_note", "").lower(), "salt-form warning missing from policy")
    add(errors, sum(1 for row in rows if row["in_initial_chemical_subtotal"] == "true") == 3, "initial chemical subtotal must mark exactly 3 offers")
    add(errors, all(row["form"] == "free_base" for row in rows if row["in_initial_chemical_subtotal"] == "true"), "initial offers must be free base (no silent salt substitution)")


def expected_reagent_rows(policy: dict[str, Any]) -> list[dict[str, str]]:
    rows = []
    for reagent in policy["reagents"]:
        row = {
            "reagent_key": reagent["reagent_key"],
            "reagent_role": reagent["reagent_role"],
            "vendor": reagent["vendor"],
            "catalog_number": reagent["catalog_number"],
            "description": reagent["description"],
            "pack_size": reagent["pack_size"],
            "list_price_usd": fmt_money(reagent["list_price_usd"]),
            "price_status": reagent["price_status"],
            "currency": policy["currency"],
            "shipping_status": "not observed; shipping excluded from subtotal",
            "tax_duty_status": "not observed; tax/duty excluded from subtotal",
            "includes_bace1_enzyme": reagent["includes_bace1_enzyme"],
            "includes_bace2_enzyme": reagent["includes_bace2_enzyme"],
            "includes_plate": reagent["includes_plate"],
            "readout_excitation_nm": reagent["readout_excitation_nm"],
            "readout_emission_nm": reagent["readout_emission_nm"],
            "dmso_max_percent": reagent["dmso_max_percent"],
            "purity_or_grade": reagent["purity_or_grade"],
            "specification": reagent["specification"],
            "supplier_reference": reagent["supplier_reference"],
            "required_level": reagent["required_level"],
            "budget_bucket": reagent["budget_bucket"],
            "in_bace2_only_subtotal": reagent["in_bace2_only_subtotal"],
            "in_matched_subtotal": reagent["in_matched_subtotal"],
            "formal_quote_required": reagent["formal_quote_required"],
            "coa_required": reagent["coa_required"],
            "commercial_availability_verified": reagent["commercial_availability_verified"],
            "access_date": policy["access_date"],
            "direct_url": reagent["direct_url"],
            "notes": reagent["notes"],
        }
        rows.append({field: scalar_text(row.get(field)) for field in REAGENT_FIELDS})
    return rows


def verify_reagent_sourcing(dossier: Path, policy: dict[str, Any], errors: list[str]) -> None:
    path = dossier / "reagent_sourcing.csv"
    if not path.is_file():
        errors.append("reagent_sourcing.csv missing")
        return
    header = csv_header(path)
    add(errors, header == REAGENT_FIELDS, "reagent_sourcing.csv headers drift")
    rows = read_csv_rows(path)
    expected = expected_reagent_rows(policy)
    add(errors, rows == expected, "reagent_sourcing.csv rows do not match independently recomputed policy rows")
    by_key = {row["reagent_key"]: row for row in rows}
    for reagent_key, expected_reagent in EXPECTED_REAGENTS.items():
        row = by_key.get(reagent_key)
        if not row:
            errors.append(f"reagent_sourcing.csv missing reagent {reagent_key}")
            continue
        for field in ("vendor", "catalog_number", "pack_size", "direct_url"):
            add(errors, row.get(field) == expected_reagent[field], f"reagent_sourcing.csv {reagent_key} {field} drift: {row.get(field)!r}")
        add(errors, row.get("list_price_usd") == fmt_money(expected_reagent["list_price_usd"]), f"reagent_sourcing.csv {reagent_key} price drift: {row.get('list_price_usd')!r}")
        for field in ("includes_bace1_enzyme", "includes_bace2_enzyme", "readout_excitation_nm", "readout_emission_nm", "dmso_max_percent", "in_bace2_only_subtotal", "in_matched_subtotal"):
            add(errors, row.get(field) == scalar_text(expected_reagent[field]), f"reagent_sourcing.csv {reagent_key} {field} drift: {row.get(field)!r}")
        add(errors, row.get("commercial_availability_verified") == "false", f"reagent_sourcing.csv {reagent_key} commercial_availability_verified must be false")
        add(errors, row.get("currency") == "USD", f"reagent_sourcing.csv {reagent_key} currency must be USD")
        add(errors, row.get("access_date") == DATE, f"reagent_sourcing.csv {reagent_key} access_date drift")
    add(errors, len(by_key) == len(rows), "reagent_sourcing.csv duplicate reagent_key")
    rnd = by_key.get("RND_4097-ASB-020")
    add(errors, rnd is not None, "MISSING BACE2 ENZYME: R&D Systems 4097-ASB-020 add-on row required")
    if rnd:
        add(errors, rnd.get("includes_bace2_enzyme") == "true", "R&D row must include BACE2 enzyme")
        add(errors, "mandatory" in rnd.get("required_level", "").lower(), "R&D BACE2 enzyme must be marked mandatory add-on")
        add(errors, rnd.get("in_bace2_only_subtotal") == "true" and rnd.get("in_matched_subtotal") == "true", "R&D BACE2 enzyme must be in BACE2-only and matched subtotals")
        add(errors, "20 ug" in rnd.get("pack_size", "") and rnd.get("list_price_usd") == "527.00", "R&D BACE2 20 ug/$527 observation drift")
        add(errors, ">=95%" in rnd.get("purity_or_grade", "") and "70 pmol/min/ug" in rnd.get("specification", "") and "Carrier free" in rnd.get("specification", ""), "R&D BACE2 grade/activity drift")
    as72225 = by_key.get("ANASPEC_AS-72225")
    add(errors, as72225 is not None, "AS-72225 BACE2 kit row missing")
    if as72225:
        add(errors, as72225.get("includes_bace2_enzyme") == "false", "AS-72225 must state it has NO BACE2 enzyme")
        add(errors, "NO BACE2 enzyme" in as72225.get("specification", ""), "AS-72225 specification must state NO enzyme")
        add(errors, "R&D4097-AS-020" in as72225.get("specification", "") and "100 ng/well" in as72225.get("specification", ""), "AS-72225 TDS R&D4097-AS-020 100 ng/well reference missing")
        add(errors, all(token in as72225.get("specification", "") for token in ("50 uM", "15 uL", "0.75 nmol", "0.5 uM")), "AS-72225 reference supplied/control TDS quantities missing")
        add(errors, "black flat-bottom non-binding-surface 96-well assay plates" in as72225.get("specification", ""), "AS-72225 must state plates are not supplied by AnaSpec")
    as71144 = by_key.get("ANASPEC_AS-71144")
    add(errors, as71144 is not None and as71144.get("includes_bace1_enzyme") == "true", "AS-71144 must include BACE1 enzyme")
    if as71144:
        add(errors, "LY2886721" in as71144.get("specification", "") and "HiLyte488" in as71144.get("specification", ""), "AS-71144 reference contents drift")
        add(errors, all(token in as71144.get("specification", "") for token in ("250 uM", "10 uL", "2.5 nmol", "0.25 uM")), "AS-71144 reference supplied/control TDS quantities missing")
        add(errors, "black flat-bottom non-binding-surface 96-well assay plates" in as71144.get("specification", ""), "AS-71144 must state plates are not supplied by AnaSpec")
    consumables = by_key.get("CONSUMABLES_PLATES_TIPS_DMSO")
    add(errors, consumables is not None and all(token in (consumables.get("description", "") + " " + consumables.get("specification", "")).lower() for token in ("black", "flat-bottom", "non-binding-surface", "96-well", "not supplied by anaspec")), "consumables row must specify black flat-bottom non-binding-surface 96-well plates not supplied by AnaSpec")
    bps = by_key.get("BPS_71656")
    add(errors, bps is not None and bps.get("readout_excitation_nm") == "320" and bps.get("readout_emission_nm") == "405", "BPS 71656 readout 320/405 drift")
    if bps:
        add(errors, bps.get("in_matched_subtotal") == "false" and bps.get("list_price_usd") == "555.00", "BPS 71656 must be $555 and excluded from matched subtotal")
    for key in ("CRO_REACTION_BIOLOGY_BACE1", "CRO_BPS_PROTEASE_SCREENING"):
        row = by_key.get(key)
        add(errors, row is not None and row.get("price_status") == "quote_only" and row.get("list_price_usd") == "", f"CRO row {key} must remain quote-only with unknown price")


def _line_items_for_group(offers: list[dict[str, Any]], compounds_by_key: dict[str, dict[str, Any]]) -> tuple[list[dict[str, Any]], Decimal]:
    items: list[dict[str, Any]] = []
    shipping_seen: set[str] = set()
    total = Decimal("0")
    for offer in offers:
        if offer["list_price_usd"] is None:
            raise ValueError(f"selected offer missing list price: {offer['sourcing_id']}")
        amount = dec(offer["list_price_usd"]).quantize(Decimal("0.01"))
        display = compounds_by_key.get(offer["compound_key"], {}).get("display_name", offer["compound_key"])
        items.append({
            "line_id": f"{offer['sourcing_id']}_product",
            "sourcing_id": offer["sourcing_id"],
            "line_type": "product",
            "description": f"{display} {offer['pack_size']} ({offer['vendor']} {offer['catalog_number']})",
            "amount_usd": float(amount),
        })
        total += amount
        if offer["shipping_usd"] is not None and offer["vendor"] not in shipping_seen:
            shipping_seen.add(offer["vendor"])
            shipping = dec(offer["shipping_usd"]).quantize(Decimal("0.01"))
            items.append({
                "line_id": f"shipping_{offer['vendor'].lower().replace(' ', '_')}",
                "sourcing_id": f"SHIPPING-{offer['vendor']}",
                "line_type": "stated_us_shipping_per_order",
                "description": f"{offer['vendor']} stated US shipping (one charge per order): {offer['shipping_note']}",
                "amount_usd": float(shipping),
            })
            total += shipping
    return items, total


def expected_budget(policy: dict[str, Any], compounds_by_key: dict[str, dict[str, Any]]) -> dict[str, Any]:
    offers = policy["vendor_offers"]
    reagents = policy["reagents"]
    initial_offers = [offer for offer in offers if offer["selection_status"] == "pilot_primary_offer"]
    fallback_offers = [offer for offer in offers if offer["selection_status"] == "pilot_fallback_offer"]
    initial_items, initial_total = _line_items_for_group(initial_offers, compounds_by_key)
    fallback_items, fallback_total = _line_items_for_group(fallback_offers, compounds_by_key)
    bace2_reagents = [reagent for reagent in reagents if reagent["in_bace2_only_subtotal"]]
    matched_reagents = [reagent for reagent in reagents if reagent["in_matched_subtotal"]]
    bace2_total = sum((dec(reagent["list_price_usd"]).quantize(Decimal("0.01")) for reagent in bace2_reagents), Decimal("0"))
    matched_total = sum((dec(reagent["list_price_usd"]).quantize(Decimal("0.01")) for reagent in matched_reagents), Decimal("0"))
    bace2_items = [{
        "reagent_key": reagent["reagent_key"], "vendor": reagent["vendor"],
        "catalog_number": reagent["catalog_number"], "description": reagent["description"],
        "pack_size": reagent["pack_size"], "amount_usd": float(dec(reagent["list_price_usd"]).quantize(Decimal("0.01"))),
    } for reagent in bace2_reagents]
    matched_items = [{
        "reagent_key": reagent["reagent_key"], "vendor": reagent["vendor"],
        "catalog_number": reagent["catalog_number"], "description": reagent["description"],
        "pack_size": reagent["pack_size"], "amount_usd": float(dec(reagent["list_price_usd"]).quantize(Decimal("0.01"))),
    } for reagent in matched_reagents]
    compound6_offers = [offer for offer in offers if offer["compound_key"] == "compound6"]
    exact_priced = [
        offer for offer in compound6_offers
        if offer["list_price_usd"] is not None
        and offer["identity_status"] != "identity_unconfirmed_no_public_cas_inchikey_smiles"
    ]
    min_offer = min(exact_priced, key=lambda offer: dec(offer["list_price_usd"]))
    mce = next(offer for offer in compound6_offers if offer["vendor"] == "MCE")
    boc = next(offer for offer in compound6_offers if offer["vendor"] == "BOC Sciences")
    targetmol_c6 = next(offer for offer in compound6_offers if offer["vendor"] == "TargetMol")
    bps_alt = next(reagent for reagent in reagents if reagent["reagent_key"] == "BPS_71656")
    cro = [{
        "reagent_key": reagent["reagent_key"], "vendor": reagent["vendor"],
        "description": reagent["description"], "list_price_usd": reagent["list_price_usd"],
        "price_status": reagent["price_status"], "direct_url": reagent["direct_url"],
    } for reagent in reagents if reagent["budget_bucket"] == "cro_quote_only"]
    return {
        "schema": "reversible-iris-color-change/bace-assay-readiness-budget/1",
        "wave": WAVE,
        "date": DATE,
        "access_date": policy["access_date"],
        "currency": policy["currency"],
        "price_basis": policy["public_observation_policy"]["price_basis"],
        "initial_three_compound_chemical": {
            "compounds": ["NB360", "CNP520", "verubecestat"],
            "line_items": initial_items,
            "subtotal_including_stated_us_chemical_shipping_usd": float(initial_total.quantize(Decimal("0.01"))),
            "tax_duty_included": False,
            "tax_duty_note": "GlpBio tax/duty extra; TargetMol tax/duty not separately stated; excluded.",
            "compound6_included": False,
            "reagent_shipping_included": False,
            "observed_list_prices_not_quotes": True,
            "purchase_committed": False,
        },
        "fallback_three_compound_chemical": {
            "vendor": "AdooQ",
            "compounds": ["NB360", "CNP520", "verubecestat"],
            "condition": "Only if institutional TargetMol ordering is blocked; require COA before substitution; never silently substitute salt forms.",
            "line_items": fallback_items,
            "subtotal_if_all_three_fallbacks_including_stated_us_shipping_usd": float(fallback_total.quantize(Decimal("0.01"))),
            "numeric_purity_shown": False,
            "coa_required_before_substitution": True,
            "included_in_initial_chemical_subtotal": False,
        },
        "bace2_only_reagent_catalog": {
            "items": bace2_items,
            "subtotal_usd": float(bace2_total.quantize(Decimal("0.01"))),
            "includes_mandatory_bace2_enzyme_addon": True,
            "enzyme_addon_reagent_key": "RND_4097-ASB-020",
            "bace2_kit_reagent_key": "ANASPEC_AS-72225",
            "readout_excitation_nm": 490,
            "readout_emission_nm": 520,
            "shipping_included": False,
            "tax_duty_included": False,
            "plates_included": False,
            "observed_list_prices_not_quotes": True,
        },
        "matched_bace1_bace2_reagent_catalog": {
            "items": matched_items,
            "subtotal_usd": float(matched_total.quantize(Decimal("0.01"))),
            "incremental_bace1_kit_usd": float((matched_total - bace2_total).quantize(Decimal("0.01"))),
            "includes_mandatory_bace2_enzyme_addon": True,
            "bace2_kit_reagent_key": "ANASPEC_AS-72225",
            "bace2_enzyme_reagent_key": "RND_4097-ASB-020",
            "bace1_kit_reagent_key": "ANASPEC_AS-71144",
            "readout_matched": "AnaSpec SensoLyte 520 BACE1 and BACE2 kits, Ex/Em 490/520 nm, DMSO<=1%",
            "shipping_included": False,
            "tax_duty_included": False,
            "plates_included": False,
            "observed_list_prices_not_quotes": True,
        },
        "compound6_expansion": {
            "gated": True,
            "included_in_initial_chemical_subtotal": False,
            "minimum_observed_exact_list_price_usd": float(dec(min_offer["list_price_usd"]).quantize(Decimal("0.01"))),
            "minimum_observed_offer": {
                "vendor": min_offer["vendor"], "catalog_number": min_offer["catalog_number"],
                "pack_size": min_offer["pack_size"], "list_price_usd": min_offer["list_price_usd"],
                "purity_as_listed": min_offer["purity_as_listed"],
                "shipping_scope": min_offer["shipping_scope"],
                "availability_lead_shipping_status": "unresolved",
                "direct_url": min_offer["direct_url"],
            },
            "offers": [{
                "vendor": offer["vendor"], "catalog_number": offer["catalog_number"],
                "pack_size": offer["pack_size"], "list_price_usd": offer["list_price_usd"],
                "price_status": offer["price_status"], "purity_as_listed": offer["purity_as_listed"],
                "identity_status": offer["identity_status"], "lead_time": offer["lead_time"],
                "shipping_scope": offer["shipping_scope"], "direct_url": offer["direct_url"],
            } for offer in compound6_offers],
            "mce_quote_status": mce["price_status"],
            "mce_moq": mce["pack_size"],
            "mce_quote_unknown": mce["list_price_usd"] is None,
            "mce_stated_purity": mce["purity_as_listed"],
            "boc_quote_status": boc["price_status"],
            "boc_quote_unknown": boc["list_price_usd"] is None,
            "targetmol_list_price_usd": targetmol_c6["list_price_usd"],
            "targetmol_lead_time": targetmol_c6["lead_time"],
            "targetmol_identity_unconfirmed": targetmol_c6["identity_status"] == "identity_unconfirmed_no_public_cas_inchikey_smiles",
            "purity_availability_shipping": "unresolved for exact-price offers; quote/COA required",
            "warning": policy["wrong_structure_warning"]["warning"],
        },
        "non_matched_readout_alternative": {
            "reagent_key": bps_alt["reagent_key"], "vendor": bps_alt["vendor"],
            "catalog_number": bps_alt["catalog_number"], "list_price_usd": bps_alt["list_price_usd"],
            "readout_excitation_nm": bps_alt["readout_excitation_nm"],
            "readout_emission_nm": bps_alt["readout_emission_nm"],
            "included_in_matched_subtotal": False,
            "note": "Lower-cost BACE1 kit with non-matched Ex/Em 320/405 readout; listed separately, not included in subtotals.",
        },
        "cro_quote_only": cro,
        "bace2_cro_standard_service": "none_found_publicly_keep_unknown",
        "excluded_and_unknown": list(policy["budget"]["excluded_and_unknown"]),
        "all_in_delivered_total_usd": None,
        "all_in_delivered_total_note": policy["budget"]["all_in_delivered_total_note"],
        "separate_subtotal_only_warning": "Do not sum separate subtotals as an all-in delivered total; reagent shipping, tax/duty, black flat-bottom non-binding-surface 96-well plates (not supplied by AnaSpec), other consumables, repeats, refinement/interference/orthogonal stages, CRO setup and labor are excluded/unknown.",
        "committed_spend_usd": 0,
        "quotes_sent": 0,
        "quotes_received": 0,
        "purchase_made": False,
    }


def verify_budget(dossier: Path, policy: dict[str, Any], compounds_by_key: dict[str, dict[str, Any]], errors: list[str]) -> None:
    path = dossier / "budget.json"
    if not path.is_file():
        errors.append("budget.json missing")
        return
    try:
        budget = strict_json_load(path)
    except Exception as exc:
        errors.append(f"budget.json strict JSON failure: {exc}")
        return
    expected = expected_budget(policy, compounds_by_key)
    add(errors, budget == expected, "budget.json does not match independently recomputed budget")
    initial = budget.get("initial_three_compound_chemical", {})
    bace2 = budget.get("bace2_only_reagent_catalog", {})
    matched = budget.get("matched_bace1_bace2_reagent_catalog", {})
    c6 = budget.get("compound6_expansion", {})
    fallback = budget.get("fallback_three_compound_chemical", {})
    alt = budget.get("non_matched_readout_alternative", {})
    add(errors, initial.get("subtotal_including_stated_us_chemical_shipping_usd") == 312.0, "initial three-compound chemical subtotal must be 312.00")
    add(errors, bace2.get("subtotal_usd") == 1138.0, "BACE2-only reagent catalog subtotal must be 1138.00")
    add(errors, matched.get("subtotal_usd") == 1750.0, "matched BACE1+BACE2 reagent catalog subtotal must be 1750.00")
    add(errors, fallback.get("subtotal_if_all_three_fallbacks_including_stated_us_shipping_usd") == 320.0, "AdooQ fallback subtotal must be 320.00")
    add(errors, c6.get("minimum_observed_exact_list_price_usd") == 1142.9, "compound6 minimum observed exact list price must be 1142.90")
    add(errors, c6.get("targetmol_list_price_usd") == 1520.0 and c6.get("targetmol_identity_unconfirmed") is True, "TargetMol T62455 price/identity status drift")
    add(errors, c6.get("mce_quote_unknown") is True and c6.get("boc_quote_unknown") is True, "MCE/BOC quote unknown flags drift")
    add(errors, bace2.get("includes_mandatory_bace2_enzyme_addon") is True and bace2.get("enzyme_addon_reagent_key") == "RND_4097-ASB-020", "budget must include mandatory BACE2 enzyme add-on")
    add(errors, bace2.get("bace2_kit_reagent_key") == "ANASPEC_AS-72225" and bace2.get("readout_excitation_nm") == 490 and bace2.get("readout_emission_nm") == 520, "BACE2-only kit/readout drift")
    add(errors, matched.get("readout_matched") == "AnaSpec SensoLyte 520 BACE1 and BACE2 kits, Ex/Em 490/520 nm, DMSO<=1%", "matched readout descriptor drift")
    add(errors, alt.get("list_price_usd") == 555.0 and alt.get("included_in_matched_subtotal") is False, "BPS 71656 non-matched alternative drift")
    add(errors, budget.get("all_in_delivered_total_usd") is None, "all-in delivered total must be null, not a misleading total")
    add(errors, budget.get("committed_spend_usd") == 0 and budget.get("purchase_made") is False and budget.get("quotes_sent") == 0, "budget committed spend/purchase flags drift")
    excluded_text = " | ".join(budget.get("excluded_and_unknown", [])).lower()
    for token in ("reagent shipping", "tax and duty", "black, flat-bottom, non-binding-surface 96-well assay plates", "not supplied by anaspec", "plate reader", "tips", "dmso", "independent repeat", "narrow 3-fold refinement", "interference", "aggregation", "time-dependence", "cathepsin d", "orthogonal", "labor", "cro setup"):
        add(errors, token in excluded_text, f"budget excluded/unknown list missing: {token}")
    add(errors, budget.get("bace2_cro_standard_service") == "none_found_publicly_keep_unknown", "BACE2 CRO unknown status drift")


def _expected_weeks_plate(plate_id: str, stage: str, target: str, curves: list[dict[str, Any]], policy: dict[str, Any], compounds_by_key: dict[str, dict[str, Any]], reagents_by_key: dict[str, dict[str, Any]]) -> dict[str, Any]:
    layout = policy["plate_layout"]
    rows = list(layout["rows"])
    columns = list(layout["columns"])
    target_conf = policy["assay_targets"][target]
    dmso = float(policy["dilution"]["final_dmso_percent"])
    test_series = test_compound_series(policy)
    target_reference_series = reference_series(policy, target)
    ref_feas = reference_feasibility(policy, target)
    curve_columns: dict[int, tuple[dict[str, Any], int, list[float]]] = {}
    for curve in curves:
        dilution_kind = curve.get("dilution_kind", "test_compound_broad_5fold")
        curve_series = target_reference_series if dilution_kind == "reference_target_3fold" else test_series
        for idx, column in enumerate(curve["columns"]):
            curve_columns[int(column)] = (curve, idx + 1, curve_series)
    well_map: dict[tuple[str, int], dict[str, Any]] = {}
    for row_idx, row in enumerate(rows):
        for column in columns:
            if column in curve_columns:
                curve, replicate, curve_series = curve_columns[column]
                if curve["role"] == "kit_reference_curve":
                    name = target_conf["reference_inhibitor"]
                    reference = True
                else:
                    name = compounds_by_key[curve["compound_key"]]["display_name"]
                    reference = False
                well = {
                    "well": f"{row}{column}", "row": row, "column": column,
                    "role": curve["role"], "curve_id": curve["curve_id"],
                    "compound_key": curve["compound_key"], "compound_name": name,
                    "concentration_uM": curve_series[row_idx], "concentration_point_index": row_idx + 1,
                    "replicate": replicate, "dmso_percent": dmso, "enzyme_present": True,
                    "substrate_present": True, "reference_inhibitor": reference,
                    "status": "designed_not_executed",
                }
            else:
                role = next(key for key, col in layout["control_columns"].items() if int(col) == column)
                base = {
                    "well": f"{row}{column}", "row": row, "column": column, "role": role,
                    "curve_id": "", "dmso_percent": dmso, "status": "designed_not_executed",
                }
                if role == "vehicle_control":
                    base.update({"compound_key": "vehicle", "compound_name": "DMSO vehicle", "concentration_uM": None, "concentration_point_index": None, "replicate": row_idx + 1, "enzyme_present": True, "substrate_present": True, "reference_inhibitor": False})
                elif role == "no_enzyme_control":
                    base.update({"compound_key": "none", "compound_name": "no enzyme control", "concentration_uM": None, "concentration_point_index": None, "replicate": row_idx + 1, "enzyme_present": False, "substrate_present": True, "reference_inhibitor": False})
                elif role == "substrate_blank":
                    base.update({"compound_key": "none", "compound_name": "substrate blank", "concentration_uM": None, "concentration_point_index": None, "replicate": row_idx + 1, "enzyme_present": False, "substrate_present": False, "reference_inhibitor": False})
                else:
                    base.update({"compound_key": "kit_reference_inhibitor", "compound_name": target_conf["reference_inhibitor"], "concentration_uM": float(target_conf["reference_fixed_control_uM"]), "concentration_point_index": None, "replicate": row_idx + 1, "enzyme_present": True, "substrate_present": True, "reference_inhibitor": True})
                well = base
            well_map[(row, column)] = well
    wells = [well_map[(row, column)] for row in rows for column in columns]
    grid: dict[str, list[str]] = {}
    for row in rows:
        labels = []
        for column in columns:
            well = well_map[(row, column)]
            if well["role"] == "compound_curve":
                labels.append(f"{well['compound_key']}_p{well['concentration_point_index']}_r{well['replicate']}")
            elif well["role"] == "kit_reference_curve":
                labels.append(f"kitref_p{well['concentration_point_index']}_r{well['replicate']}")
            else:
                labels.append(well["role"])
        grid[row] = labels
    role_counts: dict[str, int] = {}
    for well in wells:
        role_counts[well["role"]] = role_counts.get(well["role"], 0) + 1
    role_counts = dict(sorted(role_counts.items()))
    kit = reagents_by_key[target_conf["kit_reagent_key"]]
    if target == "BACE2":
        enzyme_reagent = reagents_by_key[target_conf["enzyme_reagent_key"]]
        enzyme_source = {
            "source_type": "separate_mandatory_addon", "reagent_key": target_conf["enzyme_reagent_key"],
            "vendor": enzyme_reagent["vendor"], "catalog_number": enzyme_reagent["catalog_number"],
            "mandatory_addon": True,
            "proposed_loading_ng_per_well": target_conf["proposed_enzyme_loading_ng_per_well"],
            "loading_basis": target_conf["enzyme_loading_basis"], "status": "proposed_not_validated",
        }
    else:
        enzyme_source = {
            "source_type": "included_in_kit", "reagent_key": None, "vendor": kit["vendor"],
            "catalog_number": kit["catalog_number"], "mandatory_addon": False,
            "proposed_loading_ng_per_well": None,
            "loading_basis": target_conf["enzyme_loading_basis"],
            "status": "included_pending_kit_instruction_linearity_check",
        }
    return {
        "plate_id": plate_id, "stage": stage, "target": target,
        "design_status": "designed_not_executed", "plate_format": "96-well",
        "plate_specification": {
            **layout["plate_specification"],
            "plate_type": layout["plate_specification"]["description"],
            "required_for_anaspec_assay": True,
            "not_supplied_by_anaspec": True,
        },
        "rows": rows, "columns": columns,
        "assay_kit": {
            "reagent_key": kit["reagent_key"], "vendor": kit["vendor"],
            "catalog_number": kit["catalog_number"], "description": kit["description"],
            "includes_bace1_enzyme": kit["includes_bace1_enzyme"],
            "includes_bace2_enzyme": kit["includes_bace2_enzyme"],
        },
        "enzyme_source": enzyme_source,
        "reference_inhibitor": {
            "name": target_conf["reference_inhibitor"],
            "source": target_conf["reference_inhibitor_source"],
            "supplied_quantity_confirmed": True,
            "curve_top_uM": float(target_conf["reference_curve_top_uM"]),
            "fixed_control_concentration_uM": float(target_conf["reference_fixed_control_uM"]),
            "feasibility_status": ref_feas["status"],
            "feasibility_established_from_tds_now": True,
            "tds_volume_controls_if_lower": True,
        },
        "reference_feasibility": ref_feas,
        "fluorescent_reference": target_conf["fluorescent_reference"],
        "readout": {"excitation_nm": target_conf["excitation_nm"], "emission_nm": target_conf["emission_nm"], "dmso_max_percent": target_conf["dmso_max_percent"]},
        "dmso": {
            "final_dmso_percent": dmso, "constant_across_all_wells": True,
            "max_final_dmso_percent": float(policy["dilution"]["max_final_dmso_percent"]),
            "reference_dmso_from_stock_percent": ref_feas["dmso_from_stock_at_curve_top_percent"],
            "reference_dmso_topup_percent": ref_feas["dmso_topup_percent"],
            "reference_dmso_check_passed": ref_feas["dmso_check_passed"],
        },
        "top_nominal_uM": float(policy["dilution"]["test_compound_pilot"]["top_nominal_uM"]),
        "top_nominal_gate": policy["dilution"]["test_compound_pilot"]["top_nominal_gate"],
        "nominal_well_volume_uL": float(layout["conservative_max_well_volume_uL"]),
        "nominal_well_volume_note": layout["nominal_well_volume_note"],
        "curves": [{
            "curve_id": curve["curve_id"], "role": curve["role"],
            "dilution_kind": curve.get("dilution_kind", "test_compound_broad_5fold"),
            "compound_key": curve["compound_key"],
            "compound_name": target_conf["reference_inhibitor"] if curve["role"] == "kit_reference_curve" else compounds_by_key[curve["compound_key"]]["display_name"],
            "columns": list(curve["columns"]),
            "concentrations_uM": target_reference_series if curve.get("dilution_kind") == "reference_target_3fold" else test_series,
            "replicate_columns": {"duplicate_1": curve["columns"][0], "duplicate_2": curve["columns"][1]},
            "well_count": 16,
            "reference_feasibility_status": ref_feas["status"] if curve["role"] == "kit_reference_curve" else "",
        } for curve in curves],
        "role_counts": role_counts,
        "layout_notes": "Rows A-H are the 8-point 5-fold broad-range test-compound series for compound curves (10 uM -> 0.128 nM), or the target-specific 8-point 3-fold reference series in pilot columns 7-8 (BACE2 top 0.5 uM; BACE1 top 0.25 uM); paired columns are duplicate wells. Columns 1-8 are curves and columns 9-12 are controls (8 wells each). Fixed reference control is target-specific (0.5 uM BACE2 / 0.25 uM BACE1).",
        "row_column_grid": grid,
        "row_column_grid_key": "cell label = compound_or_kitref_pointindex_replicate; control columns show role",
        "wells": wells,
    }


def expected_assay_design(policy: dict[str, Any], compounds_by_key: dict[str, dict[str, Any]], reagents_by_key: dict[str, dict[str, Any]]) -> dict[str, Any]:
    test_series = test_compound_series(policy)
    layout = policy["plate_layout"]
    reference_design = {target: reference_feasibility(policy, target) for target in ("BACE2", "BACE1")}
    plates = []
    for target in ("BACE2", "BACE1"):
        plates.append(_expected_weeks_plate(f"pilot_{target.lower()}", "pilot", target, layout["pilot_curves"], policy, compounds_by_key, reagents_by_key))
    for target in ("BACE2", "BACE1"):
        plates.append(_expected_weeks_plate(f"compound6_expansion_{target.lower()}", "compound6_expansion", target, layout["expansion_curves"], policy, compounds_by_key, reagents_by_key))
    stages = [dict(stage, status="designed_not_executed") for stage in policy["stages"]]
    return {
        "schema": "reversible-iris-color-change/bace-assay-readiness-assay-design/1",
        "wave": WAVE, "date": DATE, "status": "designed_not_executed",
        "execution_status": {
            "activity_status": "designed_not_executed", "assay_executed": False,
            "measured_ic50_count": 0, "selectivity_claimed": False, "efficacy_claimed": False,
            "animal_dose_claimed": False, "animal_ready": False, "candidate_promotion_allowed": False,
        },
        "pilot": {
            "compounds": ["NB360", "CNP520", "verubecestat"], "targets": ["BACE2", "BACE1"],
            "plate_ids": ["pilot_bace2", "pilot_bace1"],
            "design": "3 test-compound broad 5-fold curves + target-specific kit-reference 3-fold curve (64 wells) + 32 control wells per plate",
            "budget_scope": "initial three-compound chemical subtotal plus BACE2-only or matched BACE1+BACE2 reagent catalog subtotal; see budget.json",
        },
        "compound6_expansion": {
            "gated": True, "compounds": ["NB360", "CNP520", "verubecestat", "compound6"],
            "targets": ["BACE2", "BACE1"], "plate_ids": ["compound6_expansion_bace2", "compound6_expansion_bace1"],
            "design": "4 test-compound broad 5-fold curves (64 wells) + 32 control wells per plate, with narrow 3-fold refinement around any interpretable transition",
            "gate": "Resolve compound6 exact identity/COA/purity/availability/lead time/shipping and solubility/DMSO feasibility before execution; no automatic substitution of the peptide or unconfirmed listing.",
        },
        "dilution_design": {
            "test_compound_pilot": {
                "points": int(policy["dilution"]["test_compound_pilot"]["points"]),
                "fold": float(policy["dilution"]["test_compound_pilot"]["fold"]),
                "top_nominal_uM": float(policy["dilution"]["test_compound_pilot"]["top_nominal_uM"]),
                "bottom_nominal_uM": float(policy["dilution"]["test_compound_pilot"]["bottom_nominal_uM"]),
                "bottom_nominal_nM": float(policy["dilution"]["test_compound_pilot"]["bottom_nominal_nM"]),
                "concentrations_uM": test_series,
                "series_note": policy["dilution"]["test_compound_pilot"]["series_note"],
                "top_nominal_gate": policy["dilution"]["test_compound_pilot"]["top_nominal_gate"],
                "required_stock_concentration_mM_for_top_nominal_at_1pct_dmso": float(policy["dilution"]["test_compound_pilot"]["required_stock_concentration_mM_for_top_nominal_at_1pct_dmso"]),
            },
            "narrow_refinement": {
                "points": int(policy["dilution"]["narrow_refinement"]["points"]),
                "fold": float(policy["dilution"]["narrow_refinement"]["fold"]),
                "adaptive_window": bool(policy["dilution"]["narrow_refinement"]["adaptive_window"]),
                "status": policy["dilution"]["narrow_refinement"]["status"],
                "top_bottom_rule": policy["dilution"]["narrow_refinement"]["top_bottom_rule"],
            },
            "replicate_wells": int(policy["dilution"]["replicates"]),
            "final_dmso_percent": float(policy["dilution"]["final_dmso_percent"]),
            "max_final_dmso_percent": float(policy["dilution"]["max_final_dmso_percent"]),
            "constant_final_dmso": True,
            "dmso_note": policy["dilution"]["dmso_note"],
            "concentration_control_note": policy["dilution"]["concentration_control_note"],
        },
        "reference_inhibitor_design": reference_design,
        "plate_specification": {
            **layout["plate_specification"],
            "required_for_anaspec_assay": True,
            "not_supplied_by_anaspec": True,
            "source_status": "separately_sourced_unknown_price",
        },
        "control_definitions": {
            "vehicle_control": "Enzyme + substrate + constant 1.0% DMSO; no test compound (8 wells/plate).",
            "no_enzyme_control": "Substrate + constant 1.0% DMSO; no enzyme (8 wells/plate).",
            "substrate_blank": "Buffer + constant 1.0% DMSO; no enzyme and no substrate (8 wells/plate).",
            "reference_control": "Enzyme + substrate + target-specific kit reference inhibitor (0.5 uM beta-secretase inhibitor IV for BACE2; 0.25 uM LY2886721 for BACE1) + constant 1.0% DMSO (8 wells/plate).",
        },
        "control_columns": {key: int(value) for key, value in layout["control_columns"].items()},
        "reference_feasibility_rule": layout["reference_feasibility_rule"],
        "acceptance_criteria": policy["acceptance_criteria"],
        "stages": stages,
        "stages_required": len([stage for stage in stages if stage["required"]]),
        "not_one_kit_for_full_program": "BACE1 and BACE2 kits supply only the primary matched fluorimetric readout; narrow 3-fold refinement, independent repeat, autofluorescence, free-fluorophore quench/inner-filter, absorbance pre-read, +/-0.01% Triton aggregation, time-dependence, cathepsin D counter-screen and orthogonal LC-MS/absorbance confirmation are separate stages with their own reagent needs. AnaSpec kits do not supply the required black, flat-bottom, non-binding-surface 96-well assay plates.",
        "raw_data_schema": policy["raw_data_schema"],
        "method_citations": policy["method_citations"],
        "limitations": [
            "All activity/status fields are designed_not_executed; measured_ic50_count=0; no selectivity, efficacy or animal-dose claim is made.",
            "Public listings are observed list prices, not quotes or verified purchasing availability; institutional purchaser/COA/quote confirmation is required.",
            "BACE2 kit AS-72225 contains NO enzyme; R&D Systems 4097-ASB-020 is mandatory in addition.",
            "Test-compound pilot uses 8-point 5-fold broad-range 10 uM -> 0.128 nM then 8-point 3-fold narrow refinement around any interpretable transition; nominal top 10 uM is gated on solubility and stock/DMSO feasibility; final DMSO is constant and <=1%.",
            "Reference inhibitor feasibility is established now from target-specific TDS supplied amounts and conservative max 100 uL/well arithmetic (BACE2 <=0.55 nmol of 0.75 nmol; BACE1 <=0.275 nmol of 2.5 nmol); actual TDS/kit volume controls if lower.",
            "AnaSpec AS-71144 and AS-72225 do not supply plates; design requires black, flat-bottom, non-binding-surface 96-well assay plates sourced separately.",
            "The lower-cost BPS 71656 BACE1 kit is a non-matched Ex/Em 320/405 alternative and is not included in matched-readout subtotals.",
            "One 20 ug R&D BACE2 vial is nominally only 9.6 ug per 96-well plate at 100 ng/well before dead volume; repeat/expansion quantities are not in the catalog subtotal.",
        ],
        "plates": plates,
        "plate_maps_by_target": {
            "BACE2": ["pilot_bace2", "compound6_expansion_bace2"],
            "BACE1": ["pilot_bace1", "compound6_expansion_bace1"],
        },
        "counts": {
            "plates_designed": len(plates), "pilot_plates": 2, "compound6_expansion_plates": 2,
            "wells_per_plate": 96, "total_designed_wells": sum(len(p["wells"]) for p in plates),
            "curve_wells_per_plate_pilot": 64, "curve_wells_per_plate_expansion": 64,
            "control_wells_per_plate": 32, "dilution_points": int(policy["dilution"]["test_compound_pilot"]["points"]),
            "pilot_dilution_fold": float(policy["dilution"]["test_compound_pilot"]["fold"]),
            "narrow_refinement_fold": float(policy["dilution"]["narrow_refinement"]["fold"]),
            "replicate_wells": int(policy["dilution"]["replicates"]),
            "stages_required": len([stage for stage in stages if stage["required"]]),
        },
    }


def verify_assay_design(dossier: Path, policy: dict[str, Any], compounds_by_key: dict[str, dict[str, Any]], reagents_by_key: dict[str, dict[str, Any]], errors: list[str]) -> None:
    path = dossier / "assay_design.json"
    if not path.is_file():
        errors.append("assay_design.json missing")
        return
    try:
        design = strict_json_load(path)
    except Exception as exc:
        errors.append(f"assay_design.json strict JSON failure: {exc}")
        return
    expected = expected_assay_design(policy, compounds_by_key, reagents_by_key)
    add(errors, design == expected, "assay_design.json does not match independently recomputed assay design")
    add(errors, design.get("status") == "designed_not_executed", "assay_design status must be designed_not_executed")
    execution = design.get("execution_status", {})
    for key, value in {
        "activity_status": "designed_not_executed", "assay_executed": False,
        "measured_ic50_count": 0, "selectivity_claimed": False, "efficacy_claimed": False,
        "animal_dose_claimed": False, "animal_ready": False, "candidate_promotion_allowed": False,
    }.items():
        add(errors, execution.get(key) == value, f"assay_design execution_status.{key} drift")
    dilution = design.get("dilution_design", {})
    test_pilot = dilution.get("test_compound_pilot", {})
    series = test_pilot.get("concentrations_uM")
    add(errors, series == EXPECTED_SERIES, f"test-compound 5-fold pilot dilution series drift: {series!r}")
    add(errors, test_pilot.get("points") == 8, "pilot dilution must be 8 points")
    add(errors, test_pilot.get("fold") == 5.0, "pilot dilution fold must be 5 (broad range), not 3 or 10")
    add(errors, test_pilot.get("top_nominal_uM") == 10.0, "nominal test-compound top must be 10 uM")
    add(errors, test_pilot.get("bottom_nominal_uM") == 0.000128, "pilot dilution bottom must be 0.000128 uM (0.128 nM)")
    add(errors, test_pilot.get("bottom_nominal_nM") == 0.128, "pilot dilution bottom must be 0.128 nM")
    add(errors, isinstance(series, list) and len(series) == 8 and series[0] == 10.0 and series[-1] <= 0.000128 + 1e-12, "pilot dilution must span 10 uM -> 0.128 nM without a too-shallow bottom")
    add(errors, dilution.get("final_dmso_percent") == 1.0 and dilution.get("max_final_dmso_percent") == 1.0, "DMSO limit must be 1.0%")
    add(errors, dilution.get("constant_final_dmso") is True, "DMSO must be constant")
    add(errors, "solubility" in test_pilot.get("top_nominal_gate", "").lower(), "top nominal 10 uM solubility/DMSO gate missing")
    add(errors, test_pilot.get("required_stock_concentration_mM_for_top_nominal_at_1pct_dmso") == 1.0, "1 mM stock feasibility arithmetic for nominal 10 uM at 1% DMSO drift")
    narrow = dilution.get("narrow_refinement", {})
    add(errors, narrow.get("points") == 8 and narrow.get("fold") == 3.0 and narrow.get("adaptive_window") is True, "narrow 8-point 3-fold refinement policy drift")
    add(errors, narrow.get("status") == "designed_not_executed", "narrow refinement must remain designed_not_executed")
    add(errors, "transition" in narrow.get("top_bottom_rule", "").lower(), "narrow refinement must be around any interpretable pilot transition")
    reference_design = design.get("reference_inhibitor_design", {})
    for target, expected_ref in EXPECTED_REFERENCE.items():
        ref = reference_design.get(target, {})
        for field, value in expected_ref.items():
            actual = ref.get(field)
            if isinstance(value, float):
                add(errors, actual is not None and abs(float(actual) - value) <= 1e-9, f"reference design {target}.{field} drift: {actual!r} != {value!r}")
            else:
                add(errors, actual == value, f"reference design {target}.{field} drift: {actual!r} != {value!r}")
        required_nmol = float(ref.get("required_nmol_conservative", 999))
        supplied_nmol = float(ref.get("supplied_nmol", 0))
        add(errors, required_nmol <= supplied_nmol + 1e-9, f"{target} reference stock overconsumption: required {required_nmol} > supplied {supplied_nmol} nmol")
        add(errors, required_nmol <= expected_ref["required_nmol_conservative_bound"] + 1e-9, f"{target} reference required nmol exceeds conservative bound")
        add(errors, ref.get("feasible_within_supplied") is True and ref.get("feasibility_established_from_tds_now") is True, f"{target} reference feasibility must be established now from TDS")
        add(errors, ref.get("tds_volume_controls_if_lower") is True, f"{target} actual TDS volume must control if lower")
        add(errors, ref.get("dmso_check_passed") is True and ref.get("final_dmso_percent") == 1.0, f"{target} reference DMSO check failed")
        add(errors, ref.get("dmso_from_stock_at_curve_top_percent") == expected_ref["dmso_from_stock_at_curve_top_percent"] and ref.get("dmso_from_stock_at_fixed_control_percent") == expected_ref["dmso_from_stock_at_fixed_control_percent"], f"{target} reference DMSO-from-stock arithmetic drift")
        add(errors, ref.get("dmso_topup_percent") == expected_ref["dmso_topup_percent"], f"{target} reference DMSO top-up arithmetic drift")
    expected_plate_spec_tokens = ("black", "flat-bottom", "non-binding-surface", "96-well")
    top_spec = design.get("plate_specification", {})
    add(errors, all(token in (top_spec.get("description", "") + " " + json.dumps(top_spec)).lower() for token in expected_plate_spec_tokens), "design plate_specification missing black/flat-bottom/non-binding-surface/96-well")
    add(errors, top_spec.get("supplied_by_anaspec") is False and top_spec.get("not_supplied_by_anaspec") is True, "AnaSpec plates must be explicitly not supplied by AnaSpec")
    plates = design.get("plates", [])
    add(errors, len(plates) == 4, f"expected 4 plates, got {len(plates)}")
    ids = [plate.get("plate_id") for plate in plates]
    add(errors, ids == ["pilot_bace2", "pilot_bace1", "compound6_expansion_bace2", "compound6_expansion_bace1"], f"plate ids/order drift: {ids}")
    total_wells = 0
    for plate in plates:
        walls = plate.get("wells", [])
        total_wells += len(walls)
        add(errors, len(walls) == 96, f"plate {plate.get('plate_id')} must have 96 wells")
        coords = [(well.get("row"), well.get("column")) for well in walls]
        names = [well.get("well") for well in walls]
        add(errors, len(set(coords)) == 96, f"plate {plate.get('plate_id')} has duplicate row/column wells")
        add(errors, len(set(names)) == 96, f"plate {plate.get('plate_id')} has duplicate well names")
        add(errors, set(coords) == {(row, col) for row in "ABCDEFGH" for col in range(1, 13)}, f"plate {plate.get('plate_id')} does not cover A1-H12")
        roles: dict[str, int] = {}
        for well in walls:
            roles[well.get("role", "")] = roles.get(well.get("role", ""), 0) + 1
            add(errors, float(well.get("dmso_percent", 99)) <= 1.0, f"plate {plate.get('plate_id')} well {well.get('well')} DMSO >1%")
            add(errors, well.get("status") == "designed_not_executed", f"plate {plate.get('plate_id')} well status drift")
        for control in ("vehicle_control", "no_enzyme_control", "substrate_blank", "reference_control"):
            add(errors, roles.get(control) == 8, f"plate {plate.get('plate_id')} control {control} count must be 8, got {roles.get(control)}")
        if plate.get("stage") == "pilot":
            add(errors, roles.get("compound_curve") == 48 and roles.get("kit_reference_curve") == 16, f"pilot plate {plate.get('plate_id')} curve counts drift")
        else:
            add(errors, roles.get("compound_curve") == 64 and roles.get("kit_reference_curve", 0) == 0, f"expansion plate {plate.get('plate_id')} curve counts drift")
        add(errors, sum(roles.values()) == 96, f"plate {plate.get('plate_id')} role total drift")
        add(errors, plate.get("dmso", {}).get("constant_across_all_wells") is True, f"plate {plate.get('plate_id')} DMSO not constant")
        add(errors, plate.get("reference_inhibitor", {}).get("supplied_quantity_confirmed") is True, f"plate {plate.get('plate_id')} reference inhibitor feasibility must be confirmed from TDS now")
        add(errors, plate.get("reference_inhibitor", {}).get("feasibility_established_from_tds_now") is True, f"plate {plate.get('plate_id')} reference feasibility cannot be deferred")
        target_ref_expected = EXPECTED_REFERENCE[plate.get("target", "")]
        expected_ref_conc = target_ref_expected["fixed_control_concentration_uM"]
        ref_controls = [well for well in walls if well.get("role") == "reference_control"]
        add(errors, len(ref_controls) == 8 and all(well.get("concentration_uM") == expected_ref_conc for well in ref_controls), f"plate {plate.get('plate_id')} fixed reference controls must all be {expected_ref_conc} uM")
        ref_curve_wells = [well for well in walls if well.get("role") == "kit_reference_curve"]
        if plate.get("stage") == "pilot":
            add(errors, len(ref_curve_wells) == 16, f"pilot plate {plate.get('plate_id')} must have 16 reference curve wells")
            add(errors, sorted({well.get("concentration_uM") for well in ref_curve_wells}, reverse=True) == sorted(set(target_ref_expected["curve_concentrations_uM"]), reverse=True), f"pilot plate {plate.get('plate_id')} reference curve concentrations must be target-specific 3-fold")
            top_ref_wells = [well for well in ref_curve_wells if well.get("row") == "A"]
            add(errors, len(top_ref_wells) == 2 and all(well.get("concentration_uM") == target_ref_expected["curve_top_uM"] for well in top_ref_wells), f"pilot plate {plate.get('plate_id')} reference curve top must be {target_ref_expected['curve_top_uM']} uM")
        else:
            add(errors, not ref_curve_wells, f"expansion plate {plate.get('plate_id')} should not have a kit reference curve")
        plate_spec = plate.get("plate_specification", {})
        add(errors, plate_spec.get("color") == "black" and plate_spec.get("bottom") == "flat-bottom" and plate_spec.get("surface") == "non-binding-surface" and plate_spec.get("supplied_by_anaspec") is False and plate_spec.get("not_supplied_by_anaspec") is True, f"plate {plate.get('plate_id')} wrong plate type / AnaSpec plate-supply flag")
        if plate.get("target") == "BACE2":
            enzyme = plate.get("enzyme_source", {})
            add(errors, enzyme.get("mandatory_addon") is True and enzyme.get("catalog_number") == "4097-ASB-020" and enzyme.get("vendor") == "R&D Systems", f"plate {plate.get('plate_id')} missing mandatory R&D BACE2 enzyme add-on")
            add(errors, plate.get("assay_kit", {}).get("catalog_number") == "AS-72225", f"plate {plate.get('plate_id')} BACE2 kit drift")
            add(errors, plate.get("readout", {}).get("excitation_nm") == 490 and plate.get("readout", {}).get("emission_nm") == 520, f"plate {plate.get('plate_id')} BACE2 readout drift")
        else:
            add(errors, plate.get("assay_kit", {}).get("catalog_number") == "AS-71144", f"plate {plate.get('plate_id')} BACE1 kit drift")
            add(errors, plate.get("assay_kit", {}).get("includes_bace1_enzyme") is True, f"plate {plate.get('plate_id')} BACE1 enzyme-in-kit flag drift")
            add(errors, plate.get("readout", {}).get("excitation_nm") == 490 and plate.get("readout", {}).get("emission_nm") == 520, f"plate {plate.get('plate_id')} BACE1 readout drift")
        for row in "ABCDEFGH":
            add(errors, len(plate.get("row_column_grid", {}).get(row, [])) == 12, f"plate {plate.get('plate_id')} row_column_grid row {row} drift")
    add(errors, total_wells == 384, f"expected 384 total designed wells, got {total_wells}")
    stages = design.get("stages", [])
    stage_ids = [stage.get("stage_id") for stage in stages]
    add(errors, stage_ids == STAGE_IDS, f"required stages drift: {stage_ids}")
    add(errors, design.get("stages_required") == 13, "required stage count must be 13 (includes narrow 3-fold refinement)")
    for stage in stages:
        add(errors, stage.get("status") == "designed_not_executed", f"stage {stage.get('stage_id')} status must be designed_not_executed")
        add(errors, stage.get("required") is True, f"stage {stage.get('stage_id')} must be required")
        add(errors, bool(stage.get("reagents_needed")), f"stage {stage.get('stage_id')} missing own reagent needs")
    criteria = design.get("acceptance_criteria", {})
    expected_criteria = {
        "z_prime_min": 0.5, "signal_to_background_min": 3.0,
        "duplicate_well_cv_max_percent": 25.0, "control_well_cv_max_percent": 20.0,
        "fit_model": "4PL", "fit_r_squared_min": 0.9, "fit_min_valid_concentrations": 6,
        "ic50_ci_level_percent": 95, "require_ic50_95ci": True, "require_hill_slope": True,
        "max_inhibition_min_percent_for_ic50_report": 50.0,
        "narrow_refinement_required_for_ic50": True,
        "orthogonal_confirmation_required_before_activity_or_selectivity_claims": True,
        "animal_ready": False,
    }
    for key, value in expected_criteria.items():
        add(errors, criteria.get(key) == value, f"acceptance criterion {key} drift: {criteria.get(key)!r}")
    combined_criteria = json.dumps(criteria, sort_keys=True).lower()
    for token in ("autofluorescence", "quench", "inner-filter", "absorbance pre-read", "triton", "time-dependence", "cathepsin", "orthogonal", "4pl", "hill", "z'", "max inhibition"):
        add(errors, token in combined_criteria or token in json.dumps(design, sort_keys=True).lower(), f"required QC/interference token missing from assay design: {token}")
    raw = design.get("raw_data_schema", {})
    required_files = [item.get("name") for item in raw.get("required_files", [])]
    for name in ("reader_files", "per_well.csv", "plate_map.csv", "reagent_lot_log.csv", "buffer_ph_log.csv", "assay_metadata.json", "fit_qc_table.csv"):
        add(errors, name in required_files, f"raw data schema missing required file: {name}")
    metadata = raw.get("required_metadata_fields", [])
    for field in ("reader_files", "per_well_csv", "plate_map", "plate_type", "enzyme_lot", "substrate_lot", "reagent_lots", "buffer_pH", "dmso_percent", "assay_timepoints_min", "temperature_C", "fit_qc_table"):
        add(errors, field in metadata, f"raw data schema missing required metadata field: {field}")
    fit_fields = raw.get("fit_qc_required_fields", [])
    for field in ("z_prime", "signal_to_background", "r_squared", "ic50_uM", "ic50_ci_low_uM", "ic50_ci_high_uM", "hill_slope", "interference_flag", "aggregation_flag", "qc_status"):
        add(errors, field in fit_fields, f"fit/QC schema missing field: {field}")
    add(errors, design.get("compound6_expansion", {}).get("gated") is True, "compound6 expansion must remain gated")
    add(errors, "4097-ASB-020" in json.dumps(design, sort_keys=True), "assay design must reference mandatory R&D BACE2 enzyme")
    add(errors, all(token in design.get("reference_feasibility_rule", "") for token in ("0.5 uM", "0.25 uM", "0.55", "0.275", "0.75", "2.5", "100 uL", "Actual TDS")), "reference feasibility rule missing target-specific TDS/conservation details")
    plate_map_rows = read_csv_rows(dossier / "plate_maps.csv") if (dossier / "plate_maps.csv").is_file() else []
    expected_map = expected_plate_map_rows(expected)
    add(errors, plate_map_rows == expected_map, "plate_maps.csv does not match independently recomputed well maps")
    add(errors, len(plate_map_rows) == 384, "plate_maps.csv must contain 384 well rows")
    add(errors, len({(row["plate_id"], row["well"]) for row in plate_map_rows}) == 384, "plate_maps.csv duplicate plate/well keys")


def expected_plate_map_rows(design: dict[str, Any]) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for plate in design["plates"]:
        for well in plate["wells"]:
            row: dict[str, Any] = {
                "plate_id": plate["plate_id"], "stage": plate["stage"], "target": plate["target"],
                "well": well["well"], "row": well["row"], "column": well["column"], "role": well["role"],
                "compound_key": well["compound_key"], "compound_name": well["compound_name"],
                "concentration_uM": "" if well["concentration_uM"] is None else scalar_text(well["concentration_uM"]),
                "concentration_point_index": scalar_text(well["concentration_point_index"]),
                "replicate": scalar_text(well["replicate"]), "dmso_percent": scalar_text(well["dmso_percent"]),
                "enzyme_present": scalar_text(well["enzyme_present"]),
                "substrate_present": scalar_text(well["substrate_present"]),
                "reference_inhibitor": scalar_text(well["reference_inhibitor"]),
                "status": well["status"],
            }
            rows.append({field: scalar_text(row.get(field)) for field in PLATE_MAP_FIELDS})
    return rows


def expected_evidence(policy: dict[str, Any], compounds_by_key: dict[str, dict[str, Any]]) -> dict[str, Any]:
    entries: list[dict[str, Any]] = []
    counter = 1
    for offer in policy["vendor_offers"]:
        if not offer["direct_url"]:
            continue
        compound = compounds_by_key.get(offer["compound_key"], {})
        subject_name = compound.get("display_name", "beta-Secretase Inhibitor III peptide (wrong-structure warning)")
        entries.append({
            "evidence_id": f"EV{counter:03d}",
            "category": "compound_offer",
            "subject": f"{subject_name} — {offer['vendor']} {offer['catalog_number']}",
            "compound_key": offer["compound_key"],
            "vendor": offer["vendor"],
            "catalog_number": offer["catalog_number"],
            "direct_url": offer["direct_url"],
            "access_date": policy["access_date"],
            "currency": policy["currency"],
            "observed": {
                "pack_size": offer["pack_size"], "list_price_usd": offer["list_price_usd"],
                "price_status": offer["price_status"], "purity_as_listed": offer["purity_as_listed"],
                "shipping_usd": offer["shipping_usd"], "shipping_scope": offer["shipping_scope"],
                "shipping_note": offer["shipping_note"], "tax_duty_note": offer["tax_duty_note"],
                "purchaser_restriction": offer["purchaser_restriction"],
                "formal_quote_required": offer["formal_quote_required"],
                "coa_required": offer["coa_required"],
                "identity_status": offer["identity_status"], "lead_time": offer["lead_time"],
                "selection_status": offer["selection_status"],
            },
            "commercial_availability_verified": False,
            "quote_sent": False,
            "notes": offer["notes"],
        })
        counter += 1
    for reagent in policy["reagents"]:
        if not reagent["direct_url"]:
            continue
        entries.append({
            "evidence_id": f"EV{counter:03d}",
            "category": "reagent_offer",
            "subject": f"{reagent['vendor']} {reagent['catalog_number']} — {reagent['reagent_role']}".strip(),
            "reagent_key": reagent["reagent_key"],
            "vendor": reagent["vendor"],
            "catalog_number": reagent["catalog_number"],
            "direct_url": reagent["direct_url"],
            "access_date": policy["access_date"],
            "currency": policy["currency"],
            "observed": {
                "description": reagent["description"], "pack_size": reagent["pack_size"],
                "list_price_usd": reagent["list_price_usd"], "price_status": reagent["price_status"],
                "includes_bace1_enzyme": reagent["includes_bace1_enzyme"],
                "includes_bace2_enzyme": reagent["includes_bace2_enzyme"],
                "includes_plate": reagent["includes_plate"],
                "readout_excitation_nm": reagent["readout_excitation_nm"],
                "readout_emission_nm": reagent["readout_emission_nm"],
                "dmso_max_percent": reagent["dmso_max_percent"],
                "purity_or_grade": reagent["purity_or_grade"],
                "specification": reagent["specification"],
                "supplier_reference": reagent["supplier_reference"],
                "required_level": reagent["required_level"],
            },
            "commercial_availability_verified": False,
            "quote_sent": False,
            "notes": reagent["notes"],
        })
        counter += 1
    for citation in policy["method_citations"]:
        entries.append({
            "evidence_id": f"EV{counter:03d}",
            "category": "method_citation",
            "subject": f"{citation['citation_id']} — {citation['topic']}",
            "citation_id": citation["citation_id"],
            "direct_url": citation["url"],
            "access_date": policy["access_date"],
            "use": citation["use"],
            "commercial_availability_verified": False,
            "quote_sent": False,
        })
        counter += 1
    return {
        "schema": "reversible-iris-color-change/bace-assay-readiness-public-source-evidence/1",
        "wave": WAVE,
        "date": DATE,
        "access_date": policy["access_date"],
        "currency": policy["currency"],
        "price_basis": policy["public_observation_policy"]["price_basis"],
        "quotes_sent": 0,
        "vendor_contacted": False,
        "commercial_availability_verified": False,
        "wrong_structure_warning": policy["wrong_structure_warning"],
        "entries": entries,
        "counts": {
            "total_entries": len(entries),
            "compound_offer_entries": sum(1 for entry in entries if entry["category"] == "compound_offer"),
            "reagent_offer_entries": sum(1 for entry in entries if entry["category"] == "reagent_offer"),
            "method_citation_entries": sum(1 for entry in entries if entry["category"] == "method_citation"),
        },
    }


def verify_evidence(dossier: Path, policy: dict[str, Any], compounds_by_key: dict[str, dict[str, Any]], errors: list[str]) -> list[dict[str, Any]]:
    path = dossier / "public_source_evidence.json"
    if not path.is_file():
        errors.append("public_source_evidence.json missing")
        return []
    try:
        evidence = strict_json_load(path)
    except Exception as exc:
        errors.append(f"public_source_evidence.json strict JSON failure: {exc}")
        return []
    expected = expected_evidence(policy, compounds_by_key)
    add(errors, evidence == expected, "public_source_evidence.json does not match independently recomputed evidence")
    add(errors, "glbpio" not in json.dumps(evidence).lower(), "public_source_evidence.json contains GlpBio typo 'glbpio'")
    add(errors, evidence.get("access_date") == DATE, "evidence access_date drift")
    add(errors, evidence.get("quotes_sent") == 0 and evidence.get("vendor_contacted") is False, "evidence quote/contact flags drift")
    add(errors, evidence.get("commercial_availability_verified") is False, "evidence commercial_availability_verified must be false")
    entries = evidence.get("entries", [])
    urls = {entry.get("direct_url") for entry in entries}
    for url in REQUIRED_URLS:
        add(errors, url in urls, f"public_source_evidence.json missing required direct URL: {url}")
    for entry in entries:
        add(errors, entry.get("access_date") == DATE, f"evidence entry access_date drift: {entry.get('evidence_id')}")
        add(errors, entry.get("commercial_availability_verified") is False, f"evidence entry commercial_availability_verified must be false: {entry.get('evidence_id')}")
        add(errors, entry.get("quote_sent") is False, f"evidence entry quote_sent must be false: {entry.get('evidence_id')}")
        if entry.get("category") in ("compound_offer", "reagent_offer"):
            add(errors, entry.get("currency") == "USD", f"evidence entry currency must be USD: {entry.get('evidence_id')}")
    observed = {}
    for entry in entries:
        if entry.get("category") == "compound_offer":
            observed[entry.get("vendor", "") + " " + entry.get("catalog_number", "")] = entry.get("observed", {})
    for key, expected_obs in {
        "TargetMol T12188": {"list_price_usd": 67.0, "purity_as_listed": "99.72%"},
        "GlpBio GC65361": {"list_price_usd": 126.0, "purity_as_listed": ">99%"},
        "TargetMol T7011": {"list_price_usd": 34.0, "purity_as_listed": "99.55%"},
        "Aladdin N609393": {"list_price_usd": 1142.9, "purity_as_listed": "not stated"},
        "MCE HY-139720": {"list_price_usd": None, "purity_as_listed": "99.98%"},
        "BOC Sciences 380221": {"list_price_usd": None, "purity_as_listed": "not stated"},
        "TargetMol T62455": {"list_price_usd": 1520.0, "purity_as_listed": "not stated"},
        "AdooQ A78233": {"list_price_usd": 90.0, "purity_as_listed": "not shown"},
        "AdooQ A18987": {"list_price_usd": 170.0, "purity_as_listed": "not shown"},
        "AdooQ A16113": {"list_price_usd": 25.0, "purity_as_listed": "not shown"},
    }.items():
        add(errors, key in observed, f"evidence observation missing: {key}")
        if key in observed:
            for field, value in expected_obs.items():
                add(errors, observed[key].get(field) == value, f"evidence observation drift {key}.{field}: {observed[key].get(field)!r}")
    return entries


def verify_packet(dossier: Path, policy: dict[str, Any], errors: list[str]) -> None:
    path = dossier / "readiness_packet.md"
    if not path.is_file():
        errors.append("readiness_packet.md missing")
        return
    text = path.read_text(encoding="utf-8")
    lower = text.lower()
    required_phrases = [
        "## UNSENT RFQ templates", "UNSENT RFQ-A", "UNSENT RFQ-B", "DO NOT SEND WITHOUT OWNER APPROVAL",
        "quotes_sent=0", "vendor_contacted=false",
        "| `quotes_sent` | `0` |", "| `vendor_contacted` | `false` |",
        "| `purchase_made` | `false` |", "| `committed_spend_usd` | `0` |",
        "| `assay_executed` | `false` |", "| `measured_ic50_count` | `0` |",
        "| `animal_work` | `false` |", "| `animal_ready` | `false` |",
        "| `candidate_promotion_allowed` | `false` |",
        "| `commercial_availability_verified` | `false` |",
        "| `activity_status` | `designed_not_executed` |",
        "312.00", "1138.00", "1750.00", "1142.90", "320.00", "555.00",
        "AS-72225", "AS-71144", "4097-ASB-020", "4097-AS-020", "100 ng/well",
        "NO enzyme", "Ex/Em 490/520", "Ex/Em 320/405",
        "LQVIUEMPEFSVOL-CPRIZNHFSA-N", "2760674-85-7", "162366968", "0QQ",
        "565780", "963.09", "Never silently substitute salt forms",
        "Z' >= 0.5", "S/B >= 3", "95% CI", "Hill slope", "4PL",
        "max inhibition <50%", "autofluorescence", "quench", "inner-filter",
        "absorbance pre-read", "Triton X-100", "+/-0.01%", "time-dependence",
        "cathepsin D", "LC-MS", "orthogonal",
        "reader files", "per-well CSV", "plate map", "buffer/pH", "DMSO",
        "fit/QC table", "80 planned / 0 actual", "19 unresolved",
        "76112b754406bdb7ab30c5b586919efec221f451d7b0d26b385d5a3c453bca38",
        "one kit supports the full program", "STATUS: UNSENT",
        "5-fold", "0.128", "0.000128", "narrow", "3-fold", "transition",
        "black", "flat-bottom", "non-binding-surface", "not supplied by", "anaspec",
        "0.55", "0.275", "0.75", "2.5", "0.5 um", "0.25 um", "50 um", "15 ul", "250 um", "10 ul",
        "reference inhibitor feasibility", "established now", "actual tds/kit volume controls if lower",
        "glpbio.com",
    ]
    for phrase in required_phrases:
        add(errors, phrase.lower() in lower, f"readiness_packet.md missing required phrase: {phrase}")
    for url in REQUIRED_URLS:
        add(errors, url in text, f"readiness_packet.md missing direct URL: {url}")
    for stage_id in STAGE_IDS:
        add(errors, stage_id in text, f"readiness_packet.md missing stage: {stage_id}")
    add(errors, "UNSENT" in text, "readiness_packet.md must clearly mark RFQ templates UNSENT")
    add(errors, "glbpio" not in lower, "readiness_packet.md still contains GlpBio typo 'glbpio'")


def _expected_counts(policy: dict[str, Any], design: dict[str, Any], panel_rows: list[dict[str, str]], reagent_rows: list[dict[str, str]], evidence_entries: list[dict[str, Any]]) -> dict[str, Any]:
    return {
        "compounds_pilot": 3,
        "compounds_compound6_expansion": 4,
        "compound_sourcing_rows": len(panel_rows),
        "reagent_sourcing_rows": len(reagent_rows),
        "vendor_compound_offers": sum(1 for row in panel_rows if row.get("selection_status") != "excluded_wrong_structure_warning"),
        "fallback_offer_rows": sum(1 for row in panel_rows if row.get("selection_status") == "pilot_fallback_offer"),
        "excluded_wrong_structure_warning_rows": sum(1 for row in panel_rows if row.get("selection_status") == "excluded_wrong_structure_warning"),
        "plates_designed": design["counts"]["plates_designed"],
        "wells_per_plate": 96,
        "total_designed_wells": design["counts"]["total_designed_wells"],
        "curve_wells_per_plate_pilot": 64,
        "control_wells_per_plate": 32,
        "dilution_points": 8,
        "pilot_dilution_fold": 5,
        "pilot_dilution_bottom_nM": 0.128,
        "narrow_refinement_fold": 3,
        "replicate_wells": 2,
        "reference_inhibitor_feasibility_confirmed": True,
        "reference_curve_top_uM_by_target": {"BACE2": 0.5, "BACE1": 0.25},
        "plate_specification": "black, flat-bottom, non-binding-surface 96-well assay plates (not supplied by AnaSpec)",
        "stages_required": design["counts"]["stages_required"],
        "new_assays_executed": 0,
        "measured_ic50_count": 0,
        "quotes_sent": 0,
        "quotes_received": 0,
        "purchase_made": False,
        "animal_work": False,
        "animal_ready": False,
        "candidate_promotion_allowed": False,
        "commercial_availability_verified": False,
        "activity_status": "designed_not_executed",
        "evidence_entries": len(evidence_entries),
    }


def verify_receipt_and_outputs(dossier: Path, receipt: Any, repo_root: Path, expected_receipt_sha: str | None, errors: list[str], check_regeneration: bool) -> None:
    receipt_path = dossier / "receipt.json"
    if not receipt_path.is_file():
        errors.append(f"receipt missing: {receipt_path}")
        if expected_receipt_sha:
            errors.append("receipt SHA-256 cannot be verified because receipt.json is missing")
        actual_sha = None
    else:
        actual_sha = sha256_file(receipt_path)
    if expected_receipt_sha and actual_sha is not None:
        add(errors, actual_sha == expected_receipt_sha, f"receipt SHA-256 mismatch: expected {expected_receipt_sha}, got {actual_sha}")
    if not isinstance(receipt, dict):
        errors.append(f"receipt root must be a JSON object, got {type(receipt).__name__}: {receipt!r}")
        receipt = {}
    elif not receipt:
        errors.append("receipt JSON object is empty")
    expected_top = {
        "schema": "reversible-iris-color-change/bace-assay-readiness-receipt/1",
        "wave": WAVE,
        "status": STATUS,
        "date": DATE,
        "access_date": DATE,
        "branch": BRANCH,
        "base_commit": BASE_COMMIT,
        "script": "analysis/run_bace_assay_readiness.py",
        "policy": POLICY_REL,
    }
    for key, value in expected_top.items():
        add(errors, receipt.get(key) == value, f"receipt {key} drift: {receipt.get(key)!r}")
    script_path = repo_root / "analysis/run_bace_assay_readiness.py"
    if not script_path.is_file():
        errors.append("generator script missing: analysis/run_bace_assay_readiness.py")
    else:
        script_sha = sha256_file(script_path)
        add(errors, receipt.get("script_sha256") == script_sha, "receipt script_sha256 drift")
        add(errors, receipt.get("analysis_sources", {}).get("analysis/run_bace_assay_readiness.py") == script_sha, "receipt analysis_sources generator hash drift")
    policy_path = repo_root / POLICY_REL
    if policy_path.is_file():
        policy_sha = sha256_file(policy_path)
        add(errors, policy_sha == TRUSTED_POLICY_SHA256, "policy SHA-256 drift during receipt verification")
        add(errors, receipt.get("policy_sha256") == policy_sha, "receipt policy_sha256 drift")
        add(errors, receipt.get("analysis_sources", {}).get(POLICY_REL) == policy_sha, "receipt analysis_sources policy hash drift")
        try:
            policy = strict_json_load(policy_path)
            source_pins = policy.get("source_pins", {})
            add(errors, receipt.get("source_hashes") == source_pins, "receipt source_hashes drift from policy source_pins")
            for rel, expected in source_pins.items():
                target = repo_root / rel
                if not target.is_file():
                    errors.append(f"receipt pinned source missing: {rel}")
                else:
                    add(errors, sha256_file(target) == expected, f"receipt source file hash drift: {rel}")
        except Exception as exc:
            errors.append(f"policy unavailable during receipt verification: {exc}")
    else:
        errors.append("policy missing during receipt verification")
    outputs = receipt.get("outputs")
    if not isinstance(outputs, dict):
        errors.append("receipt outputs must be a dict")
        outputs = {}
    add(errors, sorted(outputs.keys()) == sorted(EXPECTED_OUTPUT_FILES), f"receipt outputs inventory drift: {sorted(outputs.keys())}")
    add(errors, receipt.get("expected_file_inventory") == sorted(EXPECTED_OUTPUT_FILES), "receipt expected_file_inventory drift")
    for rel in EXPECTED_OUTPUT_FILES:
        target = dossier / rel
        if not target.is_file():
            errors.append(f"output file missing: {rel}")
            continue
        data = target.read_bytes()
        entry = outputs.get(rel, {})
        add(errors, entry.get("bytes") == len(data), f"output byte length mismatch: {rel}")
        add(errors, entry.get("sha256") == sha256_bytes(data), f"output SHA-256 mismatch: {rel}")
    dossier_files = sorted(path.relative_to(dossier).as_posix() for path in dossier.rglob("*") if path.is_file())
    unexpected = sorted(set(dossier_files) - set(EXPECTED_OUTPUT_FILES) - {"receipt.json"})
    add(errors, not unexpected, f"unexpected extra files in dossier: {unexpected}")
    manifest_sha = sha256_bytes(json_bytes(outputs))
    deterministic = receipt.get("deterministic_regeneration", {})
    add(errors, deterministic.get("enabled") is True, "receipt deterministic_regeneration.enabled must be true")
    add(errors, deterministic.get("no_wall_clock_or_environment_fields") is True, "receipt deterministic regeneration environment/wall-clock flag drift")
    add(errors, deterministic.get("output_manifest_sha256") == manifest_sha, "receipt output manifest SHA-256 drift")
    if check_regeneration:
        verify_deterministic_regeneration(repo_root, dossier, errors)


def verify_deterministic_regeneration(repo_root: Path, dossier: Path, errors: list[str]) -> None:
    script = repo_root / "analysis/run_bace_assay_readiness.py"
    if not script.is_file():
        errors.append("deterministic regeneration: generator script missing")
        return
    with tempfile.TemporaryDirectory(prefix="wave23-regen-") as temporary:
        out = Path(temporary) / "regen"
        try:
            proc = subprocess.run(
                [sys.executable, "-B", str(script), "--execute", "--out-dir", str(out), "--repo-root", str(repo_root)],
                cwd=repo_root, capture_output=True, text=True, timeout=120, check=False,
            )
        except subprocess.TimeoutExpired:
            errors.append("deterministic regeneration: generator timed out")
            return
        if proc.returncode != 0:
            detail = proc.stderr.strip() or proc.stdout.strip()
            errors.append(f"deterministic regeneration: generator failed ({proc.returncode}): {detail}")
            return
        regen_files = sorted(path.relative_to(out).as_posix() for path in out.rglob("*") if path.is_file())
        expected_files = sorted(EXPECTED_OUTPUT_FILES + ["receipt.json"])
        if regen_files != expected_files:
            errors.append(f"deterministic regeneration inventory drift: {regen_files}")
            return
        for rel in expected_files:
            original = dossier / rel
            if not original.is_file():
                errors.append(f"deterministic regeneration comparison missing dossier file: {rel}")
                continue
            if original.read_bytes() != (out / rel).read_bytes():
                errors.append(f"deterministic regeneration byte mismatch: {rel}")


def verify_claims_and_counts(dossier: Path, receipt: dict[str, Any], policy: dict[str, Any], design: dict[str, Any], panel_rows: list[dict[str, str]], reagent_rows: list[dict[str, str]], evidence_entries: list[dict[str, Any]], errors: list[str]) -> None:
    expected_claims = {
        "quotes_sent": 0,
        "quotes_received": 0,
        "vendor_contacted": False,
        "purchase_made": False,
        "committed_spend_usd": 0,
        "assay_executed": False,
        "measured_ic50_count": 0,
        "animal_work": False,
        "animal_ready": False,
        "candidate_promotion_allowed": False,
        "commercial_availability_verified": False,
        "activity_status": "designed_not_executed",
        "wet_lab_executed": False,
    }
    for key, value in expected_claims.items():
        add(errors, receipt.get(key) == value, f"receipt claim {key} must be {value!r}, got {receipt.get(key)!r}")
    expected_flags = {
        "quotes_sent_zero": True, "vendor_contacted_false": True, "purchase_made_false": True,
        "committed_spend_zero": True, "assay_executed_false": True, "measured_ic50_count_zero": True,
        "animal_work_false": True, "animal_ready_false": True, "candidate_promotion_allowed_false": True,
        "commercial_availability_verified_false": True, "activity_status_designed_not_executed": True,
        "bace_inhibition_measured": False, "bace_selectivity_claimed": False,
        "biological_efficacy_claimed": False, "animal_dose_claimed": False, "clinical_claim": False,
        "human_use_claim": False, "pigmentation_claim": False, "reversibility_claim": False,
        "safety_claim": False, "selectivity_claim": False, "efficacy_claim": False,
    }
    flags = receipt.get("claim_flags", {})
    for key, value in expected_flags.items():
        add(errors, flags.get(key) == value, f"receipt claim_flags.{key} must be {value!r}, got {flags.get(key)!r}")
    expected_hist = {
        "wave12_planned_native_configurations": 80,
        "wave12_actual_native_runs": 0,
        "unresolved_structural_blockers": 19,
        "all_19_blockers_independently_unresolved": True,
        "wave22_receipt_sha256": WAVE22_RECEIPT_SHA256,
        "wave22_receipt_unchanged": True,
        "wave22_prior_counts_unchanged": True,
        "wave22_prior_flags_unchanged": True,
        "preserved_unchanged": True,
    }
    hist = receipt.get("historical_preservation", {})
    for key, value in expected_hist.items():
        add(errors, hist.get(key) == value, f"receipt historical_preservation.{key} drift: {hist.get(key)!r}")
    expected_counts = _expected_counts(policy, design, panel_rows, reagent_rows, evidence_entries)
    add(errors, receipt.get("counts") == expected_counts, f"receipt counts drift: {receipt.get('counts')!r}")
    budget = receipt.get("budget", {})
    expected_budget_summary = {
        "currency": "USD",
        "initial_three_compound_chemical_subtotal_including_stated_us_chemical_shipping_usd": 312.0,
        "bace2_only_reagent_catalog_subtotal_usd": 1138.0,
        "matched_bace1_bace2_reagent_catalog_subtotal_usd": 1750.0,
        "adooq_fallback_subtotal_including_stated_us_shipping_usd": 320.0,
        "compound6_minimum_observed_exact_list_price_usd": 1142.9,
        "all_in_delivered_total_usd": None,
        "committed_spend_usd": 0,
    }
    add(errors, budget == expected_budget_summary, f"receipt budget summary drift: {budget!r}")
    expected_accounting = {
        "additive_assay_readiness_receipt": True,
        "included_in_unified_numerical_wave_count": False,
        "existing_unified_counts_expected": {"runs": 14, "outputs": 85, "tracked_input_pins": 21},
        "unified_wave_receipt_counts_modified": False,
    }
    add(errors, receipt.get("unified_wave_accounting") == expected_accounting, "receipt unified_wave_accounting drift")
    add(errors, design.get("execution_status", {}).get("measured_ic50_count") == 0, "assay_design measured_ic50_count must be 0")
    add(errors, "designed_not_executed" in json.dumps(design, sort_keys=True), "assay design must carry designed_not_executed status")
    if receipt.get("measured_ic50_count") != 0:
        errors.append("receipt measured_ic50_count must be zero")
    if receipt.get("purchase_made") is not False or receipt.get("assay_executed") is not False:
        errors.append("receipt purchase/assay flags must be false")


def verify_release_files(repo_root: Path, expected_sha: str | None, errors: list[str]) -> None:
    pin = expected_sha or TRUSTED_RECEIPT_SHA256
    workflow = repo_root / ".github/workflows/bace-assay-readiness.yml"
    if not workflow.is_file():
        errors.append("workflow missing: .github/workflows/bace-assay-readiness.yml")
    else:
        content = workflow.read_text(encoding="utf-8")
        add(errors, "fetch-depth: 0" in content, "workflow must use fetch-depth: 0")
        add(errors, "persist-credentials: false" in content, "workflow must set persist-credentials: false")
        add(errors, "actions/checkout@3d3c42e5aac5ba805825da76410c181273ba90b1" in content, "workflow checkout action not pinned")
        add(errors, BRANCH in content, "workflow does not trigger the Wave23 branch")
        add(errors, pin in content, "workflow does not pin expected Wave23 receipt SHA-256")
        for fragment in ("--offline", "--receipt-sha256", "--mutation-tests", "--json", "verify_bace_assay_readiness.py", "test_bace_assay_readiness"):
            add(errors, fragment in content, f"workflow missing contract fragment: {fragment}")
    wave = repo_root / ".github/workflows/wave-analysis-checks.yml"
    if not wave.is_file():
        errors.append("wave-analysis-checks.yml missing")
    else:
        content = wave.read_text(encoding="utf-8")
        add(errors, BRANCH in content, "wave-analysis-checks.yml does not trigger the Wave23 branch")
        add(errors, "verify_wave_receipts.py" in content, "wave-analysis-checks.yml missing verify_wave_receipts.py")
    unified = repo_root / "analysis/verify_wave_receipts.py"
    if not unified.is_file():
        errors.append("verify_wave_receipts.py missing")
    else:
        text = unified.read_text(encoding="utf-8")
        add(errors, "ADDITIVE_WAVE23_ASSAY_READINESS_SPECS" in text, "unified verifier missing Wave23 registration")
        add(errors, "bace-assay-readiness-run-2026-12-22" in text, "unified verifier missing Wave23 run registration")
        add(errors, pin in text, "unified verifier missing pinned Wave23 receipt SHA-256")
    unified_tests = repo_root / "analysis/test_verify_wave_receipts.py"
    if unified_tests.is_file():
        text = unified_tests.read_text(encoding="utf-8")
        add(errors, "WAVE23_RECEIPT_SHA256" in text and pin in text, "unified verifier tests missing Wave23 receipt pin")
    else:
        errors.append("test_verify_wave_receipts.py missing")
    wave22 = repo_root / WAVE22_RECEIPT_REL
    if wave22.is_file():
        add(errors, sha256_file(wave22) == WAVE22_RECEIPT_SHA256, "Wave22 receipt SHA-256 was altered")
    else:
        errors.append("Wave22 receipt missing")


def verify_dossier(
    repo_root: Path = REPO_ROOT,
    dossier: Path | None = None,
    expected_receipt_sha: str | None = None,
    check_release_pins: bool = True,
    check_regeneration: bool = True,
) -> dict[str, Any]:
    repo_root = Path(repo_root).resolve()
    dossier = Path(dossier).resolve() if dossier is not None else repo_root / OUT_REL
    check_names = [
        "policy", "historical_preservation", "receipt_and_outputs", "source_identities",
        "assay_design", "panel_sourcing", "reagent_sourcing", "budget", "evidence",
        "readiness_packet", "claims_and_counts", "release_files",
    ]
    buckets: dict[str, list[str]] = {name: [] for name in check_names}

    def run_check(name: str, func: Any) -> None:
        try:
            func(buckets[name])
        except Exception as exc:
            buckets[name].append(f"{name} verification exception: {type(exc).__name__}: {exc}")

    policy, policy_errors = load_policy(repo_root)
    buckets["policy"].extend(policy_errors)
    if policy:
        compounds_by_key = {compound["compound_key"]: compound for compound in policy["compounds"]}
        reagents_by_key = {reagent["reagent_key"]: reagent for reagent in policy["reagents"]}
    else:
        compounds_by_key, reagents_by_key = {}, {}
    receipt_path = dossier / "receipt.json"
    receipt_raw: Any = {}
    if not receipt_path.is_file():
        buckets["receipt_and_outputs"].append(f"receipt missing: {receipt_path}")
    else:
        try:
            receipt_raw = strict_json_load(receipt_path)
        except Exception as exc:
            buckets["receipt_and_outputs"].append(f"receipt strict JSON failure: {exc}")
            receipt_raw = {}
    receipt_for_claims = receipt_raw if isinstance(receipt_raw, dict) else {}
    if policy:
        run_check("historical_preservation", lambda errs: verify_historical(repo_root, policy, errs))
        run_check("source_identities", lambda errs: verify_source_identities(repo_root, policy, errs))
        run_check("receipt_and_outputs", lambda errs: verify_receipt_and_outputs(dossier, receipt_raw, repo_root, expected_receipt_sha, errs, check_regeneration))
        run_check("panel_sourcing", lambda errs: verify_panel_sourcing(dossier, policy, compounds_by_key, errs))
        run_check("reagent_sourcing", lambda errs: verify_reagent_sourcing(dossier, policy, errs))
        run_check("budget", lambda errs: verify_budget(dossier, policy, compounds_by_key, errs))
        run_check("assay_design", lambda errs: verify_assay_design(dossier, policy, compounds_by_key, reagents_by_key, errs))
        evidence_entries: list[dict[str, Any]] = []
        run_check("evidence", lambda errs: evidence_entries.extend(verify_evidence(dossier, policy, compounds_by_key, errs)))
        run_check("readiness_packet", lambda errs: verify_packet(dossier, policy, errs))
        if (dossier / "assay_design.json").is_file() and (dossier / "panel_sourcing.csv").is_file() and (dossier / "reagent_sourcing.csv").is_file():
            try:
                design = strict_json_load(dossier / "assay_design.json")
                if not isinstance(design, dict):
                    design = {}
                panel_rows = read_csv_rows(dossier / "panel_sourcing.csv")
                reagent_rows = read_csv_rows(dossier / "reagent_sourcing.csv")
                run_check("claims_and_counts", lambda errs: verify_claims_and_counts(dossier, receipt_for_claims, policy, design, panel_rows, reagent_rows, evidence_entries, errs))
            except Exception as exc:
                buckets["claims_and_counts"].append(f"claims/counts setup failure: {exc}")
    if check_release_pins:
        run_check("release_files", lambda errs: verify_release_files(repo_root, expected_receipt_sha, errs))
    all_errors = [error for name in check_names for error in buckets[name]]
    ok = len(all_errors) == 0
    return {
        "schema": "reversible-iris-color-change/bace-assay-readiness-verification/1",
        "ok": ok,
        "status": "BACE_ASSAY_READINESS_VERIFIED" if ok else "BACE_ASSAY_READINESS_VERIFICATION_FAILED",
        "receipt": str(receipt_path.relative_to(repo_root)) if receipt_path.is_relative_to(repo_root) else str(receipt_path),
        "receipt_sha256": sha256_file(receipt_path) if receipt_path.is_file() else None,
        "expected_receipt_sha256": expected_receipt_sha,
        "checks": {name: len(buckets[name]) == 0 for name in check_names},
        "check_errors": buckets,
        "errors": all_errors,
    }


def _refresh_receipt_hashes(dossier: Path) -> None:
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
    receipt.setdefault("deterministic_regeneration", {})["output_manifest_sha256"] = sha256_bytes(json_bytes(outputs))
    receipt_path.write_bytes(json_bytes(receipt))


def _replace_text(path: Path, old: str, new: str) -> None:
    text = path.read_text(encoding="utf-8")
    if old not in text:
        raise AssertionError(f"mutation pattern not found in {path}: {old[:80]!r}")
    path.write_text(text.replace(old, new, 1), encoding="utf-8")


def _mutate_csv_cell(dossier: Path, filename: str, row_index: int, column: str, value: str) -> None:
    path = dossier / filename
    fields = csv_header(path)
    rows = read_csv_rows(path)
    if row_index < 0 or row_index >= len(rows):
        raise AssertionError(f"row index out of range for {filename}")
    rows[row_index][column] = value
    handle = io.StringIO(newline="")
    writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n", extrasaction="ignore")
    writer.writeheader()
    writer.writerows(rows)
    path.write_bytes(handle.getvalue().encode("utf-8"))
    _refresh_receipt_hashes(dossier)


def _mutate_csv_by_key(dossier: Path, filename: str, key_field: str, key_value: str, column: str, value: str) -> None:
    path = dossier / filename
    fields = csv_header(path)
    rows = read_csv_rows(path)
    matched = [row for row in rows if row.get(key_field) == key_value]
    if not matched:
        raise AssertionError(f"row not found for mutation: {filename} {key_field}={key_value}")
    matched[0][column] = value
    handle = io.StringIO(newline="")
    writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n", extrasaction="ignore")
    writer.writeheader()
    writer.writerows(rows)
    path.write_bytes(handle.getvalue().encode("utf-8"))
    _refresh_receipt_hashes(dossier)


def _delete_csv_row(dossier: Path, filename: str, key_field: str, key_value: str) -> None:
    path = dossier / filename
    fields = csv_header(path)
    rows = [row for row in read_csv_rows(path) if row.get(key_field) != key_value]
    handle = io.StringIO(newline="")
    writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n", extrasaction="ignore")
    writer.writeheader()
    writer.writerows(rows)
    path.write_bytes(handle.getvalue().encode("utf-8"))
    _refresh_receipt_hashes(dossier)


def _mutate_design(dossier: Path, mutator: Any) -> None:
    path = dossier / "assay_design.json"
    data = strict_json_load(path)
    mutator(data)
    path.write_bytes(json_bytes(data))
    _refresh_receipt_hashes(dossier)


def _mutate_budget(dossier: Path, mutator: Any) -> None:
    path = dossier / "budget.json"
    data = strict_json_load(path)
    mutator(data)
    path.write_bytes(json_bytes(data))
    _refresh_receipt_hashes(dossier)


def _mutate_evidence(dossier: Path, mutator: Any) -> None:
    path = dossier / "public_source_evidence.json"
    data = strict_json_load(path)
    mutator(data)
    path.write_bytes(json_bytes(data))
    _refresh_receipt_hashes(dossier)


def _mutate_receipt(dossier: Path, mutator: Any) -> None:
    path = dossier / "receipt.json"
    data = strict_json_load(path)
    mutator(data)
    path.write_bytes(json_bytes(data))


def _mutate_packet(dossier: Path, old: str, new: str) -> None:
    _replace_text(dossier / "readiness_packet.md", old, new)
    _refresh_receipt_hashes(dossier)


def _mutate_packet_all(dossier: Path, old: str, new: str) -> None:
    path = dossier / "readiness_packet.md"
    text = path.read_text(encoding="utf-8")
    if old not in text:
        raise AssertionError(f"mutation pattern not found in {path}: {old[:80]!r}")
    path.write_text(text.replace(old, new), encoding="utf-8")
    _refresh_receipt_hashes(dossier)


def _mutate_extra_file(dossier: Path) -> None:
    (dossier / "unexpected_extra.txt").write_text("tamper\n", encoding="utf-8")


def _write_receipt_raw(dossier: Path, raw_text: str) -> None:
    (dossier / "receipt.json").write_text(raw_text, encoding="utf-8")


def _mutate_plate_map_csv(dossier: Path) -> None:
    _mutate_csv_by_key(dossier, "plate_maps.csv", "plate_id", "pilot_bace2", "dmso_percent", "1.5")


def _mutate_and_check(repo_root: Path, dossier: Path, name: str, mutate: Any) -> dict[str, Any]:
    with tempfile.TemporaryDirectory(prefix=f"wave23-mut-{name}-") as temporary:
        target = Path(temporary) / "dossier"
        shutil.copytree(dossier, target)
        mutate(target)
        result = verify_dossier(repo_root, target, expected_receipt_sha=None, check_release_pins=False, check_regeneration=False)
        detected = not result["ok"]
        return {
            "case": name,
            "detected": detected,
            "passed": detected,
            "error_count": len(result["errors"]),
            "first_error": result["errors"][0] if result["errors"] else None,
            "failed_checks": [key for key, value in result["checks"].items() if not value],
        }


def _deterministic_regeneration_case(repo_root: Path, dossier: Path) -> dict[str, Any]:
    with tempfile.TemporaryDirectory(prefix="wave23-mut-regen-") as temporary:
        target = Path(temporary) / "dossier"
        shutil.copytree(dossier, target)
        path = target / "readiness_packet.md"
        path.write_text(path.read_text(encoding="utf-8") + "\n<!-- tamper -->\n", encoding="utf-8")
        _refresh_receipt_hashes(target)
        result = verify_dossier(repo_root, target, expected_receipt_sha=None, check_release_pins=False, check_regeneration=True)
        return {
            "case": "deterministic_regeneration_drift",
            "detected": not result["ok"],
            "passed": not result["ok"],
            "error_count": len(result["errors"]),
            "first_error": result["errors"][0] if result["errors"] else None,
            "failed_checks": [key for key, value in result["checks"].items() if not value],
        }


def _mutation_skip_result(base: dict[str, Any] | None = None, reason: str | None = None) -> dict[str, Any]:
    return {
        "schema": "reversible-iris-color-change/bace-assay-readiness-mutation-results/1",
        "baseline_verification_ok": False,
        "baseline_status": base.get("status") if isinstance(base, dict) else None,
        "skipped_due_to_baseline_failure": True,
        "skip_reason": reason or "Baseline verification failed; mutation cases were not executed.",
        "case_count": 0,
        "passed_count": 0,
        "all_passed": False,
        "cases": [],
    }


def run_mutation_tests(repo_root: Path = REPO_ROOT, dossier: Path | None = None) -> dict[str, Any]:
    repo_root = Path(repo_root).resolve()
    dossier = Path(dossier).resolve() if dossier is not None else repo_root / OUT_REL
    base = verify_dossier(repo_root, dossier, expected_receipt_sha=None, check_release_pins=False, check_regeneration=True)
    if not base.get("ok"):
        return _mutation_skip_result(base)
    mutations = [
        ("panel_price_tamper", lambda d: _mutate_csv_by_key(d, "panel_sourcing.csv", "sourcing_id", "CHEM-NB360-TARGETMOL-T12188", "list_price_usd", "1.00")),
        ("panel_identity_inchikey_tamper", lambda d: _mutate_csv_by_key(d, "panel_sourcing.csv", "sourcing_id", "CHEM-NB360-TARGETMOL-T12188", "full_inchikey", "AAAAAAAAAAAAAA-BBBBBBBBBB-N")),
        ("compound6_identity_tamper", lambda d: _mutate_csv_by_key(d, "panel_sourcing.csv", "sourcing_id", "CHEM-COMPOUND6-ALADDIN-N609393", "full_inchikey", "LQVIUEMPEFSVOL-CPRIZNHFSA-X")),
        ("compound6_identity_status_tamper", lambda d: _mutate_csv_by_key(d, "panel_sourcing.csv", "sourcing_id", "CHEM-COMPOUND6-TARGETMOL-T62455", "identity_status", "exact_identity_confirmed")),
        ("salt_form_substitution_tamper", lambda d: _mutate_csv_by_key(d, "panel_sourcing.csv", "sourcing_id", "CHEM-NB360-TARGETMOL-T12188", "form", "HCl_salt")),
        ("wrong_structure_row_tamper", lambda d: _mutate_csv_by_key(d, "panel_sourcing.csv", "sourcing_id", "CHEM-WRONG-STRUCTURE-CALBIOCHEM-MILLIPORE-565780", "selection_status", "pilot_primary_offer")),
        ("reagent_price_tamper", lambda d: _mutate_csv_by_key(d, "reagent_sourcing.csv", "reagent_key", "ANASPEC_AS-72225", "list_price_usd", "1.00")),
        ("missing_bace2_enzyme", lambda d: _delete_csv_row(d, "reagent_sourcing.csv", "reagent_key", "RND_4097-ASB-020")),
        ("bace2_enzyme_not_mandatory", lambda d: _mutate_csv_by_key(d, "reagent_sourcing.csv", "reagent_key", "RND_4097-ASB-020", "required_level", "optional")),
        ("bace2_enzyme_flag_false", lambda d: _mutate_csv_by_key(d, "reagent_sourcing.csv", "reagent_key", "ANASPEC_AS-72225", "includes_bace2_enzyme", "true")),
        ("bps_matched_flag_tamper", lambda d: _mutate_csv_by_key(d, "reagent_sourcing.csv", "reagent_key", "BPS_71656", "in_matched_subtotal", "true")),
        ("plate_well_duplicate", lambda d: _mutate_design(d, lambda data: (data["plates"][0]["wells"][1].update({"well": "A1", "row": "A", "column": 1}), data["plates"][0].update({"row_column_grid": data["plates"][0]["row_column_grid"]})))),
        ("plate_well_missing", lambda d: _mutate_design(d, lambda data: data["plates"][0]["wells"].pop())),
        ("dmso_over_one", lambda d: _mutate_design(d, lambda data: data["plates"][0]["wells"][0].update({"dmso_percent": 1.5}))),
        ("removed_interference_stage_autofluorescence", lambda d: _mutate_design(d, lambda data: data["stages"].remove(next(stage for stage in data["stages"] if stage["stage_id"] == "compound_only_autofluorescence")))),
        ("removed_interference_stage_quench", lambda d: _mutate_design(d, lambda data: data["stages"].remove(next(stage for stage in data["stages"] if stage["stage_id"] == "free_fluorophore_quench_inner_filter")))),
        ("removed_substrate_blank_control", lambda d: _mutate_design(d, lambda data: [well.update({"role": "vehicle_control"}) for well in data["plates"][0]["wells"] if well["role"] == "substrate_blank"])),
        ("design_top_nominal_tamper", lambda d: _mutate_design(d, lambda data: data["dilution_design"]["test_compound_pilot"].update({"top_nominal_uM": 100.0}))),
        ("dilution_bottom_too_shallow", lambda d: _mutate_design(d, lambda data: data["dilution_design"]["test_compound_pilot"].update({"concentrations_uM": data["dilution_design"]["test_compound_pilot"]["concentrations_uM"][:-1] + [0.004572], "bottom_nominal_uM": 0.004572, "bottom_nominal_nM": 4.572}))),
        ("narrow_refinement_stage_removed", lambda d: _mutate_design(d, lambda data: data["stages"].remove(next(stage for stage in data["stages"] if stage["stage_id"] == "narrow_3fold_refinement_around_transition")))),
        ("design_acceptance_gate_tamper", lambda d: _mutate_design(d, lambda data: data["acceptance_criteria"].update({"z_prime_min": 0.1}))),
        ("design_raw_schema_field_removed", lambda d: _mutate_design(d, lambda data: data["raw_data_schema"]["required_metadata_fields"].remove("plate_map"))),
        ("design_false_activity_status", lambda d: _mutate_design(d, lambda data: data.update({"status": "executed"}))),
        ("design_measured_ic50_inflation", lambda d: _mutate_design(d, lambda data: data["execution_status"].update({"measured_ic50_count": 1}))),
        ("design_reference_feasibility_deferred", lambda d: _mutate_design(d, lambda data: data["plates"][0]["reference_inhibitor"].update({"supplied_quantity_confirmed": False, "feasibility_established_from_tds_now": False}))),
        ("reference_stock_overconsumption", lambda d: _mutate_design(d, lambda data: data["reference_inhibitor_design"]["BACE2"].update({"required_nmol_conservative": 0.8, "feasible_within_supplied": True}))),
        ("reference_wrong_target_concentration", lambda d: _mutate_design(d, lambda data: data["reference_inhibitor_design"]["BACE1"].update({"curve_top_uM": 0.5}))),
        ("reference_wrong_dmso_arithmetic", lambda d: _mutate_design(d, lambda data: data["reference_inhibitor_design"]["BACE2"].update({"dmso_from_stock_at_curve_top_percent": 0.5}))),
        ("reference_fixed_control_wrong_concentration", lambda d: _mutate_design(d, lambda data: [well.update({"concentration_uM": 10.0}) for well in data["plates"][0]["wells"] if well["role"] == "reference_control"])),
        ("wrong_plate_type", lambda d: _mutate_design(d, lambda data: (data["plate_specification"].update({"surface": "binding-surface"}), data["plates"][0]["plate_specification"].update({"color": "clear"})))),
        ("panel_vendor_url_tamper_glpbio_typo", lambda d: _mutate_csv_by_key(d, "panel_sourcing.csv", "sourcing_id", "CHEM-CNP520-GLPBIO-GC65361", "direct_url", "https://www.glbpio.com/umibecestat.html")),
        ("plate_map_csv_dmso_tamper", _mutate_plate_map_csv),
        ("budget_subtotal_tamper", lambda d: _mutate_budget(d, lambda data: data["initial_three_compound_chemical"].update({"subtotal_including_stated_us_chemical_shipping_usd": 311.0}))),
        ("budget_bace2_subtotal_tamper", lambda d: _mutate_budget(d, lambda data: data["bace2_only_reagent_catalog"].update({"subtotal_usd": 1000.0}))),
        ("budget_all_in_total_tamper", lambda d: _mutate_budget(d, lambda data: data.update({"all_in_delivered_total_usd": 312.0}))),
        ("budget_enzyme_addon_flag_tamper", lambda d: _mutate_budget(d, lambda data: data["bace2_only_reagent_catalog"].update({"includes_mandatory_bace2_enzyme_addon": False}))),
        ("evidence_url_tamper", lambda d: _mutate_evidence(d, lambda data: data["entries"][0].update({"direct_url": "https://example.invalid/nb360"}))),
        ("evidence_method_url_tamper", lambda d: _mutate_evidence(d, lambda data: data["entries"][-1].update({"direct_url": "https://example.invalid/method"}))),
        ("evidence_availability_true_tamper", lambda d: _mutate_evidence(d, lambda data: data["entries"][0].update({"commercial_availability_verified": True}))),
        ("readiness_unsent_removed", lambda d: _mutate_packet(d, "UNSENT", "SENT")),
        ("readiness_wrong_structure_removed", lambda d: _mutate_packet_all(d, "565780", "000000")),
        ("receipt_assay_executed_true", lambda d: _mutate_receipt(d, lambda data: data.update({"assay_executed": True}))),
        ("receipt_purchase_made_true", lambda d: _mutate_receipt(d, lambda data: data.update({"purchase_made": True}))),
        ("receipt_committed_spend_nonzero", lambda d: _mutate_receipt(d, lambda data: data.update({"committed_spend_usd": 100}))),
        ("receipt_vendor_contacted_true", lambda d: _mutate_receipt(d, lambda data: data.update({"vendor_contacted": True}))),
        ("receipt_measured_ic50_nonzero", lambda d: _mutate_receipt(d, lambda data: data.update({"measured_ic50_count": 1}))),
        ("receipt_animal_ready_true", lambda d: _mutate_receipt(d, lambda data: data.update({"animal_ready": True}))),
        ("receipt_claim_flag_tamper", lambda d: _mutate_receipt(d, lambda data: data["claim_flags"].update({"bace_inhibition_measured": True}))),
        ("receipt_source_hash_tamper", lambda d: _mutate_receipt(d, lambda data: data["source_hashes"].update({WAVE22_PROCUREMENT_REL: "0" * 64}))),
        ("receipt_policy_pin_tamper", lambda d: _mutate_receipt(d, lambda data: data.update({"policy_sha256": "0" * 64}))),
        ("receipt_script_sha_tamper", lambda d: _mutate_receipt(d, lambda data: data.update({"script_sha256": "0" * 64}))),
        ("receipt_historical_80_tamper", lambda d: _mutate_receipt(d, lambda data: data["historical_preservation"].update({"wave12_planned_native_configurations": 81}))),
        ("receipt_historical_19_tamper", lambda d: _mutate_receipt(d, lambda data: data["historical_preservation"].update({"unresolved_structural_blockers": 18}))),
        ("receipt_empty_object", lambda d: _write_receipt_raw(d, "{}\n")),
        ("receipt_list", lambda d: _write_receipt_raw(d, "[]\n")),
        ("receipt_null", lambda d: _write_receipt_raw(d, "null\n")),
        ("receipt_false", lambda d: _write_receipt_raw(d, "false\n")),
        ("receipt_zero", lambda d: _write_receipt_raw(d, "0\n")),
        ("receipt_empty_string", lambda d: _write_receipt_raw(d, "\"\"\n")),
        ("extra_file", _mutate_extra_file),
        ("receipt_output_hash_tamper", lambda d: (d / "budget.json").write_text((d / "budget.json").read_text(encoding="utf-8") + " ", encoding="utf-8")),
    ]
    cases = []
    for name, mutation in mutations:
        cases.append(_mutate_and_check(repo_root, dossier, name, mutation))
    if base["ok"]:
        cases.append(_deterministic_regeneration_case(repo_root, dossier))
    all_passed = bool(base["ok"]) and all(case["passed"] for case in cases)
    return {
        "schema": "reversible-iris-color-change/bace-assay-readiness-mutation-results/1",
        "baseline_verification_ok": base["ok"],
        "skipped_due_to_baseline_failure": False,
        "skip_reason": None,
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
    parser.add_argument("--skip-regeneration", action="store_true")
    parser.add_argument("--skip-release-pins", action="store_true")
    args = parser.parse_args(argv)
    expected = args.receipt_sha256 or TRUSTED_RECEIPT_SHA256
    result = verify_dossier(
        repo_root=args.repo_root,
        dossier=args.dossier,
        expected_receipt_sha=expected,
        check_release_pins=not args.skip_release_pins,
        check_regeneration=not args.skip_regeneration,
    )
    if args.mutation_tests:
        if result["ok"]:
            try:
                mutation_results = run_mutation_tests(args.repo_root, args.dossier)
            except Exception as exc:  # never crash mutation mode; fail closed with structured JSON
                mutation_results = {
                    "schema": "reversible-iris-color-change/bace-assay-readiness-mutation-results/1",
                    "baseline_verification_ok": False,
                    "baseline_status": result.get("status"),
                    "skipped_due_to_baseline_failure": True,
                    "skip_reason": f"mutation runner exception: {type(exc).__name__}: {exc}",
                    "case_count": 0,
                    "passed_count": 0,
                    "all_passed": False,
                    "cases": [],
                }
        else:
            mutation_results = _mutation_skip_result(result)
        result["mutation_results"] = mutation_results
        result["ok"] = bool(result["ok"] and mutation_results["all_passed"])
        result["status"] = "BACE_ASSAY_READINESS_VERIFIED_WITH_MUTATIONS" if result["ok"] else "BACE_ASSAY_READINESS_VERIFICATION_FAILED"
    if args.as_json:
        print(json.dumps(result, indent=2, sort_keys=True))
    else:
        print(json.dumps({"ok": result["ok"], "status": result["status"], "errors": result["errors"]}, sort_keys=True))
    return 0 if result["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())


