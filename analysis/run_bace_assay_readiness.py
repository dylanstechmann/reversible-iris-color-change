#!/usr/bin/env python3
"""Wave 23 BACE assay-readiness design: deterministic, standard-library-only lane.

This generator reads the pinned Wave 22 procurement identities and public
source observations in the policy, then writes a well-level 96-well assay
design, sourcing tables, budget gates, public-source evidence, readiness
packet with UNSENT RFQ templates, plate maps and a cryptographic receipt.

No quotes are sent, no vendors are contacted, no purchases are made, and no
wet-lab or animal work is executed.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
from decimal import Decimal
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
POLICY_REL = "analysis/bace-assay-readiness-policy.json"
OUT_REL = "analysis/bace-assay-readiness-run-2026-12-22"
DATE = "2026-12-22"
WAVE = 23
BRANCH = "wave23-assay-readiness-2026-12-22"
BASE_COMMIT = "cbd23bdad2945d3cec174152ffbf36edc1176e0a"
STATUS = "BACE_ASSAY_READINESS_DESIGNED_NOT_EXECUTED"
WAVE22_PROCUREMENT_REL = "analysis/bace-compound-triage-run-2026-12-22/procurement_candidates.csv"
WAVE22_RECEIPT_REL = "analysis/bace-compound-triage-run-2026-12-22/receipt.json"
WAVE22_POLICY_REL = "analysis/bace-compound-triage-policy.json"
BLOCKERS_REL = "analysis/bace-template-feasibility-run-2026-12-16/blockers.json"
WAVE22_RECEIPT_SHA256 = "065ad64d6c6979c5bece21afee1c0758b3d77140f30ee631a7dd8cddda828a76"

EXPECTED_CAS = {
    "NB360": "1262857-73-7",
    "CNP520": "1387560-01-1",
    "verubecestat": "1286770-55-5",
    "compound6": "2760674-85-7",
}
EXPECTED_COMPOUND6 = {
    "full_inchikey": "LQVIUEMPEFSVOL-CPRIZNHFSA-N",
    "pubchem_cid": "162366968",
    "pdb_ligand": "0QQ",
    "molecular_weight": 434.468,
}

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


def dec(value: Any) -> Decimal:
    return Decimal(str(value))


def money_value(value: Any) -> float | None:
    if value is None or value == "":
        return None
    return float(dec(value).quantize(Decimal("0.01")))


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


def csv_bytes(fields: list[str], rows: list[dict[str, Any]]) -> bytes:
    handle = io.StringIO(newline="")
    writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n", extrasaction="ignore")
    writer.writeheader()
    for row in rows:
        writer.writerow({field: scalar_text(row.get(field)) for field in fields})
    return handle.getvalue().encode("utf-8")


def load_and_validate_sources(repo_root: Path) -> dict[str, Any]:
    policy_path = repo_root / POLICY_REL
    policy = strict_json_load(policy_path)
    for rel, expected in sorted(policy["source_pins"].items()):
        target = repo_root / rel
        if not target.is_file():
            raise ValueError(f"pinned source missing: {rel}")
        actual = sha256_file(target)
        if actual != expected:
            raise ValueError(f"pinned source SHA-256 mismatch for {rel}: expected {expected}, got {actual}")
    wave22_receipt = strict_json_load(repo_root / WAVE22_RECEIPT_REL)
    if sha256_file(repo_root / WAVE22_RECEIPT_REL) != WAVE22_RECEIPT_SHA256:
        raise ValueError("Wave22 receipt SHA-256 drift")
    if wave22_receipt.get("status") != "BACE_COMPOUND_TRIAGE_DIAGNOSTIC_AFTER_FAILED_PROXY_CONTROL":
        raise ValueError("Wave22 receipt status drift")
    if wave22_receipt.get("counts", {}).get("unique_valid_structures") != 93:
        raise ValueError("Wave22 unique_valid_structures drift")
    if wave22_receipt.get("historical_wave12", {}).get("planned_native_configurations") != 80:
        raise ValueError("Wave12 planned count drift")
    if wave22_receipt.get("historical_wave12", {}).get("actual_native_runs") != 0:
        raise ValueError("Wave12 actual count drift")
    if wave22_receipt.get("candidate_promotion_allowed") is not False:
        raise ValueError("Wave22 candidate promotion flag drift")

    rows = read_csv_rows(repo_root / WAVE22_PROCUREMENT_REL)
    by_name = {row["source_name"]: row for row in rows}
    compounds_by_key = {compound["compound_key"]: compound for compound in policy["compounds"]}
    for key, compound in compounds_by_key.items():
        row = by_name.get(compound["wave22_source_name"])
        if row is None:
            raise ValueError(f"compound missing from Wave22 procurement table: {key}")
        checks = {
            "registry_id": compound["wave22_registry_id"],
            "full_inchikey": compound["full_inchikey"],
            "canonical_isomeric_smiles": compound["canonical_isomeric_smiles"],
        }
        for field, expected in checks.items():
            if row.get(field) != expected:
                raise ValueError(f"Wave22 identity drift for {key} field {field}: expected {expected!r}, got {row.get(field)!r}")
        if abs(float(row["mw"]) - float(compound["molecular_weight"])) > 1e-6:
            raise ValueError(f"Wave22 molecular_weight drift for {key}")
        if compound["cas"] != EXPECTED_CAS[key]:
            raise ValueError(f"CAS pin drift for {key}")
    c6 = compounds_by_key["compound6"]
    for field, expected in EXPECTED_COMPOUND6.items():
        if c6.get(field) != expected:
            raise ValueError(f"compound6 exact identity pin drift for {field}")

    blockers = strict_json_load(repo_root / BLOCKERS_REL)
    if blockers.get("wave13_independent_structural_blocker_count") != 19:
        raise ValueError("19-blocker count drift")
    if blockers.get("all_19_blockers_independently_unresolved") is not True:
        raise ValueError("19-blocker unresolved flag drift")
    return policy


def test_compound_series(policy: dict[str, Any]) -> list[float]:
    cfg = policy["dilution"]["test_compound_pilot"]
    top = float(cfg["top_nominal_uM"])
    fold = float(cfg["fold"])
    points = int(cfg["points"])
    series = [round(top / (fold ** index), 6) for index in range(points)]
    if abs(series[-1] - float(cfg["bottom_nominal_uM"])) > 1e-9:
        raise ValueError("test-compound pilot dilution bottom drift")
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
    if abs(supplied_calc - float(conf["reference_supplied_nmol"])) > 1e-9:
        raise ValueError(f"{target} reference supplied nmol arithmetic drift")
    if required_nmol > float(conf["reference_required_nmol_bound"]) + 1e-9:
        raise ValueError(f"{target} reference required nmol exceeds conservative bound")
    if required_nmol > supplied_calc + 1e-9:
        raise ValueError(f"{target} reference required nmol exceeds supplied amount")
    if abs(float(conf["reference_tds_control_uM"]) - float(conf["reference_curve_top_uM"])) > 1e-9:
        raise ValueError(f"{target} reference curve top differs from TDS control concentration")
    if abs(float(conf["reference_tds_control_uM"]) - float(conf["reference_fixed_control_uM"])) > 1e-9:
        raise ValueError(f"{target} fixed reference control differs from TDS control concentration")
    final_dmso = float(policy["dilution"]["final_dmso_percent"])
    stock_uM = float(conf["reference_stock_concentration_uM"])
    dmso_top = float(conf["reference_curve_top_uM"]) / stock_uM * 100.0
    dmso_fixed = float(conf["reference_fixed_control_uM"]) / stock_uM * 100.0
    if abs(dmso_top - float(conf["reference_dmso_from_stock_at_top_percent"])) > 1e-9:
        raise ValueError(f"{target} reference DMSO at curve top arithmetic drift")
    if abs(dmso_fixed - float(conf["reference_dmso_from_stock_at_fixed_control_percent"])) > 1e-9:
        raise ValueError(f"{target} reference DMSO at fixed control arithmetic drift")
    if dmso_top > final_dmso + 1e-9 or dmso_fixed > final_dmso + 1e-9:
        raise ValueError(f"{target} reference stock DMSO exceeds final constant DMSO limit")
    topup = final_dmso - dmso_top
    if abs(topup - float(conf["reference_dmso_topup_to_constant_final_percent"])) > 1e-9:
        raise ValueError(f"{target} reference DMSO top-up arithmetic drift")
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


def build_plate(
    plate_id: str,
    stage: str,
    target: str,
    curves: list[dict[str, Any]],
    policy: dict[str, Any],
    compounds_by_key: dict[str, dict[str, Any]],
    reagents_by_key: dict[str, dict[str, Any]],
) -> dict[str, Any]:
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
                    compound_name = target_conf["reference_inhibitor"]
                    reference = True
                else:
                    compound_name = compounds_by_key[curve["compound_key"]]["display_name"]
                    reference = False
                well = {
                    "well": f"{row}{column}",
                    "row": row,
                    "column": column,
                    "role": curve["role"],
                    "curve_id": curve["curve_id"],
                    "compound_key": curve["compound_key"],
                    "compound_name": compound_name,
                    "concentration_uM": curve_series[row_idx],
                    "concentration_point_index": row_idx + 1,
                    "replicate": replicate,
                    "dmso_percent": dmso,
                    "enzyme_present": True,
                    "substrate_present": True,
                    "reference_inhibitor": reference,
                    "status": "designed_not_executed",
                }
            else:
                role = next(key for key, col in layout["control_columns"].items() if int(col) == column)
                base = {
                    "well": f"{row}{column}",
                    "row": row,
                    "column": column,
                    "role": role,
                    "curve_id": "",
                    "dmso_percent": dmso,
                    "status": "designed_not_executed",
                }
                if role == "vehicle_control":
                    base.update({
                        "compound_key": "vehicle",
                        "compound_name": "DMSO vehicle",
                        "concentration_uM": None,
                        "concentration_point_index": None,
                        "replicate": row_idx + 1,
                        "enzyme_present": True,
                        "substrate_present": True,
                        "reference_inhibitor": False,
                    })
                elif role == "no_enzyme_control":
                    base.update({
                        "compound_key": "none",
                        "compound_name": "no enzyme control",
                        "concentration_uM": None,
                        "concentration_point_index": None,
                        "replicate": row_idx + 1,
                        "enzyme_present": False,
                        "substrate_present": True,
                        "reference_inhibitor": False,
                    })
                elif role == "substrate_blank":
                    base.update({
                        "compound_key": "none",
                        "compound_name": "substrate blank",
                        "concentration_uM": None,
                        "concentration_point_index": None,
                        "replicate": row_idx + 1,
                        "enzyme_present": False,
                        "substrate_present": False,
                        "reference_inhibitor": False,
                    })
                elif role == "reference_control":
                    base.update({
                        "compound_key": "kit_reference_inhibitor",
                        "compound_name": target_conf["reference_inhibitor"],
                        "concentration_uM": float(target_conf["reference_fixed_control_uM"]),
                        "concentration_point_index": None,
                        "replicate": row_idx + 1,
                        "enzyme_present": True,
                        "substrate_present": True,
                        "reference_inhibitor": True,
                    })
                else:
                    raise ValueError(f"unknown control role: {role}")
                well = base
            well_map[(row, column)] = well

    wells = [well_map[(row, column)] for row in rows for column in columns]
    grid: dict[str, list[str]] = {}
    for row in rows:
        labels: list[str] = []
        for column in columns:
            well = well_map[(row, column)]
            role = well["role"]
            if role == "compound_curve":
                labels.append(f"{well['compound_key']}_p{well['concentration_point_index']}_r{well['replicate']}")
            elif role == "kit_reference_curve":
                labels.append(f"kitref_p{well['concentration_point_index']}_r{well['replicate']}")
            else:
                labels.append(role)
        grid[row] = labels

    role_counts: dict[str, int] = {}
    for well in wells:
        role_counts[well["role"]] = role_counts.get(well["role"], 0) + 1
    role_counts = dict(sorted(role_counts.items()))
    if len(wells) != 96 or len({well["well"] for well in wells}) != 96:
        raise ValueError(f"plate {plate_id} does not contain 96 unique wells")
    if any(float(well["dmso_percent"]) > float(policy["dilution"]["max_final_dmso_percent"]) for well in wells):
        raise ValueError(f"plate {plate_id} DMSO exceeds maximum")

    kit = reagents_by_key[target_conf["kit_reagent_key"]]
    enzyme_key = target_conf.get("enzyme_reagent_key")
    if target == "BACE2":
        if not enzyme_key or not target_conf["enzyme_mandatory_addon"]:
            raise ValueError("BACE2 plate requires mandatory R&D enzyme add-on")
        enzyme_reagent = reagents_by_key[enzyme_key]
        enzyme_source = {
            "source_type": "separate_mandatory_addon",
            "reagent_key": enzyme_key,
            "vendor": enzyme_reagent["vendor"],
            "catalog_number": enzyme_reagent["catalog_number"],
            "mandatory_addon": True,
            "proposed_loading_ng_per_well": target_conf["proposed_enzyme_loading_ng_per_well"],
            "loading_basis": target_conf["enzyme_loading_basis"],
            "status": "proposed_not_validated",
        }
    else:
        enzyme_source = {
            "source_type": "included_in_kit",
            "reagent_key": None,
            "vendor": kit["vendor"],
            "catalog_number": kit["catalog_number"],
            "mandatory_addon": False,
            "proposed_loading_ng_per_well": None,
            "loading_basis": target_conf["enzyme_loading_basis"],
            "status": "included_pending_kit_instruction_linearity_check",
        }

    return {
        "plate_id": plate_id,
        "stage": stage,
        "target": target,
        "design_status": "designed_not_executed",
        "plate_format": "96-well",
        "plate_specification": {
            **layout["plate_specification"],
            "plate_type": layout["plate_specification"]["description"],
            "required_for_anaspec_assay": True,
            "not_supplied_by_anaspec": True,
        },
        "rows": rows,
        "columns": columns,
        "assay_kit": {
            "reagent_key": kit["reagent_key"],
            "vendor": kit["vendor"],
            "catalog_number": kit["catalog_number"],
            "description": kit["description"],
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
        "readout": {
            "excitation_nm": target_conf["excitation_nm"],
            "emission_nm": target_conf["emission_nm"],
            "dmso_max_percent": target_conf["dmso_max_percent"],
        },
        "dmso": {
            "final_dmso_percent": dmso,
            "constant_across_all_wells": True,
            "max_final_dmso_percent": float(policy["dilution"]["max_final_dmso_percent"]),
            "reference_dmso_from_stock_percent": ref_feas["dmso_from_stock_at_curve_top_percent"],
            "reference_dmso_topup_percent": ref_feas["dmso_topup_percent"],
            "reference_dmso_check_passed": ref_feas["dmso_check_passed"],
        },
        "top_nominal_uM": float(policy["dilution"]["test_compound_pilot"]["top_nominal_uM"]),
        "top_nominal_gate": policy["dilution"]["test_compound_pilot"]["top_nominal_gate"],
        "nominal_well_volume_uL": float(layout["conservative_max_well_volume_uL"]),
        "nominal_well_volume_note": layout["nominal_well_volume_note"],
        "curves": [
            {
                "curve_id": curve["curve_id"],
                "role": curve["role"],
                "dilution_kind": curve.get("dilution_kind", "test_compound_broad_5fold"),
                "compound_key": curve["compound_key"],
                "compound_name": (
                    target_conf["reference_inhibitor"]
                    if curve["role"] == "kit_reference_curve"
                    else compounds_by_key[curve["compound_key"]]["display_name"]
                ),
                "columns": list(curve["columns"]),
                "concentrations_uM": (
                    target_reference_series
                    if curve.get("dilution_kind") == "reference_target_3fold"
                    else test_series
                ),
                "replicate_columns": {"duplicate_1": curve["columns"][0], "duplicate_2": curve["columns"][1]},
                "well_count": 16,
                "reference_feasibility_status": ref_feas["status"] if curve["role"] == "kit_reference_curve" else "",
            }
            for curve in curves
        ],
        "role_counts": role_counts,
        "layout_notes": "Rows A-H are the 8-point 5-fold broad-range test-compound series for compound curves (10 uM -> 0.128 nM), or the target-specific 8-point 3-fold reference series in pilot columns 7-8 (BACE2 top 0.5 uM; BACE1 top 0.25 uM); paired columns are duplicate wells. Columns 1-8 are curves and columns 9-12 are controls (8 wells each). Fixed reference control is target-specific (0.5 uM BACE2 / 0.25 uM BACE1).",
        "row_column_grid": grid,
        "row_column_grid_key": "cell label = compound_or_kitref_pointindex_replicate; control columns show role",
        "wells": wells,
    }


def build_assay_design(
    policy: dict[str, Any],
    compounds_by_key: dict[str, dict[str, Any]],
    reagents_by_key: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    test_series = test_compound_series(policy)
    layout = policy["plate_layout"]
    reference_design = {
        target: reference_feasibility(policy, target)
        for target in ("BACE2", "BACE1")
    }
    pilot_targets = ["BACE2", "BACE1"]
    expansion_targets = ["BACE2", "BACE1"]
    plates = []
    for target in pilot_targets:
        plates.append(build_plate(
            f"pilot_{target.lower()}", "pilot", target, layout["pilot_curves"],
            policy, compounds_by_key, reagents_by_key,
        ))
    for target in expansion_targets:
        plates.append(build_plate(
            f"compound6_expansion_{target.lower()}", "compound6_expansion", target, layout["expansion_curves"],
            policy, compounds_by_key, reagents_by_key,
        ))
    total_wells = sum(len(plate["wells"]) for plate in plates)
    stages = []
    for stage in policy["stages"]:
        stage_copy = dict(stage)
        stage_copy["status"] = "designed_not_executed"
        stages.append(stage_copy)
    return {
        "schema": "reversible-iris-color-change/bace-assay-readiness-assay-design/1",
        "wave": WAVE,
        "date": DATE,
        "status": "designed_not_executed",
        "execution_status": {
            "activity_status": "designed_not_executed",
            "assay_executed": False,
            "measured_ic50_count": 0,
            "selectivity_claimed": False,
            "efficacy_claimed": False,
            "animal_dose_claimed": False,
            "animal_ready": False,
            "candidate_promotion_allowed": False,
        },
        "pilot": {
            "compounds": ["NB360", "CNP520", "verubecestat"],
            "targets": ["BACE2", "BACE1"],
            "plate_ids": ["pilot_bace2", "pilot_bace1"],
            "design": "3 test-compound broad 5-fold curves + target-specific kit-reference 3-fold curve (64 wells) + 32 control wells per plate",
            "budget_scope": "initial three-compound chemical subtotal plus BACE2-only or matched BACE1+BACE2 reagent catalog subtotal; see budget.json",
        },
        "compound6_expansion": {
            "gated": True,
            "compounds": ["NB360", "CNP520", "verubecestat", "compound6"],
            "targets": ["BACE2", "BACE1"],
            "plate_ids": ["compound6_expansion_bace2", "compound6_expansion_bace1"],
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
            "plates_designed": len(plates),
            "pilot_plates": 2,
            "compound6_expansion_plates": 2,
            "wells_per_plate": 96,
            "total_designed_wells": total_wells,
            "curve_wells_per_plate_pilot": 64,
            "curve_wells_per_plate_expansion": 64,
            "control_wells_per_plate": 32,
            "dilution_points": int(policy["dilution"]["test_compound_pilot"]["points"]),
            "pilot_dilution_fold": float(policy["dilution"]["test_compound_pilot"]["fold"]),
            "narrow_refinement_fold": float(policy["dilution"]["narrow_refinement"]["fold"]),
            "replicate_wells": int(policy["dilution"]["replicates"]),
            "stages_required": len([stage for stage in stages if stage["required"]]),
        },
    }


def build_panel_rows(policy: dict[str, Any], compounds_by_key: dict[str, dict[str, Any]]) -> list[dict[str, str]]:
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


def build_reagent_rows(policy: dict[str, Any]) -> list[dict[str, str]]:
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


def _line_items_for_group(
    offers: list[dict[str, Any]],
    compounds_by_key: dict[str, dict[str, Any]],
) -> tuple[list[dict[str, Any]], Decimal]:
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


def build_budget(policy: dict[str, Any], compounds_by_key: dict[str, dict[str, Any]]) -> dict[str, Any]:
    offers = policy["vendor_offers"]
    reagents = policy["reagents"]
    initial_offers = [offer for offer in offers if offer["selection_status"] == "pilot_primary_offer"]
    fallback_offers = [offer for offer in offers if offer["selection_status"] == "pilot_fallback_offer"]
    initial_items, initial_total = _line_items_for_group(initial_offers, compounds_by_key)
    fallback_items, fallback_total = _line_items_for_group(fallback_offers, compounds_by_key)

    bace2_reagents = [reagent for reagent in reagents if reagent["in_bace2_only_subtotal"]]
    matched_reagents = [reagent for reagent in reagents if reagent["in_matched_subtotal"]]
    bace2_items = []
    bace2_total = Decimal("0")
    for reagent in bace2_reagents:
        amount = dec(reagent["list_price_usd"]).quantize(Decimal("0.01"))
        bace2_total += amount
        bace2_items.append({
            "reagent_key": reagent["reagent_key"],
            "vendor": reagent["vendor"],
            "catalog_number": reagent["catalog_number"],
            "description": reagent["description"],
            "pack_size": reagent["pack_size"],
            "amount_usd": float(amount),
        })
    matched_items = []
    matched_total = Decimal("0")
    for reagent in matched_reagents:
        amount = dec(reagent["list_price_usd"]).quantize(Decimal("0.01"))
        matched_total += amount
        matched_items.append({
            "reagent_key": reagent["reagent_key"],
            "vendor": reagent["vendor"],
            "catalog_number": reagent["catalog_number"],
            "description": reagent["description"],
            "pack_size": reagent["pack_size"],
            "amount_usd": float(amount),
        })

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
    cro = [
        {
            "reagent_key": reagent["reagent_key"],
            "vendor": reagent["vendor"],
            "description": reagent["description"],
            "list_price_usd": reagent["list_price_usd"],
            "price_status": reagent["price_status"],
            "direct_url": reagent["direct_url"],
        }
        for reagent in reagents if reagent["budget_bucket"] == "cro_quote_only"
    ]
    expected = policy["budget"]["expected_subtotals_usd"]
    computed = {
        "initial_three_compound_chemical_including_stated_us_chemical_shipping": float(initial_total.quantize(Decimal("0.01"))),
        "bace2_only_reagent_catalog": float(bace2_total.quantize(Decimal("0.01"))),
        "matched_bace1_bace2_reagent_catalog": float(matched_total.quantize(Decimal("0.01"))),
        "adooq_fallback_chemical_including_stated_us_shipping": float(fallback_total.quantize(Decimal("0.01"))),
        "compound6_minimum_observed_exact_list_price": float(dec(min_offer["list_price_usd"]).quantize(Decimal("0.01"))),
    }
    for key, expected_value in expected.items():
        if abs(computed[key] - float(expected_value)) > 1e-9:
            raise ValueError(f"budget gate drift for {key}: expected {expected_value}, computed {computed[key]}")
    if computed["initial_three_compound_chemical_including_stated_us_chemical_shipping"] != 312.0:
        raise ValueError("initial chemical subtotal must be 312.00")
    if computed["bace2_only_reagent_catalog"] != 1138.0:
        raise ValueError("BACE2-only reagent subtotal must be 1138.00")
    if computed["matched_bace1_bace2_reagent_catalog"] != 1750.0:
        raise ValueError("matched reagent subtotal must be 1750.00")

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
            "subtotal_including_stated_us_chemical_shipping_usd": computed["initial_three_compound_chemical_including_stated_us_chemical_shipping"],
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
            "subtotal_if_all_three_fallbacks_including_stated_us_shipping_usd": computed["adooq_fallback_chemical_including_stated_us_shipping"],
            "numeric_purity_shown": False,
            "coa_required_before_substitution": True,
            "included_in_initial_chemical_subtotal": False,
        },
        "bace2_only_reagent_catalog": {
            "items": bace2_items,
            "subtotal_usd": computed["bace2_only_reagent_catalog"],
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
            "subtotal_usd": computed["matched_bace1_bace2_reagent_catalog"],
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
            "minimum_observed_exact_list_price_usd": computed["compound6_minimum_observed_exact_list_price"],
            "minimum_observed_offer": {
                "vendor": min_offer["vendor"],
                "catalog_number": min_offer["catalog_number"],
                "pack_size": min_offer["pack_size"],
                "list_price_usd": min_offer["list_price_usd"],
                "purity_as_listed": min_offer["purity_as_listed"],
                "shipping_scope": min_offer["shipping_scope"],
                "availability_lead_shipping_status": "unresolved",
                "direct_url": min_offer["direct_url"],
            },
            "offers": [
                {
                    "vendor": offer["vendor"],
                    "catalog_number": offer["catalog_number"],
                    "pack_size": offer["pack_size"],
                    "list_price_usd": offer["list_price_usd"],
                    "price_status": offer["price_status"],
                    "purity_as_listed": offer["purity_as_listed"],
                    "identity_status": offer["identity_status"],
                    "lead_time": offer["lead_time"],
                    "shipping_scope": offer["shipping_scope"],
                    "direct_url": offer["direct_url"],
                }
                for offer in compound6_offers
            ],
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
            "reagent_key": bps_alt["reagent_key"],
            "vendor": bps_alt["vendor"],
            "catalog_number": bps_alt["catalog_number"],
            "list_price_usd": bps_alt["list_price_usd"],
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


def build_evidence(policy: dict[str, Any], compounds_by_key: dict[str, dict[str, Any]]) -> dict[str, Any]:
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
                "pack_size": offer["pack_size"],
                "list_price_usd": offer["list_price_usd"],
                "price_status": offer["price_status"],
                "purity_as_listed": offer["purity_as_listed"],
                "shipping_usd": offer["shipping_usd"],
                "shipping_scope": offer["shipping_scope"],
                "shipping_note": offer["shipping_note"],
                "tax_duty_note": offer["tax_duty_note"],
                "purchaser_restriction": offer["purchaser_restriction"],
                "formal_quote_required": offer["formal_quote_required"],
                "coa_required": offer["coa_required"],
                "identity_status": offer["identity_status"],
                "lead_time": offer["lead_time"],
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
                "description": reagent["description"],
                "pack_size": reagent["pack_size"],
                "list_price_usd": reagent["list_price_usd"],
                "price_status": reagent["price_status"],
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


def build_plate_map_rows(design: dict[str, Any]) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for plate in design["plates"]:
        for well in plate["wells"]:
            row: dict[str, Any] = {
                "plate_id": plate["plate_id"],
                "stage": plate["stage"],
                "target": plate["target"],
                "well": well["well"],
                "row": well["row"],
                "column": well["column"],
                "role": well["role"],
                "compound_key": well["compound_key"],
                "compound_name": well["compound_name"],
                "concentration_uM": "" if well["concentration_uM"] is None else scalar_text(well["concentration_uM"]),
                "concentration_point_index": scalar_text(well["concentration_point_index"]),
                "replicate": scalar_text(well["replicate"]),
                "dmso_percent": scalar_text(well["dmso_percent"]),
                "enzyme_present": scalar_text(well["enzyme_present"]),
                "substrate_present": scalar_text(well["substrate_present"]),
                "reference_inhibitor": scalar_text(well["reference_inhibitor"]),
                "status": well["status"],
            }
            rows.append({field: scalar_text(row.get(field)) for field in PLATE_MAP_FIELDS})
    return rows


def build_readiness_packet(
    policy: dict[str, Any],
    design: dict[str, Any],
    budget: dict[str, Any],
    evidence: dict[str, Any],
    compounds_by_key: dict[str, dict[str, Any]],
) -> str:
    initial = budget["initial_three_compound_chemical"]
    bace2 = budget["bace2_only_reagent_catalog"]
    matched = budget["matched_bace1_bace2_reagent_catalog"]
    c6 = budget["compound6_expansion"]
    fallback = budget["fallback_three_compound_chemical"]
    alt = budget["non_matched_readout_alternative"]
    test_series = design["dilution_design"]["test_compound_pilot"]["concentrations_uM"]
    narrow = design["dilution_design"]["narrow_refinement"]
    ref_design = design["reference_inhibitor_design"]
    plate_spec = design["plate_specification"]
    lines: list[str] = []
    lines.append("# Wave 23 BACE assay readiness packet — 2026-12-22")
    lines.append("")
    lines.append("**Status: `designed_not_executed`.** Additive AI-assisted design dossier for a budget-first " +
                 "BACE2/BACE1 fluorimetric pilot. No quotes have been sent, no vendor has been contacted, no " +
                 "purchase has been made, no assay has been run, and no animal work has been performed.")
    lines.append("")
    lines.append("## Claim boundary and hard flags")
    lines.append("")
    lines.append("| Field | Value |")
    lines.append("|---|---|")
    for key in [
        "quotes_sent", "vendor_contacted", "purchase_made", "committed_spend_usd",
        "assay_executed", "measured_ic50_count", "animal_work", "animal_ready",
        "candidate_promotion_allowed", "commercial_availability_verified", "activity_status",
    ]:
        value = {
            "quotes_sent": 0,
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
        }[key]
        lines.append(f"| `{key}` | `{str(value).lower() if isinstance(value, bool) else value}` |")
    lines.append("")
    lines.append("- Public listings are **observed list prices, not quotes or verified purchasing availability**.")
    lines.append("- **No selectivity, efficacy, pigmentation, clinical, human-use or animal-dose claim** is made.")
    lines.append("- **Never silently substitute salt forms.** Any salt/free-base change needs owner-approved quote and COA review.")
    lines.append("- Historical preservation: Wave 12 remains **80 planned / 0 actual native configurations**; **19 unresolved structural blockers** remain unresolved; Wave 22 receipt SHA-256 `065ad64d6c6979c5bece21afee1c0758b3d77140f30ee631a7dd8cddda828a76` is unchanged.")
    lines.append("")
    lines.append("## Budget gates (separate subtotals — not an all-in delivered total)")
    lines.append("")
    lines.append("| Bucket | Amount (USD) | Scope |")
    lines.append("|---|---:|---|")
    lines.append(f"| Initial 3-compound chemical (incl. stated US chemical shipping) | {initial['subtotal_including_stated_us_chemical_shipping_usd']:.2f} | NB-360 + CNP520 + verubecestat; excludes tax/duty and compound6 |")
    lines.append(f"| BACE2-only reagent catalog | {bace2['subtotal_usd']:.2f} | AS-72225 kit + mandatory R&D 4097-ASB-020 enzyme; excludes reagent shipping/tax/plates |")
    lines.append(f"| Matched BACE1+BACE2 reagent catalog | {matched['subtotal_usd']:.2f} | adds AS-71144 BACE1 kit; excludes reagent shipping/tax/plates |")
    lines.append(f"| AdooQ fallback (if TargetMol institutional ordering blocked) | {fallback['subtotal_if_all_three_fallbacks_including_stated_us_shipping_usd']:.2f} | 3 compounds + $35 shared US shipping; purity not shown; COA required; not in initial subtotal |")
    lines.append(f"| Compound6 gated expansion minimum observed exact-list price | {c6['minimum_observed_exact_list_price_usd']:.2f} | Aladdin N609393 5 mg; availability/purity/shipping unresolved; not in initial subtotal |")
    lines.append("")
    lines.append(f"- **All-in delivered total: not computed (`null`).** {budget['separate_subtotal_only_warning']}")
    lines.append("- Excluded/unknown: " + "; ".join(budget["excluded_and_unknown"]) + ".")
    lines.append(f"- Lower-cost alternative not in matched subtotal: BPS 71656 BACE1 kit ${alt['list_price_usd']:.2f}/96 reactions, Ex/Em {alt['readout_excitation_nm']}/{alt['readout_emission_nm']} (non-matched readout).")
    lines.append("- CRO options are quote-only: Reaction Biology public BACE1 IC50 service/custom BACE2 inquiry; BPS protease screening. No public BACE2 CRO price/standard service found; keep unknown.")
    lines.append("")
    lines.append("## Compound sourcing (observed 2026-12-22; USD; listings are not quotes)")
    lines.append("")
    lines.append("| Compound | Vendor catalog | Pack | List price | Purity as listed | Shipping/terms | Quote/COA | URL |")
    lines.append("|---|---|---|---:|---|---|---|---|")
    for offer in policy["vendor_offers"]:
        compound = compounds_by_key.get(offer["compound_key"], {})
        name = compound.get("display_name", "WRONG STRUCTURE WARNING: beta-Secretase Inhibitor III peptide")
        price = "quote/inquiry" if offer["list_price_usd"] is None else f"${offer['list_price_usd']:.2f}"
        shipping_bits = [offer["shipping_note"]]
        if offer["tax_duty_note"] and offer["tax_duty_note"] not in ("not stated", "not applicable"):
            shipping_bits.append(offer["tax_duty_note"])
        if offer["purchaser_restriction"] and offer["purchaser_restriction"] not in ("not verified", "not applicable"):
            shipping_bits.append(offer["purchaser_restriction"])
        url = offer["direct_url"] if offer["direct_url"] else "(no URL; excluded warning)"
        qc = "quote+COA required" if offer["formal_quote_required"] and offer["coa_required"] else "excluded"
        lines.append(
            f"| {name} ({offer['compound_key']}) | {offer['vendor']} {offer['catalog_number']} | {offer['pack_size']} | "
            f"{price} | {offer['purity_as_listed']} | {'; '.join(shipping_bits)} | {qc} | {url} |"
        )
    lines.append("")
    lines.append(f"**Wrong-structure warning:** {policy['wrong_structure_warning']['warning']}")
    lines.append("")
    lines.append("### Gated compound6 expansion")
    lines.append("")
    lines.append("- Exact compound6 identity: CAS `2760674-85-7`, InChIKey `LQVIUEMPEFSVOL-CPRIZNHFSA-N`, PubChem CID `162366968`, PDB ligand `0QQ`, MW 434.468.")
    lines.append("- Exact-InChIKey/structure offers: Aladdin N609393 (5 mg, $1142.90, numeric purity not stated, availability/lead/shipping unresolved); MCE HY-139720 (MOQ 100 mg, Get Quote, stated 99.98%); BOC 380221 (price inquiry, exact InChIKey).")
    lines.append("- TargetMol T62455: 25 mg $1520, 10-14 week lead, **no published CAS/InChIKey/SMILES — remains identity-unconfirmed** and cannot be used as exact compound6 without vendor identity confirmation.")
    lines.append("- MCE and BOC quotes are unknown; compound6 is a separate gated expansion and is not in the initial chemical subtotal.")
    lines.append("")
    lines.append("## Reagent sourcing (observed 2026-12-22; USD; list prices not quotes)")
    lines.append("")
    lines.append("| Reagent key | Vendor catalog | Description | Pack | List price | Key specification | URL |")
    lines.append("|---|---|---|---|---:|---|---|")
    for reagent in policy["reagents"]:
        price = "quote/unknown" if reagent["list_price_usd"] is None else f"${reagent['list_price_usd']:.2f}"
        url = reagent["direct_url"] if reagent["direct_url"] else "(not yet sourced)"
        lines.append(
            f"| {reagent['reagent_key']} | {reagent['vendor']} {reagent['catalog_number']} | {reagent['description']} | "
            f"{reagent['pack_size']} | {price} | {reagent['specification']} | {url} |"
        )
    lines.append("")
    lines.append("- **BACE2 enzyme is mandatory:** AnaSpec AS-72225 contains NO enzyme; R&D Systems 4097-ASB-020 recombinant human BACE2 (20 ug, $527, NS0-derived, >=95%, stated 70 pmol/min/ug, carrier free) is mandatory in addition.")
    lines.append("- AS-72225 TDS names R&D4097-AS-020 at 100 ng/well; loading is provisional pending enzyme-linearity confirmation.")
    lines.append("- BACE1 AS-71144 and BACE2 AS-72225 are the matched Ex/Em 490/520 readout pair; DMSO <=1%. BPS 71656 is a lower-cost non-matched-readout alternative.")
    lines.append("- **Plates are not supplied by AnaSpec:** specify black, flat-bottom, non-binding-surface 96-well assay plates, sourced separately; plates are included in unknown/excluded consumable costs and sourcing requirements.")
    lines.append("")
    lines.append("### Reference inhibitor feasibility (target-specific TDS; established now, not deferred)")
    lines.append("")
    for target in ("BACE2", "BACE1"):
        ref = ref_design[target]
        lines.append(
            f"- **{target} — {ref['inhibitor']}:** TDS supplies {ref['stock_concentration_uM']:g} uM x {ref['supplied_volume_uL']:g} uL = {ref['supplied_nmol']:g} nmol; TDS control, reference curve top and 8 fixed controls all use {ref['tds_control_uM']:g} uM. "
            f"Duplicate 8-point 3-fold curve ({', '.join(str(v) for v in ref['curve_concentrations_uM'])} uM) + 8 fixed controls at conservative max {ref['conservative_max_well_volume_uL']:g} uL/well requires {ref['required_nmol_conservative']:.6f} nmol (bound <= {ref['required_nmol_conservative_bound']:g} nmol), within {ref['supplied_nmol']:g} nmol supplied (headroom {ref['headroom_nmol']:.6f} nmol). "
            f"Reference stock DMSO at {ref['curve_top_uM']:g} uM from {ref['stock_concentration_uM']:g} uM DMSO stock = {ref['dmso_from_stock_at_curve_top_percent']:g}% (top-up {ref['dmso_topup_percent']:g}% to constant {ref['final_dmso_percent']:g}%). Feasible: `{ref['status']}`; actual TDS/kit volume controls if lower."
        )
    lines.append("")
    lines.append("## Assay design: 96-well maps and controls")
    lines.append("")
    lines.append("- Plate specification: **black, flat-bottom, non-binding-surface 96-well assay plates**; AnaSpec kits do not supply plates; source separately (unknown/excluded consumable cost).")
    lines.append("- Pilot: 3 test compounds (NB360, CNP520, verubecestat) + target-specific kit-reference curve = 64 curve wells; 32 control wells; BACE2 and BACE1 plates.")
    lines.append("- Later compound6 expansion: 4 test-compound curves (adds compound6) = 64 curve wells; 32 control wells; BACE2 and BACE1 plates; gated on compound6 identity/COA/purity/availability/solubility.")
    lines.append(f"- Test-compound pilot dilution: 8-point {design['dilution_design']['test_compound_pilot']['fold']:g}-fold broad-range series {design['dilution_design']['test_compound_pilot']['top_nominal_uM']:g} uM -> {design['dilution_design']['test_compound_pilot']['bottom_nominal_uM']:g} uM ({design['dilution_design']['test_compound_pilot']['bottom_nominal_nM']:g} nM), duplicate wells; nominal top 10 uM only after solubility and stock/DMSO feasibility (1 mM stock needed for 10 uM at 1% DMSO). Constant final DMSO 1.0% in all wells; never >1%. Actual enzyme/substrate concentrations controlled by kit instructions and enzyme linearity.")
    lines.append(f"- Narrow refinement: {narrow['points']}-point {narrow['fold']:g}-fold refinement around any interpretable pilot transition (`{narrow['status']}`) before IC50/selectivity claims.")
    lines.append("- Test-compound pilot series (uM): " + ", ".join(str(value) for value in test_series) + ".")
    lines.append(f"- Reference curves (pilot columns 7-8): target-specific 8-point 3-fold top 0.5 uM BACE2 beta-secretase inhibitor IV / 0.25 uM BACE1 LY2886721; fixed reference controls use the same target-specific concentration (0.5 uM BACE2 / 0.25 uM BACE1).")
    lines.append("- Controls per plate (columns 9-12): vehicle 8, no-enzyme 8, substrate blank 8, target-specific fixed kit-reference/assay control 8.")
    lines.append("- Raw data schema requires: reader files, per-well CSV, plate map, enzyme/substrate/reagent lots, buffer/pH, DMSO, time/temp logs, plate type and fit/QC table (see assay_design.json).")
    lines.append("")
    for plate in design["plates"]:
        ref = plate["reference_feasibility"]
        lines.append(f"### Plate `{plate['plate_id']}` — {plate['target']} ({plate['stage']})")
        lines.append("")
        lines.append(f"Plate type: {plate['plate_specification']['description']} (not supplied by AnaSpec). Kit: {plate['assay_kit']['vendor']} {plate['assay_kit']['catalog_number']}; enzyme source: " +
                     (f"{plate['enzyme_source']['vendor']} {plate['enzyme_source']['catalog_number']} (mandatory add-on)" if plate['enzyme_source']['mandatory_addon'] else f"included in {plate['assay_kit']['catalog_number']} kit") +
                     f"; reference inhibitor: {plate['reference_inhibitor']['name']} ({ref['tds_control_uM']:g} uM TDS control; supplied {ref['supplied_nmol']:g} nmol; required <= {ref['required_nmol_conservative_bound']:g} nmol); readout Ex/Em {plate['readout']['excitation_nm']}/{plate['readout']['emission_nm']} nm; DMSO {plate['dmso']['final_dmso_percent']}%.")
        lines.append("")
        lines.append("| Row | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |")
        lines.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for row in plate["rows"]:
            lines.append("| " + row + " | " + " | ".join(plate["row_column_grid"][row]) + " |")
        lines.append("")
    lines.append("## Required separate stages (each with its own reagent needs)")
    lines.append("")
    lines.append("| # | Stage | Status | Reagents needed | Not supplied by BACE kits |")
    lines.append("|---:|---|---|---|---|")
    for stage in design["stages"]:
        lines.append(
            f"| {stage['order']} | `{stage['stage_id']}` | `{stage['status']}` | "
            f"{'; '.join(stage['reagents_needed'])} | {'; '.join(stage['not_supplied_by_bace_kits']) if stage['not_supplied_by_bace_kits'] else 'none'} |"
        )
    lines.append("")
    lines.append("**Do not claim one kit supports the full program.** Narrow 3-fold refinement, interference controls (compound-only autofluorescence, free-fluorophore quench/inner-filter, absorbance pre-read), +/-0.01% Triton X-100 aggregation sensitivity, time-dependence, cathepsin D counter-screen and orthogonal LC-MS/absorbance follow-up are separate required stages; AnaSpec kits do not supply assay plates.")
    lines.append("")
    lines.append("## Acceptance and QC gates")
    lines.append("")
    criteria = design["acceptance_criteria"]
    lines.append(f"- Dilution/refinement: {criteria['pilot_test_compound_series']}; followed by {criteria['narrow_refinement_series']} before IC50/selectivity claims.")
    lines.append(f"- Plate type: {criteria['plate_specification']}.")
    lines.append(f"- Z' >= {criteria['z_prime_min']}; S/B >= {criteria['signal_to_background_min']}.")
    lines.append(f"- Replicate CV: duplicate wells <= {criteria['duplicate_well_cv_max_percent']}%; control wells <= {criteria['control_well_cv_max_percent']}%.")
    lines.append(f"- Fit: 4PL with {criteria['ic50_ci_level_percent']}% CI for IC50 and Hill slope; R^2 >= {criteria['fit_r_squared_min']}; at least {criteria['fit_min_valid_concentrations']} valid concentrations.")
    lines.append(f"- No IC50 reported when maximum inhibition < {criteria['max_inhibition_min_percent_for_ic50_report']}%; report 'IC50 not determined' with max inhibition.")
    lines.append(f"- Interference: {criteria['interference_flag_rule']}")
    lines.append(f"- Aggregation/time: {criteria['aggregation_flag_rule']}")
    lines.append("- Orthogonal confirmation is required before any activity or selectivity claim; no selectivity/efficacy/animal-dose claim is made here.")
    lines.append("")
    lines.append("## Raw data and QC schema requirements")
    lines.append("")
    lines.append("- Required files: " + ", ".join(item["name"] for item in policy["raw_data_schema"]["required_files"]) + ".")
    lines.append("- Required metadata fields: " + ", ".join(policy["raw_data_schema"]["required_metadata_fields"]) + ".")
    lines.append("- Fit/QC table fields include IC50, 95% CI, Hill slope, Z', S/B, CV, interference/aggregation/time-dependence flags and QC status.")
    lines.append("")
    lines.append("## UNSENT RFQ templates")
    lines.append("")
    lines.append("> **STATUS: UNSENT — DO NOT SEND WITHOUT OWNER APPROVAL.** `quotes_sent=0`; `vendor_contacted=false`. These are templates only; no message has been sent and no account created.")
    lines.append("")
    lines.append("### UNSENT RFQ-A — compound6 exact identity / COA / purity / lead time")
    lines.append("")
    lines.append("```text")
    lines.append("STATUS: UNSENT — DO NOT SEND WITHOUT OWNER APPROVAL")
    lines.append("To: [Aladdin / MCE / BOC Sciences vendor contact — obtain via owner-approved channel]")
    lines.append("Subject: UNSENT quote request — exact small-molecule beta-Secretase Inhibitor III / compound6")
    lines.append("")
    lines.append("Please confirm supply of the exact small molecule below. We are NOT requesting the peptide product Calbiochem/Millipore 565780 (MW 963.09).")
    lines.append("  Name: compound6 (beta-Secretase Inhibitor III small molecule)")
    lines.append("  CAS: 2760674-85-7")
    lines.append("  InChIKey: LQVIUEMPEFSVOL-CPRIZNHFSA-N")
    lines.append("  PubChem CID: 162366968")
    lines.append("  PDB ligand: 0QQ")
    lines.append("  Molecular weight: 434.468")
    lines.append("  Required form: exact structure; do not substitute a salt form without written confirmation.")
    lines.append("")
    lines.append("Please provide:")
    lines.append("1. Catalog number, pack size (e.g., 5 mg or 100 mg), list price and formal quote in USD.")
    lines.append("2. Certificate of Analysis (COA) and numeric purity (HPLC/LC-MS; NMR if available) for the lot.")
    lines.append("3. Identity confirmation (exact InChIKey/structure) and storage conditions.")
    lines.append("4. Current availability, lead time, shipping cost and any institutional-purchaser requirement.")
    lines.append("5. Confirmation that the offering is not the peptide (Calbiochem/Millipore 565780, MW 963.09).")
    lines.append("```")
    lines.append("")
    lines.append("### UNSENT RFQ-B — CRO BACE2 assay method / interference / raw-data terms")
    lines.append("")
    lines.append("```text")
    lines.append("STATUS: UNSENT — DO NOT SEND WITHOUT OWNER APPROVAL")
    lines.append("To: [CRO BACE2 assay contact — custom BACE2 inquiry; no public BACE2 standard price found]")
    lines.append("Subject: UNSENT quote request — BACE2 biochemical assay with method, interference controls and raw data")
    lines.append("")
    lines.append("Please quote a BACE2 biochemical assay for 3-4 compounds with matched BACE1 counter-screen follow-up.")
    lines.append("Required method and data terms:")
    lines.append("- Recombinant human BACE2 enzyme source/catalog/lot, substrate, buffer identity, buffer pH, DMSO <=1% constant, time/temp.")
    lines.append("- 8-point 5-fold broad-range pilot dilution series (10 uM -> 0.128 nM) in duplicate, followed by 8-point 3-fold narrow refinement around any interpretable transition; top nominal 10 uM only after solubility/stock feasibility; vehicle, no-enzyme, substrate blank and target-specific reference inhibitor controls (0.5 uM BACE2 / 0.25 uM BACE1 TDS concentrations).")
    lines.append("- Black, flat-bottom, non-binding-surface 96-well assay plates (not supplied by AnaSpec).")
    lines.append("- QC/acceptance: Z' >= 0.5, S/B >= 3, predefined replicate CV thresholds, 4PL with 95% CI and Hill slope; no IC50 reported when max inhibition <50%.")
    lines.append("- Interference/aggregation controls: compound-only autofluorescence, free-fluorophore quench/inner-filter, absorbance pre-read, +/-0.01% Triton X-100 aggregation sensitivity, time-dependence.")
    lines.append("- Cathepsin D counter-screen and orthogonal LC-MS or absorbance confirmation options/prices.")
    lines.append("- Independent repeat option and raw-data deliverables: reader files, per-well CSV, plate map, enzyme/substrate/reagent lots, buffer/pH, DMSO, time/temp and fit/QC table.")
    lines.append("- Total quote USD, timeline, sample shipping requirements, and whether an institutional agreement is required.")
    lines.append("```")
    lines.append("")
    lines.append("## Method citations")
    lines.append("")
    for citation in policy["method_citations"]:
        lines.append(f"- {citation['citation_id']} {citation['topic']}: {citation['url']} — {citation['use']}.")
    lines.append("")
    lines.append("## Limitations")
    lines.append("")
    for limitation in design["limitations"]:
        lines.append(f"- {limitation}")
    lines.append("")
    lines.append(f"Evidence record access date: {evidence['access_date']}. Evidence entries: {evidence['counts']['total_entries']}. All direct vendor URLs are recorded in `public_source_evidence.json`.")
    lines.append("")
    return "\n".join(lines)


def build_receipt(
    repo_root: Path,
    policy: dict[str, Any],
    design: dict[str, Any],
    budget: dict[str, Any],
    evidence: dict[str, Any],
    panel_rows: list[dict[str, str]],
    reagent_rows: list[dict[str, str]],
    output_bytes: dict[str, bytes],
) -> dict[str, Any]:
    policy_path = repo_root / POLICY_REL
    script_path = Path(__file__).resolve()
    outputs = {
        rel: {"bytes": len(data), "sha256": sha256_bytes(data)}
        for rel, data in sorted(output_bytes.items())
    }
    manifest_sha = sha256_bytes(json_bytes(outputs))
    return {
        "schema": "reversible-iris-color-change/bace-assay-readiness-receipt/1",
        "wave": WAVE,
        "status": STATUS,
        "date": DATE,
        "access_date": policy["access_date"],
        "branch": BRANCH,
        "base_commit": BASE_COMMIT,
        "script": "analysis/run_bace_assay_readiness.py",
        "script_sha256": sha256_file(script_path),
        "policy": POLICY_REL,
        "policy_sha256": sha256_file(policy_path),
        "analysis_sources": {
            POLICY_REL: sha256_file(policy_path),
            "analysis/run_bace_assay_readiness.py": sha256_file(script_path),
        },
        "source_hashes": dict(policy["source_pins"]),
        "historical_preservation": {
            "wave12_planned_native_configurations": 80,
            "wave12_actual_native_runs": 0,
            "unresolved_structural_blockers": 19,
            "all_19_blockers_independently_unresolved": True,
            "wave22_receipt_sha256": WAVE22_RECEIPT_SHA256,
            "wave22_receipt_unchanged": True,
            "wave22_prior_counts_unchanged": True,
            "wave22_prior_flags_unchanged": True,
            "preserved_unchanged": True,
        },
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
        "claim_flags": {
            "quotes_sent_zero": True,
            "vendor_contacted_false": True,
            "purchase_made_false": True,
            "committed_spend_zero": True,
            "assay_executed_false": True,
            "measured_ic50_count_zero": True,
            "animal_work_false": True,
            "animal_ready_false": True,
            "candidate_promotion_allowed_false": True,
            "commercial_availability_verified_false": True,
            "activity_status_designed_not_executed": True,
            "bace_inhibition_measured": False,
            "bace_selectivity_claimed": False,
            "biological_efficacy_claimed": False,
            "animal_dose_claimed": False,
            "clinical_claim": False,
            "human_use_claim": False,
            "pigmentation_claim": False,
            "reversibility_claim": False,
            "safety_claim": False,
            "selectivity_claim": False,
            "efficacy_claim": False,
        },
        "counts": {
            "compounds_pilot": 3,
            "compounds_compound6_expansion": 4,
            "compound_sourcing_rows": len(panel_rows),
            "reagent_sourcing_rows": len(reagent_rows),
            "vendor_compound_offers": sum(
                1 for row in panel_rows if row["selection_status"] != "excluded_wrong_structure_warning"
            ),
            "fallback_offer_rows": sum(1 for row in panel_rows if row["selection_status"] == "pilot_fallback_offer"),
            "excluded_wrong_structure_warning_rows": sum(
                1 for row in panel_rows if row["selection_status"] == "excluded_wrong_structure_warning"
            ),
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
            "evidence_entries": evidence["counts"]["total_entries"],
        },
        "budget": {
            "currency": "USD",
            "initial_three_compound_chemical_subtotal_including_stated_us_chemical_shipping_usd": budget["initial_three_compound_chemical"]["subtotal_including_stated_us_chemical_shipping_usd"],
            "bace2_only_reagent_catalog_subtotal_usd": budget["bace2_only_reagent_catalog"]["subtotal_usd"],
            "matched_bace1_bace2_reagent_catalog_subtotal_usd": budget["matched_bace1_bace2_reagent_catalog"]["subtotal_usd"],
            "adooq_fallback_subtotal_including_stated_us_shipping_usd": budget["fallback_three_compound_chemical"]["subtotal_if_all_three_fallbacks_including_stated_us_shipping_usd"],
            "compound6_minimum_observed_exact_list_price_usd": budget["compound6_expansion"]["minimum_observed_exact_list_price_usd"],
            "all_in_delivered_total_usd": None,
            "committed_spend_usd": 0,
        },
        "outputs": outputs,
        "expected_file_inventory": sorted(outputs.keys()),
        "deterministic_regeneration": {
            "enabled": True,
            "canonical_serialization": "JSON indent=2 sort_keys=True UTF-8 newline; CSV lineterminator=\\n",
            "output_manifest_sha256": manifest_sha,
            "regenerate_command": "python3 analysis/run_bace_assay_readiness.py --execute",
            "verified_by": "python3 analysis/verify_bace_assay_readiness.py --offline --receipt-sha256 <pinned> --mutation-tests --json",
            "no_wall_clock_or_environment_fields": True,
        },
        "unified_wave_accounting": {
            "additive_assay_readiness_receipt": True,
            "included_in_unified_numerical_wave_count": False,
            "existing_unified_counts_expected": {"runs": 14, "outputs": 85, "tracked_input_pins": 21},
            "unified_wave_receipt_counts_modified": False,
        },
    }


def execute(out_dir: Path, repo_root: Path = REPO_ROOT) -> dict[str, Any]:
    repo_root = repo_root.resolve()
    policy = load_and_validate_sources(repo_root)
    compounds_by_key = {compound["compound_key"]: compound for compound in policy["compounds"]}
    reagents_by_key = {reagent["reagent_key"]: reagent for reagent in policy["reagents"]}

    design = build_assay_design(policy, compounds_by_key, reagents_by_key)
    panel_rows = build_panel_rows(policy, compounds_by_key)
    reagent_rows = build_reagent_rows(policy)
    budget = build_budget(policy, compounds_by_key)
    evidence = build_evidence(policy, compounds_by_key)
    plate_map_rows = build_plate_map_rows(design)
    packet = build_readiness_packet(policy, design, budget, evidence, compounds_by_key)

    output_bytes = {
        "assay_design.json": json_bytes(design),
        "panel_sourcing.csv": csv_bytes(PANEL_FIELDS, panel_rows),
        "reagent_sourcing.csv": csv_bytes(REAGENT_FIELDS, reagent_rows),
        "budget.json": json_bytes(budget),
        "public_source_evidence.json": json_bytes(evidence),
        "plate_maps.csv": csv_bytes(PLATE_MAP_FIELDS, plate_map_rows),
        "readiness_packet.md": (packet + "\n").encode("utf-8"),
    }
    receipt = build_receipt(
        repo_root, policy, design, budget, evidence, panel_rows, reagent_rows, output_bytes,
    )

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    for rel, data in sorted(output_bytes.items()):
        target = out_dir / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(data)
    (out_dir / "receipt.json").write_bytes(json_bytes(receipt))
    return receipt


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--execute", action="store_true", help="generate the Wave 23 assay readiness dossier")
    parser.add_argument("--out-dir", type=Path, default=REPO_ROOT / OUT_REL)
    parser.add_argument("--repo-root", type=Path, default=REPO_ROOT)
    args = parser.parse_args(argv)
    if not args.execute:
        parser.error("--execute is required")
    receipt = execute(out_dir=args.out_dir, repo_root=args.repo_root)
    print(json.dumps({
        "status": receipt["status"],
        "outputs": len(receipt["outputs"]),
        "counts": receipt["counts"],
        "budget": receipt["budget"],
    }, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
