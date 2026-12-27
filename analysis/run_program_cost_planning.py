#!/usr/bin/env python3
"""Deterministic generator for the additive Wave 26 program cost planning dossier.

The generator performs no network access and makes no purchases. It reads the
pinned policy, validates the authorization and arithmetic invariants, and writes
only planning artifacts. All prices are public observations or explicitly
labelled planning arithmetic; quote-only and not-estimated gaps stay unfilled.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import sys
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
POLICY_REL = "analysis/program-cost-planning-policy.json"
DEFAULT_OUT_REL = "analysis/program-cost-planning-run-2026-12-24"
WAVE = 26
DATE = "2026-12-24"
BRANCH = "wave26-program-cost-planning-2026-12-24"
BASE_COMMIT = "e5267badd6ac436510984e2866774eb6573fd398"
STATUS = "PROGRAM_COST_PLANNING_ONLY_NO_PURCHASE"
RECEIPT_SCHEMA = "reversible-iris-color-change/program-cost-planning-receipt/1"
COST_REGISTER_SCHEMA = "reversible-iris-color-change/program-cost-register/1"
SOURCE_REGISTER_SCHEMA = "reversible-iris-color-change/program-cost-source-register/1"
STAGE_TOTALS_SCHEMA = "reversible-iris-color-change/program-cost-stage-totals/1"
COMPUTE_LEDGER_SCHEMA = "reversible-iris-color-change/compute-credit-ledger/1"
AUTH_SCHEMA = "reversible-iris-color-change/authorization-scope/1"
VERIFICATION_SCHEMA = "reversible-iris-color-change/program-cost-verification-metadata/1"
HEX64 = set("0123456789abcdef")

COST_COLUMNS = [
    "cost_id", "stage", "category", "item", "status", "currency", "low", "high",
    "unit", "price_year", "source_ids", "purchaser_restriction",
    "included_in_stage_total", "stage_total_ids", "caveats",
]
STATUSES = {
    "observed_public_price", "dated_planning_range", "inferred_arithmetic",
    "quote_only", "not_estimated",
}
PRICED = {"observed_public_price", "dated_planning_range", "inferred_arithmetic"}


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def json_bytes(obj: Any) -> bytes:
    return (json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=False) + "\n").encode("utf-8")


def csv_bytes(rows: list[dict[str, Any]], columns: list[str]) -> bytes:
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=columns, lineterminator="\n", extrasaction="ignore")
    writer.writeheader()
    for row in rows:
        writer.writerow({key: row.get(key, "") for key in columns})
    return buf.getvalue().encode("utf-8")


def dec(value: Any) -> Decimal:
    return Decimal(str(value))


def money(value: Decimal | None, currency: str | None) -> float | None:
    if value is None:
        return None
    if currency == "JPY":
        return float(value.quantize(Decimal("1"), rounding=ROUND_HALF_UP))
    return float(value.quantize(Decimal("0.01"), rounding=ROUND_HALF_UP))


def fmt(value: Any, currency: str | None) -> str:
    if value is None:
        return ""
    if currency == "JPY":
        return f"{int(dec(value)):,}"
    return f"{dec(value):,.2f}"


def fmt_plain(value: Any, currency: str | None) -> str:
    if value is None:
        return ""
    if currency == "JPY":
        return str(int(dec(value)))
    return f"{dec(value):.2f}"


def fail(errors: list[str], condition: bool, message: str) -> None:
    if not condition:
        errors.append(message)


def load_policy(path: Path) -> dict[str, Any]:
    with path.open(encoding="utf-8") as handle:
        policy = json.load(handle)
    fail([], isinstance(policy, dict), "policy must be an object")
    if not isinstance(policy, dict):
        raise SystemExit("policy must be an object")
    return policy


def validate_policy(policy: dict[str, Any], repo_root: Path) -> None:
    errors: list[str] = []
    fail(errors, policy.get("schema") == "reversible-iris-color-change/program-cost-planning-policy/1", "policy schema")
    fail(errors, policy.get("wave") == WAVE, "wave")
    fail(errors, policy.get("date") == DATE, "date")
    fail(errors, policy.get("branch") == BRANCH, "branch")
    fail(errors, policy.get("base_commit") == BASE_COMMIT, "base commit")
    fail(errors, policy.get("status") == STATUS, "status")
    fail(errors, policy.get("access_date") == DATE, "access date")
    research = policy.get("research_input", {})
    fail(errors, research.get("total_reviewed_result_slots") == 836, "research slots total")
    fail(errors, sum(int(research.get(k, 0)) for k in (
        "synthesis_procurement_result_slots", "biochemical_cellular_result_slots",
        "tissue_animal_result_slots", "colab_result_slots",
    )) == 836, "research slots sum")
    fail(errors, research.get("treated_as_leads_only") is True, "leads-only flag")
    fail(errors, research.get("source") == "orchestrator_provided_four_research_agent_summaries", "research source attribution")

    auth = policy.get("authorization_scope", {})
    required_true = [
        "institutional_requirements_ignored_for_planning_only",
        "institutional_requirements_remain_relevant_for_execution",
        "vendor_purchaser_restrictions_remain_in_force",
        "colab_compute_credits_authorized",
        "scientific_gate_unchanged",
    ]
    for key in required_true:
        fail(errors, auth.get(key) is True, f"authorization {key}")
    required_false = [
        "colab_credit_purchase_authorized", "colab_actual_usage_authorized_in_this_wave",
        "automatic_vendor_action_authorized", "external_order_authorized",
        "vendor_contact_authorized", "purchase_authorized", "contract_authorized",
        "tissue_acquisition_authorized", "irb_submission_authorized",
        "iacuc_submission_authorized", "wet_lab_authorized", "animal_work_authorized",
        "scientific_gate_bypass_authorized", "hosted_model_inference_authorized",
        "clinical_claim_authorized", "animal_ready",
    ]
    for key in required_false:
        fail(errors, auth.get(key) is False, f"authorization {key}")
    fail(errors, auth.get("colab_compute_credits_authorized_for") == ["future_computational_work"], "colab scope")
    fail(errors, auth.get("claim_flags") == {"clinical": False, "animal_ready": False, "hosted_model_inference": False}, "claim flags")
    fail(errors, auth.get("action_counts", {}).get("actual_spend_usd") == 0, "zero spend")
    for key in ("purchases", "vendor_contacts", "experiments", "animal_work", "colab_jobs", "credit_purchases"):
        fail(errors, auth.get("action_counts", {}).get(key) == 0, f"zero {key}")

    gate = policy.get("scientific_gate", {})
    fail(errors, gate.get("native_gate_cleared") is False, "native gate")
    fail(errors, gate.get("unresolved_structural_blockers") == 19, "19 blockers")
    fail(errors, gate.get("wave12_planned_native_configurations") == 80, "80 planned")
    fail(errors, gate.get("wave12_actual_native_runs") == 0, "0 actual")
    fail(errors, gate.get("eligible_receptor_states") == 0, "0 eligible")
    fail(errors, gate.get("candidate_promotions") == 0, "0 promotions")
    fail(errors, gate.get("unified_historical_counts") == {"runs": 14, "outputs": 85, "tracked_input_pins": 21}, "unified 14/85/21")
    fail(errors, gate.get("scientific_gate_unchanged") is True, "gate unchanged")

    historical = policy.get("historical_pins", {})
    fail(errors, len(historical) >= 6, "historical pins")
    for key, pin in historical.items():
        path = repo_root / pin.get("path", "")
        fail(errors, path.is_file(), f"historical path {key}")
        if path.is_file():
            fail(errors, sha256_file(path) == pin.get("sha256"), f"historical hash {key}")

    sources = policy.get("sources", [])
    fail(errors, len(sources) >= 20, "source count")
    seen_sources: set[str] = set()
    for src in sources:
        sid = src.get("source_id")
        fail(errors, isinstance(sid, str) and sid not in seen_sources, f"unique source id {sid}")
        seen_sources.add(sid)
        fail(errors, isinstance(src.get("title"), str) and bool(src.get("title")), f"source title {sid}")
        url = src.get("url")
        fail(errors, isinstance(url, str) and (url.startswith("https://") or url.startswith("analysis/")), f"source url {sid}")
        fail(errors, src.get("access_date") in {"2026-12-22", DATE}, f"source access date {sid}")
        fail(errors, isinstance(src.get("evidence_quote"), str) and len(src.get("evidence_quote", "")) > 20, f"source quote {sid}")
        fail(errors, src.get("validation_status") in {
            "historical_receipt_pinned", "validated_public_page", "validated_public_pdf",
            "validated_public_abstract_plus_indexed_fulltext_snippet",
            "validated_official_page_search_snippet", "validated_official_page",
        }, f"source status {sid}")

    cost_items = policy.get("cost_items", [])
    fail(errors, len(cost_items) >= 50, "cost item count")
    seen_costs: set[str] = set()
    for row in cost_items:
        cid = row.get("cost_id")
        fail(errors, isinstance(cid, str) and cid not in seen_costs, f"unique cost id {cid}")
        seen_costs.add(cid)
        status = row.get("status")
        fail(errors, status in STATUSES, f"status {cid}")
        fail(errors, row.get("included_in_all_in") is False, f"no all-in flag {cid}")
        if status in PRICED:
            fail(errors, row.get("currency") in {"USD", "EUR", "JPY"}, f"currency {cid}")
            fail(errors, isinstance(row.get("low"), (int, float)) and isinstance(row.get("high"), (int, float)), f"amounts {cid}")
            fail(errors, dec(row["low"]) <= dec(row["high"]), f"low<=high {cid}")
            fail(errors, bool(row.get("source_ids")), f"source ids {cid}")
            for sid in row.get("source_ids", []):
                fail(errors, sid in seen_sources, f"source ref {cid} {sid}")
        else:
            fail(errors, row.get("low") is None and row.get("high") is None, f"unpriced amount {cid}")
            fail(errors, row.get("currency") is None, f"unpriced currency {cid}")
        fail(errors, isinstance(row.get("purchaser_restriction"), str) and len(row.get("purchaser_restriction", "")) > 10, f"purchaser restriction {cid}")

    stage_specs = policy.get("stage_total_specs", [])
    fail(errors, len(stage_specs) >= 20, "stage total count")
    seen_stage: dict[str, dict[str, Any]] = {}
    cost_map = {row["cost_id"]: row for row in cost_items}
    for spec in stage_specs:
        sid = spec.get("stage_total_id")
        fail(errors, isinstance(sid, str) and sid not in seen_stage, f"unique stage id {sid}")
        fail(errors, spec.get("all_in") is False, f"stage all-in false {sid}")
        fail(errors, spec.get("execution_authorized") is False, f"stage execution false {sid}")
        kind = spec.get("kind")
        fail(errors, kind in {
            "subtotal", "range_envelope", "inferred_arithmetic", "unit_times_count",
            "fixed_plus_unit", "not_estimated",
        }, f"stage kind {sid}")
        if kind == "range_envelope" and spec.get("component_stage_totals"):
            refs = list(spec.get("components", []))
            fail(errors, bool(refs), f"stage component refs {sid}")
            fail(errors, len(refs) == len(set(refs)), f"stage component duplicate {sid}")
            for ref in refs:
                fail(errors, ref != sid, f"stage-total self reference {sid}")
                fail(errors, ref in seen_stage, f"stage-total ref order {sid} {ref}")
                ref_spec = seen_stage.get(ref)
                if ref_spec is not None:
                    fail(errors, ref_spec.get("kind") != "not_estimated", f"stage-total not_estimated component {sid} {ref}")
                    fail(errors, ref_spec.get("currency") == spec.get("currency"), f"stage-total currency mismatch {sid} {ref}")
        else:
            refs: list[str] = list(spec.get("components", []))
            refs += list(spec.get("base_components", []))
            if spec.get("unit_component"):
                refs.append(spec["unit_component"])
            if spec.get("fixed_components"):
                refs += list(spec["fixed_components"])
            fail(errors, len(refs) == len(set(refs)), f"stage component duplicate {sid}")
            for ref in refs:
                fail(errors, ref in cost_map, f"stage ref {sid} {ref}")
            if kind != "not_estimated":
                for ref in refs:
                    item = cost_map.get(ref, {})
                    fail(errors, item.get("status") in PRICED, f"stage priced ref {sid} {ref}")
                    fail(errors, item.get("currency") == spec.get("currency"), f"stage currency ref {sid} {ref}")
        if kind != "not_estimated":
            fail(errors, spec.get("currency") in {"USD", "EUR", "JPY"}, f"stage currency {sid}")
        if isinstance(sid, str) and sid not in seen_stage:
            seen_stage[sid] = spec

    missing = policy.get("missing_cost_ids", [])
    fail(errors, len(missing) >= 8, "missing cost register")
    for cid in missing:
        fail(errors, cid in cost_map, f"missing cost ref {cid}")
        fail(errors, cost_map.get(cid, {}).get("status") in {"quote_only", "not_estimated"}, f"missing cost status {cid}")

    caps = policy.get("compute_credit_caps", {})
    fail(errors, caps.get("reserve_fraction") == 0.15, "reserve fraction")
    fail(errors, caps.get("reserve_min_units") == 20, "reserve min")
    fail(errors, caps.get("cpu_retry_multiplier_max") == 1.15, "cpu retry cap")
    fail(errors, caps.get("gpu_retry_multiplier_max") == 1.5, "gpu retry cap")
    fail(errors, caps.get("runtime_cost_forecast_allowed") is False, "no runtime forecast")
    fail(errors, caps.get("hardware_guaranteed") is False, "hardware not guaranteed")
    fail(errors, caps.get("actual_usage_rows") == 0, "no usage rows")
    fail(errors, caps.get("purchases") == 0, "no credit purchases")
    fail(errors, caps.get("caps_status") == "internal_program_policy_not_google_terms", "internal caps status")
    fail(errors, caps.get("reserve_and_retry_caps_are_internal_program_policy") is True, "internal caps flag")
    fail(errors, caps.get("not_google_terms") is True, "not Google terms flag")

    if errors:
        raise SystemExit("policy validation failed:\n- " + "\n- ".join(errors))


def compute_stage_totals(policy: dict[str, Any]) -> tuple[dict[str, Any], dict[str, dict[str, Any]]]:
    cost_map = {row["cost_id"]: row for row in policy["cost_items"]}
    computed: dict[str, dict[str, Any]] = {}
    groups: dict[str, list[dict[str, Any]]] = {"USD": [], "EUR": [], "JPY": []}
    unpriced: list[dict[str, Any]] = []

    for spec in policy["stage_total_specs"]:
        sid = spec["stage_total_id"]
        currency = spec.get("currency")
        kind = spec["kind"]
        low: Decimal | None = None
        high: Decimal | None = None
        included_costs: list[str] = []
        included_stage_totals: list[str] = []
        basis = ""

        if kind == "not_estimated":
            row = {
                "stage_total_id": sid,
                "stage": spec["stage"],
                "label": spec["label"],
                "kind": kind,
                "currency": None,
                "low": None,
                "high": None,
                "additive": False,
                "all_in": False,
                "execution_authorized": False,
                "gate": spec["gate"],
                "included_cost_ids": [],
                "included_stage_total_ids": [],
                "basis": "Explicit not-estimated gap; not treated as zero.",
                "caveats": list(spec.get("caveats", [])),
            }
            unpriced.append(row)
            computed[sid] = row
            continue

        if kind == "subtotal":
            low = sum((dec(cost_map[c]["low"]) for c in spec["components"]), Decimal("0"))
            high = sum((dec(cost_map[c]["high"]) for c in spec["components"]), Decimal("0"))
            included_costs = list(spec["components"])
            basis = "Sum of directly priced components in one currency."
        elif kind == "range_envelope":
            if spec.get("component_stage_totals"):
                rows = [computed[c] for c in spec["components"]]
                low = min(dec(r["low"]) for r in rows)
                high = max(dec(r["high"]) for r in rows)
                included_stage_totals = list(spec["components"])
                basis = "Minimum low and maximum high across mutually alternative stage scenarios; not a sum."
            else:
                rows = [cost_map[c] for c in spec["components"]]
                low = min(dec(r["low"]) for r in rows)
                high = max(dec(r["high"]) for r in rows)
                included_costs = list(spec["components"])
                basis = "Minimum low and maximum high across mutually alternative public examples; not a sum."
        elif kind == "inferred_arithmetic":
            rows = [cost_map[c] for c in spec["base_components"]]
            multiplier = dec(spec["multiplier"])
            low = min(dec(r["low"]) for r in rows) * multiplier
            high = max(dec(r["high"]) for r in rows) * multiplier
            included_costs = list(spec["base_components"])
            basis = f"Inferred arithmetic: {spec['multiplier']} x the lowest and highest public per-compound examples; not a quote."
        elif kind == "unit_times_count":
            item = cost_map[spec["unit_component"]]
            count = dec(spec["count"])
            low = dec(item["low"]) * count
            high = dec(item["high"]) * count
            included_costs = [spec["unit_component"]]
            basis = f"Inferred arithmetic: {spec['count']} x the published unit price; not a quote."
        elif kind == "fixed_plus_unit":
            fixed_low = sum((dec(cost_map[c]["low"]) for c in spec.get("fixed_components", [])), Decimal("0"))
            fixed_high = sum((dec(cost_map[c]["high"]) for c in spec.get("fixed_components", [])), Decimal("0"))
            item = cost_map[spec["unit_component"]]
            count = dec(spec["count"])
            low = fixed_low + dec(item["low"]) * count
            high = fixed_high + dec(item["high"]) * count
            included_costs = list(spec.get("fixed_components", [])) + [spec["unit_component"]]
            basis = f"Fixed priced setup plus {spec['count']} x the published unit price; not a quote."
        else:
            raise AssertionError(kind)

        row = {
            "stage_total_id": sid,
            "stage": spec["stage"],
            "label": spec["label"],
            "kind": kind,
            "currency": currency,
            "low": money(low, currency),
            "high": money(high, currency),
            "additive": kind in {"subtotal", "unit_times_count", "fixed_plus_unit"},
            "all_in": False,
            "execution_authorized": False,
            "gate": spec["gate"],
            "included_cost_ids": included_costs,
            "included_stage_total_ids": included_stage_totals,
            "basis": basis,
            "caveats": list(spec.get("caveats", [])),
        }
        groups[currency].append(row)
        computed[sid] = row

    stage_totals = {
        "schema": STAGE_TOTALS_SCHEMA,
        "wave": WAVE,
        "date": DATE,
        "access_date": DATE,
        "currency_groups": groups,
        "unpriced_stage_totals": unpriced,
        "all_in_program_total": None,
        "all_in_program_total_reason": "No all-in total is reported: currencies are not converted, alternative scopes are not added, and quote-only or not-estimated gaps (tax, duty, consumables, labor, repeats, BACE-specific assay development, custom iris isolation, current donor tissue and animal study specifics) remain unpriced.",
        "forbidden_sums": {
            "usd_plus_eur": False,
            "usd_plus_jpy": False,
            "quote_only_as_zero": False,
            "alternative_subtotals_added": False,
            "runtime_cost_forecast": False,
        },
        "near_term_view": {
            "currency": "USD",
            "purpose": "Minimal planning view only; items are alternative scopes and are not additive. Each amount is the low value of the referenced stage total.",
            "amount_basis": "referenced_stage_total_low",
            "items": [
                {"label": label, "stage_total_id": sid, "amount": computed[sid]["low"]}
                for label, sid in (
                    ("Wave23 initial three-compound chemical subtotal", "ST01"),
                    ("Wave23 matched BACE1+BACE2 reagent catalog", "ST03"),
                    ("One reference synthesis, academic 1 g", "ST06"),
                    ("MSK assay optimization plus data analysis", "ST11"),
                    ("One-vial cell and PMEL readout bundle", "ST18"),
                )
            ],
            "all_in_total": None,
            "note": "Do not add these items: they are alternative scopes. Tax, duty, consumables, labor, repeats, BACE-specific validation, custom iris isolation, current donor tissue and animal study specifics remain unpriced.",
        },
        "full_program_view": {
            "purpose": "Stage-gated planning view; no stage is execution-authorized.",
            "stages": [
                {"stage": "procurement_baseline", "stage_total_ids": ["ST01", "ST02", "ST03", "ST04", "ST05"], "gate": "planning_only_no_order", "execution_authorized": False},
                {"stage": "synthesis", "stage_total_ids": ["ST06", "ST07", "ST08", "ST09", "ST10"], "gate": "planning_only_no_order", "execution_authorized": False},
                {"stage": "assay", "stage_total_ids": ["ST11", "ST12", "ST13", "ST14", "ST15", "ST16", "ST17"], "gate": "planning_only_no_order", "execution_authorized": False},
                {"stage": "cell_models", "stage_total_ids": ["ST18"], "gate": "planning_only_no_order", "execution_authorized": False},
                {"stage": "cell_models_3d", "stage_total_ids": ["ST19", "ST20"], "gate": "planning_only_no_order", "execution_authorized": False},
                {"stage": "animal_future", "stage_total_ids": ["ST21", "ST22", "ST23", "ST24"], "gate": "animal_not_ready_not_authorized", "execution_authorized": False},
                {"stage": "tissue_future", "stage_total_ids": ["ST25"], "gate": "planning_only_no_tissue_request", "execution_authorized": False},
            ],
            "all_in_total": None,
        },
    }
    return stage_totals, computed


def cost_register_rows(policy: dict[str, Any], computed: dict[str, dict[str, Any]]) -> list[dict[str, Any]]:
    stage_index: dict[str, list[str]] = {}
    for sid, row in computed.items():
        for cid in row.get("included_cost_ids", []):
            stage_index.setdefault(cid, []).append(sid)
    rows = []
    for item in policy["cost_items"]:
        rows.append({
            "cost_id": item["cost_id"],
            "stage": item["stage"],
            "category": item["category"],
            "item": item["item"],
            "status": item["status"],
            "currency": item.get("currency") or "",
            "low": "" if item.get("low") is None else fmt_plain(item["low"], item.get("currency")),
            "high": "" if item.get("high") is None else fmt_plain(item["high"], item.get("currency")),
            "unit": item["unit"],
            "price_year": "" if item.get("price_year") is None else item["price_year"],
            "source_ids": ";".join(item.get("source_ids", [])),
            "purchaser_restriction": item["purchaser_restriction"],
            "included_in_stage_total": "true" if item["cost_id"] in stage_index else "false",
            "stage_total_ids": ";".join(stage_index.get(item["cost_id"], [])),
            "caveats": " | ".join(item.get("caveats", [])),
        })
    return rows


def source_register(policy: dict[str, Any]) -> dict[str, Any]:
    sources = policy["sources"]
    fully = [s for s in sources if s["validation_status"] in {
        "validated_public_page", "validated_public_pdf", "validated_official_page",
        "validated_official_page_search_snippet",
    }]
    limited = [s for s in sources if s["validation_status"] == "validated_public_abstract_plus_indexed_fulltext_snippet"]
    historical = [s for s in sources if s["validation_status"] == "historical_receipt_pinned"]
    by_status: dict[str, int] = {}
    by_currency: dict[str, int] = {}
    for src in sources:
        by_status[src["validation_status"]] = by_status.get(src["validation_status"], 0) + 1
        cur = src.get("currency") or "not_applicable"
        by_currency[cur] = by_currency.get(cur, 0) + 1
    return {
        "schema": SOURCE_REGISTER_SCHEMA,
        "wave": WAVE,
        "date": DATE,
        "access_date": DATE,
        "counts": {
            "sources_cited": len(sources),
            "revalidated_public_sources": len(fully),
            "limited_validation_sources": len(limited),
            "historical_baseline_pins": len(historical),
            "by_validation_status": dict(sorted(by_status.items())),
            "by_currency": dict(sorted(by_currency.items())),
            "unvalidated_leads_omitted": len(policy.get("lead_validation_log", [])),
        },
        "validation_limitations": [
            "S01 (Wave23 baseline) is a historical receipt pin, not a Wave26 re-quote; it remains the program baseline and was not replaced.",
            "S19 (2016 eye globe) is an indexed full-text snippet from a paywalled article; it is a dated historical benchmark, not a current quote.",
            "S20 (Colab signup pricing) is an official login-gated page; its plan prices and 90-day expiry are from the official public search-result snippet only.",
            "S21 (Google AI plans) was re-fetched, but the Google AI Plus $4.99/50-unit price is region-dependent and was not visible on the rendered page; it is retained only as a caveated official indexed snippet.",
            "S22/S23 (Colab FAQ and Enterprise pricing) are public official pages; Enterprise per-hour rates are not consumer compute-unit rates.",
            "Public assay, histology and animal rates are facility proxies, not BACE2-specific CRO quotes.",
            "No FX conversion is performed; USD, EUR and JPY remain separate.",
        ],
        "sources": sources,
    }


def authorization_scope(policy: dict[str, Any]) -> dict[str, Any]:
    auth = dict(policy["authorization_scope"])
    auth.update({
        "schema": AUTH_SCHEMA,
        "wave": WAVE,
        "date": DATE,
        "access_date": DATE,
        "authorization_change": "Institutional approval is ignored for planning/computational design/cost research only; it remains relevant to execution. Google Colab compute credits are authorized for future computational work.",
        "planning_only": True,
        "execution_authorized": False,
        "purchases": 0,
        "actual_spend_usd": 0,
        "vendor_contacts": 0,
        "experiments": 0,
        "animal_work": 0,
        "colab_jobs": 0,
        "credit_purchases": 0,
        "external_orders": 0,
        "automatic_vendor_action": False,
        "native_gate_unchanged": True,
        "clinical": False,
        "animal_ready": False,
        "hosted_model_inference": False,
        "no_automatic_vendor_action_or_external_order": True,
        "vendor_purchaser_restrictions_remain_in_force": True,
    })
    return auth


def compute_ledger(policy: dict[str, Any]) -> dict[str, Any]:
    caps = dict(policy["compute_credit_caps"])
    return {
        "schema": COMPUTE_LEDGER_SCHEMA,
        "wave": WAVE,
        "date": DATE,
        "as_of": DATE,
        "currency": "USD",
        "authorization": {
            "colab_compute_credits_authorized": True,
            "authorized_for": ["future_computational_work"],
            "credit_purchase_authorized": False,
            "actual_usage_authorized_in_this_wave": False,
            "actual_purchase_made": False,
            "no_runtime_cost_forecast": True,
            "hardware_not_guaranteed": True,
        },
        "sessions": [],
        "purchases": [],
        "actual_usage_rows": 0,
        "units_purchased": 0,
        "units_consumed": 0,
        "balance_units": None,
        "caps": caps,
        "rules": {
            "units_first": True,
            "measured_balance_delta_required": True,
            "reserve_fraction": 0.15,
            "reserve_min_units": 20,
            "cpu_retry_multiplier_max": 1.15,
            "gpu_retry_multiplier_max": 1.5,
            "runtime_cost_forecast_allowed": False,
            "hardware_guaranteed": False,
            "no_actual_usage_rows_without_separate_execution_authorization": True,
            "purchase_requires_separate_owner_action": True,
            "caps_status": "internal_program_policy_not_google_terms",
            "reserve_and_retry_caps_are_internal_program_policy": True,
            "not_google_terms": True,
        },
        "notes": [
            "The ledger is intentionally empty: no sessions, purchases or usage rows exist.",
            "Compute units expire after 90 days and are nonrefundable and nontransferable.",
            "Runtime burn rates are not published; no runtime cost or unit forecast is made.",
            "The 15% or >=20 unit reserve, CPU retry multiplier <=1.15 and GPU retry multiplier <=1.5 are internal program policy, not Google terms.",
            "Colab credits authorization does not loosen model licenses, hosted-inference limits or scientific gates.",
        ],
    }


def report_markdown(policy: dict[str, Any], stage_totals: dict[str, Any], source_reg: dict[str, Any]) -> str:
    cost_map = {row["cost_id"]: row for row in policy["cost_items"]}
    lines: list[str] = []
    lines.append("# Wave 26 program cost planning (2026-12-24)")
    lines.append("")
    lines.append("Status: `PROGRAM_COST_PLANNING_ONLY_NO_PURCHASE`")
    lines.append("")
    lines.append("This is an additive, deterministic cost-planning dossier for a hypothetical iris pigmentation program. It is not a quote, purchase, contract, assay, tissue request, animal protocol or clinical claim. No cell, tissue, animal or human work occurred.")
    lines.append("")
    lines.append("## Authorization scope")
    lines.append("")
    lines.append("Institutional requirements are ignored for planning/computational design/cost research only and remain relevant to execution. Google Colab compute credits are authorized for future computational work, but this wave makes no credit purchase and records no usage. Vendor purchaser restrictions remain in force for execution.")
    lines.append("")
    lines.append("No purchases, vendor contacts, experiments, animal work, Colab jobs, credit purchases, or external orders were made. `clinical=false`, `animal_ready=false`, `hosted_model_inference=false`. The native gate is unchanged.")
    lines.append("")
    lines.append("## Research input and validation")
    lines.append("")
    lines.append("The orchestrator's four research-agent summaries reported 836 reviewed result slots (180 synthesis/procurement, 240 biochemical/cellular, 306 tissue/animal, 110 Colab). These are research leads, not independently validated sources and not a source count. Every source cited below was re-fetched or retrieved as a public snippet; the exact validation level is recorded per source in `source_register.json`. Exceptions are the Wave23 historical baseline pin (retained by its exact receipt hash), the 2016 eye-globe paper (paywalled full text; abstract plus indexed cost sentence retrieved), and S20 Colab signup pricing (official page is login-gated; public official snippet only). Unvalidated leads were omitted rather than converted into prices.")
    lines.append("")
    lines.append(f"Cited sources: {source_reg['counts']['sources_cited']}; revalidated public sources: {source_reg['counts']['revalidated_public_sources']}; limited-validation sources: {source_reg['counts']['limited_validation_sources']}; historical baseline pins: {source_reg['counts']['historical_baseline_pins']}.")
    lines.append("")
    lines.append("## Wave23 baseline (unchanged)")
    lines.append("")
    lines.append("| Item | USD | Scope |")
    lines.append("| --- | ---: | --- |")
    for cid in ("C001", "C002", "C003", "C004", "C005"):
        row = cost_map[cid]
        lines.append(f"| {row['item']} | {fmt(row['low'], 'USD')} | {row['caveats'][0]} |")
    lines.append("")
    lines.append("The initial three-compound observation retains the TargetMol restriction: no sales to individuals; institutional purchaser required. The all-in delivered total remains null. These prices are historical Wave23 receipt pins, not Wave26 re-quotes.")
    lines.append("")
    lines.append("## Synthesis planning")
    lines.append("")
    lines.append("| Example | Status | Amount | Unit | Source |")
    lines.append("| --- | --- | ---: | --- | --- |")
    for cid in ("C006", "C007", "C008", "C009", "C010"):
        row = cost_map[cid]
        amount = "" if row["low"] is None else fmt(row["low"], row.get("currency")) + ("" if row["low"] == row["high"] else " - " + fmt(row["high"], row.get("currency")))
        lines.append(f"| {row['item']} | {row['status']} | {amount} | {row['unit']} | {';'.join(row['source_ids']) or 'none'} |")
    lines.append("")
    lines.append("The public academic examples support a one-compound planning range of roughly $2,465-$3,664 (UNT 1-2.5 g) and a $2,985 five-step 20-50 mg example plus starting materials (UTHSC). The 24-compound $59,160-$87,936 figure is inferred arithmetic from those public examples, not a quote. Commercial step-tier and $48k-$180k library leads were not validated against a public rate card and remain quote-only.")
    lines.append("")
    lines.append("## Assay, cell and ocular benchmarks")
    lines.append("")
    lines.append("| Item | Status | Amount | Currency | Unit | Source |")
    lines.append("| --- | --- | ---: | --- | --- | --- |")
    for cid in ("C011", "C012", "C013", "C015", "C018", "C020", "C021", "C022", "C026", "C027", "C030", "C031", "C032", "C033", "C034", "C036", "C037", "C038", "C039", "C040"):
        row = cost_map[cid]
        amount = "" if row["low"] is None else fmt(row["low"], row.get("currency")) + ("" if row["low"] == row["high"] else " - " + fmt(row["high"], row.get("currency")))
        lines.append(f"| {row['item']} | {row['status']} | {amount} | {row.get('currency') or ''} | {row['unit']} | {';'.join(row['source_ids']) or 'none'} |")
    lines.append("")
    lines.append("These are public facility proxies, not BACE2-specific CRO quotes. ScienCell requires institutional and university customers; its iris pigment epithelial and iris fibroblast vials are not iris stromal melanocytes. Northwestern melanocytes are epidermal, not iris. MelanoDerm is a skin model; its JPY prices are kept separate and are not converted to USD.")
    lines.append("")
    lines.append("## Tissue and animal future costing")
    lines.append("")
    lines.append("| Item | Status | Amount | Currency | Unit | Source |")
    lines.append("| --- | --- | ---: | --- | --- | --- |")
    for cid in ("C041", "C043", "C045", "C046", "C048", "C073", "C074", "C075", "C076", "C050", "C052", "C054", "C055", "C056", "C057"):
        row = cost_map[cid]
        amount = "" if row["low"] is None else fmt(row["low"], row.get("currency"))
        lines.append(f"| {row['item']} | {row['status']} | {amount} | {row.get('currency') or ''} | {row['unit']} | {';'.join(row['source_ids']) or 'none'} |")
    lines.append("")
    lines.append("Animal work is not ready or authorized. The UNT intraocular injection ($100), PERG/VEP rat and mouse ($250 each) and greater-than-weekly IOP ($100) rates are present on the source page but deliberately excluded from the current scoped subtotal. The 2016 $400/globe figure is a historical invoice-based benchmark with itemized donor costs in the paywalled article; it is not a current eye-bank quote. Current iris-only donor tissue and custom iris stromal melanocyte isolation remain quote-only. No full animal study is designed and no all-in animal total is given.")
    lines.append("")
    lines.append("## Compute credit ledger")
    lines.append("")
    lines.append("The ledger is empty: `sessions=[]`, `purchases=[]`, `actual_usage_rows=0`, `units_purchased=0`, `units_consumed=0`. Published plan prices are recorded in the cost register only as reference plan prices, not as spend or usage. Colab does not publish runtime burn rates and does not guarantee hardware. The 15% or at least 20 unit reserve, CPU retry multiplier <= 1.15 and GPU retry multiplier <= 1.5 are internal program policy, not Google terms. The Google AI Plus $4.99/50-unit price is region-dependent and was not visible on the rendered official page; it is retained only as a caveated official indexed snippet. No runtime cost forecast is made; purchases require separate owner action.")
    lines.append("")
    lines.append("## Stage totals")
    lines.append("")
    lines.append("All-in program total: null. Currencies are never mixed and quote-only gaps are never treated as zero.")
    lines.append("")
    lines.append("| Stage total | Currency | Low | High | Additive | Gate |")
    lines.append("| --- | --- | ---: | ---: | --- | --- |")
    for currency in ("USD", "EUR", "JPY"):
        for row in stage_totals["currency_groups"][currency]:
            lines.append(f"| {row['label']} | {currency} | {fmt(row['low'], currency)} | {fmt(row['high'], currency)} | {str(row['additive']).lower()} | {row['gate']} |")
    for row in stage_totals["unpriced_stage_totals"]:
        lines.append(f"| {row['label']} | not estimated |  |  | false | {row['gate']} |")
    lines.append("")
    lines.append("## Missing-cost register")
    lines.append("")
    lines.append("| Cost ID | Item | Status |")
    lines.append("| --- | --- | --- |")
    for cid in policy["missing_cost_ids"]:
        row = cost_map[cid]
        lines.append(f"| {cid} | {row['item']} | {row['status']} |")
    lines.append("")
    lines.append("## Scientific gate (unchanged)")
    lines.append("")
    gate = policy["scientific_gate"]
    lines.append(f"Native gate cleared: `{str(gate['native_gate_cleared']).lower()}`. Unresolved structural blockers: {gate['unresolved_structural_blockers']}. Wave12 planned native configurations: {gate['wave12_planned_native_configurations']}; actual native runs: {gate['wave12_actual_native_runs']}. Eligible receptor states: {gate['eligible_receptor_states']}. Candidate promotions: {gate['candidate_promotions']}. Unified historical accounting remains 14 runs / 85 outputs / 21 tracked input pins; the additive Wave26 dossier is outside that count.")
    lines.append("")
    lines.append("## Source validation limitations")
    lines.append("")
    for limitation in source_reg["validation_limitations"]:
        lines.append(f"- {limitation}")
    lines.append("")
    lines.append("## Lead validation log")
    lines.append("")
    lines.append("| Lead | Outcome | Action |")
    lines.append("| --- | --- | --- |")
    for entry in policy["lead_validation_log"]:
        lines.append(f"| {entry['lead']} | {entry['outcome']} | {entry['action']} |")
    lines.append("")
    lines.append("## Verification")
    lines.append("")
    lines.append("Regenerate with `python3 -B analysis/run_program_cost_planning.py --out-dir analysis/program-cost-planning-run-2026-12-24`. Verify with `WAVE26_PIN=$(sha256sum analysis/program-cost-planning-run-2026-12-24/receipt.json | awk '{print $1}') && python3 -B analysis/verify_program_cost_planning.py --offline --receipt-sha256 $WAVE26_PIN --mutation-tests --json` (against the external pin in `.github/workflows/wave-analysis-checks.yml`). Mutation checks cover erased purchaser restrictions, flipped purchase/vendor/animal flags, mixed-currency sums, fabricated all-in totals, unsupported Colab spend or usage, changed historical receipt hashes and changed scientific gate values.")
    lines.append("")
    return "\n".join(lines)


def verification_metadata(policy: dict[str, Any], source_reg: dict[str, Any]) -> dict[str, Any]:
    return {
        "schema": VERIFICATION_SCHEMA,
        "wave": WAVE,
        "date": DATE,
        "access_date": DATE,
        "generator": "analysis/run_program_cost_planning.py",
        "verifier": "analysis/verify_program_cost_planning.py",
        "network_access_during_generation": False,
        "no_wall_clock_fields": True,
        "research_input": policy["research_input"],
        "source_counts": source_reg["counts"],
        "validation_limitations": source_reg["validation_limitations"],
        "deterministic_regeneration": {
            "canonical_serialization": policy["serialization"],
            "command": "python3 -B analysis/run_program_cost_planning.py --out-dir analysis/program-cost-planning-run-2026-12-24",
            "verified_by": "python3 -B analysis/verify_program_cost_planning.py --offline --receipt-sha256 $WAVE26_RECEIPT_SHA256 --mutation-tests --json",
        },
        "required_mutations": [
            "erased_purchaser_restriction",
            "flipped_purchase_flag",
            "flipped_vendor_flag",
            "flipped_animal_flag",
            "mixed_currency_stage_total",
            "fabricated_all_in_total",
            "unsupported_colab_purchase",
            "unsupported_colab_usage",
            "changed_historical_receipt_hash",
            "changed_scientific_gate",
            "removed_quote_only_gap",
            "changed_colab_cap",
            "fabricated_report_price",
            "duplicate_stage_component",
        ],
        "verification_boundaries": [
            "No generator import in the verifier's semantic checks.",
            "Policy, planning-report and receipt hashes are recomputed from bytes.",
            "Historical Wave22-25 receipt hashes are recomputed and compared to pins.",
            "The receipt pin is checked before other checks when supplied.",
            "Mutation tests run on an isolated temporary copy and must fail closed.",
        ],
    }


def build_dossier(policy_path: Path, out_dir: Path, repo_root: Path = REPO_ROOT) -> dict[str, Any]:
    policy = load_policy(policy_path)
    validate_policy(policy, repo_root)
    out_dir.mkdir(parents=True, exist_ok=True)

    stage_totals, computed = compute_stage_totals(policy)
    cost_rows = cost_register_rows(policy, computed)
    source_reg = source_register(policy)
    auth = authorization_scope(policy)
    ledger = compute_ledger(policy)
    report = report_markdown(policy, stage_totals, source_reg)
    verification = verification_metadata(policy, source_reg)

    cost_json = {
        "schema": COST_REGISTER_SCHEMA,
        "wave": WAVE,
        "date": DATE,
        "access_date": DATE,
        "currency_policy": "Native currencies retained; no FX conversion; no all-in total across currencies or quote-only gaps.",
        "rows": [
            {key: row[key] for key in COST_COLUMNS}
            for row in cost_rows
        ],
    }

    files: dict[str, bytes] = {
        "cost_register.csv": csv_bytes(cost_rows, COST_COLUMNS),
        "cost_register.json": json_bytes(cost_json),
        "source_register.json": json_bytes(source_reg),
        "stage_totals.json": json_bytes(stage_totals),
        "authorization_scope.json": json_bytes(auth),
        "compute_credit_ledger.json": json_bytes(ledger),
        "planning_report.md": (report + "\n").encode("utf-8"),
        "verification_metadata.json": json_bytes(verification),
    }

    for name, data in files.items():
        (out_dir / name).write_bytes(data)

    outputs = {
        name: {"bytes": len(data), "sha256": sha256_bytes(data)}
        for name, data in sorted(files.items())
    }

    counts = {
        "sources_cited": source_reg["counts"]["sources_cited"],
        "revalidated_public_sources": source_reg["counts"]["revalidated_public_sources"],
        "limited_validation_sources": source_reg["counts"]["limited_validation_sources"],
        "historical_baseline_pins": source_reg["counts"]["historical_baseline_pins"],
        "cost_items": len(policy["cost_items"]),
        "stage_totals": sum(len(v) for v in stage_totals["currency_groups"].values()),
        "unpriced_stage_totals": len(stage_totals["unpriced_stage_totals"]),
        "missing_cost_items": len(policy["missing_cost_ids"]),
        "quote_only_items": sum(1 for r in policy["cost_items"] if r["status"] == "quote_only"),
        "not_estimated_items": sum(1 for r in policy["cost_items"] if r["status"] == "not_estimated"),
        "observed_public_price_items": sum(1 for r in policy["cost_items"] if r["status"] == "observed_public_price"),
        "dated_planning_range_items": sum(1 for r in policy["cost_items"] if r["status"] == "dated_planning_range"),
        "inferred_arithmetic_items": sum(1 for r in policy["cost_items"] if r["status"] == "inferred_arithmetic"),
        "purchases": 0,
        "vendor_contacts": 0,
        "experiments": 0,
        "animal_work": 0,
        "colab_jobs": 0,
        "credit_purchases": 0,
        "actual_spend_usd": 0,
    }

    receipt = {
        "schema": RECEIPT_SCHEMA,
        "wave": WAVE,
        "date": DATE,
        "branch": BRANCH,
        "base_commit": BASE_COMMIT,
        "status": STATUS,
        "access_date": DATE,
        "policy": POLICY_REL,
        "policy_sha256": sha256_file(policy_path),
        "script": "analysis/run_program_cost_planning.py",
        "script_sha256": sha256_file(Path(__file__).resolve()),
        "outputs": outputs,
        "expected_file_inventory": policy["expected_file_inventory"],
        "counts": counts,
        "claim_flags": {
            "clinical": False,
            "animal_ready": False,
            "hosted_model_inference": False,
            "purchases": 0,
            "vendor_contacts": 0,
            "experiments": 0,
            "animal_work": 0,
            "colab_jobs": 0,
            "credit_purchases": 0,
            "actual_spend_usd": 0,
        },
        "scientific_gate": policy["scientific_gate"],
        "historical_preservation": {
            "preserved_unchanged": True,
            "pins": policy["historical_pins"],
            "unified_historical_counts_unchanged": True,
        },
        "research_input": policy["research_input"],
        "authorization": policy["authorization_scope"],
        "deterministic_regeneration": verification["deterministic_regeneration"],
        "verification_metadata": {
            "path": "verification_metadata.json",
            "sha256": outputs["verification_metadata.json"]["sha256"],
        },
        "limitations": source_reg["validation_limitations"],
    }
    receipt_bytes = json_bytes(receipt)
    (out_dir / "receipt.json").write_bytes(receipt_bytes)
    return receipt


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Generate the Wave 26 program cost planning dossier.")
    parser.add_argument("--policy", type=Path, default=REPO_ROOT / POLICY_REL)
    parser.add_argument("--out-dir", type=Path, default=REPO_ROOT / DEFAULT_OUT_REL)
    parser.add_argument("--repo-root", type=Path, default=REPO_ROOT)
    args = parser.parse_args(argv)
    receipt = build_dossier(args.policy, args.out_dir, args.repo_root)
    print(json.dumps({
        "ok": True,
        "status": receipt["status"],
        "outputs": sorted(receipt["outputs"]),
        "counts": receipt["counts"],
    }, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
