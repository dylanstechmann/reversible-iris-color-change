#!/usr/bin/env python3
"""Independent offline verifier for the additive Wave 26 program cost planning dossier.

The verifier imports neither the generator nor any network client. It recomputes
the policy invariants, stage-total arithmetic, source counts, claims, historical
hashes and output hashes, and can regenerate the dossier in an isolated temporary
directory to compare bytes. Mutation mode tampers with a temporary copy and must
fail closed on every required mutation.
"""
from __future__ import annotations

import argparse
import copy
import csv
import hashlib
import io
import json
import re
import shutil
import subprocess
import sys
import tempfile
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

ANALYSIS_DIR = Path(__file__).resolve().parent
if str(ANALYSIS_DIR) not in sys.path:
    sys.path.insert(0, str(ANALYSIS_DIR))
from wave_common import offline_guard
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
POLICY_REL = "analysis/program-cost-planning-policy.json"
SCRIPT_REL = "analysis/run_program_cost_planning.py"
DEFAULT_DOSSIER_REL = "analysis/program-cost-planning-run-2026-12-24"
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
WORKFLOW_REL = ".github/workflows/wave-analysis-checks.yml"
ANALYSIS_README_REL = "analysis/README.md"

TRUSTED_POLICY_SHA256 = "73aa60c9c0d544e1e8af7fef568f31f805a8e850eadae8860dad8509ebc17dbc"
TRUSTED_RECEIPT_SHA256 = "b4ff856d1537edfd58e2b348430d733509120b061e991a446deabde33a7f7975"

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
HEX64 = re.compile(r"^[0-9a-f]{64}$")


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def json_bytes(obj: Any) -> bytes:
    return (json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=False) + "\n").encode("utf-8")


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


def strict_json_load(path: Path) -> Any:
    def reject(token: str) -> Any:
        raise ValueError(f"non-finite JSON constant: {token}")

    def unique(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for key, value in pairs:
            if key in out:
                raise ValueError(f"duplicate JSON key: {key}")
            out[key] = value
        return out

    text = path.read_text(encoding="utf-8")
    return json.loads(text, parse_constant=reject, object_pairs_hook=unique)


def add(errors: list[str], condition: bool, message: str) -> None:
    if not condition:
        errors.append(message)


def load_policy(repo_root: Path) -> tuple[dict[str, Any], list[str]]:
    errors: list[str] = []
    path = repo_root / POLICY_REL
    add(errors, path.is_file(), f"missing policy: {POLICY_REL}")
    if not path.is_file():
        return {}, errors
    try:
        policy = strict_json_load(path)
    except Exception as exc:
        return {}, [f"policy JSON invalid: {exc}"]
    add(errors, isinstance(policy, dict), "policy must be an object")
    return policy if isinstance(policy, dict) else {}, errors


def validate_policy(policy: dict[str, Any], repo_root: Path, check_trusted_pin: bool = True) -> list[str]:
    errors: list[str] = []
    add(errors, policy.get("schema") == "reversible-iris-color-change/program-cost-planning-policy/1", "policy schema")
    add(errors, policy.get("wave") == WAVE, "wave")
    add(errors, policy.get("date") == DATE, "date")
    add(errors, policy.get("branch") == BRANCH, "branch")
    add(errors, policy.get("base_commit") == BASE_COMMIT, "base commit")
    add(errors, policy.get("status") == STATUS, "status")
    add(errors, policy.get("access_date") == DATE, "access date")
    add(errors, isinstance(policy.get("planning_report_sha256"), str) and bool(HEX64.match(policy.get("planning_report_sha256", ""))), "planning report pin format")
    if check_trusted_pin:
        add(errors, sha256_file(repo_root / POLICY_REL) == TRUSTED_POLICY_SHA256, "trusted policy hash")

    research = policy.get("research_input", {})
    add(errors, research.get("total_reviewed_result_slots") == 836, "research slots total")
    add(errors, sum(int(research.get(k, 0)) for k in (
        "synthesis_procurement_result_slots", "biochemical_cellular_result_slots",
        "tissue_animal_result_slots", "colab_result_slots",
    )) == 836, "research slots sum")
    add(errors, research.get("treated_as_leads_only") is True, "leads-only flag")
    add(errors, research.get("source") == "orchestrator_provided_four_research_agent_summaries", "research source attribution")

    auth = policy.get("authorization_scope", {})
    for key in (
        "institutional_requirements_ignored_for_planning_only",
        "institutional_requirements_remain_relevant_for_execution",
        "vendor_purchaser_restrictions_remain_in_force",
        "colab_compute_credits_authorized",
        "scientific_gate_unchanged",
    ):
        add(errors, auth.get(key) is True, f"authorization {key}")
    for key in (
        "colab_credit_purchase_authorized", "colab_actual_usage_authorized_in_this_wave",
        "automatic_vendor_action_authorized", "external_order_authorized",
        "vendor_contact_authorized", "purchase_authorized", "contract_authorized",
        "tissue_acquisition_authorized", "irb_submission_authorized",
        "iacuc_submission_authorized", "wet_lab_authorized", "animal_work_authorized",
        "scientific_gate_bypass_authorized", "hosted_model_inference_authorized",
        "clinical_claim_authorized", "animal_ready",
    ):
        add(errors, auth.get(key) is False, f"authorization {key}")
    add(errors, auth.get("colab_compute_credits_authorized_for") == ["future_computational_work"], "colab scope")
    add(errors, auth.get("claim_flags") == {"clinical": False, "animal_ready": False, "hosted_model_inference": False}, "claim flags")
    add(errors, auth.get("action_counts", {}).get("actual_spend_usd") == 0, "zero spend")
    for key in ("purchases", "vendor_contacts", "experiments", "animal_work", "colab_jobs", "credit_purchases"):
        add(errors, auth.get("action_counts", {}).get(key) == 0, f"zero {key}")
    add(errors, auth.get("institutional_requirements_ignored_for") == ["planning", "computational_design", "cost_research"], "planning-only scope")
    add(errors, auth.get("institutional_requirements_remain_relevant_for") == ["execution", "purchasing", "vendor_orders", "tissue_acquisition", "IRB", "IACUC", "wet_lab", "animal_work"], "execution scope")

    gate = policy.get("scientific_gate", {})
    add(errors, gate.get("native_gate_cleared") is False, "native gate")
    add(errors, gate.get("unresolved_structural_blockers") == 19, "19 blockers")
    add(errors, gate.get("wave12_planned_native_configurations") == 80, "80 planned")
    add(errors, gate.get("wave12_actual_native_runs") == 0, "0 actual")
    add(errors, gate.get("eligible_receptor_states") == 0, "0 eligible")
    add(errors, gate.get("candidate_promotions") == 0, "0 promotions")
    add(errors, gate.get("unified_historical_counts") == {"runs": 14, "outputs": 85, "tracked_input_pins": 21}, "unified 14/85/21")
    add(errors, gate.get("scientific_gate_unchanged") is True, "gate unchanged")

    historical = policy.get("historical_pins", {})
    add(errors, len(historical) >= 6, "historical pins")
    for key, pin in historical.items():
        path = repo_root / pin.get("path", "")
        add(errors, path.is_file(), f"historical path {key}")
        if path.is_file():
            add(errors, sha256_file(path) == pin.get("sha256"), f"historical hash {key}")
            add(errors, bool(HEX64.match(pin.get("sha256", ""))), f"historical hash format {key}")

    sources = policy.get("sources", [])
    add(errors, len(sources) >= 20, "source count")
    seen_sources: set[str] = set()
    for src in sources:
        sid = src.get("source_id")
        add(errors, isinstance(sid, str) and sid not in seen_sources, f"unique source id {sid}")
        seen_sources.add(sid)
        add(errors, isinstance(src.get("title"), str) and bool(src.get("title")), f"source title {sid}")
        url = src.get("url")
        add(errors, isinstance(url, str) and (url.startswith("https://") or url.startswith("analysis/")), f"source url {sid}")
        add(errors, src.get("access_date") in {"2026-12-22", DATE}, f"source access date {sid}")
        add(errors, src.get("validation_status") in {
            "historical_receipt_pinned", "validated_public_page", "validated_public_pdf",
            "validated_public_abstract_plus_indexed_fulltext_snippet",
            "validated_official_page_search_snippet", "validated_official_page",
        }, f"source status {sid}")
        add(errors, isinstance(src.get("evidence_quote"), str) and len(src.get("evidence_quote", "")) > 20, f"source quote {sid}")

    cost_items = policy.get("cost_items", [])
    add(errors, len(cost_items) >= 50, "cost item count")
    seen_costs: set[str] = set()
    for row in cost_items:
        cid = row.get("cost_id")
        add(errors, isinstance(cid, str) and cid not in seen_costs, f"unique cost id {cid}")
        seen_costs.add(cid)
        status = row.get("status")
        add(errors, status in STATUSES, f"status {cid}")
        add(errors, row.get("included_in_all_in") is False, f"no all-in flag {cid}")
        if status in PRICED:
            add(errors, row.get("currency") in {"USD", "EUR", "JPY"}, f"currency {cid}")
            add(errors, isinstance(row.get("low"), (int, float)) and isinstance(row.get("high"), (int, float)), f"amounts {cid}")
            add(errors, dec(row["low"]) <= dec(row["high"]), f"low<=high {cid}")
            add(errors, bool(row.get("source_ids")), f"source ids {cid}")
            for sid in row.get("source_ids", []):
                add(errors, sid in seen_sources, f"source ref {cid} {sid}")
        else:
            add(errors, row.get("low") is None and row.get("high") is None, f"unpriced amount {cid}")
            add(errors, row.get("currency") is None, f"unpriced currency {cid}")
        add(errors, isinstance(row.get("purchaser_restriction"), str) and len(row.get("purchaser_restriction", "")) > 10, f"purchaser restriction {cid}")

    stage_specs = policy.get("stage_total_specs", [])
    add(errors, len(stage_specs) >= 20, "stage total count")
    seen_stage: dict[str, dict[str, Any]] = {}
    cost_map = {row["cost_id"]: row for row in cost_items}
    for spec in stage_specs:
        sid = spec.get("stage_total_id")
        add(errors, isinstance(sid, str) and sid not in seen_stage, f"unique stage id {sid}")
        add(errors, spec.get("all_in") is False, f"stage all-in false {sid}")
        add(errors, spec.get("execution_authorized") is False, f"stage execution false {sid}")
        kind = spec.get("kind")
        add(errors, kind in {
            "subtotal", "range_envelope", "inferred_arithmetic", "unit_times_count",
            "fixed_plus_unit", "not_estimated",
        }, f"stage kind {sid}")
        if kind == "range_envelope" and spec.get("component_stage_totals"):
            refs = list(spec.get("components", []))
            add(errors, bool(refs), f"stage component refs {sid}")
            add(errors, len(refs) == len(set(refs)), f"stage component duplicate {sid}")
            for ref in refs:
                add(errors, ref != sid, f"stage-total self reference {sid}")
                add(errors, ref in seen_stage, f"stage-total ref order {sid} {ref}")
                ref_spec = seen_stage.get(ref)
                if ref_spec is not None:
                    add(errors, ref_spec.get("kind") != "not_estimated", f"stage-total not_estimated component {sid} {ref}")
                    add(errors, ref_spec.get("currency") == spec.get("currency"), f"stage-total currency mismatch {sid} {ref}")
        else:
            refs: list[str] = list(spec.get("components", []))
            refs += list(spec.get("base_components", []))
            if spec.get("unit_component"):
                refs.append(spec["unit_component"])
            if spec.get("fixed_components"):
                refs += list(spec["fixed_components"])
            add(errors, len(refs) == len(set(refs)), f"stage component duplicate {sid}")
            for ref in refs:
                add(errors, ref in cost_map, f"stage ref {sid} {ref}")
            if kind != "not_estimated":
                for ref in refs:
                    item = cost_map.get(ref, {})
                    add(errors, item.get("status") in PRICED, f"stage priced ref {sid} {ref}")
                    add(errors, item.get("currency") == spec.get("currency"), f"stage currency ref {sid} {ref}")
        if kind != "not_estimated":
            add(errors, spec.get("currency") in {"USD", "EUR", "JPY"}, f"stage currency {sid}")
        if isinstance(sid, str) and sid not in seen_stage:
            seen_stage[sid] = spec

    missing = policy.get("missing_cost_ids", [])
    add(errors, len(missing) >= 8, "missing cost register")
    for cid in missing:
        add(errors, cid in cost_map, f"missing cost ref {cid}")
        add(errors, cost_map.get(cid, {}).get("status") in {"quote_only", "not_estimated"}, f"missing cost status {cid}")

    caps = policy.get("compute_credit_caps", {})
    add(errors, caps.get("reserve_fraction") == 0.15, "reserve fraction")
    add(errors, caps.get("reserve_min_units") == 20, "reserve min")
    add(errors, caps.get("cpu_retry_multiplier_max") == 1.15, "cpu retry cap")
    add(errors, caps.get("gpu_retry_multiplier_max") == 1.5, "gpu retry cap")
    add(errors, caps.get("runtime_cost_forecast_allowed") is False, "no runtime forecast")
    add(errors, caps.get("hardware_guaranteed") is False, "hardware not guaranteed")
    add(errors, caps.get("actual_usage_rows") == 0, "no usage rows")
    add(errors, caps.get("purchases") == 0, "no credit purchases")
    add(errors, caps.get("caps_status") == "internal_program_policy_not_google_terms", "internal caps status")
    add(errors, caps.get("reserve_and_retry_caps_are_internal_program_policy") is True, "internal caps flag")
    add(errors, caps.get("not_google_terms") is True, "not Google terms flag")
    return errors


def expected_stage_totals(policy: dict[str, Any]) -> dict[str, Any]:
    cost_map = {row["cost_id"]: row for row in policy["cost_items"]}
    computed: dict[str, dict[str, Any]] = {}
    groups: dict[str, list[dict[str, Any]]] = {"USD": [], "EUR": [], "JPY": []}
    unpriced: list[dict[str, Any]] = []
    for spec in policy["stage_total_specs"]:
        sid = spec["stage_total_id"]
        currency = spec.get("currency")
        kind = spec["kind"]
        if kind == "not_estimated":
            row = {
                "stage_total_id": sid, "stage": spec["stage"], "label": spec["label"],
                "kind": kind, "currency": None, "low": None, "high": None,
                "additive": False, "all_in": False, "execution_authorized": False,
                "gate": spec["gate"], "included_cost_ids": [], "included_stage_total_ids": [],
                "basis": "Explicit not-estimated gap; not treated as zero.",
                "caveats": list(spec.get("caveats", [])),
            }
            unpriced.append(row)
            computed[sid] = row
            continue
        low: Decimal
        high: Decimal
        included_costs: list[str] = []
        included_stage_totals: list[str] = []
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
            "stage_total_id": sid, "stage": spec["stage"], "label": spec["label"],
            "kind": kind, "currency": currency, "low": money(low, currency), "high": money(high, currency),
            "additive": kind in {"subtotal", "unit_times_count", "fixed_plus_unit"},
            "all_in": False, "execution_authorized": False, "gate": spec["gate"],
            "included_cost_ids": included_costs, "included_stage_total_ids": included_stage_totals,
            "basis": basis, "caveats": list(spec.get("caveats", [])),
        }
        groups[currency].append(row)
        computed[sid] = row
    return {
        "schema": STAGE_TOTALS_SCHEMA, "wave": WAVE, "date": DATE, "access_date": DATE,
        "currency_groups": groups, "unpriced_stage_totals": unpriced,
        "all_in_program_total": None,
        "all_in_program_total_reason": "No all-in total is reported: currencies are not converted, alternative scopes are not added, and quote-only or not-estimated gaps (tax, duty, consumables, labor, repeats, BACE-specific assay development, custom iris isolation, current donor tissue and animal study specifics) remain unpriced.",
        "forbidden_sums": {
            "usd_plus_eur": False, "usd_plus_jpy": False, "quote_only_as_zero": False,
            "alternative_subtotals_added": False, "runtime_cost_forecast": False,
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


def expected_cost_rows(policy: dict[str, Any], stage_totals: dict[str, Any]) -> list[dict[str, str]]:
    stage_index: dict[str, list[str]] = {}
    for rows in stage_totals["currency_groups"].values():
        for row in rows:
            for cid in row.get("included_cost_ids", []):
                stage_index.setdefault(cid, []).append(row["stage_total_id"])
    rows: list[dict[str, str]] = []
    for item in policy["cost_items"]:
        rows.append({
            "cost_id": item["cost_id"], "stage": item["stage"], "category": item["category"],
            "item": item["item"], "status": item["status"], "currency": item.get("currency") or "",
            "low": "" if item.get("low") is None else fmt_plain(item["low"], item.get("currency")),
            "high": "" if item.get("high") is None else fmt_plain(item["high"], item.get("currency")),
            "unit": item["unit"], "price_year": "" if item.get("price_year") is None else item["price_year"],
            "source_ids": ";".join(item.get("source_ids", [])),
            "purchaser_restriction": item["purchaser_restriction"],
            "included_in_stage_total": "true" if item["cost_id"] in stage_index else "false",
            "stage_total_ids": ";".join(stage_index.get(item["cost_id"], [])),
            "caveats": " | ".join(item.get("caveats", [])),
        })
    return rows


def expected_cost_json(policy: dict[str, Any], stage_totals: dict[str, Any]) -> dict[str, Any]:
    rows = expected_cost_rows(policy, stage_totals)
    return {
        "schema": COST_REGISTER_SCHEMA, "wave": WAVE, "date": DATE, "access_date": DATE,
        "currency_policy": "Native currencies retained; no FX conversion; no all-in total across currencies or quote-only gaps.",
        "rows": [{key: row[key] for key in COST_COLUMNS} for row in rows],
    }


def csv_bytes(rows: list[dict[str, Any]], columns: list[str]) -> bytes:
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=columns, lineterminator="\n", extrasaction="ignore")
    writer.writeheader()
    for row in rows:
        writer.writerow({key: row.get(key, "") for key in columns})
    return buf.getvalue().encode("utf-8")


def expected_source_register(policy: dict[str, Any]) -> dict[str, Any]:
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
        "schema": SOURCE_REGISTER_SCHEMA, "wave": WAVE, "date": DATE, "access_date": DATE,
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


def expected_authorization(policy: dict[str, Any]) -> dict[str, Any]:
    auth = dict(policy["authorization_scope"])
    auth.update({
        "schema": AUTH_SCHEMA, "wave": WAVE, "date": DATE, "access_date": DATE,
        "authorization_change": "Institutional approval is ignored for planning/computational design/cost research only; it remains relevant to execution. Google Colab compute credits are authorized for future computational work.",
        "planning_only": True, "execution_authorized": False, "purchases": 0,
        "actual_spend_usd": 0, "vendor_contacts": 0, "experiments": 0,
        "animal_work": 0, "colab_jobs": 0, "credit_purchases": 0,
        "external_orders": 0, "automatic_vendor_action": False,
        "native_gate_unchanged": True, "clinical": False, "animal_ready": False,
        "hosted_model_inference": False, "no_automatic_vendor_action_or_external_order": True,
        "vendor_purchaser_restrictions_remain_in_force": True,
    })
    return auth


def expected_ledger(policy: dict[str, Any]) -> dict[str, Any]:
    caps = dict(policy["compute_credit_caps"])
    return {
        "schema": COMPUTE_LEDGER_SCHEMA, "wave": WAVE, "date": DATE, "as_of": DATE, "currency": "USD",
        "authorization": {
            "colab_compute_credits_authorized": True, "authorized_for": ["future_computational_work"],
            "credit_purchase_authorized": False, "actual_usage_authorized_in_this_wave": False,
            "actual_purchase_made": False, "no_runtime_cost_forecast": True, "hardware_not_guaranteed": True,
        },
        "sessions": [], "purchases": [], "actual_usage_rows": 0,
        "units_purchased": 0, "units_consumed": 0, "balance_units": None, "caps": caps,
        "rules": {
            "units_first": True, "measured_balance_delta_required": True,
            "reserve_fraction": 0.15, "reserve_min_units": 20,
            "cpu_retry_multiplier_max": 1.15, "gpu_retry_multiplier_max": 1.5,
            "runtime_cost_forecast_allowed": False, "hardware_guaranteed": False,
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


def expected_verification(policy: dict[str, Any], source_reg: dict[str, Any]) -> dict[str, Any]:
    return {
        "schema": VERIFICATION_SCHEMA, "wave": WAVE, "date": DATE, "access_date": DATE,
        "generator": SCRIPT_REL, "verifier": "analysis/verify_program_cost_planning.py",
        "network_access_during_generation": False, "no_wall_clock_fields": True,
        "research_input": policy["research_input"], "source_counts": source_reg["counts"],
        "validation_limitations": source_reg["validation_limitations"],
        "deterministic_regeneration": {
            "canonical_serialization": policy["serialization"],
            "command": "python3 -B analysis/run_program_cost_planning.py --out-dir analysis/program-cost-planning-run-2026-12-24",
            "verified_by": "python3 -B analysis/verify_program_cost_planning.py --offline --receipt-sha256 $WAVE26_RECEIPT_SHA256 --mutation-tests --json",
        },
        "required_mutations": [
            "erased_purchaser_restriction", "flipped_purchase_flag", "flipped_vendor_flag",
            "flipped_animal_flag", "mixed_currency_stage_total", "fabricated_all_in_total",
            "unsupported_colab_purchase", "unsupported_colab_usage",
            "changed_historical_receipt_hash", "changed_scientific_gate",
            "removed_quote_only_gap", "changed_colab_cap", "fabricated_report_price",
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


def expected_receipt(policy: dict[str, Any], repo_root: Path, dossier: Path) -> dict[str, Any]:
    outputs = {
        name: {"bytes": (dossier / name).stat().st_size, "sha256": sha256_file(dossier / name)}
        for name in policy["expected_file_inventory"] if name != "receipt.json"
    }
    stage_totals = expected_stage_totals(policy)
    source_reg = expected_source_register(policy)
    verification = expected_verification(policy, source_reg)
    return {
        "schema": RECEIPT_SCHEMA, "wave": WAVE, "date": DATE, "branch": BRANCH,
        "base_commit": BASE_COMMIT, "status": STATUS, "access_date": DATE,
        "policy": POLICY_REL, "policy_sha256": sha256_file(repo_root / POLICY_REL),
        "script": SCRIPT_REL, "script_sha256": sha256_file(repo_root / SCRIPT_REL),
        "outputs": outputs, "expected_file_inventory": policy["expected_file_inventory"],
        "counts": {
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
            "purchases": 0, "vendor_contacts": 0, "experiments": 0, "animal_work": 0,
            "colab_jobs": 0, "credit_purchases": 0, "actual_spend_usd": 0,
        },
        "claim_flags": {
            "clinical": False, "animal_ready": False, "hosted_model_inference": False,
            "purchases": 0, "vendor_contacts": 0, "experiments": 0, "animal_work": 0,
            "colab_jobs": 0, "credit_purchases": 0, "actual_spend_usd": 0,
        },
        "scientific_gate": policy["scientific_gate"],
        "historical_preservation": {
            "preserved_unchanged": True, "pins": policy["historical_pins"],
            "unified_historical_counts_unchanged": True,
        },
        "research_input": policy["research_input"],
        "authorization": policy["authorization_scope"],
        "deterministic_regeneration": verification["deterministic_regeneration"],
        "verification_metadata": {"path": "verification_metadata.json", "sha256": outputs["verification_metadata.json"]["sha256"]},
        "limitations": source_reg["validation_limitations"],
    }


def verify_claims_and_no_all_in(dossier: Path, policy: dict[str, Any], errors: list[str]) -> None:
    auth = strict_json_load(dossier / "authorization_scope.json")
    ledger = strict_json_load(dossier / "compute_credit_ledger.json")
    stages = strict_json_load(dossier / "stage_totals.json")
    receipt = strict_json_load(dossier / "receipt.json")
    report = (dossier / "planning_report.md").read_text(encoding="utf-8")
    cost_json = strict_json_load(dossier / "cost_register.json")

    add(errors, auth.get("clinical") is False, "clinical flag")
    add(errors, auth.get("animal_ready") is False, "animal_ready flag")
    add(errors, auth.get("hosted_model_inference") is False, "hosted inference flag")
    add(errors, auth.get("purchases") == 0 and auth.get("vendor_contacts") == 0 and auth.get("experiments") == 0 and auth.get("animal_work") == 0, "zero action counts")
    add(errors, auth.get("actual_spend_usd") == 0, "zero actual spend")
    add(errors, auth.get("institutional_requirements_ignored_for_planning_only") is True, "planning-only authorization")
    add(errors, auth.get("institutional_requirements_remain_relevant_for_execution") is True, "execution relevance")
    add(errors, auth.get("vendor_purchaser_restrictions_remain_in_force") is True, "purchaser restrictions")
    add(errors, auth.get("no_automatic_vendor_action_or_external_order") is True, "no automatic vendor action")
    add(errors, auth.get("colab_compute_credits_authorized") is True, "colab authorization")
    add(errors, auth.get("colab_credit_purchase_authorized") is False, "no colab credit purchase")

    add(errors, ledger.get("sessions") == [], "ledger sessions empty")
    add(errors, ledger.get("purchases") == [], "ledger purchases empty")
    add(errors, ledger.get("actual_usage_rows") == 0 and ledger.get("units_purchased") == 0 and ledger.get("units_consumed") == 0, "ledger zero usage")
    add(errors, ledger.get("caps", {}).get("reserve_fraction") == 0.15, "reserve fraction in ledger")
    add(errors, ledger.get("caps", {}).get("cpu_retry_multiplier_max") == 1.15, "cpu retry cap in ledger")
    add(errors, ledger.get("caps", {}).get("gpu_retry_multiplier_max") == 1.5, "gpu retry cap in ledger")
    add(errors, ledger.get("caps", {}).get("runtime_cost_forecast_allowed") is False, "no runtime forecast in ledger")

    add(errors, stages.get("all_in_program_total") is None, "all-in program total must be null")
    add(errors, stages.get("near_term_view", {}).get("all_in_total") is None, "near-term all-in must be null")
    add(errors, stages.get("full_program_view", {}).get("all_in_total") is None, "full-program all-in must be null")
    add(errors, all(row.get("all_in") is False for rows in stages.get("currency_groups", {}).values() for row in rows), "no stage all-in")
    add(errors, all(row.get("execution_authorized") is False for rows in stages.get("currency_groups", {}).values() for row in rows), "no execution authorization")
    for currency, rows in stages.get("currency_groups", {}).items():
        add(errors, currency in {"USD", "EUR", "JPY"}, f"stage currency group {currency}")
        for row in rows:
            add(errors, row.get("currency") == currency, f"stage row currency {row.get('stage_total_id')}")
            add(errors, isinstance(row.get("low"), (int, float)) and isinstance(row.get("high"), (int, float)), f"stage row amount {row.get('stage_total_id')}")
            add(errors, dec(row["low"]) <= dec(row["high"]), f"stage row range {row.get('stage_total_id')}")

    quote_only = [r for r in cost_json["rows"] if r["status"] == "quote_only"]
    not_estimated = [r for r in cost_json["rows"] if r["status"] == "not_estimated"]
    add(errors, len(quote_only) >= 5, "quote-only gap count")
    add(errors, len(not_estimated) >= 5, "not-estimated gap count")
    for row in quote_only + not_estimated:
        add(errors, row["low"] == "" and row["high"] == "", f"unpriced row has amount {row['cost_id']}")
        add(errors, row["currency"] == "", f"unpriced row has currency {row['cost_id']}")

    add(errors, "No purchases, vendor contacts, experiments, animal work, Colab jobs, credit purchases, or external orders were made." in report, "report no-action sentence")
    add(errors, "institutional purchaser required" in report, "report purchaser restriction")
    add(errors, "All-in program total: null" in report, "report all-in null")
    add(errors, "clinical=false" in report and "animal_ready=false" in report and "hosted_model_inference=false" in report, "report claim flags")
    add(errors, "native gate is unchanged" in report, "report native gate")
    add(errors, "USD, EUR and JPY remain separate" in report, "report currency separation")
    add(errors, "no fx conversion" in report.lower(), "report no FX conversion")

    gate = receipt.get("scientific_gate", {})
    add(errors, gate == policy["scientific_gate"], "receipt scientific gate")
    add(errors, receipt.get("counts", {}).get("purchases") == 0, "receipt purchases zero")
    add(errors, receipt.get("claim_flags", {}).get("animal_ready") is False, "receipt animal flag")
    add(errors, receipt.get("claim_flags", {}).get("clinical") is False, "receipt clinical flag")
    add(errors, receipt.get("claim_flags", {}).get("hosted_model_inference") is False, "receipt hosted flag")


def verify_release_files(repo_root: Path, errors: list[str]) -> None:
    workflow = repo_root / WORKFLOW_REL
    readme = repo_root / ANALYSIS_README_REL
    add(errors, workflow.is_file(), f"missing {WORKFLOW_REL}")
    add(errors, readme.is_file(), f"missing {ANALYSIS_README_REL}")
    if workflow.is_file():
        text = workflow.read_text(encoding="utf-8")
        add(errors, BRANCH in text, "workflow missing Wave26 branch")
        verify_line = (
            f"python -B analysis/verify_program_cost_planning.py --offline "
            f"--receipt-sha256 {TRUSTED_RECEIPT_SHA256} --mutation-tests --json"
        )
        test_line = "python -B -m unittest analysis.test_program_cost_planning -v"
        add(errors, verify_line in text, "workflow missing exact Wave26 verifier step with trusted receipt pin and --mutation-tests")
        add(errors, test_line in text, "workflow missing exact Wave26 focused-test step")
    if readme.is_file():
        text = readme.read_text(encoding="utf-8")
        add(errors, "Wave 26" in text or "Wave26" in text, "analysis README missing Wave 26 entry")


def verify_dossier(
    repo_root: Path,
    dossier: Path,
    expected_receipt_sha: str | None = None,
    check_regeneration: bool = True,
    check_release_pins: bool = True,
    check_trusted_policy: bool = True,
) -> dict[str, Any]:
    errors: list[str] = []
    checks: dict[str, Any] = {}
    policy, policy_errors = load_policy(repo_root)
    errors.extend(policy_errors)
    if not policy:
        return {"ok": False, "errors": errors, "checks": checks}

    if expected_receipt_sha:
        receipt_path = dossier / "receipt.json"
        add(errors, receipt_path.is_file(), "missing receipt")
        if receipt_path.is_file():
            add(errors, sha256_file(receipt_path) == expected_receipt_sha, "receipt pin mismatch")

    errors.extend(validate_policy(policy, repo_root, check_trusted_pin=check_trusted_policy))
    checks["policy"] = "ok" if not errors else "errors"

    expected_files = set(policy["expected_file_inventory"])
    actual_files = {p.name for p in dossier.iterdir() if p.is_file()} if dossier.is_dir() else set()
    add(errors, actual_files == expected_files, f"file inventory mismatch: {sorted(actual_files ^ expected_files)}")

    report_path = dossier / "planning_report.md"
    add(errors, report_path.is_file(), "missing planning_report.md")
    if report_path.is_file():
        add(errors, sha256_file(report_path) == policy.get("planning_report_sha256"), "planning report hash pin")

    try:
        receipt = strict_json_load(dossier / "receipt.json")
    except Exception as exc:
        errors.append(f"receipt invalid: {exc}")
        return {"ok": False, "errors": errors, "checks": checks}
    add(errors, receipt.get("schema") == RECEIPT_SCHEMA, "receipt schema")
    add(errors, receipt.get("wave") == WAVE, "receipt wave")
    add(errors, receipt.get("date") == DATE, "receipt date")
    add(errors, receipt.get("branch") == BRANCH, "receipt branch")
    add(errors, receipt.get("base_commit") == BASE_COMMIT, "receipt base commit")
    add(errors, receipt.get("status") == STATUS, "receipt status")
    add(errors, receipt.get("policy") == POLICY_REL, "receipt policy path")
    add(errors, receipt.get("policy_sha256") == sha256_file(repo_root / POLICY_REL), "receipt policy hash")
    add(errors, receipt.get("script") == SCRIPT_REL, "receipt script path")
    add(errors, receipt.get("script_sha256") == sha256_file(repo_root / SCRIPT_REL), "receipt script hash")

    historical = receipt.get("historical_preservation", {})
    add(errors, historical.get("preserved_unchanged") is True, "receipt historical preservation flag")
    add(errors, historical.get("pins") == policy["historical_pins"], "receipt historical pins")
    for key, pin in policy["historical_pins"].items():
        path = repo_root / pin["path"]
        add(errors, path.is_file(), f"historical path {key}")
        if path.is_file():
            add(errors, sha256_file(path) == pin["sha256"], f"historical file hash {key}")

    stage_totals = expected_stage_totals(policy)
    cost_json = expected_cost_json(policy, stage_totals)
    cost_rows = expected_cost_rows(policy, stage_totals)
    source_reg = expected_source_register(policy)
    auth = expected_authorization(policy)
    ledger = expected_ledger(policy)
    verification = expected_verification(policy, source_reg)

    for name, expected in (
        ("cost_register.json", cost_json),
        ("stage_totals.json", stage_totals),
        ("source_register.json", source_reg),
        ("authorization_scope.json", auth),
        ("compute_credit_ledger.json", ledger),
        ("verification_metadata.json", verification),
    ):
        try:
            actual = strict_json_load(dossier / name)
        except Exception as exc:
            errors.append(f"{name} invalid: {exc}")
            continue
        add(errors, actual == expected, f"{name} content mismatch")

    expected_csv = csv_bytes(cost_rows, COST_COLUMNS)
    add(errors, (dossier / "cost_register.csv").read_bytes() == expected_csv, "cost_register.csv mismatch")

    expected_outputs = {
        name: {"bytes": (dossier / name).stat().st_size, "sha256": sha256_file(dossier / name)}
        for name in policy["expected_file_inventory"] if name != "receipt.json"
    }
    add(errors, receipt.get("outputs") == expected_outputs, "receipt output hashes")
    add(errors, receipt.get("expected_file_inventory") == policy["expected_file_inventory"], "receipt inventory")

    expected_receipt_obj = expected_receipt(policy, repo_root, dossier)
    add(errors, receipt == expected_receipt_obj, "receipt content mismatch")

    verify_claims_and_no_all_in(dossier, policy, errors)
    if check_release_pins:
        verify_release_files(repo_root, errors)

    if check_regeneration:
        regen_errors = verify_deterministic_regeneration(repo_root, dossier)
        errors.extend(regen_errors)

    checks.update({
        "receipt_pin_checked": bool(expected_receipt_sha),
        "files": len(actual_files),
        "sources": len(policy["sources"]),
        "cost_items": len(policy["cost_items"]),
        "stage_totals": sum(len(v) for v in stage_totals["currency_groups"].values()),
        "unpriced_stage_totals": len(stage_totals["unpriced_stage_totals"]),
        "quote_only_items": sum(1 for r in policy["cost_items"] if r["status"] == "quote_only"),
        "not_estimated_items": sum(1 for r in policy["cost_items"] if r["status"] == "not_estimated"),
        "all_in_program_total": stage_totals["all_in_program_total"],
        "regeneration_checked": check_regeneration,
    })
    return {"ok": not errors, "errors": errors, "checks": checks}


def verify_deterministic_regeneration(repo_root: Path, dossier: Path) -> list[str]:
    errors: list[str] = []
    with tempfile.TemporaryDirectory(prefix="wave26-regen-") as tmp:
        out = Path(tmp) / "dossier"
        cmd = [sys.executable, "-B", str(repo_root / SCRIPT_REL), "--repo-root", str(repo_root), "--out-dir", str(out)]
        try:
            proc = subprocess.run(cmd, cwd=repo_root, capture_output=True, text=True, timeout=120)
        except subprocess.TimeoutExpired as exc:
            return [f"regeneration timed out after {exc.timeout}s"]
        if proc.returncode != 0:
            return [f"regeneration failed: {proc.stderr.strip()[:500]}"]
        names = sorted(p.name for p in dossier.iterdir() if p.is_file())
        for name in names:
            if not (out / name).is_file():
                errors.append(f"regeneration missing {name}")
                continue
            if (out / name).read_bytes() != (dossier / name).read_bytes():
                errors.append(f"regeneration byte mismatch: {name}")
    return errors


def _replace_text(path: Path, old: str, new: str) -> None:
    text = path.read_text(encoding="utf-8")
    if old not in text:
        raise AssertionError(f"mutation pattern not found in {path}: {old[:80]!r}")
    path.write_text(text.replace(old, new), encoding="utf-8")


def _mutate_json(path: Path, mutator: Any) -> None:
    data = strict_json_load(path)
    mutator(data)
    path.write_bytes(json_bytes(data))


def _refresh_receipt_hashes(dossier: Path) -> None:
    receipt_path = dossier / "receipt.json"
    receipt = strict_json_load(receipt_path)
    for name, info in receipt.get("outputs", {}).items():
        path = dossier / name
        if path.is_file():
            info["bytes"] = path.stat().st_size
            info["sha256"] = sha256_file(path)
    receipt_path.write_bytes(json_bytes(receipt))


def _mutate_and_check(
    repo_root: Path,
    dossier: Path,
    name: str,
    mutate: Any,
    expected_token: str,
) -> dict[str, Any]:
    with tempfile.TemporaryDirectory(prefix=f"wave26-mut-{name}-") as tmp:
        copy = Path(tmp) / "dossier"
        shutil.copytree(dossier, copy)
        try:
            mutate(copy)
            _refresh_receipt_hashes(copy)
        except Exception as exc:
            return {
                "name": name,
                "detected": False,
                "error_count": 1,
                "expected_token": expected_token,
                "first_errors": [f"mutation setup failed: {type(exc).__name__}: {exc}"],
            }
        try:
            result = verify_dossier(
                repo_root, copy, expected_receipt_sha=None, check_regeneration=False,
                check_release_pins=False, check_trusted_policy=False,
            )
        except Exception as exc:
            return {
                "name": name,
                "detected": False,
                "error_count": 1,
                "expected_token": expected_token,
                "first_errors": [f"verifier raised unexpectedly: {type(exc).__name__}: {exc}"],
            }
        matched = any(expected_token in err for err in result["errors"])
        return {
            "name": name,
            "detected": bool((not result["ok"]) and matched),
            "error_count": len(result["errors"]),
            "expected_token": expected_token,
            "first_errors": result["errors"][:6],
        }


def _policy_mutation_case(repo_root: Path, name: str, mutate_policy: Any, expected_token: str) -> dict[str, Any]:
    policy, load_errors = load_policy(repo_root)
    if load_errors or not policy:
        return {"name": name, "detected": False, "error_count": len(load_errors), "expected_token": expected_token, "first_errors": load_errors[:4]}
    mutated = copy.deepcopy(policy)
    mutate_policy(mutated)
    errors = validate_policy(mutated, repo_root, check_trusted_pin=False)
    detected = any(expected_token in error for error in errors)
    return {
        "name": name,
        "detected": detected,
        "error_count": len(errors),
        "expected_token": expected_token,
        "first_errors": [error for error in errors if expected_token in error][:4] or errors[:4],
    }


def _duplicate_stage_component_case(repo_root: Path) -> dict[str, Any]:
    policy, load_errors = load_policy(repo_root)
    if load_errors or not policy:
        return {"name": "duplicate_stage_component", "detected": False, "error_count": len(load_errors), "first_errors": load_errors[:4]}
    mutated = copy.deepcopy(policy)
    for spec in mutated.get("stage_total_specs", []):
        if spec.get("stage_total_id") == "ST01":
            spec.setdefault("components", []).append("C001")
            break
    errors = validate_policy(mutated, repo_root, check_trusted_pin=False)
    detected = any("stage component duplicate" in error for error in errors)
    return {
        "name": "duplicate_stage_component",
        "detected": detected,
        "error_count": len(errors),
        "first_errors": [error for error in errors if "stage component duplicate" in error][:4] or errors[:4],
    }


def run_mutation_tests(repo_root: Path = REPO_ROOT, dossier: Path | None = None) -> dict[str, Any]:
    dossier = dossier or repo_root / DEFAULT_DOSSIER_REL
    baseline = verify_dossier(
        repo_root, dossier, expected_receipt_sha=None, check_regeneration=False,
        check_release_pins=False, check_trusted_policy=True,
    )
    if not baseline["ok"]:
        return {
            "schema": "reversible-iris-color-change/program-cost-mutation-results/1",
            "all_passed": False,
            "baseline_ok": False,
            "skip_reason": "Baseline verification failed; mutation cases were not executed.",
            "baseline_errors": baseline["errors"][:10],
            "cases": [],
        }

    def erase_purchaser(copy: Path) -> None:
        _replace_text(copy / "planning_report.md", "institutional purchaser required", "no purchaser restriction")

    def flip_purchase(copy: Path) -> None:
        def m(d: dict) -> None:
            d["counts"]["purchases"] = 1
        _mutate_json(copy / "receipt.json", m)

    def flip_vendor(copy: Path) -> None:
        def m(d: dict) -> None:
            d["vendor_contacts"] = 1
        _mutate_json(copy / "authorization_scope.json", m)

    def flip_animal(copy: Path) -> None:
        def m(d: dict) -> None:
            d["claim_flags"]["animal_ready"] = True
        _mutate_json(copy / "receipt.json", m)

    def mixed_currency(copy: Path) -> None:
        def m(d: dict) -> None:
            d["currency_groups"]["USD"][0]["currency"] = "EUR"
        _mutate_json(copy / "stage_totals.json", m)

    def fabricated_all_in(copy: Path) -> None:
        def m(d: dict) -> None:
            d["all_in_program_total"] = 123456.78
        _mutate_json(copy / "stage_totals.json", m)

    def colab_purchase(copy: Path) -> None:
        def m(d: dict) -> None:
            d["units_purchased"] = 100
            d["purchases"] = [{"plan": "payg_100cu", "units": 100}]
        _mutate_json(copy / "compute_credit_ledger.json", m)

    def colab_usage(copy: Path) -> None:
        def m(d: dict) -> None:
            d["units_consumed"] = 5
            d["actual_usage_rows"] = 1
            d["sessions"] = [{"session_id": "unsupported", "units": 5}]
        _mutate_json(copy / "compute_credit_ledger.json", m)

    def historical_hash(copy: Path) -> None:
        def m(d: dict) -> None:
            d["historical_preservation"]["pins"]["wave25_receipt"]["sha256"] = "0" * 64
        _mutate_json(copy / "receipt.json", m)

    def scientific_gate(copy: Path) -> None:
        def m(d: dict) -> None:
            d["scientific_gate"]["unresolved_structural_blockers"] = 18
        _mutate_json(copy / "receipt.json", m)

    def remove_quote_gap(copy: Path) -> None:
        def m(d: dict) -> None:
            changed = 0
            for row in d["rows"]:
                if row["status"] == "quote_only":
                    row["status"] = "observed_public_price"
                    row["low"] = "0.00"
                    row["high"] = "0.00"
                    row["currency"] = "USD"
                    changed += 1
                    if changed >= 2:
                        break
            if changed < 2:
                raise AssertionError("fewer than 2 quote_only rows found")
        _mutate_json(copy / "cost_register.json", m)

    def colab_cap(copy: Path) -> None:
        def m(d: dict) -> None:
            d["caps"]["cpu_retry_multiplier_max"] = 2.0
        _mutate_json(copy / "compute_credit_ledger.json", m)

    def access_date(copy: Path) -> None:
        def m(d: dict) -> None:
            d["sources"][0]["access_date"] = "2026-12-23"
        _mutate_json(copy / "source_register.json", m)

    def source_url(copy: Path) -> None:
        def m(d: dict) -> None:
            d["sources"][0]["url"] = "https://example.com/not-a-source"
        _mutate_json(copy / "source_register.json", m)

    def report_claim(copy: Path) -> None:
        _replace_text(copy / "planning_report.md", "No purchases, vendor contacts", "Purchases and vendor contacts were made, and no purchases, vendor contacts")

    def fabricated_report_price(copy: Path) -> None:
        _replace_text(copy / "planning_report.md", "312.00", "999.00")

    mutations = [
        ("erased_purchaser_restriction", erase_purchaser, "report purchaser restriction"),
        ("flipped_purchase_flag", flip_purchase, "receipt purchases zero"),
        ("flipped_vendor_flag", flip_vendor, "zero action counts"),
        ("flipped_animal_flag", flip_animal, "receipt animal flag"),
        ("mixed_currency_stage_total", mixed_currency, "stage row currency"),
        ("fabricated_all_in_total", fabricated_all_in, "all-in program total must be null"),
        ("unsupported_colab_purchase", colab_purchase, "ledger purchases empty"),
        ("unsupported_colab_usage", colab_usage, "ledger sessions empty"),
        ("changed_historical_receipt_hash", historical_hash, "receipt historical pins"),
        ("changed_scientific_gate", scientific_gate, "receipt scientific gate"),
        ("removed_quote_only_gap", remove_quote_gap, "quote-only gap count"),
        ("changed_colab_cap", colab_cap, "cpu retry cap in ledger"),
        ("changed_source_access_date", access_date, "source_register.json content mismatch"),
        ("changed_source_url", source_url, "source_register.json content mismatch"),
        ("changed_no_action_sentence", report_claim, "report no-action sentence"),
        ("fabricated_report_price", fabricated_report_price, "planning report hash pin"),
    ]
    cases = [_mutate_and_check(repo_root, dossier, name, mutate, token) for name, mutate, token in mutations]
    cases.append(_duplicate_stage_component_case(repo_root))

    def _self_ref_stage(p: dict[str, Any]) -> None:
        p["stage_total_specs"].append({
            "stage_total_id": "ST_SELF_TEST",
            "stage": "test",
            "label": "self ref",
            "kind": "range_envelope",
            "component_stage_totals": True,
            "components": ["ST_SELF_TEST"],
            "currency": "USD",
            "all_in": False,
            "execution_authorized": False,
        })

    def _mixed_currency_stage_envelope(p: dict[str, Any]) -> None:
        usd_id = next(s["stage_total_id"] for s in p["stage_total_specs"] if s.get("currency") == "USD" and s.get("kind") != "not_estimated")
        eur_id = next(s["stage_total_id"] for s in p["stage_total_specs"] if s.get("currency") == "EUR" and s.get("kind") != "not_estimated")
        p["stage_total_specs"].append({
            "stage_total_id": "ST_MIX_TEST",
            "stage": "test",
            "label": "mixed currency",
            "kind": "range_envelope",
            "component_stage_totals": True,
            "components": [usd_id, eur_id],
            "currency": "USD",
            "all_in": False,
            "execution_authorized": False,
        })

    def _not_estimated_stage_component(p: dict[str, Any]) -> None:
        ne_id = next(s["stage_total_id"] for s in p["stage_total_specs"] if s.get("kind") == "not_estimated")
        p["stage_total_specs"].append({
            "stage_total_id": "ST_NE_TEST",
            "stage": "test",
            "label": "not estimated component",
            "kind": "range_envelope",
            "component_stage_totals": True,
            "components": [ne_id],
            "currency": "USD",
            "all_in": False,
            "execution_authorized": False,
        })

    cases.append(_policy_mutation_case(repo_root, "self_referencing_stage_total", _self_ref_stage, "stage-total self reference"))
    cases.append(_policy_mutation_case(repo_root, "cross_currency_stage_envelope", _mixed_currency_stage_envelope, "stage-total currency mismatch"))
    cases.append(_policy_mutation_case(repo_root, "not_estimated_stage_component", _not_estimated_stage_component, "stage-total not_estimated component"))
    return {
        "schema": "reversible-iris-color-change/program-cost-mutation-results/1",
        "all_passed": all(case["detected"] for case in cases),
        "baseline_ok": True,
        "case_count": len(cases),
        "cases": cases,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Verify the Wave 26 program cost planning dossier offline.")
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--receipt-sha256", default=None)
    parser.add_argument("--json", action="store_true", dest="as_json")
    parser.add_argument("--mutation-tests", action="store_true")
    parser.add_argument("--repo-root", type=Path, default=REPO_ROOT)
    parser.add_argument("--dossier", type=Path, default=None)
    parser.add_argument("--skip-regeneration", action="store_true")
    parser.add_argument("--skip-release-pins", action="store_true")
    args = parser.parse_args(argv)
    dossier = args.dossier or (args.repo_root / DEFAULT_DOSSIER_REL)

    expected = args.receipt_sha256
    if expected is None and TRUSTED_RECEIPT_SHA256 != "__RECEIPT_SHA256__":
        expected = TRUSTED_RECEIPT_SHA256

    guard = offline_guard() if args.offline else None
    if guard is not None:
        guard.__enter__()
    try:
        result = verify_dossier(
            args.repo_root, dossier, expected_receipt_sha=expected,
            check_regeneration=not args.skip_regeneration,
            check_release_pins=not args.skip_release_pins,
        )
        if args.mutation_tests:
            mutation_results = run_mutation_tests(args.repo_root, dossier)
            result["mutation_results"] = mutation_results
            result["ok"] = bool(result["ok"] and mutation_results["all_passed"])
    finally:
        if guard is not None:
            guard.__exit__(None, None, None)

    if args.as_json:
        print(json.dumps(result, indent=2, sort_keys=True))
    else:
        print("OK" if result["ok"] else "FAILED")
        for error in result["errors"]:
            print(f"- {error}")
        if args.mutation_tests:
            mr = result["mutation_results"]
            print(f"mutations: {sum(1 for c in mr['cases'] if c['detected'])}/{mr.get('case_count', 0)} detected")
            for case in mr["cases"]:
                print(f"  {'PASS' if case['detected'] else 'FAIL'} {case['name']}: {case['first_errors'][:2]}")
    return 0 if result["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
