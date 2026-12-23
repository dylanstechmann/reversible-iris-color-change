#!/usr/bin/env python3
"""Emit the settlement-001 ocular-evidence boundary summary and contribution JSON.

Combines read-only verification of pinned iris-color-without-contacts artifacts:
1. Paired-washout archive verification and reporting invariants
   (via analysis/verify_artifacts.py and analysis/export_desk_receipt.py),
2. Fail-closed per-scenario strata reporting audit
   (via analysis/audit_strata_reporting.py),
3. Declared-versus-reported scenario coverage check
   (via analysis/audit_scenario_coverage.py), and
4. Exact SHA-256 pinning of research/evidence-gap-matrix.md and
   examples/settlement-001/scenario.json (read-only, never mutated).

Builds a deterministic ocular-evidence boundary summary
(`iris-color-without-contacts/ocular-evidence-boundary-summary/1`) and consumes
it to emit a canonical `settlement-contribution/1` JSON artifact for the
`medical-research` zone (`iris-color-without-contacts`).

All physical settlement resources remain honestly `not_assessed` (`null`, never
imputed). This is an AI-assisted personal hobby and learning prototype for
non-clinical evidence auditing only; no clinical, medical, therapeutic,
wet-lab, or habitation readiness is claimed. BG-001..015 remain UNRESOLVED and
sustainability remains `not_assessed`.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent
REPO_ROOT = ROOT.parent

if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from audit_scenario_coverage import (  # noqa: E402
    ScenarioCoverageAuditError,
    audit_scenario_coverage_files,
    serialize_audit as serialize_coverage_audit,
)
from audit_strata_reporting import (  # noqa: E402
    DEFAULT_FIXTURE,
    _is_forbidden_key,
)
from export_desk_receipt import (  # noqa: E402
    DEFAULT_ASSUMPTIONS,
    DEFAULT_EVIDENCE_GAP_MATRIX,
    DEFAULT_PAIRED_WASHOUT_DIR,
    PINNED_EVIDENCE_GAP_MATRIX_SHA256,
    DeskReceiptError,
    build_desk_receipt,
    serialize_receipt,
)

SCENARIO_SCHEMA = "settlement-scenario/1"
CONTRIBUTION_SCHEMA = "settlement-contribution/1"
BOUNDARY_SUMMARY_SCHEMA = "iris-color-without-contacts/ocular-evidence-boundary-summary/1"

REPO_NAME = "iris-color-without-contacts"
ZONE_ID = "medical-research"

DEFAULT_SCENARIO_PATH = REPO_ROOT / "examples" / "settlement-001" / "scenario.json"
DEFAULT_CONTRIBUTION_PATH = REPO_ROOT / "examples" / "settlement-001" / "contribution.json"

PINNED_SCENARIO_SHA256 = (
    "7f0afd3e4553a3ba2560fba8256aba6ba68c4c8fb0c75b495e51cb2317f73e00"
)
PINNED_SCENARIO_BYTES = 6432
PINNED_PAIRED_RECEIPT_SHA256 = (
    "1d148ac8e49a084824f42fedce94dfd74e1d621ce5d569e12329999ada575082"
)

CANONICAL_RESOURCES: tuple[str, ...] = (
    "electricity_kwh_per_day",
    "water_l_per_day",
    "floor_area_m2",
    "crew_hours_per_day",
    "robot_hours_per_day",
    "drone_flight_minutes_per_day",
    "oxygen_kg_per_day",
    "consumables_kg_per_day",
    "food_kcal_per_day",
)

REQUIRED_CONTRIBUTION_KEYS = frozenset(
    {
        "schema",
        "scenario_id",
        "scenario_sha256",
        "repo",
        "zone_id",
        "site",
        "synthetic",
        "resources",
        "services",
        "dependencies",
        "gates",
        "generated_by",
    }
)
REQUIRED_RESOURCE_KEYS = frozenset(
    {"resource", "direction", "value", "status", "basis", "source_ref"}
)
REQUIRED_SERVICE_KEYS = frozenset(
    {"service_id", "direction", "counterpart_zone", "status", "description"}
)
REQUIRED_DEPENDENCY_KEYS = frozenset({"on_repo", "reason"})

VALID_RESOURCE_DIRECTIONS = frozenset({"demand", "supply"})
VALID_RESOURCE_STATUSES = frozenset({"derived", "declared_assumption", "not_assessed"})
VALID_SERVICE_DIRECTIONS = frozenset({"provides", "needs"})
VALID_SERVICE_STATUSES = frozenset(
    {"derived", "declared_assumption", "not_assessed", "evidence_only", "planned"}
)
EXTENSION_SERVICE_RE = re.compile(r"^x_[a-z0-9]+(?:_[a-z0-9]+)*$")
SHA256_RE = re.compile(r"^[0-9a-f]{64}$")

GENERATED_BY_COMMAND = (
    "python3 -B analysis/settlement_contribution.py "
    "--scenario examples/settlement-001/scenario.json "
    "--out examples/settlement-001/contribution.json"
)


class SettlementContributionError(ValueError):
    """Raised when scenario parsing, boundary verification, or contribution checks fail."""


def canonical_json_bytes(obj: Any) -> bytes:
    """Encode obj as canonical UTF-8 LF JSON (sorted keys, 2-space indent)."""
    text = json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False) + "\n"
    return text.encode("utf-8")


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _is_nonempty_str(value: Any) -> bool:
    return isinstance(value, str) and bool(value.strip())


def _is_valid_nonnegative_number(value: Any) -> bool:
    return (
        isinstance(value, (int, float))
        and not isinstance(value, bool)
        and math.isfinite(value)
        and value >= 0
    )


def _find_forbidden_keys(value: Any, path: str = "root") -> list[str]:
    violations: list[str] = []
    if isinstance(value, dict):
        for key, child in value.items():
            if isinstance(key, str) and _is_forbidden_key(key):
                violations.append(f"{path}.{key}")
            violations.extend(_find_forbidden_keys(child, f"{path}.{key}"))
    elif isinstance(value, list):
        for idx, child in enumerate(value):
            violations.extend(_find_forbidden_keys(child, f"{path}[{idx}]"))
    return violations


def load_strict_json_bytes(raw: bytes, label: str = "<bytes>") -> Any:
    """Parse UTF-8 JSON bytes strictly, rejecting duplicate keys and non-finite constants."""
    def _no_duplicate_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        result: dict[str, Any] = {}
        for key, value in pairs:
            if key in result:
                raise SettlementContributionError(f"{label}: duplicate JSON object key {key!r}")
            result[key] = value
        return result

    def _no_nonfinite_constant(token: str) -> Any:
        raise SettlementContributionError(
            f"{label}: non-finite JSON constant not allowed: {token}"
        )

    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise SettlementContributionError(f"{label}: invalid UTF-8: {exc}") from exc
    try:
        return json.loads(
            text,
            object_pairs_hook=_no_duplicate_keys,
            parse_constant=_no_nonfinite_constant,
        )
    except SettlementContributionError:
        raise
    except json.JSONDecodeError as exc:
        raise SettlementContributionError(f"{label}: invalid JSON: {exc}") from exc


def load_strict_scenario(
    scenario_path: Path = DEFAULT_SCENARIO_PATH,
    *,
    expected_scenario_sha256: str | None = PINNED_SCENARIO_SHA256,
) -> tuple[dict[str, Any], str]:
    """Load, hash, and strictly validate a vendored settlement-scenario/1 file."""
    if not scenario_path.is_file():
        raise SettlementContributionError(f"Scenario file does not exist: {scenario_path}")
    raw = scenario_path.read_bytes()
    actual_sha = sha256_bytes(raw)
    if expected_scenario_sha256 is not None:
        if not isinstance(expected_scenario_sha256, str) or not SHA256_RE.match(
            expected_scenario_sha256
        ):
            raise SettlementContributionError(
                "expected_scenario_sha256 must be a 64-character lowercase hex string"
            )
        if actual_sha != expected_scenario_sha256:
            raise SettlementContributionError(
                f"Scenario SHA-256 mismatch for {scenario_path}: "
                f"observed {actual_sha}, expected {expected_scenario_sha256}"
            )

    obj = load_strict_json_bytes(raw, label=str(scenario_path))
    if not isinstance(obj, dict):
        raise SettlementContributionError(f"{scenario_path}: root must be a JSON object")

    required_keys = {
        "schema",
        "scenario_id",
        "synthetic",
        "disclaimer",
        "horizon_days",
        "sites",
        "default_site",
        "population",
        "resources",
        "zones",
        "services",
    }
    missing = sorted(required_keys - set(obj.keys()))
    if missing:
        raise SettlementContributionError(
            f"{scenario_path}: missing required scenario keys: {', '.join(missing)}"
        )
    if obj.get("schema") != SCENARIO_SCHEMA:
        raise SettlementContributionError(
            f"{scenario_path}: schema must be {SCENARIO_SCHEMA!r}, got {obj.get('schema')!r}"
        )
    if not _is_nonempty_str(obj.get("scenario_id")):
        raise SettlementContributionError(f"{scenario_path}: scenario_id must be a non-empty string")
    if obj.get("synthetic") is not True:
        raise SettlementContributionError(f"{scenario_path}: synthetic must be JSON true")
    if not _is_nonempty_str(obj.get("disclaimer")):
        raise SettlementContributionError(f"{scenario_path}: disclaimer must be a non-empty string")

    sites = obj.get("sites")
    if (
        not isinstance(sites, list)
        or not sites
        or not all(_is_nonempty_str(s) for s in sites)
        or len(set(sites)) != len(sites)
    ):
        raise SettlementContributionError(f"{scenario_path}: sites must be a non-empty unique list")
    if obj.get("default_site") not in sites:
        raise SettlementContributionError(f"{scenario_path}: default_site must be listed in sites")

    resources = obj.get("resources")
    if (
        not isinstance(resources, list)
        or not all(_is_nonempty_str(r) for r in resources)
        or len(set(resources)) != len(resources)
    ):
        raise SettlementContributionError(
            f"{scenario_path}: resources must be a list of unique non-empty strings"
        )
    missing_canon = [r for r in CANONICAL_RESOURCES if r not in resources]
    if missing_canon:
        raise SettlementContributionError(
            f"{scenario_path}: missing canonical resources: {', '.join(missing_canon)}"
        )

    zones = obj.get("zones")
    if not isinstance(zones, list) or not zones:
        raise SettlementContributionError(f"{scenario_path}: zones must be a non-empty list")
    zone_map: dict[str, set[str]] = {}
    for idx, zone in enumerate(zones):
        if not isinstance(zone, dict) or not _is_nonempty_str(zone.get("zone_id")):
            raise SettlementContributionError(
                f"{scenario_path}: zones[{idx}] must be an object with non-empty zone_id"
            )
        zid = zone["zone_id"]
        if zid in zone_map:
            raise SettlementContributionError(f"{scenario_path}: duplicate zone_id {zid!r}")
        repos = zone.get("repos")
        if not isinstance(repos, list) or not repos or not all(_is_nonempty_str(r) for r in repos):
            raise SettlementContributionError(
                f"{scenario_path}: zones[{idx}].repos must be a non-empty list of strings"
            )
        zone_map[zid] = set(repos)

    if ZONE_ID not in zone_map or REPO_NAME not in zone_map[ZONE_ID]:
        raise SettlementContributionError(
            f"{scenario_path}: expected repo {REPO_NAME!r} declared under zone {ZONE_ID!r}"
        )

    services = obj.get("services")
    if not isinstance(services, list) or not services:
        raise SettlementContributionError(f"{scenario_path}: services must be a non-empty list")
    service_ids: set[str] = set()
    for idx, svc in enumerate(services):
        if not isinstance(svc, dict) or not _is_nonempty_str(svc.get("service_id")):
            raise SettlementContributionError(
                f"{scenario_path}: services[{idx}] must be an object with non-empty service_id"
            )
        sid = svc["service_id"]
        if sid in service_ids:
            raise SettlementContributionError(f"{scenario_path}: duplicate service_id {sid!r}")
        service_ids.add(sid)

    for required_sid in (
        "ocular_pharmacology_evidence",
        "evidence_desk",
        "power_and_water_utilities",
    ):
        if required_sid not in service_ids:
            raise SettlementContributionError(
                f"{scenario_path}: missing required canonical service {required_sid!r}"
            )

    return obj, actual_sha


def build_ocular_evidence_boundary_summary(
    *,
    paired_washout_dir: Path = DEFAULT_PAIRED_WASHOUT_DIR,
    assumptions_path: Path = DEFAULT_ASSUMPTIONS,
    strata_fixture_path: Path = DEFAULT_FIXTURE,
    evidence_gap_matrix_path: Path = DEFAULT_EVIDENCE_GAP_MATRIX,
    expected_gap_matrix_sha256: str | None = PINNED_EVIDENCE_GAP_MATRIX_SHA256,
    expected_paired_receipt_sha256: str | None = PINNED_PAIRED_RECEIPT_SHA256,
) -> dict[str, Any]:
    """Pull verified strata counts and artifact pin status into a deterministic summary.

    Reads pinned artifacts strictly read-only via existing analysis verifiers and
    fails closed if any hash pin, mandatory isotope readout, non-pooling rule, or
    non-clinical boundary invariant is violated.
    """
    try:
        desk_receipt = build_desk_receipt(
            paired_washout_dir=paired_washout_dir,
            assumptions_path=assumptions_path,
            strata_fixture_path=strata_fixture_path,
            evidence_gap_matrix_path=evidence_gap_matrix_path,
            expected_gap_matrix_sha256=expected_gap_matrix_sha256,
            expected_paired_receipt_sha256=expected_paired_receipt_sha256,
        )
    except (DeskReceiptError, OSError, ValueError) as exc:
        raise SettlementContributionError(
            f"Read-only desk receipt verification failed: {exc}"
        ) from exc

    results_path = paired_washout_dir / "results.json"
    try:
        coverage_audit = audit_scenario_coverage_files(
            assumptions_path=assumptions_path,
            results_path=results_path,
        )
    except (ScenarioCoverageAuditError, OSError, ValueError) as exc:
        raise SettlementContributionError(
            f"Read-only scenario coverage audit failed: {exc}"
        ) from exc

    # Fail closed on guardrail invariants from the verified receipt and coverage audit
    guardrails = desk_receipt["guardrails"]
    if guardrails.get("human_intervention_authorized") is not False:
        raise SettlementContributionError("Guardrail violation: human_intervention_authorized must be false")
    if guardrails.get("owner_wet_lab_gates_pending") is not True:
        raise SettlementContributionError("Guardrail violation: owner_wet_lab_gates_pending must be true")
    if guardrails.get("isotope_readout_mandatory") is not True:
        raise SettlementContributionError("Guardrail violation: isotope_readout_mandatory must be true")
    if guardrails.get("isotope_readout_field") != "old_fraction":
        raise SettlementContributionError("Guardrail violation: isotope_readout_field must be 'old_fraction'")
    if guardrails.get("pooled_statistics_reported") is not False:
        raise SettlementContributionError("Guardrail violation: pooled statistics cannot be reported")
    if guardrails.get("wilson_intervals_reported") is not False:
        raise SettlementContributionError("Guardrail violation: Wilson intervals cannot be reported")
    if guardrails.get("scientific_review") != "not_established_by_this_tool":
        raise SettlementContributionError(
            "Guardrail violation: scientific_review must remain 'not_established_by_this_tool'"
        )
    if coverage_audit.get("scenario_set_match") is not True:
        raise SettlementContributionError(
            "Scenario coverage invariant failed: declared and reported scenario sets disagree"
        )
    if (
        coverage_audit.get("isotope_readout_field") != "old_fraction"
        or not all(
            row.get("old_fraction_present_in_every_readout") is True
            for row in coverage_audit.get("per_scenario_counts", [])
        )
    ):
        raise SettlementContributionError(
            "Scenario coverage invariant failed: mandatory old_fraction readout not retained"
        )
    if (
        coverage_audit.get("descriptive_per_scenario_only") is not True
        or coverage_audit.get("pooled_statistics_allowed") is not False
        or coverage_audit.get("confirmatory_claim_allowed") is not False
    ):
        raise SettlementContributionError(
            "Scenario coverage invariant failed: non-pooled descriptive boundary flags violated"
        )

    desk_receipt_bytes = serialize_receipt(desk_receipt).encode("utf-8")
    coverage_audit_bytes = serialize_coverage_audit(coverage_audit).encode("utf-8")

    strata_block = desk_receipt["descriptive_per_scenario_counts"]["strata_reporting_audit"]
    strata_per_scenario: list[dict[str, Any]] = []
    for row in strata_block["per_scenario_counts"]:
        counts = row["counts"]
        strata_per_scenario.append(
            {
                "scenario_id": row["scenario_id"],
                "compound_arm": row["compound_arm"],
                "evaluable": counts["evaluable"],
                "unevaluable": counts["unevaluable"],
                "missing": counts["missing"],
                "total_strata_records": counts["total_strata_records"],
                "unevaluable_exclusion_reasons": dict(row["unevaluable_exclusion_reasons"]),
                "missing_reasons": dict(row["missing_reasons"]),
            }
        )

    paired_per_scenario: list[dict[str, Any]] = []
    for row in desk_receipt["descriptive_per_scenario_counts"]["paired_washout_scenarios"]:
        paired_per_scenario.append(
            {
                "scenario_id": row["scenario_id"],
                "true_synthetic_ratio": row["true_synthetic_ratio"],
                "pairs_in_any_design": row["pairs_in_any_design"],
                "observed_pairs_by_design": dict(row["observed_pairs_by_design"]),
                "shared_evaluable_pairs": row["shared_evaluable_pairs"],
                "unevaluable_within_shared_pairs": row["unevaluable_within_shared_pairs"],
            }
        )

    input_pins = desk_receipt["input_pins"]
    artifact_pins = {
        "evidence_gap_matrix_path": input_pins["evidence_gap_matrix_path"],
        "evidence_gap_matrix_sha256": input_pins["evidence_gap_matrix_sha256"],
        "paired_washout_run_dir": input_pins["paired_washout_run_dir"],
        "paired_washout_receipt_sha256": input_pins["paired_washout_receipt_sha256"],
        "paired_washout_results_sha256": input_pins["paired_washout_results_sha256"],
        "paired_washout_assumptions_sha256": input_pins["paired_washout_assumptions_sha256"],
        "strata_fixture_path": input_pins["strata_fixture_path"],
        "strata_fixture_sha256": input_pins["strata_fixture_sha256"],
        "desk_receipt_sha256": sha256_bytes(desk_receipt_bytes),
        "scenario_coverage_audit_sha256": sha256_bytes(coverage_audit_bytes),
    }

    paired_ver = desk_receipt["paired_washout_verification"]
    verification_status = {
        "paired_washout_outputs_verified": paired_ver["outputs_verified"],
        "paired_washout_sources_verified": paired_ver["sources_verified"],
        "paired_washout_assumptions_verified": paired_ver["assumptions_verified"],
        "paired_washout_scenario_count": paired_ver["scenario_count"],
        "declared_vs_reported_scenarios_match": coverage_audit["scenario_set_match"],
        "old_fraction_readouts_checked": coverage_audit["old_fraction_readouts_checked"],
        "strata_scenario_count": strata_block["scenario_count"],
        "evidence_gap_matrix_pin_verified": True,
    }

    boundary_gates = [
        (
            "AI-assisted personal hobby and learning prototype; all settlement-001 entries "
            "and iris washout/strata fixtures are synthetic and illustrative."
        ),
        (
            "Non-clinical ocular pharmacology evidence auditing only: no clinical, medical, "
            "ocular-delivery, or therapeutic claims; human_intervention_authorized=false."
        ),
        (
            "All owner wet-lab, facility-quote, sourcing, and feasibility-verdict gates "
            "(G1-G5, G7; M1-M6) remain pending (owner_wet_lab_gates_pending=true; "
            "scientific_review=not_established_by_this_tool)."
        ),
        (
            "Mandatory isotope old/new readout (old_fraction) must be retained in every "
            "candidate design; strata and paired-washout counts remain descriptive per "
            "scenario only (no cross-scenario pooling, no Wilson intervals, missing strata "
            "never coerced to zero)."
        ),
        (
            "Robot custody scope remains restricted to "
            "evidence_and_inert_barcode_logistics_only; all 9 physical settlement resources "
            "remain honestly not_assessed (null, never imputed)."
        ),
        (
            "BG-001..015 remain UNRESOLVED and sustainability remains not_assessed across "
            "settlement-001."
        ),
        (
            "Read-only provenance pins verified without mutation: "
            f"{artifact_pins['evidence_gap_matrix_path']} "
            f"(sha256={artifact_pins['evidence_gap_matrix_sha256']}), "
            f"{artifact_pins['paired_washout_run_dir']}/receipt.json "
            f"(sha256={artifact_pins['paired_washout_receipt_sha256']}), and "
            f"{artifact_pins['strata_fixture_path']} "
            f"(sha256={artifact_pins['strata_fixture_sha256']})."
        ),
    ]

    summary: dict[str, Any] = {
        "schema": BOUNDARY_SUMMARY_SCHEMA,
        "project": REPO_NAME,
        "synthetic_only": True,
        "artifact_pins": artifact_pins,
        "verification_status": verification_status,
        "strata_per_scenario": strata_per_scenario,
        "paired_washout_per_scenario": paired_per_scenario,
        "count_semantics": (
            "descriptive_per_scenario_only_missing_not_coerced_to_zero_"
            "no_scenario_pooling_no_wilson_intervals"
        ),
        "boundaries": {
            "non_clinical_evidence_only": True,
            "human_intervention_authorized": False,
            "owner_wet_lab_gates_pending": True,
            "isotope_readout_mandatory": True,
            "isotope_readout_field": "old_fraction",
            "descriptive_per_scenario_only": True,
            "cross_scenario_pooling_disallowed": True,
            "interval_inference_disallowed": True,
            "physical_settlement_resources_assessed": False,
            "sustainability": "not_assessed",
            "bg_gates_status": "BG-001..015 UNRESOLVED",
            "scientific_review": "not_established_by_this_tool",
            "robot_custody_scope": "evidence_and_inert_barcode_logistics_only",
        },
        "boundary_gates": boundary_gates,
    }

    forbidden = _find_forbidden_keys(summary, "boundary_summary")
    if forbidden:
        raise SettlementContributionError(
            "Internal invariant violation: forbidden reporting keys in boundary summary: "
            + ", ".join(sorted(forbidden))
        )
    return summary


def validate_contribution_contract(
    contribution: dict[str, Any],
    scenario: dict[str, Any],
    expected_scenario_sha256: str,
) -> list[str]:
    """Validate a settlement-contribution/1 object against the canonical contract."""
    errors: list[str] = []
    if not isinstance(contribution, dict):
        return ["contribution root must be a JSON object"]

    keys = set(contribution.keys())
    missing = sorted(REQUIRED_CONTRIBUTION_KEYS - keys)
    extra = sorted(keys - REQUIRED_CONTRIBUTION_KEYS)
    if missing:
        errors.append(f"missing required top-level keys: {', '.join(missing)}")
    if extra:
        errors.append(f"unexpected top-level keys: {', '.join(extra)}")

    if contribution.get("schema") != CONTRIBUTION_SCHEMA:
        errors.append(f"schema must be {CONTRIBUTION_SCHEMA!r}")
    if contribution.get("scenario_id") != scenario["scenario_id"]:
        errors.append(f"scenario_id must be {scenario['scenario_id']!r}")
    if contribution.get("scenario_sha256") != expected_scenario_sha256:
        errors.append("scenario_sha256 mismatch")
    if contribution.get("synthetic") is not True:
        errors.append("synthetic must be boolean true")

    zone_map = {z["zone_id"]: set(z["repos"]) for z in scenario["zones"]}
    zone_id = contribution.get("zone_id")
    repo = contribution.get("repo")
    if zone_id not in zone_map:
        errors.append(f"zone_id {zone_id!r} not in scenario.zones")
    elif repo not in zone_map[zone_id]:
        errors.append(f"repo {repo!r} not listed under zone {zone_id!r}")

    if contribution.get("site") not in scenario["sites"]:
        errors.append(f"site {contribution.get('site')!r} not in scenario.sites")
    if not _is_nonempty_str(contribution.get("generated_by")):
        errors.append("generated_by must be a non-empty string")

    canonical_resources = list(scenario["resources"])
    canonical_resource_set = set(canonical_resources)
    resources = contribution.get("resources")
    seen_resources: set[str] = set()
    seen_pairs: set[tuple[str, str]] = set()
    if not isinstance(resources, list):
        errors.append("resources must be a list")
    else:
        for idx, entry in enumerate(resources):
            prefix = f"resources[{idx}]"
            if not isinstance(entry, dict) or set(entry.keys()) != REQUIRED_RESOURCE_KEYS:
                errors.append(f"{prefix} must have exact keys {sorted(REQUIRED_RESOURCE_KEYS)}")
                continue
            res = entry["resource"]
            direction = entry["direction"]
            status = entry["status"]
            value = entry["value"]
            if res not in canonical_resource_set:
                errors.append(f"{prefix}.resource {res!r} not in scenario.resources")
            else:
                seen_resources.add(res)
            if direction not in VALID_RESOURCE_DIRECTIONS:
                errors.append(f"{prefix}.direction must be 'demand' or 'supply'")
            elif (res, direction) in seen_pairs:
                errors.append(f"{prefix} duplicates {(res, direction)!r}")
            else:
                seen_pairs.add((res, direction))
            if status not in VALID_RESOURCE_STATUSES:
                errors.append(f"{prefix}.status invalid: {status!r}")
            elif status == "not_assessed":
                if value is not None:
                    errors.append(f"{prefix}.value must be null when status is 'not_assessed'")
            else:
                if not _is_valid_nonnegative_number(value):
                    errors.append(f"{prefix}.value must be a finite non-negative number")
            if not _is_nonempty_str(entry["basis"]):
                errors.append(f"{prefix}.basis must be a non-empty string")
            if not _is_nonempty_str(entry["source_ref"]):
                errors.append(f"{prefix}.source_ref must be a non-empty string")
        missing_res = [r for r in canonical_resources if r not in seen_resources]
        if missing_res:
            errors.append(f"resources missing canonical entries: {', '.join(missing_res)}")

    canonical_service_ids = {s["service_id"] for s in scenario["services"]}
    services = contribution.get("services")
    seen_svc: set[tuple[str, str, str | None]] = set()
    if not isinstance(services, list):
        errors.append("services must be a list")
    else:
        for idx, entry in enumerate(services):
            prefix = f"services[{idx}]"
            if not isinstance(entry, dict) or set(entry.keys()) != REQUIRED_SERVICE_KEYS:
                errors.append(f"{prefix} must have exact keys {sorted(REQUIRED_SERVICE_KEYS)}")
                continue
            sid = entry["service_id"]
            direction = entry["direction"]
            czone = entry["counterpart_zone"]
            status = entry["status"]
            if not isinstance(sid, str) or (
                sid not in canonical_service_ids and not EXTENSION_SERVICE_RE.match(sid)
            ):
                errors.append(f"{prefix}.service_id {sid!r} is not canonical or valid extension")
            if direction not in VALID_SERVICE_DIRECTIONS:
                errors.append(f"{prefix}.direction must be 'provides' or 'needs'")
            if czone is not None and czone not in zone_map:
                errors.append(f"{prefix}.counterpart_zone {czone!r} not in scenario.zones")
            if status not in VALID_SERVICE_STATUSES:
                errors.append(f"{prefix}.status invalid: {status!r}")
            if not _is_nonempty_str(entry["description"]):
                errors.append(f"{prefix}.description must be a non-empty string")
            key = (sid, direction, czone)
            if key in seen_svc:
                errors.append(f"{prefix} duplicates service entry {key!r}")
            seen_svc.add(key)

    dependencies = contribution.get("dependencies")
    seen_deps: set[tuple[str, str]] = set()
    if not isinstance(dependencies, list):
        errors.append("dependencies must be a list")
    else:
        for idx, entry in enumerate(dependencies):
            prefix = f"dependencies[{idx}]"
            if not isinstance(entry, dict) or set(entry.keys()) != REQUIRED_DEPENDENCY_KEYS:
                errors.append(f"{prefix} must have exact keys {sorted(REQUIRED_DEPENDENCY_KEYS)}")
                continue
            on_repo = entry["on_repo"]
            reason = entry["reason"]
            if not _is_nonempty_str(on_repo) or not _is_nonempty_str(reason):
                errors.append(f"{prefix} on_repo and reason must be non-empty strings")
            pair = (on_repo, reason)
            if pair in seen_deps:
                errors.append(f"{prefix} duplicates dependency {pair!r}")
            seen_deps.add(pair)

    gates = contribution.get("gates")
    if not isinstance(gates, list) or not all(_is_nonempty_str(g) for g in gates):
        errors.append("gates must be a list of non-empty strings")
    elif len(set(gates)) != len(gates):
        errors.append("gates must not contain duplicates")

    forbidden = _find_forbidden_keys(contribution, "contribution")
    if forbidden:
        errors.append("forbidden reporting keys present: " + ", ".join(sorted(forbidden)))

    return errors


def _format_strata_digest(strata_per_scenario: list[dict[str, Any]]) -> str:
    """Format descriptive per-scenario strata counts without pooling across scenarios."""
    parts = [
        (
            f"{row['scenario_id']}: {row['evaluable']} evaluable / "
            f"{row['unevaluable']} unevaluable / {row['missing']} missing"
        )
        for row in strata_per_scenario
    ]
    return "; ".join(parts)


def build_settlement_contribution(
    *,
    scenario_path: Path = DEFAULT_SCENARIO_PATH,
    expected_scenario_sha256: str | None = PINNED_SCENARIO_SHA256,
    site: str | None = None,
    paired_washout_dir: Path = DEFAULT_PAIRED_WASHOUT_DIR,
    assumptions_path: Path = DEFAULT_ASSUMPTIONS,
    strata_fixture_path: Path = DEFAULT_FIXTURE,
    evidence_gap_matrix_path: Path = DEFAULT_EVIDENCE_GAP_MATRIX,
    expected_gap_matrix_sha256: str | None = PINNED_EVIDENCE_GAP_MATRIX_SHA256,
    expected_paired_receipt_sha256: str | None = PINNED_PAIRED_RECEIPT_SHA256,
    repo_root: Path = REPO_ROOT,
) -> dict[str, Any]:
    """Build and self-validate the settlement-contribution/1 JSON for this repository."""
    scenario, scenario_sha256 = load_strict_scenario(
        scenario_path,
        expected_scenario_sha256=expected_scenario_sha256,
    )
    chosen_site = scenario["default_site"] if site is None else site
    if chosen_site not in scenario["sites"]:
        raise SettlementContributionError(
            f"Requested site {chosen_site!r} is not in scenario.sites {scenario['sites']}"
        )

    summary = build_ocular_evidence_boundary_summary(
        paired_washout_dir=paired_washout_dir,
        assumptions_path=assumptions_path,
        strata_fixture_path=strata_fixture_path,
        evidence_gap_matrix_path=evidence_gap_matrix_path,
        expected_gap_matrix_sha256=expected_gap_matrix_sha256,
        expected_paired_receipt_sha256=expected_paired_receipt_sha256,
    )

    ver = summary["verification_status"]
    strata_digest = _format_strata_digest(summary["strata_per_scenario"])

    resource_specs: dict[str, tuple[str, str]] = {
        "electricity_kwh_per_day": (
            "Computational ocular-pharmacology and synthetic strata-audit repository only; "
            "no habitat or wet-lab electrical load is modeled or authorized (all owner "
            "wet-lab gates G1-G5/G7 and M1-M6 remain pending; not imputed).",
            "research/evidence-gap-matrix.md",
        ),
        "water_l_per_day": (
            "No wet-lab, cell-culture, or habitat water demand is modeled; all Phase-1/2 "
            "facility quotes and experiments remain unauthorized and unstarted (not imputed).",
            "research/evidence-gap-matrix.md",
        ),
        "floor_area_m2": (
            "No dedicated laboratory or clinical floor-area allocation is modeled; automated "
            "donor-eye notes are non-binding planning concepts only (not imputed).",
            "research/automated-lab-operating-model.md",
        ),
        "crew_hours_per_day": (
            "Milestone review cadence is qualitative (roughly weekly during active phases, "
            "monthly between phases) with no quantitative daily crew-hour schedule modeled "
            "(not imputed).",
            "research/milestone-budget-ledger.md",
        ),
        "robot_hours_per_day": (
            "Desk receipt restricts robot custody scope to "
            "evidence_and_inert_barcode_logistics_only and notes robotic dissection is not "
            "an assumed capability; no daily robot hours are modeled (not imputed).",
            "analysis/export_desk_receipt.py",
        ),
        "drone_flight_minutes_per_day": (
            "Repository covers ocular pigmentation literature synthesis, synthetic washout "
            "simulations, and artifact auditing only; aerial drone operations are out of "
            "scope (not imputed).",
            "METHODS.md",
        ),
        "oxygen_kg_per_day": (
            "No resident metabolic or wet-lab gas oxygen consumption is modeled in this "
            "non-clinical evidence repository (not imputed).",
            "METHODS.md",
        ),
        "consumables_kg_per_day": (
            "No chemical reagents, donor tissue, or labware masses are procured or modeled; "
            "the quote-and-spend log is empty and all owner wet-lab gates remain pending "
            "(not imputed).",
            "research/milestone-budget-ledger.md",
        ),
        "food_kcal_per_day": (
            "Repository does not model resident caloric demand or food production "
            "(not imputed).",
            "README.md",
        ),
    }

    resources: list[dict[str, Any]] = []
    for res_name in scenario["resources"]:
        if res_name not in resource_specs:
            raise SettlementContributionError(
                f"No honest boundary specification declared for scenario resource {res_name!r}"
            )
        basis, source_ref = resource_specs[res_name]
        source_path = (repo_root / source_ref).resolve()
        if not source_path.is_file() or not source_path.is_relative_to(repo_root.resolve()):
            raise SettlementContributionError(
                f"Declared resource source_ref does not exist inside repo: {source_ref}"
            )
        resources.append(
            {
                "resource": res_name,
                "direction": "demand",
                "value": None,
                "status": "not_assessed",
                "basis": basis,
                "source_ref": source_ref,
            }
        )

    services = [
        {
            "service_id": "ocular_pharmacology_evidence",
            "direction": "provides",
            "counterpart_zone": ZONE_ID,
            "status": "evidence_only",
            "description": (
                "Non-clinical ocular pharmacology and iris-pigmentation evidence auditing, "
                f"pinned paired-washout verification ({ver['paired_washout_scenario_count']} "
                f"scenarios, {ver['paired_washout_outputs_verified']} outputs, "
                f"{ver['paired_washout_sources_verified']} sources, mandatory old_fraction "
                "readout, declared-vs-reported coverage verified), and descriptive per-scenario "
                f"strata auditing ({ver['strata_scenario_count']} scenarios: {strata_digest}; "
                "no scenario pooling, no Wilson intervals). Synthetic software checks only; "
                "no clinical or therapeutic claims."
            ),
        },
        {
            "service_id": "evidence_desk",
            "direction": "needs",
            "counterpart_zone": ZONE_ID,
            "status": "evidence_only",
            "description": (
                "Requires Research Desk cross-study provenance publishing and SHA-256 receipt "
                "indexing (regen-workbench) for deterministic iris-color-without-contacts desk "
                "receipts (human_intervention_authorized=false, "
                "scientific_review=not_established_by_this_tool)."
            ),
        },
        {
            "service_id": "power_and_water_utilities",
            "direction": "needs",
            "counterpart_zone": "life-support",
            "status": "planned",
            "description": (
                "Planned habitat utility coordination with life-support for any future "
                "owner-authorized study infrastructure; no physical wet-lab or clinical "
                "utility demand is currently assessed or authorized."
            ),
        },
    ]

    dependencies = [
        {
            "on_repo": "habitat-resource-sandbox",
            "reason": (
                "Canonical settlement-001 scenario contract, contribution validation, and "
                "planned life-support utility coordination (BG-001..015 unresolved, "
                "sustainability not_assessed)."
            ),
        },
        {
            "on_repo": "regen-workbench",
            "reason": (
                "Research Desk downstream consumer and cross-study evidence catalog indexing "
                "iris-color-without-contacts provenance receipts (evidence_desk)."
            ),
        },
        {
            "on_repo": "humanoid-robotics",
            "reason": (
                "Downstream inert-lab-custody scope recorded in desk receipts "
                "(evidence_and_inert_barcode_logistics_only; no wet-lab or clinical "
                "authorization)."
            ),
        },
    ]

    contribution: dict[str, Any] = {
        "schema": CONTRIBUTION_SCHEMA,
        "scenario_id": scenario["scenario_id"],
        "scenario_sha256": scenario_sha256,
        "repo": REPO_NAME,
        "zone_id": ZONE_ID,
        "site": chosen_site,
        "synthetic": True,
        "resources": resources,
        "services": services,
        "dependencies": dependencies,
        "gates": list(summary["boundary_gates"]),
        "generated_by": GENERATED_BY_COMMAND,
    }

    errors = validate_contribution_contract(contribution, scenario, scenario_sha256)
    if errors:
        raise SettlementContributionError(
            "Built settlement contribution failed contract validation: " + "; ".join(errors)
        )
    return contribution


def _check_safe_output_path(path: Path, protected_paths: tuple[Path, ...]) -> None:
    if path.is_symlink():
        raise SettlementContributionError(f"Refusing to write through symlink: {path}")
    for parent in path.parents:
        if parent.is_symlink():
            raise SettlementContributionError(f"Refusing to write under symlink parent: {parent}")
    resolved = path.resolve()
    for protected in protected_paths:
        prot_resolved = protected.resolve()
        if resolved == prot_resolved or (
            prot_resolved.is_dir() and resolved.is_relative_to(prot_resolved)
        ):
            raise SettlementContributionError(
                f"Refusing to overwrite protected pinned input path: {path}"
            )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--scenario",
        type=Path,
        default=DEFAULT_SCENARIO_PATH,
        help="Path to vendored settlement-scenario/1 JSON file",
    )
    parser.add_argument(
        "--expected-scenario-sha256",
        default=PINNED_SCENARIO_SHA256,
        help="Required SHA-256 digest of the vendored scenario.json",
    )
    parser.add_argument(
        "--site",
        default=None,
        help="Target settlement site (defaults to scenario.default_site)",
    )
    parser.add_argument(
        "--paired-washout",
        type=Path,
        default=DEFAULT_PAIRED_WASHOUT_DIR,
        help="Path to pinned paired-washout simulation run directory",
    )
    parser.add_argument(
        "--assumptions",
        type=Path,
        default=DEFAULT_ASSUMPTIONS,
        help="Path to paired-washout assumptions JSON",
    )
    parser.add_argument(
        "--strata-fixture",
        type=Path,
        default=DEFAULT_FIXTURE,
        help="Path to synthetic strata reporting fixture JSON",
    )
    parser.add_argument(
        "--evidence-gap-matrix",
        type=Path,
        default=DEFAULT_EVIDENCE_GAP_MATRIX,
        help="Path to pinned research/evidence-gap-matrix.md (read-only)",
    )
    parser.add_argument(
        "--expected-gap-matrix-sha256",
        default=PINNED_EVIDENCE_GAP_MATRIX_SHA256,
        help="Required SHA-256 digest of research/evidence-gap-matrix.md",
    )
    parser.add_argument(
        "--expected-paired-receipt-sha256",
        default=PINNED_PAIRED_RECEIPT_SHA256,
        help="Required SHA-256 digest of paired-washout receipt.json",
    )
    parser.add_argument(
        "--mode",
        choices=("contribution", "boundary-summary"),
        default="contribution",
        help="Output payload to emit (default: contribution)",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=None,
        help="Optional output file path (prints canonical JSON to stdout when omitted)",
    )
    parser.add_argument(
        "--check",
        type=Path,
        default=None,
        help="Verify that an existing file matches the generated canonical JSON bytes exactly",
    )
    args = parser.parse_args(argv)

    if args.out is not None and args.check is not None:
        print("error: --out and --check are mutually exclusive", file=sys.stderr)
        return 2

    try:
        if args.mode == "boundary-summary":
            obj = build_ocular_evidence_boundary_summary(
                paired_washout_dir=args.paired_washout,
                assumptions_path=args.assumptions,
                strata_fixture_path=args.strata_fixture,
                evidence_gap_matrix_path=args.evidence_gap_matrix,
                expected_gap_matrix_sha256=args.expected_gap_matrix_sha256,
                expected_paired_receipt_sha256=args.expected_paired_receipt_sha256,
            )
        else:
            obj = build_settlement_contribution(
                scenario_path=args.scenario,
                expected_scenario_sha256=args.expected_scenario_sha256,
                site=args.site,
                paired_washout_dir=args.paired_washout,
                assumptions_path=args.assumptions,
                strata_fixture_path=args.strata_fixture,
                evidence_gap_matrix_path=args.evidence_gap_matrix,
                expected_gap_matrix_sha256=args.expected_gap_matrix_sha256,
                expected_paired_receipt_sha256=args.expected_paired_receipt_sha256,
            )
        payload = canonical_json_bytes(obj)
        if args.check is not None:
            if not args.check.is_file():
                raise SettlementContributionError(f"Check target does not exist: {args.check}")
            existing = args.check.read_bytes()
            if existing != payload:
                raise SettlementContributionError(
                    f"Byte mismatch against {args.check}: "
                    f"existing sha256={sha256_bytes(existing)} ({len(existing)} bytes), "
                    f"generated sha256={sha256_bytes(payload)} ({len(payload)} bytes)"
                )
            print(
                f"OK: {args.check} matches canonical bytes "
                f"({len(payload)} bytes, sha256={sha256_bytes(payload)})"
            )
            return 0

        if args.out is not None:
            protected = (
                args.scenario,
                args.paired_washout,
                args.assumptions,
                args.strata_fixture,
                args.evidence_gap_matrix,
            )
            _check_safe_output_path(args.out, protected)
            args.out.parent.mkdir(parents=True, exist_ok=True)
            args.out.write_bytes(payload)
            print(f"Wrote {args.out} ({len(payload)} bytes, sha256={sha256_bytes(payload)})")
        else:
            sys.stdout.buffer.write(payload)
    except (SettlementContributionError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
