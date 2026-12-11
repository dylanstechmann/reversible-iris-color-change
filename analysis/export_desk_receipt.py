#!/usr/bin/env python3
"""Export a bounded Research Desk & inert lab-custody provenance receipt.

Combines:
1. Read-only verification of the pinned paired-washout synthetic simulation run
   (via analysis/verify_artifacts.py),
2. Fail-closed audit of the synthetic strata reporting fixture
   (via analysis/audit_strata_reporting.py), and
3. Exact SHA-256 pinning of research/evidence-gap-matrix.md (read-only, never mutated).

Emits a deterministic JSON provenance receipt (`iris-color-without-contacts/desk-receipt/1`)
with per-scenario descriptive counts only (never pooled, never Wilson intervals) and
explicit guardrails for downstream consumption by regen-workbench (Research Desk) and
humanoid-robotics inert barcode/evidence logistics.

This is a software provenance export, not scientific review or clinical authorization.
Developed by AI assistant; owner-reviewed before interpretation.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent
REPO_ROOT = ROOT.parent

if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from audit_strata_reporting import (  # noqa: E402
    DEFAULT_FIXTURE,
    StrataAuditError,
    audit_strata_file,
    sha256_file,
)
from verify_artifacts import (  # noqa: E402
    load_unique_json,
    scenario_summary,
    verify_paired_washout,
    verify_reporting_invariants,
)

RECEIPT_SCHEMA = "iris-color-without-contacts/desk-receipt/1"
PROJECT_ID = "iris-color-without-contacts"
RECEIPT_SCHEMA_V2 = "reversible-iris-color-change/desk-receipt/2"
CANONICAL_PROJECT_ID = "reversible-iris-color-change"
SUPPORTED_SCHEMA_VERSIONS = (1, 2)

DEFAULT_PAIRED_WASHOUT_DIR = ROOT / "washout-paired-design-simulation-run-2026-11-15"
DEFAULT_ASSUMPTIONS = ROOT / "washout_design_assumptions.json"
DEFAULT_EVIDENCE_GAP_MATRIX = REPO_ROOT / "research" / "evidence-gap-matrix.md"

PINNED_EVIDENCE_GAP_MATRIX_SHA256 = (
    "c69398676b73286b799e742c7e756ffc0ce9928d62334f5f735edffebad8775e"
)


class DeskReceiptError(ValueError):
    """Raised when desk receipt inputs fail verification or pin checks."""


def _strata_status_carriage(per_scenario_counts: list[dict[str, Any]]) -> dict[str, Any]:
    """Carry the evaluable/unevaluable/missing distinction into the receipt summary.

    Each scenario keeps its three statuses as separate counts and entry lists so a
    missing stratum is never conflated with an unevaluable one or with zero, and an
    unevaluable entry keeps its exclusion_reason and the mandatory old_fraction
    isotope readout flag.
    """
    return {
        "statuses": ["evaluable", "unevaluable", "missing"],
        "statuses_distinct": True,
        "missing_never_coerced_to_zero": True,
        "unevaluable_keeps_exclusion_reason": True,
        "unevaluable_keeps_old_fraction": True,
        "count_semantics": (
            "descriptive_within_single_scenario_only_missing_not_coerced_to_zero_"
            "no_scenario_pooling_no_wilson_intervals"
        ),
        "per_scenario": [
            {
                "scenario_id": row["scenario_id"],
                "total_strata_records": row["counts"]["total_strata_records"],
                "statuses": {
                    status: {
                        "count": row["counts"][status],
                        "entries": row["status_entries"][status],
                    }
                    for status in ("evaluable", "unevaluable", "missing")
                },
            }
            for row in per_scenario_counts
        ],
    }


def _rel_posix(path: Path) -> str:
    try:
        return path.resolve().relative_to(REPO_ROOT.resolve()).as_posix()
    except ValueError:
        return path.as_posix()


def build_desk_receipt(
    *,
    paired_washout_dir: Path = DEFAULT_PAIRED_WASHOUT_DIR,
    assumptions_path: Path = DEFAULT_ASSUMPTIONS,
    strata_fixture_path: Path = DEFAULT_FIXTURE,
    evidence_gap_matrix_path: Path = DEFAULT_EVIDENCE_GAP_MATRIX,
    expected_gap_matrix_sha256: str | None = PINNED_EVIDENCE_GAP_MATRIX_SHA256,
    expected_paired_receipt_sha256: str | None = None,
    schema_version: int = 1,
) -> dict[str, Any]:
    """Verify pinned inputs read-only and construct a deterministic desk provenance receipt."""
    if schema_version not in SUPPORTED_SCHEMA_VERSIONS:
        raise DeskReceiptError(
            f"Unsupported receipt schema_version: {schema_version!r} (expected one of {SUPPORTED_SCHEMA_VERSIONS})"
        )
    if not evidence_gap_matrix_path.is_file():
        raise DeskReceiptError(
            f"Evidence gap matrix file does not exist: {evidence_gap_matrix_path}"
        )
    gap_matrix_sha256 = sha256_file(evidence_gap_matrix_path)
    if expected_gap_matrix_sha256 is not None and gap_matrix_sha256 != expected_gap_matrix_sha256:
        raise DeskReceiptError(
            "Evidence gap matrix SHA-256 mismatch: "
            f"observed {gap_matrix_sha256}, expected {expected_gap_matrix_sha256}"
        )

    try:
        verified_paired = verify_paired_washout(
            paired_washout_dir,
            assumptions_path,
            expected_receipt_sha256=expected_paired_receipt_sha256,
        )
        results_bytes = (paired_washout_dir / "results.json").read_bytes()
        if hashlib.sha256(results_bytes).hexdigest() != verified_paired["results_sha256"]:
            raise DeskReceiptError("Paired washout results changed after verification.")
        results_data = load_unique_json(results_bytes)
        invariants = verify_reporting_invariants(results_data)
        paired_summary = scenario_summary(results_data)
    except (KeyError, OSError, TypeError, ValueError) as exc:
        raise DeskReceiptError(f"Paired washout verification failed: {exc}") from exc

    try:
        strata_audit = audit_strata_file(strata_fixture_path)
    except (StrataAuditError, OSError) as exc:
        raise DeskReceiptError(f"Strata reporting audit failed: {exc}") from exc

    paired_per_scenario: list[dict[str, Any]] = []
    for scenario_name in sorted(paired_summary["scenarios"]):
        row = paired_summary["scenarios"][scenario_name]
        paired_per_scenario.append({
            "scenario_id": scenario_name,
            "true_synthetic_ratio": row["true_synthetic_ratio"],
            "pairs_in_any_design": row["pairs_in_any_design"],
            "observed_pairs_by_design": row["observed_pairs_by_design"],
            "shared_evaluable_pairs": row["shared_evaluable_pairs"],
            "unevaluable_within_shared_pairs": row["unevaluable_within_shared_pairs"],
            "by_system": row["by_system"],
        })

    guardrails = {
        "isotope_readout_mandatory": True,
        "isotope_readout_field": "old_fraction",
        "human_intervention_authorized": False,
        "owner_wet_lab_gates_pending": True,
        "robot_custody_scope": "evidence_and_inert_barcode_logistics_only",
        "scientific_review": "not_established_by_this_tool",
        "pooled_statistics_reported": False,
        "wilson_intervals_reported": False,
    }

    input_pins = {
        "evidence_gap_matrix_path": _rel_posix(evidence_gap_matrix_path),
        "evidence_gap_matrix_sha256": gap_matrix_sha256,
        "strata_fixture_path": _rel_posix(strata_fixture_path),
        "strata_fixture_sha256": strata_audit["fixture_sha256"],
        "paired_washout_run_dir": _rel_posix(paired_washout_dir),
        "paired_washout_receipt_sha256": verified_paired["receipt_sha256"],
        "paired_washout_results_sha256": verified_paired["results_sha256"],
        "paired_washout_assumptions_sha256": sha256_file(assumptions_path),
    }

    schema = RECEIPT_SCHEMA if schema_version == 1 else RECEIPT_SCHEMA_V2
    project = PROJECT_ID if schema_version == 1 else CANONICAL_PROJECT_ID

    receipt = {
        "schema": schema,
        "project": project,
        "synthetic_only": True,
        "input_pins": input_pins,
        "paired_washout_verification": {
            "receipt_schema": verified_paired["receipt_schema"],
            "outputs_verified": verified_paired["outputs_verified"],
            "sources_verified": verified_paired["sources_verified"],
            "assumptions_verified": verified_paired["assumptions_verified"],
            "scenario_count": invariants["scenarios"],
            "designs_per_scenario": invariants["designs_per_scenario"],
            "required_readouts": invariants["required_readouts"],
            "isotope_readout_mandatory": invariants["isotope_readout_mandatory"],
            "scenario_design_counts_separate": invariants["scenario_design_counts_separate"],
            "unknown_decision_statuses": invariants["unknown_decision_statuses"],
        },
        "descriptive_per_scenario_counts": {
            "pooled_statistics_reported": False,
            "wilson_intervals_reported": False,
            "interpretation": (
                "Descriptive per-scenario counts only. Nested designs reuse observations, "
                "within-system replicates are correlated, and scenarios reuse common "
                "random numbers; records are not independent observations and are never "
                "pooled across scenarios or summarized with Wilson intervals."
            ),
            "paired_washout_scenarios": paired_per_scenario,
            "strata_reporting_audit": {
                "audit_schema": strata_audit["schema"],
                "source_fixture_schema": strata_audit["source_fixture_schema"],
                "scenario_count": strata_audit["scenario_count"],
                "isotope_readout_retained": strata_audit["isotope_readout_retained"],
                "per_scenario_counts": strata_audit["per_scenario_counts"],
                "status_carriage": _strata_status_carriage(
                    strata_audit["per_scenario_counts"]
                ),
            },
        },
        "concentration_ladder_policy": {
            "compound": "TPC2-A1-P",
            "ladder_uM": [1.05, 105.0],
            "ec50_anchor_uM": 10.5,
            "ec50_anchor_sd_uM": 1.9,
            "anchor_citation": "Gerndt et al., 2020 (whole-cell Ca2+ EC50)",
            "upper_end_status": "exploratory_pending_solubility_cytotoxicity_gate",
        },
        "guardrails": guardrails,
        "evidence_gap_matrix_sha256": gap_matrix_sha256,
        "strata_fixture_sha256": strata_audit["fixture_sha256"],
        "paired_washout_receipt_sha256": verified_paired["receipt_sha256"],
        "isotope_readout_mandatory": True,
        "human_intervention_authorized": False,
        "owner_wet_lab_gates_pending": True,
        "robot_custody_scope": "evidence_and_inert_barcode_logistics_only",
        "scientific_review": "not_established_by_this_tool",
        "downstream_consumers": [
            "regen-workbench/research-desk",
            "humanoid-robotics/inert-lab-custody",
        ],
    }
    if schema_version == 2:
        receipt["legacy_project_id"] = PROJECT_ID
        receipt["legacy_schema"] = RECEIPT_SCHEMA
    return receipt


def serialize_receipt(receipt: dict[str, Any]) -> str:
    return json.dumps(receipt, indent=2, sort_keys=True, allow_nan=False) + "\n"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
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
        default=None,
        help="Optional required SHA-256 digest of paired-washout receipt.json",
    )
    parser.add_argument(
        "--schema-version",
        type=int,
        choices=SUPPORTED_SCHEMA_VERSIONS,
        default=1,
        help="Receipt schema version: 1 preserves pinned legacy slug (default); 2 emits canonical reversible-iris-color-change/desk-receipt/2.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=None,
        help="Optional output file path for the provenance receipt JSON (stdout when omitted)",
    )
    args = parser.parse_args(argv)

    try:
        receipt = build_desk_receipt(
            paired_washout_dir=args.paired_washout,
            assumptions_path=args.assumptions,
            strata_fixture_path=args.strata_fixture,
            evidence_gap_matrix_path=args.evidence_gap_matrix,
            expected_gap_matrix_sha256=args.expected_gap_matrix_sha256,
            expected_paired_receipt_sha256=args.expected_paired_receipt_sha256,
            schema_version=args.schema_version,
        )
    except (DeskReceiptError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2

    payload = serialize_receipt(receipt)
    if args.out is not None:
        if args.out.exists():
            print(f"error: output path already exists: {args.out}", file=sys.stderr)
            return 2
        args.out.write_text(payload, encoding="utf-8")
    else:
        sys.stdout.write(payload)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
