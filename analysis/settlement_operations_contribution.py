#!/usr/bin/env python3
"""Emit and verify the settlement-003 operations contribution for iris-color-without-contacts.

Reuses the vendored ``analysis/settlement_operations.py`` validator/helpers
(kept byte-exact to ``habitat-resource-sandbox/settlement_operations.py``) and
the read-only ocular-evidence boundary verification in
``analysis/settlement_contribution.py`` plus the measured Sarna & Swartz (1988)
melanin extinction spectrum SHA-256 pins without mutating any pinned archive,
evidence-gap matrix, ``examples/settlement-001/*``, or ``examples/settlement-002/*``.

Produces canonical ``operations-contribution/1`` JSON at
``examples/settlement-003/operations-contribution.json`` for zone
``medical-research`` (``repo: "iris-color-without-contacts"``):
- Synthetic weekly non-clinical ocular-pharmacology artifact verification
  (``S0_software_only``) and human evidence/gate-matrix review
  (``S3_crew_judgement_only``) tasks across the 6 crewed research sites,
- Empty ``capabilities`` (no performer supply claimed by this evidence repo),
- Empty ``longevity_links`` and empty ``longevity_hallmarks`` on all tasks,
  paired with an explicit honest ``longevity_note`` stating that
  ``iris-color-without-contacts`` studies non-clinical cosmetic
  iris-pigmentation and washout evidence only and makes no aging-hallmark or
  longevity-intervention claim.

AI-assisted personal hobby and learning prototype; non-clinical cosmetic
ocular-pigmentation and washout evidence auditing only. No clinical, medical,
ocular-delivery, therapeutic, anti-aging, wet-lab, or habitation readiness is
claimed. ``human_intervention_authorized=false``,
``confirmatory_claim_allowed=false``, ``BG-001..015`` remain UNRESOLVED,
``sustainability`` remains ``not_assessed``, and ``deep-space-ship`` remains
``exploratory_deferred``.
"""
from __future__ import annotations

import argparse
from pathlib import Path
import sys
from typing import Any

ROOT = Path(__file__).resolve().parent
REPO_ROOT = ROOT.parent

if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from audit_strata_reporting import DEFAULT_FIXTURE  # noqa: E402
from export_desk_receipt import (  # noqa: E402
    DEFAULT_ASSUMPTIONS,
    DEFAULT_EVIDENCE_GAP_MATRIX,
    DEFAULT_PAIRED_WASHOUT_DIR,
    PINNED_EVIDENCE_GAP_MATRIX_SHA256,
)
from settlement_contribution import (  # noqa: E402
    PINNED_PAIRED_RECEIPT_SHA256,
    REPO_NAME,
    ZONE_ID,
    SettlementContributionError,
    _check_safe_output_path,
    build_ocular_evidence_boundary_summary,
)
from settlement_multisite import (  # noqa: E402
    DEFAULT_EUMELANIN_SPECTRUM_PATH,
    DEFAULT_PHEOMELANIN_SPECTRUM_PATH,
    PINNED_EUMELANIN_SPECTRUM_SHA256,
    PINNED_PHEOMELANIN_SPECTRUM_SHA256,
)
from settlement_operations import (  # noqa: E402
    CONTRIBUTION_SCHEMA,
    SCENARIO_ID,
    SHA256_RE,
    OperationsError,
    canonical_json_bytes,
    canonicalize_contribution,
    load_scenario,
    load_strict_json,
    sha256_bytes,
    validate_contribution,
)

DEFAULT_SCENARIO_V3_PATH = REPO_ROOT / "examples" / "settlement-003" / "scenario.json"
DEFAULT_CONTRIBUTION_V3_PATH = (
    REPO_ROOT / "examples" / "settlement-003" / "operations-contribution.json"
)
VENDORED_OPERATIONS_MODULE_PATH = ROOT / "settlement_operations.py"
PROTECTED_SETTLEMENT_001_DIR = REPO_ROOT / "examples" / "settlement-001"
PROTECTED_SETTLEMENT_002_DIR = REPO_ROOT / "examples" / "settlement-002"

PINNED_SCENARIO_V3_SHA256 = (
    "c5ec0463af9f6ed752ff8cb39713ca837bd8c80b98f7d0114fa46f3c4c8219c6"
)
PINNED_SCENARIO_V3_BYTES = 11221

PINNED_OPERATIONS_MODULE_SHA256 = (
    "fb45a5010c0db2917913efa9fc7dfab8d63b81b9a0612ff7718751b9122ec402"
)
PINNED_OPERATIONS_MODULE_BYTES = 43666

CREWED_RESEARCH_SITES: tuple[str, ...] = (
    "earth-subsurface",
    "earth-underwater",
    "mars-subsurface",
    "moon-subsurface",
    "orbital-station",
    "sky-island",
)

GENERATED_BY_COMMAND = (
    "python3 -B analysis/settlement_operations_contribution.py emit-settlement-003 "
    "--scenario examples/settlement-003/scenario.json "
    "--out examples/settlement-003/operations-contribution.json"
)

LONGEVITY_NOTE = (
    "iris-color-without-contacts studies non-clinical cosmetic iris-pigmentation "
    "and washout evidence auditing only (reversible melanin production, turnover, "
    "and optical color modeling) and makes no biological aging-hallmark, "
    "anti-aging, or longevity-intervention claim. All tasks declare empty "
    "longevity_hallmarks and longevity_links remains intentionally empty."
)

CONTRIBUTION_DISCLAIMER = (
    "AI-assisted personal hobby and learning prototype (agent-run; owner review "
    "pending) for non-clinical cosmetic ocular-pigmentation and washout evidence "
    "auditing only. All settlement-003 weekly task hours, paired-washout "
    "simulations, and strata reporting fixtures are synthetic and illustrative "
    "(declared_assumption). Makes no biological aging-hallmark, anti-aging, "
    "longevity-intervention, clinical, medical, ocular-delivery, therapeutic, "
    "wet-lab, or habitation readiness claim. human_intervention_authorized=false, "
    "confirmatory_claim_allowed=false, BG-001..015 remain UNRESOLVED, "
    "sustainability remains not_assessed, and deep-space-ship remains "
    "exploratory_deferred."
)


class SettlementOperationsContributionError(OperationsError):
    """Raised when settlement-003 pin checks, emission, or validation fail."""


def _verify_file_pin(path: Path, expected_sha256: str | None, label: str) -> tuple[str, int]:
    if not path.is_file():
        raise SettlementOperationsContributionError(f"{label} does not exist: {path}")
    raw = path.read_bytes()
    actual_sha = sha256_bytes(raw)
    if expected_sha256 is not None:
        if not isinstance(expected_sha256, str) or not SHA256_RE.match(expected_sha256):
            raise SettlementOperationsContributionError(
                f"{label} expected SHA-256 must be 64 lowercase hex characters"
            )
        if actual_sha != expected_sha256:
            raise SettlementOperationsContributionError(
                f"{label} SHA-256 mismatch for {path}: "
                f"observed {actual_sha}, expected {expected_sha256}"
            )
    return actual_sha, len(raw)


def load_pinned_scenario_v3(
    scenario_path: Path = DEFAULT_SCENARIO_V3_PATH,
    *,
    expected_scenario_sha256: str | None = PINNED_SCENARIO_V3_SHA256,
) -> tuple[dict[str, Any], str]:
    """Load, validate, and verify the SHA-256 pin of vendored settlement-003 scenario.json."""
    try:
        scenario, actual_sha = load_scenario(scenario_path)
    except (OperationsError, OSError) as exc:
        raise SettlementOperationsContributionError(
            f"Failed to load settlement-003 scenario {scenario_path}: {exc}"
        ) from exc

    if expected_scenario_sha256 is not None:
        if not isinstance(expected_scenario_sha256, str) or not SHA256_RE.match(
            expected_scenario_sha256
        ):
            raise SettlementOperationsContributionError(
                "expected_scenario_sha256 must be 64 lowercase hex characters"
            )
        if actual_sha != expected_scenario_sha256:
            raise SettlementOperationsContributionError(
                f"Scenario v3 SHA-256 mismatch for {scenario_path}: "
                f"observed {actual_sha}, expected {expected_scenario_sha256}"
            )

    declared_sites = {s["site_id"] for s in scenario["sites"]}
    missing_sites = [s for s in CREWED_RESEARCH_SITES if s not in declared_sites]
    if missing_sites:
        raise SettlementOperationsContributionError(
            f"Scenario {scenario_path} missing expected crewed research sites: {', '.join(missing_sites)}"
        )

    zone_repos = {z["zone_id"]: set(z["repos"]) for z in scenario["zones"]}
    if ZONE_ID not in zone_repos or REPO_NAME not in zone_repos[ZONE_ID]:
        raise SettlementOperationsContributionError(
            f"Scenario {scenario_path} does not assign {REPO_NAME!r} to zone {ZONE_ID!r}"
        )

    return scenario, actual_sha


def build_operations_contribution(
    *,
    scenario_path: Path = DEFAULT_SCENARIO_V3_PATH,
    expected_scenario_sha256: str | None = PINNED_SCENARIO_V3_SHA256,
    repo_root: Path = REPO_ROOT,
    paired_washout_dir: Path = DEFAULT_PAIRED_WASHOUT_DIR,
    assumptions_path: Path = DEFAULT_ASSUMPTIONS,
    strata_fixture_path: Path = DEFAULT_FIXTURE,
    evidence_gap_matrix_path: Path = DEFAULT_EVIDENCE_GAP_MATRIX,
    expected_gap_matrix_sha256: str | None = PINNED_EVIDENCE_GAP_MATRIX_SHA256,
    expected_paired_receipt_sha256: str | None = PINNED_PAIRED_RECEIPT_SHA256,
    eumelanin_spectrum_path: Path = DEFAULT_EUMELANIN_SPECTRUM_PATH,
    pheomelanin_spectrum_path: Path = DEFAULT_PHEOMELANIN_SPECTRUM_PATH,
    expected_eumelanin_sha256: str | None = PINNED_EUMELANIN_SPECTRUM_SHA256,
    expected_pheomelanin_sha256: str | None = PINNED_PHEOMELANIN_SPECTRUM_SHA256,
) -> dict[str, Any]:
    """Build and strictly validate the canonical operations-contribution/1 object."""
    scenario, scenario_sha = load_pinned_scenario_v3(
        scenario_path, expected_scenario_sha256=expected_scenario_sha256
    )

    try:
        summary = build_ocular_evidence_boundary_summary(
            paired_washout_dir=paired_washout_dir,
            assumptions_path=assumptions_path,
            strata_fixture_path=strata_fixture_path,
            evidence_gap_matrix_path=evidence_gap_matrix_path,
            expected_gap_matrix_sha256=expected_gap_matrix_sha256,
            expected_paired_receipt_sha256=expected_paired_receipt_sha256,
        )
    except SettlementContributionError as exc:
        raise SettlementOperationsContributionError(
            f"Read-only ocular evidence verification failed: {exc}"
        ) from exc

    eumelanin_sha, _ = _verify_file_pin(
        eumelanin_spectrum_path, expected_eumelanin_sha256, "Measured eumelanin spectrum"
    )
    pheomelanin_sha, _ = _verify_file_pin(
        pheomelanin_spectrum_path, expected_pheomelanin_sha256, "Measured pheomelanin spectrum"
    )

    pins = summary["artifact_pins"]
    crewed_sites = list(CREWED_RESEARCH_SITES)

    tasks: list[dict[str, Any]] = [
        {
            "task_id": f"{REPO_NAME}:automated-washout-artifact-verification",
            "title": "Automated ocular pharmacology and paired-washout artifact verification",
            "zone_id": ZONE_ID,
            "site_ids": list(crewed_sites),
            "required_skills": ["data_review_evidence"],
            "safety_class": "S0_software_only",
            "hours_per_week": "0.5",
            "status": "declared_assumption",
            "source_ref": "analysis/verify_artifacts.py",
            "longevity_hallmarks": [],
        },
        {
            "task_id": f"{REPO_NAME}:automated-strata-and-desk-provenance-audit",
            "title": "Automated synthetic strata reporting and Research Desk receipt provenance audit",
            "zone_id": ZONE_ID,
            "site_ids": list(crewed_sites),
            "required_skills": ["data_review_evidence"],
            "safety_class": "S0_software_only",
            "hours_per_week": "0.5",
            "status": "declared_assumption",
            "source_ref": "analysis/export_desk_receipt.py",
            "longevity_hallmarks": [],
        },
        {
            "task_id": f"{REPO_NAME}:human-nonclinical-ocular-evidence-review",
            "title": "Human non-clinical cosmetic iris-pigmentation evidence and gate-matrix review",
            "zone_id": ZONE_ID,
            "site_ids": list(crewed_sites),
            "required_skills": ["data_review_evidence"],
            "safety_class": "S3_crew_judgement_only",
            "hours_per_week": "1",
            "status": "declared_assumption",
            "source_ref": "research/evidence-gap-matrix.md",
            "longevity_hallmarks": [],
        },
    ]

    gates: list[str] = [
        (
            "AI-assisted personal hobby and learning prototype (agent-run; owner review "
            "pending); all settlement-003 weekly task hours, paired-washout simulations, "
            "and strata reporting fixtures are synthetic and illustrative."
        ),
        (
            "Non-clinical cosmetic ocular-pigmentation and washout evidence auditing only: "
            "makes no biological aging-hallmark, anti-aging, longevity-intervention, "
            "clinical, medical, ocular-delivery, or therapeutic claim "
            "(human_intervention_authorized=false; confirmatory_claim_allowed=false)."
        ),
        (
            "All owner wet-lab, facility-quote, optics-calibration, sourcing, and "
            "feasibility-verdict gates (G1-G5, G7; M1-M6) remain pending "
            "(owner_wet_lab_gates_pending=true; "
            "scientific_review=not_established_by_this_tool in desk receipts and "
            "unrecorded_in_catalog in Research Desk handoffs)."
        ),
        (
            "Mandatory isotope old/new readout (old_fraction) must be retained in every "
            "candidate washout design; paired-washout and strata counts remain descriptive "
            "per scenario only (no cross-scenario pooling, no Wilson intervals, missing "
            "strata never coerced to zero)."
        ),
        (
            "Non-clinical ocular evidence tasks apply only across the 6 crewed research "
            "sites (earth-subsurface, earth-underwater, mars-subsurface, moon-subsurface, "
            "orbital-station, sky-island); uncrewed satellite-platform and terrestrial "
            "farm field site earth-surface-rural-florida are excluded, and integrated "
            "deep-space-ship remains exploratory_deferred."
        ),
        (
            "BG-001..015 remain UNRESOLVED (human authority required; "
            "constructionBlocked=true, nonHabitable=true) and sustainability remains "
            "not_assessed across all 9 settlement-003 sites."
        ),
        (
            "Read-only provenance pins verified without mutation: "
            f"examples/settlement-003/scenario.json (sha256={scenario_sha}), "
            f"research/evidence-gap-matrix.md (sha256={pins['evidence_gap_matrix_sha256']}), "
            "analysis/washout-paired-design-simulation-run-2026-11-15/receipt.json "
            f"(sha256={pins['paired_washout_receipt_sha256']}), "
            f"analysis/strata-reporting-fixture.json (sha256={pins['strata_fixture_sha256']}), "
            f"analysis/melanin-spectra/sarna_swartz_1988_eumelanin.csv (sha256={eumelanin_sha}), "
            f"and analysis/melanin-spectra/sarna_swartz_1988_pheomelanin.csv (sha256={pheomelanin_sha})."
        ),
    ]

    dependencies: list[dict[str, str]] = [
        {
            "on_repo": "habitat-resource-sandbox",
            "reason": (
                "Canonical settlement-003 9-site operations scenario contract "
                "(settlement-operations-scenario/1), vendored validator "
                "(settlement_operations.py), and crew capacity baselines across the 6 "
                "crewed research sites (BG-001..015 unresolved, sustainability "
                "not_assessed, deep-space-ship exploratory_deferred)."
            ),
        },
        {
            "on_repo": "humanoid-robotics",
            "reason": (
                "Downstream inert-lab-custody scope recorded in desk receipts "
                "(evidence_and_inert_barcode_logistics_only; no wet-lab, ocular-delivery, "
                "or clinical authorization)."
            ),
        },
        {
            "on_repo": "regen-workbench",
            "reason": (
                "Research Desk downstream consumer and software-agent evidence indexing "
                "for medical-research provenance receipts (desk-receipt/1) and "
                "settlement-002/003 handoffs (scientific_review=unrecorded_in_catalog, "
                "confirmatory_claim_allowed=false)."
            ),
        },
    ]

    contribution = canonicalize_contribution(
        {
            "schema": CONTRIBUTION_SCHEMA,
            "scenario_id": SCENARIO_ID,
            "scenario_sha256": scenario_sha,
            "repo": REPO_NAME,
            "zone_id": ZONE_ID,
            "generated_by": GENERATED_BY_COMMAND,
            "disclaimer": CONTRIBUTION_DISCLAIMER,
            "tasks": tasks,
            "capabilities": [],
            "longevity_links": [],
            "longevity_note": LONGEVITY_NOTE,
            "gates": gates,
            "dependencies": dependencies,
        }
    )

    errors = validate_contribution(
        contribution, scenario, scenario_sha, repo_root=repo_root
    )
    if errors:
        raise SettlementOperationsContributionError(
            "Built invalid settlement-003 operations contribution: " + "; ".join(errors)
        )
    return contribution


def _protected_paths(scenario_path: Path) -> tuple[Path, ...]:
    return (
        scenario_path,
        VENDORED_OPERATIONS_MODULE_PATH,
        DEFAULT_PAIRED_WASHOUT_DIR,
        DEFAULT_ASSUMPTIONS,
        DEFAULT_FIXTURE,
        DEFAULT_EVIDENCE_GAP_MATRIX,
        DEFAULT_EUMELANIN_SPECTRUM_PATH,
        DEFAULT_PHEOMELANIN_SPECTRUM_PATH,
        PROTECTED_SETTLEMENT_001_DIR,
        PROTECTED_SETTLEMENT_002_DIR,
    )


def _cmd_emit_settlement_003(args: argparse.Namespace) -> int:
    try:
        contribution = build_operations_contribution(
            scenario_path=args.scenario,
            expected_scenario_sha256=args.expected_scenario_sha256,
            repo_root=args.repo_root,
        )
        payload = canonical_json_bytes(contribution)
        if str(args.out) == "-":
            sys.stdout.buffer.write(payload)
            return 0
        out_path = Path(args.out)
        _check_safe_output_path(out_path, _protected_paths(args.scenario))
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_bytes(payload)
        print(
            f"Wrote {out_path} ({len(payload)} bytes, sha256={sha256_bytes(payload)})"
        )
    except (OperationsError, SettlementContributionError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    return 0


def _cmd_check(args: argparse.Namespace) -> int:
    try:
        validator_sha, validator_bytes = _verify_file_pin(
            args.vendored_validator,
            args.expected_validator_sha256,
            "Vendored settlement_operations.py",
        )
        scenario, scenario_sha = load_pinned_scenario_v3(
            args.scenario,
            expected_scenario_sha256=args.expected_scenario_sha256,
        )
        rebuilt = build_operations_contribution(
            scenario_path=args.scenario,
            expected_scenario_sha256=args.expected_scenario_sha256,
            repo_root=args.repo_root,
        )
        rebuilt_bytes = canonical_json_bytes(rebuilt)
        committed_obj, committed_bytes = load_strict_json(args.contribution)
    except (OperationsError, SettlementContributionError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2

    if committed_bytes != rebuilt_bytes:
        print(
            f"DRIFT: {args.contribution} differs from re-emitted bytes "
            f"(committed={sha256_bytes(committed_bytes)}, rebuilt={sha256_bytes(rebuilt_bytes)})",
            file=sys.stderr,
        )
        return 2

    errors = validate_contribution(
        committed_obj, scenario, scenario_sha, repo_root=args.repo_root
    )
    if errors:
        print(f"INVALID: {args.contribution}", file=sys.stderr)
        for err in errors:
            print(f"- {err}", file=sys.stderr)
        return 2

    print(
        f"OK: validator={validator_sha[:12]} ({validator_bytes} bytes), "
        f"scenario={scenario_sha[:12]}, "
        f"contribution={sha256_bytes(committed_bytes)[:12]} ({len(committed_bytes)} bytes, "
        f"tasks={len(committed_obj['tasks'])}, capabilities={len(committed_obj['capabilities'])}, "
        f"longevity_links={len(committed_obj['longevity_links'])})"
    )
    return 0


def build_parser() -> argparse.ArgumentParser:
    """Build the settlement-003 operations contribution CLI parser."""
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    p_emit = sub.add_parser(
        "emit-settlement-003",
        help="Emit canonical examples/settlement-003/operations-contribution.json.",
    )
    p_emit.add_argument(
        "--scenario",
        type=Path,
        default=DEFAULT_SCENARIO_V3_PATH,
        help="Path to vendored settlement-operations-scenario/1 JSON file",
    )
    p_emit.add_argument(
        "--expected-scenario-sha256",
        default=PINNED_SCENARIO_V3_SHA256,
        help="Required SHA-256 digest of vendored settlement-003 scenario.json",
    )
    p_emit.add_argument(
        "--out",
        default=str(DEFAULT_CONTRIBUTION_V3_PATH),
        help="Output path for canonical operations-contribution/1 JSON (use '-' for stdout)",
    )
    p_emit.add_argument(
        "--repo-root",
        type=Path,
        default=REPO_ROOT,
        help="Repository root used to validate source_ref paths",
    )
    p_emit.set_defaults(func=_cmd_emit_settlement_003)

    p_chk = sub.add_parser(
        "check",
        help="Verify vendored validator/scenario pins, byte-exact contribution, and source_refs.",
    )
    p_chk.add_argument(
        "--scenario",
        type=Path,
        default=DEFAULT_SCENARIO_V3_PATH,
        help="Path to vendored settlement-operations-scenario/1 JSON file",
    )
    p_chk.add_argument(
        "--expected-scenario-sha256",
        default=PINNED_SCENARIO_V3_SHA256,
        help="Required SHA-256 digest of vendored settlement-003 scenario.json",
    )
    p_chk.add_argument(
        "--contribution",
        type=Path,
        default=DEFAULT_CONTRIBUTION_V3_PATH,
        help="Committed operations-contribution/1 JSON file to verify",
    )
    p_chk.add_argument(
        "--vendored-validator",
        type=Path,
        default=VENDORED_OPERATIONS_MODULE_PATH,
        help="Path to vendored settlement_operations.py",
    )
    p_chk.add_argument(
        "--expected-validator-sha256",
        default=PINNED_OPERATIONS_MODULE_SHA256,
        help="Required SHA-256 digest of vendored settlement_operations.py",
    )
    p_chk.add_argument(
        "--repo-root",
        type=Path,
        default=REPO_ROOT,
        help="Repository root used to validate source_ref paths",
    )
    p_chk.set_defaults(func=_cmd_check)

    return parser


def main(argv: list[str] | None = None) -> int:
    """CLI entry point."""
    args = build_parser().parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
