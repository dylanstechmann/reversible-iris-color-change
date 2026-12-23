#!/usr/bin/env python3
"""Emit and verify the settlement-005 operations contribution for iris-color-without-contacts.

Reuses the vendored ``analysis/settlement_005_contract.py`` validator/helpers
(kept byte-exact to ``habitat-resource-sandbox/settlement_005_contract.py``),
the read-only ocular-evidence boundary verification in
``analysis/settlement_contribution.py``, the measured Sarna & Swartz (1988)
melanin extinction spectrum SHA-256 pins, and the CIE 1931 2-degree observer /
D65 illuminant CSV pins without mutating any pinned archive, evidence-gap
matrix, ``examples/settlement-001/*`` through ``examples/settlement-004/*``,
``analysis/settlement_operations.py``, ``analysis/settlement_004_contract.py``,
or ``analysis/settlement_004_contribution.py``.

Produces canonical ``operations-contribution/3`` JSON at
``examples/settlement-005/operations-contribution.json`` for zone
``medical-research`` (``repo: "iris-color-without-contacts"``):
- Synthetic weekly non-clinical ocular-pharmacology artifact verification
  (``S0_software_only``), internalized measured-melanin optics + CIE 1931
  colorimetry + non-pooling donor/plate strata QC (``S0_software_only``,
  independent of retired ``regen-benchmark-kit``), and human evidence /
  gate-matrix review (``S3_crew_judgement_only``) tasks across the 6 enclosed
  crewed habitats plus ``deep-space-ship`` (offline archive and washout
  verification under its ``comparative_transit_ledger`` tier),
- Empty ``capabilities`` (no performer supply claimed by this evidence repo),
- Empty ``longevity_links`` and empty ``longevity_hallmarks`` on all tasks,
  paired with an explicit honest ``longevity_note`` stating that
  ``iris-color-without-contacts`` studies non-clinical cosmetic
  iris-pigmentation and washout evidence only and makes zero biological
  aging-hallmark, anti-aging, longevity-intervention, or ``evidence_depth``
  claims,
- Live-only ``dependencies`` linking active counterparties ONLY:
  ``base-editing-evidence`` (non-pooling denominator & receipt discipline +
  pigmentation scope boundary), ``geroscience-compound-atlas``
  (assay-provenance discipline without importing longevity claims),
  ``habitat-resource-sandbox``, ``humanoid-robotics``, and ``regen-workbench``
  (retired ``regen-benchmark-kit`` dropped).

AI-assisted personal hobby and learning prototype; non-clinical cosmetic
ocular-pigmentation and washout evidence auditing only. No clinical, medical,
ocular-delivery, therapeutic, anti-aging, wet-lab, flight, or habitation
readiness is claimed. ``human_intervention_authorized=false``,
``confirmatory_claim_allowed=false``, ``owner_wet_lab_gates_pending=true``,
``BG-001..015`` remain UNRESOLVED, ``sustainability`` remains ``not_assessed``,
``physical_flight_ready`` remains ``false``, and ``habitability_assessed``
remains ``false``.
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
from settlement_005_contract import (  # noqa: E402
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

DEFAULT_SCENARIO_V5_PATH = REPO_ROOT / "examples" / "settlement-005" / "scenario.json"
DEFAULT_CONTRIBUTION_V5_PATH = (
    REPO_ROOT / "examples" / "settlement-005" / "operations-contribution.json"
)
VENDORED_CONTRACT_V5_MODULE_PATH = ROOT / "settlement_005_contract.py"
VENDORED_CONTRACT_V4_MODULE_PATH = ROOT / "settlement_004_contract.py"
PROTECTED_S004_CONTRIBUTION_MODULE_PATH = ROOT / "settlement_004_contribution.py"
VENDORED_S003_OPERATIONS_MODULE_PATH = ROOT / "settlement_operations.py"
PROTECTED_SETTLEMENT_001_DIR = REPO_ROOT / "examples" / "settlement-001"
PROTECTED_SETTLEMENT_002_DIR = REPO_ROOT / "examples" / "settlement-002"
PROTECTED_SETTLEMENT_003_DIR = REPO_ROOT / "examples" / "settlement-003"
PROTECTED_SETTLEMENT_004_DIR = REPO_ROOT / "examples" / "settlement-004"

DEFAULT_CIE_OBSERVER_PATH = ROOT / "cie-tables" / "CIE_xyz_1931_2deg.csv"
DEFAULT_CIE_ILLUMINANT_PATH = ROOT / "cie-tables" / "CIE_std_illum_D65.csv"
PINNED_CIE_OBSERVER_SHA256 = (
    "fa663e3535a7e0763a745993a1f0a192eb0275ac46ad2d1befd7626841e713c1"
)
PINNED_CIE_OBSERVER_BYTES = 24021
PINNED_CIE_ILLUMINANT_SHA256 = (
    "e76f210bffff3d552ef7113025da5f325d5dfec200dd4b878b1a2f3a507032cb"
)
PINNED_CIE_ILLUMINANT_BYTES = 6820

PINNED_SCENARIO_V5_SHA256 = (
    "0be359efe13d7fd471f9e825d8a384507638dda0080895e984ff94ad61611217"
)
PINNED_SCENARIO_V5_BYTES = 15581

PINNED_CONTRACT_V5_MODULE_SHA256 = (
    "e7835fac2ac0c7d4af753f0c92c229546ca0ee2c5e6a015a1b4ac8db3dfd5607"
)
PINNED_CONTRACT_V5_MODULE_BYTES = 66976

ENCLOSED_HABITAT_SITES: tuple[str, ...] = (
    "earth-subsurface",
    "earth-underwater",
    "mars-subsurface",
    "moon-subsurface",
    "orbital-station",
    "sky-island",
)

ACTIVE_RESEARCH_SITES: tuple[str, ...] = (
    "deep-space-ship",
    "earth-subsurface",
    "earth-underwater",
    "mars-subsurface",
    "moon-subsurface",
    "orbital-station",
    "sky-island",
)

ACTIVE_DEPENDENCY_REPOS: tuple[str, ...] = (
    "base-editing-evidence",
    "geroscience-compound-atlas",
    "habitat-resource-sandbox",
    "humanoid-robotics",
    "regen-workbench",
)

RETIRED_PRIOR_DEPENDENCY_REPOS: tuple[str, ...] = ("regen-benchmark-kit",)

GENERATED_BY_COMMAND = (
    "python3 -B analysis/settlement_005_contribution.py emit-settlement-005 "
    "--scenario examples/settlement-005/scenario.json "
    "--out examples/settlement-005/operations-contribution.json"
)

LONGEVITY_NOTE = (
    "iris-color-without-contacts studies non-clinical cosmetic iris-pigmentation "
    "and washout evidence auditing only (reversible melanin production, turnover, "
    "and optical color modeling) and makes zero biological aging-hallmark, "
    "anti-aging, or longevity-intervention claims. All tasks declare empty "
    "longevity_hallmarks and longevity_links remains intentionally empty "
    "(zero evidence_depth grade or owner_review_status aging-hallmark claims are "
    "made, and active cross-links to geroscience-compound-atlas and "
    "base-editing-evidence cover assay-provenance and non-pooling denominator "
    "audit discipline only without importing longevity claims)."
)

CONTRIBUTION_DISCLAIMER = (
    "AI-assisted personal hobby and learning prototype (agent-run; owner review "
    "pending) for non-clinical cosmetic ocular-pigmentation and washout evidence "
    "auditing only. All settlement-005 weekly task hours, paired-washout "
    "simulations, measured-melanin optics QC runs, and strata reporting fixtures "
    "are synthetic and illustrative (declared_assumption), including offline "
    "archive and washout verification bookkeeping on deep-space-ship "
    "(comparative_transit_ledger). Makes zero biological aging-hallmark, "
    "anti-aging, longevity-intervention, clinical, medical, ocular-delivery, "
    "therapeutic, wet-lab, flight, or habitation readiness claims. "
    "human_intervention_authorized=false, confirmatory_claim_allowed=false, "
    "owner_wet_lab_gates_pending=true, BG-001..015 remain UNRESOLVED, "
    "sustainability remains not_assessed, physical_flight_ready remains false, "
    "and habitability_assessed remains false."
)


class Settlement005ContributionError(OperationsError):
    """Raised when settlement-005 pin checks, emission, or validation fail."""


def _verify_file_pin(path: Path, expected_sha256: str | None, label: str) -> tuple[str, int]:
    if not path.is_file():
        raise Settlement005ContributionError(f"{label} does not exist: {path}")
    raw = path.read_bytes()
    actual_sha = sha256_bytes(raw)
    if expected_sha256 is not None:
        if not isinstance(expected_sha256, str) or not SHA256_RE.match(expected_sha256):
            raise Settlement005ContributionError(
                f"{label} expected SHA-256 must be 64 lowercase hex characters"
            )
        if actual_sha != expected_sha256:
            raise Settlement005ContributionError(
                f"{label} SHA-256 mismatch for {path}: "
                f"observed {actual_sha}, expected {expected_sha256}"
            )
    return actual_sha, len(raw)


def load_pinned_scenario_v5(
    scenario_path: Path = DEFAULT_SCENARIO_V5_PATH,
    *,
    expected_scenario_sha256: str | None = PINNED_SCENARIO_V5_SHA256,
) -> tuple[dict[str, Any], str]:
    """Load, validate, and verify the SHA-256 pin of vendored settlement-005 scenario.json."""
    try:
        scenario, actual_sha = load_scenario(scenario_path)
    except (OperationsError, OSError) as exc:
        raise Settlement005ContributionError(
            f"Failed to load settlement-005 scenario {scenario_path}: {exc}"
        ) from exc

    if expected_scenario_sha256 is not None:
        if not isinstance(expected_scenario_sha256, str) or not SHA256_RE.match(
            expected_scenario_sha256
        ):
            raise Settlement005ContributionError(
                "expected_scenario_sha256 must be 64 lowercase hex characters"
            )
        if actual_sha != expected_scenario_sha256:
            raise Settlement005ContributionError(
                f"Scenario v5 SHA-256 mismatch for {scenario_path}: "
                f"observed {actual_sha}, expected {expected_scenario_sha256}"
            )

    sites_by_id = {s["site_id"]: s for s in scenario["sites"]}
    missing_sites = [s for s in ACTIVE_RESEARCH_SITES if s not in sites_by_id]
    if missing_sites:
        raise Settlement005ContributionError(
            f"Scenario {scenario_path} missing expected active research sites: {', '.join(missing_sites)}"
        )

    ship_tier = sites_by_id["deep-space-ship"].get("tier")
    if ship_tier != "comparative_transit_ledger":
        raise Settlement005ContributionError(
            f"Scenario {scenario_path} expected deep-space-ship tier "
            f"'comparative_transit_ledger', got {ship_tier!r}"
        )

    zone_repos = {z["zone_id"]: set(z["repos"]) for z in scenario["zones"]}
    if ZONE_ID not in zone_repos or REPO_NAME not in zone_repos[ZONE_ID]:
        raise Settlement005ContributionError(
            f"Scenario {scenario_path} does not assign {REPO_NAME!r} to zone {ZONE_ID!r}"
        )

    declared_repos = set(scenario["contributing_repos"])
    retired_repos = {r["repo"] for r in scenario["retired_repos"]}
    for dep_repo in ACTIVE_DEPENDENCY_REPOS:
        if dep_repo not in declared_repos:
            raise Settlement005ContributionError(
                f"Scenario {scenario_path} missing expected active dependency repo {dep_repo!r}"
            )
    for retired_repo in RETIRED_PRIOR_DEPENDENCY_REPOS:
        if retired_repo in declared_repos:
            raise Settlement005ContributionError(
                f"Scenario {scenario_path} unexpectedly lists retired repo {retired_repo!r} as active"
            )
        if retired_repo not in retired_repos:
            raise Settlement005ContributionError(
                f"Scenario {scenario_path} missing retired audit record for {retired_repo!r}"
            )

    return scenario, actual_sha


def build_settlement_005_contribution(
    *,
    scenario_path: Path = DEFAULT_SCENARIO_V5_PATH,
    expected_scenario_sha256: str | None = PINNED_SCENARIO_V5_SHA256,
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
    cie_observer_path: Path = DEFAULT_CIE_OBSERVER_PATH,
    cie_illuminant_path: Path = DEFAULT_CIE_ILLUMINANT_PATH,
    expected_cie_observer_sha256: str | None = PINNED_CIE_OBSERVER_SHA256,
    expected_cie_illuminant_sha256: str | None = PINNED_CIE_ILLUMINANT_SHA256,
) -> dict[str, Any]:
    """Build and strictly validate the canonical operations-contribution/3 object."""
    scenario, scenario_sha = load_pinned_scenario_v5(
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
        raise Settlement005ContributionError(
            f"Read-only ocular evidence verification failed: {exc}"
        ) from exc

    eumelanin_sha, _ = _verify_file_pin(
        eumelanin_spectrum_path, expected_eumelanin_sha256, "Measured eumelanin spectrum"
    )
    pheomelanin_sha, _ = _verify_file_pin(
        pheomelanin_spectrum_path, expected_pheomelanin_sha256, "Measured pheomelanin spectrum"
    )
    cie_observer_sha, _ = _verify_file_pin(
        cie_observer_path, expected_cie_observer_sha256, "CIE 1931 2-deg observer table"
    )
    cie_illuminant_sha, _ = _verify_file_pin(
        cie_illuminant_path, expected_cie_illuminant_sha256, "CIE standard illuminant D65 table"
    )

    pins = summary["artifact_pins"]
    active_sites = list(ACTIVE_RESEARCH_SITES)

    tasks: list[dict[str, Any]] = [
        {
            "task_id": f"{REPO_NAME}:automated-washout-artifact-verification",
            "title": "Automated ocular pharmacology and paired-washout artifact verification",
            "zone_id": ZONE_ID,
            "site_ids": list(active_sites),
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
            "site_ids": list(active_sites),
            "required_skills": ["data_review_evidence"],
            "safety_class": "S0_software_only",
            "hours_per_week": "0.5",
            "status": "declared_assumption",
            "source_ref": "analysis/export_desk_receipt.py",
            "longevity_hallmarks": [],
        },
        {
            "task_id": f"{REPO_NAME}:measured-melanin-optics-and-gate-qc",
            "title": (
                "Internalized Sarna & Swartz (1988) melanin spectra, CIE 1931 "
                "colorimetry, and non-pooling donor/plate strata QC"
            ),
            "zone_id": ZONE_ID,
            "site_ids": list(active_sites),
            "required_skills": ["data_review_evidence"],
            "safety_class": "S0_software_only",
            "hours_per_week": "0.5",
            "status": "declared_assumption",
            "source_ref": "analysis/simulate_hue_window_measured.py",
            "longevity_hallmarks": [],
        },
        {
            "task_id": f"{REPO_NAME}:human-nonclinical-ocular-evidence-review",
            "title": "Human non-clinical cosmetic iris-pigmentation evidence and gate-matrix review",
            "zone_id": ZONE_ID,
            "site_ids": list(active_sites),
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
            "pending); all settlement-005 weekly task hours, paired-washout simulations, "
            "measured-melanin optics QC runs, and strata reporting fixtures are synthetic "
            "and illustrative."
        ),
        (
            "Non-clinical cosmetic ocular-pigmentation and washout evidence auditing only: "
            "makes zero biological aging-hallmark, anti-aging, longevity-intervention, "
            "clinical, medical, ocular-delivery, or therapeutic claims "
            "(human_intervention_authorized=false; confirmatory_claim_allowed=false; "
            "longevity_links=[] with zero evidence_depth grade claimed)."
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
            "candidate washout design; paired-washout and donor/plate strata counts remain "
            "descriptive per scenario only (no cross-scenario pooling, no Wilson intervals, "
            "missing strata never coerced to zero), with measured-melanin optics and gate "
            "QC (iris-color-without-contacts:measured-melanin-optics-and-gate-qc) "
            "internalized independently of retired regen-benchmark-kit."
        ),
        (
            "Non-clinical ocular evidence tasks apply across the 6 enclosed crewed "
            "habitats (earth-subsurface, earth-underwater, mars-subsurface, "
            "moon-subsurface, orbital-station, sky-island) plus deep-space-ship "
            "(comparative_transit_ledger, for offline archive and washout verification "
            "only, with physical_flight_ready=false and habitability_assessed=false); "
            "uncrewed satellite-platform and terrestrial farm field site "
            "earth-surface-rural-florida remain excluded."
        ),
        (
            "BG-001..015 remain UNRESOLVED (human authority required; "
            "constructionBlocked=true, nonHabitable=true), sustainability remains "
            "not_assessed, physical_flight_ready remains false, and "
            "habitability_assessed remains false across all 9 settlement-005 sites; "
            "all 6 retired settlement-004 repos (including regen-benchmark-kit) are "
            "excluded from live dependencies."
        ),
        (
            "Read-only provenance pins verified without mutation: "
            f"examples/settlement-005/scenario.json (sha256={scenario_sha}), "
            f"research/evidence-gap-matrix.md (sha256={pins['evidence_gap_matrix_sha256']}), "
            "analysis/washout-paired-design-simulation-run-2026-11-15/receipt.json "
            f"(sha256={pins['paired_washout_receipt_sha256']}), "
            f"analysis/strata-reporting-fixture.json (sha256={pins['strata_fixture_sha256']}), "
            f"analysis/melanin-spectra/sarna_swartz_1988_eumelanin.csv (sha256={eumelanin_sha}), "
            f"analysis/melanin-spectra/sarna_swartz_1988_pheomelanin.csv (sha256={pheomelanin_sha}), "
            f"analysis/cie-tables/CIE_xyz_1931_2deg.csv (sha256={cie_observer_sha}), "
            f"and analysis/cie-tables/CIE_std_illum_D65.csv (sha256={cie_illuminant_sha})."
        ),
    ]

    dependencies: list[dict[str, str]] = [
        {
            "on_repo": "base-editing-evidence",
            "reason": (
                "Shared non-pooling cell/donor denominator and deterministic SHA-256 "
                "receipt audit discipline alongside an explicit pigmentation scope "
                "boundary keeping reversible cosmetic iris-pigmentation pharmacology "
                "strictly separate from DNA base-editing interventions."
            ),
        },
        {
            "on_repo": "geroscience-compound-atlas",
            "reason": (
                "Shared hash-pinned assay-provenance and source-to-claim identifier-audit "
                "discipline (refusing stale or unmapped records and separating unreviewed "
                "grades), informing non-clinical ocular compound-evidence hygiene without "
                "importing biological aging-hallmark, anti-aging, or longevity-intervention "
                "claims."
            ),
        },
        {
            "on_repo": "habitat-resource-sandbox",
            "reason": (
                "Canonical settlement-005 9-site / 14-active-repo (+ 6 retired repos "
                "pinned read-only) operations scenario contract "
                "(settlement-operations-scenario/3), vendored validator "
                "(settlement_005_contract.py), and crew capacity baselines across the 6 "
                "enclosed habitats plus deep-space-ship (comparative_transit_ledger via "
                "5/5 synthetic ledgers; BG-001..015 unresolved, sustainability "
                "not_assessed, physical_flight_ready=false, habitability_assessed=false)."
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
                "Research Desk evidence desk and software-agent provenance indexing for "
                "medical-research receipts (desk-receipt/1) and settlement-002/003/004/005 "
                "handoffs (scientific_review=unrecorded_in_catalog, "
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
        contribution, scenario, scenario_sha, repo_root=repo_root, raise_on_error=False
    )
    if errors:
        raise Settlement005ContributionError(
            "Built invalid settlement-005 operations contribution: " + "; ".join(errors)
        )
    return contribution


def _protected_paths(scenario_path: Path) -> tuple[Path, ...]:
    return (
        scenario_path,
        DEFAULT_SCENARIO_V5_PATH,
        VENDORED_CONTRACT_V5_MODULE_PATH,
        Path(__file__).resolve(),
        VENDORED_CONTRACT_V4_MODULE_PATH,
        PROTECTED_S004_CONTRIBUTION_MODULE_PATH,
        VENDORED_S003_OPERATIONS_MODULE_PATH,
        DEFAULT_PAIRED_WASHOUT_DIR,
        DEFAULT_ASSUMPTIONS,
        DEFAULT_FIXTURE,
        DEFAULT_EVIDENCE_GAP_MATRIX,
        DEFAULT_EUMELANIN_SPECTRUM_PATH,
        DEFAULT_PHEOMELANIN_SPECTRUM_PATH,
        DEFAULT_CIE_OBSERVER_PATH,
        DEFAULT_CIE_ILLUMINANT_PATH,
        PROTECTED_SETTLEMENT_001_DIR,
        PROTECTED_SETTLEMENT_002_DIR,
        PROTECTED_SETTLEMENT_003_DIR,
        PROTECTED_SETTLEMENT_004_DIR,
    )


def _cmd_emit_settlement_005(args: argparse.Namespace) -> int:
    try:
        contribution = build_settlement_005_contribution(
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
        contract_sha, contract_bytes = _verify_file_pin(
            args.vendored_contract,
            args.expected_contract_sha256,
            "Vendored settlement_005_contract.py",
        )
        scenario, scenario_sha = load_pinned_scenario_v5(
            args.scenario,
            expected_scenario_sha256=args.expected_scenario_sha256,
        )
        rebuilt = build_settlement_005_contribution(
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
        committed_obj, scenario, scenario_sha, repo_root=args.repo_root, raise_on_error=False
    )
    if errors:
        print(f"INVALID: {args.contribution}", file=sys.stderr)
        for err in errors:
            print(f"- {err}", file=sys.stderr)
        return 2

    print(
        f"OK: contract={contract_sha[:12]} ({contract_bytes} bytes), "
        f"scenario={scenario_sha[:12]}, "
        f"contribution={sha256_bytes(committed_bytes)[:12]} ({len(committed_bytes)} bytes, "
        f"tasks={len(committed_obj['tasks'])}, capabilities={len(committed_obj['capabilities'])}, "
        f"longevity_links={len(committed_obj['longevity_links'])}, "
        f"dependencies={len(committed_obj['dependencies'])})"
    )
    return 0


def build_parser() -> argparse.ArgumentParser:
    """Build the settlement-005 operations contribution CLI parser."""
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    p_emit = sub.add_parser(
        "emit-settlement-005",
        help="Emit canonical examples/settlement-005/operations-contribution.json.",
    )
    p_emit.add_argument(
        "--scenario",
        type=Path,
        default=DEFAULT_SCENARIO_V5_PATH,
        help="Path to vendored settlement-operations-scenario/3 JSON file",
    )
    p_emit.add_argument(
        "--expected-scenario-sha256",
        default=PINNED_SCENARIO_V5_SHA256,
        help="Required SHA-256 digest of vendored settlement-005 scenario.json",
    )
    p_emit.add_argument(
        "--out",
        default=str(DEFAULT_CONTRIBUTION_V5_PATH),
        help="Output path for canonical operations-contribution/3 JSON (use '-' for stdout)",
    )
    p_emit.add_argument(
        "--repo-root",
        type=Path,
        default=REPO_ROOT,
        help="Repository root used to validate source_ref paths",
    )
    p_emit.set_defaults(func=_cmd_emit_settlement_005)

    p_chk = sub.add_parser(
        "check",
        help="Verify vendored contract/scenario pins, byte-exact contribution, and source_refs.",
    )
    p_chk.add_argument(
        "--scenario",
        type=Path,
        default=DEFAULT_SCENARIO_V5_PATH,
        help="Path to vendored settlement-operations-scenario/3 JSON file",
    )
    p_chk.add_argument(
        "--expected-scenario-sha256",
        default=PINNED_SCENARIO_V5_SHA256,
        help="Required SHA-256 digest of vendored settlement-005 scenario.json",
    )
    p_chk.add_argument(
        "--contribution",
        type=Path,
        default=DEFAULT_CONTRIBUTION_V5_PATH,
        help="Committed operations-contribution/3 JSON file to verify",
    )
    p_chk.add_argument(
        "--vendored-contract",
        type=Path,
        default=VENDORED_CONTRACT_V5_MODULE_PATH,
        help="Path to vendored settlement_005_contract.py",
    )
    p_chk.add_argument(
        "--expected-contract-sha256",
        default=PINNED_CONTRACT_V5_MODULE_SHA256,
        help="Required SHA-256 digest of vendored settlement_005_contract.py",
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
