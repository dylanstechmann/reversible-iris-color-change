#!/usr/bin/env python3
"""Emit and verify the settlement-007 operations contribution for iris-color-without-contacts.

Reuses the vendored ``analysis/settlement_007_contract.py`` validator/helpers
(kept byte-exact to ``habitat-resource-sandbox/settlement_007_contract.py``),
the GSE199013 anterior-stromal melanocyte dry-run fixture builder in
``analysis/virtual_cell_request_fixtures.py``, the read-only ``G1..G5, G7`` /
``M0..M6`` gate-readiness summary builder in ``analysis/gate_readiness_summary.py``,
and the read-only ocular-evidence boundary verification without mutating any
pinned research/optics/gate archive, ``examples/settlement-001/*`` through
``examples/settlement-006/*``, or prior settlement modules.

Produces canonical ``operations-contribution/5`` JSON at
``examples/settlement-007/operations-contribution.json`` for zone
``medical-research`` (``repo: "iris-color-without-contacts"``):
- Same 5 synthetic weekly non-clinical ocular-pharmacology / strata / optics /
  gate-readiness & virtual-cell fixture audit (``S0_software_only``) and human
  evidence / gate-matrix review (``S3_crew_judgement_only``) tasks across the 6
  enclosed crewed habitats plus ``deep-space-ship`` (``comparative_transit_ledger``),
- Empty ``capabilities`` (no performer supply claimed by this evidence repo),
- Empty ``longevity_links`` and empty ``longevity_hallmarks`` on EVERY task,
  paired with an explicit honest ``longevity_note`` stating zero biological
  aging-hallmark, anti-aging, or longevity-intervention claims,
- Six fail-closed ``virtual_cell_tool_hooks`` entries (``arc-state-se``,
  ``arc-state-st``, ``cellgemma``, ``luna-epfl``, ``omtx-hosted-bio``,
  ``tahoe-x1``) pointing to the committed offline dry-run request fixtures under
  ``examples/settlement-007/virtual-cell-fixtures/`` with
  ``adapter_status: "offline_dry_run_fixture"``,
  ``evidence_depth_cap: "in_silico_or_synthetic_only"``,
  ``wet_lab_validation_required: true``, and
  ``clinical_or_therapeutic_authorized: false``,
- Active-only live ``dependencies`` (``base-editing-evidence``,
  ``geroscience-compound-atlas``, ``habitat-resource-sandbox``,
  ``humanoid-robotics``, and ``regen-workbench``).

AI-assisted personal hobby and learning prototype; non-clinical cosmetic
ocular-pigmentation and washout evidence auditing only. No clinical, medical,
ocular-delivery, therapeutic, anti-aging, wet-lab, flight, or habitation
readiness is claimed. ``gates_status="G0..G7 not_met"``,
``human_intervention_authorized=false``, ``confirmatory_claim_allowed=false``,
``owner_thresholds_confirmed=false``, ``committed_spend_usd=0``,
``quotes_sent=0``, ``old_fraction_isotope_tracking_substituted=false``,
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
)
from gate_readiness_summary import (  # noqa: E402
    DEFAULT_CIE_ILLUMINANT_PATH,
    DEFAULT_CIE_OBSERVER_PATH,
    DEFAULT_FEASIBILITY_VERDICT_PATH,
    DEFAULT_GATE_CRITERIA_PATH,
    DEFAULT_IRIS_CELL_SOURCING_PATH,
    DEFAULT_MILESTONE_LEDGER_PATH,
    DEFAULT_OPTICS_GATE_STATUS_PATH,
    GateReadinessError,
    build_gate_readiness_summary,
)
from settlement_007_contract import (  # noqa: E402
    CONTRIBUTION_SCHEMA,
    ContractError,
    PRIMARY_TIE_BREAK_MODE,
    SCENARIO_ID,
    SHA256_RE,
    VIRTUAL_CELL_EVIDENCE_DEPTH_CAP,
    canonical_json_bytes,
    canonicalize_contribution,
    load_scenario,
    load_strict_json,
    sha256_bytes,
    validate_contribution,
)
from settlement_contribution import (  # noqa: E402
    REPO_NAME,
    ZONE_ID,
    SettlementContributionError,
    _check_safe_output_path,
)
from settlement_multisite import (  # noqa: E402
    DEFAULT_EUMELANIN_SPECTRUM_PATH,
    DEFAULT_PHEOMELANIN_SPECTRUM_PATH,
)
from virtual_cell_request_fixtures import (  # noqa: E402
    ADAPTER_STATUS,
    DEFAULT_ATLAS_SUMMARY_PATH,
    DEFAULT_FIXTURES_DIR,
    DEFAULT_SCENARIO_V7_PATH,
    GATES_STATUS,
    PINNED_SCENARIO_V7_BYTES,
    PINNED_SCENARIO_V7_SHA256,
    VirtualCellFixtureError,
    build_virtual_cell_fixtures,
    build_virtual_cell_tool_hooks,
)

DEFAULT_CONTRIBUTION_V7_PATH = (
    REPO_ROOT / "examples" / "settlement-007" / "operations-contribution.json"
)
VENDORED_CONTRACT_V7_MODULE_PATH = ROOT / "settlement_007_contract.py"

PINNED_CONTRACT_V7_MODULE_SHA256 = (
    "90c3245a41067833281c309ffb885be0e30c7be7a5256885f92b5f444c2f511e"
)
PINNED_CONTRACT_V7_MODULE_BYTES = 107744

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
    "python3 -B analysis/settlement_007_contribution.py emit-settlement-007 "
    "--scenario examples/settlement-007/scenario.json "
    "--out examples/settlement-007/operations-contribution.json"
)

LONGEVITY_NOTE = (
    "iris-color-without-contacts studies non-clinical cosmetic iris-pigmentation "
    "and washout evidence auditing only (reversible melanin production, turnover, "
    "and optical color modeling) and makes zero biological aging-hallmark, "
    "anti-aging, or longevity-intervention claims. All 5 tasks declare empty "
    "longevity_hallmarks and longevity_links remains intentionally empty (zero "
    "empirical E1-E4 longevity links or owner_review_status aging-hallmark claims "
    "are made). All 6 virtual_cell_tool_hooks entries (arc-state-se, arc-state-st, "
    "cellgemma, luna-epfl, omtx-hosted-bio, tahoe-x1) reference offline dry-run "
    "GSE199013 anterior-stromal melanocyte vs posterior-IPE fixtures under "
    "examples/settlement-007/virtual-cell-fixtures/ strictly capped at "
    "in_silico_or_synthetic_only (adapter_status=offline_dry_run_fixture, "
    "wet_lab_validation_required=true, clinical_or_therapeutic_authorized=false, "
    "gates_status='G0..G7 not_met', old_fraction_isotope_tracking_substituted=false) "
    "and NEVER elevate or count toward empirical E1-E4 longevity_links."
)

CONTRIBUTION_DISCLAIMER = (
    "AI-assisted personal hobby and learning prototype (agent-run; owner review "
    "pending) for non-clinical cosmetic ocular-pigmentation and washout evidence "
    "auditing only. All settlement-007 weekly task hours, paired-washout "
    "simulations, measured-melanin optics QC runs, strata reporting fixtures, "
    "read-only G1..G5, G7 / M0..M6 gate-readiness summaries, and 6 GSE199013 "
    "offline dry-run virtual-cell fixtures under "
    "examples/settlement-007/virtual-cell-fixtures/ are synthetic and illustrative "
    "(declared_assumption / in_silico_or_synthetic_only), under primary tie-break "
    "policy prefer_non_humanoid_stationary_first, including offline archive and "
    "washout verification bookkeeping on deep-space-ship "
    "(comparative_transit_ledger). Makes zero biological aging-hallmark, "
    "anti-aging, longevity-intervention, clinical, medical, ocular-delivery, "
    "therapeutic, wet-lab, flight, or habitation readiness claims. "
    "gates_status='G0..G7 not_met', human_intervention_authorized=false, "
    "confirmatory_claim_allowed=false, owner_thresholds_confirmed=false, "
    "owner_wet_lab_gates_pending=true, committed_spend_usd=0, quotes_sent=0, "
    "old_fraction_isotope_tracking_substituted=false, BG-001..015 remain "
    "UNRESOLVED, sustainability remains not_assessed, physical_flight_ready "
    "remains false, and habitability_assessed remains false."
)


class Settlement007ContributionError(ContractError):
    """Raised when settlement-007 pin checks, emission, or validation fail."""


def _verify_file_pin(
    path: Path,
    expected_sha256: str | None,
    label: str,
    *,
    expected_bytes: int | None = None,
) -> tuple[str, int]:
    if path.is_symlink():
        raise Settlement007ContributionError(
            f"{label} must be a regular file, not a symlink: {path}"
        )
    if not path.is_file():
        raise Settlement007ContributionError(f"{label} does not exist: {path}")
    raw = path.read_bytes()
    actual_sha = sha256_bytes(raw)
    if expected_bytes is not None and len(raw) != expected_bytes:
        raise Settlement007ContributionError(
            f"{label} byte-length mismatch for {path}: "
            f"observed {len(raw)}, expected {expected_bytes}"
        )
    if expected_sha256 is not None:
        if not isinstance(expected_sha256, str) or not SHA256_RE.match(expected_sha256):
            raise Settlement007ContributionError(
                f"{label} expected SHA-256 must be 64 lowercase hex characters"
            )
        if actual_sha != expected_sha256:
            raise Settlement007ContributionError(
                f"{label} SHA-256 mismatch for {path}: "
                f"observed {actual_sha}, expected {expected_sha256}"
            )
    return actual_sha, len(raw)


def load_pinned_scenario_v7(
    scenario_path: Path = DEFAULT_SCENARIO_V7_PATH,
    *,
    expected_scenario_sha256: str | None = PINNED_SCENARIO_V7_SHA256,
) -> tuple[dict[str, Any], str]:
    """Load, validate, and verify the SHA-256 pin of vendored settlement-007 scenario.json."""
    try:
        scenario, actual_sha = load_scenario(scenario_path)
    except (ContractError, OSError) as exc:
        raise Settlement007ContributionError(
            f"Failed to load settlement-007 scenario {scenario_path}: {exc}"
        ) from exc

    if expected_scenario_sha256 is not None:
        if not isinstance(expected_scenario_sha256, str) or not SHA256_RE.match(
            expected_scenario_sha256
        ):
            raise Settlement007ContributionError(
                "expected_scenario_sha256 must be 64 lowercase hex characters"
            )
        if actual_sha != expected_scenario_sha256:
            raise Settlement007ContributionError(
                f"Scenario v7 SHA-256 mismatch for {scenario_path}: "
                f"observed {actual_sha}, expected {expected_scenario_sha256}"
            )

    if scenario.get("primary_tie_break_mode") != PRIMARY_TIE_BREAK_MODE:
        raise Settlement007ContributionError(
            f"Scenario {scenario_path} expected primary_tie_break_mode "
            f"{PRIMARY_TIE_BREAK_MODE!r}, got {scenario.get('primary_tie_break_mode')!r}"
        )

    sites_by_id = {s["site_id"]: s for s in scenario["sites"]}
    missing_sites = [s for s in ACTIVE_RESEARCH_SITES if s not in sites_by_id]
    if missing_sites:
        raise Settlement007ContributionError(
            f"Scenario {scenario_path} missing expected active research sites: "
            f"{', '.join(missing_sites)}"
        )

    ship_tier = sites_by_id["deep-space-ship"].get("tier")
    if ship_tier != "comparative_transit_ledger":
        raise Settlement007ContributionError(
            f"Scenario {scenario_path} expected deep-space-ship tier "
            f"'comparative_transit_ledger', got {ship_tier!r}"
        )

    zone_repos = {z["zone_id"]: set(z["repos"]) for z in scenario["zones"]}
    if ZONE_ID not in zone_repos or REPO_NAME not in zone_repos[ZONE_ID]:
        raise Settlement007ContributionError(
            f"Scenario {scenario_path} does not assign {REPO_NAME!r} to zone {ZONE_ID!r}"
        )

    declared_repos = set(scenario["contributing_repos"])
    retired_repos = {r["repo"] for r in scenario["retired_repos"]}
    for dep_repo in ACTIVE_DEPENDENCY_REPOS:
        if dep_repo not in declared_repos:
            raise Settlement007ContributionError(
                f"Scenario {scenario_path} missing expected active dependency repo {dep_repo!r}"
            )
    for retired_repo in RETIRED_PRIOR_DEPENDENCY_REPOS:
        if retired_repo in declared_repos:
            raise Settlement007ContributionError(
                f"Scenario {scenario_path} unexpectedly lists retired repo {retired_repo!r} as active"
            )
        if retired_repo not in retired_repos:
            raise Settlement007ContributionError(
                f"Scenario {scenario_path} missing retired audit record for {retired_repo!r}"
            )

    return scenario, actual_sha


def build_settlement_007_contribution(
    *,
    scenario_path: Path = DEFAULT_SCENARIO_V7_PATH,
    expected_scenario_sha256: str | None = PINNED_SCENARIO_V7_SHA256,
    repo_root: Path = REPO_ROOT,
) -> dict[str, Any]:
    """Build and strictly validate the canonical operations-contribution/5 object."""
    scenario, scenario_sha = load_pinned_scenario_v7(
        scenario_path, expected_scenario_sha256=expected_scenario_sha256
    )

    try:
        gate_summary = build_gate_readiness_summary(repo_root=repo_root)
    except (GateReadinessError, SettlementContributionError) as exc:
        raise Settlement007ContributionError(
            f"Read-only gate-readiness and ocular-evidence verification failed: {exc}"
        ) from exc

    try:
        _, vc_manifest = build_virtual_cell_fixtures(
            scenario_path=scenario_path,
            expected_scenario_sha256=expected_scenario_sha256,
            repo_root=repo_root,
        )
    except (VirtualCellFixtureError, SettlementContributionError) as exc:
        raise Settlement007ContributionError(
            f"Virtual-cell dry-run fixture verification failed: {exc}"
        ) from exc

    vc_manifest_sha = sha256_bytes(canonical_json_bytes(vc_manifest))
    atlas_pin = vc_manifest["atlas_pin"]
    core_pins = {item["path"]: item["sha256"] for item in gate_summary["pinned_artifacts"]}
    ref_pins = {
        item["path"]: item["sha256"]
        for item in gate_summary["pinned_optics_and_washout_reference_artifacts"]
    }
    fixture_pins = {item["filename"]: item["sha256"] for item in vc_manifest["fixtures"]}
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
            "task_id": f"{REPO_NAME}:gate-readiness-and-triage-hook-audit",
            "title": (
                "Read-only G1..G5, G7 / M0..M6 gate-readiness pinning and "
                "GSE199013 offline dry-run virtual-cell fixture audit"
            ),
            "zone_id": ZONE_ID,
            "site_ids": list(active_sites),
            "required_skills": ["data_review_evidence"],
            "safety_class": "S0_software_only",
            "hours_per_week": "0.25",
            "status": "declared_assumption",
            "source_ref": "analysis/virtual_cell_request_fixtures.py",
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

    virtual_cell_hooks = build_virtual_cell_tool_hooks()

    gates: list[str] = [
        (
            "AI-assisted personal hobby and learning prototype (agent-run; owner review "
            "pending); all settlement-007 weekly task hours, paired-washout simulations, "
            "measured-melanin optics QC runs, strata reporting fixtures, gate-readiness "
            "summaries, and GSE199013 dry-run virtual-cell fixtures are synthetic and "
            "illustrative under primary tie-break policy prefer_non_humanoid_stationary_first."
        ),
        (
            "Non-clinical cosmetic ocular-pigmentation and washout evidence auditing only: "
            "makes zero biological aging-hallmark, anti-aging, longevity-intervention, "
            "clinical, medical, ocular-delivery, or therapeutic claims "
            "(human_intervention_authorized=false; confirmatory_claim_allowed=false; "
            "longevity_links=[] and longevity_hallmarks=[] on all 5 tasks)."
        ),
        (
            "All owner wet-lab, facility-quote, optics-calibration, iris-cell sourcing, "
            "and feasibility-verdict gates remain not_started (gates_status='G0..G7 not_met'; "
            "M0 groundwork in progress with owner actions pending; "
            "owner_thresholds_confirmed=false; owner_wet_lab_gates_pending=true; "
            "committed_spend_usd=0; quotes_sent=0; "
            "scientific_review=not_established_by_this_tool in desk receipts and "
            "unrecorded_in_catalog in Research Desk handoffs)."
        ),
        (
            "All 6 virtual_cell_tool_hooks entries (arc-state-se, arc-state-st, cellgemma, "
            "luna-epfl, omtx-hosted-bio, tahoe-x1) under examples/settlement-007/virtual-cell-fixtures/ "
            "are strictly offline_dry_run_fixture capped at in_silico_or_synthetic_only "
            "(wet_lab_validation_required=true, clinical_or_therapeutic_authorized=false, "
            "gates_status='G0..G7 not_met', human_intervention_authorized=false, "
            "confirmatory_claim_allowed=false, old_fraction_isotope_tracking_substituted=false), "
            "anchored to GSE199013 (57,422 nuclei; 6 overlapping donor labels are NOT "
            "independent biological replicates) and never count toward empirical E1-E4 longevity_links."
        ),
        (
            "Mandatory isotope old/new readout (old_fraction) must be retained in every "
            "candidate washout design (old_fraction_isotope_tracking_substituted=false); "
            "paired-washout and donor/plate strata counts remain descriptive per scenario only "
            "(no cross-scenario pooling, no Wilson intervals, missing strata never coerced to zero)."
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
            "habitability_assessed remains false across all 9 settlement-007 sites; "
            "all 6 retired settlement-004 repos (including regen-benchmark-kit) are "
            "excluded from live dependencies."
        ),
        (
            "Read-only provenance pins verified without mutation: "
            f"examples/settlement-007/scenario.json (sha256={scenario_sha}), "
            f"examples/settlement-007/virtual-cell-fixtures/manifest.json (sha256={vc_manifest_sha}), "
            f"analysis/iris-atlas-run-2026-10-17/summary.json (sha256={atlas_pin['sha256']}), "
            f"cellgemma-iris-melanocyte.json (sha256={fixture_pins['cellgemma-iris-melanocyte.json']}), "
            f"arc-state-st-iris-selectivity.json (sha256={fixture_pins['arc-state-st-iris-selectivity.json']}), "
            f"arc-state-se-gse199013-donors.json (sha256={fixture_pins['arc-state-se-gse199013-donors.json']}), "
            f"tahoe-x1-iris-compounds.json (sha256={fixture_pins['tahoe-x1-iris-compounds.json']}), "
            f"luna-iris-stroma-ipe-3d.json (sha256={fixture_pins['luna-iris-stroma-ipe-3d.json']}), "
            f"omtx-tyr-tpcn2-screen.json (sha256={fixture_pins['omtx-tyr-tpcn2-screen.json']}), "
            f"research/evidence-gap-matrix.md (sha256={core_pins['research/evidence-gap-matrix.md']}), "
            f"research/milestone-budget-ledger.md (sha256={core_pins['research/milestone-budget-ledger.md']}), "
            f"research/feasibility-verdict-v2.md (sha256={core_pins['research/feasibility-verdict-v2.md']}), "
            f"research/iris-cell-sourcing-note.md (sha256={core_pins['research/iris-cell-sourcing-note.md']}), "
            f"analysis/gate_criteria.json (sha256={core_pins['analysis/gate_criteria.json']}), "
            "analysis/optics-v1-measured-melanin-run-2026-11-09/gate_status.json "
            f"(sha256={core_pins['analysis/optics-v1-measured-melanin-run-2026-11-09/gate_status.json']}), "
            "analysis/washout-paired-design-simulation-run-2026-11-15/receipt.json "
            f"(sha256={ref_pins['analysis/washout-paired-design-simulation-run-2026-11-15/receipt.json']}), "
            f"analysis/strata-reporting-fixture.json (sha256={ref_pins['analysis/strata-reporting-fixture.json']}), "
            f"analysis/melanin-spectra/sarna_swartz_1988_eumelanin.csv (sha256={ref_pins['analysis/melanin-spectra/sarna_swartz_1988_eumelanin.csv']}), "
            f"analysis/melanin-spectra/sarna_swartz_1988_pheomelanin.csv (sha256={ref_pins['analysis/melanin-spectra/sarna_swartz_1988_pheomelanin.csv']}), "
            f"analysis/cie-tables/CIE_xyz_1931_2deg.csv (sha256={ref_pins['analysis/cie-tables/CIE_xyz_1931_2deg.csv']}), "
            f"and analysis/cie-tables/CIE_std_illum_D65.csv (sha256={ref_pins['analysis/cie-tables/CIE_std_illum_D65.csv']})."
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
                "Canonical settlement-007 9-site / 14-active-repo (+ 6 retired repos "
                "pinned read-only) operations scenario contract "
                "(settlement-operations-scenario/5), vendored validator "
                "(settlement_007_contract.py), virtual_cell_tool_hooks fail-closed schema "
                "(capped at in_silico_or_synthetic_only), primary tie-break policy "
                "prefer_non_humanoid_stationary_first, and crew capacity baselines across "
                "the 6 enclosed habitats plus deep-space-ship (comparative_transit_ledger "
                "via 5/5 synthetic ledgers; BG-001..015 unresolved, sustainability "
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
                "Research Desk evidence desk, software-agent provenance indexing for "
                "medical-research receipts (desk-receipt/1), and live virtual-cell request "
                "validators (cellgemma-perturbation-request/1, arc-state-st-request/1, "
                "arc-state-se-request/1, tahoe-x1-request/1, luna-spatial-request/1, "
                "omtx-screen-request/1) against which all 6 GSE199013 anterior-stromal "
                "melanocyte dry-run fixtures validate offline under G0..G7 not_met "
                "(evidence_depth_cap=in_silico_or_synthetic_only, "
                "human_intervention_authorized=false, confirmatory_claim_allowed=false)."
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
            "virtual_cell_tool_hooks": virtual_cell_hooks,
            "gates": gates,
            "dependencies": dependencies,
        }
    )

    errors = validate_contribution(
        contribution, scenario, scenario_sha, repo_root=repo_root, raise_on_error=False
    )
    if errors:
        raise Settlement007ContributionError(
            "Built invalid settlement-007 operations contribution: " + "; ".join(errors)
        )
    return contribution


def _protected_paths(scenario_path: Path) -> tuple[Path, ...]:
    return (
        scenario_path,
        DEFAULT_SCENARIO_V7_PATH,
        VENDORED_CONTRACT_V7_MODULE_PATH,
        Path(__file__).resolve(),
        ROOT / "virtual_cell_request_fixtures.py",
        ROOT / "gate_readiness_summary.py",
        ROOT / "settlement_006_contract.py",
        ROOT / "settlement_006_contribution.py",
        ROOT / "settlement_005_contract.py",
        ROOT / "settlement_005_contribution.py",
        ROOT / "settlement_004_contract.py",
        ROOT / "settlement_004_contribution.py",
        ROOT / "settlement_operations.py",
        DEFAULT_ATLAS_SUMMARY_PATH,
        ROOT / "iris-atlas-run-2026-10-17",
        DEFAULT_PAIRED_WASHOUT_DIR,
        DEFAULT_ASSUMPTIONS,
        DEFAULT_FIXTURE,
        DEFAULT_EVIDENCE_GAP_MATRIX,
        DEFAULT_MILESTONE_LEDGER_PATH,
        DEFAULT_FEASIBILITY_VERDICT_PATH,
        DEFAULT_IRIS_CELL_SOURCING_PATH,
        DEFAULT_GATE_CRITERIA_PATH,
        DEFAULT_OPTICS_GATE_STATUS_PATH,
        DEFAULT_EUMELANIN_SPECTRUM_PATH,
        DEFAULT_PHEOMELANIN_SPECTRUM_PATH,
        DEFAULT_CIE_OBSERVER_PATH,
        DEFAULT_CIE_ILLUMINANT_PATH,
        REPO_ROOT / "research",
        REPO_ROOT / "examples" / "settlement-001",
        REPO_ROOT / "examples" / "settlement-002",
        REPO_ROOT / "examples" / "settlement-003",
        REPO_ROOT / "examples" / "settlement-004",
        REPO_ROOT / "examples" / "settlement-005",
        REPO_ROOT / "examples" / "settlement-006",
        DEFAULT_FIXTURES_DIR,
    )


def _cmd_emit_settlement_007(args: argparse.Namespace) -> int:
    try:
        out_path: Path | None = None
        if str(args.out) != "-":
            out_path = Path(args.out)
            _check_safe_output_path(out_path, _protected_paths(args.scenario))
        contribution = build_settlement_007_contribution(
            scenario_path=args.scenario,
            expected_scenario_sha256=args.expected_scenario_sha256,
            repo_root=args.repo_root,
        )
        payload = canonical_json_bytes(contribution)
        if out_path is None:
            sys.stdout.buffer.write(payload)
            return 0
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_bytes(payload)
        print(f"Wrote {out_path} ({len(payload)} bytes, sha256={sha256_bytes(payload)})")
    except (
        ContractError,
        SettlementContributionError,
        GateReadinessError,
        VirtualCellFixtureError,
        OSError,
    ) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    return 0


def _cmd_check(args: argparse.Namespace) -> int:
    try:
        contract_sha, contract_bytes = _verify_file_pin(
            args.vendored_contract,
            args.expected_contract_sha256,
            "Vendored settlement_007_contract.py",
            expected_bytes=(
                PINNED_CONTRACT_V7_MODULE_BYTES
                if args.expected_contract_sha256 == PINNED_CONTRACT_V7_MODULE_SHA256
                else None
            ),
        )
        scenario, scenario_sha = load_pinned_scenario_v7(
            args.scenario,
            expected_scenario_sha256=args.expected_scenario_sha256,
        )
        rebuilt = build_settlement_007_contribution(
            scenario_path=args.scenario,
            expected_scenario_sha256=args.expected_scenario_sha256,
            repo_root=args.repo_root,
        )
        rebuilt_bytes = canonical_json_bytes(rebuilt)
        committed_obj, committed_bytes = load_strict_json(args.contribution)

        fixtures_by_name, rebuilt_manifest = build_virtual_cell_fixtures(
            scenario_path=args.scenario,
            expected_scenario_sha256=args.expected_scenario_sha256,
            repo_root=args.repo_root,
        )
        fixtures_dir = Path(args.fixtures_dir)
        for filename, fixture_obj in sorted(fixtures_by_name.items()):
            fpath = fixtures_dir / filename
            _, fbytes = load_strict_json(fpath)
            if fbytes != canonical_json_bytes(fixture_obj):
                print(f"DRIFT: {fpath} differs from re-emitted fixture bytes", file=sys.stderr)
                return 2
        _, committed_manifest_bytes = load_strict_json(fixtures_dir / "manifest.json")
        if committed_manifest_bytes != canonical_json_bytes(rebuilt_manifest):
            print(
                f"DRIFT: {fixtures_dir / 'manifest.json'} differs from re-emitted manifest bytes",
                file=sys.stderr,
            )
            return 2
    except (
        ContractError,
        SettlementContributionError,
        GateReadinessError,
        VirtualCellFixtureError,
        OSError,
    ) as exc:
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

    if committed_obj.get("longevity_links") != [] or any(
        t.get("longevity_hallmarks") != [] for t in committed_obj.get("tasks", [])
    ):
        print(f"INVALID: non-empty longevity claims in {args.contribution}", file=sys.stderr)
        return 2

    hooks = committed_obj.get("virtual_cell_tool_hooks", [])
    if len(hooks) != 6 or any(
        h.get("adapter_status") != ADAPTER_STATUS
        or h.get("evidence_depth_cap") != VIRTUAL_CELL_EVIDENCE_DEPTH_CAP
        or h.get("wet_lab_validation_required") is not True
        or h.get("clinical_or_therapeutic_authorized") is not False
        for h in hooks
    ):
        print(
            f"INVALID: virtual_cell_tool_hooks standing guardrails violated in {args.contribution}",
            file=sys.stderr,
        )
        return 2

    print(
        f"OK: contract={contract_sha[:12]} ({contract_bytes} bytes), "
        f"scenario={scenario_sha[:12]} ({PINNED_SCENARIO_V7_BYTES} bytes), "
        f"vc_manifest={sha256_bytes(committed_manifest_bytes)[:12]} ({len(committed_manifest_bytes)} bytes), "
        f"contribution={sha256_bytes(committed_bytes)[:12]} ({len(committed_bytes)} bytes, "
        f"tasks={len(committed_obj['tasks'])}, capabilities={len(committed_obj['capabilities'])}, "
        f"longevity_links={len(committed_obj['longevity_links'])}, "
        f"virtual_cell_tool_hooks={len(hooks)}, "
        f"dependencies={len(committed_obj['dependencies'])}, gates_status='{GATES_STATUS}')"
    )
    return 0


def build_parser() -> argparse.ArgumentParser:
    """Build the settlement-007 operations contribution CLI parser."""
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    p_emit = sub.add_parser(
        "emit-settlement-007",
        aliases=["emit"],
        help="Emit canonical examples/settlement-007/operations-contribution.json.",
    )
    p_emit.add_argument("--scenario", type=Path, default=DEFAULT_SCENARIO_V7_PATH)
    p_emit.add_argument("--expected-scenario-sha256", default=PINNED_SCENARIO_V7_SHA256)
    p_emit.add_argument("--out", default=str(DEFAULT_CONTRIBUTION_V7_PATH))
    p_emit.add_argument("--repo-root", type=Path, default=REPO_ROOT)
    p_emit.set_defaults(func=_cmd_emit_settlement_007)

    p_chk = sub.add_parser(
        "check",
        help=(
            "Verify vendored contract/scenario pins, GSE199013 dry-run fixtures, "
            "byte-exact contribution v5, and source_refs."
        ),
    )
    p_chk.add_argument("--scenario", type=Path, default=DEFAULT_SCENARIO_V7_PATH)
    p_chk.add_argument("--expected-scenario-sha256", default=PINNED_SCENARIO_V7_SHA256)
    p_chk.add_argument("--contribution", type=Path, default=DEFAULT_CONTRIBUTION_V7_PATH)
    p_chk.add_argument("--fixtures-dir", type=Path, default=DEFAULT_FIXTURES_DIR)
    p_chk.add_argument("--vendored-contract", type=Path, default=VENDORED_CONTRACT_V7_MODULE_PATH)
    p_chk.add_argument("--expected-contract-sha256", default=PINNED_CONTRACT_V7_MODULE_SHA256)
    p_chk.add_argument("--repo-root", type=Path, default=REPO_ROOT)
    p_chk.set_defaults(func=_cmd_check)

    return parser


def main(argv: list[str] | None = None) -> int:
    """CLI entry point."""
    args = build_parser().parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
