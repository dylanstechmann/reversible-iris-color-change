#!/usr/bin/env python3
"""Emit settlement-002 multi-site ocular boundary summary, contribution, and Desk handoff.

Reuses the read-only ocular-evidence boundary verification in
``analysis/settlement_contribution.py`` (``build_ocular_evidence_boundary_summary()``)
without mutating any pinned evidence-gap matrix, paired-washout archive,
strata reporting fixture, or settlement-001 artifact, and additionally verifies
the SHA-256 pins of the measured Sarna & Swartz (1988) melanin extinction
spectra and the vendored ``examples/settlement-002/scenario.json``.

Produces:
1. A 7-site non-clinical ocular lighting, UV, and radiation evidence boundary
   summary (``iris-color-without-contacts/ocular-multisite-boundary-summary/1``),
2. A canonical ``settlement-contribution/2`` JSON artifact
   (``examples/settlement-002/contribution.json``) with all 9 physical
   resources remaining honestly ``not_assessed`` (``null``, never imputed)
   across all 7 sites (``evidence_or_dimensionless_only`` by design), and
3. A canonical Research Desk handoff packet (``settlement-desk-handoff/1``) at
   ``examples/settlement-002/desk-handoff.json`` for ``regen-workbench``.

AI-assisted personal hobby and learning prototype for non-clinical evidence
auditing only; no clinical, medical, ocular-delivery, therapeutic, wet-lab, or
habitation readiness is claimed. ``human_intervention_authorized=false``,
``confirmatory_claim_allowed=false``, ``BG-001..015`` remain UNRESOLVED, and
``sustainability`` remains ``not_assessed``.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path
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
    CANONICAL_RESOURCES,
    EXTENSION_SERVICE_RE,
    PINNED_PAIRED_RECEIPT_SHA256,
    REPO_NAME,
    REQUIRED_DEPENDENCY_KEYS,
    REQUIRED_RESOURCE_KEYS,
    REQUIRED_SERVICE_KEYS,
    SHA256_RE,
    VALID_RESOURCE_DIRECTIONS,
    VALID_RESOURCE_STATUSES,
    VALID_SERVICE_DIRECTIONS,
    VALID_SERVICE_STATUSES,
    ZONE_ID,
    SettlementContributionError,
    _check_safe_output_path,
    _find_forbidden_keys,
    _format_strata_digest,
    _is_nonempty_str,
    _is_valid_nonnegative_number,
    build_ocular_evidence_boundary_summary,
    canonical_json_bytes,
    load_strict_json_bytes,
    sha256_bytes,
)

SCENARIO_V2_SCHEMA = "settlement-scenario/2"
CONTRIBUTION_V2_SCHEMA = "settlement-contribution/2"
DESK_HANDOFF_SCHEMA = "settlement-desk-handoff/1"
MULTISITE_BOUNDARY_SCHEMA = (
    "iris-color-without-contacts/ocular-multisite-boundary-summary/1"
)

SERVICE_ID = "ocular_pharmacology_evidence"
SCIENTIFIC_REVIEW_HANDOFF: str = (
    "unrecorded_in_catalog"
)

DEFAULT_SCENARIO_V2_PATH = REPO_ROOT / "examples" / "settlement-002" / "scenario.json"
DEFAULT_CONTRIBUTION_V2_PATH = (
    REPO_ROOT / "examples" / "settlement-002" / "contribution.json"
)
DEFAULT_DESK_HANDOFF_PATH = (
    REPO_ROOT / "examples" / "settlement-002" / "desk-handoff.json"
)
PROTECTED_SETTLEMENT_001_DIR = REPO_ROOT / "examples" / "settlement-001"

PINNED_SCENARIO_V2_SHA256 = (
    "6ea84242c01b3dfdb44ce62723e6de99651c0ccab531f7f120cfd0ea1b35e9ea"
)
PINNED_SCENARIO_V2_BYTES = 9129

DEFAULT_EUMELANIN_SPECTRUM_PATH = (
    ROOT / "melanin-spectra" / "sarna_swartz_1988_eumelanin.csv"
)
DEFAULT_PHEOMELANIN_SPECTRUM_PATH = (
    ROOT / "melanin-spectra" / "sarna_swartz_1988_pheomelanin.csv"
)
PINNED_EUMELANIN_SPECTRUM_SHA256 = (
    "103a08947ae68d86fd013abbe5e7d443f2ab3fc45d8953110c340ddaec110e63"
)
PINNED_PHEOMELANIN_SPECTRUM_SHA256 = (
    "7cbd64699fef8e319d1503fd8651f954ba6886ffe6e4d7d8623ab37726488df5"
)

CANONICAL_SITES_SORTED: tuple[str, ...] = (
    "earth-subsurface",
    "earth-underwater",
    "mars-subsurface",
    "moon-subsurface",
    "orbital-station",
    "satellite-platform",
    "sky-island",
)

VALID_SITE_TIERS = frozenset({"priority_integrated", "comparative_exploration"})
VALID_APPLICABILITIES = frozenset({"applicable", "limited_envelope", "not_applicable"})

REQUIRED_SCENARIO_V2_KEYS = frozenset(
    {
        "schema",
        "scenario_id",
        "synthetic",
        "disclaimer",
        "horizon_days",
        "population",
        "resources",
        "sites",
        "deferred_sites",
        "zones",
        "services",
    }
)
REQUIRED_SITE_META_KEYS = frozenset(
    {
        "site_id",
        "title",
        "tier",
        "gravity_g",
        "atmosphere_mode",
        "resupply_mode",
        "source_fixture",
    }
)
REQUIRED_CONTRIBUTION_V2_KEYS = frozenset(
    {
        "schema",
        "scenario_id",
        "scenario_sha256",
        "repo",
        "zone_id",
        "synthetic",
        "site_profiles",
        "services",
        "dependencies",
        "gates",
        "generated_by",
    }
)
REQUIRED_SITE_PROFILE_KEYS = frozenset(
    {"site_id", "applicability", "applicability_note", "resources"}
)
REQUIRED_DESK_HANDOFF_KEYS = frozenset(
    {
        "schema",
        "scenario_id",
        "repo",
        "zone_id",
        "service_id",
        "synthetic",
        "scientific_review",
        "confirmatory_claim_allowed",
        "pinned_artifacts",
        "summary",
        "open_gates",
        "generated_by",
    }
)
REQUIRED_PINNED_ARTIFACT_KEYS = frozenset({"path", "sha256", "bytes", "role"})

GENERATED_BY_COMMAND = (
    "python3 -B analysis/settlement_multisite.py "
    "--scenario examples/settlement-002/scenario.json "
    "--out examples/settlement-002/contribution.json "
    "--desk-handoff-out examples/settlement-002/desk-handoff.json"
)


class SettlementMultisiteError(SettlementContributionError):
    """Raised when settlement-002 scenario, boundary, contribution, or handoff checks fail."""


def _rel_posix(path: Path, repo_root: Path = REPO_ROOT) -> str:
    try:
        return path.resolve().relative_to(repo_root.resolve()).as_posix()
    except ValueError:
        return path.as_posix()


def _verify_pinned_file(
    path: Path,
    expected_sha256: str | None,
    label: str,
) -> tuple[bytes, str]:
    if not path.is_file():
        raise SettlementMultisiteError(f"{label} file does not exist: {path}")
    raw = path.read_bytes()
    actual_sha = sha256_bytes(raw)
    if expected_sha256 is not None:
        if not isinstance(expected_sha256, str) or not SHA256_RE.match(expected_sha256):
            raise SettlementMultisiteError(
                f"{label} expected SHA-256 must be a 64-character lowercase hex string"
            )
        if actual_sha != expected_sha256:
            raise SettlementMultisiteError(
                f"{label} SHA-256 mismatch for {path}: "
                f"observed {actual_sha}, expected {expected_sha256}"
            )
    return raw, actual_sha


def load_strict_scenario_v2(
    scenario_path: Path = DEFAULT_SCENARIO_V2_PATH,
    *,
    expected_scenario_sha256: str | None = PINNED_SCENARIO_V2_SHA256,
) -> tuple[dict[str, Any], str]:
    """Load, hash, and strictly validate a vendored settlement-scenario/2 file."""
    raw, actual_sha = _verify_pinned_file(
        scenario_path, expected_scenario_sha256, "Scenario v2"
    )
    try:
        obj = load_strict_json_bytes(raw, label=str(scenario_path))
    except SettlementContributionError as exc:
        raise SettlementMultisiteError(str(exc)) from exc
    if not isinstance(obj, dict):
        raise SettlementMultisiteError(f"{scenario_path}: root must be a JSON object")

    missing = sorted(REQUIRED_SCENARIO_V2_KEYS - set(obj.keys()))
    extra = sorted(set(obj.keys()) - REQUIRED_SCENARIO_V2_KEYS)
    if missing:
        raise SettlementMultisiteError(
            f"{scenario_path}: missing required scenario keys: {', '.join(missing)}"
        )
    if extra:
        raise SettlementMultisiteError(
            f"{scenario_path}: unexpected scenario keys: {', '.join(extra)}"
        )
    if obj.get("schema") != SCENARIO_V2_SCHEMA:
        raise SettlementMultisiteError(
            f"{scenario_path}: schema must be {SCENARIO_V2_SCHEMA!r}, got {obj.get('schema')!r}"
        )
    if not _is_nonempty_str(obj.get("scenario_id")):
        raise SettlementMultisiteError(
            f"{scenario_path}: scenario_id must be a non-empty string"
        )
    if obj.get("synthetic") is not True:
        raise SettlementMultisiteError(f"{scenario_path}: synthetic must be JSON true")
    if not _is_nonempty_str(obj.get("disclaimer")):
        raise SettlementMultisiteError(
            f"{scenario_path}: disclaimer must be a non-empty string"
        )

    horizon = obj.get("horizon_days")
    if not isinstance(horizon, int) or isinstance(horizon, bool) or horizon <= 0:
        raise SettlementMultisiteError(
            f"{scenario_path}: horizon_days must be a positive integer"
        )

    pop = obj.get("population")
    if (
        not isinstance(pop, dict)
        or not isinstance(pop.get("residents"), int)
        or isinstance(pop.get("residents"), bool)
        or pop["residents"] <= 0
    ):
        raise SettlementMultisiteError(
            f"{scenario_path}: population.residents must be a positive integer"
        )

    resources = obj.get("resources")
    if (
        not isinstance(resources, list)
        or not resources
        or not all(_is_nonempty_str(r) for r in resources)
        or len(set(resources)) != len(resources)
    ):
        raise SettlementMultisiteError(
            f"{scenario_path}: resources must be a non-empty unique list of strings"
        )
    missing_canon = [r for r in CANONICAL_RESOURCES if r not in resources]
    if missing_canon:
        raise SettlementMultisiteError(
            f"{scenario_path}: missing canonical resources: {', '.join(missing_canon)}"
        )

    sites = obj.get("sites")
    if not isinstance(sites, list) or not sites:
        raise SettlementMultisiteError(f"{scenario_path}: sites must be a non-empty list")
    site_ids: set[str] = set()
    for idx, site in enumerate(sites):
        if not isinstance(site, dict) or set(site.keys()) != REQUIRED_SITE_META_KEYS:
            raise SettlementMultisiteError(
                f"{scenario_path}: sites[{idx}] must have exact keys "
                f"{sorted(REQUIRED_SITE_META_KEYS)}"
            )
        sid = site["site_id"]
        if not _is_nonempty_str(sid):
            raise SettlementMultisiteError(
                f"{scenario_path}: sites[{idx}].site_id must be a non-empty string"
            )
        if sid in site_ids:
            raise SettlementMultisiteError(
                f"{scenario_path}: duplicate site_id {sid!r}"
            )
        site_ids.add(sid)
        if site["tier"] not in VALID_SITE_TIERS:
            raise SettlementMultisiteError(
                f"{scenario_path}: sites[{idx}].tier invalid: {site['tier']!r}"
            )
        if not _is_valid_nonnegative_number(site["gravity_g"]):
            raise SettlementMultisiteError(
                f"{scenario_path}: sites[{idx}].gravity_g must be finite non-negative"
            )
        for key in ("title", "atmosphere_mode", "resupply_mode", "source_fixture"):
            if not _is_nonempty_str(site[key]):
                raise SettlementMultisiteError(
                    f"{scenario_path}: sites[{idx}].{key} must be a non-empty string"
                )
    if tuple(sorted(site_ids)) != CANONICAL_SITES_SORTED:
        raise SettlementMultisiteError(
            f"{scenario_path}: expected 7 canonical sites {list(CANONICAL_SITES_SORTED)}, "
            f"got {sorted(site_ids)}"
        )

    deferred = obj.get("deferred_sites")
    if not isinstance(deferred, list):
        raise SettlementMultisiteError(f"{scenario_path}: deferred_sites must be a list")
    for idx, item in enumerate(deferred):
        if not isinstance(item, dict):
            raise SettlementMultisiteError(
                f"{scenario_path}: deferred_sites[{idx}] must be an object"
            )
        for key in ("site_id", "status", "boundary_ref", "reason"):
            if not _is_nonempty_str(item.get(key)):
                raise SettlementMultisiteError(
                    f"{scenario_path}: deferred_sites[{idx}].{key} must be a non-empty string"
                )

    zones = obj.get("zones")
    if not isinstance(zones, list) or not zones:
        raise SettlementMultisiteError(f"{scenario_path}: zones must be a non-empty list")
    zone_map: dict[str, set[str]] = {}
    for idx, zone in enumerate(zones):
        if not isinstance(zone, dict) or not _is_nonempty_str(zone.get("zone_id")):
            raise SettlementMultisiteError(
                f"{scenario_path}: zones[{idx}] must be an object with non-empty zone_id"
            )
        zid = zone["zone_id"]
        if zid in zone_map:
            raise SettlementMultisiteError(
                f"{scenario_path}: duplicate zone_id {zid!r}"
            )
        repos = zone.get("repos")
        if (
            not isinstance(repos, list)
            or not repos
            or not all(_is_nonempty_str(r) for r in repos)
        ):
            raise SettlementMultisiteError(
                f"{scenario_path}: zones[{idx}].repos must be a non-empty list of strings"
            )
        zone_map[zid] = set(repos)

    if ZONE_ID not in zone_map or REPO_NAME not in zone_map[ZONE_ID]:
        raise SettlementMultisiteError(
            f"{scenario_path}: expected repo {REPO_NAME!r} declared under zone {ZONE_ID!r}"
        )

    services = obj.get("services")
    if not isinstance(services, list) or not services:
        raise SettlementMultisiteError(
            f"{scenario_path}: services must be a non-empty list"
        )
    service_ids: set[str] = set()
    for idx, svc in enumerate(services):
        if not isinstance(svc, dict) or not _is_nonempty_str(svc.get("service_id")):
            raise SettlementMultisiteError(
                f"{scenario_path}: services[{idx}] must be an object with non-empty service_id"
            )
        sid = svc["service_id"]
        if sid in service_ids:
            raise SettlementMultisiteError(
                f"{scenario_path}: duplicate service_id {sid!r}"
            )
        service_ids.add(sid)

    for required_sid in (
        "ocular_pharmacology_evidence",
        "evidence_desk",
        "power_and_water_utilities",
    ):
        if required_sid not in service_ids:
            raise SettlementMultisiteError(
                f"{scenario_path}: missing required canonical service {required_sid!r}"
            )

    return obj, actual_sha


def _site_boundary_definitions() -> dict[str, dict[str, Any]]:
    """Return deterministic 7-site non-clinical ocular lighting/UV/radiation boundaries."""
    return {
        "earth-subsurface": {
            "applicability": "applicable",
            "illumination_regime": "controlled_terrestrial_subsurface_led",
            "uv_radiation_regime": "overburden_shielded_low_ambient_uv",
            "gravity_context": "terrestrial_1g",
            "unmodeled_evidence_gaps": [
                "non_d65_subsurface_led_spectral_power_distribution_optics_calibration_G3",
                "all_owner_wet_lab_and_paired_washout_gates_G1_to_G5_G7_pending",
            ],
            "applicability_note": (
                "Non-clinical ocular pharmacology evidence auditing applies directly at "
                "this 1.0 g terrestrial subsurface site under controlled indoor/LED "
                "illumination shielded from outdoor solar UV, anchoring the pinned "
                "paired-washout, mandatory old_fraction strata-audit, and CIE D65 optics "
                "boundaries; artificial LED spectra versus CIE D65 (gate G3) and all "
                "owner wet-lab gates (G1-G5, G7; M1-M6) remain unevaluated/pending, "
                "human_intervention_authorized=false, and all 9 physical resources "
                "remain not_assessed by design."
            ),
        },
        "earth-underwater": {
            "applicability": "limited_envelope",
            "illumination_regime": "controlled_subsea_enclosed_led",
            "uv_radiation_regime": "water_column_attenuated_ambient_uv",
            "gravity_context": "terrestrial_1g_pressurized_subsea",
            "unmodeled_evidence_gaps": [
                "non_d65_enclosed_subsea_led_colorimetry_calibration_G3",
                "pressurized_subsea_ambient_physiology_on_ocular_pigment_kinetics",
                "all_owner_wet_lab_and_paired_washout_gates_G1_to_G5_G7_pending",
            ],
            "applicability_note": (
                "Limited non-clinical ocular evidence envelope: this 1.0 g pressurized "
                "subsea habitat relies on controlled enclosed LED illumination with "
                "attenuated ambient UV and interruptible surface umbilicals; descriptive "
                "washout/strata auditing remains non-clinical and off-line, while "
                "non-D65 subsea LED colorimetry (G3) and hyperbaric/enclosed subsea "
                "ocular-pigmentation kinetics are unmodeled, human_intervention_authorized=false, "
                "and all 9 physical resources remain not_assessed by design."
            ),
        },
        "mars-subsurface": {
            "applicability": "limited_envelope",
            "illumination_regime": "pressurized_subsurface_artificial_led_interior",
            "uv_radiation_regime": "mars_surface_uv_and_gcr_sep_external_hazard",
            "gravity_context": "partial_gravity_0_38g",
            "unmodeled_evidence_gaps": [
                "martian_surface_uv_and_cosmic_radiation_ocular_melanin_photophysics",
                "partial_gravity_0_38g_ocular_fluid_and_melanocyte_kinetics",
                "non_d65_habitat_led_optics_calibration_G3",
            ],
            "applicability_note": (
                "Limited non-clinical ocular evidence envelope: pressurized Martian "
                "subsurface operations (0.38 g, thin CO2 exterior, infrequent transfer "
                "windows) combine artificial subsurface lighting with elevated external "
                "Martian UV and galactic cosmic radiation; ocular-melanin UV/cosmic-"
                "radiation photophysics (beyond 550-nm-normalized Sarna & Swartz visible "
                "extinction shapes), 0.38 g ocular tissue kinetics, and non-D65 LED "
                "optics calibration (G3) remain unmodeled, human_intervention_authorized=false, "
                "and all 9 physical resources remain not_assessed by design."
            ),
        },
        "moon-subsurface": {
            "applicability": "limited_envelope",
            "illumination_regime": "pressurized_subsurface_artificial_led_interior",
            "uv_radiation_regime": "unattenuated_solar_uv_and_lunar_cosmic_radiation_external",
            "gravity_context": "partial_gravity_0_165g",
            "unmodeled_evidence_gaps": [
                "unattenuated_lunar_uv_and_cosmic_radiation_ocular_melanin_photophysics",
                "partial_gravity_0_165g_ocular_physiology_and_pigment_turnover",
                "non_d65_habitat_led_optics_calibration_G3",
            ],
            "applicability_note": (
                "Limited non-clinical ocular evidence envelope: pressurized lunar "
                "subsurface operations (0.165 g, vacuum exterior, periodic orbital "
                "resupply) pair enclosed subsurface LED lighting with unattenuated "
                "external solar UV and cosmic-radiation hazards; ocular-melanin "
                "UV/cosmic-radiation photochemistry (beyond 550-nm-normalized Sarna & "
                "Swartz visible extinction shapes), 0.165 g ocular physiology, and "
                "non-D65 LED optics calibration (G3) remain unmodeled, "
                "human_intervention_authorized=false, and all 9 physical resources "
                "remain not_assessed by design."
            ),
        },
        "orbital-station": {
            "applicability": "limited_envelope",
            "illumination_regime": "pressurized_orbital_cabin_led_with_rapid_day_night_cycles",
            "uv_radiation_regime": "elevated_orbital_uv_and_trapped_or_cosmic_radiation",
            "gravity_context": "microgravity_0_0g",
            "unmodeled_evidence_gaps": [
                "orbital_uv_and_cosmic_radiation_ocular_melanin_photophysics",
                "microgravity_ocular_fluid_shift_and_iris_melanocyte_kinetics",
                "non_d65_cabin_led_colorimetry_calibration_G3",
            ],
            "applicability_note": (
                "Limited non-clinical ocular evidence envelope: crewed ISS-like orbital "
                "station operations (0.0 g microgravity, periodic cargo resupply) involve "
                "artificial cabin LED lighting alongside elevated orbital UV and "
                "space-radiation exposure; microgravity ocular-physiology changes, "
                "orbital UV/cosmic-radiation ocular-melanin photophysics, and non-D65 "
                "cabin LED optics calibration (G3) remain unmodeled, "
                "human_intervention_authorized=false, and all 9 physical resources "
                "remain not_assessed by design."
            ),
        },
        "satellite-platform": {
            "applicability": "not_applicable",
            "illumination_regime": "uncrewed_eclipse_cycling_non_human_bay",
            "uv_radiation_regime": "unshielded_orbital_uv_and_space_radiation_uncrewed",
            "gravity_context": "microgravity_0_0g_uncrewed",
            "unmodeled_evidence_gaps": [
                "uncrewed_platform_zero_human_residents_out_of_ocular_evidence_scope",
            ],
            "applicability_note": (
                "Not applicable: uncrewed or briefly tended microgravity (0.0 g) "
                "satellite platform operating on eclipse-cycling power windows with zero "
                "resident population; no human-resident ocular-pigmentation or "
                "non-clinical human-iris evidence-auditing scope applies on platform "
                "(human_intervention_authorized=false; all 9 physical resources remain "
                "not_assessed by design)."
            ),
        },
        "sky-island": {
            "applicability": "limited_envelope",
            "illumination_regime": "high_altitude_variable_daylight_plus_indoor_led",
            "uv_radiation_regime": "elevated_high_altitude_solar_uv_irradiance",
            "gravity_context": "terrestrial_1g_high_altitude",
            "unmodeled_evidence_gaps": [
                "elevated_high_altitude_solar_uv_ocular_melanin_photophysics",
                "high_altitude_ambient_illumination_departure_from_cie_d65_G3",
                "all_owner_wet_lab_and_paired_washout_gates_G1_to_G5_G7_pending",
            ],
            "applicability_note": (
                "Limited non-clinical ocular evidence envelope: high-altitude 1.0 g "
                "sky-island habitat (intermittent wind and condensation resupply) faces "
                "elevated high-altitude solar UV irradiance and variable ambient daylight "
                "spectra alongside indoor LED lighting; elevated-UV ocular-melanin "
                "photophysics and non-D65 ambient-spectrum optics calibration (G3) "
                "remain unmodeled, human_intervention_authorized=false, and all 9 "
                "physical resources remain not_assessed by design."
            ),
        },
    }


def build_multisite_ocular_boundary_summary(
    *,
    scenario_path: Path = DEFAULT_SCENARIO_V2_PATH,
    expected_scenario_sha256: str | None = PINNED_SCENARIO_V2_SHA256,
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
    repo_root: Path = REPO_ROOT,
) -> dict[str, Any]:
    """Build deterministic 7-site ocular lighting/UV/radiation boundary summary.

    Reuses ``build_ocular_evidence_boundary_summary()`` from
    ``analysis/settlement_contribution.py`` read-only and verifies the vendored
    ``settlement-002`` scenario and measured melanin extinction-spectrum pins.
    """
    scenario, scenario_sha256 = load_strict_scenario_v2(
        scenario_path,
        expected_scenario_sha256=expected_scenario_sha256,
    )
    try:
        base_summary = build_ocular_evidence_boundary_summary(
            paired_washout_dir=paired_washout_dir,
            assumptions_path=assumptions_path,
            strata_fixture_path=strata_fixture_path,
            evidence_gap_matrix_path=evidence_gap_matrix_path,
            expected_gap_matrix_sha256=expected_gap_matrix_sha256,
            expected_paired_receipt_sha256=expected_paired_receipt_sha256,
        )
    except SettlementContributionError as exc:
        raise SettlementMultisiteError(str(exc)) from exc

    eu_raw, eu_sha = _verify_pinned_file(
        eumelanin_spectrum_path,
        expected_eumelanin_sha256,
        "Measured eumelanin spectrum",
    )
    pheo_raw, pheo_sha = _verify_pinned_file(
        pheomelanin_spectrum_path,
        expected_pheomelanin_sha256,
        "Measured pheomelanin spectrum",
    )

    site_meta_by_id = {s["site_id"]: s for s in scenario["sites"]}
    boundary_defs = _site_boundary_definitions()

    site_boundaries: list[dict[str, Any]] = []
    applicability_counts = {
        "applicable": 0,
        "limited_envelope": 0,
        "not_applicable": 0,
    }
    for sid in sorted(site_meta_by_id):
        if sid not in boundary_defs:
            raise SettlementMultisiteError(
                f"No ocular lighting/UV/radiation boundary defined for site {sid!r}"
            )
        meta = site_meta_by_id[sid]
        bdef = boundary_defs[sid]
        app = bdef["applicability"]
        applicability_counts[app] += 1
        site_boundaries.append(
            {
                "site_id": sid,
                "title": meta["title"],
                "tier": meta["tier"],
                "gravity_g": meta["gravity_g"],
                "atmosphere_mode": meta["atmosphere_mode"],
                "resupply_mode": meta["resupply_mode"],
                "applicability": app,
                "illumination_regime": bdef["illumination_regime"],
                "uv_radiation_regime": bdef["uv_radiation_regime"],
                "gravity_context": bdef["gravity_context"],
                "unmodeled_evidence_gaps": list(bdef["unmodeled_evidence_gaps"]),
                "applicability_note": bdef["applicability_note"],
                "physical_resources_assessed": 0,
                "physical_resources_not_assessed": len(scenario["resources"]),
            }
        )

    base_pins = dict(base_summary["artifact_pins"])
    artifact_pins = {
        **base_pins,
        "scenario_v2_path": _rel_posix(scenario_path, repo_root),
        "scenario_v2_sha256": scenario_sha256,
        "eumelanin_spectrum_path": _rel_posix(eumelanin_spectrum_path, repo_root),
        "eumelanin_spectrum_sha256": eu_sha,
        "eumelanin_spectrum_bytes": len(eu_raw),
        "pheomelanin_spectrum_path": _rel_posix(pheomelanin_spectrum_path, repo_root),
        "pheomelanin_spectrum_sha256": pheo_sha,
        "pheomelanin_spectrum_bytes": len(pheo_raw),
    }

    open_gates = [
        (
            "AI-assisted personal hobby and learning prototype; all settlement-002 "
            "7-site entries, Research Desk handoff metadata, and iris washout/strata "
            "fixtures are synthetic and illustrative."
        ),
        (
            "Non-clinical ocular pharmacology evidence auditing only: no clinical, "
            "medical, ocular-delivery, or therapeutic claims; "
            "human_intervention_authorized=false; confirmatory_claim_allowed=false."
        ),
        (
            "All owner wet-lab, facility-quote, optics-calibration, sourcing, and "
            "feasibility-verdict gates (G1-G5, G7; M1-M6) remain pending "
            "(owner_wet_lab_gates_pending=true; scientific_review=not_established_by_this_tool "
            "in desk receipts and unrecorded_in_catalog in Research Desk handoffs)."
        ),
        (
            "Mandatory isotope old/new readout (old_fraction) must be retained in every "
            "candidate design; strata and paired-washout counts remain descriptive per "
            "scenario only (no cross-scenario pooling, no Wilson intervals, missing "
            "strata never coerced to zero)."
        ),
        (
            "Site-specific ocular lighting, UV, and radiation evidence boundaries remain "
            "unmodeled across all 7 sites: artificial subsurface/subsea LED spectra "
            "deviate from CIE D65 (earth-subsurface, earth-underwater; optics gate G3 "
            "unevaluated), UV/cosmic-radiation ocular-melanin photophysics and altered-"
            "gravity kinetics are unmodeled on moon-subsurface, mars-subsurface, "
            "orbital-station, and sky-island, uncrewed satellite-platform is "
            "not_applicable, and integrated deep-space-ship remains deferred."
        ),
        (
            "Robot custody scope remains restricted to "
            "evidence_and_inert_barcode_logistics_only; all 9 physical settlement "
            "resources remain honestly not_assessed (null, never imputed) across all "
            "7 sites (evidence_or_dimensionless_only by design)."
        ),
        (
            "BG-001..015 remain UNRESOLVED and sustainability remains not_assessed "
            "across settlement-002."
        ),
        (
            "Read-only provenance pins verified without mutation: "
            f"{artifact_pins['evidence_gap_matrix_path']} "
            f"(sha256={artifact_pins['evidence_gap_matrix_sha256']}), "
            f"{artifact_pins['paired_washout_run_dir']}/receipt.json "
            f"(sha256={artifact_pins['paired_washout_receipt_sha256']}), "
            f"{artifact_pins['strata_fixture_path']} "
            f"(sha256={artifact_pins['strata_fixture_sha256']}), "
            f"{artifact_pins['eumelanin_spectrum_path']} "
            f"(sha256={artifact_pins['eumelanin_spectrum_sha256']}), "
            f"{artifact_pins['pheomelanin_spectrum_path']} "
            f"(sha256={artifact_pins['pheomelanin_spectrum_sha256']}), and "
            f"{artifact_pins['scenario_v2_path']} "
            f"(sha256={artifact_pins['scenario_v2_sha256']})."
        ),
    ]

    summary: dict[str, Any] = {
        "schema": MULTISITE_BOUNDARY_SCHEMA,
        "scenario_id": scenario["scenario_id"],
        "scenario_sha256": scenario_sha256,
        "project": REPO_NAME,
        "zone_id": ZONE_ID,
        "synthetic_only": True,
        "participation_class": "evidence_or_dimensionless_only",
        "base_boundary_summary_schema": base_summary["schema"],
        "artifact_pins": artifact_pins,
        "verification_status": {
            **base_summary["verification_status"],
            "melanin_spectra_pins_verified": True,
            "scenario_v2_pin_verified": True,
            "site_count": len(site_boundaries),
        },
        "applicability_counts": applicability_counts,
        "site_boundaries": site_boundaries,
        "deferred_sites": list(scenario["deferred_sites"]),
        "strata_per_scenario": list(base_summary["strata_per_scenario"]),
        "paired_washout_per_scenario": list(base_summary["paired_washout_per_scenario"]),
        "count_semantics": base_summary["count_semantics"],
        "boundaries": {
            **base_summary["boundaries"],
            "confirmatory_claim_allowed": False,
            "desk_handoff_scientific_review": SCIENTIFIC_REVIEW_HANDOFF,
            "deep_space_ship_status": "deferred",
        },
        "open_gates": open_gates,
    }

    forbidden = _find_forbidden_keys(summary, "multisite_boundary_summary")
    if forbidden:
        raise SettlementMultisiteError(
            "Internal invariant violation: forbidden reporting keys in multisite summary: "
            + ", ".join(sorted(forbidden))
        )
    return summary


def _resource_basis_specs(site_id: str, applicability: str) -> dict[str, tuple[str, str]]:
    """Return honest non-imputed resource boundary notes grounded in repo artifacts."""
    if applicability == "not_applicable":
        site_prefix = (
            f"Site {site_id} is uncrewed and marked not_applicable for human-resident "
            "ocular-pharmacology evidence auditing; "
        )
    else:
        site_prefix = f"At {site_id}, "

    return {
        "electricity_kwh_per_day": (
            f"{site_prefix}this computational ocular-pharmacology and synthetic "
            "strata-audit repository models or authorizes no habitat or wet-lab "
            "electrical load (all owner wet-lab gates G1-G5/G7 and M1-M6 remain "
            "pending; not imputed).",
            "research/evidence-gap-matrix.md",
        ),
        "water_l_per_day": (
            f"{site_prefix}no wet-lab, cell-culture, or habitat water demand is "
            "modeled; all Phase-1/2 facility quotes and experiments remain "
            "unauthorized and unstarted (not imputed).",
            "research/evidence-gap-matrix.md",
        ),
        "floor_area_m2": (
            f"{site_prefix}no dedicated laboratory or clinical floor-area allocation "
            "is modeled; automated donor-eye notes are non-binding planning concepts "
            "only (not imputed).",
            "research/automated-lab-operating-model.md",
        ),
        "crew_hours_per_day": (
            f"{site_prefix}milestone review cadence is qualitative (roughly weekly "
            "during active phases, monthly between phases) with no quantitative daily "
            "crew-hour schedule modeled (not imputed).",
            "research/milestone-budget-ledger.md",
        ),
        "robot_hours_per_day": (
            f"{site_prefix}desk receipts restrict robot custody scope to "
            "evidence_and_inert_barcode_logistics_only and note robotic dissection is "
            "not an assumed capability; no daily robot hours are modeled (not imputed).",
            "analysis/export_desk_receipt.py",
        ),
        "drone_flight_minutes_per_day": (
            f"{site_prefix}repository scope covers ocular pigmentation literature "
            "synthesis, synthetic washout simulations, and artifact auditing only; "
            "aerial drone operations are out of scope (not imputed).",
            "METHODS.md",
        ),
        "oxygen_kg_per_day": (
            f"{site_prefix}no resident metabolic or wet-lab gas oxygen consumption is "
            "modeled in this non-clinical evidence repository (not imputed).",
            "METHODS.md",
        ),
        "consumables_kg_per_day": (
            f"{site_prefix}no chemical reagents, donor tissue, or labware masses are "
            "procured or modeled; the quote-and-spend log is empty and all owner "
            "wet-lab gates remain pending (not imputed).",
            "research/milestone-budget-ledger.md",
        ),
        "food_kcal_per_day": (
            f"{site_prefix}repository does not model resident caloric demand or food "
            "production (not imputed).",
            "README.md",
        ),
    }


def validate_contribution_v2_contract(
    contribution: dict[str, Any],
    scenario: dict[str, Any],
    expected_scenario_sha256: str,
) -> list[str]:
    """Validate a settlement-contribution/2 object against the canonical v2 contract."""
    errors: list[str] = []
    if not isinstance(contribution, dict):
        return ["contribution root must be a JSON object"]

    keys = set(contribution.keys())
    missing = sorted(REQUIRED_CONTRIBUTION_V2_KEYS - keys)
    extra = sorted(keys - REQUIRED_CONTRIBUTION_V2_KEYS)
    if missing:
        errors.append(f"missing required top-level keys: {', '.join(missing)}")
    if extra:
        errors.append(f"unexpected top-level keys: {', '.join(extra)}")

    if contribution.get("schema") != CONTRIBUTION_V2_SCHEMA:
        errors.append(
            f"schema must be {CONTRIBUTION_V2_SCHEMA!r}, got {contribution.get('schema')!r}"
        )
    if contribution.get("scenario_id") != scenario["scenario_id"]:
        errors.append(
            f"scenario_id must be {scenario['scenario_id']!r}, got {contribution.get('scenario_id')!r}"
        )
    sha = contribution.get("scenario_sha256")
    if not isinstance(sha, str) or not SHA256_RE.match(sha):
        errors.append("scenario_sha256 must be a 64-character lowercase hex string")
    elif sha != expected_scenario_sha256:
        errors.append(
            f"scenario_sha256 mismatch: expected {expected_scenario_sha256}, got {sha}"
        )
    if contribution.get("synthetic") is not True:
        errors.append("synthetic must be boolean true")

    zone_map = {z["zone_id"]: set(z["repos"]) for z in scenario["zones"]}
    zone_id = contribution.get("zone_id")
    repo = contribution.get("repo")
    if zone_id not in zone_map:
        errors.append(f"zone_id {zone_id!r} not in scenario.zones")
    elif repo not in zone_map[zone_id]:
        errors.append(f"repo {repo!r} not listed under zone {zone_id!r}")
    if not _is_nonempty_str(contribution.get("generated_by")):
        errors.append("generated_by must be a non-empty string")

    expected_site_ids = sorted(s["site_id"] for s in scenario["sites"])
    expected_site_set = set(expected_site_ids)
    canonical_resources = list(scenario["resources"])
    canonical_resource_set = set(canonical_resources)

    site_profiles = contribution.get("site_profiles")
    seen_sites: list[str] = []
    if not isinstance(site_profiles, list):
        errors.append("site_profiles must be a list")
    else:
        for idx, sp in enumerate(site_profiles):
            sp_prefix = f"site_profiles[{idx}]"
            if not isinstance(sp, dict) or set(sp.keys()) != REQUIRED_SITE_PROFILE_KEYS:
                errors.append(
                    f"{sp_prefix} must have exact keys {sorted(REQUIRED_SITE_PROFILE_KEYS)}"
                )
                continue
            sid = sp["site_id"]
            if sid not in expected_site_set:
                errors.append(f"{sp_prefix}.site_id {sid!r} not in scenario.sites")
            elif sid in seen_sites:
                errors.append(f"{sp_prefix} duplicates site_id {sid!r}")
            else:
                seen_sites.append(sid)
            if sp["applicability"] not in VALID_APPLICABILITIES:
                errors.append(
                    f"{sp_prefix}.applicability invalid: {sp['applicability']!r}"
                )
            if not _is_nonempty_str(sp["applicability_note"]):
                errors.append(f"{sp_prefix}.applicability_note must be a non-empty string")

            resources = sp["resources"]
            seen_res: set[str] = set()
            seen_pairs: set[tuple[str, str]] = set()
            if not isinstance(resources, list):
                errors.append(f"{sp_prefix}.resources must be a list")
            else:
                for ridx, entry in enumerate(resources):
                    rprefix = f"{sp_prefix}.resources[{ridx}]"
                    if (
                        not isinstance(entry, dict)
                        or set(entry.keys()) != REQUIRED_RESOURCE_KEYS
                    ):
                        errors.append(
                            f"{rprefix} must have exact keys {sorted(REQUIRED_RESOURCE_KEYS)}"
                        )
                        continue
                    res = entry["resource"]
                    direction = entry["direction"]
                    status = entry["status"]
                    value = entry["value"]
                    if res not in canonical_resource_set:
                        errors.append(
                            f"{rprefix}.resource {res!r} not in scenario.resources"
                        )
                    else:
                        seen_res.add(res)
                    if direction not in VALID_RESOURCE_DIRECTIONS:
                        errors.append(f"{rprefix}.direction must be 'demand' or 'supply'")
                    elif (res, direction) in seen_pairs:
                        errors.append(f"{rprefix} duplicates {(res, direction)!r}")
                    else:
                        seen_pairs.add((res, direction))
                    if status not in VALID_RESOURCE_STATUSES:
                        errors.append(f"{rprefix}.status invalid: {status!r}")
                    elif status == "not_assessed":
                        if value is not None:
                            errors.append(
                                f"{rprefix}.value must be null when status is 'not_assessed'"
                            )
                    else:
                        if not _is_valid_nonnegative_number(value):
                            errors.append(
                                f"{rprefix}.value must be a finite non-negative number"
                            )
                    if not _is_nonempty_str(entry["basis"]):
                        errors.append(f"{rprefix}.basis must be a non-empty string")
                    if not _is_nonempty_str(entry["source_ref"]):
                        errors.append(f"{rprefix}.source_ref must be a non-empty string")
                missing_res = [r for r in canonical_resources if r not in seen_res]
                if missing_res:
                    errors.append(
                        f"{sp_prefix}.resources missing canonical entries: "
                        + ", ".join(missing_res)
                    )
        missing_sites = [s for s in expected_site_ids if s not in seen_sites]
        if missing_sites:
            errors.append(
                f"site_profiles missing scenario sites: {', '.join(missing_sites)}"
            )
        elif seen_sites != expected_site_ids:
            errors.append(
                f"site_profiles must be sorted by site_id ({expected_site_ids}), got {seen_sites}"
            )

    canonical_service_ids = {s["service_id"] for s in scenario["services"]}
    services = contribution.get("services")
    seen_svc: set[tuple[str, str, str | None]] = set()
    if not isinstance(services, list):
        errors.append("services must be a list")
    else:
        for idx, entry in enumerate(services):
            prefix = f"services[{idx}]"
            if not isinstance(entry, dict) or set(entry.keys()) != REQUIRED_SERVICE_KEYS:
                errors.append(
                    f"{prefix} must have exact keys {sorted(REQUIRED_SERVICE_KEYS)}"
                )
                continue
            sid = entry["service_id"]
            direction = entry["direction"]
            czone = entry["counterpart_zone"]
            status = entry["status"]
            if not isinstance(sid, str) or (
                sid not in canonical_service_ids and not EXTENSION_SERVICE_RE.match(sid)
            ):
                errors.append(
                    f"{prefix}.service_id {sid!r} is not canonical or valid extension"
                )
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
            if (
                not isinstance(entry, dict)
                or set(entry.keys()) != REQUIRED_DEPENDENCY_KEYS
            ):
                errors.append(
                    f"{prefix} must have exact keys {sorted(REQUIRED_DEPENDENCY_KEYS)}"
                )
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


def validate_desk_handoff_contract(
    handoff: dict[str, Any],
    scenario: dict[str, Any],
) -> list[str]:
    """Validate a settlement-desk-handoff/1 object against the Research Desk contract."""
    errors: list[str] = []
    if not isinstance(handoff, dict):
        return ["desk-handoff root must be a JSON object"]

    keys = set(handoff.keys())
    missing = sorted(REQUIRED_DESK_HANDOFF_KEYS - keys)
    extra = sorted(keys - REQUIRED_DESK_HANDOFF_KEYS)
    if missing:
        errors.append(f"missing required top-level keys: {', '.join(missing)}")
    if extra:
        errors.append(f"unexpected top-level keys: {', '.join(extra)}")

    if handoff.get("schema") != DESK_HANDOFF_SCHEMA:
        errors.append(
            f"schema must be {DESK_HANDOFF_SCHEMA!r}, got {handoff.get('schema')!r}"
        )
    if handoff.get("scenario_id") != scenario["scenario_id"]:
        errors.append(
            f"scenario_id must be {scenario['scenario_id']!r}, got {handoff.get('scenario_id')!r}"
        )
    if handoff.get("repo") != REPO_NAME:
        errors.append(f"repo must be {REPO_NAME!r}, got {handoff.get('repo')!r}")
    if handoff.get("zone_id") != ZONE_ID:
        errors.append(f"zone_id must be {ZONE_ID!r}, got {handoff.get('zone_id')!r}")
    if handoff.get("service_id") != SERVICE_ID:
        errors.append(
            f"service_id must be {SERVICE_ID!r}, got {handoff.get('service_id')!r}"
        )
    if handoff.get("synthetic") is not True:
        errors.append("synthetic must be boolean true")
    if handoff.get("scientific_review") != SCIENTIFIC_REVIEW_HANDOFF:
        errors.append(
            f"scientific_review must be {SCIENTIFIC_REVIEW_HANDOFF!r}, "
            f"got {handoff.get('scientific_review')!r}"
        )
    if handoff.get("confirmatory_claim_allowed") is not False:
        errors.append("confirmatory_claim_allowed must be boolean false")
    if not _is_nonempty_str(handoff.get("summary")):
        errors.append("summary must be a non-empty string")
    if not _is_nonempty_str(handoff.get("generated_by")):
        errors.append("generated_by must be a non-empty string")

    open_gates = handoff.get("open_gates")
    if (
        not isinstance(open_gates, list)
        or not open_gates
        or not all(_is_nonempty_str(g) for g in open_gates)
    ):
        errors.append("open_gates must be a non-empty list of non-empty strings")
    elif len(set(open_gates)) != len(open_gates):
        errors.append("open_gates must not contain duplicates")

    pinned = handoff.get("pinned_artifacts")
    seen_paths: list[str] = []
    if not isinstance(pinned, list) or not pinned:
        errors.append("pinned_artifacts must be a non-empty list")
    else:
        for idx, item in enumerate(pinned):
            prefix = f"pinned_artifacts[{idx}]"
            if (
                not isinstance(item, dict)
                or set(item.keys()) != REQUIRED_PINNED_ARTIFACT_KEYS
            ):
                errors.append(
                    f"{prefix} must have exact keys {sorted(REQUIRED_PINNED_ARTIFACT_KEYS)}"
                )
                continue
            p = item["path"]
            sha = item["sha256"]
            nbytes = item["bytes"]
            role = item["role"]
            if not _is_nonempty_str(p):
                errors.append(f"{prefix}.path must be a non-empty string")
            elif p in seen_paths:
                errors.append(f"{prefix} duplicates path {p!r}")
            else:
                seen_paths.append(p)
            if not isinstance(sha, str) or not SHA256_RE.match(sha):
                errors.append(
                    f"{prefix}.sha256 must be a 64-character lowercase hex string"
                )
            if not isinstance(nbytes, int) or isinstance(nbytes, bool) or nbytes <= 0:
                errors.append(f"{prefix}.bytes must be a positive integer")
            if not _is_nonempty_str(role):
                errors.append(f"{prefix}.role must be a non-empty string")
        if seen_paths != sorted(seen_paths):
            errors.append("pinned_artifacts must be sorted by path")

    forbidden = _find_forbidden_keys(handoff, "desk_handoff")
    if forbidden:
        errors.append("forbidden reporting keys present: " + ", ".join(sorted(forbidden)))

    return errors


def build_settlement_multisite_bundle(
    *,
    scenario_path: Path = DEFAULT_SCENARIO_V2_PATH,
    expected_scenario_sha256: str | None = PINNED_SCENARIO_V2_SHA256,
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
    contribution_rel_path: str = "examples/settlement-002/contribution.json",
    repo_root: Path = REPO_ROOT,
) -> tuple[dict[str, Any], dict[str, Any], dict[str, Any]]:
    """Build and self-validate the contribution v2, desk handoff, and boundary summary."""
    scenario, scenario_sha256 = load_strict_scenario_v2(
        scenario_path,
        expected_scenario_sha256=expected_scenario_sha256,
    )
    summary = build_multisite_ocular_boundary_summary(
        scenario_path=scenario_path,
        expected_scenario_sha256=expected_scenario_sha256,
        paired_washout_dir=paired_washout_dir,
        assumptions_path=assumptions_path,
        strata_fixture_path=strata_fixture_path,
        evidence_gap_matrix_path=evidence_gap_matrix_path,
        expected_gap_matrix_sha256=expected_gap_matrix_sha256,
        expected_paired_receipt_sha256=expected_paired_receipt_sha256,
        eumelanin_spectrum_path=eumelanin_spectrum_path,
        pheomelanin_spectrum_path=pheomelanin_spectrum_path,
        expected_eumelanin_sha256=expected_eumelanin_sha256,
        expected_pheomelanin_sha256=expected_pheomelanin_sha256,
        repo_root=repo_root,
    )

    ver = summary["verification_status"]
    strata_digest = _format_strata_digest(summary["strata_per_scenario"])

    site_profiles: list[dict[str, Any]] = []
    for sb in summary["site_boundaries"]:
        sid = sb["site_id"]
        app = sb["applicability"]
        res_specs = _resource_basis_specs(sid, app)
        resources: list[dict[str, Any]] = []
        for res_name in scenario["resources"]:
            if res_name not in res_specs:
                raise SettlementMultisiteError(
                    f"No honest boundary specification declared for resource {res_name!r}"
                )
            basis, source_ref = res_specs[res_name]
            source_path = (repo_root / source_ref).resolve()
            if not source_path.is_file() or not source_path.is_relative_to(
                repo_root.resolve()
            ):
                raise SettlementMultisiteError(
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
        site_profiles.append(
            {
                "site_id": sid,
                "applicability": app,
                "applicability_note": sb["applicability_note"],
                "resources": resources,
            }
        )
    site_profiles.sort(key=lambda sp: sp["site_id"])

    services = [
        {
            "service_id": "ocular_pharmacology_evidence",
            "direction": "provides",
            "counterpart_zone": ZONE_ID,
            "status": "evidence_only",
            "description": (
                "Non-clinical 7-site ocular pharmacology and lighting/UV/radiation "
                "evidence boundary auditing, read-only paired-washout verification "
                f"({ver['paired_washout_scenario_count']} scenarios, "
                f"{ver['paired_washout_outputs_verified']} outputs, "
                f"{ver['paired_washout_sources_verified']} sources, mandatory old_fraction "
                "readout, declared-vs-reported coverage verified), measured Sarna & Swartz "
                "(1988) melanin-spectrum SHA-256 pinning, descriptive per-scenario strata "
                f"auditing ({ver['strata_scenario_count']} scenarios: {strata_digest}; "
                "no scenario pooling, no Wilson intervals), and Research Desk handoff "
                "packet (examples/settlement-002/desk-handoff.json). Synthetic software "
                "auditing only; no clinical, ocular-delivery, or therapeutic claims."
            ),
        },
        {
            "service_id": "evidence_desk",
            "direction": "needs",
            "counterpart_zone": ZONE_ID,
            "status": "evidence_only",
            "description": (
                "Requires Research Desk cross-study provenance publishing and SHA-256 "
                "artifact indexing (regen-workbench) for examples/settlement-002/"
                "desk-handoff.json (settlement-desk-handoff/1) and deterministic "
                "desk-receipt/1 exports (human_intervention_authorized=false, "
                "confirmatory_claim_allowed=false, "
                "scientific_review=unrecorded_in_catalog)."
            ),
        },
        {
            "service_id": "power_and_water_utilities",
            "direction": "needs",
            "counterpart_zone": "life-support",
            "status": "planned",
            "description": (
                "Planned multi-site habitat utility coordination with life-support for "
                "any future owner-authorized study infrastructure on crewed sites; no "
                "physical wet-lab or clinical utility demand is currently assessed or "
                "authorized, and uncrewed satellite-platform is not_applicable."
            ),
        },
    ]

    dependencies = [
        {
            "on_repo": "habitat-resource-sandbox",
            "reason": (
                "Canonical settlement-002 7-site scenario contract (settlement-scenario/2), "
                "contribution validator (settlement_multisite.py), and planned life-support "
                "utility coordination across modeled sites (deep-space-ship deferred, "
                "BG-001..015 unresolved, sustainability not_assessed)."
            ),
        },
        {
            "on_repo": "regen-workbench",
            "reason": (
                "Research Desk downstream consumer (evidence_desk) indexing "
                "examples/settlement-002/desk-handoff.json (settlement-desk-handoff/1) "
                "and iris-color-without-contacts desk provenance receipts."
            ),
        },
        {
            "on_repo": "humanoid-robotics",
            "reason": (
                "Downstream inert-lab-custody scope recorded in desk receipts "
                "(evidence_and_inert_barcode_logistics_only; no wet-lab, ocular-delivery, "
                "or clinical authorization across any site)."
            ),
        },
    ]

    contribution: dict[str, Any] = {
        "schema": CONTRIBUTION_V2_SCHEMA,
        "scenario_id": scenario["scenario_id"],
        "scenario_sha256": scenario_sha256,
        "repo": REPO_NAME,
        "zone_id": ZONE_ID,
        "synthetic": True,
        "site_profiles": site_profiles,
        "services": services,
        "dependencies": dependencies,
        "gates": list(summary["open_gates"]),
        "generated_by": GENERATED_BY_COMMAND,
    }

    contrib_errors = validate_contribution_v2_contract(
        contribution, scenario, scenario_sha256
    )
    if contrib_errors:
        raise SettlementMultisiteError(
            "Built settlement-002 contribution failed validation: "
            + "; ".join(contrib_errors)
        )

    # Verify evidence-only policy: all 9 resources x 7 sites must remain not_assessed
    assessed_count = sum(
        1
        for sp in contribution["site_profiles"]
        for r in sp["resources"]
        if r["status"] != "not_assessed" or r["value"] is not None
    )
    if assessed_count != 0:
        raise SettlementMultisiteError(
            f"Evidence-only policy violated: found {assessed_count} assessed resource entries"
        )

    contribution_bytes = canonical_json_bytes(contribution)
    contribution_sha256 = sha256_bytes(contribution_bytes)

    def _pin_entry(path: Path, role: str) -> dict[str, Any]:
        raw = path.read_bytes()
        return {
            "path": _rel_posix(path, repo_root),
            "sha256": sha256_bytes(raw),
            "bytes": len(raw),
            "role": role,
        }

    pinned_artifacts = [
        _pin_entry(eumelanin_spectrum_path, "measured_eumelanin_extinction_spectrum"),
        _pin_entry(pheomelanin_spectrum_path, "measured_pheomelanin_extinction_spectrum"),
        _pin_entry(strata_fixture_path, "synthetic_strata_reporting_fixture"),
        _pin_entry(
            paired_washout_dir / "receipt.json", "paired_washout_archive_receipt"
        ),
        _pin_entry(
            paired_washout_dir / "results.json", "paired_washout_archive_results"
        ),
        _pin_entry(assumptions_path, "paired_washout_frozen_assumptions"),
        {
            "path": contribution_rel_path,
            "sha256": contribution_sha256,
            "bytes": len(contribution_bytes),
            "role": "settlement_002_multisite_contribution",
        },
        _pin_entry(scenario_path, "vendored_settlement_scenario_v2"),
        _pin_entry(evidence_gap_matrix_path, "evidence_gap_and_gate_matrix"),
    ]
    pinned_artifacts.sort(key=lambda item: item["path"])

    app_counts = summary["applicability_counts"]
    handoff_summary = (
        "Synthetic non-clinical ocular pharmacology and 7-site lighting/UV/radiation "
        "evidence boundary handoff for settlement-002 (iris-color-without-contacts, "
        "zone medical-research, participation class evidence_or_dimensionless_only with "
        "all 9 physical resources honestly not_assessed across all 7 sites). "
        f"Site applicability: {app_counts['applicable']} applicable (earth-subsurface: "
        "controlled subsurface LED illumination, G3 non-D65 calibration unevaluated), "
        f"{app_counts['limited_envelope']} limited_envelope (earth-underwater enclosed "
        "subsea LED; moon-subsurface, mars-subsurface, orbital-station, and sky-island "
        "with unmodeled UV/cosmic-radiation ocular-melanin photophysics and altered-"
        "gravity/ambient-spectrum gaps), and "
        f"{app_counts['not_applicable']} not_applicable (uncrewed satellite-platform); "
        "deep-space-ship remains deferred. Read-only pins verified without mutation: "
        f"paired-washout archive ({ver['paired_washout_scenario_count']} scenarios, "
        "mandatory old_fraction readout, declared-vs-reported coverage verified), "
        f"per-scenario strata audit ({strata_digest}; descriptive per scenario only, "
        "no cross-scenario pooling, no Wilson intervals, missing never coerced to zero), "
        "measured Sarna & Swartz (1988) eumelanin/pheomelanin extinction spectra, and "
        "research/evidence-gap-matrix.md. No clinical, ocular-delivery, or therapeutic "
        "claims; human_intervention_authorized=false; confirmatory_claim_allowed=false; "
        "BG-001..015 UNRESOLVED; sustainability not_assessed."
    )

    desk_handoff: dict[str, Any] = {
        "schema": DESK_HANDOFF_SCHEMA,
        "scenario_id": scenario["scenario_id"],
        "repo": REPO_NAME,
        "zone_id": ZONE_ID,
        "service_id": SERVICE_ID,
        "synthetic": True,
        "scientific_review": SCIENTIFIC_REVIEW_HANDOFF,
        "confirmatory_claim_allowed": False,
        "pinned_artifacts": pinned_artifacts,
        "summary": handoff_summary,
        "open_gates": list(summary["open_gates"]),
        "generated_by": GENERATED_BY_COMMAND,
    }

    handoff_errors = validate_desk_handoff_contract(desk_handoff, scenario)
    if handoff_errors:
        raise SettlementMultisiteError(
            "Built settlement-002 desk handoff failed validation: "
            + "; ".join(handoff_errors)
        )

    return contribution, desk_handoff, summary


def _verify_file_bytes(target: Path, expected: bytes, label: str) -> None:
    if not target.is_file():
        raise SettlementMultisiteError(f"Check target ({label}) does not exist: {target}")
    existing = target.read_bytes()
    if existing != expected:
        raise SettlementMultisiteError(
            f"Byte mismatch against {target} ({label}): "
            f"existing sha256={sha256_bytes(existing)} ({len(existing)} bytes), "
            f"generated sha256={sha256_bytes(expected)} ({len(expected)} bytes)"
        )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--scenario",
        type=Path,
        default=DEFAULT_SCENARIO_V2_PATH,
        help="Path to vendored settlement-scenario/2 JSON file",
    )
    parser.add_argument(
        "--expected-scenario-sha256",
        default=PINNED_SCENARIO_V2_SHA256,
        help="Required SHA-256 digest of vendored settlement-002 scenario.json",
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
        "--eumelanin-spectrum",
        type=Path,
        default=DEFAULT_EUMELANIN_SPECTRUM_PATH,
        help="Path to pinned Sarna & Swartz eumelanin extinction CSV (read-only)",
    )
    parser.add_argument(
        "--pheomelanin-spectrum",
        type=Path,
        default=DEFAULT_PHEOMELANIN_SPECTRUM_PATH,
        help="Path to pinned Sarna & Swartz pheomelanin extinction CSV (read-only)",
    )
    parser.add_argument(
        "--expected-eumelanin-sha256",
        default=PINNED_EUMELANIN_SPECTRUM_SHA256,
        help="Required SHA-256 digest of Sarna & Swartz eumelanin CSV",
    )
    parser.add_argument(
        "--expected-pheomelanin-sha256",
        default=PINNED_PHEOMELANIN_SPECTRUM_SHA256,
        help="Required SHA-256 digest of Sarna & Swartz pheomelanin CSV",
    )
    parser.add_argument(
        "--mode",
        choices=("contribution", "desk-handoff", "boundary-summary"),
        default="contribution",
        help="Primary payload to emit to --out/stdout or verify with --check",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=None,
        help="Optional output path for the primary payload (stdout when omitted and no other write/check flag is set)",
    )
    parser.add_argument(
        "--desk-handoff-out",
        type=Path,
        default=None,
        help="Optional output path to write examples/settlement-002/desk-handoff.json alongside --out",
    )
    parser.add_argument(
        "--check",
        type=Path,
        default=None,
        help="Verify that an existing file matches the canonical primary payload bytes exactly",
    )
    parser.add_argument(
        "--check-desk-handoff",
        type=Path,
        default=None,
        help="Verify that an existing file matches the canonical desk-handoff.json bytes exactly",
    )
    args = parser.parse_args(argv)

    if (args.out is not None or args.desk_handoff_out is not None) and (
        args.check is not None or args.check_desk_handoff is not None
    ):
        print(
            "error: write flags (--out/--desk-handoff-out) and check flags "
            "(--check/--check-desk-handoff) are mutually exclusive",
            file=sys.stderr,
        )
        return 2

    try:
        contribution, desk_handoff, summary = build_settlement_multisite_bundle(
            scenario_path=args.scenario,
            expected_scenario_sha256=args.expected_scenario_sha256,
            paired_washout_dir=args.paired_washout,
            assumptions_path=args.assumptions,
            strata_fixture_path=args.strata_fixture,
            evidence_gap_matrix_path=args.evidence_gap_matrix,
            expected_gap_matrix_sha256=args.expected_gap_matrix_sha256,
            expected_paired_receipt_sha256=args.expected_paired_receipt_sha256,
            eumelanin_spectrum_path=args.eumelanin_spectrum,
            pheomelanin_spectrum_path=args.pheomelanin_spectrum,
            expected_eumelanin_sha256=args.expected_eumelanin_sha256,
            expected_pheomelanin_sha256=args.expected_pheomelanin_sha256,
        )

        primary_obj = {
            "contribution": contribution,
            "desk-handoff": desk_handoff,
            "boundary-summary": summary,
        }[args.mode]
        primary_bytes = canonical_json_bytes(primary_obj)
        handoff_bytes = canonical_json_bytes(desk_handoff)

        if args.check is not None or args.check_desk_handoff is not None:
            if args.check is not None:
                _verify_file_bytes(args.check, primary_bytes, args.mode)
                print(
                    f"OK: {args.check} matches canonical {args.mode} bytes "
                    f"({len(primary_bytes)} bytes, sha256={sha256_bytes(primary_bytes)})"
                )
            if args.check_desk_handoff is not None:
                _verify_file_bytes(args.check_desk_handoff, handoff_bytes, "desk-handoff")
                print(
                    f"OK: {args.check_desk_handoff} matches canonical desk-handoff bytes "
                    f"({len(handoff_bytes)} bytes, sha256={sha256_bytes(handoff_bytes)})"
                )
            return 0

        protected = (
            args.scenario,
            args.paired_washout,
            args.assumptions,
            args.strata_fixture,
            args.evidence_gap_matrix,
            args.eumelanin_spectrum,
            args.pheomelanin_spectrum,
            PROTECTED_SETTLEMENT_001_DIR,
        )

        if args.out is not None or args.desk_handoff_out is not None:
            if args.out is not None:
                _check_safe_output_path(args.out, protected)
                args.out.parent.mkdir(parents=True, exist_ok=True)
                args.out.write_bytes(primary_bytes)
                print(
                    f"Wrote {args.out} ({len(primary_bytes)} bytes, "
                    f"sha256={sha256_bytes(primary_bytes)})"
                )
            if args.desk_handoff_out is not None:
                _check_safe_output_path(args.desk_handoff_out, protected)
                args.desk_handoff_out.parent.mkdir(parents=True, exist_ok=True)
                args.desk_handoff_out.write_bytes(handoff_bytes)
                print(
                    f"Wrote {args.desk_handoff_out} ({len(handoff_bytes)} bytes, "
                    f"sha256={sha256_bytes(handoff_bytes)})"
                )
        else:
            sys.stdout.buffer.write(primary_bytes)
    except (SettlementContributionError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
