#!/usr/bin/env python3
"""Read-only G1..G5, G7 / M0..M6 gate-readiness summary for iris-color-without-contacts.

Consumes the repo's pinned research, gate-criteria, optics-gate, and archived
evidence artifacts read-only (never mutating any pinned file) and emits the
canonical ``iris-color-without-contacts/gate-readiness-summary/1`` JSON artifact
at ``examples/settlement-006/gate-readiness-summary.json``.

Key boundaries enforced fail-closed:
- All wet-lab, optics-calibration, iris-cell sourcing, and integrated verdict
  gates (G1..G5, G7; M1..M6) remain ``not_started`` (M0 groundwork in progress
  with owner actions pending).
- ``owner_thresholds_confirmed: false``, ``committed_spend_usd: 0``,
  ``quotes_sent: 0``, ``human_intervention_authorized: false``,
  ``confirmatory_claim_allowed: false``, ``owner_wet_lab_gates_pending: true``.
- ``longevity_links: []`` and ``longevity_hallmarks: []`` (non-clinical cosmetic
  iris-pigmentation and washout evidence auditing only; zero aging-hallmark or
  longevity-intervention claims).
- Includes link-only ``virtual_cell_in_silico_triage_hooks`` referencing
  ``regen-workbench`` tools (``CellGemma``, ``Arc State ST/SE``, ``Tahoe-x1``,
  and ``LUNA (EPFL MLBio)``) strictly as exploratory
  ``in_silico_or_synthetic_only`` anterior-stromal melanocyte pigment-pathway
  and spatial stromal-layer triage tools under ``G0..G7 not_met``
  (``human_intervention_authorized: false``, ``confirmatory_claim_allowed: false``).
- Pure Python standard library only; no sibling repository is imported or
  discovered at runtime; zero host-workspace absolute paths in emitted JSON.

AI-assisted personal hobby and learning prototype (agent-run; owner review
pending). No facility contact, spending, design adoption, gate passage, or
clinical/ocular readiness is authorized or claimed.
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
from settlement_006_contract import (  # noqa: E402
    ContractError,
    SCENARIO_ID,
    SHA256_RE,
    canonical_json_bytes,
    load_scenario,
    load_strict_json,
    sha256_bytes,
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

GATE_SUMMARY_SCHEMA = "iris-color-without-contacts/gate-readiness-summary/1"

DEFAULT_SCENARIO_V6_PATH = REPO_ROOT / "examples" / "settlement-006" / "scenario.json"
DEFAULT_SUMMARY_OUT_PATH = (
    REPO_ROOT / "examples" / "settlement-006" / "gate-readiness-summary.json"
)
DEFAULT_MILESTONE_LEDGER_PATH = REPO_ROOT / "research" / "milestone-budget-ledger.md"
DEFAULT_FEASIBILITY_VERDICT_PATH = REPO_ROOT / "research" / "feasibility-verdict-v2.md"
DEFAULT_IRIS_CELL_SOURCING_PATH = REPO_ROOT / "research" / "iris-cell-sourcing-note.md"
DEFAULT_GATE_CRITERIA_PATH = ROOT / "gate_criteria.json"
DEFAULT_OPTICS_GATE_STATUS_PATH = (
    ROOT / "optics-v1-measured-melanin-run-2026-11-09" / "gate_status.json"
)
DEFAULT_CIE_OBSERVER_PATH = ROOT / "cie-tables" / "CIE_xyz_1931_2deg.csv"
DEFAULT_CIE_ILLUMINANT_PATH = ROOT / "cie-tables" / "CIE_std_illum_D65.csv"

PINNED_SCENARIO_V6_SHA256 = (
    "ede4fbba0218b1fc2a05c4cf329e0730f952c81094161a45395d13ed16e92ff8"
)
PINNED_SCENARIO_V6_BYTES = 16069

# Exact 6 pinned research / gate / optics-gate artifacts
PINNED_EVIDENCE_GAP_MATRIX_BYTES = 14113
PINNED_MILESTONE_LEDGER_SHA256 = (
    "313b615e5bff16c36564cf51faa4cb026d22f93ae70bc4ecaab4168b64f993b8"
)
PINNED_MILESTONE_LEDGER_BYTES = 8342
PINNED_FEASIBILITY_VERDICT_SHA256 = (
    "1c66203a4466115d923b07197530836bd82e1130fbf4742484ab0eb596705924"
)
PINNED_FEASIBILITY_VERDICT_BYTES = 9302
PINNED_IRIS_CELL_SOURCING_SHA256 = (
    "3d9f0ea2e6fc4c06f38434b70210f110f6f45f1434074ec4c9a4a309dacf7166"
)
PINNED_IRIS_CELL_SOURCING_BYTES = 8212
PINNED_GATE_CRITERIA_SHA256 = (
    "ce3c52322065695cc926b78c3cc00901d7a078d1d63c809fb72cb410eb848f96"
)
PINNED_GATE_CRITERIA_BYTES = 4413
PINNED_OPTICS_GATE_STATUS_SHA256 = (
    "ec7c77b66cd5ea073c1c79883b0f5da58832250ad1dcc7595f6e87de66600580"
)
PINNED_OPTICS_GATE_STATUS_BYTES = 441

# Supporting optical and archive pins already verified in settlement-005
PINNED_PAIRED_RECEIPT_BYTES = 6066
PINNED_STRATA_FIXTURE_SHA256 = (
    "c4571e17852ba2775b478118ab6b42440d6c17e6c7a6cf7e5e3e01a59e2aa974"
)
PINNED_STRATA_FIXTURE_BYTES = 8598
PINNED_EUMELANIN_BYTES = 1244
PINNED_PHEOMELANIN_BYTES = 1276
PINNED_CIE_OBSERVER_SHA256 = (
    "fa663e3535a7e0763a745993a1f0a192eb0275ac46ad2d1befd7626841e713c1"
)
PINNED_CIE_OBSERVER_BYTES = 24021
PINNED_CIE_ILLUMINANT_SHA256 = (
    "e76f210bffff3d552ef7113025da5f325d5dfec200dd4b878b1a2f3a507032cb"
)
PINNED_CIE_ILLUMINANT_BYTES = 6820

GENERATED_BY_COMMAND = (
    "python3 -B analysis/gate_readiness_summary.py emit "
    "--out examples/settlement-006/gate-readiness-summary.json"
)

SUMMARY_DISCLAIMER = (
    "AI-assisted personal hobby and learning read-only gate-readiness summary "
    "(agent-run; owner review pending) for iris-color-without-contacts under "
    "settlement-006. Summarizes G1..G5, G7 and M0..M6 readiness strictly from "
    "pinned repository documents and optics/washout fixtures without mutating "
    "any input. All wet-lab, optics-calibration, iris-cell sourcing, and "
    "feasibility-verdict gates remain not_started, owner_thresholds_confirmed "
    "is false, committed_spend_usd is 0, quotes_sent is 0, "
    "human_intervention_authorized is false, and confirmatory_claim_allowed is "
    "false. Makes zero biological aging-hallmark, anti-aging, longevity, "
    "clinical, medical, ocular-delivery, therapeutic, flight, or habitation "
    "claims. BG-001..015 remain UNRESOLVED, sustainability remains not_assessed, "
    "physical_flight_ready remains false, and habitability_assessed remains false."
)


class GateReadinessError(ValueError):
    """Raised when gate-readiness input verification, pinning, or checks fail."""


def _rel_posix(path: Path, repo_root: Path = REPO_ROOT) -> str:
    try:
        return path.resolve().relative_to(repo_root.resolve()).as_posix()
    except ValueError:
        return path.name


def _pin_file(
    path: Path,
    label: str,
    *,
    expected_sha256: str | None = None,
    expected_bytes: int | None = None,
    repo_root: Path = REPO_ROOT,
) -> tuple[dict[str, Any], bytes]:
    if path.is_symlink():
        raise GateReadinessError(f"{label} must be a regular file, not a symlink: {path}")
    if not path.is_file():
        raise GateReadinessError(f"{label} does not exist: {path}")
    raw = path.read_bytes()
    actual_sha = sha256_bytes(raw)
    if expected_bytes is not None and len(raw) != expected_bytes:
        raise GateReadinessError(
            f"{label} byte-length mismatch: observed {len(raw)}, expected {expected_bytes}"
        )
    if expected_sha256 is not None:
        if not isinstance(expected_sha256, str) or not SHA256_RE.match(expected_sha256):
            raise GateReadinessError(f"{label} expected SHA-256 must be 64 lowercase hex chars")
        if actual_sha != expected_sha256:
            raise GateReadinessError(
                f"{label} SHA-256 mismatch: observed {actual_sha}, expected {expected_sha256}"
            )
    return (
        {
            "path": _rel_posix(path, repo_root),
            "bytes": len(raw),
            "sha256": actual_sha,
        },
        raw,
    )


def _check_ledger_and_doc_invariants(
    gap_text: str,
    ledger_text: str,
    verdict_text: str,
    sourcing_text: str,
) -> None:
    if "NOT yet sent" not in ledger_text:
        raise GateReadinessError(
            "Milestone budget ledger no longer confirms 'NOT yet sent' quote state"
        )
    if "PROPOSED (owner to confirm)" not in verdict_text:
        raise GateReadinessError(
            "Feasibility verdict v2 no longer confirms owner-unconfirmed PROPOSED thresholds"
        )
    if "no verdicts recorded" not in verdict_text.lower():
        raise GateReadinessError(
            "Feasibility verdict v2 no longer confirms 'no verdicts recorded'"
        )
    if "Every owner decision below remains **PENDING**" not in gap_text:
        raise GateReadinessError(
            "Evidence-gap matrix no longer confirms all owner decisions remain PENDING"
        )
    if "no commercial source of human iris stromal melanocytes" not in sourcing_text.lower():
        raise GateReadinessError(
            "Iris-cell sourcing note no longer confirms absence of commercial stromal melanocyte line"
        )


def _summarize_phase1_gate_criteria(criteria_obj: dict[str, Any]) -> dict[str, Any]:
    gates_raw = criteria_obj.get("gates")
    if not isinstance(gates_raw, dict):
        raise GateReadinessError("gate_criteria.json missing 'gates' object")

    phase1_gates: list[dict[str, Any]] = []
    total_criteria = 0
    proposed_criteria = 0
    confirmed_criteria = 0
    for gate_key in sorted(gates_raw.keys()):
        gate = gates_raw[gate_key]
        crit_map = gate.get("criteria", {})
        if not isinstance(crit_map, dict):
            raise GateReadinessError(f"gate_criteria.json gate {gate_key!r} missing criteria object")
        n_total = len(crit_map)
        n_proposed = sum(1 for c in crit_map.values() if c.get("status") == "PROPOSED")
        n_confirmed = sum(1 for c in crit_map.values() if c.get("status") == "CONFIRMED")
        total_criteria += n_total
        proposed_criteria += n_proposed
        confirmed_criteria += n_confirmed
        entry: dict[str, Any] = {
            "gate_key": gate_key,
            "name": gate.get("name"),
            "per_compound": bool(gate.get("per_compound", False)),
            "criteria_count": n_total,
            "proposed_criteria_count": n_proposed,
            "confirmed_criteria_count": n_confirmed,
            "evaluation_status": "not_started",
            "facility_data_received": False,
        }
        if "required_compounds" in gate:
            entry["required_compounds"] = list(gate["required_compounds"])
        if "compound" in gate:
            entry["compound"] = gate["compound"]
        phase1_gates.append(entry)

    return {
        "source_path": "analysis/gate_criteria.json",
        "schema_version": criteria_obj.get("schema_version"),
        "data_kind": criteria_obj.get("data_kind"),
        "phase1_gate_count": len(phase1_gates),
        "total_criteria_count": total_criteria,
        "proposed_criteria_count": proposed_criteria,
        "confirmed_criteria_count": confirmed_criteria,
        "owner_thresholds_confirmed": False,
        "gates": phase1_gates,
    }


def _build_virtual_cell_triage_hooks() -> dict[str, Any]:
    """Return strictly exploratory in-silico virtual-cell triage hooks via regen-workbench."""
    return {
        "counterpart_repo": "regen-workbench",
        "scope": "strictly_exploratory_in_silico_anterior_stromal_melanocyte_triage",
        "evidence_depth": "in_silico_or_synthetic_only",
        "gates_status": "G0..G7 not_met",
        "human_intervention_authorized": False,
        "confirmatory_claim_allowed": False,
        "substitutes_for_wet_lab_or_g1_g5_evidence": False,
        "longevity_claim_imported": False,
        "note": (
            "Link-only exploratory virtual-cell and spatial-transcriptomics triage "
            "hooks referencing regen-workbench's CellGemma, Arc State ST/SE, "
            "Tahoe-x1, and LUNA (EPFL MLBio) tool catalog for anterior-stromal "
            "melanocyte pigment-pathway and spatial stromal-layer hypothesis "
            "prioritization under G0..G7 not_met. Strictly in_silico_or_synthetic_only "
            "exploratory triage: does NOT pass any gate (G0..G7), does NOT substitute "
            "for paired washout measurements, mandatory isotope old_fraction tracking, "
            "or native iris stromal melanocyte evidence, authorizes zero spend, "
            "facility contact, or human intervention, and imports zero biological "
            "aging-hallmark or longevity claims."
        ),
        "hooks": [
            {
                "tool_name": "CellGemma",
                "tool_id": "cellgemma",
                "provider_repo": "regen-workbench",
                "evidence_depth": "in_silico_or_synthetic_only",
                "gates_status": "G0..G7 not_met",
                "human_intervention_authorized": False,
                "confirmatory_claim_allowed": False,
                "gate_alignment": ["G5"],
                "triage_domain": "anterior_stromal_melanocyte_pigment_pathway_triage",
                "role": (
                    "Exploratory single-cell transcriptomic query and hypothesis "
                    "triage comparing anterior iris stromal melanocyte versus "
                    "posterior IPE marker programs (TYR, OCA2, TPCN2, MLANA, MITF) "
                    "across adult and fetal uveal single-cell atlases prior to any "
                    "G5 Option A/B sourcing decision."
                ),
                "limits": (
                    "In-silico atlas triage only; cannot replace native adult "
                    "anterior-stromal melanocyte pharmacology or pass G5."
                ),
            },
            {
                "tool_name": "Arc State ST/SE",
                "tool_id": "arc_state_st_se",
                "provider_repo": "regen-workbench",
                "evidence_depth": "in_silico_or_synthetic_only",
                "gates_status": "G0..G7 not_met",
                "human_intervention_authorized": False,
                "confirmatory_claim_allowed": False,
                "gate_alignment": ["G1", "G4", "G5"],
                "triage_domain": "anterior_stromal_melanocyte_perturbation_triage",
                "role": (
                    "Exploratory State Transition (ST) and State Embedding (SE) "
                    "in-silico perturbation triage for ranking candidate "
                    "melanogenesis-modulation hypotheses (TYR inhibition, "
                    "OCA2/TPC2 melanosomal-pH modulation, production-up "
                    "comparators) before any paired exposure/withdrawal wet-lab assay."
                ),
                "limits": (
                    "In-silico perturbation embedding only; cannot estimate free-"
                    "compound-corrected washout half-times, scaffold retention, or "
                    "old_fraction melanin turnover, and cannot pass G1 or G4."
                ),
            },
            {
                "tool_name": "Tahoe-x1",
                "tool_id": "tahoe_x1",
                "provider_repo": "regen-workbench",
                "evidence_depth": "in_silico_or_synthetic_only",
                "gates_status": "G0..G7 not_met",
                "human_intervention_authorized": False,
                "confirmatory_claim_allowed": False,
                "gate_alignment": ["G1", "G4"],
                "triage_domain": "pigment_pathway_small_molecule_response_triage",
                "role": (
                    "Exploratory single-cell small-molecule perturbation foundation-"
                    "model triage for dose-context transcriptional pathway and "
                    "off-target cytotoxicity/viability screening prior to Phase-1 "
                    "Gate 2/3 solubility and viability measurements."
                ),
                "limits": (
                    "In-silico perturbation prior trained predominantly on non-iris "
                    "cell lines; cannot replace LC-MS/MS free-compound assays, "
                    "viability measurements, or paired washout kinetics."
                ),
            },
            {
                "tool_name": "LUNA (EPFL MLBio)",
                "tool_id": "luna_epfl_mlbio",
                "provider_repo": "regen-workbench",
                "evidence_depth": "in_silico_or_synthetic_only",
                "gates_status": "G0..G7 not_met",
                "human_intervention_authorized": False,
                "confirmatory_claim_allowed": False,
                "gate_alignment": ["G3", "G5"],
                "triage_domain": "spatial_stromal_layer_triage",
                "role": (
                    "Exploratory spatial tissue-architecture and stromal-layer "
                    "triage separating anterior iris stromal melanocyte layers, "
                    "stromal fibroblast co-culture niches, and posterior IPE "
                    "boundaries to scope G3 compartment optics priors and G5 "
                    "anterior-stromal cell-identity boundaries."
                ),
                "limits": (
                    "Exploratory spatial representation triage only; does not "
                    "supply published iris reflectance spectra or donor-eye "
                    "calibration measurements, and cannot pass G3 or G5."
                ),
            },
        ],
    }


def build_gate_readiness_summary(
    *,
    scenario_path: Path = DEFAULT_SCENARIO_V6_PATH,
    expected_scenario_sha256: str | None = PINNED_SCENARIO_V6_SHA256,
    repo_root: Path = REPO_ROOT,
    evidence_gap_matrix_path: Path = DEFAULT_EVIDENCE_GAP_MATRIX,
    milestone_ledger_path: Path = DEFAULT_MILESTONE_LEDGER_PATH,
    feasibility_verdict_path: Path = DEFAULT_FEASIBILITY_VERDICT_PATH,
    iris_cell_sourcing_path: Path = DEFAULT_IRIS_CELL_SOURCING_PATH,
    gate_criteria_path: Path = DEFAULT_GATE_CRITERIA_PATH,
    optics_gate_status_path: Path = DEFAULT_OPTICS_GATE_STATUS_PATH,
    paired_washout_dir: Path = DEFAULT_PAIRED_WASHOUT_DIR,
    assumptions_path: Path = DEFAULT_ASSUMPTIONS,
    strata_fixture_path: Path = DEFAULT_FIXTURE,
    eumelanin_spectrum_path: Path = DEFAULT_EUMELANIN_SPECTRUM_PATH,
    pheomelanin_spectrum_path: Path = DEFAULT_PHEOMELANIN_SPECTRUM_PATH,
    cie_observer_path: Path = DEFAULT_CIE_OBSERVER_PATH,
    cie_illuminant_path: Path = DEFAULT_CIE_ILLUMINANT_PATH,
    expected_gap_matrix_sha256: str | None = PINNED_EVIDENCE_GAP_MATRIX_SHA256,
    expected_milestone_ledger_sha256: str | None = PINNED_MILESTONE_LEDGER_SHA256,
    expected_feasibility_verdict_sha256: str | None = PINNED_FEASIBILITY_VERDICT_SHA256,
    expected_iris_cell_sourcing_sha256: str | None = PINNED_IRIS_CELL_SOURCING_SHA256,
    expected_gate_criteria_sha256: str | None = PINNED_GATE_CRITERIA_SHA256,
    expected_optics_gate_status_sha256: str | None = PINNED_OPTICS_GATE_STATUS_SHA256,
) -> dict[str, Any]:
    """Build and verify the read-only G1..G5, G7 / M0..M6 gate-readiness summary."""
    try:
        scenario, scenario_sha = load_scenario(scenario_path)
    except (ContractError, OSError) as exc:
        raise GateReadinessError(f"Failed to load settlement-006 scenario: {exc}") from exc

    if expected_scenario_sha256 is not None and scenario_sha != expected_scenario_sha256:
        raise GateReadinessError(
            f"Scenario v6 SHA-256 mismatch: observed {scenario_sha}, expected {expected_scenario_sha256}"
        )

    # Verify the 6 core research / gate / optics-gate artifacts read-only
    gap_pin, gap_raw = _pin_file(
        evidence_gap_matrix_path,
        "Evidence gap matrix",
        expected_sha256=expected_gap_matrix_sha256,
        expected_bytes=PINNED_EVIDENCE_GAP_MATRIX_BYTES if expected_gap_matrix_sha256 == PINNED_EVIDENCE_GAP_MATRIX_SHA256 else None,
        repo_root=repo_root,
    )
    ledger_pin, ledger_raw = _pin_file(
        milestone_ledger_path,
        "Milestone and budget ledger",
        expected_sha256=expected_milestone_ledger_sha256,
        expected_bytes=PINNED_MILESTONE_LEDGER_BYTES if expected_milestone_ledger_sha256 == PINNED_MILESTONE_LEDGER_SHA256 else None,
        repo_root=repo_root,
    )
    verdict_pin, verdict_raw = _pin_file(
        feasibility_verdict_path,
        "Feasibility verdict v2",
        expected_sha256=expected_feasibility_verdict_sha256,
        expected_bytes=PINNED_FEASIBILITY_VERDICT_BYTES if expected_feasibility_verdict_sha256 == PINNED_FEASIBILITY_VERDICT_SHA256 else None,
        repo_root=repo_root,
    )
    sourcing_pin, sourcing_raw = _pin_file(
        iris_cell_sourcing_path,
        "Iris-cell sourcing note",
        expected_sha256=expected_iris_cell_sourcing_sha256,
        expected_bytes=PINNED_IRIS_CELL_SOURCING_BYTES if expected_iris_cell_sourcing_sha256 == PINNED_IRIS_CELL_SOURCING_SHA256 else None,
        repo_root=repo_root,
    )
    criteria_pin, _ = _pin_file(
        gate_criteria_path,
        "Phase-1 gate criteria JSON",
        expected_sha256=expected_gate_criteria_sha256,
        expected_bytes=PINNED_GATE_CRITERIA_BYTES if expected_gate_criteria_sha256 == PINNED_GATE_CRITERIA_SHA256 else None,
        repo_root=repo_root,
    )
    optics_gate_pin, _ = _pin_file(
        optics_gate_status_path,
        "Optics v1 measured-melanin gate status JSON",
        expected_sha256=expected_optics_gate_status_sha256,
        expected_bytes=PINNED_OPTICS_GATE_STATUS_BYTES if expected_optics_gate_status_sha256 == PINNED_OPTICS_GATE_STATUS_SHA256 else None,
        repo_root=repo_root,
    )

    _check_ledger_and_doc_invariants(
        gap_raw.decode("utf-8"),
        ledger_raw.decode("utf-8"),
        verdict_raw.decode("utf-8"),
        sourcing_raw.decode("utf-8"),
    )

    try:
        criteria_obj, _ = load_strict_json(gate_criteria_path)
        optics_gate_obj, _ = load_strict_json(optics_gate_status_path)
    except (ContractError, OSError) as exc:
        raise GateReadinessError(f"Failed to parse gate JSON artifact: {exc}") from exc

    if not isinstance(optics_gate_obj, dict) or not str(optics_gate_obj.get("status", "")).startswith("unevaluated"):
        raise GateReadinessError(
            f"Expected optics gate_status.json to remain unevaluated, got {optics_gate_obj!r}"
        )

    # Also verify existing ocular-evidence boundary + 6 optical/washout reference artifacts read-only
    try:
        build_ocular_evidence_boundary_summary(
            paired_washout_dir=paired_washout_dir,
            assumptions_path=assumptions_path,
            strata_fixture_path=strata_fixture_path,
            evidence_gap_matrix_path=evidence_gap_matrix_path,
            expected_gap_matrix_sha256=expected_gap_matrix_sha256,
            expected_paired_receipt_sha256=PINNED_PAIRED_RECEIPT_SHA256,
        )
    except SettlementContributionError as exc:
        raise GateReadinessError(f"Ocular evidence boundary verification failed: {exc}") from exc

    paired_receipt_pin, _ = _pin_file(
        paired_washout_dir / "receipt.json",
        "Paired washout archive receipt",
        expected_sha256=PINNED_PAIRED_RECEIPT_SHA256,
        expected_bytes=PINNED_PAIRED_RECEIPT_BYTES,
        repo_root=repo_root,
    )
    strata_pin, _ = _pin_file(
        strata_fixture_path,
        "Synthetic strata reporting fixture",
        expected_sha256=PINNED_STRATA_FIXTURE_SHA256,
        expected_bytes=PINNED_STRATA_FIXTURE_BYTES,
        repo_root=repo_root,
    )
    eumelanin_pin, _ = _pin_file(
        eumelanin_spectrum_path,
        "Measured eumelanin spectrum",
        expected_sha256=PINNED_EUMELANIN_SPECTRUM_SHA256,
        expected_bytes=PINNED_EUMELANIN_BYTES,
        repo_root=repo_root,
    )
    pheomelanin_pin, _ = _pin_file(
        pheomelanin_spectrum_path,
        "Measured pheomelanin spectrum",
        expected_sha256=PINNED_PHEOMELANIN_SPECTRUM_SHA256,
        expected_bytes=PINNED_PHEOMELANIN_BYTES,
        repo_root=repo_root,
    )
    cie_obs_pin, _ = _pin_file(
        cie_observer_path,
        "CIE 1931 2-deg observer table",
        expected_sha256=PINNED_CIE_OBSERVER_SHA256,
        expected_bytes=PINNED_CIE_OBSERVER_BYTES,
        repo_root=repo_root,
    )
    cie_d65_pin, _ = _pin_file(
        cie_illuminant_path,
        "CIE standard illuminant D65 table",
        expected_sha256=PINNED_CIE_ILLUMINANT_SHA256,
        expected_bytes=PINNED_CIE_ILLUMINANT_BYTES,
        repo_root=repo_root,
    )

    pinned_research_and_gate_artifacts = [
        {
            **gap_pin,
            "role": "evidence_gap_and_gate_matrix",
            "gates_covered": ["G1", "G2", "G3", "G4", "G5", "G7"],
        },
        {
            **ledger_pin,
            "role": "milestone_and_budget_ledger",
            "gates_covered": ["M0", "M1", "M2", "M3", "M4", "M5", "M6"],
        },
        {
            **verdict_pin,
            "role": "feasibility_verdict_v2_skeleton",
            "gates_covered": ["G1", "G2", "G3", "G4", "G5", "G7"],
        },
        {
            **sourcing_pin,
            "role": "g5_iris_cell_sourcing_note",
            "gates_covered": ["G5"],
        },
        {
            **criteria_pin,
            "role": "phase1_feasibility_gate_criteria",
            "gates_covered": ["G1", "G2", "G4"],
        },
        {
            **optics_gate_pin,
            "role": "g3_measured_melanin_optics_gate_status",
            "gates_covered": ["G3"],
        },
    ]

    pinned_optics_and_washout_artifacts = [
        {**paired_receipt_pin, "role": "paired_washout_archive_receipt"},
        {**strata_pin, "role": "synthetic_strata_reporting_fixture"},
        {**eumelanin_pin, "role": "measured_eumelanin_extinction_spectrum"},
        {**pheomelanin_pin, "role": "measured_pheomelanin_extinction_spectrum"},
        {**cie_obs_pin, "role": "cie_1931_2deg_observer_table"},
        {**cie_d65_pin, "role": "cie_standard_illuminant_d65_table"},
    ]

    gates_summary: list[dict[str, Any]] = [
        {
            "gate_id": "G1",
            "title": "Comparative recovery resolved",
            "status": "not_started",
            "owner_thresholds_confirmed": False,
            "evidence_class_current": "registered",
            "milestones_carrying": ["M1", "M2", "M6"],
            "proposed_thresholds": {
                "comparative_washout_half_time_difference_pct_lt": 50.0,
                "day14_free_compound_corrected_synthesis_flux_recovery_pct_ge": 80.0,
                "cell_viability_pct_ge": 70.0,
                "min_passing_donors_or_lines": "2_of_3",
                "status": "PROPOSED_owner_to_confirm",
            },
            "blocking_evidence_gap": (
                "No paired KT-939 vs thiamidol exposure-and-withdrawal dataset in one "
                "human pigment-cell system with free-compound accounting and mandatory "
                "isotope old_fraction tracking; the Nov 15 run is synthetic only."
            ),
            "owner_action_pending": (
                "Confirm or revise G1 thresholds; authorize any Phase-1/2 facility "
                "quote, contact, contract, or spend (0 quotes sent, $0 committed)."
            ),
            "source_refs": [
                "research/evidence-gap-matrix.md",
                "research/feasibility-verdict-v2.md",
                "analysis/washout-paired-design-simulation-run-2026-11-15/receipt.json",
            ],
        },
        {
            "gate_id": "G2",
            "title": "Old-pigment tracking validated",
            "status": "not_started",
            "owner_thresholds_confirmed": False,
            "evidence_class_current": "registered",
            "milestones_carrying": ["M1", "M2", "M6"],
            "proposed_thresholds": {
                "old_pool_fraction_lod_fraction_of_total_le": 0.10,
                "chemical_melanin_agreement_pct_le": 15.0,
                "mandatory_readout_field": "old_fraction",
                "fallback": "melanosome_counting_via_em_pulse_chase_old_pool_unidentified",
                "status": "PROPOSED_owner_to_confirm",
            },
            "blocking_evidence_gap": (
                "Heavy/light melanin isotope-ratio separation not yet experimentally "
                "demonstrated in pigmented human melanocytes with stated LOD; "
                "old_fraction remains mandatory in every candidate design."
            ),
            "owner_action_pending": (
                "Confirm G2 isotope LOD threshold and authorize Phase-1 Gate 1 "
                "method validation if proceeding."
            ),
            "source_refs": [
                "research/evidence-gap-matrix.md",
                "research/feasibility-verdict-v2.md",
                "analysis/gate_criteria.json",
            ],
        },
        {
            "gate_id": "G3",
            "title": "Appearance relation quantified",
            "status": "not_started",
            "calibration_gate_status": optics_gate_obj["status"],
            "owner_thresholds_confirmed": False,
            "evidence_class_current": "none",
            "milestones_carrying": ["M4", "M6"],
            "proposed_thresholds": {
                "cielab_delta_e_ab_le": optics_gate_obj["delta_E_tolerance"],
                "reflectance_rmse_pct_le": optics_gate_obj["reflectance_rmse_tolerance_percent"],
                "status": "PROPOSED_owner_to_confirm",
            },
            "self_consistency_checks": dict(optics_gate_obj["self_consistency_checks"]),
            "blocking_evidence_gap": (
                "Forward Beer-Lambert optics v1 with measured Sarna & Swartz (1988) "
                "melanin spectra and CIE 1931 2-deg / D65 tables passes internal "
                "self-consistency checks, but calibration remains unevaluated "
                "pending accessible published iris reflectance spectra."
            ),
            "owner_action_pending": (
                "Confirm G3 calibration tolerance and select published-spectra "
                "data-access route (and optional donor-eye work)."
            ),
            "source_refs": [
                "research/evidence-gap-matrix.md",
                "research/feasibility-verdict-v2.md",
                "analysis/optics-v1-measured-melanin-run-2026-11-09/gate_status.json",
            ],
        },
        {
            "gate_id": "G4",
            "title": "Production-up on/off cycle measured",
            "status": "not_started",
            "owner_thresholds_confirmed": False,
            "evidence_class_current": "registered",
            "milestones_carrying": ["M1", "M3", "M6"],
            "proposed_thresholds": {
                "return_within_baseline_pct_le": 20.0,
                "return_window_days_le": 21,
                "cell_viability_pct_ge": 70.0,
                "status": "PROPOSED_owner_to_confirm",
            },
            "blocking_evidence_gap": (
                "Ampyrone has zero washout/withdrawal data and an unresolved TYR "
                "catechol-quinone colored-product interference question; TPC2-A1-P "
                "upper-end 105 uM concentration remains exploratory pending "
                "solubility/cytotoxicity gating."
            ),
            "owner_action_pending": (
                "Confirm G4 thresholds and decide whether/when to stage production-up "
                "and TPC2 arms (no contact or spend authorized)."
            ),
            "source_refs": [
                "research/evidence-gap-matrix.md",
                "research/feasibility-verdict-v2.md",
                "analysis/gate_criteria.json",
            ],
        },
        {
            "gate_id": "G5",
            "title": "Human iris-cell foundation",
            "status": "not_started",
            "owner_thresholds_confirmed": False,
            "evidence_class_current": "registered",
            "milestones_carrying": ["M5", "M6"],
            "proposed_thresholds": {
                "sourced_line_qc_pass_rate_pct_ge": 67.0,
                "min_donors_mlana_tyr_positive_and_viable_p3": "2_of_3",
                "viability_pct_ge": 70.0,
                "status": "PROPOSED_owner_to_confirm",
            },
            "literature_sweep_recorded": True,
            "registered_primary_iris_studies_count": 7,
            "commercial_iris_stromal_melanocyte_lines_available": 0,
            "blocking_evidence_gap": (
                "No commercial human anterior iris stromal melanocyte line exists "
                "(vendors supply posterior HIPEpiC, fibroblasts, or skin melanocytes); "
                "zero registered studies measure drug washout or OCA2/TPC2 function "
                "in iris-derived melanocytes."
            ),
            "owner_action_pending": (
                "Decide between Option A (registered evidence suffices for now, $0) "
                "and Option B (academic/eye-bank isolation + OCA2/TPC2/TYR atlas "
                "extension, planning estimate $1k-$5k+)."
            ),
            "source_refs": [
                "research/evidence-gap-matrix.md",
                "research/iris-cell-sourcing-note.md",
                "research/feasibility-verdict-v2.md",
            ],
        },
        {
            "gate_id": "G7",
            "title": "Integrated verdict",
            "status": "not_started",
            "owner_thresholds_confirmed": False,
            "evidence_class_current": "none",
            "milestones_carrying": ["M6"],
            "proposed_thresholds": {
                "branch_traceability_row_compliance_pct": 100.0,
                "evidence_class_hierarchy": "measured > registered > none",
                "status": "PROPOSED_owner_to_confirm",
            },
            "branches_reranked_count": 0,
            "total_mechanism_branches": 5,
            "verdicts_recorded": 0,
            "blocking_evidence_gap": (
                "Draft skeleton only; all five branches remain un-reranked pending "
                "G1..G5 evidence and owner confirmation of go/no-go thresholds."
            ),
            "owner_action_pending": (
                "Confirm all G1..G5, G7 thresholds before any M6 review; no go/no-go "
                "verdict is recorded."
            ),
            "source_refs": [
                "research/evidence-gap-matrix.md",
                "research/feasibility-verdict-v2.md",
                "research/milestone-budget-ledger.md",
            ],
        },
    ]

    milestones_summary: list[dict[str, Any]] = [
        {
            "milestone_id": "M0",
            "title": "Groundwork complete",
            "status": "in_progress_owner_actions_pending",
            "gates_linked": [],
            "agent_groundwork_recorded": True,
            "owner_actions_pending": True,
            "quotes_sent": 0,
            "committed_spend_usd": 0,
            "planning_estimate": "$0-100 (agent/API groundwork only)",
        },
        {
            "milestone_id": "M1",
            "title": "Gates decided",
            "status": "not_started",
            "gates_linked": ["G1", "G2", "G4"],
            "quotes_sent": 0,
            "committed_spend_usd": 0,
            "planning_estimate": "$8k-30k (Phase 1 feasibility gates; unquoted)",
        },
        {
            "milestone_id": "M2",
            "title": "Primary comparison landed",
            "status": "not_started",
            "gates_linked": ["G1", "G2"],
            "quotes_sent": 0,
            "committed_spend_usd": 0,
            "planning_estimate": "$20k-75k (Phase 2 paired washout matrix; unquoted)",
        },
        {
            "milestone_id": "M3",
            "title": "Production-up cycle measured",
            "status": "not_started",
            "gates_linked": ["G4"],
            "quotes_sent": 0,
            "committed_spend_usd": 0,
            "planning_estimate": "Included in Phase 2 staged budget range (unquoted)",
        },
        {
            "milestone_id": "M4",
            "title": "Optics v1 calibrated",
            "status": "not_started",
            "gates_linked": ["G3"],
            "quotes_sent": 0,
            "committed_spend_usd": 0,
            "planning_estimate": "$0-500 compute; $5k-20k if optional donor-eye",
        },
        {
            "milestone_id": "M5",
            "title": "Iris-cell foundation documented",
            "status": "not_started",
            "gates_linked": ["G5"],
            "literature_sweep_recorded": True,
            "quotes_sent": 0,
            "committed_spend_usd": 0,
            "planning_estimate": "$0 Option A (registered) or $1k-5k+ Option B",
        },
        {
            "milestone_id": "M6",
            "title": "Integrated verdict v2",
            "status": "not_started",
            "gates_linked": ["G1", "G2", "G3", "G4", "G5", "G7"],
            "quotes_sent": 0,
            "committed_spend_usd": 0,
            "planning_estimate": "$0 (documentary integration after M1-M5)",
        },
    ]

    summary: dict[str, Any] = {
        "schema": GATE_SUMMARY_SCHEMA,
        "scenario_id": scenario["scenario_id"],
        "scenario_sha256": scenario_sha,
        "repo": REPO_NAME,
        "zone_id": ZONE_ID,
        "generated_by": GENERATED_BY_COMMAND,
        "disclaimer": SUMMARY_DISCLAIMER,
        "overall_gate_status": "not_started",
        "owner_thresholds_confirmed": False,
        "owner_wet_lab_gates_pending": True,
        "human_intervention_authorized": False,
        "confirmatory_claim_allowed": False,
        "committed_spend_usd": 0,
        "quotes_sent": 0,
        "contracts_signed": 0,
        "facility_contacts_initiated": 0,
        "scientific_review": "not_established_by_this_tool",
        "desk_handoff_scientific_review": "unrecorded_in_catalog",
        "longevity_links": [],
        "longevity_hallmarks": [],
        "portfolio_boundaries": {
            "building_gates_status": "BG-001..015 UNRESOLVED",
            "sustainability": "not_assessed",
            "physical_flight_ready": False,
            "habitability_assessed": False,
        },
        "reporting_invariants": {
            "isotope_readout_mandatory": True,
            "isotope_readout_field": "old_fraction",
            "pooled_statistics_reported": False,
            "wilson_intervals_reported": False,
            "missing_strata_never_coerced_to_zero": True,
            "robot_custody_scope": "evidence_and_inert_barcode_logistics_only",
        },
        "pinned_artifacts": pinned_research_and_gate_artifacts,
        "pinned_optics_and_washout_reference_artifacts": pinned_optics_and_washout_artifacts,
        "phase_1_contract_gate_criteria": _summarize_phase1_gate_criteria(criteria_obj),
        "gates": gates_summary,
        "milestones": milestones_summary,
        "virtual_cell_in_silico_triage_hooks": _build_virtual_cell_triage_hooks(),
    }
    return summary


def _protected_paths(scenario_path: Path) -> tuple[Path, ...]:
    return (
        scenario_path,
        DEFAULT_SCENARIO_V6_PATH,
        ROOT / "settlement_006_contract.py",
        Path(__file__).resolve(),
        DEFAULT_EVIDENCE_GAP_MATRIX,
        DEFAULT_MILESTONE_LEDGER_PATH,
        DEFAULT_FEASIBILITY_VERDICT_PATH,
        DEFAULT_IRIS_CELL_SOURCING_PATH,
        DEFAULT_GATE_CRITERIA_PATH,
        DEFAULT_OPTICS_GATE_STATUS_PATH,
        DEFAULT_PAIRED_WASHOUT_DIR,
        DEFAULT_ASSUMPTIONS,
        DEFAULT_FIXTURE,
        DEFAULT_EUMELANIN_SPECTRUM_PATH,
        DEFAULT_PHEOMELANIN_SPECTRUM_PATH,
        DEFAULT_CIE_OBSERVER_PATH,
        DEFAULT_CIE_ILLUMINANT_PATH,
        REPO_ROOT / "examples" / "settlement-001",
        REPO_ROOT / "examples" / "settlement-002",
        REPO_ROOT / "examples" / "settlement-003",
        REPO_ROOT / "examples" / "settlement-004",
        REPO_ROOT / "examples" / "settlement-005",
    )


def _cmd_emit(args: argparse.Namespace) -> int:
    try:
        summary = build_gate_readiness_summary(
            scenario_path=args.scenario,
            expected_scenario_sha256=args.expected_scenario_sha256,
            repo_root=args.repo_root,
        )
        payload = canonical_json_bytes(summary)
        if str(args.out) == "-":
            sys.stdout.buffer.write(payload)
            return 0
        out_path = Path(args.out)
        _check_safe_output_path(out_path, _protected_paths(args.scenario))
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_bytes(payload)
        print(f"Wrote {out_path} ({len(payload)} bytes, sha256={sha256_bytes(payload)})")
    except (GateReadinessError, SettlementContributionError, ContractError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    return 0


def _cmd_check(args: argparse.Namespace) -> int:
    try:
        rebuilt = build_gate_readiness_summary(
            scenario_path=args.scenario,
            expected_scenario_sha256=args.expected_scenario_sha256,
            repo_root=args.repo_root,
        )
        rebuilt_bytes = canonical_json_bytes(rebuilt)
        committed_obj, committed_bytes = load_strict_json(args.summary)
    except (GateReadinessError, SettlementContributionError, ContractError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2

    if committed_bytes != rebuilt_bytes:
        print(
            f"DRIFT: {args.summary} differs from re-emitted bytes "
            f"(committed={sha256_bytes(committed_bytes)}, rebuilt={sha256_bytes(rebuilt_bytes)})",
            file=sys.stderr,
        )
        return 2

    forbidden = "/" + "workspace/"
    if forbidden in committed_bytes.decode("utf-8"):
        print(f"INVALID: host workspace path leaked into {args.summary}", file=sys.stderr)
        return 2

    if (
        committed_obj.get("schema") != GATE_SUMMARY_SCHEMA
        or committed_obj.get("overall_gate_status") != "not_started"
        or committed_obj.get("owner_thresholds_confirmed") is not False
        or committed_obj.get("human_intervention_authorized") is not False
        or committed_obj.get("confirmatory_claim_allowed") is not False
        or committed_obj.get("committed_spend_usd") != 0
        or committed_obj.get("quotes_sent") != 0
        or committed_obj.get("longevity_links") != []
        or committed_obj.get("longevity_hallmarks") != []
    ):
        print(f"INVALID: guardrail invariant violated in {args.summary}", file=sys.stderr)
        return 2

    print(
        f"OK: gate_readiness={sha256_bytes(committed_bytes)[:12]} ({len(committed_bytes)} bytes, "
        f"gates={len(committed_obj['gates'])}, milestones={len(committed_obj['milestones'])}, "
        f"pinned_artifacts={len(committed_obj['pinned_artifacts'])}, "
        f"triage_hooks={len(committed_obj['virtual_cell_in_silico_triage_hooks']['hooks'])}, "
        f"committed_spend_usd={committed_obj['committed_spend_usd']}, "
        f"quotes_sent={committed_obj['quotes_sent']})"
    )
    return 0


def build_parser() -> argparse.ArgumentParser:
    """Build the gate-readiness summary CLI parser."""
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    p_emit = sub.add_parser(
        "emit",
        help="Emit canonical examples/settlement-006/gate-readiness-summary.json.",
    )
    p_emit.add_argument("--scenario", type=Path, default=DEFAULT_SCENARIO_V6_PATH)
    p_emit.add_argument("--expected-scenario-sha256", default=PINNED_SCENARIO_V6_SHA256)
    p_emit.add_argument("--out", default=str(DEFAULT_SUMMARY_OUT_PATH))
    p_emit.add_argument("--repo-root", type=Path, default=REPO_ROOT)
    p_emit.set_defaults(func=_cmd_emit)

    p_chk = sub.add_parser(
        "check",
        help="Verify all pinned research/optics/gate artifacts and byte-exact gate-readiness summary.",
    )
    p_chk.add_argument("--scenario", type=Path, default=DEFAULT_SCENARIO_V6_PATH)
    p_chk.add_argument("--expected-scenario-sha256", default=PINNED_SCENARIO_V6_SHA256)
    p_chk.add_argument("--summary", type=Path, default=DEFAULT_SUMMARY_OUT_PATH)
    p_chk.add_argument("--repo-root", type=Path, default=REPO_ROOT)
    p_chk.set_defaults(func=_cmd_check)

    return parser


def main(argv: list[str] | None = None) -> int:
    """CLI entry point."""
    args = build_parser().parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
