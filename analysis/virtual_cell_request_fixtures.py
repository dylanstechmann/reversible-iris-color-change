#!/usr/bin/env python3
"""Emit and verify settlement-007 GSE199013 iris melanocyte virtual-cell dry-run fixtures.

Pure Python standard-library generator/checker for ``iris-color-without-contacts``
(``settlement-007`` Phase 2H). Consumes pinned local iris atlas, target snapshot,
compound structure, gate-criteria, and iris-cell sourcing artifacts strictly
read-only (never mutating any pinned file and never importing sibling repositories
at runtime) and emits six strictly ``in_silico_or_synthetic_only`` offline dry-run
request fixtures plus ``manifest.json`` under
``examples/settlement-007/virtual-cell-fixtures/``:

1. ``cellgemma-iris-melanocyte.json`` (``cellgemma-perturbation-request/1``)
2. ``arc-state-st-iris-selectivity.json`` (``arc-state-st-request/1``)
3. ``arc-state-se-gse199013-donors.json`` (``arc-state-se-request/1``)
4. ``tahoe-x1-iris-compounds.json`` (``tahoe-x1-request/1``)
5. ``luna-iris-stroma-ipe-3d.json`` (``luna-spatial-request/1``)
6. ``omtx-tyr-tpcn2-screen.json`` (``omtx-screen-request/1``)
7. ``manifest.json`` (``iris-color-without-contacts/virtual-cell-fixtures-manifest/1``)

All fixtures are anchored to:
- Adult human iris snRNA-seq atlas ``GSE199013`` (``57,422`` primary nuclei in
  ``analysis/iris-atlas-run-2026-10-17/summary.json``: anterior-stromal
  ``Uveal_Melanocyte`` 17,811 vs posterior ``Iris_PPE`` 15,583, ``Iris_APE`` 9,417,
  and stromal ``Iris_Fibro`` 11,909, explicitly preserving the 6 overlapping donor
  labels caveat — NOT 6 independent biological replicates),
- The 18-gene iris pigment, melanophagy, and lineage-selectivity panel
  (12 fixed-panel genes ``TYR``, ``OCA2``, ``SLC45A2``, ``TPCN2``, ``OPTN``,
  ``RCHY1``, ``TBK1``, ``MLANA``, ``PMEL``, ``MITF``, ``PTK2``, ``ITCH`` plus
  6 extended pigmentation/signaling markers ``TYRP1``, ``DCT``, ``HERC2``,
  ``SLC24A5``, ``PTGFR``, ``EDNRB``),
- The 4 predeclared Phase-1 test compounds ``KT-939``, ``Thiamidol``, ``Ampyrone``,
  and ``TPC2-A1-P`` (preserving exact archived SMILES for KT-939, Thiamidol, and
  Ampyrone while explicitly flagging TPC2-A1-P's dry-run placeholder SMILES as
  unarchived in ``analysis/workbench-comparison-2026-10-17/compounds.csv``),
- Archived UniProt ``P14679`` (``CHEMBL1973``) human tyrosinase sequence (529 aa)
  alongside the ``structure_assessment.json`` warning (``PDB 7RK7`` rejected as
  9-aa immune peptide; ``AF-P14679-F1`` lacks catalytic Cu cofactors;
  ``docking_performed: false``).

Hard standing invariants enforced fail-closed:
- ``evidence_depth_cap: "in_silico_or_synthetic_only"``
- ``adapter_status: "offline_dry_run_fixture"``
- ``wet_lab_validation_required: true``
- ``clinical_or_therapeutic_authorized: false``
- ``gates_status: "G0..G7 not_met"``
- ``owner_thresholds_confirmed: false``
- ``committed_spend_usd: 0``
- ``quotes_sent: 0``
- ``human_intervention_authorized: false``
- ``confirmatory_claim_allowed: false``
- ``old_fraction_isotope_tracking_substituted: false``
- ``longevity_links: []`` and ``longevity_hallmarks: []``

AI-assisted personal hobby and learning prototype (agent-run; owner review
pending). No wet-lab, clinical, ocular-delivery, therapeutic, anti-aging,
longevity, flight, or habitation readiness is claimed or authorized.
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import math
from pathlib import Path
import re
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
    PINNED_GATE_CRITERIA_BYTES,
    PINNED_GATE_CRITERIA_SHA256,
    PINNED_IRIS_CELL_SOURCING_BYTES,
    PINNED_IRIS_CELL_SOURCING_SHA256,
)
from settlement_007_contract import (  # noqa: E402
    ContractError,
    SCENARIO_ID,
    SHA256_RE,
    VIRTUAL_CELL_EVIDENCE_DEPTH_CAP,
    canonical_json_bytes,
    load_scenario,
    load_strict_json,
    sha256_bytes,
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

MANIFEST_SCHEMA = "iris-color-without-contacts/virtual-cell-fixtures-manifest/1"
ADAPTER_STATUS = "offline_dry_run_fixture"
EVIDENCE_TIER = VIRTUAL_CELL_EVIDENCE_DEPTH_CAP
GATES_STATUS = "G0..G7 not_met"
SCIENTIFIC_REVIEW = "not_established_by_this_tool"

DEFAULT_SCENARIO_V7_PATH = REPO_ROOT / "examples" / "settlement-007" / "scenario.json"
DEFAULT_FIXTURES_DIR = (
    REPO_ROOT / "examples" / "settlement-007" / "virtual-cell-fixtures"
)
DEFAULT_ATLAS_SUMMARY_PATH = ROOT / "iris-atlas-run-2026-10-17" / "summary.json"
DEFAULT_TYR_FASTA_PATH = (
    ROOT / "target-snapshots-2026-10-17" / "P14679_1792251969922977374.fasta"
)
DEFAULT_STRUCTURE_ASSESSMENT_PATH = (
    ROOT / "target-snapshots-2026-10-17" / "structure_assessment.json"
)
DEFAULT_KT939_STRUCTURES_PATH = ROOT / "kt939-comparison-run-2026-10-22" / "structures.csv"
DEFAULT_THIAMIDOL_PUBCHEM_PATH = (
    ROOT / "binding-benchmark-run-2026-10-17" / "pubchem" / "thiamidol.pubchem.json"
)
DEFAULT_AMPYRONE_PUBCHEM_PATH = (
    ROOT / "binding-benchmark-run-2026-10-17" / "pubchem" / "ampyrone.pubchem.json"
)
DEFAULT_METHOTREXATE_PUBCHEM_PATH = (
    ROOT / "binding-benchmark-run-2026-10-17" / "pubchem" / "methotrexate.pubchem.json"
)
DEFAULT_WORKBENCH_COMPOUNDS_PATH = (
    ROOT / "workbench-comparison-2026-10-17" / "compounds.csv"
)

PINNED_SCENARIO_V7_SHA256 = (
    "c116fd948ed6bd31aa4b4f4145330ab20ae06b77cb656273a021050c145ab475"
)
PINNED_SCENARIO_V7_BYTES = 16908

PINNED_ATLAS_SUMMARY_SHA256 = (
    "7ae28ea39bf1f40240b4c5dac94cbb775e80c981c6ea035923a59e1699f10580"
)
PINNED_ATLAS_SUMMARY_BYTES = 3592

PINNED_TYR_FASTA_SHA256 = (
    "447fa451a54ba6b31038815a092254bbea3645adc0ce354ed6685f544a37ff9d"
)
PINNED_TYR_FASTA_BYTES = 612

PINNED_STRUCTURE_ASSESSMENT_SHA256 = (
    "22f6deca6ae67adf004417b5afc8489a4cb2369612e5bc32bd3396c40452723b"
)
PINNED_STRUCTURE_ASSESSMENT_BYTES = 646

PINNED_KT939_STRUCTURES_SHA256 = (
    "dc796cf779bb5d3407d916ace0dbc1b0f084bf5d49d1a33d045f15c8ac146f39"
)
PINNED_KT939_STRUCTURES_BYTES = 577

PINNED_THIAMIDOL_PUBCHEM_SHA256 = (
    "050454503ba0fd9ab30f431f6ac11621bc9895fde1a4b8040b7954cf2f2b25e7"
)
PINNED_THIAMIDOL_PUBCHEM_BYTES = 408

PINNED_AMPYRONE_PUBCHEM_SHA256 = (
    "a8d1c6eb923a3b89639f4d057e728aebb84ad94e87ac2b36a112494915c3b11a"
)
PINNED_AMPYRONE_PUBCHEM_BYTES = 337

PINNED_METHOTREXATE_PUBCHEM_SHA256 = (
    "4bbad697dfcbf5c9cce1ffc955c06dd6747dd7568b35b139334cb9771119ebf0"
)
PINNED_METHOTREXATE_PUBCHEM_BYTES = 416

PINNED_WORKBENCH_COMPOUNDS_SHA256 = (
    "ac8022119b5a928b78cf65bb8b783e0548d52cc94603dc3d1ce0df14b6ec695e"
)
PINNED_WORKBENCH_COMPOUNDS_BYTES = 1974

# 12 GSE199013 fixed-panel genes + 6 extended iris pigment/signaling markers
FIXED_ATLAS_PANEL_GENES: tuple[str, ...] = (
    "TYR",
    "OCA2",
    "SLC45A2",
    "TPCN2",
    "OPTN",
    "RCHY1",
    "TBK1",
    "MLANA",
    "PMEL",
    "MITF",
    "PTK2",
    "ITCH",
)
EXTENDED_IRIS_PANEL_GENES: tuple[str, ...] = (
    "TYRP1",
    "DCT",
    "HERC2",
    "SLC24A5",
    "PTGFR",
    "EDNRB",
)
ANCHORED_GENE_PANEL: tuple[str, ...] = tuple(
    sorted(FIXED_ATLAS_PANEL_GENES + EXTENDED_IRIS_PANEL_GENES)
)

PHASE1_COMPOUNDS: tuple[str, ...] = (
    "KT-939",
    "Thiamidol",
    "Ampyrone",
    "TPC2-A1-P",
)

# Explicit synthetic dry-run placeholder SMILES for TPC2-A1-P (not archived in
# analysis/workbench-comparison-2026-10-17/compounds.csv; must be resolved via
# PubChem/ChEMBL against Gerndt et al., 2020 PMID 32167471 before any live run).
TPC2_A1_P_DRY_RUN_PLACEHOLDER_SMILES = "c1ccc(-c2ccc(C(=O)O)[nH]2)cc1"
DMSO_VEHICLE_SMILES = "CS(=O)C"

FIXTURE_FILENAMES: tuple[str, ...] = (
    "arc-state-se-gse199013-donors.json",
    "arc-state-st-iris-selectivity.json",
    "cellgemma-iris-melanocyte.json",
    "luna-iris-stroma-ipe-3d.json",
    "omtx-tyr-tpcn2-screen.json",
    "tahoe-x1-iris-compounds.json",
)

GENERATED_BY_COMMAND = "python3 -B analysis/virtual_cell_request_fixtures.py emit"

MANIFEST_DISCLAIMER = (
    "AI-assisted personal hobby and learning offline dry-run virtual-cell fixture "
    "bundle (agent-run; owner review pending) for iris-color-without-contacts under "
    "settlement-007. Anchored read-only to adult human iris snRNA-seq atlas GSE199013 "
    "(57,422 nuclei; 6 overlapping donor labels that are NOT independent biological "
    "replicates) and archived UniProt/PubChem/KT-939 snapshots without mutating any "
    "pinned file. All 6 fixtures are strictly in_silico_or_synthetic_only "
    "(adapter_status=offline_dry_run_fixture, wet_lab_validation_required=true, "
    "clinical_or_therapeutic_authorized=false). Makes zero biological aging-hallmark, "
    "anti-aging, longevity-intervention, clinical, medical, ocular-delivery, "
    "therapeutic, wet-lab, flight, or habitation claims. gates_status='G0..G7 not_met', "
    "owner_thresholds_confirmed=false, committed_spend_usd=0, quotes_sent=0, "
    "human_intervention_authorized=false, confirmatory_claim_allowed=false, "
    "old_fraction_isotope_tracking_substituted=false, longevity_links=[], "
    "longevity_hallmarks=[], BG-001..015 remain UNRESOLVED, sustainability remains "
    "not_assessed, physical_flight_ready=false, and habitability_assessed=false."
)

# Local regexes matching regen-workbench live request validators
_IDENTIFIER_RE = re.compile(r"^[A-Za-z0-9_.:-]{1,128}$")
_REPO_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$")
_GENE_SYMBOL_RE = re.compile(r"^[A-Z0-9][A-Z0-9._-]{0,31}$")
_PROTEIN_AA_RE = re.compile(r"^[ACDEFGHIKLMNPQRSTVWYX]{2,4096}$")
_WINDOWS_DRIVE_RE = re.compile(r"(?<![A-Za-z0-9])[A-Za-z]:[\\/]")
_FORBIDDEN_HOST_PREFIXES = (
    "/" + "workspace" + "/",
    "/" + "home" + "/",
    "/" + "Users" + "/",
)
_FORBIDDEN_EXACT_PATHS = frozenset({
    "/" + "workspace",
    "/" + "home",
    "/" + "Users",
})
_REQUIRED_CELL_CONTEXT_KEYS = frozenset({
    "species",
    "tissue",
    "cell_type",
    "donor_or_line_id",
})
_ALLOWED_PERTURBATION_TYPES = frozenset({
    "small_molecule",
    "crispr_ko",
    "crispr_a",
    "cytokine",
    "clinical_treatment",
})
_TAHOE_VARIANTS = frozenset({"Tx1-70M", "Tx1-1B", "Tx1-3B"})
_OMTX_HUB_MODELS = frozenset({
    "lula-2",
    "lula-1",
    "openfold3",
    "boltz2",
    "cellgemma-watch",
})


class VirtualCellFixtureError(ValueError):
    """Raised when fixture input pin checks, schema validation, or emission fail."""


def _rel_posix(path: Path, repo_root: Path = REPO_ROOT) -> str:
    try:
        return path.resolve().relative_to(repo_root.resolve()).as_posix()
    except ValueError:
        return path.name


def _compact_canonical_bytes(obj: Any) -> bytes:
    """Return compact canonical UTF-8 JSON bytes matching regen-workbench validators."""
    return json.dumps(
        obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False
    ).encode("utf-8")


def _pin_regular_file(
    path: Path,
    label: str,
    *,
    expected_sha256: str | None = None,
    expected_bytes: int | None = None,
    repo_root: Path = REPO_ROOT,
) -> tuple[dict[str, Any], bytes]:
    if path.is_symlink():
        raise VirtualCellFixtureError(f"{label} must be a regular file, not a symlink: {path}")
    if not path.is_file():
        raise VirtualCellFixtureError(f"{label} does not exist: {path}")
    raw = path.read_bytes()
    actual_sha = sha256_bytes(raw)
    if expected_bytes is not None and len(raw) != expected_bytes:
        raise VirtualCellFixtureError(
            f"{label} byte-length mismatch: observed {len(raw)}, expected {expected_bytes}"
        )
    if expected_sha256 is not None:
        if not isinstance(expected_sha256, str) or not SHA256_RE.match(expected_sha256):
            raise VirtualCellFixtureError(f"{label} expected SHA-256 must be 64 lowercase hex")
        if actual_sha != expected_sha256:
            raise VirtualCellFixtureError(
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


def _contains_host_path(text: str) -> bool:
    stripped = text.strip()
    if stripped in _FORBIDDEN_EXACT_PATHS:
        return True
    if any(prefix in text for prefix in _FORBIDDEN_HOST_PREFIXES):
        return True
    if any(stripped.endswith(bare) for bare in _FORBIDDEN_EXACT_PATHS):
        return True
    return bool(_WINDOWS_DRIVE_RE.search(text))


def _check_string(value: Any, label: str, *, max_len: int = 256) -> str:
    if not isinstance(value, str) or not value.strip():
        raise VirtualCellFixtureError(f"{label} must be a non-empty string")
    stripped = value.strip()
    if len(stripped) > max_len:
        raise VirtualCellFixtureError(f"{label} exceeds {max_len} characters ({len(stripped)})")
    if any(ord(ch) < 32 or ord(ch) == 127 for ch in stripped):
        raise VirtualCellFixtureError(f"{label} must not contain control characters")
    if _contains_host_path(stripped):
        raise VirtualCellFixtureError(f"{label} must not contain host filesystem paths")
    return stripped


def _check_identifier(value: Any, label: str, *, max_len: int = 128) -> str:
    cleaned = _check_string(value, label, max_len=max_len)
    if not _IDENTIFIER_RE.fullmatch(cleaned):
        raise VirtualCellFixtureError(f"{label} must be a short ASCII identifier: {cleaned!r}")
    return cleaned


def _check_object(
    value: Any,
    label: str,
    required: frozenset[str],
    optional: frozenset[str] = frozenset(),
) -> dict[str, Any]:
    if not isinstance(value, dict) or not all(isinstance(k, str) for k in value):
        raise VirtualCellFixtureError(f"{label} must be a JSON object")
    missing = sorted(required - set(value))
    if missing:
        raise VirtualCellFixtureError(f"{label} missing required fields: {', '.join(missing)}")
    extra = sorted(set(value) - (required | optional))
    if extra:
        raise VirtualCellFixtureError(f"{label} contains unsupported fields: {', '.join(extra)}")
    return value


def _check_string_list(
    value: Any,
    label: str,
    *,
    min_len: int = 1,
    max_len: int = 256,
    max_item_len: int = 256,
) -> list[str]:
    if not isinstance(value, list) or not min_len <= len(value) <= max_len:
        raise VirtualCellFixtureError(
            f"{label} must contain {min_len}..{max_len} unique entries"
        )
    seen: set[str] = set()
    out: list[str] = []
    for idx, entry in enumerate(value):
        item = _check_string(entry, f"{label}[{idx}]", max_len=max_item_len)
        if item in seen:
            raise VirtualCellFixtureError(f"{label} contains duplicate entry {item!r}")
        seen.add(item)
        out.append(item)
    return out


def _check_gene_list(value: Any, label: str) -> list[str]:
    if not isinstance(value, list) or not 1 <= len(value) <= 20_000:
        raise VirtualCellFixtureError(f"{label} must contain 1..20000 unique gene symbols")
    seen: set[str] = set()
    out: list[str] = []
    for idx, gene in enumerate(value):
        if (
            not isinstance(gene, str)
            or not _GENE_SYMBOL_RE.fullmatch(gene)
            or not any("A" <= ch <= "Z" for ch in gene)
        ):
            raise VirtualCellFixtureError(
                f"{label}[{idx}] must be an uppercase human gene symbol (got {gene!r})"
            )
        if gene in seen:
            raise VirtualCellFixtureError(f"{label} contains duplicate symbol {gene!r}")
        seen.add(gene)
        out.append(gene)
    return out


def _check_smiles(value: Any, label: str) -> str:
    if not isinstance(value, str) or not 1 <= len(value) <= 4096:
        raise VirtualCellFixtureError(f"{label} must be a 1..4096 character SMILES string")
    if any(ord(ch) < 33 or ord(ch) > 126 for ch in value):
        raise VirtualCellFixtureError(
            f"{label} must contain printable non-whitespace ASCII characters"
        )
    if _contains_host_path(value):
        raise VirtualCellFixtureError(f"{label} must not contain host filesystem paths")
    return value


def _check_cell_context(value: Any) -> dict[str, str]:
    ctx = _check_object(value, "cell_context", _REQUIRED_CELL_CONTEXT_KEYS)
    return {
        k: _check_string(ctx[k], f"cell_context.{k}", max_len=256)
        for k in sorted(_REQUIRED_CELL_CONTEXT_KEYS)
    }


def validate_fixture_payload(adapter_id: str, request: Any) -> bytes:
    """Offline schema validator mirroring regen-workbench's 6 live request schemas.

    Returns compact canonical UTF-8 JSON bytes matching ``regen vc validate`` /
    ``regen cellgemma validate`` / ``regen omtx validate``.
    """
    if adapter_id == "cellgemma":
        top = _check_object(
            request,
            "request",
            frozenset({
                "schema_version",
                "request_id",
                "model",
                "perturbation_type",
                "perturbation_label",
                "cell_context",
                "genes",
                "decoder_dataset",
                "negative_control_panel",
                "target_repo",
            }),
            frozenset({"dose_or_condition", "notes"}),
        )
        if top["schema_version"] != "cellgemma-perturbation-request/1":
            raise VirtualCellFixtureError("schema_version must be 'cellgemma-perturbation-request/1'")
        if top["model"] != "google/cellgemma-e4b":
            raise VirtualCellFixtureError("model must be 'google/cellgemma-e4b'")
        if top["perturbation_type"] not in _ALLOWED_PERTURBATION_TYPES:
            raise VirtualCellFixtureError("unsupported perturbation_type")
        target_repo = _check_string(top["target_repo"], "target_repo", max_len=128)
        if not _REPO_RE.fullmatch(target_repo):
            raise VirtualCellFixtureError("invalid target_repo")
        canonical: dict[str, Any] = {
            "schema_version": "cellgemma-perturbation-request/1",
            "request_id": _check_identifier(top["request_id"], "request_id"),
            "model": "google/cellgemma-e4b",
            "perturbation_type": top["perturbation_type"],
            "perturbation_label": _check_string(top["perturbation_label"], "perturbation_label"),
            "cell_context": _check_cell_context(top["cell_context"]),
            "genes": _check_gene_list(top["genes"], "genes"),
            "decoder_dataset": _check_string(top["decoder_dataset"], "decoder_dataset"),
            "negative_control_panel": _check_string_list(
                top["negative_control_panel"],
                "negative_control_panel",
                min_len=1,
                max_len=64,
                max_item_len=512,
            ),
            "target_repo": target_repo,
        }
        if "dose_or_condition" in top:
            canonical["dose_or_condition"] = _check_string(
                top["dose_or_condition"], "dose_or_condition", max_len=256
            )
        if "notes" in top:
            canonical["notes"] = _check_string(top["notes"], "notes", max_len=2000)
        return _compact_canonical_bytes(canonical)

    if adapter_id == "arc-state-st":
        top = _check_object(
            request,
            "request",
            frozenset({
                "schema_version",
                "request_id",
                "model",
                "adata_reference",
                "embed_key",
                "num_hvgs",
                "batch_key",
                "perturbation_key",
                "control_label",
                "perturbations",
                "cell_context",
                "negative_control_panel",
                "target_repo",
            }),
            frozenset({"checkpoint", "notes"}),
        )
        if top["schema_version"] != "arc-state-st-request/1":
            raise VirtualCellFixtureError("schema_version must be 'arc-state-st-request/1'")
        if top["model"] != "arc-state-st":
            raise VirtualCellFixtureError("model must be 'arc-state-st'")
        num_hvgs = top["num_hvgs"]
        if type(num_hvgs) is not int or not 1 <= num_hvgs <= 20_000:
            raise VirtualCellFixtureError("num_hvgs must be int in 1..20000")
        canonical = {
            "schema_version": "arc-state-st-request/1",
            "request_id": _check_identifier(top["request_id"], "request_id"),
            "model": "arc-state-st",
            "adata_reference": _check_string(top["adata_reference"], "adata_reference"),
            "embed_key": _check_identifier(top["embed_key"], "embed_key", max_len=64),
            "num_hvgs": num_hvgs,
            "batch_key": _check_identifier(top["batch_key"], "batch_key", max_len=64),
            "perturbation_key": _check_identifier(
                top["perturbation_key"], "perturbation_key", max_len=64
            ),
            "control_label": _check_string(top["control_label"], "control_label", max_len=128),
            "perturbations": _check_string_list(
                top["perturbations"], "perturbations", min_len=1, max_len=256, max_item_len=128
            ),
            "cell_context": _check_cell_context(top["cell_context"]),
            "negative_control_panel": _check_string_list(
                top["negative_control_panel"],
                "negative_control_panel",
                min_len=1,
                max_len=64,
                max_item_len=512,
            ),
            "target_repo": _check_string(top["target_repo"], "target_repo", max_len=128),
        }
        if "checkpoint" in top:
            canonical["checkpoint"] = _check_string(top["checkpoint"], "checkpoint")
        if "notes" in top:
            canonical["notes"] = _check_string(top["notes"], "notes", max_len=2000)
        return _compact_canonical_bytes(canonical)

    if adapter_id == "arc-state-se":
        top = _check_object(
            request,
            "request",
            frozenset({
                "schema_version",
                "request_id",
                "model",
                "adata_reference",
                "checkpoint",
                "batch_covariates",
                "donor_column",
                "cell_context",
                "negative_control_panel",
                "target_repo",
            }),
            frozenset({"embed_dim", "notes"}),
        )
        if top["schema_version"] != "arc-state-se-request/1":
            raise VirtualCellFixtureError("schema_version must be 'arc-state-se-request/1'")
        if top["model"] != "arc-state-se":
            raise VirtualCellFixtureError("model must be 'arc-state-se'")
        canonical = {
            "schema_version": "arc-state-se-request/1",
            "request_id": _check_identifier(top["request_id"], "request_id"),
            "model": "arc-state-se",
            "adata_reference": _check_string(top["adata_reference"], "adata_reference"),
            "checkpoint": _check_string(top["checkpoint"], "checkpoint"),
            "batch_covariates": _check_string_list(
                top["batch_covariates"], "batch_covariates", min_len=1, max_len=32, max_item_len=64
            ),
            "donor_column": _check_identifier(top["donor_column"], "donor_column", max_len=64),
            "cell_context": _check_cell_context(top["cell_context"]),
            "negative_control_panel": _check_string_list(
                top["negative_control_panel"],
                "negative_control_panel",
                min_len=1,
                max_len=64,
                max_item_len=512,
            ),
            "target_repo": _check_string(top["target_repo"], "target_repo", max_len=128),
        }
        if "embed_dim" in top:
            embed_dim = top["embed_dim"]
            if type(embed_dim) is not int or not 16 <= embed_dim <= 8192:
                raise VirtualCellFixtureError("embed_dim must be int in 16..8192")
            canonical["embed_dim"] = embed_dim
        if "notes" in top:
            canonical["notes"] = _check_string(top["notes"], "notes", max_len=2000)
        return _compact_canonical_bytes(canonical)

    if adapter_id == "tahoe-x1":
        top = _check_object(
            request,
            "request",
            frozenset({
                "schema_version",
                "request_id",
                "model",
                "model_variant",
                "adata_reference",
                "return_gene_embeddings",
                "compounds",
                "cell_context",
                "negative_control_panel",
                "target_repo",
            }),
            frozenset({"genes", "notes"}),
        )
        if top["schema_version"] != "tahoe-x1-request/1":
            raise VirtualCellFixtureError("schema_version must be 'tahoe-x1-request/1'")
        if top["model"] != "tahoe-x1":
            raise VirtualCellFixtureError("model must be 'tahoe-x1'")
        if top["model_variant"] not in _TAHOE_VARIANTS:
            raise VirtualCellFixtureError("unsupported tahoe-x1 model_variant")
        if type(top["return_gene_embeddings"]) is not bool:
            raise VirtualCellFixtureError("return_gene_embeddings must be boolean")
        raw_compounds = top["compounds"]
        if not isinstance(raw_compounds, list) or not 1 <= len(raw_compounds) <= 128:
            raise VirtualCellFixtureError("compounds must be a list of 1..128 entries")
        seen_names: set[str] = set()
        canonical_compounds: list[dict[str, Any]] = []
        for idx, entry in enumerate(raw_compounds):
            c_obj = _check_object(
                entry,
                f"compounds[{idx}]",
                frozenset({"name", "smiles", "dose_uM"}),
                frozenset({"chembl_id", "role"}),
            )
            name = _check_string(c_obj["name"], f"compounds[{idx}].name", max_len=128)
            if name in seen_names:
                raise VirtualCellFixtureError(f"duplicate compound name {name!r}")
            seen_names.add(name)
            dose = c_obj["dose_uM"]
            if (
                isinstance(dose, bool)
                or not isinstance(dose, (int, float))
                or not math.isfinite(dose)
                or not 0.0 <= float(dose) <= 1e6
            ):
                raise VirtualCellFixtureError(f"compounds[{idx}].dose_uM out of bounds")
            item: dict[str, Any] = {
                "name": name,
                "smiles": _check_smiles(c_obj["smiles"], f"compounds[{idx}].smiles"),
                "dose_uM": float(dose),
            }
            if "chembl_id" in c_obj:
                item["chembl_id"] = _check_identifier(
                    c_obj["chembl_id"], f"compounds[{idx}].chembl_id", max_len=64
                )
            if "role" in c_obj:
                item["role"] = _check_string(c_obj["role"], f"compounds[{idx}].role", max_len=64)
            canonical_compounds.append(item)
        canonical = {
            "schema_version": "tahoe-x1-request/1",
            "request_id": _check_identifier(top["request_id"], "request_id"),
            "model": "tahoe-x1",
            "model_variant": top["model_variant"],
            "adata_reference": _check_string(top["adata_reference"], "adata_reference"),
            "return_gene_embeddings": top["return_gene_embeddings"],
            "compounds": canonical_compounds,
            "cell_context": _check_cell_context(top["cell_context"]),
            "negative_control_panel": _check_string_list(
                top["negative_control_panel"],
                "negative_control_panel",
                min_len=1,
                max_len=64,
                max_item_len=512,
            ),
            "target_repo": _check_string(top["target_repo"], "target_repo", max_len=128),
        }
        if "genes" in top:
            canonical["genes"] = _check_gene_list(top["genes"], "genes")
        if "notes" in top:
            canonical["notes"] = _check_string(top["notes"], "notes", max_len=2000)
        return _compact_canonical_bytes(canonical)

    if adapter_id == "luna":
        top = _check_object(
            request,
            "request",
            frozenset({
                "schema_version",
                "request_id",
                "model",
                "adata_reference",
                "dimensions",
                "diffusion_steps",
                "roi_cell_budget",
                "spatial_prior_reference",
                "tissue_compartments",
                "cell_context",
                "negative_control_panel",
                "target_repo",
            }),
            frozenset({"seed", "notes"}),
        )
        if top["schema_version"] != "luna-spatial-request/1":
            raise VirtualCellFixtureError("schema_version must be 'luna-spatial-request/1'")
        if top["model"] != "luna-epfl":
            raise VirtualCellFixtureError("model must be 'luna-epfl'")
        dims = top["dimensions"]
        if type(dims) is not int or dims not in (2, 3):
            raise VirtualCellFixtureError("dimensions must be 2 or 3")
        steps = top["diffusion_steps"]
        if type(steps) is not int or not 10 <= steps <= 2000:
            raise VirtualCellFixtureError("diffusion_steps must be int in 10..2000")
        budget = top["roi_cell_budget"]
        if type(budget) is not int or not 10 <= budget <= 50_000:
            raise VirtualCellFixtureError("roi_cell_budget must be int in 10..50000")
        canonical = {
            "schema_version": "luna-spatial-request/1",
            "request_id": _check_identifier(top["request_id"], "request_id"),
            "model": "luna-epfl",
            "adata_reference": _check_string(top["adata_reference"], "adata_reference"),
            "dimensions": dims,
            "diffusion_steps": steps,
            "roi_cell_budget": budget,
            "spatial_prior_reference": _check_string(
                top["spatial_prior_reference"], "spatial_prior_reference"
            ),
            "tissue_compartments": _check_string_list(
                top["tissue_compartments"],
                "tissue_compartments",
                min_len=1,
                max_len=64,
                max_item_len=128,
            ),
            "cell_context": _check_cell_context(top["cell_context"]),
            "negative_control_panel": _check_string_list(
                top["negative_control_panel"],
                "negative_control_panel",
                min_len=1,
                max_len=64,
                max_item_len=512,
            ),
            "target_repo": _check_string(top["target_repo"], "target_repo", max_len=128),
        }
        if "seed" in top:
            seed = top["seed"]
            if type(seed) is not int or not 0 <= seed <= 2_147_483_647:
                raise VirtualCellFixtureError("seed must be int in 0..2147483647")
            canonical["seed"] = seed
        if "notes" in top:
            canonical["notes"] = _check_string(top["notes"], "notes", max_len=2000)
        return _compact_canonical_bytes(canonical)

    if adapter_id == "omtx":
        top = _check_object(
            request,
            "request",
            frozenset({
                "schema_version",
                "request_id",
                "model",
                "hub_model",
                "target_name",
                "protein_sequence",
                "candidate_ligands",
                "negative_control_panel",
                "poll_timeout_seconds",
                "target_repo",
            }),
            frozenset({"target_chembl_id", "notes"}),
        )
        if top["schema_version"] != "omtx-screen-request/1":
            raise VirtualCellFixtureError("schema_version must be 'omtx-screen-request/1'")
        if top["model"] != "omtx-hosted-bio":
            raise VirtualCellFixtureError("model must be 'omtx-hosted-bio'")
        if top["hub_model"] not in _OMTX_HUB_MODELS:
            raise VirtualCellFixtureError("unsupported omtx hub_model")
        seq = top["protein_sequence"]
        if not isinstance(seq, str) or not _PROTEIN_AA_RE.fullmatch(seq):
            raise VirtualCellFixtureError("invalid protein_sequence")
        poll_s = top["poll_timeout_seconds"]
        if type(poll_s) is not int or not 1 <= poll_s <= 600:
            raise VirtualCellFixtureError("poll_timeout_seconds must be int in 1..600")
        raw_ligands = top["candidate_ligands"]
        if not isinstance(raw_ligands, list) or not 1 <= len(raw_ligands) <= 64:
            raise VirtualCellFixtureError("candidate_ligands must contain 1..64 entries")
        seen_ids: set[str] = set()
        canonical_ligands: list[dict[str, Any]] = []
        for idx, entry in enumerate(raw_ligands):
            lig = _check_object(
                entry,
                f"candidate_ligands[{idx}]",
                frozenset({"id", "smiles"}),
                frozenset({"name", "chembl_id", "role"}),
            )
            lig_id = _check_identifier(lig["id"], f"candidate_ligands[{idx}].id", max_len=64)
            if lig_id in seen_ids:
                raise VirtualCellFixtureError(f"duplicate ligand id {lig_id!r}")
            seen_ids.add(lig_id)
            item = {
                "id": lig_id,
                "smiles": _check_smiles(lig["smiles"], f"candidate_ligands[{idx}].smiles"),
            }
            if "name" in lig:
                item["name"] = _check_string(lig["name"], f"candidate_ligands[{idx}].name", max_len=128)
            if "chembl_id" in lig:
                item["chembl_id"] = _check_identifier(
                    lig["chembl_id"], f"candidate_ligands[{idx}].chembl_id", max_len=64
                )
            if "role" in lig:
                item["role"] = _check_string(lig["role"], f"candidate_ligands[{idx}].role", max_len=64)
            canonical_ligands.append(item)
        canonical = {
            "schema_version": "omtx-screen-request/1",
            "request_id": _check_identifier(top["request_id"], "request_id"),
            "model": "omtx-hosted-bio",
            "hub_model": top["hub_model"],
            "target_name": _check_string(top["target_name"], "target_name", max_len=128),
            "protein_sequence": seq,
            "candidate_ligands": canonical_ligands,
            "negative_control_panel": _check_string_list(
                top["negative_control_panel"],
                "negative_control_panel",
                min_len=1,
                max_len=64,
                max_item_len=512,
            ),
            "poll_timeout_seconds": poll_s,
            "target_repo": _check_string(top["target_repo"], "target_repo", max_len=128),
        }
        if "target_chembl_id" in top:
            canonical["target_chembl_id"] = _check_identifier(
                top["target_chembl_id"], "target_chembl_id", max_len=64
            )
        if "notes" in top:
            canonical["notes"] = _check_string(top["notes"], "notes", max_len=2000)
        return _compact_canonical_bytes(canonical)

    raise VirtualCellFixtureError(f"unknown adapter_id: {adapter_id!r}")


def _parse_fasta_sequence(raw_fasta: bytes) -> str:
    lines = [
        line.strip()
        for line in raw_fasta.decode("utf-8").splitlines()
        if line.strip() and not line.startswith(">")
    ]
    seq = "".join(lines)
    if not _PROTEIN_AA_RE.fullmatch(seq):
        raise VirtualCellFixtureError("Pinned TYR FASTA did not yield a valid protein sequence")
    return seq


def _read_archived_smiles(
    kt939_csv_raw: bytes,
    ampyrone_json: dict[str, Any],
    methotrexate_json: dict[str, Any],
    workbench_csv_raw: bytes,
) -> dict[str, str]:
    smiles: dict[str, str] = {}
    reader = csv.DictReader(io.StringIO(kt939_csv_raw.decode("utf-8")))
    for row in reader:
        compound = (row.get("compound") or "").strip()
        smi = (row.get("canonical_smiles") or "").strip()
        if compound and smi:
            smiles[compound] = smi

    wb_reader = csv.DictReader(io.StringIO(workbench_csv_raw.decode("utf-8")))
    for row in wb_reader:
        cid = (row.get("id") or "").strip()
        smi = (row.get("smiles") or "").strip()
        if cid and smi:
            smiles[cid] = smi

    try:
        smiles["Ampyrone"] = ampyrone_json["PropertyTable"]["Properties"][0]["SMILES"]
        smiles["Methotrexate"] = methotrexate_json["PropertyTable"]["Properties"][0]["SMILES"]
    except (KeyError, IndexError, TypeError) as exc:
        raise VirtualCellFixtureError(f"Malformed archived PubChem JSON: {exc}") from exc

    for key in ("KT-939", "Thiamidol", "Ampyrone", "kojic_acid", "Methotrexate"):
        if key not in smiles or not smiles[key]:
            raise VirtualCellFixtureError(f"Missing archived SMILES for {key!r}")
    return smiles


def _verify_atlas_summary(atlas: Any) -> dict[str, Any]:
    if not isinstance(atlas, dict):
        raise VirtualCellFixtureError("GSE199013 atlas summary must be a JSON object")
    if atlas.get("source_accession") != "GSE199013":
        raise VirtualCellFixtureError(
            f"Expected GSE199013 source_accession, got {atlas.get('source_accession')!r}"
        )
    if atlas.get("n_primary_nuclei_analyzed") != 57422:
        raise VirtualCellFixtureError(
            f"Expected 57422 primary nuclei in GSE199013 summary, got {atlas.get('n_primary_nuclei_analyzed')!r}"
        )
    counts = atlas.get("cell_type_counts")
    if not isinstance(counts, dict):
        raise VirtualCellFixtureError("GSE199013 summary missing cell_type_counts")
    for cell_type, expected_count in (
        ("Uveal_Melanocyte", 17811),
        ("Iris_PPE", 15583),
        ("Iris_Fibro", 11909),
        ("Iris_APE", 9417),
        ("Iris_Sphincter", 1286),
    ):
        if counts.get(cell_type) != expected_count:
            raise VirtualCellFixtureError(
                f"GSE199013 cell_type_counts[{cell_type!r}] mismatch: "
                f"observed {counts.get(cell_type)!r}, expected {expected_count}"
            )
    donors = atlas.get("source_donor_label_counts")
    if not isinstance(donors, dict) or len(donors) != 6:
        raise VirtualCellFixtureError("GSE199013 summary must list exactly 6 overlapping donor labels")
    independence = str(atlas.get("independence", ""))
    if "not independent" not in independence.lower():
        raise VirtualCellFixtureError("GSE199013 summary missing donor-overlap independence caveat")
    fixed_panel = atlas.get("fixed_panel")
    if not isinstance(fixed_panel, list):
        raise VirtualCellFixtureError("GSE199013 summary missing fixed_panel")
    resolved_genes = {
        entry["gene"]
        for entry in fixed_panel
        if isinstance(entry, dict) and entry.get("status") == "resolved"
    }
    missing_genes = [g for g in FIXED_ATLAS_PANEL_GENES if g not in resolved_genes]
    if missing_genes:
        raise VirtualCellFixtureError(
            f"GSE199013 fixed_panel missing expected resolved genes: {', '.join(missing_genes)}"
        )
    return atlas


def build_virtual_cell_fixtures(
    *,
    scenario_path: Path = DEFAULT_SCENARIO_V7_PATH,
    expected_scenario_sha256: str | None = PINNED_SCENARIO_V7_SHA256,
    repo_root: Path = REPO_ROOT,
    atlas_summary_path: Path = DEFAULT_ATLAS_SUMMARY_PATH,
    expected_atlas_sha256: str | None = PINNED_ATLAS_SUMMARY_SHA256,
    tyr_fasta_path: Path = DEFAULT_TYR_FASTA_PATH,
    structure_assessment_path: Path = DEFAULT_STRUCTURE_ASSESSMENT_PATH,
    kt939_structures_path: Path = DEFAULT_KT939_STRUCTURES_PATH,
    thiamidol_pubchem_path: Path = DEFAULT_THIAMIDOL_PUBCHEM_PATH,
    ampyrone_pubchem_path: Path = DEFAULT_AMPYRONE_PUBCHEM_PATH,
    methotrexate_pubchem_path: Path = DEFAULT_METHOTREXATE_PUBCHEM_PATH,
    workbench_compounds_path: Path = DEFAULT_WORKBENCH_COMPOUNDS_PATH,
    gate_criteria_path: Path = DEFAULT_GATE_CRITERIA_PATH,
    iris_cell_sourcing_path: Path = DEFAULT_IRIS_CELL_SOURCING_PATH,
) -> tuple[dict[str, dict[str, Any]], dict[str, Any]]:
    """Build and locally validate all 6 iris dry-run fixtures plus manifest.json."""
    try:
        scenario, scenario_sha = load_scenario(scenario_path)
    except (ContractError, OSError) as exc:
        raise VirtualCellFixtureError(f"Failed to load settlement-007 scenario: {exc}") from exc

    if expected_scenario_sha256 is not None and scenario_sha != expected_scenario_sha256:
        raise VirtualCellFixtureError(
            f"Scenario v7 SHA-256 mismatch: observed {scenario_sha}, expected {expected_scenario_sha256}"
        )
    if scenario.get("scenario_id") != SCENARIO_ID:
        raise VirtualCellFixtureError(
            f"Expected scenario_id {SCENARIO_ID!r}, got {scenario.get('scenario_id')!r}"
        )

    atlas_pin, _ = _pin_regular_file(
        atlas_summary_path,
        "GSE199013 iris atlas summary.json",
        expected_sha256=expected_atlas_sha256,
        expected_bytes=(
            PINNED_ATLAS_SUMMARY_BYTES if expected_atlas_sha256 == PINNED_ATLAS_SUMMARY_SHA256 else None
        ),
        repo_root=repo_root,
    )
    tyr_fasta_pin, tyr_fasta_raw = _pin_regular_file(
        tyr_fasta_path,
        "UniProt P14679 TYR FASTA",
        expected_sha256=PINNED_TYR_FASTA_SHA256,
        expected_bytes=PINNED_TYR_FASTA_BYTES,
        repo_root=repo_root,
    )
    struct_pin, _ = _pin_regular_file(
        structure_assessment_path,
        "TYR target structure_assessment.json",
        expected_sha256=PINNED_STRUCTURE_ASSESSMENT_SHA256,
        expected_bytes=PINNED_STRUCTURE_ASSESSMENT_BYTES,
        repo_root=repo_root,
    )
    kt939_pin, kt939_csv_raw = _pin_regular_file(
        kt939_structures_path,
        "KT-939/Thiamidol structures.csv",
        expected_sha256=PINNED_KT939_STRUCTURES_SHA256,
        expected_bytes=PINNED_KT939_STRUCTURES_BYTES,
        repo_root=repo_root,
    )
    thiamidol_pin, _ = _pin_regular_file(
        thiamidol_pubchem_path,
        "Thiamidol PubChem snapshot",
        expected_sha256=PINNED_THIAMIDOL_PUBCHEM_SHA256,
        expected_bytes=PINNED_THIAMIDOL_PUBCHEM_BYTES,
        repo_root=repo_root,
    )
    ampyrone_pin, _ = _pin_regular_file(
        ampyrone_pubchem_path,
        "Ampyrone PubChem snapshot",
        expected_sha256=PINNED_AMPYRONE_PUBCHEM_SHA256,
        expected_bytes=PINNED_AMPYRONE_PUBCHEM_BYTES,
        repo_root=repo_root,
    )
    mtx_pin, _ = _pin_regular_file(
        methotrexate_pubchem_path,
        "Methotrexate PubChem snapshot",
        expected_sha256=PINNED_METHOTREXATE_PUBCHEM_SHA256,
        expected_bytes=PINNED_METHOTREXATE_PUBCHEM_BYTES,
        repo_root=repo_root,
    )
    wb_pin, wb_csv_raw = _pin_regular_file(
        workbench_compounds_path,
        "Workbench comparison compounds.csv",
        expected_sha256=PINNED_WORKBENCH_COMPOUNDS_SHA256,
        expected_bytes=PINNED_WORKBENCH_COMPOUNDS_BYTES,
        repo_root=repo_root,
    )
    gate_crit_pin, _ = _pin_regular_file(
        gate_criteria_path,
        "Phase-1 gate_criteria.json",
        expected_sha256=PINNED_GATE_CRITERIA_SHA256,
        expected_bytes=PINNED_GATE_CRITERIA_BYTES,
        repo_root=repo_root,
    )
    sourcing_pin, sourcing_raw = _pin_regular_file(
        iris_cell_sourcing_path,
        "Iris-cell sourcing note",
        expected_sha256=PINNED_IRIS_CELL_SOURCING_SHA256,
        expected_bytes=PINNED_IRIS_CELL_SOURCING_BYTES,
        repo_root=repo_root,
    )

    if "no commercial source of human iris stromal melanocytes" not in sourcing_raw.decode("utf-8").lower():
        raise VirtualCellFixtureError(
            "Iris-cell sourcing note no longer confirms zero commercial anterior-stromal melanocyte lines"
        )

    try:
        atlas_raw_obj, _ = load_strict_json(atlas_summary_path)
        struct_obj, _ = load_strict_json(structure_assessment_path)
        ampyrone_obj, _ = load_strict_json(ampyrone_pubchem_path)
        mtx_obj, _ = load_strict_json(methotrexate_pubchem_path)
        criteria_obj, _ = load_strict_json(gate_criteria_path)
    except (ContractError, OSError) as exc:
        raise VirtualCellFixtureError(f"Failed to parse pinned JSON input: {exc}") from exc

    atlas = _verify_atlas_summary(atlas_raw_obj)
    if not isinstance(struct_obj, dict) or struct_obj.get("docking_performed") is not False:
        raise VirtualCellFixtureError("structure_assessment.json must keep docking_performed=false")
    if struct_obj.get("pdb") != "7RK7":
        raise VirtualCellFixtureError("structure_assessment.json expected pdb='7RK7' rejection record")
    gate2 = criteria_obj.get("gates", {}).get("gate_2_free_compound_validation", {})
    if gate2.get("required_compounds") != ["KT-939", "Thiamidol", "Ampyrone"]:
        raise VirtualCellFixtureError(
            "gate_criteria.json gate_2_free_compound_validation.required_compounds mismatch"
        )

    tyr_sequence = _parse_fasta_sequence(tyr_fasta_raw)
    if len(tyr_sequence) != 529:
        raise VirtualCellFixtureError(
            f"Expected 529-aa human TYR sequence in P14679 FASTA, got {len(tyr_sequence)}"
        )
    smiles_map = _read_archived_smiles(kt939_csv_raw, ampyrone_obj, mtx_obj, wb_csv_raw)
    gene_panel = list(ANCHORED_GENE_PANEL)

    # ---- 6 strictly in_silico_or_synthetic_only dry-run fixtures ----

    cellgemma_fixture: dict[str, Any] = {
        "schema_version": "cellgemma-perturbation-request/1",
        "request_id": "cellgemma-iris-stromal-melanocyte-v1",
        "model": "google/cellgemma-e4b",
        "perturbation_type": "small_molecule",
        "perturbation_label": "KT-939_vs_Thiamidol_vs_Ampyrone_vs_TPC2-A1-P_iris_melanocyte_triage_panel",
        "dose_or_condition": (
            "Predeclared Phase-1 ladders: KT-939 0.036-3.6 uM, Thiamidol 0.13-13 uM, "
            "Ampyrone 0.67 mM EC50 bracket, TPC2-A1-P 1.05-105 uM exploratory vs DMSO vehicle"
        ),
        "cell_context": {
            "species": "Homo sapiens",
            "tissue": "adult_human_iris_anterior_stroma_vs_posterior_IPE",
            "cell_type": "Uveal_Melanocyte_vs_Iris_PPE_Iris_APE_Iris_Fibro",
            "donor_or_line_id": "GSE199013-57422-nuclei-6-overlapping-donor-labels-not-independent",
        },
        "genes": gene_panel,
        "decoder_dataset": "GSE199013_CZI_9a281de7_57422_adult_iris_nuclei_decoder_placeholder",
        "negative_control_panel": [
            "GSE199013_posterior_IPE_Iris_PPE_15583_and_Iris_APE_9417_non_stromal_specificity_control",
            "GSE199013_Iris_Fibro_11909_stromal_paracrine_PTGFR_non_melanocyte_control",
            "GSE199013_Iris_Sphincter_1286_pupil_muscle_DCT_MITF_off_target_control",
            "DMSO_vehicle_unperturbed_melanocyte_baseline_no_cross_donor_or_cross_scenario_pooling",
            "overlapping_donor_label_leakage_guard_6_GSE199013_labels_are_not_6_independent_donors",
        ],
        "target_repo": REPO_NAME,
        "notes": (
            "Offline in_silico_or_synthetic_only dry-run fixture anchored to GSE199013 "
            "(analysis/iris-atlas-run-2026-10-17/summary.json; 57,422 nuclei: Uveal_Melanocyte 17,811 "
            "vs Iris_PPE 15,583, Iris_APE 9,417, Iris_Fibro 11,909; 6 overlapping donor labels are "
            "NOT independent biological replicates) across the 18-gene iris pigment/selectivity panel "
            "and Phase-1 compounds KT-939, Thiamidol, Ampyrone, TPC2-A1-P. No commercial human "
            "anterior iris stromal melanocyte line exists. G0..G7 not_met; owner_thresholds_confirmed=false; "
            "committed_spend_usd=0; quotes_sent=0; human_intervention_authorized=false; "
            "confirmatory_claim_allowed=false; old_fraction_isotope_tracking_substituted=false; "
            "zero aging-hallmark or longevity claims."
        ),
    }

    arc_state_st_fixture: dict[str, Any] = {
        "schema_version": "arc-state-st-request/1",
        "request_id": "arc-state-st-iris-selectivity-v1",
        "model": "arc-state-st",
        "checkpoint": "arcinstitute/ST-Tahoe",
        "adata_reference": "GSE199013_CZI_9a281de7_57422_adult_iris_nuclei_hvg_placeholder.h5ad",
        "embed_key": "X_hvg",
        "num_hvgs": 2000,
        "batch_key": "source_donor_label",
        "perturbation_key": "candidate_compound_arm",
        "control_label": "DMSO_vehicle_unperturbed_ctrl",
        "perturbations": [
            "KT-939_TYR_production_down_0.036_to_3.6uM",
            "Thiamidol_TYR_production_down_0.13_to_13uM",
            "Ampyrone_TYR_production_up_0.67mM_bracket",
            "TPC2-A1-P_TPCN2_melanosomal_pH_1.05_to_105uM_exploratory",
            "DMSO_vehicle_unperturbed_ctrl",
        ],
        "cell_context": {
            "species": "Homo sapiens",
            "tissue": "adult_human_iris_anterior_stroma_vs_posterior_IPE",
            "cell_type": "Uveal_Melanocyte_vs_Iris_PPE_Iris_APE_Iris_Fibro",
            "donor_or_line_id": "GSE199013-57422-nuclei-6-overlapping-donor-labels-not-independent",
        },
        "negative_control_panel": [
            "DMSO_vehicle_unperturbed_ctrl_baseline_per_iris_compartment",
            "posterior_IPE_Iris_PPE_76.4pct_TYR_87.4pct_OCA2_and_Iris_APE_shared_machinery_counter_screen",
            "Iris_Fibro_PTGFR_paracrine_vs_Uveal_Melanocyte_EDNRB_selectivity_control",
            "linear_PCA_and_HVG_mean_shift_baseline_respecting_overlapping_GSE199013_donor_labels",
            "mandatory_wet_lab_LC_MS_MS_free_compound_and_old_fraction_isotope_tracking_non_substitution_guard",
        ],
        "target_repo": REPO_NAME,
        "notes": (
            "Offline in_silico_or_synthetic_only Arc State ST (state tx) selectivity dry-run fixture "
            "comparing anterior-stromal Uveal_Melanocyte (17,811 nuclei) against posterior Iris_PPE "
            "(15,583), Iris_APE (9,417), and Iris_Fibro (11,909) from GSE199013 (57,422 nuclei; 6 "
            "overlapping donor labels caveat) across the 18-gene pigment/lineage panel (TYR, OCA2, "
            "SLC45A2, TPCN2, OPTN, RCHY1, TBK1, MLANA, PMEL, MITF, PTK2, ITCH, TYRP1, DCT, HERC2, "
            "SLC24A5, PTGFR, EDNRB) and KT-939, Thiamidol, Ampyrone, TPC2-A1-P. Arc Non-Commercial "
            "License review required before weights/endpoints. Cannot estimate washout half-times or "
            "old_fraction melanin turnover. G0..G7 not_met; human_intervention_authorized=false; "
            "confirmatory_claim_allowed=false; committed_spend_usd=0; quotes_sent=0."
        ),
    }

    arc_state_se_fixture: dict[str, Any] = {
        "schema_version": "arc-state-se-request/1",
        "request_id": "arc-state-se-gse199013-donors-v1",
        "model": "arc-state-se",
        "adata_reference": "GSE199013_CZI_9a281de7_57422_adult_iris_nuclei_raw_counts_placeholder.h5ad",
        "checkpoint": "arcinstitute/SE-600M",
        "embed_dim": 1024,
        "batch_covariates": [
            "source_donor_label",
            "pooled_vs_single_donor_flag",
            "author_cell_type",
            "development_stage_adult_donor",
            "suspension_type_nucleus",
        ],
        "donor_column": "source_donor_label",
        "cell_context": {
            "species": "Homo sapiens",
            "tissue": "adult_human_iris_57422_nuclei_GSE199013",
            "cell_type": "Uveal_Melanocyte_Iris_PPE_Iris_APE_Iris_Fibro_and_5_minor_types",
            "donor_or_line_id": "GSE199013-4-donors-across-6-overlapping-labels-Hu0216-Hu0218-Hu0220-Hu0235",
        },
        "negative_control_panel": [
            "pooled_label_overlap_guard_Hu0220_Hu0235_and_Hu0216_Hu0218_not_independent_biological_replicates",
            "linear_PCA_and_HVG_donor_grouped_baseline_on_18_gene_iris_pigment_selectivity_panel",
            "non_pooling_per_compartment_denominator_audit_Uveal_Melanocyte_vs_Iris_PPE_Iris_APE_Iris_Fibro",
            "raw_count_detection_only_is_not_protein_activity_pigment_turnover_or_drug_response_guard",
        ],
        "target_repo": REPO_NAME,
        "notes": (
            "Offline in_silico_or_synthetic_only Arc State SE (state emb / SE-600M) dry-run donor and "
            "compartment manifold audit anchored to GSE199013 (57,422 adult iris nuclei; 6 overlapping "
            "donor labels: sanes2022_Hu0235=14672, pooled[Hu0220,Hu0235]=13664, pooled[Hu0216,Hu0218]=11917, "
            "sanes2022_Hu0216=7898, sanes2022_Hu0220=6821, sanes2022_Hu0218=2450 — must NEVER be treated "
            "as 6 independent donors) evaluating anterior Uveal_Melanocyte vs posterior Iris_PPE/Iris_APE "
            "and Iris_Fibro separation over TYR/OCA2/SLC45A2/TPCN2/OPTN/RCHY1/TBK1/MLANA/PMEL/MITF/PTK2/"
            "ITCH/TYRP1/DCT/HERC2/SLC24A5/PTGFR/EDNRB. Arc Non-Commercial License review required. "
            "G0..G7 not_met; human_intervention_authorized=false; confirmatory_claim_allowed=false; "
            "old_fraction_isotope_tracking_substituted=false; committed_spend_usd=0; quotes_sent=0."
        ),
    }

    tahoe_x1_fixture: dict[str, Any] = {
        "schema_version": "tahoe-x1-request/1",
        "request_id": "tahoe-x1-iris-compounds-v1",
        "model": "tahoe-x1",
        "model_variant": "Tx1-1B",
        "adata_reference": "GSE199013_Uveal_Melanocyte_and_MNT1_primary_melanocyte_triage_placeholder.h5ad",
        "return_gene_embeddings": True,
        "compounds": [
            {
                "name": "KT-939",
                "smiles": smiles_map["KT-939"],
                "dose_uM": 0.36,
                "role": "TYR_prod_down_primary_pair_transcribed_smiles",
            },
            {
                "name": "Thiamidol",
                "smiles": smiles_map["Thiamidol"],
                "dose_uM": 1.3,
                "role": "TYR_prod_down_primary_pair_CID71543007",
            },
            {
                "name": "Ampyrone",
                "smiles": smiles_map["Ampyrone"],
                "dose_uM": 670.0,
                "role": "TYR_prod_up_probe_CID2151_Gate3_solubility_gated",
            },
            {
                "name": "TPC2-A1-P",
                "smiles": TPC2_A1_P_DRY_RUN_PLACEHOLDER_SMILES,
                "dose_uM": 10.5,
                "role": "TPCN2_agonist_dry_run_placeholder_smiles",
            },
            {
                "name": "DMSO_vehicle_control",
                "smiles": DMSO_VEHICLE_SMILES,
                "dose_uM": 0.0,
                "role": "vehicle_negative_control",
            },
        ],
        "genes": gene_panel,
        "cell_context": {
            "species": "Homo sapiens",
            "tissue": "adult_human_iris_anterior_stroma_and_melanocyte_triage",
            "cell_type": "Uveal_Melanocyte_vs_Iris_PPE_Iris_APE_Iris_Fibro",
            "donor_or_line_id": "GSE199013-57422-nuclei-6-overlapping-donor-labels-and-MNT1-primary-bridge",
        },
        "negative_control_panel": [
            "Tahoe100M_cancer_cell_line_domain_shift_audit_cannot_substitute_for_native_iris_melanocytes",
            "DMSO_vehicle_control_and_general_cytotoxicity_vs_selective_melanogenesis_modulation_check",
            "Ampyrone_catechol_quinone_optical_interference_and_Gate3_solubility_window_guard",
            "TPC2-A1-P_upper_105uM_exploratory_solubility_cytotoxicity_and_TPC2_KO_specificity_guard",
            "mandatory_LC_MS_MS_free_compound_and_old_fraction_isotope_tracking_non_substitution_guard",
        ],
        "target_repo": REPO_NAME,
        "notes": (
            "Offline in_silico_or_synthetic_only Tahoe-x1 dry-run compound perturbation fixture for "
            "Phase-1 candidates KT-939 (0.36 uM 6-day MNT-1 IC50; SMILES transcribed from Hou et al. "
            "2025 Methods 2.1 in analysis/kt939-comparison-run-2026-10-22/structures.csv), Thiamidol "
            "(1.3 uM; PubChem CID 71543007), Ampyrone (670 uM = 0.67 mM TYR EC50; PubChem CID 2151), "
            "and TPC2-A1-P (10.5 uM Gerndt et al. 2020 Ca2+ EC50; NOT archived in compounds.csv so "
            "carries an explicit dry-run placeholder SMILES that MUST be resolved via PubChem/ChEMBL "
            "before any live endpoint run). G0..G7 not_met; owner_thresholds_confirmed=false; "
            "committed_spend_usd=0; quotes_sent=0; human_intervention_authorized=false; "
            "confirmatory_claim_allowed=false; old_fraction_isotope_tracking_substituted=false."
        ),
    }

    luna_fixture: dict[str, Any] = {
        "schema_version": "luna-spatial-request/1",
        "request_id": "luna-iris-stroma-ipe-3d-v1",
        "model": "luna-epfl",
        "adata_reference": "GSE199013_CZI_9a281de7_57422_adult_iris_nuclei_dissociated_placeholder.h5ad",
        "dimensions": 3,
        "diffusion_steps": 200,
        "roi_cell_budget": 5000,
        "seed": 42,
        "spatial_prior_reference": "anterior_iris_border_stroma_sphincter_posterior_IPE_histology_prior_placeholder",
        "tissue_compartments": [
            "anterior_border_layer_stromal_melanocyte_zone",
            "anterior_iris_stroma_Uveal_Melanocyte_and_Iris_Fibro_niche",
            "iris_sphincter_smooth_muscle_DCT_MITF_boundary",
            "posterior_anterior_pigment_epithelium_Iris_APE_layer",
            "posterior_pigment_epithelium_Iris_PPE_layer",
        ],
        "cell_context": {
            "species": "Homo sapiens",
            "tissue": "adult_human_iris_anterior_stroma_to_posterior_IPE_cross_section",
            "cell_type": "Uveal_Melanocyte_Iris_Fibro_Iris_Sphincter_Iris_APE_Iris_PPE",
            "donor_or_line_id": "GSE199013-57422-nuclei-6-overlapping-donor-labels-no-native-spatial-coords",
        },
        "negative_control_panel": [
            "spatial_coordinate_permutation_null_control",
            "anterior_Uveal_Melanocyte_vs_posterior_Iris_PPE_Iris_APE_compartment_boundary_leakage_audit",
            "G3_optics_non_substitution_rule_generative_3D_coords_do_not_supply_published_iris_reflectance_spectra",
            "G5_histology_non_substitution_rule_dissociated_GSE199013_nuclei_have_spatial_null_metadata",
        ],
        "target_repo": REPO_NAME,
        "notes": (
            "Offline in_silico_or_synthetic_only LUNA (EPFL MLBio) 3D spatial stromal-layer vs "
            "posterior-IPE boundary dry-run fixture anchored to GSE199013 (57,422 dissociated nuclei, "
            "spatial=null in source metadata, 6 overlapping donor labels caveat: Uveal_Melanocyte "
            "17,811, Iris_Fibro 11,909, Iris_Sphincter 1,286, Iris_APE 9,417, Iris_PPE 15,583). "
            "Verify EPFL LUNA checkpoint weight license card (e.g. CC BY-ND 4.0) before any live run. "
            "Does not supply published iris reflectance spectra or pass G3/G5. G0..G7 not_met; "
            "human_intervention_authorized=false; confirmatory_claim_allowed=false; "
            "old_fraction_isotope_tracking_substituted=false; committed_spend_usd=0; quotes_sent=0."
        ),
    }

    omtx_fixture: dict[str, Any] = {
        "schema_version": "omtx-screen-request/1",
        "request_id": "omtx-tyr-tpcn2-iris-screen-v1",
        "model": "omtx-hosted-bio",
        "hub_model": "lula-2",
        "target_name": "Human Tyrosinase TYR (UniProt P14679 / CHEMBL1973; TPCN2 arm scoped separately)",
        "target_chembl_id": "CHEMBL1973",
        "protein_sequence": tyr_sequence,
        "candidate_ligands": [
            {
                "id": "kt939_tyr_probe",
                "name": "KT-939",
                "smiles": smiles_map["KT-939"],
                "role": "TYR_inhibitor_primary_pair_transcribed_smiles",
            },
            {
                "id": "thiamidol_tyr_reference",
                "name": "Thiamidol",
                "smiles": smiles_map["Thiamidol"],
                "role": "TYR_inhibitor_primary_pair_CID71543007",
            },
            {
                "id": "ampyrone_tyr_up_probe",
                "name": "Ampyrone",
                "smiles": smiles_map["Ampyrone"],
                "role": "TYR_production_up_probe_CID2151",
            },
            {
                "id": "tpc2_a1_p_channel_comparator",
                "name": "TPC2-A1-P (dry-run placeholder SMILES; TPCN2 target)",
                "smiles": TPC2_A1_P_DRY_RUN_PLACEHOLDER_SMILES,
                "role": "TPCN2_channel_agonist_cross_target_placeholder",
            },
            {
                "id": "kojic_acid_specificity_comparator",
                "name": "Kojic acid",
                "smiles": smiles_map["kojic_acid"],
                "role": "mushroom_vs_human_TYR_comparator_CID3840",
            },
            {
                "id": "methotrexate_non_binder_control",
                "name": "Methotrexate",
                "smiles": smiles_map["Methotrexate"],
                "role": "archived_prior_no_binding_negative_control",
            },
        ],
        "negative_control_panel": [
            "PDB_7RK7_rejected_9aa_immune_peptide_not_catalytic_TYR_and_AF_P14679_lacks_Cu_cofactors",
            "mushroom_vs_human_TYR_species_mismatch_guard_kojic_acid_and_CHEMBL1973_assay_audit",
            "PAINS_catechol_quinone_interference_and_methotrexate_archived_no_binding_negative_control",
            "TPC2-A1-P_acts_on_TPCN2_channel_not_TYR_active_site_requires_separate_TPCN2_receptor_and_canonical_SMILES",
            "OMTX_scores_are_not_measured_IC50_Ki_Kd_free_compound_or_old_fraction_and_require_terms_review",
        ],
        "poll_timeout_seconds": 120,
        "target_repo": REPO_NAME,
        "notes": (
            "Offline in_silico_or_synthetic_only OMTX /v2/hub/lula-2/start dry-run triage fixture "
            "using canonical 529-aa human TYR sequence from pinned analysis/target-snapshots-2026-10-17/"
            "P14679_1792251969922977374.fasta (CHEMBL1973). Preserves structure_assessment.json "
            "cautions: PDB 7RK7 is a 9-aa immune peptide rejected as catalytic receptor and AF-P14679-F1 "
            "lacks prepared catalytic Cu cofactors (docking_performed=false). TPC2-A1-P targets TPCN2 "
            "ion channel (not TYR) and carries an explicit dry-run placeholder SMILES until archived and "
            "paired with a verified TPCN2 receptor structure. HTTPS-only; requires explicit OMTX_ENDPOINT_URL "
            "and OMTX_API_KEY in process os.environ (never .env). G0..G7 not_met; committed_spend_usd=0; "
            "quotes_sent=0; human_intervention_authorized=false; confirmatory_claim_allowed=false; "
            "old_fraction_isotope_tracking_substituted=false."
        ),
    }

    fixtures_meta: list[tuple[str, str, str, list[str], str, dict[str, Any]]] = [
        (
            "arc-state-se-gse199013-donors.json",
            "arc-state-se",
            "arc-state-se",
            ["G5"],
            "regen vc validate --adapter arc-state-se examples/settlement-007/virtual-cell-fixtures/arc-state-se-gse199013-donors.json",
            arc_state_se_fixture,
        ),
        (
            "arc-state-st-iris-selectivity.json",
            "arc-state-st",
            "arc-state-st",
            ["G1", "G4", "G5"],
            "regen vc validate --adapter arc-state-st examples/settlement-007/virtual-cell-fixtures/arc-state-st-iris-selectivity.json",
            arc_state_st_fixture,
        ),
        (
            "cellgemma-iris-melanocyte.json",
            "cellgemma",
            "cellgemma",
            ["G5"],
            "regen cellgemma validate examples/settlement-007/virtual-cell-fixtures/cellgemma-iris-melanocyte.json",
            cellgemma_fixture,
        ),
        (
            "luna-iris-stroma-ipe-3d.json",
            "luna",
            "luna-epfl",
            ["G3", "G5"],
            "regen vc validate --adapter luna examples/settlement-007/virtual-cell-fixtures/luna-iris-stroma-ipe-3d.json",
            luna_fixture,
        ),
        (
            "omtx-tyr-tpcn2-screen.json",
            "omtx",
            "omtx-hosted-bio",
            ["G1", "G4"],
            "regen omtx validate examples/settlement-007/virtual-cell-fixtures/omtx-tyr-tpcn2-screen.json",
            omtx_fixture,
        ),
        (
            "tahoe-x1-iris-compounds.json",
            "tahoe-x1",
            "tahoe-x1",
            ["G1", "G4"],
            "regen vc validate --adapter tahoe-x1 examples/settlement-007/virtual-cell-fixtures/tahoe-x1-iris-compounds.json",
            tahoe_x1_fixture,
        ),
    ]

    fixtures_by_filename: dict[str, dict[str, Any]] = {}
    manifest_fixtures: list[dict[str, Any]] = []
    for filename, adapter_id, model_family, gate_alignment, cli_cmd, payload in fixtures_meta:
        compact_bytes = validate_fixture_payload(adapter_id, payload)
        indented_bytes = canonical_json_bytes(payload)
        fixtures_by_filename[filename] = payload
        manifest_fixtures.append({
            "filename": filename,
            "path": f"examples/settlement-007/virtual-cell-fixtures/{filename}",
            "adapter_id": adapter_id,
            "model_family": model_family,
            "schema_version": payload["schema_version"],
            "request_id": payload["request_id"],
            "model": payload["model"],
            "bytes": len(indented_bytes),
            "sha256": sha256_bytes(indented_bytes),
            "canonical_compact_bytes": len(compact_bytes),
            "canonical_compact_sha256": sha256_bytes(compact_bytes),
            "adapter_status": ADAPTER_STATUS,
            "evidence_depth_cap": EVIDENCE_TIER,
            "wet_lab_validation_required": True,
            "clinical_or_therapeutic_authorized": False,
            "gates_status": GATES_STATUS,
            "human_intervention_authorized": False,
            "confirmatory_claim_allowed": False,
            "old_fraction_isotope_tracking_substituted": False,
            "gate_alignment": list(gate_alignment),
            "regen_cli_validate_command": cli_cmd,
        })

    manifest: dict[str, Any] = {
        "schema": MANIFEST_SCHEMA,
        "scenario_id": SCENARIO_ID,
        "scenario_sha256": scenario_sha,
        "repo": REPO_NAME,
        "zone_id": ZONE_ID,
        "counterpart_repo": "regen-workbench",
        "generated_by": GENERATED_BY_COMMAND,
        "disclaimer": MANIFEST_DISCLAIMER,
        "evidence_tier": EVIDENCE_TIER,
        "evidence_depth_cap": EVIDENCE_TIER,
        "adapter_status": ADAPTER_STATUS,
        "wet_lab_validation_required": True,
        "clinical_or_therapeutic_authorized": False,
        "gates_status": GATES_STATUS,
        "owner_thresholds_confirmed": False,
        "owner_wet_lab_gates_pending": True,
        "committed_spend_usd": 0,
        "quotes_sent": 0,
        "human_intervention_authorized": False,
        "confirmatory_claim_allowed": False,
        "old_fraction_isotope_tracking_substituted": False,
        "scientific_review": SCIENTIFIC_REVIEW,
        "longevity_links": [],
        "longevity_hallmarks": [],
        "portfolio_boundaries": {
            "building_gates_status": "BG-001..015 UNRESOLVED",
            "sustainability": "not_assessed",
            "physical_flight_ready": False,
            "habitability_assessed": False,
        },
        "atlas_pin": {
            **atlas_pin,
            "source_accession": atlas["source_accession"],
            "cellxgene_collection": atlas["cellxgene_collection"],
            "cellxgene_dataset": atlas["cellxgene_dataset"],
            "source_sha256": atlas["source_sha256"],
            "source_bytes": atlas["source_bytes"],
            "n_primary_nuclei_analyzed": atlas["n_primary_nuclei_analyzed"],
            "cell_type_counts": dict(atlas["cell_type_counts"]),
            "source_donor_label_counts": dict(atlas["source_donor_label_counts"]),
            "overlapping_donor_label_count": len(atlas["source_donor_label_counts"]),
            "donor_label_overlap_caveat": atlas["independence"],
            "interpretation": atlas["interpretation"],
            "anterior_stromal_vs_posterior_ipe_focus": {
                "anterior_stromal_target": ["Uveal_Melanocyte"],
                "posterior_ipe_counter_screen": ["Iris_PPE", "Iris_APE"],
                "stromal_niche_and_muscle_controls": ["Iris_Fibro", "Iris_Sphincter"],
                "commercial_anterior_stromal_melanocyte_lines_available": 0,
            },
        },
        "supporting_input_pins": [
            {**tyr_fasta_pin, "role": "uniprot_P14679_human_TYR_canonical_529aa_fasta"},
            {**struct_pin, "role": "tyr_structure_assessment_pdb_7rk7_rejected_docking_false"},
            {**kt939_pin, "role": "kt939_and_thiamidol_canonical_smiles_table"},
            {**thiamidol_pin, "role": "thiamidol_pubchem_cid71543007_snapshot"},
            {**ampyrone_pin, "role": "ampyrone_pubchem_cid2151_snapshot"},
            {**mtx_pin, "role": "methotrexate_pubchem_no_binding_control_snapshot"},
            {**wb_pin, "role": "workbench_comparison_compounds_table_kojic_acid_smiles"},
            {**gate_crit_pin, "role": "phase1_predeclared_gate_criteria_json"},
            {**sourcing_pin, "role": "g5_iris_cell_sourcing_note_zero_commercial_stromal_lines"},
        ],
        "anchored_gene_panel": {
            "total_genes": len(gene_panel),
            "fixed_gse199013_panel_genes": list(FIXED_ATLAS_PANEL_GENES),
            "extended_iris_pigment_and_signaling_genes": list(EXTENDED_IRIS_PANEL_GENES),
            "all_genes_sorted": gene_panel,
        },
        "anchored_phase1_compounds": [
            {
                "name": "KT-939",
                "role": "TYR_production_down_primary_pair",
                "smiles_provenance": "manual_transcription_hou2025_methods_2_1_archived_in_structures_csv",
                "dose_anchor_uM": 0.36,
            },
            {
                "name": "Thiamidol",
                "role": "TYR_production_down_primary_pair",
                "smiles_provenance": "archived_pubchem_cid71543007_and_structures_csv",
                "dose_anchor_uM": 1.3,
            },
            {
                "name": "Ampyrone",
                "role": "TYR_production_up_probe_Gate3_solubility_gated",
                "smiles_provenance": "archived_pubchem_cid2151",
                "dose_anchor_uM": 670.0,
            },
            {
                "name": "TPC2-A1-P",
                "role": "TPCN2_melanosomal_pH_agonist_exploratory_ladder_1.05_to_105_uM",
                "smiles_provenance": "dry_run_placeholder_smiles_unarchived_resolve_pubchem_before_live_run",
                "dose_anchor_uM": 10.5,
            },
        ],
        "fixture_count": len(manifest_fixtures),
        "fixtures": manifest_fixtures,
    }
    return fixtures_by_filename, manifest


def build_virtual_cell_tool_hooks() -> list[dict[str, Any]]:
    """Return the 6 canonical operations-contribution/5 virtual_cell_tool_hooks entries."""
    return [
        {
            "hook_id": f"{REPO_NAME}:arc-state-se-gse199013-donors",
            "model_family": "arc-state-se",
            "modality": "single_cell_donor_batch_embedding_manifold",
            "adapter_status": ADAPTER_STATUS,
            "evidence_depth_cap": EVIDENCE_TIER,
            "wet_lab_validation_required": True,
            "clinical_or_therapeutic_authorized": False,
            "source_ref": (
                "examples/settlement-007/virtual-cell-fixtures/"
                "arc-state-se-gse199013-donors.json"
            ),
            "notes": (
                "Offline arc-state-se-request/1 dry-run fixture auditing GSE199013 (57,422 adult "
                "iris nuclei; 6 overlapping donor labels are NOT independent replicates) across "
                "Uveal_Melanocyte vs Iris_PPE/Iris_APE/Iris_Fibro. G0..G7 not_met; "
                "old_fraction_isotope_tracking_substituted=false; committed_spend_usd=0; "
                "quotes_sent=0; zero longevity or aging-hallmark claims."
            ),
        },
        {
            "hook_id": f"{REPO_NAME}:arc-state-st-iris-selectivity",
            "model_family": "arc-state-st",
            "modality": "cell_set_perturbation_transition_selectivity",
            "adapter_status": ADAPTER_STATUS,
            "evidence_depth_cap": EVIDENCE_TIER,
            "wet_lab_validation_required": True,
            "clinical_or_therapeutic_authorized": False,
            "source_ref": (
                "examples/settlement-007/virtual-cell-fixtures/"
                "arc-state-st-iris-selectivity.json"
            ),
            "notes": (
                "Offline arc-state-st-request/1 dry-run fixture for anterior Uveal_Melanocyte vs "
                "posterior Iris_PPE/Iris_APE and Iris_Fibro perturbation selectivity triage across "
                "KT-939, Thiamidol, Ampyrone, and TPC2-A1-P. G0..G7 not_met; cannot estimate "
                "washout half-times or old_fraction; human_intervention_authorized=false; "
                "confirmatory_claim_allowed=false; zero longevity claims."
            ),
        },
        {
            "hook_id": f"{REPO_NAME}:cellgemma-iris-melanocyte",
            "model_family": "cellgemma",
            "modality": "single_cell_perturbation_and_residual_deg_lm",
            "adapter_status": ADAPTER_STATUS,
            "evidence_depth_cap": EVIDENCE_TIER,
            "wet_lab_validation_required": True,
            "clinical_or_therapeutic_authorized": False,
            "source_ref": (
                "examples/settlement-007/virtual-cell-fixtures/"
                "cellgemma-iris-melanocyte.json"
            ),
            "notes": (
                "Offline cellgemma-perturbation-request/1 dry-run fixture anchored to GSE199013 "
                "(57,422 iris nuclei, 6 overlapping donor labels) over the 18-gene pigment and "
                "selectivity panel (TYR, OCA2, SLC45A2, TPCN2, OPTN, RCHY1, TBK1, MLANA, PMEL, "
                "MITF, PTK2, ITCH, TYRP1, DCT, HERC2, SLC24A5, PTGFR, EDNRB). G0..G7 not_met; "
                "old_fraction_isotope_tracking_substituted=false; zero longevity claims."
            ),
        },
        {
            "hook_id": f"{REPO_NAME}:luna-iris-stroma-ipe-3d",
            "model_family": "luna-epfl",
            "modality": "spatial_3d_iris_stroma_ipe_reconstruction",
            "adapter_status": ADAPTER_STATUS,
            "evidence_depth_cap": EVIDENCE_TIER,
            "wet_lab_validation_required": True,
            "clinical_or_therapeutic_authorized": False,
            "source_ref": (
                "examples/settlement-007/virtual-cell-fixtures/"
                "luna-iris-stroma-ipe-3d.json"
            ),
            "notes": (
                "Offline luna-spatial-request/1 dry-run 3D stromal-layer vs posterior-IPE boundary "
                "fixture anchored to dissociated GSE199013 nuclei (spatial=null metadata). Does "
                "not supply published iris reflectance spectra or pass G3/G5; G0..G7 not_met; "
                "human_intervention_authorized=false; confirmatory_claim_allowed=false; "
                "zero longevity claims."
            ),
        },
        {
            "hook_id": f"{REPO_NAME}:omtx-tyr-tpcn2-screen",
            "model_family": "omtx-hosted-bio",
            "modality": "hosted_protein_ligand_triage_tyr_tpcn2",
            "adapter_status": ADAPTER_STATUS,
            "evidence_depth_cap": EVIDENCE_TIER,
            "wet_lab_validation_required": True,
            "clinical_or_therapeutic_authorized": False,
            "source_ref": (
                "examples/settlement-007/virtual-cell-fixtures/"
                "omtx-tyr-tpcn2-screen.json"
            ),
            "notes": (
                "Offline omtx-screen-request/1 dry-run triage fixture anchored to pinned human TYR "
                "UniProt P14679 / CHEMBL1973 (529 aa; PDB 7RK7 rejected as 9-aa peptide; AF-P14679-F1 "
                "lacks Cu cofactors; TPC2-A1-P uses placeholder SMILES and separate TPCN2 scope). "
                "HTTPS-only; G0..G7 not_met; committed_spend_usd=0; quotes_sent=0; zero longevity claims."
            ),
        },
        {
            "hook_id": f"{REPO_NAME}:tahoe-x1-iris-compounds",
            "model_family": "tahoe-x1",
            "modality": "drug_perturbation_single_cell_foundation",
            "adapter_status": ADAPTER_STATUS,
            "evidence_depth_cap": EVIDENCE_TIER,
            "wet_lab_validation_required": True,
            "clinical_or_therapeutic_authorized": False,
            "source_ref": (
                "examples/settlement-007/virtual-cell-fixtures/"
                "tahoe-x1-iris-compounds.json"
            ),
            "notes": (
                "Offline tahoe-x1-request/1 dry-run fixture for Phase-1 candidates KT-939, Thiamidol, "
                "Ampyrone, and TPC2-A1-P (placeholder SMILES flagged) across the 18-gene iris panel "
                "with Tahoe-100M cancer-line domain-shift guard. G0..G7 not_met; cannot replace "
                "LC-MS/MS free-compound assays or old_fraction isotope tracking; zero longevity claims."
            ),
        },
    ]


def _protected_paths(scenario_path: Path) -> tuple[Path, ...]:
    return (
        scenario_path,
        DEFAULT_SCENARIO_V7_PATH,
        ROOT / "settlement_007_contract.py",
        Path(__file__).resolve(),
        ROOT / "iris-atlas-run-2026-10-17",
        ROOT / "target-snapshots-2026-10-17",
        ROOT / "kt939-comparison-run-2026-10-22",
        ROOT / "binding-benchmark-run-2026-10-17",
        ROOT / "workbench-comparison-2026-10-17",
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
        REPO_ROOT / "research",
        REPO_ROOT / "examples" / "settlement-001",
        REPO_ROOT / "examples" / "settlement-002",
        REPO_ROOT / "examples" / "settlement-003",
        REPO_ROOT / "examples" / "settlement-004",
        REPO_ROOT / "examples" / "settlement-005",
        REPO_ROOT / "examples" / "settlement-006",
    )


def _cmd_emit(args: argparse.Namespace) -> int:
    try:
        out_dir = Path(args.out_dir)
        protected = _protected_paths(args.scenario)
        _check_safe_output_path(out_dir, protected)
        fixtures_by_filename, manifest = build_virtual_cell_fixtures(
            scenario_path=args.scenario,
            expected_scenario_sha256=args.expected_scenario_sha256,
            repo_root=args.repo_root,
        )
        out_dir.mkdir(parents=True, exist_ok=True)

        written: list[tuple[str, int, str]] = []
        for filename in sorted(fixtures_by_filename.keys()):
            dest = out_dir / filename
            _check_safe_output_path(dest, protected)
            payload = canonical_json_bytes(fixtures_by_filename[filename])
            dest.write_bytes(payload)
            written.append((filename, len(payload), sha256_bytes(payload)))

        manifest_path = out_dir / "manifest.json"
        _check_safe_output_path(manifest_path, protected)
        manifest_bytes = canonical_json_bytes(manifest)
        manifest_path.write_bytes(manifest_bytes)
        written.append(("manifest.json", len(manifest_bytes), sha256_bytes(manifest_bytes)))

        for name, nbytes, digest in written:
            print(f"Wrote {out_dir / name} ({nbytes} bytes, sha256={digest})")
    except (VirtualCellFixtureError, SettlementContributionError, ContractError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    return 0


def _cmd_check(args: argparse.Namespace) -> int:
    try:
        fixtures_by_filename, manifest = build_virtual_cell_fixtures(
            scenario_path=args.scenario,
            expected_scenario_sha256=args.expected_scenario_sha256,
            repo_root=args.repo_root,
        )
        fixtures_dir = Path(args.fixtures_dir)
        forbidden = "/" + "workspace/"

        for filename in sorted(fixtures_by_filename.keys()):
            path = fixtures_dir / filename
            if path.is_symlink() or not path.is_file():
                raise VirtualCellFixtureError(f"Missing or symlinked fixture file: {path}")
            rebuilt_bytes = canonical_json_bytes(fixtures_by_filename[filename])
            committed_obj, committed_bytes = load_strict_json(path)
            if committed_bytes != rebuilt_bytes:
                print(
                    f"DRIFT: {path} differs from re-emitted bytes "
                    f"(committed={sha256_bytes(committed_bytes)}, rebuilt={sha256_bytes(rebuilt_bytes)})",
                    file=sys.stderr,
                )
                return 2
            if forbidden in committed_bytes.decode("utf-8"):
                print(f"INVALID: host workspace path leaked into {path}", file=sys.stderr)
                return 2
            # Re-validate decoded committed object locally
            adapter_id = next(
                item["adapter_id"] for item in manifest["fixtures"] if item["filename"] == filename
            )
            validate_fixture_payload(adapter_id, committed_obj)

        manifest_path = fixtures_dir / "manifest.json"
        if manifest_path.is_symlink() or not manifest_path.is_file():
            raise VirtualCellFixtureError(f"Missing or symlinked manifest file: {manifest_path}")
        rebuilt_manifest_bytes = canonical_json_bytes(manifest)
        committed_manifest, committed_manifest_bytes = load_strict_json(manifest_path)
    except (VirtualCellFixtureError, SettlementContributionError, ContractError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2

    if committed_manifest_bytes != rebuilt_manifest_bytes:
        print(
            f"DRIFT: {manifest_path} differs from re-emitted bytes "
            f"(committed={sha256_bytes(committed_manifest_bytes)}, "
            f"rebuilt={sha256_bytes(rebuilt_manifest_bytes)})",
            file=sys.stderr,
        )
        return 2

    if forbidden in committed_manifest_bytes.decode("utf-8"):
        print(f"INVALID: host workspace path leaked into {manifest_path}", file=sys.stderr)
        return 2

    # Verify hard standing invariants on committed manifest
    invariants_ok = (
        committed_manifest.get("schema") == MANIFEST_SCHEMA
        and committed_manifest.get("evidence_depth_cap") == EVIDENCE_TIER
        and committed_manifest.get("adapter_status") == ADAPTER_STATUS
        and committed_manifest.get("gates_status") == GATES_STATUS
        and committed_manifest.get("owner_thresholds_confirmed") is False
        and committed_manifest.get("committed_spend_usd") == 0
        and committed_manifest.get("quotes_sent") == 0
        and committed_manifest.get("human_intervention_authorized") is False
        and committed_manifest.get("confirmatory_claim_allowed") is False
        and committed_manifest.get("clinical_or_therapeutic_authorized") is False
        and committed_manifest.get("wet_lab_validation_required") is True
        and committed_manifest.get("old_fraction_isotope_tracking_substituted") is False
        and committed_manifest.get("longevity_links") == []
        and committed_manifest.get("longevity_hallmarks") == []
    )
    if not invariants_ok:
        print(f"INVALID: standing guardrail invariant violated in {manifest_path}", file=sys.stderr)
        return 2

    print(
        f"OK: virtual_cell_fixtures={len(committed_manifest['fixtures'])}, "
        f"atlas_pin={committed_manifest['atlas_pin']['sha256'][:12]} "
        f"(GSE199013 {committed_manifest['atlas_pin']['n_primary_nuclei_analyzed']} nuclei, "
        f"{committed_manifest['atlas_pin']['overlapping_donor_label_count']} overlapping donor labels), "
        f"manifest={sha256_bytes(committed_manifest_bytes)[:12]} ({len(committed_manifest_bytes)} bytes, "
        f"genes={committed_manifest['anchored_gene_panel']['total_genes']}, "
        f"compounds={len(committed_manifest['anchored_phase1_compounds'])})"
    )
    return 0


def build_parser() -> argparse.ArgumentParser:
    """Build the virtual-cell request fixtures CLI parser."""
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    p_emit = sub.add_parser(
        "emit",
        help="Emit all 6 GSE199013 dry-run virtual-cell fixtures and manifest.json.",
    )
    p_emit.add_argument("--scenario", type=Path, default=DEFAULT_SCENARIO_V7_PATH)
    p_emit.add_argument("--expected-scenario-sha256", default=PINNED_SCENARIO_V7_SHA256)
    p_emit.add_argument("--out-dir", type=Path, default=DEFAULT_FIXTURES_DIR)
    p_emit.add_argument("--repo-root", type=Path, default=REPO_ROOT)
    p_emit.set_defaults(func=_cmd_emit)

    p_chk = sub.add_parser(
        "check",
        help="Verify pinned GSE199013/target/SMILES inputs and byte-exact committed fixtures + manifest.",
    )
    p_chk.add_argument("--scenario", type=Path, default=DEFAULT_SCENARIO_V7_PATH)
    p_chk.add_argument("--expected-scenario-sha256", default=PINNED_SCENARIO_V7_SHA256)
    p_chk.add_argument("--fixtures-dir", type=Path, default=DEFAULT_FIXTURES_DIR)
    p_chk.add_argument("--repo-root", type=Path, default=REPO_ROOT)
    p_chk.set_defaults(func=_cmd_check)

    return parser


def main(argv: list[str] | None = None) -> int:
    """CLI entry point."""
    args = build_parser().parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
