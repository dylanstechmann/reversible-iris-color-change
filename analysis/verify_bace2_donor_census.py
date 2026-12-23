#!/usr/bin/env python3
"""Standalone online/offline verifier for the Wave 17 BACE2 donor census.

No generator code is imported. Two preserved, hash-pinned standard-library
independent verifiers in the raw packet are executed against the raw mmCIFs;
the primary verifier writes only into a disposable results copy. Canonical
outputs are additionally bound to literal SHA-256 pins, a receipt and CI.
"""
from __future__ import annotations

import argparse
import contextlib
import csv
import hashlib
import importlib.util
import io
import json
import os
import re
import shutil
import socket
import subprocess
import sys
import tempfile
import urllib.request
from collections import Counter
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_RAW = REPO_ROOT / "analysis" / "bace2-donor-census-raw-2026-12-18"
DEFAULT_DOSSIER = REPO_ROOT / "analysis" / "bace2-donor-census-run-2026-12-18"
BASE_COMMIT = "8be72b3e7a3d56197c22050a984e54a8653339ba"
BRANCH = "wave17-bace2-donor-census-2026-12-18"  # SECRETS-GUARD-IGNORE: public wave branch label
STATUS = "BACE2_DONOR_CENSUS_COMPLETE_NO_MODELING_OR_DOCKING"
RAW_REL = "analysis/bace2-donor-census-raw-2026-12-18"
OUT_REL = "analysis/bace2-donor-census-run-2026-12-18"
PDBS = ("2EWY", "3ZKG", "3ZKI", "3ZKQ", "3ZKS", "3ZKX", "3ZL7", "3ZLQ", "4BEL", "6UJ0", "6UJ1")
CHAINS = {
    "2EWY": ("A", "B", "C", "D"), "3ZKG": ("A", "B"), "3ZKI": ("A", "B"),
    "3ZKQ": ("A",), "3ZKS": ("A",), "3ZKX": ("A",), "3ZL7": ("A",),
    "3ZLQ": ("A", "B"), "4BEL": ("A", "B"), "6UJ0": ("A", "B"), "6UJ1": ("A", "B"),
}
REGIONS = {
    "A175_A183_GSGT": {"full_auth": tuple(range(175, 184)), "core_auth": tuple(range(176, 183)), "residue_rows": 180},
    "A285_A288_NSET": {"full_auth": (285, 286, 287, 288), "core_auth": (286, 287), "residue_rows": 80},
    "A322_A330_MMGAGLNYE": {"full_auth": (322, 323, 324, 325, 326, 327, 328, 329, 330), "core_auth": (323, 324, 325, 326, 327, 328, 329), "residue_rows": 180},
}
EXPECTED_CLASSIFICATIONS = {
    "A175_A183_GSGT": {"no_mapped_coverage": 17, "fragment_only": 3},
    "A285_A288_NSET": {"atom_complete_local_candidate_requires_modeling_and_independent_validation": 12, "no_mapped_coverage": 7, "fragment_only": 1},
    "A322_A330_MMGAGLNYE": {"atom_complete_local_candidate_requires_modeling_and_independent_validation": 6, "fragment_only": 11, "no_mapped_coverage": 3},
}
PINS = {
    "wave13_receipt": "c6c8476d725a6a58759f976311bcb72aec8d847411cc7889e7eb656ad9cad2fe",
    "wave14_receipt": "1dd55035fcc2039378de45c08c77f0bd65d803433b95e664e9b5a8240b2dc6c5",
    "wave15_receipt": "5f747f44c789636ffbd2c8b930d38d6f1bdc9918ff0844413e4a67d052eabfd5",
    "wave16_receipt": "92f3fbaf8b02cf045db85461e31f6cdf59f9a881f92b68192391852fb7f9d68a",
}
PRIOR_RECEIPTS = {
    "wave13_receipt": "analysis/bace-receptor-state-policy-run-2026-12-16/receipt.json",
    "wave14_receipt": "analysis/bace-template-feasibility-run-2026-12-16/receipt.json",
    "wave15_receipt": "analysis/bace-expanded-donor-run-2026-12-16/receipt.json",
    "wave16_receipt": "analysis/bace-esmfold2-refinement-run-2026-12-17/receipt.json",
}
PRIOR_TREES = {
    "wave11": "analysis/bace-pair-readiness-run-2026-12-15",
    "wave12": "analysis/bace-verubecestat-redocking-run-2026-12-15",
    "wave13": "analysis/bace-receptor-state-policy-run-2026-12-16",
    "wave14": "analysis/bace-template-feasibility-run-2026-12-16",
    "wave15": "analysis/bace-expanded-donor-run-2026-12-16",
    "wave15_raw": "analysis/bace-expanded-donor-raw-2026-12-16",
    "wave16": "analysis/bace-esmfold2-refinement-run-2026-12-17",
    "wave16_raw": "analysis/bace-esmfold2-refinement-raw-2026-12-17",
}
GENERATED_FILES = {
    "BACE2_DONOR_CENSUS.md", "blockers.json", "census_summary.json", "chain_census.csv",
    "experimental_entity_census.json", "historical_preservation.json", "model_uncertainty_policy.json",
    "provenance/commands.json", "provenance/environment.json", "provenance/scientific-driver-execution.log",
    "raw_outputs/no_models_or_docking.json", "residue_census.csv", "run_manifest.json",
    "source_provenance.json", "state_context_inventory.json", "verification/independent_verification.json",
    "verification/mutation_results.json",
}
SOURCE_SCRIPTS = {"analysis/run_bace2_donor_census.py", "analysis/verify_bace2_donor_census.py", "analysis/test_bace2_donor_census.py"}
# Filled with the deterministic canonical output pins before release. These are
# deliberately independent of receipt.json so re-hashing a tampered output and
# receipt cannot make tampering pass.
OUTPUT_SHA256: dict[str, str] = {
    "BACE2_DONOR_CENSUS.md": "bbdbffca4e649aa2d13fb8fbb29d51b4a1728e3fa1af618804d2832fe27cc390",
    "blockers.json": "8599aa5513d69ea36a66d7fec2b3457c35fc84ce7714765af06f09e4f65c6f35",
    "census_summary.json": "26b830bb857906a7c3ca55df2b5ac3c2c38bac30ecdf948343bee6702f4d1b84",
    "chain_census.csv": "b180ef5ff8890f6ddfa9093142c3d1a8a95991e0313da91fc115d69734e77167",
    "experimental_entity_census.json": "29b4185894f1dd2f4225284b635cac34535f225c2ed084f57c35274a6c838f85",
    "historical_preservation.json": "b1d5f0e753b0906d11d256e1a6aef4245ab8d6ea6747cd52c67943c9ae473b1c",
    "model_uncertainty_policy.json": "d3c065adddb48f03c07bb7e91dff182de9a09746c890692fb9b3f16125176ae4",
    "provenance/commands.json": "8b3aff5e66f85a5aabbefbe6f62bac7dfc5211b32c913ca19659d86e0ebdbca5",
    "provenance/environment.json": "b82f10cfc483fb5e0f6d77267cde72ea2a03936d8de49b582cf31c15cd9a35ee",
    "provenance/scientific-driver-execution.log": "6328510043fe43ef63f345de15add83cb43739f0f0814092ae38239b5f403b12",
    "raw_outputs/no_models_or_docking.json": "ee7b221639ad8c677b3f42e688e0c521e2d98d2132f2abdc9d8fc7a32212b1bd",
    "residue_census.csv": "098770e20d085bb345c218758af6e9171c55fcff9c5dc47b89c3acacff650d8d",
    "run_manifest.json": "9c9c2365d692c1ef3fc87bb7d3ef794458bfbb09e601ea005b7f15d54e1d1e71",
    "source_provenance.json": "67589171851236946e5f5b9c726e70fc8887fc692315b2e94feebb3eb18c6373",
    "state_context_inventory.json": "0e874d91592f76b9dabd12e208ff36bcee067d125a277a44ab1450fad4cd38b9",
    "verification/independent_verification.json": "bdc300d62da2d0368dfc997d7bb3b3ceba86e3d95c39d15a5d7bfa77cca627e4",
    "verification/mutation_results.json": "3b7401378987165fc0b92e851a1ec8fe8df2e9cfe7a61b7727f6d7b6268baf31",
}
EXPECTED_REPORT_SHA256 = OUTPUT_SHA256["BACE2_DONOR_CENSUS.md"]
HEX64 = re.compile(r"^[0-9a-f]{64}$")


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def pairs_no_duplicates(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    result: dict[str, Any] = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key: {key}")
        result[key] = value
    return result


def no_constant(token: str) -> None:
    raise ValueError(f"non-finite JSON constant: {token}")


def load(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=pairs_no_duplicates, parse_constant=no_constant)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sha_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def meta(path: Path) -> dict[str, Any]:
    return {"bytes": path.stat().st_size, "sha256": sha(path)}


def tree_record(root: Path) -> dict[str, Any]:
    files = sorted(path for path in root.rglob("*") if path.is_file())
    digest = sha_bytes("".join(f"{path.relative_to(root).as_posix()}\0{sha(path)}\n" for path in files).encode())
    return {"file_count": len(files), "tree_sha256": digest}


def valid_hash(value: Any) -> bool:
    return isinstance(value, str) and HEX64.fullmatch(value) is not None


def import_script(path: Path, name: str) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    require(spec is not None and spec.loader is not None, f"cannot load independent verifier: {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def manifest_records(raw: Path) -> tuple[dict[str, Any], dict[str, Any], dict[str, dict[str, Any]]]:
    primary_path = raw / "results" / "evidence_manifest.json"
    additive_path = raw / "results" / "other_bace2_gaps" / "evidence_manifest.json"
    correction_path = raw / "corrections" / "b-extrema-rereview-2026-12-18.json"
    current_path = raw / "corrections" / "b-extrema-rereview-manifest.json"
    primary = load(primary_path)
    additive = load(additive_path)
    correction = load(correction_path)
    current = load(current_path)
    require(primary["file_count_excluding_venv_and_manifest"] == len(primary["files"]) == 60, "A175-A183 manifest count drift")
    require(additive["previous_file_count"] == len(additive["previous_files"]) == 60, "additive previous-file count drift")
    require(additive["additive_file_count"] == len(additive["additive_files"]) == 39, "two-region additive count drift")
    previous = {row["path"]: {"bytes": row["bytes"], "sha256": row["sha256"]} for row in primary["files"]}
    repeated = {row["path"]: {"bytes": row["bytes"], "sha256": row["sha256"]} for row in additive["previous_files"]}
    added = {row["path"]: {"bytes": row["bytes"], "sha256": row["sha256"]} for row in additive["additive_files"]}
    require(previous == repeated and len(previous) == 60 and len(added) == 39 and not set(previous) & set(added), "raw manifest overlap/preservation drift")
    original = dict(previous, **added)
    original["results/evidence_manifest.json"] = meta(primary_path)
    original["results/other_bace2_gaps/evidence_manifest.json"] = meta(additive_path)
    require(len(original) == correction["original_raw_file_count_including_manifests"] == 101, "original 101-file raw evidence inventory drift")
    require(correction["additive_correction_file_count"] == 4 and correction["current_raw_file_count"] == 105 and correction["current_manifest_path"] == "corrections/b-extrema-rereview-manifest.json", "additive correction accounting drift")
    for relative, pin in correction["original_manifests"].items():
        require(original[relative] == {"bytes": pin["bytes"], "sha256": pin["sha256"]}, f"original manifest supersession pin drift: {relative}")
    superseded = correction["superseded_verifiers"]
    require(set(superseded) == {"scripts/verify_bace2_donor_survey.py", "scripts/other_bace2_gaps/verify_other_bace2_gaps.py"}, "corrected verifier scope drift")
    for relative, record in superseded.items():
        original_pin = original[relative]
        require(original_pin == {"bytes": record["original_bytes"], "sha256": record["original_sha256"]}, f"superseded verifier original pin drift: {relative}")
        preserved = raw / record["superseded_path"]
        require(meta(preserved) == original_pin, f"superseded verifier byte preservation drift: {relative}")
        require(meta(raw / relative) == {"bytes": record["current_bytes"], "sha256": record["current_sha256"]}, f"corrected verifier pin drift: {relative}")
    for relative, pin in correction["preserved_scientific_ledgers"].items():
        require(meta(raw / relative) == {"bytes": pin["bytes"], "sha256": pin["sha256"]}, f"original scientific ledger byte drift: {relative}")
    current_rows = {row["path"]: {"bytes": row["bytes"], "sha256": row["sha256"]} for row in current["files"]}
    require(current["file_count_excluding_current_manifest"] == len(current_rows) == 104 and current["original_raw_file_count_including_manifests"] == 101 and current["additive_correction_file_count"] == 4 and current["current_raw_file_count"] == 105, "current correction manifest counts drift")
    current_relative = "corrections/b-extrema-rereview-manifest.json"
    actual = {path.relative_to(raw).as_posix() for path in raw.rglob("*") if path.is_file()}
    require(actual == set(current_rows) | {current_relative}, "raw evidence exact 105-file inventory drift")
    for relative, pin in current_rows.items():
        require(meta(raw / relative) == pin, f"raw artifact hash/byte drift: {relative}")
    for relative, pin in original.items():
        if relative not in superseded:
            require(current_rows[relative] == pin, f"original/current manifest preservation drift: {relative}")
    expected = dict(current_rows)
    expected[current_relative] = meta(current_path)
    require(len(expected) == 105, "105-file corrected raw evidence inventory drift")
    return primary, additive, expected


def verify_raw_manifests(raw: Path) -> dict[str, Any]:
    primary, additive, expected = manifest_records(raw)
    return {
        "previous_A175_A183_files_verified": 60, "two_region_additive_files_verified": 39,
        "original_raw_evidence_files_verified_including_manifests": 101,
        "additive_rereview_correction_files": 4,
        "raw_evidence_files_verified_including_manifests": len(expected),
        "current_manifest_sha256": sha(raw / "corrections" / "b-extrema-rereview-manifest.json"),
        "correction_record_sha256": sha(raw / "corrections" / "b-extrema-rereview-2026-12-18.json"),
        "previous_manifest_sha256": sha(raw / "results" / "evidence_manifest.json"),
        "additive_manifest_sha256": sha(raw / "results" / "other_bace2_gaps" / "evidence_manifest.json"),
        "raw_tree": tree_record(raw),
    }


def verify_primary_region(raw: Path) -> dict[str, Any]:
    module = import_script(raw / "scripts" / "verify_bace2_donor_survey.py", "wave17_raw_primary_verifier")
    with tempfile.TemporaryDirectory(prefix="wave17-primary-verification-") as temporary:
        results = Path(temporary) / "results"
        shutil.copytree(raw / "results", results)
        module.ROOT = raw
        module.SOURCES = raw / "sources"
        module.RESULTS = results
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            result = module.main()
        require(result == 0, "primary independent verifier failed")
    verification = load(raw / "results" / "verification.json")
    require(verification["ok"] is True and verification["entries_reparsed"] == 11 and verification["chains_recomputed"] == 20 and verification["target_chain_residues_recomputed"] == 180, "preserved primary verification counts drift")
    require(verification["classification_counts"] == EXPECTED_CLASSIFICATIONS["A175_A183_GSGT"] and verification["failures"] == [], "primary classification/failure drift")
    return verification


def verify_other_regions(raw: Path) -> dict[str, Any]:
    module = import_script(raw / "scripts" / "other_bace2_gaps" / "verify_other_bace2_gaps.py", "wave17_raw_other_verifier")
    result = module.verify(raw / "results" / "other_bace2_gaps", write_receipt=False)
    preserved = load(raw / "results" / "other_bace2_gaps" / "verification.json")
    require(result["raw_sources_reparsed"] == preserved["raw_sources_reparsed"] == 11, "other-region raw reparse count drift")
    require(result["chain_region_rows_verified"] == preserved["chain_region_rows_verified"] == 40 and result["chain_residues_verified"] == preserved["chain_residues_verified"] == 260, "other-region verification count drift")
    require(result["previous_A175_A183_files_reverified"] == 60 and result["failures"] == [] and result["claim_boundaries_verified"], "other-region preservation/claim drift")
    for region_id in ["A285_A288_NSET", "A322_A330_MMGAGLNYE"]:
        require(result["regions"][region_id]["classification_counts"] == EXPECTED_CLASSIFICATIONS[region_id], f"{region_id}: independently recomputed classification drift")
    return result


def fresh_residue_extrema(raw: Path = DEFAULT_RAW) -> dict[tuple[str, str, str, int], dict[str, Any]]:
    """Freshly parse model-1 raw atoms and derive every canonical B aggregate."""
    raw = raw.resolve()
    primary = import_script(raw / "scripts" / "verify_bace2_donor_survey.py", "wave17_fresh_b_primary")
    other = import_script(raw / "scripts" / "other_bace2_gaps" / "verify_other_bace2_gaps.py", "wave17_fresh_b_other")
    configs = {"A175_A183_GSGT": {"full_auth": tuple(range(175, 184)), "start_label": 163}, **other.REGIONS}
    records: dict[tuple[str, str, str, int], dict[str, Any]] = {}
    for pdb in PDBS:
        path = raw / "sources" / f"{pdb}.cif"
        text = path.read_text(encoding="utf-8")
        seq_rows = [row for row in primary.cif_rows(text, "entity_poly_seq") if primary.blank(row.get("entity_id")) == "1"]
        seq_rows.sort(key=lambda row: int(row["num"]))
        sequence = [primary.blank(row["mon_id"]) for row in seq_rows]
        expected_map = primary.nw(primary.TARGET_SEQ3, sequence)
        scheme_rows = [row for row in primary.cif_rows(text, "pdbx_poly_seq_scheme") if primary.blank(row.get("entity_id")) == "1"]
        atoms = [primary.atom(row) for row in primary.cif_rows(text, "atom_site") if (primary.blank(row.get("pdbx_PDB_model_num")) or "1") == "1"]
        for region_id, region in configs.items():
            for chain in CHAINS[pdb]:
                scheme = {int(row["seq_id"]): row for row in scheme_rows if primary.blank(row.get("pdb_strand_id")) == chain}
                receptor = [a for a in atoms if a["group"] == "ATOM" and a["chain"] == chain and a["entity"] == "1"]
                for index, auth in enumerate(region["full_auth"]):
                    target_label = region["start_label"] + index
                    donor_label = expected_map[target_label]
                    require(donor_label is not None, f"{pdb} {chain} {auth}: fresh B map gap")
                    scheme_row = scheme[donor_label]
                    donor_auth = primary.blank(scheme_row.get("auth_seq_num")) or primary.blank(scheme_row.get("pdb_seq_num"))
                    ins = primary.blank(scheme_row.get("pdb_ins_code"))
                    resname = sequence[donor_label - 1]
                    group = other.selected(receptor, donor_auth, ins)
                    all_b = [a["b"] for a in group]
                    state_stats = {}
                    for state in sorted({a["alt"] for a in group}):
                        expected = primary.expected_state(group, resname, state, True)
                        positive_b = [a["b"] for a in expected["atoms"] if a["occ"] > 0]
                        state_stats[state or "blank"] = {
                            "B_factors_exact_all_records": expected["b"],
                            "B_factor_min_all_records": min(expected["b"], default=None),
                            "B_factor_max_all_records": max(expected["b"], default=None),
                            "B_factor_mean_positive_occupancy": sum(positive_b) / len(positive_b) if positive_b else None,
                        }
                    records[(region_id, pdb, chain, auth)] = {
                        "B_factors_exact_all_records": all_b,
                        "B_factor_min_all_records": min(all_b, default=None),
                        "B_factor_max_all_records": max(all_b, default=None),
                        "atoms_B_ge_80_all_records": sum(value >= 80 for value in all_b),
                        "per_separate_state_completeness": state_stats,
                    }
    require(len(records) == 440, f"fresh B-extrema record count drift: {len(records)}")
    return records


def csv_number(value: float | None) -> str:
    return "" if value is None else str(value)


def verify_canonical_csv_extrema(dossier: Path, fresh: dict[tuple[str, str, str, int], dict[str, Any]]) -> None:
    with (dossier / "residue_census.csv").open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    require(len(rows) == 440, "canonical B-extrema CSV row count drift")
    for row in rows:
        key = (row["region_id"], row["pdb_id"], row["chain"], int(row["target_auth_seq"]))
        expected = fresh[key]
        require(row["B_factor_min_all"] == csv_number(expected["B_factor_min_all_records"]), f"{key}: canonical fresh B minimum mismatch")
        require(row["B_factor_max_all"] == csv_number(expected["B_factor_max_all_records"]), f"{key}: canonical fresh B maximum mismatch")
        require(row["atoms_B_ge_80"] == str(expected["atoms_B_ge_80_all_records"]), f"{key}: canonical fresh B80 mismatch")
        expected_states = {state: stats["B_factors_exact_all_records"] for state, stats in expected["per_separate_state_completeness"].items()}
        require(json.loads(row["B_factors_by_state"]) == expected_states, f"{key}: canonical fresh per-state B values mismatch")
    with (dossier / "chain_census.csv").open(newline="", encoding="utf-8") as handle:
        chain_rows = list(csv.DictReader(handle))
    require(len(chain_rows) == 60, "canonical chain B-extrema row count drift")
    for row in chain_rows:
        core_b = [value for auth in REGIONS[row["region_id"]]["core_auth"] for value in fresh[(row["region_id"], row["pdb_id"], row["chain"], auth)]["B_factors_exact_all_records"]]
        require(row["core_B_factor_max"] == csv_number(max(core_b, default=None)), f"canonical fresh chain B maximum mismatch: {row['pdb_id']} {row['chain']} {row['region_id']}")
        require(row["core_atoms_B_ge_80"] == str(sum(value >= 80 for value in core_b)), f"canonical fresh chain B80 mismatch: {row['pdb_id']} {row['chain']} {row['region_id']}")


def verify_raw_evidence(raw: Path = DEFAULT_RAW) -> dict[str, Any]:
    raw = raw.resolve()
    manifests = verify_raw_manifests(raw)
    primary = verify_primary_region(raw)
    other = verify_other_regions(raw)
    mutations = load(raw / "results" / "other_bace2_gaps" / "mutation_test_results.json")
    require(mutations["case_count"] == mutations["passed_count"] == 7 and mutations["all_passed"], "preserved seven mutation outputs drift")
    retrieval = load(raw / "results" / "source_retrieval.json")
    require(retrieval["attempted_count"] == retrieval["successful_count"] == 11 and retrieval["failed_count"] == 0, "retrieval count drift")
    failures = load(raw / "logs" / "failure-disposition.json")
    require(failures["retrieval_failures"] == failures["entry_provenance_or_mapping_failures"] == failures["coordinate_analysis_failures"] == [] and len(failures["development_failures_resolved"]) == 3, "failure disposition drift")
    raw_hashes = {pdb: sha(raw / "sources" / f"{pdb}.cif") for pdb in PDBS}
    require(raw_hashes == primary["raw_mmcif_sha256"], "primary/actual raw hash mapping drift")
    return {
        "schema": "reversible-iris-color-change/bace2-donor-census-independent-verification/1",
        "ok": True, "parser": "two preserved standard-library mmCIF verifiers; primary output confined to a disposable results copy; generator never imported",
        "network_access": False, "online_source_revalidation": "not_run_in_offline_mode",
        "raw_mmcif_sha256": raw_hashes, **manifests,
        "entries_reparsed": 11, "receptor_chains_recomputed": 20,
        "chain_region_records_verified": 60, "target_chain_residues_recomputed": 440,
        "raw_residue_B_extrema_records_verified": 440,
        "raw_per_state_B_extrema_and_positive_occupancy_means_verified": True,
        "superseded_raw_verifier_versions_preserved": 2,
        "region_residue_counts": {"A175_A183_GSGT": 180, "A285_A288_NSET": 80, "A322_A330_MMGAGLNYE": 180},
        "classification_counts": EXPECTED_CLASSIFICATIONS,
        "primary_verification_sha256": sha(raw / "results" / "verification.json"),
        "two_region_verification_sha256": sha(raw / "results" / "other_bace2_gaps" / "verification.json"),
        "other_region_receipt": {key: value for key, value in other.items() if key != "verified_at_utc"},
        "preserved_mutation_cases_verified": 7, "source_substitutions": 0, "failures": [],
        "combined_experimental_Q9Y5Z0_entity_count": 19,
        "wave13_blockers_remaining": 19, "models_consumed_total": 10, "model_cap": 30, "models_remaining": 20,
        "eligible_states": 0, "docking_runs": 0, "candidate_promotions": 0,
        "new_models_predictions_refinement_coordinate_transfer_or_docking": 0,
        "next_modeling_scope": "not_authorized", "claim_boundaries_verified": True,
    }


def historical_paths(repo_root: Path) -> dict[str, Path]:
    return {name: repo_root / relative for name, relative in PRIOR_TREES.items()}


def validate_receipt_identity(receipt: dict[str, Any]) -> None:
    require(receipt.get("schema") == "reversible-iris-color-change/bace2-donor-census-receipt/1", "receipt schema drift")
    require(receipt.get("wave") == 17 and receipt.get("date") == "2026-12-18" and receipt.get("base_commit") == BASE_COMMIT and receipt.get("branch") == BRANCH and receipt.get("status") == STATUS, "stale receipt wave/date/identity/status drift")


def valid_accounting() -> dict[str, Any]:
    return {
        "new_experimental_entry_count": 11, "new_receptor_chain_count": 20,
        "chain_region_record_count": 60, "target_chain_residue_record_count": 440,
        "combined_experimental_Q9Y5Z0_entity_count": 19,
        "generated_model_count": 0, "new_prediction_count": 0, "coordinate_transfer_count": 0, "refinement_count": 0,
        "model_accounting": {"consumed_total": 10, "global_model_cap": 30, "remaining_global_cap": 20, "new_wave17_models": 0},
        "eligible_state_count": 0, "executable_planned_docking_run_count": 0, "actual_docking_run_count": 0,
        "docking_executed": False, "candidate_promotion_count": 0, "candidate_promotion_allowed": False,
        "donor_atoms_copied_to_target_count": 0, "native_contact_recovery_claimed": False,
        "acceptance_passed": False, "wave13_blockers_total": 19, "wave13_blockers_remaining": 19,
        "next_modeling_scope": "not_authorized", "biological_or_docking_advancement_claimed": False,
    }


def validate_receipt_accounting(receipt: dict[str, Any]) -> None:
    expected = valid_accounting()
    for key, value in expected.items():
        require(receipt.get(key) == value, f"receipt count/cap/claim accounting drift: {key}")
    require(receipt.get("previous_A175_A183_files_verified") == 60 and receipt.get("two_region_additive_files_verified") == 39 and receipt.get("original_raw_evidence_files_verified_including_manifests") == 101 and receipt.get("additive_rereview_correction_files") == 4 and receipt.get("raw_manifest_count_including_manifests") == 105, "receipt raw preservation accounting drift")
    require(receipt.get("redocking_gates") == {"same_frame_symmetry_aware_exact_mapped_native_heavy_atom_RMSD_max_angstrom": 2.0, "alignment_allowed": False, "reference_substitution_allowed": False, "seed_relaxation_allowed": False, "all_required_native_catalytic_contacts_both_targets": True, "every_seed": [20261215, 20261216, 20261217, 20261218], "affinity_score_is_pose_validation": False, "passed": False}, "receipt redocking gates drift")
    require(receipt.get("unified_wave_accounting") == {"additive_wave17_donor_census_receipt": True, "included_in_unified_numerical_wave_count": False, "existing_unified_counts_expected": {"runs": 14, "outputs": 85, "tracked_input_pins": 21}, "unified_wave_receipt_counts_modified": False}, "receipt unified accounting drift")


def assert_report_bytes(data: bytes) -> None:
    require(valid_hash(EXPECTED_REPORT_SHA256), "canonical report pin is not initialized")
    require(sha_bytes(data) == EXPECTED_REPORT_SHA256, "canonical report SHA-256 mismatch")


def run_mutation_tests(raw: Path = DEFAULT_RAW, repo_root: Path = REPO_ROOT) -> dict[str, Any]:
    raw = raw.resolve()
    repo_root = repo_root.resolve()
    with tempfile.TemporaryDirectory(prefix="wave17-mutations-") as temporary:
        copied = Path(temporary) / "raw"
        shutil.copytree(raw, copied)
        env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONNOUSERSITE="1", PYTHONPATH="")
        command = [sys.executable, "-B", str(copied / "scripts" / "other_bace2_gaps" / "mutation_test_other_bace2_gaps.py")]
        completed = subprocess.run(command, cwd=copied, env=env, capture_output=True, text=True, check=False)
        require(completed.returncode == 0, f"preserved mutation harness failed: {completed.stderr.strip()}")
        preserved = load(copied / "results" / "other_bace2_gaps" / "mutation_test_results.json")
        require(preserved["case_count"] == preserved["passed_count"] == 7 and preserved["all_passed"], "preserved mutation harness count drift")
        cases = list(preserved["cases"])
        extra: list[dict[str, Any]] = []

        b_raw = Path(temporary) / "b-extrema-rehashed-raw"
        shutil.copytree(raw, b_raw)
        ledger_path = b_raw / "results" / "review_ledger.json"
        ledger = load(ledger_path)
        row = next(row for row in ledger["chain_coverage"] if row["pdb_id"] == "2EWY" and row["chain"] == "A")
        residue = row["target_residues"]["175"]
        residue["B_factor_min_all_records"] = -1.0
        residue["B_factor_max_all_records"] = -2.0
        ledger_path.write_text(json.dumps(ledger, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        primary_manifest_path = b_raw / "results" / "evidence_manifest.json"
        primary_manifest = load(primary_manifest_path)
        for item in primary_manifest["files"]:
            if item["path"] == "results/review_ledger.json":
                item.update(meta(ledger_path))
        primary_manifest_path.write_text(json.dumps(primary_manifest, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        additive_manifest_path = b_raw / "results" / "other_bace2_gaps" / "evidence_manifest.json"
        additive_manifest = load(additive_manifest_path)
        for item in additive_manifest["previous_files"]:
            if item["path"] == "results/review_ledger.json":
                item.update(meta(ledger_path))
        additive_manifest_path.write_text(json.dumps(additive_manifest, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        integrity_path = b_raw / "results" / "other_bace2_gaps" / "source_integrity.json"
        integrity = load(integrity_path)
        integrity["previous_manifest_sha256"] = sha(primary_manifest_path)
        integrity["previous_file_hashes"]["results/review_ledger.json"] = meta(ledger_path)
        integrity_path.write_text(json.dumps(integrity, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        for item in additive_manifest["additive_files"]:
            if item["path"] == "results/other_bace2_gaps/source_integrity.json":
                item.update(meta(integrity_path))
        additive_manifest_path.write_text(json.dumps(additive_manifest, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        correction_path = b_raw / "corrections" / "b-extrema-rereview-2026-12-18.json"
        correction = load(correction_path)
        correction["original_manifests"]["results/evidence_manifest.json"] = meta(primary_manifest_path)
        correction["original_manifests"]["results/other_bace2_gaps/evidence_manifest.json"] = meta(additive_manifest_path)
        correction["preserved_scientific_ledgers"]["results/review_ledger.json"] = meta(ledger_path)
        correction_path.write_text(json.dumps(correction, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        current_manifest_path = b_raw / "corrections" / "b-extrema-rereview-manifest.json"
        current_manifest = load(current_manifest_path)
        changed = {
            "results/review_ledger.json": ledger_path,
            "results/evidence_manifest.json": primary_manifest_path,
            "results/other_bace2_gaps/evidence_manifest.json": additive_manifest_path,
            "results/other_bace2_gaps/source_integrity.json": integrity_path,
            "corrections/b-extrema-rereview-2026-12-18.json": correction_path,
        }
        for item in current_manifest["files"]:
            if item["path"] in changed:
                item.update(meta(changed[item["path"]]))
        current_manifest_path.write_text(json.dumps(current_manifest, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        try:
            verify_raw_evidence(b_raw)
            detected = False
            error = "internally rehashed B-extrema mutation was not detected"
        except ValueError as exc:
            detected = "B_factor_min_all_records recomputed from raw atoms" in str(exc)
            error = str(exc) if detected else "unexpected error: " + str(exc)
        require(detected, error)
        extra.append({"case": "B_extrema_only_with_internal_rehash", "detected": True, "verifier_error": "B_factor_min_all_records recomputed from raw atoms", "passed": True})

        source = copied / "sources" / "2EWY.cif"
        source.write_bytes(source.read_bytes() + b"\n# actual source-byte mutation\n")
        try:
            verify_raw_manifests(copied)
            detected = False
            error = "actual source-byte mutation was not detected"
        except ValueError as exc:
            detected = "raw artifact hash/byte drift" in str(exc)
            error = str(exc) if detected else "unexpected error: " + str(exc)
        require(detected, error)
        extra.append({"case": "raw_source_byte_change", "detected": True, "verifier_error": "raw artifact hash/byte drift", "passed": True})

        (copied / "results" / "chain_coverage.csv").unlink()
        try:
            verify_raw_manifests(copied)
            detected = False
            error = "raw deletion was not detected"
        except (ValueError, FileNotFoundError) as exc:
            detected = isinstance(exc, FileNotFoundError) or "inventory drift" in str(exc) or "hash/byte drift" in str(exc)
            error = str(exc) if detected else "unexpected error: " + str(exc)
        require(detected, error)
        extra.append({"case": "raw_artifact_deletion", "detected": True, "verifier_error": "raw evidence exact inventory drift", "passed": True})

    semantic_cases = [
        ("stale_receipt", "date", "2026-12-17", "stale receipt wave/date/identity/status drift"),
        ("contradictory_receipt", "models_remaining", 0, "receipt count/cap/claim accounting drift"),
    ]
    for name, key, value, expected_error in semantic_cases:
        if name == "stale_receipt":
            baseline = {"schema": "reversible-iris-color-change/bace2-donor-census-receipt/1", "wave": 17, "date": "2026-12-18", "base_commit": BASE_COMMIT, "branch": BRANCH, "status": STATUS}
            baseline[key] = value
            try:
                validate_receipt_identity(baseline)
                detected = False
            except ValueError as exc:
                detected = expected_error in str(exc)
        else:
            baseline = valid_accounting()
            baseline["model_accounting"] = dict(baseline["model_accounting"], remaining_global_cap=value)
            try:
                validate_receipt_accounting(baseline)
                detected = False
            except ValueError as exc:
                detected = expected_error in str(exc)
        require(detected, f"{name} was not detected")
        extra.append({"case": name, "detected": True, "verifier_error": expected_error, "passed": True})
    try:
        assert_report_bytes(b"tampered canonical report\n")
        detected = False
    except ValueError as exc:
        detected = "canonical report" in str(exc)
    require(detected, "report tampering was not detected")
    extra.append({"case": "report_tampering", "detected": True, "verifier_error": "canonical report SHA-256 mismatch", "passed": True})
    cases.extend(extra)
    require(len(cases) == 13 and all(row["passed"] for row in cases), "13-case mutation partition drift")
    return {
        "schema": "reversible-iris-color-change/bace2-donor-census-mutation-tests/1",
        "baseline_verification_ok": True, "case_count": 13, "passed_count": 13, "all_passed": True,
        "cases": cases, "temporary_mutated_dossiers_retained": False,
        "raw_sources_modified": False, "historical_artifacts_modified": False,
        "required_mutation_coverage": ["swapped_residues", "missing_atoms", "zero_occupancy", "altloc_union", "wrong_mapping", "source_hash_change", "raw_source_byte_change", "omitted_chain", "stale_receipt", "contradictory_receipt", "report_tampering", "raw_artifact_deletion", "B_extrema_only_with_internal_rehash"],
    }


def validate_public_integration(repo_root: Path, expected_receipt_sha256: str) -> None:
    root_readme = (repo_root / "README.md").read_text(encoding="utf-8")
    analysis_readme = (repo_root / "analysis" / "README.md").read_text(encoding="utf-8")
    workflow = (repo_root / ".github" / "workflows" / "bace2-donor-census.yml").read_text(encoding="utf-8")
    unified = (repo_root / "analysis" / "verify_wave_receipts.py").read_text(encoding="utf-8")
    require("(analysis/bace2-donor-census-run-2026-12-18/BACE2_DONOR_CENSUS.md)" in root_readme and "Wave17 donor-census lane" in root_readme, "root README Wave17 integration drift")
    require("(bace2-donor-census-run-2026-12-18/BACE2_DONOR_CENSUS.md)" in analysis_readme and "Wave17 donor-census lane" in analysis_readme and "analysis.test_bace2_donor_census" in analysis_readme and expected_receipt_sha256 in analysis_readme, "analysis README Wave17 integration/pin drift")
    require(workflow.count("run: python -m pip install numpy rdkit") == 1 and workflow.count('run: python -B -c "import rdkit; from rdkit import Chem; from rdkit.Chem import inchi; print(rdkit.__version__)"') == 1, "CI NumPy/RDKit dependency declarations drift")
    require(workflow.count(f"run: python -B analysis/verify_bace2_donor_census.py --offline --receipt-sha256 {expected_receipt_sha256} --json") == 1, "CI offline verifier/receipt pin drift")
    require(workflow.count("run: python -B -m unittest discover -s analysis -p 'test_bace2_donor_census.py' -v") == 1, "CI focused-test lane drift")
    require(workflow.index("run: python -m pip install numpy rdkit") < workflow.index("run: python -B -m unittest discover -s analysis -p 'test_bace2_donor_census.py' -v"), "CI dependencies must precede focused tests")
    require(workflow.count("run: python -B analysis/verify_wave_receipts.py --check-explorer --json") == 1 and workflow.count("run: python -B -m unittest discover -s analysis -p 'test_verify_wave_receipts.py' -v") == 1, "CI unified lanes drift")
    require(f"branches: [main, {BRANCH}]" in workflow and "PENDING" not in workflow, "CI branch/pending drift")
    require('"run": "bace2-donor-census-run-2026-12-18"' in unified and '"verifier": "verify_bace2_donor_census.py"' in unified and expected_receipt_sha256 in unified, "unified Wave17 integration/pin drift")


def verify_online_sources(raw: Path) -> dict[str, Any]:
    class NoRedirect(urllib.request.HTTPRedirectHandler):
        def redirect_request(self, req, fp, code, msg, headers, newurl):
            raise ValueError(f"redirect forbidden during online source verification: {code}")

    opener = urllib.request.build_opener(NoRedirect)
    verified = {}
    for pdb in PDBS:
        path = raw / "sources" / f"{pdb}.cif"
        expected = meta(path)
        url = f"https://files.rcsb.org/download/{pdb}.cif"
        request = urllib.request.Request(url, headers={"User-Agent": "wave17-bace2-donor-census-verifier/1.0", "Accept": "text/plain"})
        with opener.open(request, timeout=45) as response:
            require(response.status == 200 and response.geturl() == url, f"{pdb}: online status/effective URL drift")
            data = response.read(expected["bytes"] + 1)
            require(len(data) == expected["bytes"] and sha_bytes(data) == expected["sha256"], f"{pdb}: online raw byte/hash drift")
        verified[pdb] = expected
    return {"online_entries_revalidated": 11, "online_raw_mmcif_sha256": verified, "online_redirects": 0, "online_source_substitutions": 0}


@contextlib.contextmanager
def offline_network_guard():
    def forbidden(*args, **kwargs):
        raise ValueError("offline verifier attempted network access")
    original_socket, original_create = socket.socket, socket.create_connection
    socket.socket = forbidden
    socket.create_connection = forbidden
    try:
        yield
    finally:
        socket.socket, socket.create_connection = original_socket, original_create


def verify_dossier(dossier: Path = DEFAULT_DOSSIER, repo_root: Path = REPO_ROOT, raw: Path | None = None, expected_receipt_sha256: str | None = None, network_mode: str = "offline") -> dict[str, Any]:
    dossier, repo_root = dossier.resolve(), repo_root.resolve()
    raw = (raw or repo_root / RAW_REL).resolve()
    require(network_mode in {"online", "offline"}, "network mode must be online or offline")
    require(expected_receipt_sha256 is not None and valid_hash(expected_receipt_sha256), "expected receipt SHA-256 must be 64 lowercase hexadecimal characters")
    receipt_path = dossier / "receipt.json"
    receipt_sha = sha(receipt_path)
    require(receipt_sha == expected_receipt_sha256, "receipt SHA-256 mismatch")
    receipt = load(receipt_path)
    validate_receipt_identity(receipt)
    validate_receipt_accounting(receipt)
    actual = {path.relative_to(dossier).as_posix() for path in dossier.rglob("*") if path.is_file() and path != receipt_path}
    require(actual == GENERATED_FILES == set(OUTPUT_SHA256), "verifier-owned canonical output inventory/pin drift")
    require(receipt["expected_file_inventory"] == sorted(actual) and set(receipt["outputs"]) == actual, "receipt canonical inventory drift")
    for relative in sorted(actual):
        path = dossier / relative
        require(path.is_file() and path.stat().st_size > 0 and receipt["outputs"][relative] == meta(path), f"missing/empty/hash-drift output: {relative}")
        require(sha(path) == OUTPUT_SHA256[relative], f"independent canonical output pin mismatch: {relative}")
    require(set(receipt["analysis_sources"]) == SOURCE_SCRIPTS, "analysis source inventory drift")
    for relative, digest in receipt["analysis_sources"].items():
        require(valid_hash(digest) and sha(repo_root / relative) == digest, f"analysis source hash drift: {relative}")
    assert_report_bytes((dossier / "BACE2_DONOR_CENSUS.md").read_bytes())
    validate_public_integration(repo_root, expected_receipt_sha256)
    for relative in sorted(actual):
        if relative.endswith(".json") or relative.endswith(".log"):
            load(dossier / relative)
    with offline_network_guard() if network_mode == "offline" else contextlib.nullcontext():
        raw_verification = verify_raw_evidence(raw)
        require(load(dossier / "verification" / "independent_verification.json") == raw_verification, "independent verification output drift")
        fresh = fresh_residue_extrema(raw)
        verify_canonical_csv_extrema(dossier, fresh)
        historical = load(dossier / "historical_preservation.json")
        require(receipt["historical_preservation"] == historical and receipt["raw_tree"] == historical["new_raw_tree"] == tree_record(raw), "historical/raw tree receipt drift")
        require(historical["previous_A175_A183_file_count"] == 60 and historical["two_region_additive_source_file_count"] == 39 and historical["original_raw_file_count_including_manifests"] == 101 and historical["additive_rereview_correction_file_count"] == 4 and historical["raw_manifest_count_including_manifests"] == 105, "historical raw count drift")
        require(historical["prior_trees"] == {name: tree_record(path) for name, path in historical_paths(repo_root).items()}, "prior evidence tree preservation drift")
        for name, relative in PRIOR_RECEIPTS.items():
            require(historical["prior_receipt_sha256"][name] == PINS[name] and sha(repo_root / relative) == PINS[name], f"prior receipt pin drift: {name}")
        cap = load(repo_root / PRIOR_RECEIPTS["wave16_receipt"])["cap_accounting"]
        require(cap["consumed_total"] == 10 and cap["remaining_global_cap"] == 20 and cap["global_model_cap"] == 30, "live Wave16 cap accounting drift")
    summary = load(dossier / "census_summary.json")
    require(summary["classification_counts"] == EXPECTED_CLASSIFICATIONS and summary["chain_region_record_count"] == 60 and summary["target_chain_residue_record_count"] == 440 and summary["combined_experimental_Q9Y5Z0_entity_count"] == 19, "canonical census summary drift")
    manifest = load(dossier / "run_manifest.json")
    for key, value in valid_accounting().items():
        if key in manifest:
            require(manifest[key] == value, f"manifest accounting drift: {key}")
    entities = load(dossier / "experimental_entity_census.json")
    require(len(entities["experimental_entries"]) == 19 and len(entities["predicted_not_experimental"]) == 1, "experimental/predicted entity inventory drift")
    af = entities["predicted_not_experimental"][0]
    require(af["model_id"] == "AF-Q9Y5Z0-F1" and af["version"] == 6 and af["classification"] == "predicted_not_experimental" and not af["donor"] and not af["coordinates_included"] and not af["counted_in_19_experimental_entities"], "AlphaFold metadata/donor boundary drift")
    sources = load(dossier / "source_provenance.json")
    require(set(sources["structures"]) == set(PDBS) and sources["raw_mmcif_file_count"] == 11, "canonical source scope drift")
    state = load(dossier / "state_context_inventory.json")
    require(set(state["entry_inventories"]) == set(PDBS) and not state["water_state_coherence_established"] and not state["transferability_established"], "state-context scope/boundary drift")
    with (dossier / "chain_census.csv").open(newline="", encoding="utf-8") as handle:
        chain_rows = list(csv.DictReader(handle))
    require(len(chain_rows) == 60 and {(row["pdb_id"], row["chain"]) for row in chain_rows} == {(pdb, chain) for pdb in PDBS for chain in CHAINS[pdb]}, "canonical chain CSV scope drift")
    require({region: dict(Counter(row["classification"] for row in chain_rows if row["region_id"] == region)) for region in REGIONS} == EXPECTED_CLASSIFICATIONS, "canonical chain CSV classification drift")
    with (dossier / "residue_census.csv").open(newline="", encoding="utf-8") as handle:
        residue_rows = list(csv.DictReader(handle))
    expected_residues = {(pdb, chain, region, str(number)) for pdb in PDBS for chain in CHAINS[pdb] for region, spec in REGIONS.items() for number in spec["full_auth"]}
    require(len(residue_rows) == 440 and {(row["pdb_id"], row["chain"], row["region_id"], row["target_auth_seq"]) for row in residue_rows} == expected_residues, "canonical residue CSV scope drift")
    mutations = load(dossier / "verification" / "mutation_results.json")
    require(mutations["case_count"] == mutations["passed_count"] == 13 and mutations["all_passed"] and len(mutations["cases"]) == 13 and all(row["passed"] for row in mutations["cases"]), "canonical mutation output drift")
    result = {
        "ok": True, "receipt_sha256": receipt_sha, "status": STATUS, "network_mode": network_mode,
        "repo_root": str(repo_root), "dossier_root": str(dossier), "raw_root": str(raw),
        "entries_reparsed": 11, "receptor_chains_recomputed": 20, "chain_region_records_verified": 60,
        "target_chain_residues_recomputed": 440, "combined_experimental_Q9Y5Z0_entities": 19,
        "previous_A175_A183_files_verified": 60, "two_region_additive_files_verified": 39,
        "original_raw_evidence_files_verified_including_manifests": 101,
        "additive_rereview_correction_files": 4,
        "raw_evidence_files_verified_including_manifests": 105, "canonical_files_verified": len(actual) + 1,
        "canonical_residue_B_extrema_records_verified": 440,
        "canonical_chain_B_extrema_records_verified": 60,
        "mutation_cases_documented": 13, "wave13_blockers_remaining": 19,
        "models_consumed_total": 10, "model_cap": 30, "models_remaining": 20,
        "generated_models": 0, "eligible_states": 0, "docking_runs": 0, "candidate_promotions": 0,
        "next_modeling_scope": "not_authorized",
    }
    if network_mode == "online":
        result.update(verify_online_sources(raw))
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dossier", type=Path, default=DEFAULT_DOSSIER)
    parser.add_argument("--repo-root", type=Path, default=REPO_ROOT)
    parser.add_argument("--raw", type=Path)
    parser.add_argument("--receipt-sha256", required=True)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--online", action="store_true")
    mode.add_argument("--offline", action="store_true")
    parser.add_argument("--mutation-tests", action="store_true")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()
    network_mode = "online" if args.online else "offline"
    result = verify_dossier(args.dossier, args.repo_root, args.raw, args.receipt_sha256, network_mode)
    if args.mutation_tests:
        require(not args.online, "mutation harness is offline-only")
        result["mutation_tests"] = run_mutation_tests((args.raw or args.repo_root / RAW_REL).resolve(), args.repo_root.resolve())
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
