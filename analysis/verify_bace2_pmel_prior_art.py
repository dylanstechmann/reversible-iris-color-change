#!/usr/bin/env python3
"""Offline stdlib verifier for the additive Wave 24 BACE2/PMEL prior-art dossier."""
from __future__ import annotations

import argparse
import copy
import csv
import hashlib
import io
import json
import re
import shutil
import tempfile
from pathlib import Path, PurePosixPath
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
POLICY_REL = "analysis/bace2_pmel_prior_art_policy.json"
BUILDER_REL = "analysis/build_bace2_pmel_prior_art.py"
DOSSIER_REL = "research/bace2-pmel-prior-art-2026-12-22"
RECEIPT_FILE = "receipt.json"

TRUSTED_POLICY_SHA256 = "0cddf17ad14a88c0fbfcfa529aa1ee427951c0d95a1dce630b50be913ffcb5e7"
TRUSTED_RECEIPT_SHA256 = "3d5c1261c53d7957192b0e461bd095068497e8b26a5a4d89af334b015ba7fbae"

DATE = "2026-12-22"
BRANCH = "wave24-bace2-pmel-prior-art-2026-12-22"
BASE_COMMIT = "356da59dd436ed6db70d7f212fe6465d035e9164"
STATUS = "BACE2_PMEL_PRIOR_ART_REVIEWED_NO_NEW_EXPERIMENTS"
POLICY_SCHEMA = "reversible-iris-color-change/bace2-pmel-prior-art-policy/1"
RECEIPT_SCHEMA = "reversible-iris-color-change/bace2-pmel-prior-art-receipt/1"
SEARCH_LOG_SCHEMA = "reversible-iris-color-change/bace2-pmel-prior-art-search-log/1"

PAYLOAD_FILES = (
    "exact-compounds.json",
    "mechanism.json",
    "ocular-clinical.json",
    "alternatives.json",
    "patents-trials.json",
    "validation.json",
)
ARTIFACT_FILES = (
    "PRIOR_ART_REVIEW.md",
    "evidence_ledger.csv",
    "outcome_matrix.csv",
    "search_log.json",
)
LEDGER_COLUMNS = [
    "source_id", "title", "year", "identifiers", "url", "alternate_urls",
    "source_type", "evidence_type", "quality", "quality_grade", "model_n",
    "route_dose_duration", "measured_outcome", "iris_specificity", "reversibility",
    "ocular_safety", "limitations", "supporting_quote", "workstreams",
]
OUTCOME_COLUMNS = [
    "approach_or_compound", "genetic_evidence", "adult_pharmacologic_evidence",
    "human_evidence", "iris_outcome", "recovery", "safety", "key_source_ids",
]
DOI_DISPLAY = {
    "10.1056/nejmoa1706441": "10.1056/NEJMoa1706441",
    "10.1056/nejmoa1812840": "10.1056/NEJMoa1812840",
    "10.3233/jad-200735": "10.3233/JAD-200735",
    "10.1172/jci170550": "10.1172/JCI170550",
}
CLAIM_FLAGS = {
    "direct_genetic_mouse_iris_evidence": True,
    "adult_pharmacologic_iris_lightening_found": False,
    "reported_human_bace_iris_outcome_found": False,
    "iris_reversibility_found": False,
    "new_experiments": 0,
    "purchases": 0,
    "animal_work": 0,
}
CLAIM_FLAG_DEFINITIONS = {
    "direct_genetic_mouse_iris_evidence": "Direct mouse genetic iris/ciliary-body melanin histology exists (bace2-/-); not an adult pharmacologic result.",
    "adult_pharmacologic_iris_lightening_found": "No adult pharmacologic BACE2/PMEL/BACE-inhibitor iris lightening was found; six-week adult NB-360 did not change uveal melanin.",
    "reported_human_bace_iris_outcome_found": "No reported human iris-color or iris-melanin outcome for a BACE2/PMEL/BACE-inhibitor exposure; excludes prostaglandin-induced darkening and PMEL pigment-dispersion/pigmentary-glaucoma disease phenotypes.",
    "iris_reversibility_found": "No iris-specific post-treatment recovery/washout result for BACE2/PMEL/BACE-inhibitor lightening; hair, skin, melanoma-cell, and ex-vivo image changes are separate.",
    "new_experiments": "No new experiments were run in this review wave.",
    "purchases": "No purchases were made in this review wave.",
    "animal_work": "No animal work was performed in this review wave.",
}
EXPECTED_WORKSTREAM_COUNTS = {
    "exact-compounds": {"calls": 5, "numResults": 50, "record_rows": 12},
    "mechanism": {"calls": 5, "numResults": 50, "record_rows": 12},
    "ocular-clinical": {"calls": 5, "numResults": 50, "record_rows": 18},
    "alternatives": {"calls": 5, "numResults": 50, "record_rows": 19},
    "patents-trials": {"calls": 5, "numResults": 40, "record_rows": 13},
    "validation": {"calls": 6, "numResults": 40, "record_rows": 6},
}
EXPECTED_COUNTS = {
    "total_exa_calls": 31,
    "total_numResults": 280,
    "raw_record_rows": 80,
    "unique_canonical_sources": 54,
    "duplicate_rows_removed": 26,
    "excluded_low_quality_or_off_topic": 3,
    "unique_retained_evidence_records": 51,
    "ledger_rows": 51,
    "outcome_matrix_rows": 20,
    "payload_files": 6,
}
EXPECTED_EXCLUDED = {
    "patent:US20110280909A1": "low_quality_prophetic_anecdotal_no_measured_endpoint",
    "doi:10.1002/alz.14237": "off_topic_no_pigment_or_ocular_endpoint",
    "pmid:31670965": "generic_non_BACE_specific_melanin_binding_context",
}
EXPECTED_HISTORICAL = {
    "wave22_receipt": "analysis/bace-compound-triage-run-2026-12-22/receipt.json",
    "wave22_receipt_sha256": "725611cdfb84abab3464f309e59eaa69efb206ac4e75f3bc3dc064c864ef92fc",
    "wave23_receipt": "analysis/bace-assay-readiness-run-2026-12-22/receipt.json",
    "wave23_receipt_sha256": "f803cfe667f20c0026d3237c360ac9b8f5d502c592091a9c7ec0add85f1a2182",
    "unified_historical_counts": {"runs": 14, "outputs": 85, "tracked_input_pins": 21},
}


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def strict_json_load(path: Path) -> Any:
    text = path.read_text(encoding="utf-8")

    def pairs_hook(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        result: dict[str, Any] = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(f"duplicate JSON key {key!r} in {path}")
            result[key] = value
        return result

    def reject_constant(value: str) -> Any:
        raise ValueError(f"non-finite JSON constant {value!r} in {path}")

    return json.loads(text, object_pairs_hook=pairs_hook, parse_constant=reject_constant)


def is_sha256(value: Any) -> bool:
    return isinstance(value, str) and bool(re.fullmatch(r"[0-9a-f]{64}", value))


def is_int(value: Any) -> bool:
    return type(value) is int


def strict_int_equal(value: Any, expected: int) -> bool:
    return is_int(value) and value == expected


def strict_count_map_equal(actual: Any, expected: dict[str, int]) -> bool:
    if not isinstance(actual, dict):
        return False
    if set(actual) != set(expected):
        return False
    return all(strict_int_equal(actual[key], expected[key]) for key in expected)


def strict_flag_map_equal(actual: Any, expected: dict[str, Any]) -> bool:
    if not isinstance(actual, dict) or set(actual) != set(expected):
        return False
    for key, value in expected.items():
        if isinstance(value, bool):
            if type(actual[key]) is not bool or actual[key] is not value:
                return False
        elif is_int(value):
            if not strict_int_equal(actual[key], value):
                return False
        elif actual[key] != value:
            return False
    return True


def validate_rel_path(value: Any) -> str | None:
    if not isinstance(value, str) or not value:
        return "path must be a non-empty string"
    if value.startswith("/") or "\\" in value or re.match(r"^[A-Za-z]:", value):
        return f"non-relative path {value!r}"
    pure = PurePosixPath(value)
    if any(part in ("", ".", "..") for part in pure.parts):
        return f"unsafe path component in {value!r}"
    if pure.as_posix() != value:
        return f"non-normalized path {value!r}"
    return None


def ensure_within(base: Path, relative: str) -> Path | None:
    error = validate_rel_path(relative)
    if error:
        return None
    base_resolved = base.resolve()
    candidate = (base / relative).resolve()
    try:
        candidate.relative_to(base_resolved)
    except ValueError:
        return None
    return candidate


def normalize_doi(doi: str) -> str:
    cleaned = doi.strip().rstrip(").,;")
    return DOI_DISPLAY.get(cleaned.lower(), cleaned)


def extract_ids(record: dict[str, Any]) -> dict[str, list[str]]:
    dois: list[str] = []
    pmids: list[str] = []
    pmcids: list[str] = []
    ncts: list[str] = []
    patents: list[str] = []
    eudracts: list[str] = []
    ids = record.get("ids")
    if isinstance(ids, dict):
        if ids.get("doi"):
            dois.append(normalize_doi(str(ids["doi"])))
        if ids.get("pmid"):
            match = re.search(r"\d+", str(ids["pmid"]))
            if match:
                pmids.append(match.group(0))
        if ids.get("pmcid"):
            match = re.search(r"PMC\d+", str(ids["pmcid"]))
            if match:
                pmcids.append(match.group(0))
        if ids.get("nct"):
            values = ids["nct"] if isinstance(ids["nct"], list) else [ids["nct"]]
            for value in values:
                ncts.extend(re.findall(r"NCT\d+", str(value)))
        if ids.get("eudract"):
            eudracts.append(str(ids["eudract"]).strip())
        for key in ("patent", "patents"):
            if ids.get(key):
                values = ids[key] if isinstance(ids[key], list) else [ids[key]]
                for value in values:
                    patents.extend(re.findall(r"US\d+[A-Z]\d+|US\d+A\d+", str(value)))
    texts: list[str] = []
    for key in ("ids", "doi_pmid", "doi_pmid_nct", "id", "url"):
        value = record.get(key)
        if isinstance(value, str):
            texts.append(value)
    combined = " ".join(texts)
    for value in re.findall(r"10\.\d{4,9}/[^\s;,|]+", combined):
        dois.append(normalize_doi(value))
    for match in re.finditer(r"(?i)PMID[:\s]*(\d+)", combined):
        pmids.append(match.group(1))
    for value in re.findall(r"PMC\d+", combined):
        pmcids.append(value)
    for value in re.findall(r"NCT\d+", combined):
        ncts.append(value)
    for value in re.findall(r"US\d+[A-Z]\d+|US\d+A\d+", combined):
        patents.append(value)
    for match in re.finditer(r"(?i)EudraCT[:\s]*([\d-]+)", combined):
        eudracts.append(match.group(1).strip())

    def unique(values: list[str]) -> list[str]:
        seen: set[str] = set()
        output: list[str] = []
        for value in values:
            if value and value not in seen:
                seen.add(value)
                output.append(value)
        return output

    return {
        "doi": unique(dois), "pmid": unique(pmids), "pmcid": unique(pmcids),
        "nct": unique(ncts), "patent": unique(patents), "eudract": unique(eudracts),
    }


def canonical_key(ids: dict[str, list[str]], url: str) -> str:
    if ids["doi"]:
        return "doi:" + ids["doi"][0].lower()
    if ids["pmid"]:
        return "pmid:" + ids["pmid"][0]
    if ids["nct"]:
        return "nct:" + ids["nct"][0].upper()
    if ids["patent"]:
        return "patent:" + ids["patent"][0].upper()
    if ids["eudract"]:
        return "eudract:" + ids["eudract"][0]
    return "url:" + url


def display_source_id(ids: dict[str, list[str]], url: str) -> str:
    if ids["doi"]:
        return "doi:" + ids["doi"][0]
    if ids["pmid"]:
        return "pmid:" + ids["pmid"][0]
    if ids["nct"]:
        return "nct:" + ids["nct"][0].upper()
    if ids["patent"]:
        return "patent:" + ids["patent"][0].upper()
    if ids["eudract"]:
        return "eudract:" + ids["eudract"][0]
    return "url:" + url


def extract_expected_calls(payloads: dict[str, dict[str, Any]]) -> list[dict[str, Any]]:
    shapes = {
        "exact-compounds": ("exact-compounds.json", "list"),
        "mechanism": ("mechanism.json", "mechanism"),
        "ocular-clinical": ("ocular-clinical.json", "list"),
        "alternatives": ("alternatives.json", "list"),
        "patents-trials": ("patents-trials.json", "patents"),
        "validation": ("validation.json", "list"),
    }
    expected: list[dict[str, Any]] = []
    global_index = 0
    for workstream, (filename, shape) in shapes.items():
        payload = payloads[filename]
        if shape == "mechanism":
            calls = payload["search_log"]["calls"]
        elif shape == "patents":
            calls = payload["search_log"]["web_search_exa_calls"]
        else:
            calls = payload["search_log"]
        for local_index, raw in enumerate(calls, start=1):
            global_index += 1
            expected.append({
                "global_call": global_index,
                "workstream": workstream,
                "local_call": raw.get("call", local_index),
                "query": raw["query"],
                "numResults": int(raw["numResults"]),
                "retrieval_date": DATE,
            })
    return expected


def expected_payload_analysis(payloads: dict[str, dict[str, Any]], excluded_keys: dict[str, str]) -> dict[str, Any]:
    groups: dict[str, set[str]] = {}
    raw_rows = 0
    workstream_rows: dict[str, int] = {}
    for name in PAYLOAD_FILES:
        workstream = name[:-5]
        payload = payloads[name]
        records = payload.get("records", payload.get("sources", []))
        workstream_rows[workstream] = len(records)
        raw_rows += len(records)
        for record in records:
            ids = extract_ids(record)
            key = canonical_key(ids, str(record.get("url", "")))
            source_id = display_source_id(ids, str(record.get("url", "")))
            groups.setdefault(key, set()).add(source_id)
    unique_count = len(groups)
    excluded_ids: list[str] = []
    retained_ids: list[str] = []
    for key, ids in groups.items():
        source_id = sorted(ids)[0]
        if key in excluded_keys:
            excluded_ids.append(source_id)
        else:
            retained_ids.append(source_id)
    return {
        "raw_rows": raw_rows,
        "workstream_rows": workstream_rows,
        "unique_count": unique_count,
        "excluded_ids": sorted(excluded_ids),
        "retained_ids": sorted(retained_ids),
        "duplicate_rows_removed": raw_rows - unique_count,
    }


def verify_receipt_and_artifacts(repo_root: Path, dossier: Path, policy: dict[str, Any], expected_receipt_sha: str | None, check_trusted_pins: bool = True) -> tuple[list[str], dict[str, Any]]:
    errors: list[str] = []
    result: dict[str, Any] = {"counts": {}, "checks": {}, "receipt_sha256": None}

    receipt_path = dossier / RECEIPT_FILE
    if not receipt_path.is_file():
        return [f"missing receipt: {RECEIPT_FILE}"], result
    try:
        receipt = strict_json_load(receipt_path)
    except Exception as exc:
        return [f"receipt JSON error: {exc}"], result
    if not isinstance(receipt, dict):
        return ["receipt is not a JSON object"], result
    receipt_sha = sha256_file(receipt_path)
    result["receipt_sha256"] = receipt_sha
    if expected_receipt_sha is not None and receipt_sha != expected_receipt_sha:
        errors.append(f"receipt SHA mismatch: {receipt_sha} != {expected_receipt_sha}")
    if check_trusted_pins and TRUSTED_RECEIPT_SHA256 != "0" * 64 and receipt_sha != TRUSTED_RECEIPT_SHA256:
        errors.append(f"trusted receipt SHA mismatch: {receipt_sha} != {TRUSTED_RECEIPT_SHA256}")

    expected_scalars = {
        "schema": RECEIPT_SCHEMA,
        "date": DATE,
        "branch": BRANCH,
        "base_commit": BASE_COMMIT,
        "status": STATUS,
    }
    for key, expected in expected_scalars.items():
        if receipt.get(key) != expected:
            errors.append(f"receipt {key}: {receipt.get(key)!r} != {expected!r}")
    if not strict_int_equal(receipt.get("wave"), 24):
        errors.append(f"receipt wave must be exact int 24: {receipt.get('wave')!r}")
    for key, expected in CLAIM_FLAGS.items():
        value = receipt.get(key)
        if key in ("new_experiments", "purchases", "animal_work"):
            if not is_int(value) or value != expected:
                errors.append(f"receipt {key}: {value!r} != {expected!r}")
        else:
            if type(value) is not bool or value is not expected:
                errors.append(f"receipt {key}: {value!r} != {expected!r}")
    if receipt.get("claim_flag_definitions") != CLAIM_FLAG_DEFINITIONS or policy.get("claim_flag_definitions") != CLAIM_FLAG_DEFINITIONS:
        errors.append("claim_flag_definitions mismatch between policy, receipt, or verifier")
    if policy.get("claim_flags") != CLAIM_FLAGS or not strict_flag_map_equal(policy.get("claim_flags"), CLAIM_FLAGS):
        errors.append("policy claim_flags mismatch")
    result["checks"]["claim_flags"] = not any("receipt " in e and any(flag in e for flag in CLAIM_FLAGS) for e in errors)

    policy_path = repo_root / POLICY_REL
    script_path = repo_root / BUILDER_REL
    if receipt.get("policy") != POLICY_REL:
        errors.append(f"receipt policy path mismatch: {receipt.get('policy')!r}")
    if receipt.get("script") != BUILDER_REL:
        errors.append(f"receipt script path mismatch: {receipt.get('script')!r}")
    if receipt.get("policy_sha256") != sha256_file(policy_path):
        errors.append("receipt policy_sha256 mismatch")
    if receipt.get("script_sha256") != sha256_file(script_path):
        errors.append("receipt script_sha256 mismatch")

    analysis_sources = receipt.get("analysis_sources")
    if not isinstance(analysis_sources, dict) or set(analysis_sources) != {POLICY_REL, BUILDER_REL}:
        errors.append("receipt analysis_sources keys mismatch")
    else:
        for rel, digest in analysis_sources.items():
            if validate_rel_path(rel):
                errors.append(f"receipt analysis_sources unsafe path: {rel!r}")
                continue
            path = repo_root / rel
            if not path.is_file() or sha256_file(path) != digest:
                errors.append(f"receipt analysis source hash mismatch: {rel}")

    historical = receipt.get("historical_preservation")
    if not isinstance(historical, dict):
        errors.append("receipt historical_preservation missing")
    else:
        for key in ("wave22_receipt", "wave22_receipt_sha256", "wave23_receipt", "wave23_receipt_sha256", "unified_historical_counts"):
            if historical.get(key) != EXPECTED_HISTORICAL[key]:
                errors.append(f"receipt historical_preservation.{key} mismatch")
        if historical.get("preserved_unchanged") is not True:
            errors.append("receipt historical_preservation.preserved_unchanged is not true")
        if historical.get("unified_counts_unchanged") is not True:
            errors.append("receipt historical_preservation.unified_counts_unchanged is not true")
        if not strict_count_map_equal(historical.get("unified_historical_counts"), {"runs": 14, "outputs": 85, "tracked_input_pins": 21}):
            errors.append("receipt historical unified counts must be exact ints")
        for key in ("wave22_receipt", "wave23_receipt"):
            rel = EXPECTED_HISTORICAL[key]
            digest = EXPECTED_HISTORICAL[key + "_sha256"]
            path = repo_root / rel
            if not path.is_file():
                errors.append(f"missing historical receipt: {rel}")
            elif sha256_file(path) != digest:
                errors.append(f"historical receipt changed: {rel}")
    result["checks"]["historical_preservation"] = not any("historical" in e for e in errors)

    outputs = receipt.get("outputs")
    payload_sources = receipt.get("payload_sources")
    if not isinstance(outputs, dict):
        errors.append("receipt outputs missing")
        outputs = {}
    if not isinstance(payload_sources, dict):
        errors.append("receipt payload_sources missing")
        payload_sources = {}
    if set(outputs) != set(ARTIFACT_FILES):
        errors.append(f"receipt outputs keys: {sorted(outputs)} != {sorted(ARTIFACT_FILES)}")
    expected_payload_paths = {f"payloads/{name}" for name in PAYLOAD_FILES}
    if set(payload_sources) != expected_payload_paths:
        errors.append(f"receipt payload_sources keys mismatch: {sorted(payload_sources)}")
    for rel, entry in list(outputs.items()) + list(payload_sources.items()):
        if validate_rel_path(rel):
            errors.append(f"unsafe path in receipt hash map: {rel!r}")
            continue
        if not isinstance(entry, dict) or not is_int(entry.get("bytes")) or not is_sha256(entry.get("sha256")):
            errors.append(f"malformed hash entry for {rel}")
            continue
        target = ensure_within(dossier, rel)
        if target is None or not target.is_file():
            errors.append(f"missing/unconfined artifact {rel}")
            continue
        if target.stat().st_size != entry["bytes"] or sha256_file(target) != entry["sha256"]:
            errors.append(f"hash/size mismatch for {rel}")

    source_manifest = receipt.get("source_manifest")
    if not isinstance(source_manifest, dict):
        errors.append("receipt source_manifest missing")
        source_manifest = {}
    if source_manifest.get("payload_files") != payload_sources:
        errors.append("receipt source_manifest.payload_files differs from payload_sources")
    expected_inventory = sorted(list(ARTIFACT_FILES) + [f"payloads/{name}" for name in PAYLOAD_FILES] + [RECEIPT_FILE])
    if receipt.get("expected_artifact_files") != sorted(ARTIFACT_FILES):
        errors.append("receipt expected_artifact_files mismatch")
    if receipt.get("expected_payload_files") != sorted(f"payloads/{name}" for name in PAYLOAD_FILES):
        errors.append("receipt expected_payload_files mismatch")
    if receipt.get("expected_file_inventory") != expected_inventory:
        errors.append("receipt expected_file_inventory mismatch")
    actual_files: list[str] = []
    for path in dossier.rglob("*"):
        if path.is_file():
            relative = path.relative_to(dossier).as_posix()
            if validate_rel_path(relative):
                errors.append(f"unsafe actual file path: {relative!r}")
            actual_files.append(relative)
    actual_files.sort()
    if actual_files != expected_inventory:
        errors.append(f"exact file inventory mismatch: actual={actual_files} expected={expected_inventory}")
    if not strict_int_equal(source_manifest.get("unique_canonical_sources"), EXPECTED_COUNTS["unique_canonical_sources"]):
        errors.append("receipt source_manifest unique count mismatch")
    if not strict_int_equal(source_manifest.get("unique_retained_evidence_records"), EXPECTED_COUNTS["unique_retained_evidence_records"]):
        errors.append("receipt source_manifest retained count mismatch")
    if source_manifest.get("retained_source_ids") != sorted(policy.get("expected_retained_source_ids", [])):
        errors.append("receipt source_manifest retained ids mismatch")
    if source_manifest.get("excluded_source_ids") != sorted(EXPECTED_EXCLUDED):
        errors.append("receipt source_manifest excluded ids mismatch")

    receipts_counts = receipt.get("counts")
    if not isinstance(receipts_counts, dict):
        errors.append("receipt counts missing")
        receipts_counts = {}
    for key, expected_value in EXPECTED_COUNTS.items():
        value = receipts_counts.get(key)
        if not strict_int_equal(value, expected_value):
            errors.append(f"receipt counts.{key} must be exact int {expected_value}: {value!r}")
    for key in ("new_experiments", "purchases", "animal_work"):
        value = receipts_counts.get(key)
        if not strict_int_equal(value, 0):
            errors.append(f"receipt counts.{key} must be exact int 0: {value!r}")

    deterministic = receipt.get("deterministic_regeneration")
    if not isinstance(deterministic, dict):
        errors.append("receipt deterministic_regeneration missing")
    else:
        if deterministic.get("enabled") is not True:
            errors.append("deterministic regeneration not enabled")
        if deterministic.get("no_wall_clock_or_environment_fields") is not True:
            errors.append("deterministic regeneration has wall-clock/environment flag")
        if BUILDER_REL not in str(deterministic.get("command", "")):
            errors.append("deterministic regeneration command does not reference builder")

    result["counts"] = receipts_counts
    result["checks"]["receipt_and_hashes"] = not errors
    return errors, result


def verify_search_log(dossier: Path, policy: dict[str, Any], payloads: dict[str, dict[str, Any]], expected_analysis: dict[str, Any]) -> tuple[list[str], dict[str, Any] | None]:
    errors: list[str] = []
    path = dossier / "search_log.json"
    if not path.is_file():
        return ["missing search_log.json"], None
    try:
        search_log = strict_json_load(path)
    except Exception as exc:
        return [f"search_log JSON error: {exc}"], None
    if not isinstance(search_log, dict):
        return ["search_log is not an object"], None
    if search_log.get("schema") != SEARCH_LOG_SCHEMA:
        errors.append("search_log schema mismatch")
    if search_log.get("date") != DATE or search_log.get("retrieval_date") != DATE:
        errors.append("search_log retrieval date mismatch")
    if not strict_int_equal(search_log.get("total_calls"), EXPECTED_COUNTS["total_exa_calls"]):
        errors.append(f"search_log total_calls must be exact int 31: {search_log.get('total_calls')!r}")
    if not strict_int_equal(search_log.get("total_numResults"), EXPECTED_COUNTS["total_numResults"]):
        errors.append(f"search_log total_numResults must be exact int 280: {search_log.get('total_numResults')!r}")
    calls = search_log.get("calls")
    if not isinstance(calls, list) or len(calls) != 31:
        errors.append(f"search_log calls count: {len(calls) if isinstance(calls, list) else 'invalid'}")
    else:
        expected_calls = extract_expected_calls(payloads)
        for index, (actual, expected) in enumerate(zip(calls, expected_calls), start=1):
            for key in ("workstream", "query", "retrieval_date"):
                if actual.get(key) != expected[key]:
                    errors.append(f"search_log call {index} {key} mismatch")
            for key in ("global_call", "local_call", "numResults"):
                if not strict_int_equal(actual.get(key), expected[key]):
                    errors.append(f"search_log call {index} {key} must be exact int {expected[key]}: {actual.get(key)!r}")
            if set(actual) - {"global_call", "workstream", "local_call", "query", "numResults", "retrieval_date", "returned", "retry", "focus", "angle", "role", "note", "results_returned", "kept_for_records", "outcome"}:
                errors.append(f"search_log call {index} has unexpected fields")
        if not strict_int_equal(sum(call.get("numResults", 0) for call in calls if is_int(call.get("numResults"))), 280):
            errors.append("search_log numResults sum must be exact int 280")

    works = search_log.get("workstreams")
    if not isinstance(works, dict) or set(works) != set(EXPECTED_WORKSTREAM_COUNTS):
        errors.append("search_log workstreams keys mismatch")
    else:
        for name, expected in EXPECTED_WORKSTREAM_COUNTS.items():
            entry = works.get(name)
            if not isinstance(entry, dict):
                errors.append(f"search_log workstream {name} malformed")
                continue
            for key, expected_value in (("call_count", expected["calls"]), ("numResults_sum", expected["numResults"]), ("record_rows", expected["record_rows"])):
                if not strict_int_equal(entry.get(key), expected_value):
                    errors.append(f"search_log workstream {name} {key} must be exact int {expected_value}: {entry.get(key)!r}")
            if entry.get("payload_file") != f"payloads/{name}.json":
                errors.append(f"search_log workstream {name} payload path mismatch")
            payload_path = dossier / entry.get("payload_file", "")
            if not payload_path.is_file() or entry.get("payload_sha256") != sha256_file(payload_path):
                errors.append(f"search_log workstream {name} payload hash mismatch")

    for section, keys in (("totals", {
        "total_exa_calls": 31, "requested_search_result_slots": 280, "raw_record_rows": 80,
        "unique_canonical_sources": 54, "duplicate_rows_removed": 26,
        "excluded_low_quality_or_off_topic": 3, "unique_retained_evidence_records": 51,
    }), ("counts", {
        "total_exa_calls": 31, "total_numResults": 280, "raw_record_rows": 80,
        "unique_canonical_sources": 54, "duplicate_rows_removed": 26,
        "excluded_source_count": 3, "retained_unique_sources": 51,
    })):
        block = search_log.get(section)
        if not isinstance(block, dict):
            errors.append(f"search_log {section} missing")
            continue
        for key, expected in keys.items():
            if not strict_int_equal(block.get(key), expected):
                errors.append(f"search_log {section}.{key} must be exact int {expected}: {block.get(key)!r}")

    dedupe = search_log.get("dedupe")
    if not isinstance(dedupe, dict):
        errors.append("search_log dedupe missing")
    else:
        for key, expected_value in (("raw_record_rows", 80), ("unique_canonical_sources", 54), ("duplicate_rows_removed", 26)):
            if not strict_int_equal(dedupe.get(key), expected_value):
                errors.append(f"search_log dedupe.{key} must be exact int {expected_value}: {dedupe.get(key)!r}")
        if dedupe.get("retained_source_ids") != expected_analysis["retained_ids"]:
            errors.append("search_log dedupe retained source ids mismatch")
        excluded_rows = dedupe.get("excluded_sources")
        if not isinstance(excluded_rows, list) or len(excluded_rows) != 3:
            errors.append("search_log excluded sources malformed")
        else:
            if sorted(row.get("source_id") for row in excluded_rows) != expected_analysis["excluded_ids"]:
                errors.append("search_log excluded source ids mismatch")
            for row in excluded_rows:
                if row.get("reason") != EXPECTED_EXCLUDED.get(row.get("canonical_key")):
                    errors.append(f"search_log exclusion reason mismatch for {row.get('source_id')}")
    filtering = search_log.get("filtering")
    if not isinstance(filtering, dict):
        errors.append("search_log filtering missing")
    else:
        for key, expected_value in (("excluded_count", 3), ("retained_unique_evidence_records", 51)):
            if not strict_int_equal(filtering.get(key), expected_value):
                errors.append(f"search_log filtering.{key} must be exact int {expected_value}: {filtering.get(key)!r}")
        if sorted(row.get("source_id") for row in filtering.get("excluded_sources", [])) != expected_analysis["excluded_ids"]:
            errors.append("search_log filtering excluded source ids mismatch")

    if expected_analysis["raw_rows"] != 80 or expected_analysis["unique_count"] != 54 or expected_analysis["workstream_rows"] != {name: EXPECTED_WORKSTREAM_COUNTS[name]["record_rows"] for name in EXPECTED_WORKSTREAM_COUNTS}:
        errors.append("independent payload analysis differs from expected raw/unique counts")
    if expected_analysis["duplicate_rows_removed"] != 26:
        errors.append("independent duplicate count differs from 26")
    if len(expected_analysis["retained_ids"]) != 51:
        errors.append("independent retained source count differs from 51")
    if sorted(policy.get("expected_retained_source_ids", [])) != expected_analysis["retained_ids"]:
        errors.append("policy expected retained source ids do not match payload analysis")
    if sorted(policy.get("excluded_sources", {})) != sorted(EXPECTED_EXCLUDED):
        errors.append("policy excluded source ids mismatch")
    return errors, search_log


def validate_ledger(dossier: Path, policy: dict[str, Any], expected_analysis: dict[str, Any]) -> tuple[list[str], list[dict[str, str]]]:
    errors: list[str] = []
    path = dossier / "evidence_ledger.csv"
    if not path.is_file():
        return ["missing evidence_ledger.csv"], []
    try:
        text = path.read_text(encoding="utf-8")
    except Exception as exc:
        return [f"ledger decode error: {exc}"], []
    if "\r" in text:
        errors.append("ledger must use LF line endings")
    handle = io.StringIO(text, newline="")
    reader = csv.DictReader(handle)
    if reader.fieldnames != LEDGER_COLUMNS:
        errors.append(f"ledger header mismatch: {reader.fieldnames}")
    rows: list[dict[str, str]] = []
    try:
        for row in reader:
            if None in row or any(value is None for value in row.values()):
                errors.append("ledger row has wrong column count")
                continue
            rows.append(row)
    except csv.Error as exc:
        errors.append(f"ledger CSV error: {exc}")
    if len(rows) != 51:
        errors.append(f"ledger row count: {len(rows)} != 51")
    ids = [row.get("source_id", "") for row in rows]
    if len(set(ids)) != len(ids):
        errors.append("ledger has duplicate source_id values")
    if sorted(ids) != expected_analysis["retained_ids"]:
        errors.append("ledger source ids do not match independently deduplicated retained ids")
    if sorted(ids) != sorted(policy.get("expected_retained_source_ids", [])):
        errors.append("ledger source ids do not match policy expected ids")

    id_pattern = re.compile(r"^(doi:10\.\d{4,9}/\S+|pmid:\d+|nct:NCT\d+|patent:US[0-9A-Z]+)$")
    for row in rows:
        source_id = row.get("source_id", "")
        if not id_pattern.match(source_id):
            errors.append(f"invalid source_id: {source_id!r}")
        for column in LEDGER_COLUMNS:
            value = row.get(column, "")
            if column != "alternate_urls" and not str(value).strip():
                errors.append(f"empty ledger field: {source_id} {column}")
            if "\n" in str(value) or "\r" in str(value):
                errors.append(f"newline in ledger field: {source_id} {column}")
        if not str(row.get("url", "")).startswith("https://"):
            errors.append(f"non-HTTPS ledger URL: {source_id}")
        if "\n" in str(row.get("supporting_quote", "")):
            errors.append(f"long/newline quote: {source_id}")
        identifiers = row.get("identifiers", "")
        if source_id.startswith("doi:"):
            if "DOI:" + source_id[4:] not in identifiers:
                errors.append(f"ledger identifiers missing DOI for {source_id}")
            if row.get("url") != "https://doi.org/" + source_id[4:]:
                errors.append(f"ledger DOI URL mismatch for {source_id}")
        elif source_id.startswith("pmid:"):
            if "PMID:" + source_id[5:] not in identifiers:
                errors.append(f"ledger identifiers missing PMID for {source_id}")
            if row.get("url") != f"https://pubmed.ncbi.nlm.nih.gov/{source_id[5:]}/":
                errors.append(f"ledger PMID URL mismatch for {source_id}")
        elif source_id.startswith("nct:"):
            if "NCT:" + source_id[4:] not in identifiers:
                errors.append(f"ledger identifiers missing NCT for {source_id}")
        elif source_id.startswith("patent:"):
            if "Patent:" + source_id[7:].upper() not in identifiers:
                errors.append(f"ledger identifiers missing patent for {source_id}")

    rows_by_id = {row["source_id"]: row for row in rows}
    decisive = policy.get("decisive_sources")
    if not isinstance(decisive, dict) or not decisive:
        errors.append("policy decisive_sources missing")
    else:
        for source_id, requirements in decisive.items():
            if source_id not in rows_by_id:
                errors.append(f"decisive source missing from ledger: {source_id}")
                continue
            row = rows_by_id[source_id]
            for identifier in requirements.get("identifiers", []):
                if identifier not in row.get("identifiers", ""):
                    errors.append(f"decisive identifier missing: {source_id} {identifier}")
            for field, requirement_key in (
                ("supporting_quote", "quote_fragments"),
                ("measured_outcome", "outcome_fragments"),
                ("iris_specificity", "iris_fragments"),
                ("reversibility", "reversibility_fragments"),
                ("limitations", "limitation_fragments"),
                ("ocular_safety", "ocular_safety_fragments"),
                ("model_n", "model_fragments"),
                ("route_dose_duration", "route_fragments"),
            ):
                for fragment in requirements.get(requirement_key, []):
                    if fragment not in row.get(field, ""):
                        errors.append(f"decisive {field} fragment missing: {source_id} {fragment!r}")
    return errors, rows


def validate_outcome_matrix(dossier: Path, ledger_rows: list[dict[str, str]], policy: dict[str, Any]) -> tuple[list[str], list[dict[str, str]]]:
    errors: list[str] = []
    path = dossier / "outcome_matrix.csv"
    if not path.is_file():
        return ["missing outcome_matrix.csv"], []
    try:
        text = path.read_text(encoding="utf-8")
    except Exception as exc:
        return [f"outcome matrix decode error: {exc}"], []
    if "\r" in text:
        errors.append("outcome matrix must use LF line endings")
    reader = csv.DictReader(io.StringIO(text, newline=""))
    if reader.fieldnames != OUTCOME_COLUMNS:
        errors.append(f"outcome matrix header mismatch: {reader.fieldnames}")
    rows: list[dict[str, str]] = []
    try:
        for row in reader:
            if None in row or any(value is None for value in row.values()):
                errors.append("outcome matrix row has wrong column count")
                continue
            rows.append(row)
    except csv.Error as exc:
        errors.append(f"outcome matrix CSV error: {exc}")
    expected_rows = policy.get("expected_counts", {}).get("outcome_matrix_rows")
    if not is_int(expected_rows) or len(rows) != expected_rows:
        errors.append(f"outcome matrix row count: {len(rows)} != {expected_rows}")
    ledger_ids = {row["source_id"] for row in ledger_rows}
    for row in rows:
        for column in OUTCOME_COLUMNS:
            if not str(row.get(column, "")).strip():
                errors.append(f"empty outcome matrix field: {row.get('approach_or_compound')} {column}")
        for source_id in row.get("key_source_ids", "").split("; "):
            if source_id not in ledger_ids:
                errors.append(f"outcome matrix references unretained source: {source_id}")
    requirements = policy.get("outcome_matrix_requirements", {})
    if not isinstance(requirements, dict):
        errors.append("outcome matrix policy requirements missing")
        return errors, rows
    required_approaches = requirements.get("required_approaches", [])
    actual_approaches = [row.get("approach_or_compound", "") for row in rows]
    if not isinstance(required_approaches, list) or set(actual_approaches) != set(required_approaches) or len(actual_approaches) != len(required_approaches):
        missing = sorted(set(required_approaches) - set(actual_approaches)) if isinstance(required_approaches, list) else []
        extra = sorted(set(actual_approaches) - set(required_approaches)) if isinstance(required_approaches, list) else []
        errors.append(f"outcome matrix required approaches mismatch: missing={missing} extra={extra}")
    matrix_text = "\n".join(" | ".join(row.get(column, "") for column in OUTCOME_COLUMNS) for row in rows)
    for fragment in requirements.get("required_fragments", []):
        if fragment not in matrix_text:
            errors.append(f"outcome matrix missing required fragment: {fragment!r}")
    for pattern in requirements.get("forbidden_patterns", []):
        for row in rows:
            row_text = " | ".join(row.get(column, "") for column in OUTCOME_COLUMNS)
            match = re.search(pattern, row_text, re.IGNORECASE)
            if match:
                errors.append(f"outcome matrix forbidden pattern {pattern!r} in {row.get('approach_or_compound')}: {match.group(0)!r}")
                break
    rows_by_approach = {row.get("approach_or_compound", ""): row for row in rows}
    for approach, row_req in requirements.get("row_requirements", {}).items():
        row = rows_by_approach.get(approach)
        if row is None:
            errors.append(f"outcome matrix row requirement missing approach: {approach}")
            continue
        row_text = " | ".join(row.get(column, "") for column in OUTCOME_COLUMNS)
        for fragment in row_req.get("required_fragments", []):
            if fragment not in row_text:
                errors.append(f"outcome matrix row missing required fragment for {approach}: {fragment!r}")
        for pattern in row_req.get("forbidden_patterns", []):
            match = re.search(pattern, row_text, re.IGNORECASE)
            if match:
                errors.append(f"outcome matrix row forbidden pattern for {approach}: {pattern!r}: {match.group(0)!r}")
    return errors, rows


def validate_review(dossier: Path, policy: dict[str, Any]) -> list[str]:
    errors: list[str] = []
    path = dossier / "PRIOR_ART_REVIEW.md"
    if not path.is_file():
        return ["missing PRIOR_ART_REVIEW.md"]
    try:
        text = path.read_text(encoding="utf-8")
    except Exception as exc:
        return [f"review decode error: {exc}"]
    for phrase in policy.get("review_required_phrases", []):
        if phrase not in text:
            errors.append(f"review missing required phrase: {phrase!r}")
    for pattern in policy.get("review_forbidden_patterns", []):
        match = re.search(pattern, text, re.IGNORECASE)
        if match:
            errors.append(f"review matches forbidden pattern {pattern!r}: {match.group(0)!r}")
    for identifier in policy.get("review_required_identifiers", []):
        if identifier not in text:
            errors.append(f"review missing required identifier: {identifier}")
    return errors


def verify_dossier(repo_root: Path, dossier: Path, expected_receipt_sha: str | None, check_release_pins: bool = True, check_regeneration: bool = True, check_policy_pin: bool = True, check_trusted_pins: bool = True) -> dict[str, Any]:
    errors: list[str] = []
    checks: dict[str, bool] = {}
    result: dict[str, Any] = {
        "schema": "reversible-iris-color-change/bace2-pmel-prior-art-verification/1",
        "ok": False,
        "status": "BACE2_PMEL_PRIOR_ART_VERIFICATION_FAILED",
        "repo_root": str(repo_root),
        "dossier": str(dossier),
        "errors": errors,
        "checks": checks,
        "counts": {},
    }
    policy_path = repo_root / POLICY_REL
    if not policy_path.is_file():
        errors.append(f"missing policy: {POLICY_REL}")
        return result
    policy_sha = sha256_file(policy_path)
    if check_policy_pin and check_trusted_pins and TRUSTED_POLICY_SHA256 != "0" * 64 and policy_sha != TRUSTED_POLICY_SHA256:
        errors.append(f"trusted policy SHA mismatch: {policy_sha} != {TRUSTED_POLICY_SHA256}")
    try:
        policy = strict_json_load(policy_path)
    except Exception as exc:
        errors.append(f"policy JSON error: {exc}")
        return result
    if not isinstance(policy, dict):
        errors.append("policy is not an object")
        return result
    if policy.get("schema") != POLICY_SCHEMA:
        errors.append("policy schema mismatch")
    for key, expected in (("wave", 24), ("date", DATE), ("branch", BRANCH), ("base_commit", BASE_COMMIT), ("status", STATUS), ("dossier", DOSSIER_REL)):
        if policy.get(key) != expected:
            errors.append(f"policy {key} mismatch")
    if not strict_count_map_equal(policy.get("expected_counts"), EXPECTED_COUNTS):
        errors.append("policy expected_counts mismatch or non-int type")
    if policy.get("workstream_counts") != EXPECTED_WORKSTREAM_COUNTS:
        errors.append("policy workstream_counts mismatch")
        for key, expected in EXPECTED_WORKSTREAM_COUNTS.items():
            actual = policy.get("workstream_counts", {}).get(key) if isinstance(policy.get("workstream_counts"), dict) else None
            if not strict_count_map_equal(actual, expected):
                errors.append(f"policy workstream_counts.{key} mismatch or non-int type")
    expected_payloads = [f"payloads/{name}" for name in PAYLOAD_FILES]
    if not strict_int_equal(policy.get("expected_mutation_case_count"), len(policy.get("required_mutation_cases", []))):
        errors.append("policy expected_mutation_case_count must be exact int equal to required_mutation_cases length")
    if policy.get("expected_payload_files") != expected_payloads:
        errors.append("policy expected_payload_files mismatch")
    if policy.get("expected_artifact_files") != list(ARTIFACT_FILES):
        errors.append("policy expected_artifact_files mismatch")
    if policy.get("expected_receipt_file") != RECEIPT_FILE:
        errors.append("policy expected_receipt_file mismatch")
    if policy.get("excluded_sources") != EXPECTED_EXCLUDED:
        errors.append("policy excluded_sources mismatch")
    if not strict_flag_map_equal(policy.get("claim_flags"), CLAIM_FLAGS):
        errors.append("policy claim_flags mismatch or non-strict type")
    if policy.get("claim_flag_definitions") != CLAIM_FLAG_DEFINITIONS:
        errors.append("policy claim_flag_definitions mismatch")
    if policy.get("historical_preservation") != EXPECTED_HISTORICAL:
        errors.append("policy historical_preservation mismatch")
    if policy.get("ledger_columns") != LEDGER_COLUMNS:
        errors.append("policy ledger_columns mismatch")
    if policy.get("outcome_columns") != OUTCOME_COLUMNS:
        errors.append("policy outcome_columns mismatch")
    if check_release_pins and dossier.resolve() != (repo_root / DOSSIER_REL).resolve():
        errors.append("dossier path is not the policy-confined release path")
    checks["policy"] = not errors
    result["errors"] = errors

    if not dossier.is_dir():
        errors.append(f"missing dossier directory: {dossier}")
        return result
    payloads: dict[str, dict[str, Any]] = {}
    for name in PAYLOAD_FILES:
        path = dossier / "payloads" / name
        if not path.is_file():
            errors.append(f"missing payload: payloads/{name}")
            continue
        try:
            payloads[name] = strict_json_load(path)
        except Exception as exc:
            errors.append(f"payload JSON error {name}: {exc}")
    checks["payloads"] = len(payloads) == len(PAYLOAD_FILES)
    if len(payloads) != len(PAYLOAD_FILES):
        result["errors"] = errors
        return result

    expected_analysis = expected_payload_analysis(payloads, policy.get("excluded_sources", {}))
    checks["independent_dedupe"] = expected_analysis["unique_count"] == 54 and len(expected_analysis["retained_ids"]) == 51
    if not checks["independent_dedupe"]:
        errors.append(f"independent payload dedupe unexpected: {expected_analysis}")

    receipt_errors, receipt_result = verify_receipt_and_artifacts(repo_root, dossier, policy, expected_receipt_sha, check_trusted_pins=check_trusted_pins)
    errors.extend(receipt_errors)
    checks["receipt_integrity"] = not receipt_errors
    result["counts"] = receipt_result.get("counts", {})
    result["receipt_sha256"] = receipt_result.get("receipt_sha256")

    try:
        search_errors, search_log = verify_search_log(dossier, policy, payloads, expected_analysis)
    except Exception as exc:
        search_errors, search_log = [f"search_log verification exception: {exc}"], None
    errors.extend(search_errors)
    checks["search_log"] = not search_errors
    if search_log is not None and receipt_result.get("counts"):
        if search_log.get("total_calls") != receipt_result["counts"].get("total_exa_calls") or search_log.get("total_numResults") != receipt_result["counts"].get("total_numResults"):
            errors.append("search_log totals differ from receipt counts")

    try:
        ledger_errors, ledger_rows = validate_ledger(dossier, policy, expected_analysis)
    except Exception as exc:
        ledger_errors, ledger_rows = [f"ledger verification exception: {exc}"], []
    errors.extend(ledger_errors)
    checks["evidence_ledger"] = not ledger_errors

    try:
        outcome_errors, outcome_rows = validate_outcome_matrix(dossier, ledger_rows, policy)
    except Exception as exc:
        outcome_errors, outcome_rows = [f"outcome matrix verification exception: {exc}"], []
    errors.extend(outcome_errors)
    checks["outcome_matrix"] = not outcome_errors

    review_errors = validate_review(dossier, policy)
    errors.extend(review_errors)
    checks["prior_art_review"] = not review_errors

    counts = result["counts"]
    if counts:
        if counts.get("ledger_rows") != len(ledger_rows):
            errors.append("receipt ledger_rows differs from ledger row count")
        if counts.get("outcome_matrix_rows") != len(outcome_rows):
            errors.append("receipt outcome_matrix_rows differs from outcome matrix row count")
        if counts.get("total_exa_calls") != 31 or counts.get("total_numResults") != 280:
            errors.append("receipt call/numResults totals are not 31/280")
        if counts.get("unique_retained_evidence_records") != 51:
            errors.append("receipt retained source count is not 51")
    checks["counts_and_ledger_consistency"] = not any("differs" in error or "not 51" in error or "not 31/280" in error for error in errors)

    if check_regeneration:
        try:
            with tempfile.TemporaryDirectory(prefix="bace2-prior-art-regen-") as temp_root:
                temp = Path(temp_root)
                (temp / "payloads").mkdir()
                for name in PAYLOAD_FILES:
                    shutil.copy2(dossier / "payloads" / name, temp / "payloads" / name)
                import importlib.util
                spec = importlib.util.spec_from_file_location("build_bace2_pmel_prior_art", repo_root / BUILDER_REL)
                if spec is None or spec.loader is None:
                    raise RuntimeError("cannot load builder module")
                module = importlib.util.module_from_spec(spec)
                spec.loader.exec_module(module)
                module.build_all(repo_root, temp)
                regen_errors: list[str] = []
                for name in list(ARTIFACT_FILES) + [RECEIPT_FILE]:
                    if (dossier / name).read_bytes() != (temp / name).read_bytes():
                        regen_errors.append(f"deterministic regeneration mismatch: {name}")
                errors.extend(regen_errors)
                checks["deterministic_regeneration"] = not regen_errors
        except Exception as exc:
            errors.append(f"deterministic regeneration exception: {exc}")
            checks["deterministic_regeneration"] = False
    else:
        checks["deterministic_regeneration"] = None

    result["checks"] = checks
    result["ok"] = not errors
    result["status"] = "BACE2_PMEL_PRIOR_ART_VERIFIED" if not errors else "BACE2_PMEL_PRIOR_ART_VERIFICATION_FAILED"
    result["error_count"] = len(errors)
    return result


def _replace_review(target: Path, old: str, new: str, regex: bool = False, flags: int = 0) -> None:
    path = target / "PRIOR_ART_REVIEW.md"
    text = path.read_text(encoding="utf-8")
    if regex:
        updated = re.sub(old, new, text, flags=flags)
    else:
        updated = text.replace(old, new)
    if updated == text:
        raise AssertionError(f"mutation did not change review text: {old!r}")
    path.write_text(updated, encoding="utf-8")


def _refresh_receipt(target: Path) -> None:
    path = target / RECEIPT_FILE
    receipt = strict_json_load(path)
    for name in ARTIFACT_FILES:
        artifact = target / name
        receipt["outputs"][name] = {"bytes": artifact.stat().st_size, "sha256": sha256_file(artifact)}
    path.write_bytes((json.dumps(receipt, indent=2, sort_keys=True, ensure_ascii=False) + "\n").encode("utf-8"))


def run_mutation_tests(repo_root: Path, dossier: Path) -> dict[str, Any]:
    base = verify_dossier(
        repo_root, dossier, expected_receipt_sha=None, check_release_pins=False,
        check_regeneration=False, check_policy_pin=False, check_trusted_pins=False,
    )
    results: dict[str, Any] = {}
    if not base["ok"]:
        return {
            "ok": False,
            "all_passed": False,
            "base_ok": False,
            "base_errors": base["errors"],
            "case_count": 0,
            "passed_count": 0,
            "cases": {},
            "mutations": {},
            "required": [],
        }

    def run_case(name: str, mutate) -> None:
        with tempfile.TemporaryDirectory(prefix=f"bace2-prior-art-mutation-{name}-") as temp_root:
            target = Path(temp_root) / DOSSIER_REL
            shutil.copytree(dossier, target)
            mutate(target)
            verification = verify_dossier(
                repo_root, target, expected_receipt_sha=None, check_release_pins=False,
                check_regeneration=False, check_policy_pin=False, check_trusted_pins=False,
            )
            results[name] = {
                "detected": not verification["ok"],
                "error_count": verification.get("error_count", len(verification["errors"])),
                "first_errors": verification["errors"][:4],
            }

    def knockout_drug_conflation(target: Path) -> None:
        _replace_review(target, "not adult drug-induced iris lightening", "adult drug-induced iris lightening was demonstrated")
        path = target / RECEIPT_FILE
        receipt = strict_json_load(path)
        receipt["adult_pharmacologic_iris_lightening_found"] = True
        path.write_bytes((json.dumps(receipt, indent=2, sort_keys=True, ensure_ascii=False) + "\n").encode("utf-8"))
        _refresh_receipt(target)

    def false_human_iris_claim(target: Path) -> None:
        _replace_review(target, "no reported human BACE2/PMEL/BACE-inhibitor iris-color or iris-melanin outcome was found", "human iris-color lightening was found")
        path = target / RECEIPT_FILE
        receipt = strict_json_load(path)
        receipt["reported_human_bace_iris_outcome_found"] = True
        path.write_bytes((json.dumps(receipt, indent=2, sort_keys=True, ensure_ascii=False) + "\n").encode("utf-8"))
        _refresh_receipt(target)

    def false_reversibility_claim(target: Path) -> None:
        _replace_review(target, "no iris-specific reversibility/washout result was found", "iris lightening was reversible")
        path = target / RECEIPT_FILE
        receipt = strict_json_load(path)
        receipt["iris_reversibility_found"] = True
        path.write_bytes((json.dumps(receipt, indent=2, sort_keys=True, ensure_ascii=False) + "\n").encode("utf-8"))
        _refresh_receipt(target)

    def missing_epoch_monitoring_limitation(target: Path) -> None:
        _replace_review(target, "monitoring discontinuation proves neither safety nor harm", "ophthalmic monitoring ended", regex=True, flags=re.IGNORECASE)
        _refresh_receipt(target)

    def missing_cathepsin_d_safety(target: Path) -> None:
        _replace_review(target, r"cathepsin[- ]D", "an off-target protease", regex=True, flags=re.IGNORECASE)
        _refresh_receipt(target)

    def altered_source_count(target: Path) -> None:
        path = target / RECEIPT_FILE
        receipt = strict_json_load(path)
        receipt["counts"]["unique_retained_evidence_records"] = 50
        path.write_bytes((json.dumps(receipt, indent=2, sort_keys=True, ensure_ascii=False) + "\n").encode("utf-8"))

    def altered_ledger_row(target: Path) -> None:
        path = target / "evidence_ledger.csv"
        text = path.read_text(encoding="utf-8")
        old = "7 out of 8 males and 3 out of 6 females"
        if old not in text:
            raise AssertionError("ledger mutation anchor missing")
        path.write_text(text.replace(old, "all examined mice"), encoding="utf-8")
        _refresh_receipt(target)

    def receipt_tampering(target: Path) -> None:
        path = target / RECEIPT_FILE
        receipt = strict_json_load(path)
        receipt["direct_genetic_mouse_iris_evidence"] = False
        path.write_bytes((json.dumps(receipt, indent=2, sort_keys=True, ensure_ascii=False) + "\n").encode("utf-8"))

    def path_traversal(target: Path) -> None:
        path = target / RECEIPT_FILE
        receipt = strict_json_load(path)
        receipt["outputs"]["../PRIOR_ART_REVIEW.md"] = receipt["outputs"].pop("PRIOR_ART_REVIEW.md")
        path.write_bytes((json.dumps(receipt, indent=2, sort_keys=True, ensure_ascii=False) + "\n").encode("utf-8"))

    def _update_outcome_row(target: Path, approach: str, updates: dict[str, str]) -> None:
        path = target / "outcome_matrix.csv"
        text = path.read_text(encoding="utf-8")
        reader = csv.DictReader(io.StringIO(text, newline=""))
        rows = list(reader)
        found = False
        for row in rows:
            if row.get("approach_or_compound") == approach:
                row.update(updates)
                found = True
        if not found:
            raise AssertionError(f"outcome approach not found: {approach}")
        out = io.StringIO(newline="")
        writer = csv.DictWriter(out, fieldnames=OUTCOME_COLUMNS, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: row.get(key, "") for key in OUTCOME_COLUMNS})
        path.write_bytes(out.getvalue().encode("utf-8"))
        _refresh_receipt(target)

    def capitalized_false_claim(target: Path) -> None:
        path = target / "PRIOR_ART_REVIEW.md"
        path.write_text(path.read_text(encoding="utf-8") + "\n\nAdult drug-induced iris lightening was demonstrated in the adult NB-360 substudy.\n", encoding="utf-8")
        _refresh_receipt(target)

    def outcome_matrix_forbidden_claim(target: Path) -> None:
        _update_outcome_row(target, "NB-360 (dual BACE1/BACE2)", {
            "iris_outcome": "Adult drug-induced iris lightening was observed; human iris lightening was found; iris lightening was reversible",
            "recovery": "iris lightening was reversible",
        })

    def unsupported_9day_recovery(target: Path) -> None:
        _replace_review(target, "no 9-day washout was tested", "9-day exposure did not fully recover")
        _refresh_receipt(target)

    def broad_human_claim(target: Path) -> None:
        _replace_review(target, "no reported human BACE2/PMEL/BACE-inhibitor iris-color or iris-melanin outcome was found", "no human iris outcome was found")
        _refresh_receipt(target)

    def wrong_selectivity_label(target: Path) -> None:
        _update_outcome_row(target, "PF-06751979, AM-6494, elenbecestat (BACE1-selective / BACE2-sparing comparators)", {
            "approach_or_compound": "PF-06751979, AM-6494, elenbecestat (BACE1-sparing comparators)",
        })

    def laser_permanence_claim(target: Path) -> None:
        _update_outcome_row(target, "Nd:YAG laser benchmark (destructive)", {
            "recovery": "Permanent at 60 days; no recovery phase",
        })

    def missing_rochin_shimshek_discordance(target: Path) -> None:
        _replace_review(target, "unresolved discordance", "minor difference")
        _refresh_receipt(target)

    def epoch_denominator_conflation(target: Path) -> None:
        _replace_review(target, "2,211 randomized/2,210 treated", "2,211 treated")
        _refresh_receipt(target)

    def search_log_float_count_types(target: Path) -> None:
        path = target / "search_log.json"
        search_log = strict_json_load(path)
        search_log["total_calls"] = 31.0
        search_log["total_numResults"] = 280.0
        search_log["calls"][0]["numResults"] = 10.0
        path.write_bytes((json.dumps(search_log, indent=2, sort_keys=True, ensure_ascii=False) + "\n").encode("utf-8"))
        _refresh_receipt(target)

    cases = {
        "knockout_drug_conflation": knockout_drug_conflation,
        "false_human_iris_claim": false_human_iris_claim,
        "false_reversibility_claim": false_reversibility_claim,
        "missing_epoch_monitoring_limitation": missing_epoch_monitoring_limitation,
        "missing_cathepsin_d_safety": missing_cathepsin_d_safety,
        "altered_source_count": altered_source_count,
        "altered_ledger_row": altered_ledger_row,
        "receipt_tampering": receipt_tampering,
        "path_traversal": path_traversal,
        "capitalized_false_claim": capitalized_false_claim,
        "outcome_matrix_forbidden_claim": outcome_matrix_forbidden_claim,
        "unsupported_9day_recovery": unsupported_9day_recovery,
        "broad_human_claim": broad_human_claim,
        "wrong_selectivity_label": wrong_selectivity_label,
        "laser_permanence_claim": laser_permanence_claim,
        "missing_rochin_shimshek_discordance": missing_rochin_shimshek_discordance,
        "epoch_denominator_conflation": epoch_denominator_conflation,
        "search_log_float_count_types": search_log_float_count_types,
    }
    for name, mutate in cases.items():
        try:
            run_case(name, mutate)
        except Exception as exc:
            results[name] = {"detected": False, "error_count": 0, "first_errors": [f"mutation exception: {exc}"]}
    required = [
        "knockout_drug_conflation",
        "false_human_iris_claim",
        "false_reversibility_claim",
        "missing_epoch_monitoring_limitation",
        "missing_cathepsin_d_safety",
        "altered_source_count",
        "altered_ledger_row",
        "receipt_tampering",
        "path_traversal",
        "capitalized_false_claim",
        "outcome_matrix_forbidden_claim",
        "unsupported_9day_recovery",
        "broad_human_claim",
        "wrong_selectivity_label",
        "laser_permanence_claim",
        "missing_rochin_shimshek_discordance",
        "epoch_denominator_conflation",
        "search_log_float_count_types",
    ]
    passed = sum(1 for name in required if results.get(name, {}).get("detected"))
    all_detected = passed == len(required)
    return {
        "ok": all_detected,
        "all_passed": all_detected,
        "base_ok": True,
        "base_errors": [],
        "case_count": len(required),
        "passed_count": passed,
        "cases": results,
        "mutations": results,
        "required": required,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offline", action="store_true", help="accepted for parity; verification is offline stdlib only")
    parser.add_argument("--repo-root", type=Path, default=REPO_ROOT)
    parser.add_argument("--dossier", type=Path, default=None)
    parser.add_argument("--receipt-sha256", default=None)
    parser.add_argument("--mutation-tests", action="store_true")
    parser.add_argument("--skip-release-pins", action="store_true")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args(argv)
    repo_root = args.repo_root.resolve()
    dossier = (args.dossier if args.dossier is not None else repo_root / DOSSIER_REL).resolve()
    expected_receipt = args.receipt_sha256
    if expected_receipt is None and TRUSTED_RECEIPT_SHA256 != "0" * 64:
        expected_receipt = TRUSTED_RECEIPT_SHA256
    verification = verify_dossier(
        repo_root, dossier, expected_receipt,
        check_release_pins=not args.skip_release_pins,
        check_regeneration=True,
        check_policy_pin=True,
    )
    output: dict[str, Any] = dict(verification)
    if args.mutation_tests:
        mutation = run_mutation_tests(repo_root, dossier)
        output["mutations"] = mutation
        output["mutation_results"] = mutation
        output["ok"] = verification["ok"] and mutation["all_passed"]
        output["status"] = (
            "BACE2_PMEL_PRIOR_ART_VERIFIED_WITH_MUTATIONS"
            if output["ok"] else "BACE2_PMEL_PRIOR_ART_VERIFICATION_FAILED"
        )
    else:
        output["status"] = (
            "BACE2_PMEL_PRIOR_ART_VERIFIED"
            if output["ok"] else "BACE2_PMEL_PRIOR_ART_VERIFICATION_FAILED"
        )
    if args.json:
        print(json.dumps(output, indent=2, sort_keys=True, ensure_ascii=False))
    else:
        print(f"{output['status']}: {len(output['errors'])} errors; receipt={output.get('receipt_sha256')}")
        for error in output["errors"]:
            print(f"  - {error}")
        if args.mutation_tests:
            for name, entry in output["mutations"].get("cases", {}).items():
                print(f"  mutation {name}: detected={entry.get('detected')} errors={entry.get('error_count')}")
    return 0 if output["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
