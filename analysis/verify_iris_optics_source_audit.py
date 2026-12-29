"""Verify the frozen, data-blocked optics source audit, not the live literature."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import stat
from urllib.parse import urlsplit


ARCHIVE = Path(__file__).resolve().with_name("iris-optics-source-audit-2026-12-28")
FILES = {"source_ledger.json", "report.md"}
MAX_BYTES = 64 * 1024
SHA256 = re.compile(r"[0-9a-f]{64}")
SOURCE_IDS = (
    "bashkatov-2005", "bashkatov-2006", "chen-2014", "dicecilia-2018",
    "dicecilia-2020", "gomes-face-cubes", "li-oct-color", "medina-2011",
    "prota-pigment", "speed", "unander-2000", "vilaseca-cgiv",
    "vilaseca-optics", "waterloo-extinction",
)
CRITERIA = {
    "human_iris_reflectance", "numeric_records", "full_band",
    "independent_groups", "reuse_confirmed",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def fields(value, expected):
    require(type(value) is dict and value.keys() == expected, "unexpected fields")


def unique_fields(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, "duplicate JSON key")
        result[key] = value
    return result


def reject_constant(_value):
    raise ValueError("nonfinite JSON constant")


def valid_text(value):
    return type(value) is str and bool(value.strip())


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def read_member(directory, name):
    fd = os.open(name, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK, dir_fd=directory)
    try:
        require(stat.S_ISREG(os.fstat(fd).st_mode), "nonregular archive member")
    except BaseException:
        os.close(fd)
        raise
    with os.fdopen(fd, "rb") as stream:
        data = stream.read(MAX_BYTES + 1)
        require(0 < len(data) <= MAX_BYTES, "invalid archive member size")
        return data


def check_source(row):
    fields(row, {
        "id", "urls", "access", "material", "reported_band_nm",
        "reported_group_count", "reuse", "uncertainty", "checks",
    })
    for key in ("id", "access", "material"):
        require(valid_text(row[key]), "missing source description")
    for key in ("reuse", "uncertainty"):
        require(row[key] is None or valid_text(row[key]), "invalid optional source description")
    urls = row["urls"]
    require(type(urls) is list and urls and all(valid_text(url) for url in urls), "missing source URLs")
    require(len(urls) == len(set(urls)), "duplicate source URLs")
    for url in urls:
        require(not any(c.isspace() or ord(c) < 32 or ord(c) == 127 for c in url), "invalid source URL")
        parts = urlsplit(url)
        require(parts.scheme == "https" and parts.hostname and parts.username is None, "invalid source URL")
    band = row["reported_band_nm"]
    require(band is None or (
        type(band) is list and len(band) == 2 and
        all(type(edge) is int for edge in band) and 0 < band[0] < band[1]
    ), "invalid reported wavelength band")
    n_groups = row["reported_group_count"]
    require(n_groups is None or (type(n_groups) is int and n_groups > 0), "invalid reported group count")
    checks = row["checks"]
    fields(checks, CRITERIA)
    require(all(v is None or type(v) is bool for v in checks.values()), "invalid admission check")
    if checks["full_band"] is True:
        require(band is not None and band[0] <= 400 and band[1] >= 700, "unsupported wavelength coverage")
    if checks["independent_groups"] is True:
        require(n_groups is not None and n_groups >= 2, "unsupported independent grouping")
    if checks["reuse_confirmed"] is True:
        require(valid_text(row["reuse"]), "missing reuse record")
    return all(v is True for v in checks.values())


def verify(archive, expected_sha256):
    require(valid_text(expected_sha256) and SHA256.fullmatch(expected_sha256), "invalid ledger pin")
    directory = os.open(archive, os.O_RDONLY | os.O_NOFOLLOW | os.O_DIRECTORY)
    try:
        require(set(os.listdir(directory)) == FILES, "unexpected archive inventory")
        raw = read_member(directory, "source_ledger.json")
        require(sha256(raw) == expected_sha256, "ledger digest mismatch")
        ledger = json.loads(raw, object_pairs_hook=unique_fields, parse_constant=reject_constant)
        fields(ledger, {
            "schema", "checked_on", "scope", "status", "report_sha256", "target_band_nm",
            "g3_thresholds", "observed", "admitted_source_ids", "discovery_queries", "sources",
        })
        require(ledger["schema"] == "iris-optics-source-audit/1", "unexpected schema")
        require(ledger["checked_on"] == "2026-12-28", "unexpected audit date")
        require(ledger["scope"] == "published_human_iris_reflectance_only", "unexpected audit scope")
        require(ledger["status"] == "unevaluated_data_block", "data-block status changed")
        require(ledger["target_band_nm"] == [400, 700] and
                all(type(v) is int for v in ledger["target_band_nm"]), "target band changed")
        require(ledger["g3_thresholds"] == {
            "cie1976_delta_e_ab_max": 5.0,
            "reflectance_rmse_fraction_of_reference_mean_max": 0.1,
        }, "G3 thresholds changed")
        observed = ledger["observed"]
        counts = {"numeric_spectra_ingested", "model_fits", "held_out_groups"}
        metrics = {"held_out_delta_e_ab", "held_out_relative_rmse"}
        fields(observed, counts | metrics)
        require(all(type(observed[k]) is int and observed[k] == 0 for k in counts), "unexpected execution counts")
        require(all(observed[k] is None for k in metrics), "unevaluated metrics must be null")
        queries = ledger["discovery_queries"]
        require(type(queries) is list and queries and all(valid_text(q) for q in queries), "missing discovery queries")
        require(len(set(queries)) == len(queries), "duplicate discovery queries")
        sources = ledger["sources"]
        require(type(sources) is list and len(sources) == len(SOURCE_IDS), "unexpected source inventory")
        admitted = [row["id"] for row in sources if check_source(row)]
        require(tuple(row["id"] for row in sources) == SOURCE_IDS, "unexpected source IDs or order")
        require(ledger["admitted_source_ids"] == admitted == [], "data block cannot have admitted sources")
        digest = ledger["report_sha256"]
        require(valid_text(digest) and SHA256.fullmatch(digest), "invalid report digest")
        require(sha256(read_member(directory, "report.md")) == digest, "report digest mismatch")
        return {"ok": True, "status": ledger["status"], "sources_checked": len(sources),
                "admitted_source_ids": admitted, "held_out_metrics": dict.fromkeys(sorted(metrics))}
    finally:
        os.close(directory)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ledger-sha256", required=True, help="external SHA-256 pin from the release README")
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    args = parser.parse_args()
    try:
        result = verify(args.archive, args.ledger_sha256)
    except (OSError, ValueError, RecursionError) as exc:
        print(json.dumps({"ok": False, "error": str(exc)}, sort_keys=True))
        return 1
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
