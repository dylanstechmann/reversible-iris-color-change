#!/usr/bin/env python3
"""Download exactly eleven current RCSB raw mmCIF files with failure retention."""
from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PDBS = ("2EWY", "3ZKG", "3ZKI", "3ZKQ", "3ZKS", "3ZKX", "3ZL7", "3ZLQ", "4BEL", "6UJ0", "6UJ1")


def utc() -> str:
    return datetime.now(timezone.utc).isoformat().replace("+00:00", "Z")


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path: Path, value: object) -> None:
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def main() -> int:
    sources = ROOT / "sources"
    logs = ROOT / "logs"
    results = ROOT / "results"
    for directory in (sources, logs, results):
        directory.mkdir(parents=True, exist_ok=True)
    ledger_path = results / "source_retrieval.json"
    event_log = logs / "acquisition.jsonl"
    records = []
    failures = []
    with event_log.open("a", encoding="utf-8") as events:
        for pdb in PDBS:
            url = f"https://files.rcsb.org/download/{pdb}.cif"
            destination = sources / f"{pdb}.cif"
            partial = sources / f"{pdb}.cif.part"
            headers = logs / f"{pdb}.response-headers.txt"
            started = utc()
            event = {"utc": started, "event": "retrieval_start", "pdb_id": pdb, "url": url}
            events.write(json.dumps(event) + "\n")
            events.flush()
            command = [
                "curl", "-q", "--fail", "--silent", "--show-error", "--location",
                "--max-redirs", "5", "--connect-timeout", "20", "--max-time", "120",
                "--dump-header", str(headers), "--output", str(partial),
                "--write-out", "%{http_code}\n%{url_effective}\n%{num_redirects}\n",
                url,
            ]
            completed = subprocess.run(command, capture_output=True, text=True, check=False)
            finished = utc()
            output_lines = completed.stdout.splitlines()
            status = output_lines[0] if len(output_lines) > 0 else ""
            effective_url = output_lines[1] if len(output_lines) > 1 else ""
            redirects = output_lines[2] if len(output_lines) > 2 else ""
            success = completed.returncode == 0 and status == "200" and partial.is_file() and partial.stat().st_size > 0
            failure = None
            if not success:
                failure = {
                    "returncode": completed.returncode,
                    "http_status": status,
                    "effective_url": effective_url,
                    "stderr": completed.stderr,
                    "partial_file": str(partial) if partial.exists() else None,
                    "partial_bytes": partial.stat().st_size if partial.exists() else 0,
                    "partial_sha256": sha256(partial) if partial.exists() else None,
                }
                failures.append({"pdb_id": pdb, "url": url, "started_at_utc": started, "finished_at_utc": finished, **failure})
            else:
                partial.replace(destination)
            record = {
                "pdb_id": pdb,
                "requested_url": url,
                "effective_url": effective_url or None,
                "http_status": status or None,
                "redirect_count": int(redirects) if redirects.isdigit() else None,
                "retrieval_method": "curl -q --fail --silent --show-error --location HTTPS GET; no alternate source or revision fallback",
                "started_at_utc": started,
                "retrieved_at_utc": finished,
                "retrieval_succeeded": success,
                "raw_mmcif_path": str(destination) if success else None,
                "raw_mmcif_bytes": destination.stat().st_size if success else None,
                "raw_mmcif_sha256": sha256(destination) if success else None,
                "response_headers_path": str(headers),
                "curl_stderr": completed.stderr,
                "failure": failure,
            }
            records.append(record)
            events.write(json.dumps({"utc": finished, "event": "retrieval_end", **record}) + "\n")
            events.flush()
            print(f"{pdb} {'OK' if success else 'FAILED'} {record['raw_mmcif_bytes'] or ''} {record['raw_mmcif_sha256'] or ''}", flush=True)
    ledger = {
        "schema": "bace2-new-donor-survey/source-retrieval/1",
        "scope_pdb_ids": list(PDBS),
        "source_policy": "Exactly the current raw mmCIF returned by each stated RCSB URL; effective URL and redirects retained; no source/revision substitution.",
        "attempted_count": len(PDBS),
        "successful_count": sum(row["retrieval_succeeded"] for row in records),
        "failed_count": len(failures),
        "records": records,
        "failures": failures,
    }
    write_json(ledger_path, ledger)
    write_json(logs / "acquisition-environment.json", {
        "python": sys.version,
        "curl_version": subprocess.run(["curl", "--version"], capture_output=True, text=True, check=False).stdout.splitlines()[0],
        "gemmi_install": "gemmi 0.7.5 installed in the evidence-local .venv; the acquisition and survey parsers use only the Python standard library and curl",
        "credentials_used": False,
        "research_desk_used": False,
        "repository_files_modified": False,
        "predictions_models_refinement_docking_run": False,
    })
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
