#!/usr/bin/env python3
"""Read-only Wave 31 archive and local MD runtime metadata check. Never approves a run."""
from __future__ import annotations

import argparse
import json
import re
import sys
from importlib import metadata
from pathlib import Path
from typing import Any

if __package__:
    from . import verify_bace_md_system_spec as verifier
    from .wave_common import offline_guard, safe_relative_path
else:
    import verify_bace_md_system_spec as verifier
    from wave_common import offline_guard, safe_relative_path


SCHEMA = "reversible-iris-color-change/bace-md-owner-handoff/1"
OPENFF_STACK = ("OpenMM", "pdbfixer", "openff-toolkit")
SITE_ENABLED = not sys.flags.no_site


def probe_runtime_metadata() -> dict[str, Any]:
    """Look at Python distribution metadata without importing any MD package."""
    if not SITE_ENABLED:
        return {"status": "not_checked_python_no_site", "packages": {}}

    packages: dict[str, dict[str, str]] = {}
    for package in OPENFF_STACK:
        try:
            raw_version = metadata.version(package)
        except metadata.PackageNotFoundError:
            packages[package] = {"status": "metadata_not_found"}
        except (OSError, ValueError):
            packages[package] = {"status": "metadata_unreadable"}
        else:
            if isinstance(raw_version, str) and re.fullmatch(r"[0-9][0-9A-Za-z.!+_-]{0,79}", raw_version):
                packages[package] = {"status": "metadata_found", "version": raw_version}
            else:
                packages[package] = {"status": "metadata_unreadable"}
    complete = all(row["status"] == "metadata_found" for row in packages.values())
    return {"status": "metadata_found" if complete else "metadata_incomplete", "packages": packages}


def check_handoff(repo_root: Path) -> dict[str, Any]:
    pin = verifier.expected_manifest_sha256
    result: dict[str, Any] = {
        "schema": SCHEMA,
        "scope": "native_controls_only_66F_7D2V_7D5B",
        "status": "archive_unverified",
        "wave31_archive_verified": False,
        "expected_wave31_manifest_sha256": pin,
        "runtime_metadata_openff_route": None,
        "blocking_reasons": ["WAVE31_ARCHIVE_UNVERIFIED"],
        "in_silico_only": True,
        **dict.fromkeys(verifier.DEFAULT_FLAG_FALSE, False),
        "local_cpu_smoke_test_executed": False,
    }
    with offline_guard():
        try:
            repo = repo_root.resolve()
            rel = verifier.default_dossier_rel
            dossier = repo / rel
            if safe_relative_path(repo, rel) != dossier:
                return result
            if not verifier.verify_dossier(repo, dossier, pin)["ok"]:
                return result
        except (OSError, RuntimeError, ValueError):
            return result

        runtime = probe_runtime_metadata()
        blockers = ["OWNER_REVIEW_PENDING", "LOCAL_CPU_SMOKE_TEST_PENDING"]
        if runtime["status"] == "not_checked_python_no_site":
            blockers.insert(1, "LOCAL_MD_RUNTIME_METADATA_NOT_CHECKED")
        elif runtime["status"] != "metadata_found":
            blockers.insert(1, "LOCAL_MD_RUNTIME_METADATA_INCOMPLETE")
        result.update(
            status="blocked",
            wave31_archive_verified=True,
            runtime_metadata_openff_route=runtime,
            blocking_reasons=blockers,
        )
        return result


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args(argv)
    result = check_handoff(args.repo_root)
    print(json.dumps(result, indent=2, sort_keys=True))
    # Zero means the report verified its source, not that any gate cleared.
    return 0 if result["wave31_archive_verified"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
