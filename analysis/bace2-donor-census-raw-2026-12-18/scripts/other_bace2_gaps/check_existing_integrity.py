#!/usr/bin/env python3
"""Verify the complete prior evidence manifest before additive regional review."""
from __future__ import annotations

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "logs" / "other_bace2_gaps"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    manifest_path = ROOT / "results" / "evidence_manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    verification = json.loads((ROOT / "results" / "verification.json").read_text(encoding="utf-8"))
    assert manifest["verification_ok"] is True and verification["ok"] is True
    checked = []
    mismatches = []
    for item in manifest["files"]:
        path = ROOT / item["path"]
        actual = None if not path.is_file() else {"bytes": path.stat().st_size, "sha256": sha(path)}
        if actual != {"bytes": item["bytes"], "sha256": item["sha256"]}:
            mismatches.append({"path": item["path"], "expected": item, "actual": actual})
        else:
            checked.append(item["path"])
    assert not mismatches, mismatches
    raw = {}
    for pdb in verification["raw_mmcif_sha256"]:
        path = ROOT / "sources" / f"{pdb}.cif"
        raw[pdb] = {"path": str(path), "bytes": path.stat().st_size, "sha256": sha(path)}
        assert raw[pdb]["sha256"] == verification["raw_mmcif_sha256"][pdb]
    result = {
        "schema": "bace2-new-donor-survey/other-gaps-pre-extension-integrity/1",
        "checked_at_utc": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
        "previous_manifest_path": str(manifest_path),
        "previous_manifest_sha256": sha(manifest_path),
        "previous_manifest_file_count": len(manifest["files"]),
        "previous_files_checked": checked,
        "previous_file_hashes": {item["path"]: {"bytes": item["bytes"], "sha256": item["sha256"]} for item in manifest["files"]},
        "previous_verification_ok": True,
        "raw_sources": raw,
        "mismatches": mismatches,
        "new_structures_fetched": 0,
        "repository_files_modified": False,
    }
    (OUT / "pre_extension_integrity.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({"previous_files_verified": len(checked), "raw_sources_verified": len(raw), "mismatches": mismatches}, indent=2))


if __name__ == "__main__":
    main()
