#!/usr/bin/env python3
"""Hash-preserving manifest for the completed read-only evidence directory."""
from __future__ import annotations

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    verification = json.loads((ROOT / "results" / "verification.json").read_text(encoding="utf-8"))
    assert verification["ok"] is True
    files = []
    for directory in ("sources", "scripts", "logs", "results"):
        for path in sorted((ROOT / directory).rglob("*")):
            if not path.is_file() or path.name == "evidence_manifest.json":
                continue
            files.append({"path": path.relative_to(ROOT).as_posix(), "bytes": path.stat().st_size, "sha256": sha(path)})
    for pdb, expected in verification["raw_mmcif_sha256"].items():
        assert sha(ROOT / "sources" / f"{pdb}.cif") == expected
    manifest = {
        "schema": "bace2-new-donor-survey/evidence-manifest/1",
        "created_at_utc": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
        "root": str(ROOT),
        "file_count_excluding_venv_and_manifest": len(files),
        "files": files,
        "verification": "results/verification.json",
        "verification_ok": True,
        "repository_files_modified": False,
        "models_predictions_refinement_docking_coordinate_transfer": 0,
    }
    (ROOT / "results" / "evidence_manifest.json").write_text(json.dumps(manifest, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({"manifest": str(ROOT / "results" / "evidence_manifest.json"), "file_count": len(files), "verification_ok": True}, indent=2))


if __name__ == "__main__":
    main()
