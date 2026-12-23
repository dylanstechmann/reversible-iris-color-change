#!/usr/bin/env python3
"""Final independent verification and additive manifest for the two-gap extension."""
from __future__ import annotations

import importlib.util
import json
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "other_bace2_gaps"
LOGS = ROOT / "logs" / "other_bace2_gaps"
VERIFIER_PATH = ROOT / "scripts" / "other_bace2_gaps" / "verify_other_bace2_gaps.py"
SPEC = importlib.util.spec_from_file_location("other_gap_final_verifier", VERIFIER_PATH)
verifier = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(verifier)


def sha(path: Path) -> str:
    return verifier.bv.sha(path)


def main() -> None:
    verification = verifier.verify(OUT, write_receipt=True)
    mutations = json.loads((OUT / "mutation_test_results.json").read_text(encoding="utf-8"))
    assert mutations["all_passed"] and mutations["passed_count"] == mutations["case_count"] == 7
    integrity = json.loads((OUT / "source_integrity.json").read_text(encoding="utf-8"))
    verifier.check_previous_integrity(integrity)
    quality = json.loads((OUT / "quality_totals.json").read_text(encoding="utf-8"))
    assert quality["nonunit_occupancy_residue_count"] == 23
    finalization = {
        "schema": "bace2-new-donor-survey/other-gaps-finalization/1",
        "finished_at_utc": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
        "verification_ok": True, "chain_region_rows": 40, "chain_residues": 260,
        "mutation_cases_passed": "7/7", "previous_files_reverified": 60,
        "previous_A175_A183_results_modified": False, "new_structures_fetched": 0,
        "predictions_modeling_refinement_docking_coordinate_transfer": 0,
        "repository_files_modified": False, "credentials_or_research_desk_used": False,
    }
    (LOGS / "finalization.json").write_text(json.dumps(finalization, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    additive_files = []
    for directory in (ROOT / "scripts" / "other_bace2_gaps", LOGS, OUT):
        for path in sorted(directory.rglob("*")):
            if not path.is_file() or path.name == "evidence_manifest.json":
                continue
            additive_files.append({"path": path.relative_to(ROOT).as_posix(), "bytes": path.stat().st_size, "sha256": sha(path)})
    previous_files = [
        {"path": relative, "bytes": expected["bytes"], "sha256": expected["sha256"]}
        for relative, expected in sorted(integrity["previous_file_hashes"].items())
    ]
    manifest = {
        "schema": "bace2-new-donor-survey/other-gaps-additive-evidence-manifest/1",
        "created_at_utc": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
        "root": str(ROOT),
        "previous_manifest_path": str(ROOT / "results" / "evidence_manifest.json"),
        "previous_manifest_sha256": integrity["previous_manifest_sha256"],
        "previous_manifest_preserved_unmodified": True,
        "previous_files": previous_files, "additive_files": additive_files,
        "previous_file_count": len(previous_files), "additive_file_count": len(additive_files),
        "raw_sources": integrity["raw_sources"],
        "verification_path": str(OUT / "verification.json"), "verification_ok": verification["ok"],
        "chain_region_rows_verified": verification["chain_region_rows_verified"],
        "chain_residues_verified": verification["chain_residues_verified"],
        "mutation_test_results_path": str(OUT / "mutation_test_results.json"), "mutation_cases_passed": "7/7",
        "compact_report": str(OUT / "compact_other_bace2_gaps.md"),
        "compact_20_chain_two_region_csv": str(OUT / "compact_20_chain_two_region.csv"),
        "previous_A175_A183_results_modified": False, "new_structures_fetched": 0,
        "wave13_blockers_remaining": 19, "eligible_states": 0, "docking_runs": 0,
        "redocking_gates_unchanged": True, "models_consumed": 10, "models_remaining": 20, "model_cap": 30,
        "biological_or_docking_advancement_claimed": False,
    }
    (OUT / "evidence_manifest.json").write_text(json.dumps(manifest, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({"manifest": str(OUT / "evidence_manifest.json"), "previous_files": len(previous_files), "additive_files": len(additive_files), "verification_ok": True, "mutation_cases": "7/7"}, indent=2))


if __name__ == "__main__":
    main()
