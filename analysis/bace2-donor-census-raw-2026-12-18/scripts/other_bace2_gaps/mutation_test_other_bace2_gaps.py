#!/usr/bin/env python3
"""Mutation checks proving the independent verifier rejects seven corruption modes."""
from __future__ import annotations

import importlib.util
import json
import shutil
import tempfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Callable

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "other_bace2_gaps"
WORK = OUT / "mutation_tests"
VERIFIER_PATH = ROOT / "scripts" / "other_bace2_gaps" / "verify_other_bace2_gaps.py"
SPEC = importlib.util.spec_from_file_location("other_gap_verifier_for_mutations", VERIFIER_PATH)
verifier = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(verifier)
REGION = "A285_A288_NSET"


def load(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def save(path: Path, value) -> None:
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def mutate_source_hash(case: Path) -> None:
    path = case / "source_integrity.json"
    value = load(path)
    value["raw_sources"]["2EWY"]["sha256"] = ("0" if value["raw_sources"]["2EWY"]["sha256"][0] != "0" else "1") + value["raw_sources"]["2EWY"]["sha256"][1:]
    save(path, value)


def mutate_omitted_chain(case: Path) -> None:
    path = case / f"coverage_{REGION}.json"
    value = load(path)
    value["chains"].pop(0)
    save(path, value)


def mutate_wrong_mapping(case: Path) -> None:
    path = case / f"coverage_{REGION}.json"
    value = load(path)
    value["chains"][0]["target_residue_mapping"]["286"]["donor_label_seq"] += 1
    save(path, value)


def mutate_swapped_residues(case: Path) -> None:
    path = case / f"coverage_{REGION}.json"
    value = load(path)
    residues = value["chains"][0]["target_residues"]
    residues["286"], residues["287"] = residues["287"], residues["286"]
    save(path, value)


def mutate_missing_atom(case: Path) -> None:
    path = case / f"coverage_{REGION}.json"
    value = load(path)
    residue = value["chains"][0]["target_residues"]["286"]
    residue["atoms"].pop(0)
    residue["deposited_standard_heavy_record_count"] = len(residue["atoms"])
    save(path, value)


def mutate_zero_occupancy(case: Path) -> None:
    path = case / f"coverage_{REGION}.json"
    value = load(path)
    residue = value["chains"][0]["target_residues"]["286"]
    residue["atoms"][0]["occupancy"] = 0.0
    residue["positive_occupancy_standard_heavy_record_count"] -= 1
    residue["zero_occupancy_standard_heavy_record_count"] += 1
    save(path, value)


def mutate_altloc_union(case: Path) -> None:
    # Direct state-selection check: A and B must never be unioned.
    synthetic = [
        {"atom": "N", "alt": "A"}, {"atom": "N", "alt": "B"}, {"atom": "CA", "alt": ""},
    ]
    left = verifier.bv.selected(synthetic, "A", True)
    right = verifier.bv.selected(synthetic, "B", True)
    assert {a["alt"] for a in left} == {"A", ""} and "B" not in {a["alt"] for a in left}
    assert {a["alt"] for a in right} == {"B", ""} and "A" not in {a["alt"] for a in right}
    path = case / f"coverage_{REGION}.json"
    value = load(path)
    residue = value["chains"][0]["target_residues"]["286"]
    residue["per_separate_state_completeness"] = {"A+B_union": residue["per_separate_state_completeness"]["blank"]}
    save(path, value)


def main() -> None:
    verifier.verify(OUT, write_receipt=False)
    WORK.mkdir(exist_ok=True)
    cases: list[tuple[str, Callable[[Path], None], str]] = [
        ("swapped_residues", mutate_swapped_residues, "286 required count"),
        ("missing_atoms", mutate_missing_atom, "286 deposited count"),
        ("zero_occupancy", mutate_zero_occupancy, "286 positive count"),
        ("altloc_union", mutate_altloc_union, "286 separate states"),
        ("wrong_mapping", mutate_wrong_mapping, "A286: explicit map"),
        ("source_hash_change", mutate_source_hash, "2EWY: source hash/bytes"),
        ("omitted_chain", mutate_omitted_chain, "omitted or additional chains"),
    ]
    results = []
    for name, mutator, expected_error in cases:
        with tempfile.TemporaryDirectory(prefix=f"{name}-", dir=WORK) as temporary:
            case = Path(temporary)
            for item in OUT.iterdir():
                if item.name == "mutation_tests":
                    continue
                if item.is_dir():
                    shutil.copytree(item, case / item.name)
                else:
                    shutil.copy2(item, case / item.name)
            mutator(case)
            detected = False
            error = ""
            try:
                verifier.verify(case, write_receipt=False)
            except (ValueError, KeyError, AssertionError) as exc:
                error = str(exc)
                detected = expected_error in error
            results.append({
                "case": name, "expected_error_substring": expected_error,
                "detected": detected, "verifier_error": error,
                "passed": detected,
            })
            if not detected:
                raise AssertionError(f"mutation case {name} not detected as intended: {error}")
    receipt = {
        "schema": "bace2-new-donor-survey/other-gaps-mutation-tests/1",
        "run_at_utc": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
        "baseline_verification_ok": True, "case_count": len(cases), "passed_count": sum(row["passed"] for row in results),
        "all_passed": all(row["passed"] for row in results), "cases": results,
        "altloc_state_selection_unit_check": "A and B states independently retained with only shared blank inheritance; A+B union rejected",
        "temporary_mutated_dossiers_retained": False,
        "raw_sources_modified": False, "completed_A175_A183_results_modified": False,
    }
    save(OUT / "mutation_test_results.json", receipt)
    print(json.dumps({"case_count": len(cases), "passed": receipt["passed_count"], "all_passed": receipt["all_passed"]}, indent=2))


if __name__ == "__main__":
    main()
