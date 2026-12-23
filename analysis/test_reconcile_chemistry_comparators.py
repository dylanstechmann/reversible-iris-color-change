"""Unit tests for the corrected chemistry-comparator reconciliation run (Wave 7)."""
from __future__ import annotations

import csv
import hashlib
import json
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

ANALYSIS_DIR = Path(__file__).resolve().parent
REPO_ROOT = ANALYSIS_DIR.parent
if str(ANALYSIS_DIR) not in sys.path:
    sys.path.insert(0, str(ANALYSIS_DIR))

import reconcile_chemistry_comparators as mod
import verify_wave_receipts as verifier

RUN_DIR = ANALYSIS_DIR / "chemistry-comparator-reconciliation-run-2026-12-08"


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


class ReconcileChemistryComparatorTests(unittest.TestCase):
    def test_committed_run_reports_all_11_refs_and_corrected_values(self) -> None:
        summary = json.loads((RUN_DIR / "summary.json").read_text(encoding="utf-8"))
        self.assertEqual(summary["reference_count"], 11)
        self.assertEqual(summary["library_structure_count"], 29)
        self.assertEqual(summary["followup_structure_count"], 22)
        self.assertEqual(summary["expected"]["dipivefrin_nearest_ref"], "nadolol")
        self.assertAlmostEqual(summary["expected"]["dipivefrin_max_tanimoto"], 0.238, places=3)
        self.assertEqual(summary["expected"]["kt939_bis_pivalate_nearest_ref"], "timolol")
        self.assertAlmostEqual(summary["expected"]["kt939_bis_pivalate_max_tanimoto"], 0.153, places=3)
        self.assertEqual(summary["expected"]["kt939_heavy_atoms"], 21)
        self.assertEqual(summary["expected"]["kt939_diacetate_heavy_atoms"], 27)
        self.assertAlmostEqual(summary["expected"]["kt939_span_A"], 12.50, places=2)
        self.assertAlmostEqual(summary["expected"]["kt939_diacetate_span_A"], 14.74, places=2)
        self.assertEqual(summary["changed_metric_count"], 12)

        with (RUN_DIR / "mst_all11_tanimoto.csv").open(encoding="utf-8", newline="") as fh:
            mst_rows = list(csv.DictReader(fh))
        self.assertEqual(len(mst_rows), 51)
        by_id = {r["id"]: r for r in mst_rows}
        self.assertEqual(by_id["dipivefrin_ref"]["nearest_mst_ref"], "nadolol")
        self.assertEqual(by_id["kt939_bis_pivalate"]["nearest_mst_ref"], "timolol")
        for row in mst_rows:
            self.assertEqual(len([k for k in row if k.startswith("sim_")]), 11)

        with (RUN_DIR / "structural_panel_oxetane.csv").open(encoding="utf-8", newline="") as fh:
            steric = {r["compound"]: r for r in csv.DictReader(fh)}
        self.assertEqual(int(steric["kt939"]["heavy_atoms"]), 21)
        self.assertEqual(int(steric["kt939_diacetate"]["heavy_atoms"]), 27)
        self.assertAlmostEqual(float(steric["kt939"]["rdkit_3d_max_span_A"]), 12.50, places=2)
        self.assertAlmostEqual(float(steric["kt939_diacetate"]["rdkit_3d_max_span_A"]), 14.74, places=2)

        with (RUN_DIR / "comparison_deltas.csv").open(encoding="utf-8", newline="") as fh:
            changed = [d for d in csv.DictReader(fh) if d["changed"] == "True"]
        self.assertEqual(len(changed), 12)
        self.assertEqual({d["id"] for d in changed}, {"dipivefrin_ref", "kt939_bis_pivalate", "kt939", "kt939_diacetate"})

    def test_committed_receipt_passes_wave_verifier(self) -> None:
        result, errors = verifier.verify_single_receipt(RUN_DIR / "receipt.json", REPO_ROOT)
        self.assertEqual(errors, [])
        self.assertTrue(result["script_verified"])
        self.assertEqual(result["outputs_verified"], 5)
        self.assertEqual(
            sorted(result["tracked_input_pins_verified"]),
            sorted(
                [
                    "analysis/binding-benchmark-run-2026-10-17/identities.csv",
                    "analysis/binding_benchmark_inputs.json",
                    "analysis/chemistry_comparator_reconciliation_assumptions.json",
                    "analysis/kt939-comparison-run-2026-10-22/structures.csv",
                ]
            ),
        )

    def test_fresh_run_reproduces_committed_outputs_byte_identically(self) -> None:
        committed = json.loads((RUN_DIR / "receipt.json").read_text(encoding="utf-8"))
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "run"
            mod.run(out)
            for fname, spec in committed["outputs"].items():
                self.assertEqual(_sha(out / fname), spec["sha256"], msg=fname)
            self.assertEqual(
                (out / "receipt.json").read_bytes(), (RUN_DIR / "receipt.json").read_bytes()
            )


class ReconcileFailClosedTests(unittest.TestCase):
    def _patch_inputs(self, root: Path, identities: Path) -> None:
        files = {
            "IDENTITIES": identities,
            "BENCH_INPUTS": mod.BENCH_INPUTS,
            "LIBRARY": mod.LIBRARY,
            "FOLLOWUP": mod.FOLLOWUP,
            "STERIC_ARCHIVE": mod.STERIC_ARCHIVE,
            "KT939_STRUCTURES": mod.KT939_STRUCTURES,
        }
        for attr, path in files.items():
            setattr(mod, attr, path)
        pins = {
            "binding_reference_identities_sha256": _sha(identities),
            "binding_benchmark_inputs_sha256": _sha(mod.BENCH_INPUTS),
            "prodrug_library_csv_sha256": _sha(mod.LIBRARY),
            "chemistry_followup_descriptors_sha256": _sha(mod.FOLLOWUP),
            "structural_modeling_steric_comparison_sha256": _sha(mod.STERIC_ARCHIVE),
            "pinned_kt939_structures_sha256": _sha(mod.KT939_STRUCTURES),
        }
        assumptions = json.loads(mod.ASSUMPTIONS.read_text(encoding="utf-8"))
        assumptions["input_pins"] = pins
        assump_path = root / "assumptions.json"
        assump_path.write_text(json.dumps(assumptions, indent=2), encoding="utf-8")
        mod.ASSUMPTIONS = assump_path
        mod.PIN_TABLE = {
            "binding_reference_identities_sha256": mod.IDENTITIES,
            "binding_benchmark_inputs_sha256": mod.BENCH_INPUTS,
            "prodrug_library_csv_sha256": mod.LIBRARY,
            "chemistry_followup_descriptors_sha256": mod.FOLLOWUP,
            "structural_modeling_steric_comparison_sha256": mod.STERIC_ARCHIVE,
            "pinned_kt939_structures_sha256": mod.KT939_STRUCTURES,
        }

    def _restore(self) -> None:
        import importlib

        importlib.reload(mod)

    def test_fails_closed_on_nonempty_output_directory(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "out"
            out.mkdir()
            (out / "stale.txt").write_text("stale", encoding="utf-8")
            with self.assertRaises(FileExistsError):
                mod.run(out)
            self.assertEqual(sorted(p.name for p in out.iterdir()), ["stale.txt"])

    def test_fails_closed_on_ten_references(self) -> None:
        try:
            with tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                rows = (ANALYSIS_DIR / "binding-benchmark-run-2026-10-17" / "identities.csv").read_text(encoding="utf-8").splitlines()
                last_ref = max(i for i, line in enumerate(rows) if ",reference," in line)
                truncated = root / "identities.csv"
                truncated.write_text("\n".join(rows[:last_ref] + rows[last_ref + 1 :]) + "\n", encoding="utf-8")
                self._patch_inputs(root, truncated)
                with self.assertRaisesRegex(ValueError, "expected exactly 11 references"):
                    mod.run(root / "out")
        finally:
            self._restore()

    def test_fails_closed_on_short_library(self) -> None:
        try:
            with tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                rows = (ANALYSIS_DIR / "ocular-prodrug-library-2026-12-06" / "prodrug_library.csv").read_text(encoding="utf-8").splitlines()
                short = root / "library.csv"
                short.write_text("\n".join(rows[:-1]) + "\n", encoding="utf-8")
                mod.LIBRARY = short
                self._patch_inputs(root, mod.IDENTITIES)
                with self.assertRaisesRegex(ValueError, "expected exactly 29"):
                    mod.run(root / "out")
        finally:
            self._restore()

    def test_fails_closed_on_non_oxetane_kt939_pin(self) -> None:
        try:
            with tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                src = ANALYSIS_DIR / "kt939-comparison-run-2026-10-22" / "structures.csv"
                mutated = root / "structures.csv"
                mutated.write_text(
                    src.read_text(encoding="utf-8").replace(
                        mod.CANONICAL_KT939, "CC(C)CC(=O)Nc1nc(-c2ccc(O)cc2O)cs1"
                    ),
                    encoding="utf-8",
                )
                mod.KT939_STRUCTURES = mutated
                self._patch_inputs(root, mod.IDENTITIES)
                with self.assertRaisesRegex(ValueError, "differs from canonical oxetane"):
                    mod.run(root / "out")
        finally:
            self._restore()

    def test_fails_closed_on_input_pin_drift(self) -> None:
        try:
            with tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                self._patch_inputs(root, mod.IDENTITIES)
                assumptions = json.loads(mod.ASSUMPTIONS.read_text(encoding="utf-8"))
                assumptions["input_pins"]["binding_reference_identities_sha256"] = "0" * 64
                mod.ASSUMPTIONS.write_text(json.dumps(assumptions, indent=2), encoding="utf-8")
                with self.assertRaisesRegex(ValueError, "input pin drift"):
                    mod.run(root / "out")
        finally:
            self._restore()


if __name__ == "__main__":
    unittest.main()
