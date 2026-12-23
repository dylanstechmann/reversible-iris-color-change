"""Mutation and contract tests for the independent identifiability verifier."""
from __future__ import annotations

import copy
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ANALYSIS = Path(__file__).resolve().parent
REPO_ROOT = ANALYSIS.parent
if str(ANALYSIS) not in sys.path:
    sys.path.insert(0, str(ANALYSIS))

import verify_washout_identifiability as verifier

COMMITTED_RUN = ANALYSIS / "washout-identifiability-sweep-run-2026-12-15"
ASSUMPTIONS = ANALYSIS / "washout_identifiability_assumptions.json"


def _copy_run(tmp: Path) -> Path:
    destination = tmp / "run"
    shutil.copytree(COMMITTED_RUN, destination)
    return destination


def _update_output_metadata(run: Path, name: str) -> None:
    receipt_path = run / "receipt.json"
    receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
    path = run / name
    receipt["outputs"][name] = {
        "bytes": path.stat().st_size,
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
    }
    receipt_path.write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def _mutate_results(run: Path, mutate) -> None:
    path = run / "results.json"
    results = json.loads(path.read_text(encoding="utf-8"))
    mutate(results)
    path.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    _update_output_metadata(run, "results.json")


def _mutate_receipt(run: Path, mutate) -> None:
    path = run / "receipt.json"
    receipt = json.loads(path.read_text(encoding="utf-8"))
    mutate(receipt)
    path.write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def _first_fit(results: dict) -> dict:
    return results["cells"][0]["fits"][0]


def _first_observation(results: dict) -> dict:
    return _first_fit(results)["observations"]


def _first_cell(results: dict) -> dict:
    return results["cells"][0]


def _mutate_first_below_lod_true_signal(results: dict, value: float | None) -> None:
    for cell in results["cells"]:
        for fit in cell["fits"]:
            observation = fit["observations"]
            for index, status in enumerate(observation["old_fraction_status"]):
                if status == "below_lod":
                    observation["old_fraction_true_signal"][index] = value
                    return
    raise AssertionError("no below_lod observation found")


def _mutate_first_below_lod_inconsistent_signal(results: dict) -> None:
    for cell in results["cells"]:
        for fit in cell["fits"]:
            observation = fit["observations"]
            for index, status in enumerate(observation["old_fraction_status"]):
                if status == "below_lod":
                    observation["old_fraction_true_signal"][index] = min(1.0, observation["lod"] + 0.5)
                    return
    raise AssertionError("no below_lod observation found")


def _first_evaluable_metric(results: dict) -> dict:
    for cell in results["cells"]:
        for fit in cell["fits"]:
            for name in verifier.METRIC_NAMES:
                entry = fit["metrics"][name]
                if entry["ci95_width"] is not None:
                    return entry
    raise AssertionError("no evaluable metric found")


def _mutate_first_numeric_old_fraction(results: dict) -> None:
    for cell in results["cells"]:
        for fit in cell["fits"]:
            observation = fit["observations"]
            for index, status in enumerate(observation["old_fraction_status"]):
                if status in verifier.NUMERIC_OBSERVATION_STATUSES:
                    observation["old_fraction"][index] = observation["old_fraction"][index] + 0.05
                    return
    raise AssertionError("no numeric old observation found")


class VerifierPositiveAndTamperTests(unittest.TestCase):
    def test_committed_run_verifies_with_optional_receipt_sha(self):
        result = verifier.verify_run(COMMITTED_RUN, ASSUMPTIONS)
        self.assertTrue(result["ok"])
        self.assertEqual(result["outputs_verified"], 2)
        self.assertEqual(result["sources_verified"], 4)
        self.assertEqual(result["grid_cells_verified"], 192)
        self.assertEqual(result["arm_fits_verified"], 768)
        self.assertTrue(result["metadata_cross_checks"])
        self.assertIn("not established by file hashes", result["scientific_validity"])
        receipt_sha = hashlib.sha256((COMMITTED_RUN / "receipt.json").read_bytes()).hexdigest()
        pinned = verifier.verify_run(
            COMMITTED_RUN, ASSUMPTIONS, expected_receipt_sha256=receipt_sha,
        )
        self.assertEqual(pinned["receipt_sha256"], receipt_sha)
        with self.assertRaisesRegex(ValueError, "64 lowercase hexadecimal"):
            verifier.verify_run(COMMITTED_RUN, ASSUMPTIONS, expected_receipt_sha256="bad")
        wrong = "0" * 64
        if wrong == receipt_sha:
            wrong = "1" * 64
        with self.assertRaisesRegex(ValueError, "expected SHA-256"):
            verifier.verify_run(COMMITTED_RUN, ASSUMPTIONS, expected_receipt_sha256=wrong)

    def test_tampering_output_and_source_fails_closed(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = _copy_run(Path(tmp))
            (run / "results.json").write_bytes((run / "results.json").read_bytes() + b" ")
            with self.assertRaises(ValueError):
                verifier.verify_run(run, ASSUMPTIONS)
        with tempfile.TemporaryDirectory() as tmp:
            temp = Path(tmp)
            run = _copy_run(temp)
            analysis_dir = temp / "analysis"
            analysis_dir.mkdir()
            for name in verifier.EXPECTED_SOURCES:
                shutil.copy2(ANALYSIS / name, analysis_dir / name)
            (analysis_dir / "washout_model.py").write_bytes(
                (analysis_dir / "washout_model.py").read_bytes() + b"\n# drift\n"
            )
            with self.assertRaisesRegex(ValueError, "source hash mismatch"):
                verifier.verify_run(run, ASSUMPTIONS, analysis_dir=analysis_dir)

    def test_duplicate_json_keys_fail_closed(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = _copy_run(Path(tmp))
            path = run / "results.json"
            text = path.read_text(encoding="utf-8")
            mutated = text.replace('"schema_version":', '"schema_version": "dup", "schema_version":', 1)
            self.assertNotEqual(mutated, text)
            path.write_text(mutated, encoding="utf-8")
            _update_output_metadata(run, "results.json")
            with self.assertRaisesRegex(ValueError, "duplicate JSON key"):
                verifier.verify_run(run, ASSUMPTIONS)
        with tempfile.TemporaryDirectory() as tmp:
            run = _copy_run(Path(tmp))
            receipt_path = run / "receipt.json"
            text = receipt_path.read_text(encoding="utf-8")
            mutated = text.replace('"schema_version":', '"schema_version": "dup", "schema_version":', 1)
            receipt_path.write_text(mutated, encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "duplicate JSON key"):
                verifier.verify_run(run, ASSUMPTIONS)

    def test_schema_and_claim_drift_fail_closed(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = _copy_run(Path(tmp))
            _mutate_results(run, lambda data: data.__setitem__("schema_version", "drift/1"))
            with self.assertRaisesRegex(ValueError, "schema drift"):
                verifier.verify_run(run, ASSUMPTIONS)
        with tempfile.TemporaryDirectory() as tmp:
            run = _copy_run(Path(tmp))
            _mutate_results(run, lambda data: data.__setitem__("gate_passage", True))
            with self.assertRaisesRegex(ValueError, "claim boundary drift"):
                verifier.verify_run(run, ASSUMPTIONS)
        with tempfile.TemporaryDirectory() as tmp:
            run = _copy_run(Path(tmp))
            receipt_path = run / "receipt.json"
            receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
            receipt["assay_lod_established"] = True
            receipt_path.write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "claim boundary drift"):
                verifier.verify_run(run, ASSUMPTIONS)

    def test_missing_outputs_exact_sets_and_path_escape_fail_closed(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = _copy_run(Path(tmp))
            (run / "SWEEP_REPORT.md").unlink()
            with self.assertRaisesRegex(ValueError, "entry set mismatch"):
                verifier.verify_run(run, ASSUMPTIONS)
        with tempfile.TemporaryDirectory() as tmp:
            run = _copy_run(Path(tmp))
            (run / "unexpected_dir").mkdir()
            with self.assertRaisesRegex(ValueError, "entry set mismatch"):
                verifier.verify_run(run, ASSUMPTIONS)
        with tempfile.TemporaryDirectory() as tmp:
            run = _copy_run(Path(tmp))
            receipt_path = run / "receipt.json"
            receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
            del receipt["outputs"]["SWEEP_REPORT.md"]
            receipt_path.write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "exactly results.json"):
                verifier.verify_run(run, ASSUMPTIONS)
        with tempfile.TemporaryDirectory() as tmp:
            run = _copy_run(Path(tmp))
            receipt_path = run / "receipt.json"
            receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
            results_spec = receipt["outputs"]["results.json"]
            receipt["outputs"] = {"../results.json": results_spec}
            receipt_path.write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "escapes allowed directory"):
                verifier.verify_run(run, ASSUMPTIONS)


class VerifierSemanticMutationTests(unittest.TestCase):
    def test_censored_zero_encoding_fails_closed(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = _copy_run(Path(tmp))

            def mutate(results):
                for cell in results["cells"]:
                    for fit in cell["fits"]:
                        observation = fit["observations"]
                        for index, status in enumerate(observation["old_fraction_status"]):
                            if status == "below_lod":
                                self.assertIsNone(observation["old_fraction"][index])
                                observation["old_fraction"][index] = 0.0
                                return
                self.fail("committed run must contain a below_lod observation")

            _mutate_results(run, mutate)
            with self.assertRaisesRegex(ValueError, "below-LOD observation must be null"):
                verifier.verify_run(run, ASSUMPTIONS)

    def test_bad_censor_counts_fail_closed(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = _copy_run(Path(tmp))

            def mutate(results):
                results["cells"][0]["summary"]["censoring_counts"]["below_lod"] += 1

            _mutate_results(run, mutate)
            with self.assertRaisesRegex(ValueError, "censoring"):
                verifier.verify_run(run, ASSUMPTIONS)

    def test_missing_reference_fails_closed(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = _copy_run(Path(tmp))

            def mutate(results):
                results["reference_cell_ids"].pop(verifier.EXPECTED_TRUTH_IDS[0])

            _mutate_results(run, mutate)
            with self.assertRaisesRegex(ValueError, "reference_cell_ids"):
                verifier.verify_run(run, ASSUMPTIONS)

    def test_forbidden_pooling_fails_closed(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = _copy_run(Path(tmp))

            def mutate(results):
                results["literature_boundary"]["pooled_metrics"] = {"all_truth_cases": 1}

            _mutate_results(run, mutate)
            with self.assertRaisesRegex(ValueError, "forbidden pooled metric key"):
                verifier.verify_run(run, ASSUMPTIONS)
        with tempfile.TemporaryDirectory() as tmp:
            run = _copy_run(Path(tmp))
            _mutate_results(run, lambda data: data.__setitem__("cross_truth_pooling_performed", True))
            with self.assertRaisesRegex(ValueError, "cross_truth_pooling_performed"):
                verifier.verify_run(run, ASSUMPTIONS)

    def test_non_evaluable_width_ratio_mutation_fails_closed(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = _copy_run(Path(tmp))

            def mutate(results):
                cell = results["cells"][0]
                arm = results["arms"][0]
                metric = cell["summary"]["per_arm"][arm]["metrics"]["m_old0"]
                metric["status"] = "not_evaluable_no_finite_intervals"
                metric["reference_relative_width_ratio"] = 1.0

            _mutate_results(run, mutate)
            with self.assertRaisesRegex(ValueError, "non-evaluable metric summary has a width ratio"):
                verifier.verify_run(run, ASSUMPTIONS)

    def test_receipt_metadata_mutations_fail_closed(self):
        mutations = {
            "n_cells=999": lambda r: r["grid"].__setitem__("n_cells", 999),
            "owner_approved_status": lambda r: r["proposed_reference_coordinate"].__setitem__("status", "owner_approved"),
            "reversed_truth_order": lambda r: r.__setitem__("truth_case_order", list(reversed(r["truth_case_order"]))),
            "wrong_seeds": lambda r: r["seeds"].__setitem__("master", r["seeds"]["master"] + 1),
            "wrong_date": lambda r: r.__setitem__("date", "2026-12-16"),
            "wrong_fit_settings": lambda r: r["fit_settings"].__setitem__("max_nfev", 1),
            "wrong_reference_ids": lambda r: r["reference_cell_ids"].__setitem__(
                verifier.EXPECTED_TRUTH_IDS[0], "wrong-reference-cell"
            ),
        }
        for label, mutate in mutations.items():
            with self.subTest(mutation=label), tempfile.TemporaryDirectory() as tmp:
                run = _copy_run(Path(tmp))
                _mutate_receipt(run, mutate)
                with self.assertRaises(ValueError):
                    verifier.verify_run(run, ASSUMPTIONS)

    def test_results_metadata_mutations_after_receipt_rehash_fail_closed(self):
        mutations = {
            "grid_n_cells_999": lambda r: r["grid"].__setitem__("n_cells", 999),
            "owner_approved_status": lambda r: r["proposed_reference_coordinate"].__setitem__("status", "owner_approved"),
            "reversed_truth_order": lambda r: r.__setitem__("truth_case_order", list(reversed(r["truth_case_order"]))),
            "wrong_seeds": lambda r: r["seeds"].__setitem__("master", r["seeds"]["master"] + 1),
            "wrong_date": lambda r: r.__setitem__("date", "2026-12-16"),
            "wrong_fit_settings": lambda r: r["fit_settings"].__setitem__("max_nfev", 1),
            "wrong_reference_ids": lambda r: r["reference_cell_ids"].__setitem__(
                verifier.EXPECTED_TRUTH_IDS[0], "wrong-reference-cell"
            ),
        }
        for label, mutate in mutations.items():
            with self.subTest(mutation=label), tempfile.TemporaryDirectory() as tmp:
                run = _copy_run(Path(tmp))
                _mutate_results(run, mutate)
                with self.assertRaises(ValueError):
                    verifier.verify_run(run, ASSUMPTIONS)

    def test_internal_record_consistency_mutations_fail_closed(self):
        mutations = {
            "true_signal": (
                lambda results: _mutate_first_below_lod_true_signal(results, None),
                "true signal",
            ),
            "true_signal_value": (
                lambda results: _mutate_first_below_lod_inconsistent_signal(results),
                "status inconsistent with LOD",
            ),
            "clipping_timepoint_count": (
                lambda results: _first_observation(results)["clipping"].__setitem__("total_timepoints", 99),
                "clipping timepoint count mismatch",
            ),
            "clipping_aggregate_count": (
                lambda results: _first_cell(results)["summary"]["censoring_counts"].__setitem__(
                    "clipped_compound_timepoints",
                    _first_cell(results)["summary"]["censoring_counts"]["clipped_compound_timepoints"] + 1,
                ),
                "cell censoring count mismatch",
            ),
            "ci_width": (
                lambda results: _first_evaluable_metric(results).__setitem__(
                    "ci95_width", _first_evaluable_metric(results)["ci95_width"] + 0.1
                ),
                "ci width",
            ),
            "covered_truth": (
                lambda results: _first_evaluable_metric(results).__setitem__(
                    "covered_truth", not _first_evaluable_metric(results)["covered_truth"]
                ),
                "covered_truth",
            ),
            "bias_consistency": (
                lambda results: _first_evaluable_metric(results).__setitem__(
                    "bias", _first_evaluable_metric(results)["bias"] + 0.1
                ),
                "bias",
            ),
            "old_preclip_value": (
                lambda results: _mutate_first_numeric_old_fraction(results),
                "observed value",
            ),
        }
        for label, (mutate, pattern) in mutations.items():
            with self.subTest(mutation=label), tempfile.TemporaryDirectory() as tmp:
                run = _copy_run(Path(tmp))
                _mutate_results(run, mutate)
                with self.assertRaisesRegex(ValueError, pattern, msg=label):
                    verifier.verify_run(run, ASSUMPTIONS)

    def test_derived_summary_and_scope_mutations_fail_closed(self):
        mutations = {
            "cell_outcome_counts": lambda r: r["truth_case_summaries"][verifier.EXPECTED_TRUTH_IDS[0]]["cell_outcome_counts"].__setitem__(
                "cells_with_all_fits_evaluable_descriptively",
                r["truth_case_summaries"][verifier.EXPECTED_TRUTH_IDS[0]]["cell_outcome_counts"]["cells_with_all_fits_evaluable_descriptively"] + 1,
            ),
            "false_precision_ids": lambda r: r["truth_case_summaries"][verifier.EXPECTED_TRUTH_IDS[0]]["false_precision_cell_ids"].append("bogus"),
            "wide_ci_ids": lambda r: r["truth_case_summaries"][verifier.EXPECTED_TRUTH_IDS[0]]["wide_ci_cell_ids"].append("bogus"),
            "crossings": lambda r: r["truth_case_summaries"][verifier.EXPECTED_TRUTH_IDS[0]]["first_grid_crossings"]["lod_loq_id"]["wide_ci"].__setitem__(
                "first_level_with_any_fit", "bogus"
            ),
            "lod_slice": lambda r: r["truth_case_summaries"][verifier.EXPECTED_TRUTH_IDS[0]]["lod_slice_at_reference_other_axes"][0].__setitem__(
                "median_ci95_width_m_old0",
                r["truth_case_summaries"][verifier.EXPECTED_TRUTH_IDS[0]]["lod_slice_at_reference_other_axes"][0]["median_ci95_width_m_old0"] + 0.1,
            ),
            "criterion_status": lambda r: r["truth_case_summaries"][verifier.EXPECTED_TRUTH_IDS[0]]["proposed_gate_reference_coordinate_status"].__setitem__(
                "criterion_status", "owner_approved"
            ),
            "truth_n_cells_zero": lambda r: r["truth_case_summaries"][verifier.EXPECTED_TRUTH_IDS[0]].__setitem__("n_cells", 0),
            "grid_n_cells_zero": lambda r: r["grid"].__setitem__("n_cells", 0),
            "inference_scope": lambda r: r.__setitem__("inference_scope", "pooled_probability_sample"),
        }
        for label, mutate in mutations.items():
            with self.subTest(mutation=label), tempfile.TemporaryDirectory() as tmp:
                run = _copy_run(Path(tmp))
                _mutate_results(run, mutate)
                with self.assertRaises(ValueError, msg=label):
                    verifier.verify_run(run, ASSUMPTIONS)

    def test_runtime_version_mutations_fail_closed(self):
        for key in ("python", "numpy", "scipy"):
            with self.subTest(key=key), tempfile.TemporaryDirectory() as tmp:
                run = _copy_run(Path(tmp))
                _mutate_receipt(run, lambda receipt, key=key: receipt.__setitem__(key, "0.0.0"))
                with self.assertRaisesRegex(ValueError, "version mismatch"):
                    verifier.verify_run(run, ASSUMPTIONS)

    def test_truth_effects_and_metric_truth_mutations_fail_closed(self):
        mutations = {
            "true_parameters": lambda results: results["cells"][0]["fits"][0]["true_parameters"].__setitem__("m_old0", 0.999),
            "effects_empty": lambda results: results["cells"][0]["fits"][0].__setitem__("effects", {}),
            "metric_truth": lambda results: _first_evaluable_metric(results).__setitem__(
                "truth", _first_evaluable_metric(results)["truth"] + 0.1
            ),
        }
        for label, mutate in mutations.items():
            with self.subTest(mutation=label), tempfile.TemporaryDirectory() as tmp:
                run = _copy_run(Path(tmp))
                _mutate_results(run, mutate)
                with self.assertRaises(ValueError, msg=label):
                    verifier.verify_run(run, ASSUMPTIONS)

    def test_cli_success_reports_hashes_only_boundary(self):
        proc = subprocess.run(
            [sys.executable, "-B", str(ANALYSIS / "verify_washout_identifiability.py"),
             "--run", str(COMMITTED_RUN), "--assumptions", str(ASSUMPTIONS)],
            capture_output=True, text=True, check=False,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr)
        payload = json.loads(proc.stdout)
        self.assertTrue(payload["ok"])
        self.assertEqual(payload["scientific_validity"], "not established by file hashes")


if __name__ == "__main__":
    unittest.main()
