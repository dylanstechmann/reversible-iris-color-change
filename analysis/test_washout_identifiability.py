"""Tests for the additive synthetic old-fraction identifiability sweep."""
from __future__ import annotations

import copy
import hashlib
import json
import math
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

import numpy as np

ANALYSIS = Path(__file__).resolve().parent
if str(ANALYSIS) not in sys.path:
    sys.path.insert(0, str(ANALYSIS))

import simulate_washout_identifiability as cli
import washout_identifiability as mod
from washout_identifiability import (
    ARM_NAMES,
    METRIC_NAMES,
    NOISE_KEYS,
    TRUTH_IDS,
    build_carryover_old_signal,
    build_common_draws,
    build_observation_record,
    classify_fit_status,
    count_observation_statuses,
    execute_sweep,
    fit_observation_record,
    grid_cells,
    load_strict_json,
    validate_identifiability_assumptions,
)

ASSUMPTIONS_PATH = ANALYSIS / "washout_identifiability_assumptions.json"
CONFIG = load_strict_json(ASSUMPTIONS_PATH)


def small_config(*, replicates: int = 1, master: int | None = None) -> dict:
    cfg = copy.deepcopy(CONFIG)
    cfg["grid_axes"]["lod_loq_pairs"] = [
        cfg["grid_axes"]["lod_loq_pairs"][0],
        cfg["grid_axes"]["lod_loq_pairs"][2],
    ]
    cfg["grid_axes"]["old_fraction_sd"] = [0.0]
    cfg["grid_axes"]["other_readout_multiplier"] = [1.0]
    cfg["grid_axes"]["carryover"] = [0.0]
    cfg["replicates"] = replicates
    if master is not None:
        cfg["seeds"]["master"] = master
    return cfg


def fake_draw(config: dict, old, new, *, compound=None) -> dict:
    old_array = np.asarray(old, dtype=float)
    new_array = np.asarray(new, dtype=float)
    times = np.asarray(config["timepoints_days"], dtype=float)
    if compound is None:
        compound = np.zeros_like(times)
    simulation = {
        "time": times,
        "old": old_array,
        "new": new_array,
        "total": old_array + new_array,
        "compound": np.asarray(compound, dtype=float),
    }
    noise_z = {key: np.zeros(times.shape, dtype=float) for key in NOISE_KEYS}
    arms = {
        arm: {
            "effective_true_parameters": copy.deepcopy(
                config["truth_cases"]["persistent_low_turnover_old_pool"]["synthetic_ground_truths"][arm]
            ),
            "simulation": simulation,
            "noise_z": noise_z,
        }
        for arm in ARM_NAMES
    }
    return {"system_effects": {}, "pair_effects": {}, "arms": arms}


def metric_stub(width: float, bias: float, *, covered: bool = False) -> dict:
    return {
        name: {
            "normalized_ci95_width": width,
            "normalized_absolute_bias": bias,
            "covered_truth": covered,
        }
        for name in METRIC_NAMES
    }


class ObservationSemanticsTests(unittest.TestCase):
    def test_below_lod_is_null_never_numeric_zero_and_fit_is_attempted(self):
        cfg = copy.deepcopy(CONFIG)
        draw = fake_draw(cfg, [0.05] * 5, [0.95] * 5)
        observation = build_observation_record(
            cfg, draw, ARM_NAMES[0], lod=0.25, loq=0.40,
            old_fraction_sd=0.0, other_readout_multiplier=1.0, carryover=0.0,
        )
        self.assertEqual(observation["old_fraction"], [None] * 5)
        self.assertEqual(observation["old_fraction_status"], ["below_lod"] * 5)
        self.assertNotIn(0.0, observation["old_fraction"])
        counts = count_observation_statuses(observation)
        self.assertEqual(counts["below_lod"], 5)
        self.assertEqual(counts["numeric_old_observations"], 0)
        self.assertTrue(counts["status_conserved"])
        truth = draw["arms"][ARM_NAMES[0]]["effective_true_parameters"]
        fit = fit_observation_record(
            cfg, observation, truth, 0.0,
            {"cell_id": "c", "truth_case": TRUTH_IDS[0], "arm": ARM_NAMES[0],
             "system": "MNT-1", "replicate": 0},
        )
        self.assertTrue(fit["fit_attempted"])
        self.assertTrue(fit["no_numeric_old_observations"])
        self.assertTrue(fit["all_old_observations_below_lod"])
        self.assertIn(fit["status"], mod.FIT_STATUSES)
        self.assertNotEqual(fit["status"], "not_evaluable_all_censored")

    def test_zero_total_is_undefined_not_zero(self):
        cfg = copy.deepcopy(CONFIG)
        draw = fake_draw(cfg, [0.0] * 5, [0.0] * 5)
        observation = build_observation_record(
            cfg, draw, ARM_NAMES[0], lod=0.0, loq=0.0,
            old_fraction_sd=0.0, other_readout_multiplier=1.0, carryover=0.0,
        )
        self.assertEqual(observation["old_fraction"], [None] * 5)
        self.assertEqual(observation["old_fraction_status"], ["undefined_zero_total"] * 5)
        self.assertEqual(observation["old_fraction_true_signal"], [None] * 5)
        counts = count_observation_statuses(observation)
        self.assertEqual(counts["undefined_zero_total"], 5)
        self.assertEqual(counts["numeric_old_observations"], 0)
        truth = draw["arms"][ARM_NAMES[0]]["effective_true_parameters"]
        fit = fit_observation_record(
            cfg, observation, truth, 0.0,
            {"cell_id": "c", "truth_case": TRUTH_IDS[0], "arm": ARM_NAMES[0],
             "system": "MNT-1", "replicate": 0},
        )
        self.assertTrue(fit["fit_attempted"])
        self.assertTrue(fit["no_numeric_old_observations"])
        self.assertFalse(fit["all_old_observations_below_lod"])
        self.assertIn(fit["status"], mod.FIT_STATUSES)

    def test_zero_old_and_zero_new_truth_semantics(self):
        cfg = copy.deepcopy(CONFIG)
        zero_old_signal, zero_old_defined = build_carryover_old_signal(
            np.asarray([0.0, 0.0]), np.asarray([1.0, 2.0]), 0.0,
        )
        self.assertTrue(bool(np.all(zero_old_defined)))
        self.assertTrue(np.allclose(zero_old_signal, 0.0))
        carried, _ = build_carryover_old_signal(
            np.asarray([0.0, 0.0]), np.asarray([1.0, 2.0]), 0.03,
        )
        self.assertTrue(np.allclose(carried, 0.03))
        zero_new_signal, zero_new_defined = build_carryover_old_signal(
            np.asarray([1.0, 2.0]), np.asarray([0.0, 0.0]), 0.03,
        )
        self.assertTrue(bool(np.all(zero_new_defined)))
        self.assertTrue(np.allclose(zero_new_signal, 1.0))
        zero_old_draw = fake_draw(cfg, [0.0] * 5, [0.8] * 5)
        zero_old_censored = build_observation_record(
            cfg, zero_old_draw, ARM_NAMES[0], lod=0.02, loq=0.05,
            old_fraction_sd=0.0, other_readout_multiplier=1.0, carryover=0.0,
        )
        self.assertEqual(zero_old_censored["old_fraction_status"], ["below_lod"] * 5)
        zero_old_numeric = build_observation_record(
            cfg, zero_old_draw, ARM_NAMES[0], lod=0.0, loq=0.0,
            old_fraction_sd=0.0, other_readout_multiplier=1.0, carryover=0.0,
        )
        self.assertEqual(zero_old_numeric["old_fraction_status"], ["above_loq"] * 5)
        self.assertEqual(zero_old_numeric["old_fraction"], [0.0] * 5)
        zero_new_draw = fake_draw(cfg, [0.8] * 5, [0.0] * 5)
        zero_new_numeric = build_observation_record(
            cfg, zero_new_draw, ARM_NAMES[0], lod=0.25, loq=0.40,
            old_fraction_sd=0.0, other_readout_multiplier=1.0, carryover=0.03,
        )
        self.assertEqual(zero_new_numeric["old_fraction_status"], ["above_loq"] * 5)
        self.assertEqual(zero_new_numeric["old_fraction"], [1.0] * 5)

    def test_carryover_direction_and_below_loq_inflated_sd(self):
        old = np.asarray([0.5, 0.1])
        new = np.asarray([0.5, 0.9])
        zero_carry, _ = build_carryover_old_signal(old, new, 0.0)
        carried, _ = build_carryover_old_signal(old, new, 0.03)
        self.assertTrue(np.all(carried > zero_carry))
        self.assertTrue(np.allclose(carried, (old + 0.03 * new) / (old + new)))
        # Carryover raises low old fractions more in relative terms.
        relative_increase_late = (carried[1] - zero_carry[1]) / zero_carry[1]
        relative_increase_early = (carried[0] - zero_carry[0]) / zero_carry[0]
        self.assertGreater(relative_increase_late, relative_increase_early)
        cfg = copy.deepcopy(CONFIG)
        # True signal 0.03 lies between LOD 0.02 and LOQ 0.05.
        draw = fake_draw(cfg, [0.03] * 5, [0.97] * 5)
        observation = build_observation_record(
            cfg, draw, ARM_NAMES[0], lod=0.02, loq=0.05,
            old_fraction_sd=0.005, other_readout_multiplier=1.0, carryover=0.0,
        )
        self.assertEqual(observation["old_fraction_status"], ["below_loq"] * 5)
        self.assertEqual(observation["below_loq_inflated_sd"], 0.025)
        self.assertEqual(observation["old_fraction_sigma"], [0.025] * 5)

    def test_clipping_is_recorded(self):
        cfg = copy.deepcopy(CONFIG)
        draw = fake_draw(cfg, [0.02] * 5, [0.98] * 5)
        for arm in ARM_NAMES:
            draw["arms"][arm]["noise_z"] = {
                key: np.zeros(5, dtype=float) for key in NOISE_KEYS
            }
            draw["arms"][arm]["noise_z"]["total"] = np.full(5, -100.0)
            draw["arms"][arm]["noise_z"]["compound"] = np.full(5, -100.0)
            draw["arms"][arm]["noise_z"]["cell_count"] = np.full(5, -100.0)
        observation = build_observation_record(
            cfg, draw, ARM_NAMES[0], lod=0.0, loq=0.0,
            old_fraction_sd=0.0, other_readout_multiplier=1.0, carryover=0.0,
        )
        self.assertTrue(observation["clipping"]["any_total"])
        self.assertTrue(observation["clipping"]["any_compound"])
        self.assertTrue(observation["clipping"]["any_cell_count"])
        self.assertEqual(observation["clipping"]["total_timepoints"], 5)
        self.assertEqual(observation["clipping"]["compound_timepoints"], 5)
        self.assertEqual(observation["clipping"]["cell_count_timepoints"], 5)
        self.assertEqual(count_observation_statuses(observation)["clipped_total_timepoints"], 5)
        self.assertEqual(count_observation_statuses(observation)["clipped_compound_timepoints"], 5)
        self.assertEqual(count_observation_statuses(observation)["clipped_cell_count_timepoints"], 5)
        self.assertTrue(all(value < 0 for value in observation["total_preclip"]))
        self.assertTrue(all(value < 0 for value in observation["compound_preclip"]))
        self.assertTrue(all(value < 0.01 for value in observation["cell_count_preclip"]))


class FitterClassificationTests(unittest.TestCase):
    def test_covariance_failure_is_not_zero_width(self):
        cfg = copy.deepcopy(CONFIG)
        draws = build_common_draws(cfg, TRUTH_IDS[0])
        observation = build_observation_record(
            cfg, draws[0], ARM_NAMES[0], lod=0.0, loq=0.0,
            old_fraction_sd=0.01, other_readout_multiplier=1.0, carryover=0.0,
        )
        truth = draws[0]["arms"][ARM_NAMES[0]]["effective_true_parameters"]
        x0 = np.asarray([cfg["initial_guess"][name] for name in mod.PARAM_NAMES], dtype=float)
        fake_result = SimpleNamespace(
            x=x0, success=True, cost=1.0, fun=np.ones(15), nfev=1, njev=0,
            status=1, message="fake", jac=None,
        )
        with mock.patch("washout_identifiability.optimize.least_squares", return_value=fake_result):
            fit = fit_observation_record(
                cfg, observation, truth, 0.0,
                {"cell_id": "c", "truth_case": TRUTH_IDS[0], "arm": ARM_NAMES[0],
                 "system": "MNT-1", "replicate": 0},
            )
        self.assertEqual(fit["status"], "not_evaluable_covariance")
        self.assertEqual(fit["covariance_status"], "not_evaluable")
        for name in METRIC_NAMES:
            self.assertIsNone(fit["metrics"][name]["ci95_width"])
            self.assertIsNotNone(fit["metrics"][name]["ci95_width"] is None)
            self.assertNotEqual(fit["metrics"][name]["ci95_width"], 0.0)

    def test_total_residual_uses_observed_cell_count(self):
        cfg = copy.deepcopy(CONFIG)
        draws = build_common_draws(cfg, TRUTH_IDS[0])
        observation = build_observation_record(
            cfg, draws[0], ARM_NAMES[0], lod=0.0, loq=0.0,
            old_fraction_sd=0.005, other_readout_multiplier=1.0, carryover=0.0,
        )
        truth = draws[0]["arms"][ARM_NAMES[0]]["effective_true_parameters"]
        self.assertTrue(any(abs(value - 1.0) > 1e-12 for value in observation["cell_count"]))
        params = np.asarray([truth[name] for name in mod.PARAM_NAMES], dtype=float)
        residuals = mod._residual_vector(params, cfg, observation, 0.0)
        times = np.asarray(cfg["timepoints_days"], dtype=float)
        simulation = mod.simulate_washout(times, **truth, hill=1.0)
        total_sigma = cfg["noise_levels"]["total_sd"]
        expected = (
            np.asarray(observation["total"]) * np.asarray(observation["cell_count"])
            - simulation["total"]
        ) / total_sigma
        old_formula = (np.asarray(observation["total"]) - simulation["total"]) / total_sigma
        self.assertTrue(np.allclose(residuals[:5], expected))
        self.assertFalse(np.allclose(expected, old_formula))

    def test_below_lod_residual_uses_conservative_censoring_sd(self):
        cfg = copy.deepcopy(CONFIG)
        draw = fake_draw(cfg, [0.01] * 5, [0.99] * 5)
        lod, loq, old_sd = 0.02, 0.40, 0.005
        observation = build_observation_record(
            cfg, draw, ARM_NAMES[0], lod=lod, loq=loq,
            old_fraction_sd=old_sd, other_readout_multiplier=1.0, carryover=0.0,
        )
        self.assertEqual(observation["old_fraction_status"], ["below_lod"] * 5)
        truth = draw["arms"][ARM_NAMES[0]]["effective_true_parameters"]
        params = np.asarray([truth[name] for name in mod.PARAM_NAMES], dtype=float)
        residuals = mod._residual_vector(params, cfg, observation, 0.0)
        times = np.asarray(cfg["timepoints_days"], dtype=float)
        simulation = mod.simulate_washout(times, **truth, hill=1.0)
        prediction = mod._predict_heavy_fraction(simulation, 0.0, 1e-12)
        censoring_sd = max(2.0 * old_sd, 0.5 * loq, cfg["fit_settings"]["sigma_floor"])
        expected_old_residuals = np.maximum(0.0, prediction - lod) / censoring_sd
        self.assertTrue(np.allclose(residuals[10:], expected_old_residuals))
        self.assertLess(max(residuals[10:]), max(np.maximum(0.0, prediction - lod) / max(old_sd, 1e-3)))

    def test_wide_vs_narrow_biased_classification(self):
        cfg = copy.deepcopy(CONFIG)
        self.assertEqual(
            classify_fit_status(metric_stub(0.6, 0.0), cfg),
            "practically_non_identifiable_wide_ci",
        )
        self.assertEqual(
            classify_fit_status(metric_stub(0.1, 0.10, covered=False), cfg),
            "falsely_precise_narrow_but_biased",
        )
        self.assertEqual(
            classify_fit_status(metric_stub(0.1, 0.10, covered=True), cfg),
            "evaluable_descriptively",
        )
        self.assertEqual(
            classify_fit_status(metric_stub(0.1, 0.01, covered=False), cfg),
            "evaluable_descriptively",
        )
        broken = metric_stub(0.1, 0.01)
        broken[METRIC_NAMES[0]]["normalized_ci95_width"] = None
        self.assertEqual(classify_fit_status(broken, cfg), "not_evaluable_covariance")

    def test_fit_success_on_clean_reference_cell(self):
        cfg = copy.deepcopy(CONFIG)
        draws = build_common_draws(cfg, TRUTH_IDS[0])
        observation = build_observation_record(
            cfg, draws[0], ARM_NAMES[0], lod=0.0, loq=0.0,
            old_fraction_sd=0.005, other_readout_multiplier=1.0, carryover=0.0,
        )
        truth = draws[0]["arms"][ARM_NAMES[0]]["effective_true_parameters"]
        fit = fit_observation_record(
            cfg, observation, truth, 0.0,
            {"cell_id": "c", "truth_case": TRUTH_IDS[0], "arm": ARM_NAMES[0],
             "system": "MNT-1", "replicate": 0},
        )
        self.assertIn(fit["status"], {
            "evaluable_descriptively", "practically_non_identifiable_wide_ci",
            "falsely_precise_narrow_but_biased",
        })
        self.assertEqual(fit["covariance_status"], "evaluable_linearized")
        self.assertGreater(fit["metrics"]["m_old0"]["ci95_width"], 0.0)


class DeterminismAndGridTests(unittest.TestCase):
    def test_common_random_numbers_and_seed_change(self):
        cfg = copy.deepcopy(CONFIG)
        draws_a = build_common_draws(cfg, TRUTH_IDS[0])
        draws_b = build_common_draws(cfg, TRUTH_IDS[0])
        for replicate in range(cfg["replicates"]):
            for arm in ARM_NAMES:
                for key in NOISE_KEYS:
                    self.assertTrue(np.array_equal(
                        draws_a[replicate]["arms"][arm]["noise_z"][key],
                        draws_b[replicate]["arms"][arm]["noise_z"][key],
                    ))
        obs_plain = build_observation_record(
            cfg, draws_a[0], ARM_NAMES[0], lod=0.0, loq=0.0,
            old_fraction_sd=0.0, other_readout_multiplier=1.0, carryover=0.0,
        )
        obs_noisy = build_observation_record(
            cfg, draws_a[0], ARM_NAMES[0], lod=0.0, loq=0.0,
            old_fraction_sd=0.02, other_readout_multiplier=4.0, carryover=0.0,
        )
        self.assertEqual(obs_plain["old_fraction_true_signal"], obs_noisy["old_fraction_true_signal"])
        self.assertNotEqual(obs_plain["total"], obs_noisy["total"])
        self.assertNotEqual(obs_plain["old_fraction"], obs_noisy["old_fraction"])
        changed = copy.deepcopy(cfg)
        changed["seeds"]["master"] = cfg["seeds"]["master"] + 1
        draws_changed = build_common_draws(changed, TRUTH_IDS[0])
        self.assertFalse(np.array_equal(
            draws_a[0]["arms"][ARM_NAMES[0]]["noise_z"]["total"],
            draws_changed[0]["arms"][ARM_NAMES[0]]["noise_z"]["total"],
        ))

    def test_documented_seed_hierarchy_matches_implementation(self):
        cfg = copy.deepcopy(CONFIG)
        truth_index = mod.TRUTH_IDS.index(TRUTH_IDS[0])
        system_index = cfg["system"]["system_index"]
        seed = cfg["seeds"]["master"]
        expected_system_rng = np.random.default_rng(
            np.random.SeedSequence([seed, mod.STREAM_SYSTEM, truth_index, system_index])
        )
        expected_system = {
            name: float(np.exp(expected_system_rng.normal(0.0, sd)))
            for name, sd in sorted(cfg["noise_levels"]["system_log_sd"].items())
        }
        draws = build_common_draws(cfg, TRUTH_IDS[0])
        self.assertEqual(draws[0]["system_effects"], expected_system)
        self.assertEqual(draws[1]["system_effects"], expected_system)
        draws_other_truth = build_common_draws(cfg, TRUTH_IDS[1])
        self.assertNotEqual(draws_other_truth[0]["system_effects"], expected_system)
        for replicate in range(cfg["replicates"]):
            expected_pair_rng = np.random.default_rng(
                np.random.SeedSequence([seed, mod.STREAM_PAIR, truth_index, system_index, replicate])
            )
            expected_pair = {
                name: float(np.exp(expected_pair_rng.normal(0.0, sd)))
                for name, sd in sorted(cfg["noise_levels"]["pair_log_sd"].items())
            }
            self.assertEqual(draws[replicate]["pair_effects"], expected_pair)
            expected_shared_rng = np.random.default_rng(
                np.random.SeedSequence([seed, mod.STREAM_SHARED_NOISE, truth_index, system_index, replicate])
            )
            expected_shared = {
                key: expected_shared_rng.normal(size=len(cfg["timepoints_days"]))
                for key in mod.NOISE_KEYS
            }
            arm_index = 0
            expected_arm_rng = np.random.default_rng(
                np.random.SeedSequence([seed, 40 + arm_index, truth_index, system_index, replicate])
            )
            independent = {
                key: expected_arm_rng.normal(size=len(cfg["timepoints_days"]))
                for key in mod.NOISE_KEYS
            }
            rho = cfg["noise_levels"]["pair_correlation"]
            for key in mod.NOISE_KEYS:
                expected_z = math.sqrt(rho) * expected_shared[key] + math.sqrt(1.0 - rho) * independent[key]
                self.assertTrue(np.allclose(
                    draws[replicate]["arms"][ARM_NAMES[0]]["noise_z"][key], expected_z
                ))

    def test_exact_cartesian_grid(self):
        cells = grid_cells(CONFIG)
        self.assertEqual(len(cells), 192)
        self.assertEqual(len({cell["cell_id"] for cell in cells}), 192)
        for truth_id in TRUTH_IDS:
            self.assertEqual(sum(1 for cell in cells if cell["truth_case"] == truth_id), 96)
        self.assertEqual(sum(1 for cell in cells if cell["proposed_gate_0_10_reference_coordinate"]), 48)
        axes = CONFIG["grid_axes"]
        expected = (
            2 * len(axes["lod_loq_pairs"]) * len(axes["old_fraction_sd"])
            * len(axes["other_readout_multiplier"]) * len(axes["carryover"])
        )
        self.assertEqual(len(cells), expected)
        self.assertEqual(sum(len(cell["cell_id"]) > 0 for cell in cells), 192)

    def test_validation_rejects_malformed_config(self):
        validate_identifiability_assumptions(CONFIG)
        with tempfile.TemporaryDirectory() as tmp:
            temp = Path(tmp)
            duplicate = temp / "duplicate.json"
            duplicate.write_text('{"a": 1, "a": 2}\n', encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "duplicate JSON key"):
                load_strict_json(duplicate)
            nonfinite = temp / "nan.json"
            nonfinite.write_text('{"a": NaN}\n', encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "non-finite JSON constant"):
                load_strict_json(nonfinite)
        bad = copy.deepcopy(CONFIG)
        bad["grid_axes"]["lod_loq_pairs"][1]["loq"] = 0.01
        with self.assertRaisesRegex(ValueError, "lod <= loq"):
            validate_identifiability_assumptions(bad)
        bad = copy.deepcopy(CONFIG)
        del bad["limitations"]
        with self.assertRaisesRegex(ValueError, "config keys mismatch"):
            validate_identifiability_assumptions(bad)
        bad = copy.deepcopy(CONFIG)
        bad["claim_boundary"]["gate_passage"] = True
        with self.assertRaisesRegex(ValueError, "claim_boundary"):
            validate_identifiability_assumptions(bad)
        bad = copy.deepcopy(CONFIG)
        bad["reference_cell"]["lod"] = 0.123
        with self.assertRaisesRegex(ValueError, "reference_cell lod/loq"):
            validate_identifiability_assumptions(bad)
        bad = copy.deepcopy(CONFIG)
        bad["timepoints_days"] = [0, 3, 7, 14]
        with self.assertRaisesRegex(ValueError, "timepoints_days"):
            validate_identifiability_assumptions(bad)
        bad = copy.deepcopy(CONFIG)
        bad["noise_levels"]["total_sd"] = float("nan")
        with self.assertRaisesRegex(ValueError, "finite"):
            validate_identifiability_assumptions(bad)


class CliReplayAndClaimTests(unittest.TestCase):
    def test_report_language_reflects_attempted_censored_fits(self):
        results = json.loads(
            (ANALYSIS / "washout-identifiability-sweep-run-2026-12-15" / "results.json")
            .read_text(encoding="utf-8")
        )
        report = cli.build_report(results)
        stale = "All-censored or zero-old-observation cases are not evaluable with null widths/ratios."
        self.assertNotIn(stale, report)
        self.assertIn("All fits are attempted using one-sided constraints", report)
        self.assertIn("no-numeric-old status is recorded", report)
        committed = (
            ANALYSIS / "washout-identifiability-sweep-run-2026-12-15" / "SWEEP_REPORT.md"
        ).read_text(encoding="utf-8")
        self.assertNotIn(stale, committed)
        self.assertIn("All fits are attempted using one-sided constraints", committed)
        self.assertIn("no-numeric-old status is recorded", committed)

    def test_deterministic_replay_claim_boundary_and_no_overwrite(self):
        cfg = small_config(replicates=1)
        with tempfile.TemporaryDirectory() as tmp:
            temp = Path(tmp)
            assumptions = temp / "assumptions.json"
            assumptions.write_text(json.dumps(cfg, indent=2) + "\n", encoding="utf-8")
            out1 = temp / "run1"
            out2 = temp / "run2"
            cli.run(assumptions, out1)
            cli.run(assumptions, out2)
            for name in ("results.json", "SWEEP_REPORT.md", "receipt.json"):
                self.assertEqual((out1 / name).read_bytes(), (out2 / name).read_bytes(), name)
            results = json.loads((out1 / "results.json").read_text(encoding="utf-8"))
            receipt = json.loads((out1 / "receipt.json").read_text(encoding="utf-8"))
            self.assertEqual(results["claim_boundary"], cfg["claim_boundary"])
            self.assertEqual(receipt["claim_boundary"], cfg["claim_boundary"])
            for key, value in cfg["claim_boundary"].items():
                self.assertEqual(results[key], value)
                self.assertEqual(receipt[key], value)
            self.assertEqual(results["grid"]["n_cells"], 4)
            self.assertEqual(results["grid"]["n_arm_fits"], 8)
            report = (out1 / "SWEEP_REPORT.md").read_text(encoding="utf-8")
            self.assertIn("proposed_not_owner_approved", report)
            self.assertIn("not an experimental LOD study", report)
            self.assertIn("not_reached_within_grid", report)
            before = (out1 / "results.json").read_bytes()
            with self.assertRaises(FileExistsError):
                cli.run(assumptions, out1)
            self.assertEqual((out1 / "results.json").read_bytes(), before)
            cfg2 = copy.deepcopy(cfg)
            cfg2["seeds"]["master"] = cfg["seeds"]["master"] + 1
            assumptions2 = temp / "assumptions2.json"
            assumptions2.write_text(json.dumps(cfg2, indent=2) + "\n", encoding="utf-8")
            out3 = temp / "run3"
            cli.run(assumptions2, out3)
            self.assertNotEqual((out1 / "results.json").read_bytes(), (out3 / "results.json").read_bytes())


FROZEN_HISTORICAL_HASHES = {
    "analysis/washout_model.py": "6a58ea3a760715ce66d3108d66420ae0568bfb9ee53815ee380cf77779989af2",
    "analysis/washout_design.py": "43bf3d394f0e1306ba477619963c08a4fae2b4ba5b4d06e7eeb83db08b83f898",
    "analysis/simulate_washout_design.py": "bef998a2a25075c6ae3392cda4d208f9b723b5ce6aaa2891aaa085e62ce9ce34",
    "analysis/fit_washout.py": "0d3b1f076c0a99fa7b639a2e366a7eeeb8a3320180b48d1ba3a09abb81fb1de9",
    "analysis/verify_artifacts.py": "97b12d05bd304b00aa92c76b7e02fe4086bf7ab4a488a4a6659fba933e6cfaaf",
    "analysis/washout_design_assumptions.json": "c16af9c21afaea313eb5bead6d229f67eb7c3e42b98c1e69378d19c81dc9ef3f",
    "analysis/washout-paired-design-simulation-run-2026-11-15/results.json": "15b93eb9598093d710c57f0074604968c39dd5fecc1f778e75523a8d2ad3a11d",
    "analysis/washout-paired-design-simulation-run-2026-11-15/MODEL_REPORT.md": "62c5b6c28afcb0fff1310a7edbeaee77bfc4579e05d58e7918eac60c38dfa67d",
    "analysis/washout-paired-design-simulation-run-2026-11-15/receipt.json": "1d148ac8e49a084824f42fedce94dfd74e1d621ce5d569e12329999ada575082",
    "research/evidence-gap-matrix.md": "c69398676b73286b799e742c7e756ffc0ce9928d62334f5f735edffebad8775e",
    "analysis/gate_criteria.json": "ce3c52322065695cc926b78c3cc00901d7a078d1d63c809fb72cb410eb848f96",
    "research/feasibility-verdict-v2.md": "1c66203a4466115d923b07197530836bd82e1130fbf4742484ab0eb596705924",
}


class FrozenHistoricalHashTests(unittest.TestCase):
    def test_frozen_historical_files_are_byte_unchanged(self):
        root = ANALYSIS.parent
        for rel, expected in FROZEN_HISTORICAL_HASHES.items():
            path = root / rel
            with self.subTest(path=rel):
                self.assertTrue(path.is_file(), rel)
                actual = hashlib.sha256(path.read_bytes()).hexdigest()
                self.assertEqual(actual, expected, rel)


if __name__ == "__main__":
    unittest.main()
