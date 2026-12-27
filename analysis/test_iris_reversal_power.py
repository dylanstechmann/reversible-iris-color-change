"""Focused tests for the additive Wave 25 iris reversal power and decision-rule modules."""
from __future__ import annotations

import copy
import hashlib
import json
import math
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

import iris_reversal_power as irp
import verify_iris_reversal_power as wave25_verifier

DOSSIER = REPO_ROOT / "analysis/iris-reversal-power-run-2026-12-23"
DECISION_RULE_PATH = DOSSIER / "decision_rule.json"
SENSITIVITY_PATH = DOSSIER / "sensitivity_grid.json"
ANCHORS_PATH = DOSSIER / "empirical_anchors.json"
PROTOCOL_PATH = DOSSIER / "REVERSAL_POWER_PROTOCOL.md"


def load(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def base_thresholds() -> dict[str, float]:
    return {
        "eot_meaningful_reduction": 5.0,
        "washout_meaningful_reduction": 5.0,
        "eot_no_reduction_equivalence_margin": 2.0,
        "washout_equivalence_margin": 3.0,
        "recovery_meaningful_threshold": 2.0,
        "synthesis_meaningful_lower": 10.0,
    }


def contrast(estimate: float, low: float, high: float) -> dict[str, float]:
    return {"estimate": estimate, "ci_low": low, "ci_high": high}


def tost(estimate: float, low: float, high: float, margin: float, equivalent: bool = True) -> dict:
    return {
        "equivalent": equivalent,
        "estimate": estimate,
        "margin": margin,
        "ci_low": low,
        "ci_high": high,
    }


def gate() -> dict:
    return {
        "passed": True,
        "timepoints": {"baseline": True, "end_of_exposure": True, "washout": True},
    }


def endpoint(
    eot: dict[str, float] | None = None,
    washout: dict[str, float] | None = None,
    recovery: dict[str, float] | None = None,
    eot_tost: dict | None = None,
    washout_tost: dict | None = None,
) -> dict:
    return {
        "contrasts": {
            "eot_net_reduction": eot,
            "washout_residual_reduction": washout,
            "recovery_from_eot": recovery,
        },
        "tost": {
            "eot_no_reduction": eot_tost,
            "washout_residual_vs_baseline": washout_tost,
        },
    }


def reversible_endpoint() -> dict:
    return endpoint(
        eot=contrast(12.0, 8.0, 16.0),
        washout=contrast(0.5, -1.0, 2.0),
        recovery=contrast(11.5, 7.0, 16.0),
        washout_tost=tost(0.5, -1.0, 2.0, 3.0),
    )


def valid_payload() -> dict:
    return {
        "schema": irp.PAYLOAD_SCHEMA,
        "analysis_context": {
            "experimental_unit": "donor",
            "paired": True,
            "vehicle_adjusted": True,
        },
        "thresholds": base_thresholds(),
        "gates": {
            "positive_control": gate(),
            "viability": gate(),
            "loq": gate(),
            "assay": gate(),
        },
        "synthesis": {
            "new_synthesis_measured": True,
            "melanogenesis_active_verified": True,
            "reduction_vs_control": contrast(30.0, 20.0, 40.0),
        },
        "endpoint_design": {"primary": "melanin_mass_log_ratio", "co_primary": []},
        "endpoints": {"melanin_mass_log_ratio": reversible_endpoint()},
    }


class PowerAndSensitivityTests(unittest.TestCase):
    def test_normal_mde_and_sample_size_formula_rounds_up(self) -> None:
        mde = irp.normal_mde(10.0, 10, 0.05, 0.8)
        expected = (1.9599639845400536 + 0.8416212335729144) * 10.0 / math.sqrt(10)
        self.assertAlmostEqual(mde, expected, places=12)
        self.assertAlmostEqual(mde, 8.859390348296595, places=12)
        self.assertEqual(irp.normal_sample_size(10.0, mde, 0.05, 0.8), 10)
        self.assertEqual(irp.normal_sample_size(10.0, 8.85, 0.05, 0.8), 11)
        self.assertEqual(irp.normal_sample_size(10.0, 9.0, 0.05, 0.8), 10)
        with self.assertRaises(ValueError):
            irp.normal_mde(10.0, 1, 0.05, 0.8)
        with self.assertRaises(ValueError):
            irp.normal_sample_size(10.0, 0.0, 0.05, 0.8)
        with self.assertRaises(ValueError):
            irp.normal_mde(0.0, 10, 0.05, 0.8)

    def test_log_ratio_and_conventional_reduction(self) -> None:
        r = irp.log_ratio_r(1.2, 1.0)
        self.assertAlmostEqual(r, 100.0 * math.log(1.2), places=12)
        self.assertAlmostEqual(irp.conventional_reduction_from_r(r), 100.0 * (1.0 - 1.0 / 1.2), places=12)
        self.assertAlmostEqual(irp.conventional_reduction_from_r(10.0), 9.51625819640405, places=12)
        adjusted = irp.vehicle_adjusted_log_ratio_reduction(1.2, 1.0, 1.1, 1.0)
        self.assertAlmostEqual(adjusted, r - irp.log_ratio_r(1.1, 1.0), places=12)
        with self.assertRaises(ValueError):
            irp.log_ratio_r(0.0, 1.0)

    def test_technical_replicates_never_increment_donor_n(self) -> None:
        rows = [{"donor_id": "D1"}, {"donor_id": "D2"}, {"donor_id": "D3"}]
        self.assertEqual(irp.validate_donor_pairs(rows), ["D1", "D2", "D3"])
        duplicate_rows = [{"donor_id": "D1", "well": "A1"}, {"donor_id": "D1", "well": "A2"}]
        with self.assertRaises(ValueError):
            irp.validate_donor_pairs(duplicate_rows)
        grid = load(SENSITIVITY_PATH)
        donors = {row["donors"] for row in grid["grid"]}
        self.assertEqual(donors, {3, 5, 8, 10, 15, 20, 30})
        self.assertEqual(len(grid["grid"]), 35)
        for row in grid["grid"]:
            self.assertIn(row["donors"], donors)
            self.assertFalse(row["technical_replicates_increment_donor_n"])
            self.assertTrue(row["assumption_only"])
            self.assertFalse(row["empirical_power"])

    def test_sensitivity_grid_is_assumption_only_and_recomputable(self) -> None:
        grid = load(SENSITIVITY_PATH)
        self.assertTrue(grid["assumption_only"])
        self.assertFalse(grid["empirical_power"])
        self.assertTrue(grid["not_empirical_power"])
        self.assertEqual(grid["planning_parameters"]["donors"], [3, 5, 8, 10, 15, 20, 30])
        self.assertEqual(grid["planning_parameters"]["paired_sds"], [5, 10, 20, 30, 50])
        for row in grid["grid"]:
            recomputed = irp.normal_mde(
                row["paired_sd"],
                row["donors"],
                grid["planning_parameters"]["alpha_two_sided"],
                grid["planning_parameters"]["target_power"],
            )
            self.assertEqual(row["normal_approx_mde"], irp.round_published(recomputed))
            self.assertTrue(row["assumption_only"])
            self.assertFalse(row["empirical_power"])
        worked = grid["worked_example"]
        self.assertTrue(worked["assumption_only"])
        self.assertFalse(worked["empirical_power"])
        self.assertEqual(worked["n_approx_for_delta_equal_to_normal_mde"], 10)
        self.assertEqual(worked["normal_mde_log_ratio_units"], 8.8594)
        self.assertEqual(worked["normal_mde_conventional_reduction_percent"], 8.4783)
        self.assertEqual(worked["log_ratio_conversion_example"]["conventional_reduction_percent"], 9.5163)
        self.assertEqual(worked["z_critical_two_sided"], 1.96)
        self.assertEqual(worked["z_power"], 0.8416)

    def test_tost_equivalence_power_and_planning(self) -> None:
        self.assertAlmostEqual(irp.tost_equivalence_power_approx(35, 10.0, 5.0, 0.05), 0.8108798088248084, places=12)
        self.assertGreaterEqual(irp.tost_equivalence_power_approx(35, 10.0, 5.0, 0.05), 0.8)
        self.assertLess(irp.tost_equivalence_power_approx(34, 10.0, 5.0, 0.05), 0.8)
        self.assertEqual(irp.tost_min_n_approx(10.0, 5.0, 0.05, 0.8), 35)
        self.assertEqual(irp.tost_min_n_approx(10.0, 10.0, 0.05, 0.8), 9)
        self.assertEqual(irp.tost_min_n_approx(5.0, 10.0, 0.05, 0.8), 3)
        theta = 5.0 * math.sqrt(35) / 10.0
        z = 1.6448536269514722
        expected = 2.0 * irp.NormalDist().cdf(theta - z) - 1.0
        self.assertAlmostEqual(irp.tost_equivalence_power_approx(35, 10.0, 5.0, 0.05), expected, places=12)

    @unittest.skipUnless(irp.scipy_available(), "SciPy not available; approximation-only mode")
    def test_exact_noncentral_t_against_normal_approximation(self) -> None:
        approx_mde = irp.normal_mde(10.0, 10, 0.05, 0.8)
        exact_mde = irp.exact_noncentral_t_mde(10.0, 10, 0.05, 0.8)
        self.assertGreater(exact_mde, approx_mde)
        self.assertAlmostEqual(exact_mde, 9.960013714553645, places=6)
        self.assertAlmostEqual(irp.exact_noncentral_t_power(10, exact_mde, 10.0, 0.05), 0.8, places=6)
        self.assertLess(irp.exact_noncentral_t_power(10, approx_mde, 10.0, 0.05), 0.8)
        approx_n = irp.normal_sample_size(10.0, approx_mde, 0.05, 0.8)
        exact_n = irp.exact_noncentral_t_sample_size(10.0, approx_mde, 0.05, 0.8)
        self.assertGreaterEqual(exact_n, approx_n)
        self.assertGreaterEqual(irp.exact_noncentral_t_power(exact_n, approx_mde, 10.0, 0.05), 0.8)
        self.assertLess(irp.exact_noncentral_t_power(exact_n - 1, approx_mde, 10.0, 0.05), 0.8)
        grid = load(SENSITIVITY_PATH)
        self.assertTrue(grid["implementation"]["exact_noncentral_t_available"])
        for row in grid["grid"]:
            self.assertIn("exact_noncentral_t_mde", row)
            self.assertGreater(row["exact_noncentral_t_mde"], row["normal_approx_mde"])


class ClassifierTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.rule = irp.load_decision_rule(DECISION_RULE_PATH)

    def classify(self, payload: dict) -> dict:
        return irp.classify(payload, self.rule)

    def test_full_return_to_baseline_is_reversible_not_attenuation(self) -> None:
        result = self.classify(valid_payload())
        self.assertEqual(result["category"], "reversible_net_reduction")
        self.assertEqual(result["category"], "reversible_net_reduction")
        self.assertNotEqual(result["category"], "attenuation_only")
        self.assertTrue(result["gates_passed"])

    def test_tost_consistency_fail_closed_regressions(self) -> None:
        eot_no_attenuation = valid_payload()
        eot_no_attenuation["endpoints"]["melanin_mass_log_ratio"] = endpoint(
            eot=contrast(4.0, 3.5, 4.5),
            eot_tost=tost(0.0, -1.0, 1.0, 2.0),
        )
        res = self.classify(eot_no_attenuation)
        self.assertEqual(res["category"], "indeterminate")
        self.assertIn("tost_estimate_contrast_mismatch:eot_no_reduction", res["reasons"])

        eot_tost_outside_margin = valid_payload()
        eot_tost_outside_margin["endpoints"]["melanin_mass_log_ratio"] = endpoint(
            eot=contrast(4.0, 3.5, 4.5),
            eot_tost=tost(4.0, 3.5, 4.5, 2.0),
        )
        res = self.classify(eot_tost_outside_margin)
        self.assertEqual(res["category"], "indeterminate")
        self.assertIn("tost_ci_outside_margin:eot_no_reduction", res["reasons"])

        washout_no_reverse = valid_payload()
        washout_no_reverse["endpoints"]["melanin_mass_log_ratio"] = endpoint(
            eot=contrast(12.0, 8.0, 16.0),
            washout=contrast(4.0, 3.5, 4.5),
            recovery=contrast(8.0, 7.0, 9.0),
            washout_tost=tost(0.0, -1.0, 1.0, 3.0),
        )
        res = self.classify(washout_no_reverse)
        self.assertEqual(res["category"], "indeterminate")
        self.assertIn("tost_estimate_contrast_mismatch:washout_residual_vs_baseline", res["reasons"])

        washout_tost_outside_margin = valid_payload()
        washout_tost_outside_margin["endpoints"]["melanin_mass_log_ratio"] = endpoint(
            eot=contrast(12.0, 8.0, 16.0),
            washout=contrast(4.0, 3.5, 4.5),
            recovery=contrast(8.0, 7.0, 9.0),
            washout_tost=tost(4.0, 3.5, 4.5, 3.0),
        )
        res = self.classify(washout_tost_outside_margin)
        self.assertEqual(res["category"], "indeterminate")
        self.assertIn("tost_ci_outside_margin:washout_residual_vs_baseline", res["reasons"])

        tost_not_within_contrast = valid_payload()
        tost_not_within_contrast["endpoints"]["melanin_mass_log_ratio"] = endpoint(
            eot=contrast(12.0, 8.0, 16.0),
            washout=contrast(0.0, -2.0, 2.0),
            recovery=contrast(12.0, 8.0, 16.0),
            washout_tost=tost(0.0, -2.5, 2.5, 3.0),
        )
        res = self.classify(tost_not_within_contrast)
        self.assertEqual(res["category"], "indeterminate")
        self.assertIn("tost_ci_not_within_contrast_ci:washout_residual_vs_baseline", res["reasons"])

        estimate_outside_tost_ci = valid_payload()
        estimate_outside_tost_ci["endpoints"]["melanin_mass_log_ratio"]["tost"]["washout_residual_vs_baseline"] = {
            "equivalent": True,
            "estimate": 0.5,
            "margin": 3.0,
            "ci_low": -1.0,
            "ci_high": 0.2,
        }
        res = self.classify(estimate_outside_tost_ci)
        self.assertEqual(res["category"], "indeterminate")
        self.assertIn("tost_estimate_outside_tost_ci:washout_residual_vs_baseline", res["reasons"])

        negative_residual = valid_payload()
        negative_residual["endpoints"]["melanin_mass_log_ratio"] = endpoint(
            eot=contrast(12.0, 8.0, 16.0),
            washout=contrast(-6.0, -7.0, -5.0),
            recovery=contrast(18.0, 17.0, 19.0),
            washout_tost=tost(-6.0, -7.0, -5.0, 3.0),
        )
        res = self.classify(negative_residual)
        self.assertEqual(res["category"], "indeterminate")
        self.assertIn("tost_ci_outside_margin:washout_residual_vs_baseline", res["reasons"])

        negative_with_positive_tost = valid_payload()
        negative_with_positive_tost["endpoints"]["melanin_mass_log_ratio"] = endpoint(
            eot=contrast(12.0, 8.0, 16.0),
            washout=contrast(-6.0, -7.0, -5.0),
            recovery=contrast(18.0, 17.0, 19.0),
            washout_tost=tost(0.0, -1.0, 1.0, 3.0),
        )
        res = self.classify(negative_with_positive_tost)
        self.assertEqual(res["category"], "indeterminate")
        self.assertIn("tost_estimate_contrast_mismatch:washout_residual_vs_baseline", res["reasons"])

        # Alpha=0.05 TOST equivalence (90% TOST CI inside [-margin, +margin], even when 95% contrast CI extends outside)
        valid_alpha05 = valid_payload()
        valid_alpha05["endpoints"]["melanin_mass_log_ratio"] = endpoint(
            eot=contrast(12.0, 8.0, 16.0),
            washout=contrast(0.0, -3.23, 3.23),
            recovery=contrast(12.0, 7.0, 17.0),
            washout_tost=tost(0.0, -2.71, 2.71, 3.0),
        )
        res = self.classify(valid_alpha05)
        self.assertEqual(res["category"], "reversible_net_reduction")

    def test_tost_error_fails_closed_even_when_contrast_is_meaningful(self) -> None:
        # Meaningful EOT + otherwise reversible washout, but contradictory EOT TOST error must fail closed.
        bad_eot_tost_rev = valid_payload()
        bad_eot_tost_rev["endpoints"]["melanin_mass_log_ratio"] = endpoint(
            eot=contrast(12.0, 8.0, 16.0),
            washout=contrast(0.5, -1.0, 2.0),
            recovery=contrast(11.5, 7.0, 16.0),
            eot_tost=tost(0.0, -1.0, 1.0, 2.0, equivalent=True),
            washout_tost=tost(0.5, -1.0, 2.0, 3.0, equivalent=True),
        )
        res = self.classify(bad_eot_tost_rev)
        self.assertEqual(res["category"], "indeterminate")
        self.assertIn("tost_estimate_contrast_mismatch:eot_no_reduction", res["reasons"])

        # Meaningful EOT + otherwise partially reversible, but EOT TOST outside margin must fail closed.
        bad_eot_tost_partial = valid_payload()
        bad_eot_tost_partial["endpoints"]["melanin_mass_log_ratio"] = endpoint(
            eot=contrast(15.0, 11.0, 19.0),
            washout=contrast(10.0, 6.0, 14.0),
            recovery=contrast(5.0, 3.0, 8.0),
            eot_tost=tost(15.0, 11.0, 19.0, 2.0, equivalent=True),
            washout_tost=tost(10.0, 6.0, 14.0, 3.0, equivalent=False),
        )
        res = self.classify(bad_eot_tost_partial)
        self.assertEqual(res["category"], "indeterminate")
        self.assertIn("tost_ci_outside_margin:eot_no_reduction", res["reasons"])

        # Meaningful EOT & washout + otherwise partially reversible, but contradictory washout TOST must fail closed.
        bad_washout_tost_partial = valid_payload()
        bad_washout_tost_partial["endpoints"]["melanin_mass_log_ratio"] = endpoint(
            eot=contrast(15.0, 11.0, 19.0),
            washout=contrast(10.0, 6.0, 14.0),
            recovery=contrast(5.0, 3.0, 8.0),
            washout_tost=tost(0.0, -1.0, 1.0, 3.0, equivalent=True),
        )
        res = self.classify(bad_washout_tost_partial)
        self.assertEqual(res["category"], "indeterminate")
        self.assertIn("tost_estimate_contrast_mismatch:washout_residual_vs_baseline", res["reasons"])

        # Meaningful EOT & washout + otherwise persistent, but washout TOST outside margin must fail closed.
        bad_washout_tost_persistent = valid_payload()
        bad_washout_tost_persistent["endpoints"]["melanin_mass_log_ratio"] = endpoint(
            eot=contrast(12.0, 8.0, 16.0),
            washout=contrast(11.5, 7.0, 16.0),
            recovery=contrast(0.5, -1.0, 1.0),
            washout_tost=tost(11.5, 7.0, 16.0, 3.0, equivalent=True),
        )
        res = self.classify(bad_washout_tost_persistent)
        self.assertEqual(res["category"], "indeterminate")
        self.assertIn("tost_ci_outside_margin:washout_residual_vs_baseline", res["reasons"])

        # Non-meaningful contrasts with TOST errors still preserve combined reasons.
        non_meaningful_eot = valid_payload()
        non_meaningful_eot["endpoints"]["melanin_mass_log_ratio"] = endpoint(
            eot=contrast(4.0, 3.5, 4.5),
            eot_tost=tost(0.0, -1.0, 1.0, 2.0, equivalent=True),
        )
        res = self.classify(non_meaningful_eot)
        self.assertEqual(res["category"], "indeterminate")
        self.assertIn("tost_estimate_contrast_mismatch:eot_no_reduction", res["reasons"])
        self.assertIn("eot_not_meaningful_and_not_equivalent_to_no_reduction", res["reasons"])

        non_meaningful_washout = valid_payload()
        non_meaningful_washout["endpoints"]["melanin_mass_log_ratio"] = endpoint(
            eot=contrast(12.0, 8.0, 16.0),
            washout=contrast(4.0, 3.5, 4.5),
            recovery=contrast(8.0, 7.0, 9.0),
            washout_tost=tost(0.0, -1.0, 1.0, 3.0, equivalent=True),
        )
        res = self.classify(non_meaningful_washout)
        self.assertEqual(res["category"], "indeterminate")
        self.assertIn("tost_estimate_contrast_mismatch:washout_residual_vs_baseline", res["reasons"])
        self.assertIn("washout_residual_not_meaningful_and_not_equivalent_to_baseline", res["reasons"])

    def test_unsigned_color_metric_variants_and_signed_color_families(self) -> None:
        for bad_metric in ("delta_e", "iris_ΔE00", "color_DeltaE00", "delta e00", "color_dE_00", "my_ciede2000"):
            self.assertTrue(irp.is_unsigned_color_difference_metric(bad_metric), bad_metric)
            payload = valid_payload()
            payload["endpoint_design"] = {"primary": bad_metric, "co_primary": []}
            payload["endpoints"] = {bad_metric: payload["endpoints"]["melanin_mass_log_ratio"]}
            res = self.classify(payload)
            self.assertEqual(res["category"], "indeterminate", bad_metric)
            self.assertTrue(any("forbidden_or_unsigned_primary_metric" in r for r in res["reasons"]), (bad_metric, res))

            co_payload = valid_payload()
            co_payload["endpoint_design"] = {
                "primary": "melanin_mass_log_ratio",
                "co_primary": ["melanin_mass_log_ratio", bad_metric],
            }
            co_payload["endpoints"][bad_metric] = copy.deepcopy(co_payload["endpoints"]["melanin_mass_log_ratio"])
            co_res = self.classify(co_payload)
            self.assertEqual(co_res["category"], "indeterminate", bad_metric)
            self.assertIn("co_primary_contains_forbidden_unsigned_metric", co_res["reasons"], (bad_metric, co_res))

        for signed_color in ("L_star", "a_star", "b_star", "L*", "a*", "b*", "color_Lstar"):
            self.assertFalse(irp.is_unsigned_color_difference_metric(signed_color), signed_color)
            self.assertEqual(irp._metric_family(signed_color), "color", signed_color)
            co_payload = valid_payload()
            co_payload["endpoint_design"] = {
                "primary": "melanin_mass_log_ratio",
                "co_primary": ["melanin_mass_log_ratio", signed_color],
            }
            co_payload["endpoints"][signed_color] = copy.deepcopy(co_payload["endpoints"]["melanin_mass_log_ratio"])
            co_res = self.classify(co_payload)
            self.assertEqual(co_res["category"], "reversible_net_reduction", (signed_color, co_res))

        non_string_co = valid_payload()
        non_string_co["endpoint_design"] = {
            "primary": "melanin_mass_log_ratio",
            "co_primary": ["melanin_mass_log_ratio", 123],
        }
        res = self.classify(non_string_co)
        self.assertEqual(res["category"], "indeterminate")
        self.assertIn("co_primary_contains_non_string_metric", res["reasons"])

    def test_exact_noncentral_t_mde_tiny_sigma_bracketing(self) -> None:
        if not irp.scipy_available():
            self.skipTest("SciPy unavailable")
        mde = irp.exact_noncentral_t_mde(1e-14, 10, 0.05, 0.80)
        self.assertTrue(math.isfinite(mde) and mde > 0.0)
        self.assertAlmostEqual(irp.exact_noncentral_t_power(10, mde, 1e-14, 0.05), 0.80, places=5)

    def test_recovery_identity_contradiction_is_indeterminate(self) -> None:
        payload = valid_payload()
        payload["endpoints"]["melanin_mass_log_ratio"] = endpoint(
            eot=contrast(12.0, 8.0, 16.0),
            washout=contrast(10.0, 6.0, 14.0),
            recovery=contrast(-5.0, -7.0, -3.0),
            washout_tost=tost(10.0, 6.0, 14.0, 3.0, equivalent=False),
        )
        result = self.classify(payload)
        self.assertEqual(result["category"], "indeterminate")
        self.assertIn("recovery_identity_mismatch", result["reasons"])

        tolerant = valid_payload()
        tolerant["endpoints"]["melanin_mass_log_ratio"] = endpoint(
            eot=contrast(12.0, 8.0, 16.0),
            washout=contrast(10.0, 6.0, 14.0),
            recovery=contrast(2.0000005, 1.0, 3.0),
            washout_tost=tost(10.0, 6.0, 14.0, 3.0, equivalent=False),
        )
        tolerant_result = self.classify(tolerant)
        self.assertEqual(tolerant_result["category"], "indeterminate")
        self.assertNotIn("recovery_identity_mismatch", tolerant_result["reasons"])

    def test_attenuation_only_requires_active_system_and_new_synthesis(self) -> None:
        payload = valid_payload()
        payload["synthesis"] = {
            "new_synthesis_measured": True,
            "melanogenesis_active_verified": True,
            "reduction_vs_control": contrast(30.0, 20.0, 40.0),
        }
        payload["endpoints"]["melanin_mass_log_ratio"] = endpoint(
            eot=contrast(0.2, -1.0, 2.0),
            eot_tost=tost(0.2, -1.0, 2.0, 2.0),
        )
        result = self.classify(payload)
        self.assertEqual(result["category"], "attenuation_only")

        missing_synthesis = copy.deepcopy(payload)
        missing_synthesis["synthesis"]["new_synthesis_measured"] = False
        self.assertEqual(self.classify(missing_synthesis)["category"], "indeterminate")

        inactive = copy.deepcopy(payload)
        inactive["synthesis"]["melanogenesis_active_verified"] = False
        self.assertEqual(self.classify(inactive)["category"], "indeterminate")

        missing_contrast = copy.deepcopy(payload)
        missing_contrast["synthesis"]["reduction_vs_control"] = None
        self.assertEqual(self.classify(missing_contrast)["category"], "indeterminate")

        not_lower = copy.deepcopy(payload)
        not_lower["synthesis"]["reduction_vs_control"] = contrast(5.0, -2.0, 12.0)
        self.assertEqual(self.classify(not_lower)["category"], "indeterminate")

    def test_net_reduction_categories_do_not_need_synthesis_evidence(self) -> None:
        payload = valid_payload()
        payload["synthesis"]["new_synthesis_measured"] = False
        self.assertEqual(self.classify(payload)["category"], "reversible_net_reduction")

    def test_partial_and_persistent_classification(self) -> None:
        partial = valid_payload()
        partial["endpoints"]["melanin_mass_log_ratio"] = endpoint(
            eot=contrast(15.0, 11.0, 19.0),
            washout=contrast(10.0, 6.0, 14.0),
            recovery=contrast(5.0, 3.0, 8.0),
            washout_tost=tost(10.0, 6.0, 14.0, 3.0, equivalent=False),
        )
        self.assertEqual(self.classify(partial)["category"], "partially_reversible_net_reduction")

        persistent = valid_payload()
        persistent["endpoints"]["melanin_mass_log_ratio"] = endpoint(
            eot=contrast(12.0, 8.0, 16.0),
            washout=contrast(11.5, 7.0, 16.0),
            recovery=contrast(0.5, -1.0, 1.0),
            washout_tost=tost(11.5, 7.0, 16.0, 3.0, equivalent=False),
        )
        self.assertEqual(self.classify(persistent)["category"], "persistent_net_reduction")

        nonsignificant_trend = copy.deepcopy(persistent)
        nonsignificant_trend["endpoints"]["melanin_mass_log_ratio"]["contrasts"]["recovery_from_eot"] = contrast(
            0.5, -1.0, 3.0
        )
        self.assertEqual(self.classify(nonsignificant_trend)["category"], "indeterminate")

    def test_missing_washout_and_failed_gates_fail_closed(self) -> None:
        missing_washout = valid_payload()
        missing_washout["endpoints"]["melanin_mass_log_ratio"] = endpoint(
            eot=contrast(12.0, 8.0, 16.0),
            washout=None,
            recovery=None,
        )
        self.assertEqual(self.classify(missing_washout)["category"], "indeterminate")

        for gate in ("positive_control", "viability", "loq", "assay"):
            payload = valid_payload()
            payload["gates"][gate] = False
            self.assertEqual(self.classify(payload)["category"], "indeterminate", gate)
        missing_gate = valid_payload()
        del missing_gate["gates"]["viability"]
        self.assertEqual(self.classify(missing_gate)["category"], "indeterminate")
        timepoint_fail = valid_payload()
        timepoint_fail["gates"]["viability"]["timepoints"]["washout"] = False
        self.assertEqual(self.classify(timepoint_fail)["category"], "indeterminate")
        baseline_only = valid_payload()
        baseline_only["gates"]["viability"] = {"passed": True, "timepoints": {"baseline": True}}
        self.assertEqual(self.classify(baseline_only)["category"], "indeterminate")
        bool_gate = valid_payload()
        bool_gate["gates"]["viability"] = True
        self.assertEqual(self.classify(bool_gate)["category"], "indeterminate")
        missing_eot = valid_payload()
        del missing_eot["gates"]["assay"]["timepoints"]["end_of_exposure"]
        self.assertEqual(self.classify(missing_eot)["category"], "indeterminate")

    def test_wide_or_discordant_ci_is_indeterminate(self) -> None:
        wide = valid_payload()
        wide["endpoints"]["melanin_mass_log_ratio"]["contrasts"]["eot_net_reduction"] = contrast(
            6.0, -5.0, 17.0
        )
        self.assertEqual(self.classify(wide)["category"], "indeterminate")
        contradictory = valid_payload()
        contradictory["endpoints"]["melanin_mass_log_ratio"]["contrasts"]["eot_net_reduction"] = contrast(
            5.0, 8.0, 16.0
        )
        self.assertEqual(self.classify(contradictory)["category"], "indeterminate")

    def test_tost_can_fail_despite_nonsignificant_difference(self) -> None:
        payload = valid_payload()
        payload["endpoints"]["melanin_mass_log_ratio"]["tost"]["washout_residual_vs_baseline"] = tost(
            0.5, -6.0, 6.0, 3.0, equivalent=False
        )
        self.assertEqual(self.classify(payload)["category"], "indeterminate")
        payload["endpoints"]["melanin_mass_log_ratio"]["tost"]["washout_residual_vs_baseline"] = {
            "equivalent": True,
            "estimate": 0.5,
            "margin": 3.0,
            "ci_low": -4.0,
            "ci_high": 2.0,
        }
        self.assertEqual(self.classify(payload)["category"], "indeterminate")

    def test_co_primary_melanin_color_concordance_and_secondary_reporting(self) -> None:
        concordant = valid_payload()
        concordant["endpoint_design"] = {
            "primary": "melanin_mass_log_ratio",
            "co_primary": ["melanin_mass_log_ratio", "color_Lstar"],
        }
        concordant["endpoints"]["color_Lstar"] = reversible_endpoint()
        result = self.classify(concordant)
        self.assertEqual(result["category"], "reversible_net_reduction")
        self.assertTrue(result["co_primary_concordant"])

        discordant = copy.deepcopy(concordant)
        discordant["endpoints"]["color_Lstar"] = endpoint(
            eot=contrast(15.0, 11.0, 19.0),
            washout=contrast(10.0, 6.0, 14.0),
            recovery=contrast(5.0, 3.0, 8.0),
            washout_tost=tost(10.0, 6.0, 14.0, 3.0, equivalent=False),
        )
        result = self.classify(discordant)
        self.assertEqual(result["category"], "indeterminate")
        self.assertFalse(result["co_primary_concordant"])
        self.assertTrue(result["discordance_reported"])

        secondary_only = valid_payload()
        secondary_only["endpoints"]["color_Lstar"] = copy.deepcopy(discordant["endpoints"]["color_Lstar"])
        result = self.classify(secondary_only)
        self.assertEqual(result["category"], "reversible_net_reduction")
        self.assertTrue(result["discordance_reported"])
        self.assertEqual(result["secondary_endpoint_categories"]["color_Lstar"]["category"], "partially_reversible_net_reduction")

    def test_unsigned_deltae00_is_forbidden(self) -> None:
        spellings = (
            "DeltaE00", "delta-e00", "delta_e00", "DeltaE_00", "delta_e_00",
            "ΔE00", "ΔE_00", "∆E00", "dE00", "dE_00",
            "DeltaE2000", "ΔE2000", "∆E2000", "CIEDE2000", "deltaé00",
            "DeltaE76", "DeltaE94",
        )
        for spelling in spellings:
            with self.subTest(spelling=spelling):
                payload = valid_payload()
                payload["endpoint_design"] = {"primary": spelling, "co_primary": []}
                payload["endpoints"] = {spelling: reversible_endpoint()}
                result = self.classify(payload)
                self.assertEqual(result["category"], "indeterminate")
                self.assertTrue(any("forbidden_or_unsigned" in reason for reason in result["reasons"]))

    def test_valid_signed_color_primary_names_are_not_forbidden(self) -> None:
        for spelling in ("Lstar", "color_Lstar", "a_star", "b_star"):
            with self.subTest(spelling=spelling):
                payload = valid_payload()
                payload["endpoint_design"] = {"primary": spelling, "co_primary": []}
                payload["endpoints"] = {spelling: reversible_endpoint()}
                result = self.classify(payload)
                self.assertEqual(result["category"], "reversible_net_reduction")
                self.assertFalse(any("forbidden_or_unsigned" in reason for reason in result["reasons"]))

    def test_thresholds_are_required_owner_inputs_with_no_defaults(self) -> None:
        payload = valid_payload()
        del payload["thresholds"]["eot_meaningful_reduction"]
        self.assertEqual(self.classify(payload)["category"], "indeterminate")
        incoherent = valid_payload()
        incoherent["thresholds"]["washout_equivalence_margin"] = 5.0
        self.assertEqual(self.classify(incoherent)["category"], "indeterminate")
        bad_value = valid_payload()
        bad_value["thresholds"]["eot_meaningful_reduction"] = 0
        self.assertEqual(self.classify(bad_value)["category"], "indeterminate")
        unadjusted = valid_payload()
        unadjusted["analysis_context"]["vehicle_adjusted"] = False
        self.assertEqual(self.classify(unadjusted)["category"], "indeterminate")
        aggregate_context = valid_payload()
        aggregate_context["analysis_context"]["experimental_unit"] = "well"
        self.assertEqual(self.classify(aggregate_context)["category"], "indeterminate")

    def test_decision_rule_tampering_is_rejected(self) -> None:
        mutations = []
        missing_category = copy.deepcopy(self.rule)
        del missing_category["categories"]["reversible_net_reduction"]
        mutations.append(missing_category)
        fail_open = copy.deepcopy(self.rule)
        fail_open["fail_closed"] = False
        mutations.append(fail_open)
        default_threshold = copy.deepcopy(self.rule)
        default_threshold["no_default_thresholds"] = False
        mutations.append(default_threshold)
        missing_slot = copy.deepcopy(self.rule)
        del missing_slot["threshold_slots"]["recovery_meaningful_threshold"]
        mutations.append(missing_slot)
        missing_gate = copy.deepcopy(self.rule)
        missing_gate["required_gates"] = ["viability", "loq", "assay"]
        mutations.append(missing_gate)
        mislabel = copy.deepcopy(self.rule)
        mislabel["mislabeling_correction"] = "Full return to baseline is attenuation_only."
        mutations.append(mislabel)
        no_tost = copy.deepcopy(self.rule)
        no_tost["recovery_requires_tost_equivalence"] = False
        mutations.append(no_tost)
        for mutated in mutations:
            with self.assertRaises(irp.RuleValidationError):
                irp.classify(valid_payload(), mutated)


class ArtifactContentTests(unittest.TestCase):
    def test_artifacts_have_required_structure_and_anchor_discipline(self) -> None:
        rule = load(DECISION_RULE_PATH)
        self.assertEqual(set(rule["categories"]), set(irp.CATEGORIES))
        self.assertTrue(all(v == "owner_protocol_input" for v in rule["threshold_slots"].values()))
        self.assertIn("reversible_net_reduction", rule["mislabeling_correction"])
        anchors = load(ANCHORS_PATH)
        self.assertEqual(anchors["adult_human_iris_melanin_variance"], "not_estimable")
        self.assertFalse(anchors["empirical_sample_size_estimable"])
        self.assertEqual(len(anchors["anchors"]), 10)
        for row in anchors["anchors"]:
            self.assertIs(row["usable_for_adult_human_iris_melanin_power"], False)
            self.assertEqual(row["adult_human_iris_melanin_mass_sd_or_se"], "not_estimable")
        protocol = PROTOCOL_PATH.read_text(encoding="utf-8")
        self.assertIn("NO retrieved study supplies adult human iris within-donor melanin-mass SD/SE", protocol)
        self.assertIn("no empirical adult-human iris sample size is currently estimable", protocol)
        self.assertIn("reversible_net_reduction`, NOT `attenuation_only", protocol)
        self.assertIn("assumption_only", protocol)

    def test_raw_data_schema_strengthened_for_pairing_thresholds_and_observed_values(self) -> None:
        schema = load(DOSSIER / "raw_data_schema.json")
        required = set(schema["required"])
        self.assertTrue({"pairing", "protocol_inputs"}.issubset(required))
        pairing = schema["properties"]["pairing"]
        self.assertIn("within_donor", pairing["required"])
        self.assertEqual(pairing["properties"]["within_donor"], {"const": True})
        self.assertIs(pairing["additionalProperties"], False)
        protocol_inputs = schema["properties"]["protocol_inputs"]
        self.assertIn("thresholds", protocol_inputs["required"])
        self.assertIs(protocol_inputs["additionalProperties"], False)
        thresholds = protocol_inputs["properties"]["thresholds"]
        self.assertEqual(set(thresholds["required"]), set(irp.THRESHOLD_KEYS))
        self.assertIs(thresholds["additionalProperties"], False)
        self.assertEqual(set(thresholds["properties"]), set(irp.THRESHOLD_KEYS))
        for key, spec in thresholds["properties"].items():
            self.assertEqual(spec["type"], "number", key)
            self.assertEqual(spec["exclusiveMinimum"], 0, key)
        measurement = schema["properties"]["measurements"]["items"]
        observed_rules = [
            rule for rule in measurement.get("allOf", [])
            if rule.get("if", {}).get("properties", {}).get("censoring", {}).get("properties", {}).get("status", {}).get("const") == "observed"
        ]
        self.assertEqual(len(observed_rules), 1)
        self.assertEqual(observed_rules[0]["then"]["properties"]["value"]["type"], "number")
        self.assertIn("value", observed_rules[0]["then"]["required"])

    def test_receipt_numerical_environment_and_rounding_metadata(self) -> None:
        receipt = load(DOSSIER / "receipt.json")
        numerical = receipt["numerical_environment"]
        self.assertEqual(numerical["published_float_decimals"], 4)
        self.assertEqual(numerical["scipy_versions_tested"], ["1.11.4", "1.18.1"])
        self.assertEqual(numerical["numpy_versions_tested"], ["1.26.4", "2.5.4"])
        self.assertFalse(numerical["runtime_versions_embedded_in_outputs"])
        self.assertEqual(receipt["sensitivity_summary"]["published_float_decimals"], 4)
        grid = load(SENSITIVITY_PATH)
        self.assertEqual(grid["implementation"]["published_float_decimals"], 4)
        self.assertEqual(grid["implementation"]["published_float_tolerance"], 0.5e-4)
        rule = load(DECISION_RULE_PATH)
        self.assertIn("TOST estimate", rule["tost_consistency_rule"])
        self.assertIn("recovery_from_eot", rule["recovery_identity_rule"])
        self.assertEqual(rule["gate_timepoints"], ["baseline", "end_of_exposure", "washout"])
        for name, spec in wave25_verifier.EXPECTED_PRIOR_RECORDED.items():
            self.assertEqual(receipt["linked_prior_artifacts"][name], spec)
        for name, spec in wave25_verifier.EXPECTED_PRIOR_CURRENT.items():
            path = REPO_ROOT / spec["path"]
            self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(), spec["sha256"], name)
        self.assertEqual(
            hashlib.sha256((REPO_ROOT / "research/bace2-pmel-prior-art-2026-12-22/receipt.json").read_bytes()).hexdigest(),
            "49a84749d230d75c7497f39ce28700041093acfad05ff1b29651193e71516c68",
        )

    def test_direct_single_interpreter_regeneration_on_head(self) -> None:
        if not irp.scipy_available():
            self.skipTest("SciPy unavailable")
        names = [
            "REVERSAL_POWER_PROTOCOL.md",
            "analysis_plan.json",
            "decision_rule.json",
            "empirical_anchors.json",
            "raw_data_schema.json",
            "sensitivity_grid.json",
            "receipt.json",
        ]
        with tempfile.TemporaryDirectory() as tmp:
            target = Path(tmp) / "fresh"
            proc = wave25_verifier.run_builder_direct(sys.executable, REPO_ROOT, target, timeout_seconds=120)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            for name in names:
                self.assertEqual((target / name).read_bytes(), (DOSSIER / name).read_bytes(), f"direct regen drift in {name}")

    def test_allow_missing_scipy_rejects_mutation_tests_when_scipy_absent(self) -> None:
        from unittest import mock

        with mock.patch.object(irp, "scipy_available", return_value=False):
            result = wave25_verifier.run_mutation_tests(REPO_ROOT, DOSSIER, allow_missing_scipy=True)
            self.assertFalse(result["ok"])
            self.assertIn("--mutation-tests requires SciPy", result.get("error", ""))

    def test_deterministic_regeneration_across_available_interpreters(self) -> None:
        interpreters = [sys.executable]
        other = shutil.which("python3")
        if other and Path(other).resolve() != Path(sys.executable).resolve():
            interpreters.append(other)
        usable: list[str] = []
        for exe in interpreters:
            probe = subprocess.run(
                [exe, "-B", "-c", "import scipy"],
                capture_output=True, text=True, check=False, timeout=30,
            )
            if probe.returncode == 0:
                usable.append(exe)
        if len(usable) < 2:
            self.skipTest("fewer than two SciPy-capable interpreters available")
        names = [
            "REVERSAL_POWER_PROTOCOL.md",
            "analysis_plan.json",
            "decision_rule.json",
            "empirical_anchors.json",
            "raw_data_schema.json",
            "sensitivity_grid.json",
            "receipt.json",
        ]
        generated: list[dict[str, bytes]] = []
        for exe in usable:
            with tempfile.TemporaryDirectory() as tmp:
                target = Path(tmp) / "fresh"
                proc = wave25_verifier.run_builder_direct(exe, REPO_ROOT, target, timeout_seconds=120)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                generated.append({name: (target / name).read_bytes() for name in names})
        for name in names:
            self.assertEqual(generated[0][name], generated[1][name], f"cross-interpreter drift in {name}")
            self.assertEqual(generated[0][name], (DOSSIER / name).read_bytes(), f"committed drift in {name}")


if __name__ == "__main__":
    unittest.main()
