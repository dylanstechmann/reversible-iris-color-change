"""Focused tests for the additive Wave 26 program cost planning dossier."""
from __future__ import annotations

import json
import hashlib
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

import run_program_cost_planning as wave26_generator
import verify_program_cost_planning as wave26_verifier

DOSSIER = REPO_ROOT / "analysis/program-cost-planning-run-2026-12-24"
POLICY_PATH = REPO_ROOT / "analysis/program-cost-planning-policy.json"
RECEIPT_PATH = DOSSIER / "receipt.json"
REPORT_PATH = DOSSIER / "planning_report.md"
COST_CSV_PATH = DOSSIER / "cost_register.csv"
COST_JSON_PATH = DOSSIER / "cost_register.json"
SOURCE_PATH = DOSSIER / "source_register.json"
STAGE_PATH = DOSSIER / "stage_totals.json"
AUTH_PATH = DOSSIER / "authorization_scope.json"
LEDGER_PATH = DOSSIER / "compute_credit_ledger.json"
VERIFY_META_PATH = DOSSIER / "verification_metadata.json"
RECEIPT_SHA = "c5497fa8e67009b1ed9719c06d3f3f15a23b7525274fce7fceb59f1345be3710"


def load(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


class PolicyAndAuthorizationTests(unittest.TestCase):
    def test_policy_pin_dates_branch_and_research_slots(self) -> None:
        policy = load(POLICY_PATH)
        self.assertEqual(sha256(POLICY_PATH), wave26_verifier.TRUSTED_POLICY_SHA256)
        self.assertEqual(policy["schema"], "reversible-iris-color-change/program-cost-planning-policy/1")
        self.assertEqual(policy["wave"], 26)
        self.assertEqual(policy["date"], "2026-12-24")
        self.assertEqual(policy["access_date"], "2026-12-24")
        self.assertEqual(policy["branch"], "wave26-program-cost-planning-2026-12-24")
        self.assertEqual(policy["base_commit"], "e5267badd6ac436510984e2866774eb6573fd398")
        self.assertEqual(policy["planning_report_sha256"], sha256(REPORT_PATH))
        research = policy["research_input"]
        self.assertEqual(research["total_reviewed_result_slots"], 836)
        self.assertEqual(
            research["synthesis_procurement_result_slots"]
            + research["biochemical_cellular_result_slots"]
            + research["tissue_animal_result_slots"]
            + research["colab_result_slots"],
            836,
        )
        self.assertTrue(research["treated_as_leads_only"])
        self.assertEqual(research["source"], "orchestrator_provided_four_research_agent_summaries")
        self.assertIn("not independently validated sources", research["note"])
        self.assertIn("leads only", research["note"])

    def test_authorization_scope_planning_only_and_no_external_action(self) -> None:
        auth = load(AUTH_PATH)
        self.assertTrue(auth["institutional_requirements_ignored_for_planning_only"])
        self.assertTrue(auth["institutional_requirements_remain_relevant_for_execution"])
        self.assertEqual(auth["institutional_requirements_ignored_for"], ["planning", "computational_design", "cost_research"])
        self.assertIn("execution", auth["institutional_requirements_remain_relevant_for"])
        self.assertTrue(auth["vendor_purchaser_restrictions_remain_in_force"])
        self.assertTrue(auth["colab_compute_credits_authorized"])
        self.assertEqual(auth["colab_compute_credits_authorized_for"], ["future_computational_work"])
        self.assertFalse(auth["colab_credit_purchase_authorized"])
        self.assertFalse(auth["purchase_authorized"])
        self.assertFalse(auth["vendor_contact_authorized"])
        self.assertFalse(auth["external_order_authorized"])
        self.assertFalse(auth["automatic_vendor_action_authorized"])
        self.assertTrue(auth["no_automatic_vendor_action_or_external_order"])
        self.assertFalse(auth["animal_work_authorized"])
        self.assertFalse(auth["animal_ready"])
        self.assertFalse(auth["clinical"])
        self.assertFalse(auth["hosted_model_inference"])
        self.assertTrue(auth["native_gate_unchanged"])
        for key in ("actual_spend_usd", "purchases", "vendor_contacts", "experiments", "animal_work", "colab_jobs", "credit_purchases"):
            self.assertEqual(auth["action_counts"][key], 0, key)

    def test_scientific_gate_is_pinned_and_unchanged(self) -> None:
        policy = load(POLICY_PATH)
        receipt = load(RECEIPT_PATH)
        gate = receipt["scientific_gate"]
        self.assertEqual(gate, policy["scientific_gate"])
        self.assertFalse(gate["native_gate_cleared"])
        self.assertEqual(gate["unresolved_structural_blockers"], 19)
        self.assertEqual(gate["wave12_planned_native_configurations"], 80)
        self.assertEqual(gate["wave12_actual_native_runs"], 0)
        self.assertEqual(gate["eligible_receptor_states"], 0)
        self.assertEqual(gate["candidate_promotions"], 0)
        self.assertEqual(gate["unified_historical_counts"], {"runs": 14, "outputs": 85, "tracked_input_pins": 21})
        self.assertFalse(gate["additive_wave26_included_in_unified_numerical_wave_count"])
        self.assertTrue(gate["scientific_gate_unchanged"])

    def test_historical_receipt_pins_match_files(self) -> None:
        policy = load(POLICY_PATH)
        pins = policy["historical_pins"]
        expected = {
            "wave22_receipt": "76112b754406bdb7ab30c5b586919efec221f451d7b0d26b385d5a3c453bca38",
            "wave23_receipt": "bbf40e729cfd43c9a3057cffb05806a16d2f22557708261ed76f9e05b8eed384",
            "wave23_readiness_packet": "4e96f8fcf07beab704e50cfa5fbdeee372a3ba099afcb3d943a83f0a3e5b4466",
            "wave24_receipt": "49a84749d230d75c7497f39ce28700041093acfad05ff1b29651193e71516c68",
            "wave24_review": "1410f529aeffe529f59638f96bad70748a751178d67e74337a891e21d4c59f92",
            "wave25_receipt": "fdc43ac1309592278602697e8469fdc20f14253df764ea2b344c731df17bc51d",
            "wave25_protocol": "c519a4cdd9fc1fbfbda417a7997202fcd4376ba3b6228105f22c3cab02c0dde1",
        }
        for key, digest in expected.items():
            self.assertEqual(pins[key]["sha256"], digest, key)
            self.assertEqual(sha256(REPO_ROOT / pins[key]["path"]), digest, key)


class CostRegisterTests(unittest.TestCase):
    def test_cost_statuses_are_explicit_and_unpriced_gaps_are_null(self) -> None:
        data = load(COST_JSON_PATH)
        allowed = {
            "observed_public_price", "dated_planning_range", "inferred_arithmetic",
            "quote_only", "not_estimated",
        }
        seen = set()
        for row in data["rows"]:
            self.assertIn(row["status"], allowed)
            self.assertNotIn(row["cost_id"], seen)
            seen.add(row["cost_id"])
            if row["status"] in {"quote_only", "not_estimated"}:
                self.assertEqual(row["low"], "")
                self.assertEqual(row["high"], "")
                self.assertEqual(row["currency"], "")
            else:
                self.assertIn(row["currency"], {"USD", "EUR", "JPY"})
                self.assertNotEqual(row["low"], "")
                self.assertNotEqual(row["high"], "")
                self.assertTrue(row["source_ids"])
        self.assertGreaterEqual(len(seen), 60)

    def test_quote_only_and_not_estimated_gaps_are_preserved(self) -> None:
        data = load(COST_JSON_PATH)
        by_id = {row["cost_id"]: row for row in data["rows"]}
        for cid in ("C010", "C040", "C055", "C056", "C062", "C063"):
            self.assertEqual(by_id[cid]["status"], "quote_only", cid)
        for cid in ("C057", "C058", "C059", "C060", "C061", "C064"):
            self.assertEqual(by_id[cid]["status"], "not_estimated", cid)
        self.assertEqual(by_id["C054"]["status"], "dated_planning_range")
        self.assertEqual(by_id["C054"]["price_year"], 2016)
        self.assertEqual(by_id["C009"]["status"], "inferred_arithmetic")

    def test_stage_totals_never_mix_currencies_or_fabricate_all_in(self) -> None:
        data = load(STAGE_PATH)
        self.assertIsNone(data["all_in_program_total"])
        self.assertIsNone(data["near_term_view"]["all_in_total"])
        self.assertIsNone(data["full_program_view"]["all_in_total"])
        self.assertEqual(set(data["currency_groups"]), {"USD", "EUR", "JPY"})
        for currency, rows in data["currency_groups"].items():
            for row in rows:
                self.assertEqual(row["currency"], currency)
                self.assertFalse(row["all_in"])
                self.assertFalse(row["execution_authorized"])
                self.assertLessEqual(row["low"], row["high"])
        self.assertEqual([r["stage_total_id"] for r in data["unpriced_stage_totals"]], ["ST24"])
        self.assertFalse(data["forbidden_sums"]["usd_plus_eur"])
        self.assertFalse(data["forbidden_sums"]["usd_plus_jpy"])
        self.assertFalse(data["forbidden_sums"]["quote_only_as_zero"])

        # Recompute every stage total independently from the policy.
        policy = load(POLICY_PATH)
        expected = wave26_verifier.expected_stage_totals(policy)
        self.assertEqual(data, expected)
        self.assertEqual(data["near_term_view"]["amount_basis"], "referenced_stage_total_low")
        lookup = {row["stage_total_id"]: row for rows in data["currency_groups"].values() for row in rows}
        for item in data["near_term_view"]["items"]:
            self.assertEqual(item["amount"], lookup[item["stage_total_id"]]["low"])

    def test_purchaser_restrictions_and_cell_scope_are_visible(self) -> None:
        data = load(COST_JSON_PATH)
        by_id = {row["cost_id"]: row for row in data["rows"]}
        self.assertIn("institutional purchaser required", by_id["C001"]["purchaser_restriction"])
        self.assertIn("Institutional and university customers", by_id["C032"]["purchaser_restriction"])
        self.assertIn("IACUC", by_id["C041"]["purchaser_restriction"])
        self.assertIn("Not iris stromal melanocytes", by_id["C032"]["caveats"])
        self.assertIn("Epidermal melanocytes, not iris stromal melanocytes", by_id["C034"]["caveats"])
        self.assertIn("not an iris price", by_id["C056"]["caveats"])

    def test_colab_plan_prices_are_reference_only(self) -> None:
        data = load(COST_JSON_PATH)
        by_id = {row["cost_id"]: row for row in data["rows"]}
        self.assertEqual(by_id["C065"]["low"], "9.99")
        self.assertEqual(by_id["C066"]["low"], "49.99")
        self.assertEqual(by_id["C067"]["low"], "9.99")
        self.assertEqual(by_id["C068"]["low"], "49.99")
        self.assertEqual(by_id["C069"]["low"], "4.99")
        self.assertEqual(by_id["C070"]["low"], "19.99")
        self.assertEqual(by_id["C071"]["low"], "99.99")
        self.assertEqual(by_id["C072"]["low"], "199.99")
        for cid in ("C065", "C066", "C067", "C068", "C069", "C070", "C071", "C072"):
            self.assertEqual(by_id[cid]["included_in_stage_total"], "false", cid)
            self.assertTrue("no purchase" in by_id[cid]["caveats"].lower() or "no subscription" in by_id[cid]["caveats"].lower(), cid)

    def test_csv_and_json_registers_are_consistent(self) -> None:
        csv_text = COST_CSV_PATH.read_text(encoding="utf-8")
        header = csv_text.splitlines()[0].split(",")
        self.assertEqual(header, wave26_verifier.COST_COLUMNS)
        self.assertNotIn('"1,138.00"', csv_text)
        data = load(COST_JSON_PATH)
        self.assertEqual(len(data["rows"]), len([line for line in csv_text.splitlines() if line and not line.startswith("cost_id")]))


class SourceAndComputeTests(unittest.TestCase):
    def test_source_register_counts_urls_and_dates(self) -> None:
        data = load(SOURCE_PATH)
        self.assertEqual(data["counts"]["sources_cited"], 23)
        self.assertEqual(data["counts"]["revalidated_public_sources"], 21)
        self.assertEqual(data["counts"]["limited_validation_sources"], 1)
        self.assertEqual(data["counts"]["historical_baseline_pins"], 1)
        self.assertGreaterEqual(data["counts"]["unvalidated_leads_omitted"], 10)
        urls = set()
        for source in data["sources"]:
            self.assertIn(source["access_date"], {"2026-12-22", "2026-12-24"})
            url = source["url"]
            self.assertTrue(url.startswith("https://") or url.startswith("analysis/"), source["source_id"])
            self.assertNotIn(url, urls, source["source_id"])
            urls.add(url)
            self.assertTrue(source["evidence_quote"])
            self.assertTrue(source["limitations"])
        self.assertIn("No FX conversion is performed; USD, EUR and JPY remain separate.", data["validation_limitations"])
        by_source = {source["source_id"]: source for source in data["sources"]}
        self.assertIn("intraocular injection $100", by_source["S03"]["evidence_quote"])
        self.assertIn("PERG/VEP in rat $250", by_source["S03"]["evidence_quote"])
        self.assertIn("greater-than-weekly IOP measurement $100", by_source["S03"]["evidence_quote"])
        self.assertIn("present but deliberately excluded", by_source["S03"]["limitations"])
        self.assertIn("not visible on the rendered page", by_source["S21"]["retrieval_method"])
        self.assertIn("region-dependent", by_source["S21"]["notes"])

    def test_compute_credit_ledger_is_empty_with_caps_only(self) -> None:
        data = load(LEDGER_PATH)
        self.assertEqual(data["sessions"], [])
        self.assertEqual(data["purchases"], [])
        self.assertEqual(data["actual_usage_rows"], 0)
        self.assertEqual(data["units_purchased"], 0)
        self.assertEqual(data["units_consumed"], 0)
        self.assertIsNone(data["balance_units"])
        self.assertEqual(data["caps"]["reserve_fraction"], 0.15)
        self.assertEqual(data["caps"]["reserve_min_units"], 20)
        self.assertEqual(data["caps"]["cpu_retry_multiplier_max"], 1.15)
        self.assertEqual(data["caps"]["gpu_retry_multiplier_max"], 1.5)
        self.assertFalse(data["caps"]["runtime_cost_forecast_allowed"])
        self.assertFalse(data["caps"]["hardware_guaranteed"])
        self.assertEqual(data["caps"]["caps_status"], "internal_program_policy_not_google_terms")
        self.assertTrue(data["caps"]["reserve_and_retry_caps_are_internal_program_policy"])
        self.assertTrue(data["caps"]["not_google_terms"])
        self.assertEqual(data["rules"]["caps_status"], "internal_program_policy_not_google_terms")
        self.assertTrue(data["rules"]["reserve_and_retry_caps_are_internal_program_policy"])
        self.assertTrue(data["rules"]["not_google_terms"])
        self.assertTrue(data["rules"]["units_first"])
        self.assertTrue(data["rules"]["measured_balance_delta_required"])
        self.assertTrue(data["rules"]["no_actual_usage_rows_without_separate_execution_authorization"])
        self.assertNotIn("observed_plan_prices", data)

    def test_compute_authorization_does_not_loosen_other_limits(self) -> None:
        data = load(LEDGER_PATH)
        notes = " ".join(data["notes"])
        self.assertIn("does not loosen model licenses", notes)
        self.assertTrue(data["authorization"]["colab_compute_credits_authorized"])
        self.assertFalse(data["authorization"]["credit_purchase_authorized"])
        self.assertTrue(data["authorization"]["no_runtime_cost_forecast"])


class ReportAndVerifierTests(unittest.TestCase):
    def test_report_contains_required_claim_and_currency_boundaries(self) -> None:
        text = REPORT_PATH.read_text(encoding="utf-8")
        self.assertIn("PROGRAM_COST_PLANNING_ONLY_NO_PURCHASE", text)
        self.assertIn("No purchases, vendor contacts, experiments, animal work, Colab jobs, credit purchases, or external orders were made.", text)
        self.assertIn("institutional purchaser required", text)
        self.assertIn("All-in program total: null", text)
        self.assertIn("clinical=false", text)
        self.assertIn("animal_ready=false", text)
        self.assertIn("hosted_model_inference=false", text)
        self.assertIn("native gate is unchanged", text)
        self.assertIn("USD, EUR and JPY remain separate", text)
        self.assertIn("No FX conversion", text)
        self.assertIn("research leads, not independently validated sources and not a source count", text)
        self.assertIn("S20 Colab signup pricing", text)
        self.assertIn("internal program policy, not Google terms", text)
        self.assertIn("Google AI Plus $4.99/50-unit price is region-dependent", text)
        self.assertIn("present on the source page but deliberately excluded", text)
        self.assertNotIn("all-in program total: $", text.lower())
        self.assertNotIn("purchases were made", text.lower())

    def test_verification_metadata_and_receipt_counts(self) -> None:
        meta = load(VERIFY_META_PATH)
        receipt = load(RECEIPT_PATH)
        self.assertEqual(meta["schema"], "reversible-iris-color-change/program-cost-verification-metadata/1")
        self.assertFalse(meta["network_access_during_generation"])
        self.assertTrue(meta["no_wall_clock_fields"])
        self.assertEqual(receipt["counts"]["sources_cited"], 23)
        self.assertEqual(receipt["counts"]["actual_spend_usd"], 0)
        for key in ("purchases", "vendor_contacts", "experiments", "animal_work", "colab_jobs", "credit_purchases"):
            self.assertEqual(receipt["counts"][key], 0, key)
        self.assertEqual(receipt["counts"]["stage_totals"], 24)
        self.assertEqual(receipt["counts"]["missing_cost_items"], 12)
        self.assertEqual(receipt["counts"]["cost_items"], 76)

    def test_independent_verifier_passes(self) -> None:
        expected = None if RECEIPT_SHA.startswith("__") else RECEIPT_SHA
        result = wave26_verifier.verify_dossier(
            REPO_ROOT, DOSSIER, expected_receipt_sha=expected,
            check_regeneration=True, check_release_pins=True,
        )
        self.assertTrue(result["ok"], result["errors"][:10])
        self.assertIsNone(result["checks"]["all_in_program_total"])

    def test_builtin_mutation_suite_detects_every_required_tamper(self) -> None:
        result = wave26_verifier.run_mutation_tests(REPO_ROOT, DOSSIER)
        self.assertTrue(result["baseline_ok"], result.get("baseline_errors"))
        self.assertTrue(result["all_passed"], [c for c in result["cases"] if not c["detected"]])
        names = {case["name"] for case in result["cases"]}
        for required in (
            "erased_purchaser_restriction", "flipped_purchase_flag", "flipped_vendor_flag",
            "flipped_animal_flag", "mixed_currency_stage_total", "fabricated_all_in_total",
            "unsupported_colab_purchase", "unsupported_colab_usage",
            "changed_historical_receipt_hash", "changed_scientific_gate",
            "removed_quote_only_gap", "changed_colab_cap",
            "fabricated_report_price", "duplicate_stage_component",
        ):
            self.assertIn(required, names)

    def test_duplicate_stage_component_mutation_is_rejected(self) -> None:
        policy = load(POLICY_PATH)
        mutated = json.loads(json.dumps(policy))
        for spec in mutated["stage_total_specs"]:
            if spec["stage_total_id"] == "ST01":
                spec["components"].append("C001")
                break
        errors = wave26_verifier.validate_policy(mutated, REPO_ROOT, check_trusted_pin=False)
        self.assertTrue(any("stage component duplicate" in error for error in errors), errors[:10])
        with self.assertRaises(SystemExit):
            wave26_generator.validate_policy(mutated, REPO_ROOT)

    def test_fabricated_report_price_is_rejected_without_regeneration_or_release_pins(self) -> None:
        self.assertTrue(sha256(REPORT_PATH) == load(POLICY_PATH)["planning_report_sha256"])
        with tempfile.TemporaryDirectory(prefix="wave26-report-mut-") as tmp:
            copy = Path(tmp) / "dossier"
            shutil.copytree(DOSSIER, copy)
            report = copy / "planning_report.md"
            report.write_text(report.read_text(encoding="utf-8").replace("312.00", "999.00"), encoding="utf-8")
            receipt = load(copy / "receipt.json")
            for name, info in receipt["outputs"].items():
                path = copy / name
                info["bytes"] = path.stat().st_size
                info["sha256"] = sha256(path)
            (copy / "receipt.json").write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n", encoding="utf-8")
            result = wave26_verifier.verify_dossier(
                REPO_ROOT, copy, expected_receipt_sha=None,
                check_regeneration=False, check_release_pins=False, check_trusted_policy=False,
            )
            self.assertFalse(result["ok"])
            self.assertIn("planning report hash pin", result["errors"])

    def test_deterministic_regeneration_matches_byte_for_byte(self) -> None:
        with tempfile.TemporaryDirectory(prefix="wave26-test-regen-") as tmp:
            out = Path(tmp) / "dossier"
            proc = subprocess.run(
                [sys.executable, "-B", str(REPO_ROOT / "analysis/run_program_cost_planning.py"),
                 "--repo-root", str(REPO_ROOT), "--out-dir", str(out)],
                cwd=REPO_ROOT, capture_output=True, text=True, timeout=120,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            for name in sorted(p.name for p in DOSSIER.iterdir() if p.is_file()):
                self.assertEqual((out / name).read_bytes(), (DOSSIER / name).read_bytes(), name)

    def test_receipt_pin_is_recorded(self) -> None:
        if RECEIPT_SHA.startswith("__"):
            self.skipTest("receipt pin not yet installed")
        self.assertEqual(sha256(RECEIPT_PATH), RECEIPT_SHA)

    def test_workflow_and_analysis_readme_are_additive(self) -> None:
        workflow = (REPO_ROOT / ".github/workflows/wave-analysis-checks.yml").read_text(encoding="utf-8")
        readme = (REPO_ROOT / "analysis/README.md").read_text(encoding="utf-8")
        self.assertIn("wave26-program-cost-planning-2026-12-24", workflow)
        exact_verify = (
            f"python -B analysis/verify_program_cost_planning.py --offline "
            f"--receipt-sha256 {RECEIPT_SHA} --mutation-tests --json"
        )
        self.assertIn(exact_verify, workflow)
        self.assertIn("python -B -m unittest analysis.test_program_cost_planning -v", workflow)
        self.assertIn("Wave 26", readme)

    def test_stage_total_self_reference_cross_currency_and_not_estimated_rejected(self) -> None:
        import copy as _copy
        policy = load(POLICY_PATH)
        for label, spec, token in [
            (
                "self_ref",
                {"stage_total_id": "ST_SELF", "stage": "t", "label": "s", "kind": "range_envelope",
                 "component_stage_totals": True, "components": ["ST_SELF"], "currency": "USD",
                 "all_in": False, "execution_authorized": False},
                "stage-total self reference",
            ),
            (
                "cross_currency",
                {"stage_total_id": "ST_MIX", "stage": "t", "label": "m", "kind": "range_envelope",
                 "component_stage_totals": True, "components": ["ST01", "ST17"], "currency": "USD",
                 "all_in": False, "execution_authorized": False},
                "stage-total currency mismatch",
            ),
            (
                "not_estimated",
                {"stage_total_id": "ST_NE", "stage": "t", "label": "n", "kind": "range_envelope",
                 "component_stage_totals": True, "components": ["ST24"], "currency": "USD",
                 "all_in": False, "execution_authorized": False},
                "stage-total not_estimated component",
            ),
        ]:
            mutated = _copy.deepcopy(policy)
            mutated["stage_total_specs"].append(spec)
            errs = wave26_verifier.validate_policy(mutated, REPO_ROOT, check_trusted_pin=False)
            self.assertTrue(any(token in e for e in errs), (label, errs))
            with self.assertRaises(SystemExit):
                wave26_generator.validate_policy(mutated, REPO_ROOT)

    def test_broken_mutator_not_counted_as_detected(self) -> None:
        def broken(_copy: Path) -> None:
            raise AssertionError("broken mutator")
        res = wave26_verifier._mutate_and_check(REPO_ROOT, DOSSIER, "broken", broken, "any")
        self.assertFalse(res["detected"])
        self.assertTrue(any("mutation setup failed" in e for e in res["first_errors"]))


if __name__ == "__main__":
    unittest.main()
