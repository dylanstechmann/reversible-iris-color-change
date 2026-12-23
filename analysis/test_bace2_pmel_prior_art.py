"""Focused tests for the additive Wave 24 BACE2/PMEL prior-art dossier (stdlib only)."""
from __future__ import annotations

import csv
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

import build_bace2_pmel_prior_art as builder
import verify_bace2_pmel_prior_art as verifier

POLICY_PATH = REPO_ROOT / "analysis/bace2_pmel_prior_art_policy.json"
DOSSIER = REPO_ROOT / "research/bace2-pmel-prior-art-2026-12-22"
RECEIPT_PATH = DOSSIER / "receipt.json"
WAVE22_RECEIPT = REPO_ROOT / "analysis/bace-compound-triage-run-2026-12-22/receipt.json"
WAVE23_RECEIPT = REPO_ROOT / "analysis/bace-assay-readiness-run-2026-12-22/receipt.json"
WAVE22_RECEIPT_SHA256 = "725611cdfb84abab3464f309e59eaa69efb206ac4e75f3bc3dc064c864ef92fc"
WAVE23_RECEIPT_SHA256 = "f803cfe667f20c0026d3237c360ac9b8f5d502c592091a9c7ec0add85f1a2182"


def load(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


class PolicyAndSearchTests(unittest.TestCase):
    def test_policy_identity_and_historical_preservation(self) -> None:
        self.assertEqual(sha256(POLICY_PATH), verifier.TRUSTED_POLICY_SHA256)
        policy = load(POLICY_PATH)
        self.assertEqual(policy["schema"], "reversible-iris-color-change/bace2-pmel-prior-art-policy/1")
        self.assertEqual(policy["wave"], 24)
        self.assertEqual(policy["date"], "2026-12-22")
        self.assertEqual(policy["branch"], "wave24-bace2-pmel-prior-art-2026-12-22")
        self.assertEqual(policy["base_commit"], "356da59dd436ed6db70d7f212fe6465d035e9164")
        self.assertEqual(policy["status"], "BACE2_PMEL_PRIOR_ART_REVIEWED_NO_NEW_EXPERIMENTS")
        self.assertEqual(sha256(WAVE22_RECEIPT), WAVE22_RECEIPT_SHA256)
        self.assertEqual(sha256(WAVE23_RECEIPT), WAVE23_RECEIPT_SHA256)
        self.assertEqual(policy["historical_preservation"]["unified_historical_counts"], {"runs": 14, "outputs": 85, "tracked_input_pins": 21})
        self.assertEqual(policy["claim_flags"], verifier.CLAIM_FLAGS)
        self.assertEqual(policy["expected_counts"], verifier.EXPECTED_COUNTS)
        self.assertEqual(policy["expected_mutation_case_count"], 18)
        self.assertEqual(len(policy["required_mutation_cases"]), 18)
        self.assertEqual(policy["workstream_counts"], verifier.EXPECTED_WORKSTREAM_COUNTS)

    def test_search_log_has_all_31_exact_exa_calls_and_280_slots(self) -> None:
        search_log = load(DOSSIER / "search_log.json")
        self.assertEqual(search_log["schema"], verifier.SEARCH_LOG_SCHEMA)
        self.assertEqual(search_log["date"], "2026-12-22")
        self.assertEqual(search_log["retrieval_date"], "2026-12-22")
        self.assertEqual(search_log["total_calls"], 31)
        self.assertEqual(search_log["total_numResults"], 280)
        self.assertEqual(len(search_log["calls"]), 31)
        self.assertEqual(sum(call["numResults"] for call in search_log["calls"]), 280)
        self.assertEqual([call["global_call"] for call in search_log["calls"]], list(range(1, 32)))
        payloads = {path.name: load(path) for path in sorted((DOSSIER / "payloads").glob("*.json"))}
        expected = verifier.extract_expected_calls(payloads)
        self.assertEqual(len(expected), 31)
        for actual, wanted in zip(search_log["calls"], expected):
            for key in ("workstream", "local_call", "query", "numResults", "retrieval_date"):
                self.assertEqual(actual[key], wanted[key])
        self.assertEqual(search_log["workstreams"]["validation"]["call_count"], 6)
        self.assertEqual(search_log["workstreams"]["validation"]["numResults_sum"], 40)
        for name, expected_counts in verifier.EXPECTED_WORKSTREAM_COUNTS.items():
            entry = search_log["workstreams"][name]
            self.assertEqual(entry["call_count"], expected_counts["calls"])
            self.assertEqual(entry["numResults_sum"], expected_counts["numResults"])
            self.assertEqual(entry["record_rows"], expected_counts["record_rows"])
            self.assertEqual(entry["payload_sha256"], sha256(DOSSIER / "payloads" / f"{name}.json"))

    def test_dedupe_and_filter_counts_are_exact(self) -> None:
        search_log = load(DOSSIER / "search_log.json")
        self.assertEqual(search_log["totals"], {
            "total_exa_calls": 31,
            "requested_search_result_slots": 280,
            "raw_record_rows": 80,
            "unique_canonical_sources": 54,
            "duplicate_rows_removed": 26,
            "excluded_low_quality_or_off_topic": 3,
            "unique_retained_evidence_records": 51,
        })
        self.assertEqual(len(search_log["dedupe"]["retained_source_ids"]), 51)
        self.assertEqual(len(search_log["dedupe"]["excluded_sources"]), 3)
        self.assertEqual(sorted(row["source_id"] for row in search_log["dedupe"]["excluded_sources"]), sorted(verifier.EXPECTED_EXCLUDED))
        rows = read_csv(DOSSIER / "evidence_ledger.csv")
        self.assertEqual(len(rows), 51)
        self.assertEqual(sorted(row["source_id"] for row in rows), search_log["dedupe"]["retained_source_ids"])
        self.assertEqual(len({row["source_id"] for row in rows}), 51)

    def test_decisive_sources_and_quotes_are_present(self) -> None:
        rows = {row["source_id"]: row for row in read_csv(DOSSIER / "evidence_ledger.csv")}
        required_ids = [
            "doi:10.1073/pnas.1220748110", "doi:10.1038/srep21917",
            "doi:10.14283/jpad.2016.119", "doi:10.1001/jamaneurol.2019.3988",
            "nct:NCT01739348", "doi:10.1186/s13195-019-0520-1",
            "doi:10.3233/JAD-200735", "doi:10.1056/NEJMoa1812840",
            "doi:10.15252/emmm.201809316", "doi:10.1021/acs.jmedchem.1c00359",
            "doi:10.1093/hmg/ddy429", "doi:10.1016/j.devcel.2018.04.025",
            "doi:10.1172/JCI170550", "doi:10.1038/ncomms13042",
            "pmid:9986745", "doi:10.1016/j.heliyon.2022.e11485",
            "patent:US20260286365A1",
        ]
        for source_id in required_ids:
            self.assertIn(source_id, rows)
            self.assertTrue(rows[source_id]["supporting_quote"].strip())
            self.assertTrue(rows[source_id]["url"].startswith("https://"))
        self.assertIn("7 out of 8 males and 3 out of 6 females", rows["doi:10.1038/srep21917"]["supporting_quote"])
        self.assertIn("n=1 vehicle", rows["doi:10.1038/srep21917"]["limitations"])
        self.assertIn("n=2 treated", rows["doi:10.1038/srep21917"]["limitations"])
        self.assertIn("not adult drug-induced iris lightening", rows["doi:10.1038/srep21917"]["measured_outcome"])
        self.assertIn("12-week recovery period", rows["doi:10.14283/jpad.2016.119"]["supporting_quote"])
        self.assertIn("3.8% [19 of 497]", rows["doi:10.1001/jamaneurol.2019.3988"]["supporting_quote"])
        self.assertIn("Amendment 05", rows["nct:NCT01739348"]["supporting_quote"])
        self.assertIn("Amendment 10", rows["nct:NCT01739348"]["supporting_quote"])
        self.assertIn("Amendment 13", rows["nct:NCT01739348"]["supporting_quote"])
        self.assertIn("Monitoring discontinuation proves neither safety nor harm", rows["nct:NCT01739348"]["ocular_safety"])
        self.assertIn("no significant treatment effects", rows["doi:10.1186/s13195-019-0520-1"]["supporting_quote"])
        self.assertIn("did not significantly alter retinal thickness", rows["doi:10.3233/JAD-200735"]["supporting_quote"])
        self.assertIn("2.5%", rows["doi:10.1056/NEJMoa1812840"]["supporting_quote"])
        self.assertIn("5.0%", rows["doi:10.1056/NEJMoa1812840"]["supporting_quote"])
        self.assertIn("threefold selectivity", rows["doi:10.15252/emmm.201809316"]["supporting_quote"])
        self.assertIn("3-fold BACE1/BACE2 selectivity", rows["doi:10.15252/emmm.201809316"]["measured_outcome"])
        self.assertIn("pigment-dispersion/pigmentary-glaucoma disease phenotype, not normal iris-color modulation", rows["doi:10.1093/hmg/ddy429"]["measured_outcome"])
        self.assertIn("Pmel-independent role", rows["doi:10.1016/j.devcel.2018.04.025"]["supporting_quote"])
        self.assertIn("approximately 8-fold reduction", rows["doi:10.1172/JCI170550"]["supporting_quote"])
        self.assertIn("80% CatD inhibition", rows["doi:10.1038/ncomms13042"]["supporting_quote"])
        self.assertIn("not iris", rows["doi:10.1038/ncomms13042"]["measured_outcome"])
        self.assertIn("completely prevented latanoprost-induced stimulation", rows["pmid:9986745"]["supporting_quote"])
        self.assertIn("does not establish reversal of established adult pigment", rows["pmid:9986745"]["measured_outcome"])
        self.assertIn("n=3/group", rows["doi:10.1016/j.heliyon.2022.e11485"]["measured_outcome"])
        self.assertIn("no untreated control", rows["doi:10.1016/j.heliyon.2022.e11485"]["measured_outcome"])
        self.assertIn("gradual return to the iris original hue", rows["patent:US20260286365A1"]["supporting_quote"])
        self.assertIn("not experimentally tested", rows["patent:US20260286365A1"]["reversibility"])
        self.assertIn("no 9-day washout arm was tested", rows["doi:10.1038/srep21917"]["reversibility"])
        self.assertIn("unresolved discordance", rows["doi:10.1038/srep21917"]["limitations"])
        self.assertIn("unresolved discordance", rows["doi:10.1073/pnas.1220748110"]["limitations"])
        self.assertIn("2,211 randomized/2,210 treated", rows["nct:NCT01739348"]["model_n"])
        self.assertIn("1,958 randomized (653 at 12 mg, 652 at 40 mg, 653 placebo)", rows["nct:NCT01739348"]["model_n"])
        self.assertIn("1,957 treated", rows["nct:NCT01739348"]["model_n"])
        self.assertIn("p=0.099", rows["doi:10.1016/j.heliyon.2022.e11485"]["measured_outcome"])
        self.assertIn("9.932 vs 10.287", rows["doi:10.1016/j.heliyon.2022.e11485"]["measured_outcome"])
        self.assertIn("does not establish reversal of established adult pigment", rows["doi:10.1016/j.heliyon.2022.e11485"]["measured_outcome"])
        self.assertIn("39.1%", rows["patent:US20260286365A1"]["measured_outcome"])
        self.assertIn("7.0%", rows["patent:US20260286365A1"]["measured_outcome"])
        self.assertIn("separate B16-F10 chemical assay", rows["patent:US20260286365A1"]["measured_outcome"])
        self.assertIn("prophetic", rows["patent:US20260286365A1"]["measured_outcome"])
        self.assertIn("BACE1/BACE2 inhibition did not correlate", rows["doi:10.1038/ncomms13042"]["measured_outcome"])
        self.assertIn("Cai 2012", rows["doi:10.1002/emmm.201101084"]["measured_outcome"])
        self.assertIn("normal retinal histology", rows["doi:10.1002/emmm.201101084"]["measured_outcome"])
        self.assertIn("Persistent at the 60-day endpoint", rows["doi:10.12659/MSM.895086"]["reversibility"])
        self.assertIn("permanence not established", rows["doi:10.12659/MSM.895086"]["reversibility"])
        self.assertIn("BACE1-knockout rats had normal retinal morphology", rows["doi:10.1177/0192623314553804"]["measured_outcome"])
        self.assertIn("RPE autofluorescent granules by day 5", rows["doi:10.1177/0192623314553804"]["measured_outcome"])
        self.assertIn("ERG changes by day 14", rows["doi:10.1177/0192623314553804"]["measured_outcome"])
        self.assertIn("outer-nuclear-layer thinning after a two-month treatment-free recovery", rows["doi:10.1177/0192623314553804"]["measured_outcome"])
        self.assertIn("Post-treatment progression", rows["doi:10.1177/0192623314553804"]["reversibility"])
        self.assertIn("BACE1-knockout mice had normal retinal histology", rows["doi:10.1038/ncomms13042"]["measured_outcome"])
        self.assertIn("BACE1/BACE2 inhibition did not correlate", rows["doi:10.1038/ncomms13042"]["measured_outcome"])

    def test_prostaglandin_is_a_persistence_comparator_not_lightening(self) -> None:
        rows = {row["source_id"]: row for row in read_csv(DOSSIER / "evidence_ledger.csv")}
        self.assertIn("No change in induced pigmentation for 1.5 years", rows["doi:10.1038/sj.eye.6701663"]["reversibility"])
        self.assertIn("No change in induced pigmentation during two years", rows["pmid:9154289"]["reversibility"])
        self.assertIn("No observed recovery for 5 years", rows["doi:10.1097/00061198-200002000-00016"]["reversibility"])
        self.assertIn("no washout", rows["doi:10.1034/j.1600-0749.2000.130305.x"]["reversibility"])


class ReviewAndMatrixTests(unittest.TestCase):
    def test_review_conveys_direct_answer_and_claim_boundaries(self) -> None:
        text = (DOSSIER / "PRIOR_ART_REVIEW.md").read_text(encoding="utf-8")
        policy = load(POLICY_PATH)
        for phrase in policy["review_required_phrases"]:
            self.assertIn(phrase, text)
        for identifier in policy["review_required_identifiers"]:
            self.assertIn(identifier, text)
        self.assertIn("direct_genetic_mouse_iris_evidence=true", text)
        self.assertIn("adult_pharmacologic_iris_lightening_found=false", text)
        self.assertIn("reported_human_bace_iris_outcome_found=false", text)
        self.assertIn("iris_reversibility_found=false", text)
        self.assertIn("new_experiments=0", text)
        self.assertIn("purchases=0", text)
        self.assertIn("animal_work=0", text)
        self.assertIn("Eye EM was only **n=1 vehicle/n=2 treated**", text)
        self.assertIn("3-fold BACE1/BACE2 selectivity in vitro", text)
        self.assertIn("no iris endpoint", text)
        self.assertIn("no 9-day washout was tested", text)
        self.assertIn("no 9-day washout was tested", text)
        self.assertIn("reported_human_bace_iris_outcome_found=false", text)
        self.assertIn("not a claim that no human iris outcome of any kind exists", text)
        self.assertIn("2,211 randomized/2,210 treated", text)
        self.assertIn("1,958 randomized (653 at 12 mg, 652 at 40 mg, 653 placebo)", text)
        self.assertIn("1,957 treated", text)
        self.assertIn("does not establish reversal of established adult pigment", text)
        self.assertIn("BACE1 loss/inhibition retinal evidence is contested", text)
        self.assertIn("BACE1/BACE2 inhibition did not correlate", text)
        self.assertIn("permanence is not established", text)
        self.assertIn("separate B16-F10 chemical assay", text)
        self.assertIn("unresolved discordance", text)
        self.assertIn("RPE/skin melanosomes; iris was not studied", text)
        self.assertIn("10.1177/0192623314553804", text)
        self.assertIn("10.1038/ncomms13042", text)
        self.assertIn("BACE1-knockout rats with normal retinal morphology", text)
        self.assertIn("RPE autofluorescent granules by day 5, ERG changes by day 14, and outer-nuclear-layer thinning after a two-month treatment-free recovery", text)
        self.assertIn("normal retinal histology in BACE1-knockout mice", text)
        self.assertIn("post-treatment progression", text)
        self.assertIn("not proof of iris efficacy or absolute BACE1 specificity", text)
        self.assertIn("no retrieved pigmentation, ocular, recovery, or clinical outcome", text)

    def test_outcome_matrix_covers_genetic_adult_pharmacologic_and_human_axes(self) -> None:
        rows = read_csv(DOSSIER / "outcome_matrix.csv")
        self.assertEqual(len(rows), 20)
        self.assertEqual(list(rows[0].keys()), verifier.OUTCOME_COLUMNS)
        approaches = {row["approach_or_compound"]: row for row in rows}
        self.assertIn("BACE2 constitutive knockout (mouse)", approaches)
        self.assertIn("NB-360 (dual BACE1/BACE2)", approaches)
        self.assertIn("Lanabecestat / AZD3293", approaches)
        self.assertIn("Umibecestat / CNP520", approaches)
        self.assertIn("Verubecestat / MK-8931", approaches)
        self.assertIn("Compound 6 (BACE1-selective)", approaches)
        self.assertNotIn("Closest alternative prior art", approaches)
        self.assertIn("not adult drug-induced iris lightening", approaches["NB-360 (dual BACE1/BACE2)"]["iris_outcome"])
        self.assertIn("no 9-day washout was tested", approaches["NB-360 (dual BACE1/BACE2)"]["recovery"])
        self.assertIn("PF-06751979, AM-6494, elenbecestat (BACE1-selective / BACE2-sparing comparators)", approaches)
        self.assertIn("3-fold BACE1/BACE2 selectivity", approaches["Umibecestat / CNP520"]["safety"])
        self.assertIn("2,211 randomized/2,210 treated", approaches["Verubecestat / MK-8931"]["human_evidence"])
        self.assertIn("10.1126/scitranslmed.aad9704", approaches["Verubecestat / MK-8931"]["key_source_ids"])
        self.assertIn("does not establish reversal of established adult pigment", approaches["Alpha-methyl-DL-tyrosine + latanoprost / Sadiq 2022"]["iris_outcome"])
        self.assertIn("p=0.099", approaches["Alpha-methyl-DL-tyrosine + latanoprost / Sadiq 2022"]["iris_outcome"])
        self.assertIn("39.1%", approaches["OCA2 siRNA / US20260286365A1"]["iris_outcome"])
        self.assertIn("separate B16-F10 chemical assay", approaches["OCA2 siRNA / US20260286365A1"]["iris_outcome"])
        self.assertIn("persistent at the 60-day endpoint".lower(), approaches["Nd:YAG laser benchmark (destructive)"]["recovery"].lower())
        self.assertIn("permanence not established", approaches["Nd:YAG laser benchmark (destructive)"]["recovery"])
        self.assertIn("BACE1 loss/inhibition retinal evidence (contested)", approaches)
        self.assertIn("BACE1/BACE2 inhibition did not correlate", approaches["Cathepsin D off-target (class context)"]["safety"])
        bace1_row = approaches["BACE1 loss/inhibition retinal evidence (contested)"]
        self.assertIn("10.1002/emmm.201101084", bace1_row["key_source_ids"])
        self.assertIn("10.1177/0192623314553804", bace1_row["key_source_ids"])
        self.assertIn("10.1038/ncomms13042", bace1_row["key_source_ids"])
        self.assertIn("10.1038/srep21917", bace1_row["key_source_ids"])
        self.assertIn("BACE1-knockout rats had normal retinal morphology", bace1_row["genetic_evidence"])
        self.assertIn("RPE autofluorescent granules by day 5", bace1_row["adult_pharmacologic_evidence"])
        self.assertIn("outer-nuclear-layer thinning after a two-month treatment-free recovery", bace1_row["adult_pharmacologic_evidence"])
        self.assertIn("normal retinal histology in BACE1-knockout mice", bace1_row["genetic_evidence"])
        self.assertIn("Post-treatment progression", bace1_row["recovery"])
        self.assertIn("no numerical iris outcome", approaches["Verubecestat / MK-8931"]["iris_outcome"].lower())
        self.assertIn("OCT", approaches["Verubecestat / MK-8931"]["safety"])
        self.assertIn("not absolute BACE1 specificity", approaches["Umibecestat / CNP520"]["safety"])
        self.assertIn("does not establish reversal of established adult pigment", approaches["Alpha-methyl-tyrosine / Drago 1999"]["iris_outcome"])
        self.assertIn("Only asserted", approaches["OCA2 siRNA / US20260286365A1"]["recovery"])
        self.assertIn("prophetic", approaches["OCA2 siRNA / US20260286365A1"]["recovery"])
        ledger_ids = {row["source_id"] for row in read_csv(DOSSIER / "evidence_ledger.csv")}
        for row in rows:
            for source_id in row["key_source_ids"].split("; "):
                self.assertIn(source_id, ledger_ids)


class ReceiptVerifierAndMutationTests(unittest.TestCase):
    def test_receipt_has_explicit_flags_counts_hashes_and_manifest(self) -> None:
        receipt = load(RECEIPT_PATH)
        self.assertEqual(sha256(RECEIPT_PATH), verifier.TRUSTED_RECEIPT_SHA256)
        self.assertEqual(receipt["schema"], verifier.RECEIPT_SCHEMA)
        self.assertEqual(receipt["status"], "BACE2_PMEL_PRIOR_ART_REVIEWED_NO_NEW_EXPERIMENTS")
        self.assertTrue(receipt["direct_genetic_mouse_iris_evidence"])
        self.assertFalse(receipt["adult_pharmacologic_iris_lightening_found"])
        self.assertFalse(receipt["reported_human_bace_iris_outcome_found"])
        self.assertEqual(receipt["claim_flag_definitions"], verifier.CLAIM_FLAG_DEFINITIONS)
        self.assertFalse(receipt["iris_reversibility_found"])
        self.assertEqual(receipt["new_experiments"], 0)
        self.assertEqual(receipt["purchases"], 0)
        self.assertEqual(receipt["animal_work"], 0)
        self.assertEqual(receipt["counts"]["total_exa_calls"], 31)
        self.assertEqual(receipt["counts"]["total_numResults"], 280)
        self.assertEqual(receipt["counts"]["raw_record_rows"], 80)
        self.assertEqual(receipt["counts"]["unique_canonical_sources"], 54)
        self.assertEqual(receipt["counts"]["duplicate_rows_removed"], 26)
        self.assertEqual(receipt["counts"]["excluded_low_quality_or_off_topic"], 3)
        self.assertEqual(receipt["counts"]["unique_retained_evidence_records"], 51)
        self.assertEqual(receipt["counts"]["ledger_rows"], 51)
        self.assertEqual(receipt["counts"]["outcome_matrix_rows"], 20)
        self.assertEqual(receipt["policy_sha256"], sha256(POLICY_PATH))
        self.assertEqual(receipt["script_sha256"], sha256(REPO_ROOT / "analysis/build_bace2_pmel_prior_art.py"))
        for rel in verifier.ARTIFACT_FILES:
            entry = receipt["outputs"][rel]
            self.assertEqual(entry["bytes"], (DOSSIER / rel).stat().st_size)
            self.assertEqual(entry["sha256"], sha256(DOSSIER / rel))
        for rel, entry in receipt["payload_sources"].items():
            self.assertEqual(entry["bytes"], (DOSSIER / rel).stat().st_size)
            self.assertEqual(entry["sha256"], sha256(DOSSIER / rel))
        self.assertEqual(len(receipt["source_manifest"]["retained_source_ids"]), 51)
        self.assertEqual(receipt["source_manifest"]["excluded_source_ids"], sorted(verifier.EXPECTED_EXCLUDED))
        self.assertEqual(receipt["expected_file_inventory"], sorted(
            list(verifier.ARTIFACT_FILES) + [f"payloads/{name}" for name in verifier.PAYLOAD_FILES] + ["receipt.json"]
        ))
        self.assertTrue(receipt["deterministic_regeneration"]["enabled"])
        self.assertTrue(receipt["deterministic_regeneration"]["no_wall_clock_or_environment_fields"])
        self.assertEqual(receipt["historical_preservation"]["unified_historical_counts"], {"runs": 14, "outputs": 85, "tracked_input_pins": 21})
        self.assertTrue(receipt["historical_preservation"]["unified_counts_unchanged"])

    def test_independent_verifier_passes(self) -> None:
        result = verifier.verify_dossier(
            REPO_ROOT, DOSSIER, verifier.TRUSTED_RECEIPT_SHA256,
            check_release_pins=True, check_regeneration=True, check_policy_pin=True,
        )
        self.assertTrue(result["ok"], msg=result["errors"])
        self.assertEqual(result["status"], "BACE2_PMEL_PRIOR_ART_VERIFIED")
        self.assertEqual(result["error_count"], 0)
        self.assertTrue(result["checks"]["deterministic_regeneration"])
        self.assertTrue(result["checks"]["receipt_integrity"])
        self.assertTrue(result["checks"]["search_log"])
        self.assertTrue(result["checks"]["evidence_ledger"])
        self.assertTrue(result["checks"]["outcome_matrix"])
        self.assertTrue(result["checks"]["prior_art_review"])

    def test_builtin_mutation_suite_detects_all_required_cases(self) -> None:
        mutation = verifier.run_mutation_tests(REPO_ROOT, DOSSIER)
        self.assertTrue(mutation["base_ok"])
        self.assertTrue(mutation["all_passed"])
        required = load(POLICY_PATH)["required_mutation_cases"]
        self.assertEqual(mutation["case_count"], len(required))
        self.assertEqual(mutation["passed_count"], len(required))
        self.assertEqual(len(required), 18)
        for name in required:
            self.assertIn(name, mutation["cases"])
            entry = mutation["cases"][name]
            self.assertTrue(entry["detected"], msg=name)
            self.assertFalse(any("trusted" in error and "SHA mismatch" in error for error in entry["first_errors"]), msg=f"{name}: {entry['first_errors']}")
        expectations = {
            "knockout_drug_conflation": "receipt adult_pharmacologic_iris_lightening_found",
            "false_human_iris_claim": "receipt reported_human_bace_iris_outcome_found",
            "false_reversibility_claim": "receipt iris_reversibility_found",
            "missing_epoch_monitoring_limitation": "monitoring discontinuation",
            "missing_cathepsin_d_safety": "cathepsin D",
            "altered_source_count": "unique_retained_evidence_records",
            "altered_ledger_row": "supporting_quote",
            "receipt_tampering": "direct_genetic_mouse_iris_evidence",
            "path_traversal": "unsafe path",
            "capitalized_false_claim": "forbidden pattern",
            "outcome_matrix_forbidden_claim": "outcome matrix",
            "unsupported_9day_recovery": "9-day",
            "broad_human_claim": "human iris",
            "wrong_selectivity_label": "outcome matrix required approaches",
            "laser_permanence_claim": "permanent at 60 days",
            "missing_rochin_shimshek_discordance": "unresolved discordance",
            "epoch_denominator_conflation": "2,211 randomized/2,210 treated",
            "search_log_float_count_types": "search_log total_calls must be exact int 31",
        }
        for name, expected in expectations.items():
            joined = " ".join(mutation["cases"][name]["first_errors"])
            self.assertIn(expected, joined, msg=f"{name}: {mutation['cases'][name]['first_errors']}")
        float_errors = " ".join(mutation["cases"]["search_log_float_count_types"]["first_errors"])
        self.assertIn("search_log total_calls must be exact int 31", float_errors)
        self.assertIn("search_log total_numResults must be exact int 280", float_errors)
        self.assertIn("search_log call 1 numResults must be exact int 10", float_errors)

    def test_cli_offline_mutation_run_passes(self) -> None:
        proc = subprocess.run(
            [
                sys.executable, "-B", str(ANALYSIS / "verify_bace2_pmel_prior_art.py"),
                "--offline", "--receipt-sha256", verifier.TRUSTED_RECEIPT_SHA256,
                "--mutation-tests", "--json",
            ],
            capture_output=True, text=True, check=False, timeout=180,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr or proc.stdout[:2000])
        self.assertNotIn("Traceback", proc.stderr)
        payload = json.loads(proc.stdout)
        self.assertTrue(payload["ok"])
        self.assertEqual(payload["status"], "BACE2_PMEL_PRIOR_ART_VERIFIED_WITH_MUTATIONS")
        self.assertTrue(payload["mutation_results"]["all_passed"])
        self.assertEqual(payload["mutation_results"]["passed_count"], 18)

    def test_verifier_fails_closed_for_pin_mismatch_and_non_dict_receipt(self) -> None:
        with tempfile.TemporaryDirectory(prefix="wave24-pin-") as temporary:
            target = Path(temporary) / "dossier"
            shutil.copytree(DOSSIER, target)
            result = verifier.verify_dossier(REPO_ROOT, target, "0" * 64, check_release_pins=False, check_regeneration=False)
            self.assertFalse(result["ok"])
            self.assertTrue(any("receipt SHA mismatch" in error for error in result["errors"]))
        for raw in ("", "null\n", "[]\n"):
            with tempfile.TemporaryDirectory(prefix="wave24-empty-") as temporary:
                target = Path(temporary) / "dossier"
                shutil.copytree(DOSSIER, target)
                (target / "receipt.json").write_text(raw, encoding="utf-8")
                result = verifier.verify_dossier(
                    REPO_ROOT, target, None, check_release_pins=False,
                    check_regeneration=False, check_policy_pin=False, check_trusted_pins=False,
                )
                self.assertFalse(result["ok"])
                self.assertTrue(result["errors"])

    def test_receipt_scalar_and_count_types_are_strict(self) -> None:
        cases = [
            ("wave", 24.0, "receipt wave must be exact int 24"),
            ("counts.new_experiments", False, "receipt counts.new_experiments must be exact int 0"),
            ("counts.ledger_rows", 51.0, "receipt counts.ledger_rows must be exact int 51"),
        ]
        for path_key, bad_value, expected_error in cases:
            with tempfile.TemporaryDirectory(prefix="wave24-types-") as temporary:
                target = Path(temporary) / "dossier"
                shutil.copytree(DOSSIER, target)
                receipt = load(target / "receipt.json")
                if "." in path_key:
                    parent, key = path_key.split(".")
                    receipt[parent][key] = bad_value
                else:
                    receipt[path_key] = bad_value
                (target / "receipt.json").write_text(json.dumps(receipt, indent=2, sort_keys=True, ensure_ascii=False) + "\n", encoding="utf-8")
                result = verifier.verify_dossier(
                    REPO_ROOT, target, None, check_release_pins=False,
                    check_regeneration=False, check_policy_pin=False, check_trusted_pins=False,
                )
                self.assertFalse(result["ok"], msg=path_key)
                self.assertTrue(any(expected_error in error for error in result["errors"]), msg=(path_key, result["errors"][:10]))

    def test_deterministic_regeneration_detects_review_tamper(self) -> None:
        with tempfile.TemporaryDirectory(prefix="wave24-regen-") as temporary:
            target = Path(temporary) / "dossier"
            shutil.copytree(DOSSIER, target)
            path = target / "PRIOR_ART_REVIEW.md"
            path.write_text(path.read_text(encoding="utf-8") + "\n<!-- tamper -->\n", encoding="utf-8")
            verifier._refresh_receipt(target)
            result = verifier.verify_dossier(
                REPO_ROOT, target, None, check_release_pins=False,
                check_regeneration=True, check_policy_pin=False, check_trusted_pins=False,
            )
            self.assertFalse(result["ok"])
            self.assertTrue(any("deterministic regeneration" in error for error in result["errors"]))

    def test_workflow_and_docs_contract(self) -> None:
        workflow = (REPO_ROOT / ".github/workflows/bace2-pmel-prior-art.yml").read_text(encoding="utf-8")
        self.assertIn("actions/checkout@3d3c42e5aac5ba805825da76410c181273ba90b1", workflow)
        self.assertIn("actions/setup-python@a26af69be951a213d495a4c3e4e4022e16d87065", workflow)
        self.assertIn("persist-credentials: false", workflow)
        self.assertIn("fetch-depth: 0", workflow)
        self.assertIn("--offline", workflow)
        self.assertIn("--mutation-tests", workflow)
        self.assertIn("test_bace2_pmel_prior_art.py", workflow)
        self.assertIn("verify_wave_receipts.py", workflow)
        self.assertIn("test_verify_wave_receipts.py", workflow)
        self.assertIn("bace2-pmel-prior-art-2026-12-22", workflow)
        wave = (REPO_ROOT / ".github/workflows/wave-analysis-checks.yml").read_text(encoding="utf-8")
        self.assertIn("wave24-bace2-pmel-prior-art-2026-12-22", wave)
        unified = (REPO_ROOT / "analysis/verify_wave_receipts.py").read_text(encoding="utf-8")
        self.assertIn("ADDITIVE_WAVE24_PRIOR_ART_SPECS", unified)
        self.assertIn("verify_bace2_pmel_prior_art.py", unified)
        unified_tests = (REPO_ROOT / "analysis/test_verify_wave_receipts.py").read_text(encoding="utf-8")
        self.assertIn("test_additive_wave24_prior_art_lane", unified_tests)
        readme = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
        self.assertIn("bace2-pmel-prior-art-2026-12-22", readme)
        self.assertIn("51", readme)
        analysis_readme = (REPO_ROOT / "analysis/README.md").read_text(encoding="utf-8")
        self.assertIn("bace2-pmel-prior-art-2026-12-22", analysis_readme)
        frontier = (REPO_ROOT / "docs/FRONTIER_VS_ESTABLISHED.md").read_text(encoding="utf-8")
        self.assertIn("bace2-pmel-prior-art-2026-12-22", frontier)
        self.assertIn("Wave 24", frontier)
        self.assertIn("RPE/skin melanosomes; iris was not studied", frontier)
        self.assertIn("10.1177/0192623314553804", frontier)
        self.assertNotIn("RPE/skin melanosomes, not iris", frontier)

    def test_deterministic_builder_reproduces_dossier_byte_identically(self) -> None:
        with tempfile.TemporaryDirectory(prefix="wave24-build-") as temporary:
            target = Path(temporary)
            (target / "payloads").mkdir()
            for name in builder.PAYLOAD_FILES:
                shutil.copy2(DOSSIER / "payloads" / name, target / "payloads" / name)
            builder.build_all(REPO_ROOT, target)
            for name in list(verifier.ARTIFACT_FILES) + ["receipt.json"]:
                self.assertEqual((DOSSIER / name).read_bytes(), (target / name).read_bytes(), msg=name)


if __name__ == "__main__":
    unittest.main()
