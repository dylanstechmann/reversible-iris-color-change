"""Focused adversarial tests for the additive human iris BACE expression dossier."""
from __future__ import annotations

import contextlib
import copy
import csv
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

ANALYSIS = Path(__file__).resolve().parent
REPO_ROOT = ANALYSIS.parent
if str(ANALYSIS) not in sys.path:
    sys.path.insert(0, str(ANALYSIS))
import run_bace_human_iris_expression as driver
import verify_bace_human_iris_expression as verifier

RAW = REPO_ROOT / "analysis" / "bace-human-iris-expression-raw-2026-12-17"
DOSSIER = REPO_ROOT / "analysis" / "bace-human-iris-expression-run-2026-12-17"
WORKFLOW = REPO_ROOT / ".github" / "workflows" / "bace-human-iris-expression.yml"


def load(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def write(path: Path, payload) -> None:
    path.write_text(json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n",
                    encoding="utf-8")


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def copy_raw(parent: Path) -> Path:
    target = parent / "raw"
    shutil.copytree(RAW, target)
    return target


def copy_dossier(parent: Path) -> Path:
    target = parent / "dossier"
    shutil.copytree(DOSSIER, target)
    return target


def copy_public_repo(parent: Path) -> Path:
    root = parent / "public-repo"
    for relative in [
        "analysis/run_bace_human_iris_expression.py",
        "analysis/verify_bace_human_iris_expression.py",
        "analysis/test_bace_human_iris_expression.py",
        "analysis/bace-human-iris-expression-run-2026-12-17/HUMAN_IRIS_EXPRESSION_AUDIT.md",
        "analysis/bace-human-iris-expression-run-2026-12-17/source_provenance.json",
        "analysis/bace-human-iris-expression-run-2026-12-17/receipt.json",
        ".github/workflows/bace-human-iris-expression.yml",
        "README.md",
        "analysis/README.md",
    ]:
        source = REPO_ROOT / relative
        target = root / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, target)
    return root


def rehash_output(dossier: Path, relative: str) -> None:
    path = dossier / relative
    receipt_path = dossier / "receipt.json"
    receipt = load(receipt_path)
    receipt["outputs"][relative] = {"bytes": path.stat().st_size, "sha256": sha(path)}
    write(receipt_path, receipt)


def repin_raw(raw_dir: Path, *, sync_core: bool = True) -> tuple[dict, dict]:
    manifest_path = raw_dir / "artifact_manifest.json"
    manifest = load(manifest_path)
    for item in manifest["artifacts"]:
        path = raw_dir / item["relative_path"]
        if path.is_file():
            item["bytes"] = path.stat().st_size
            item["sha256"] = sha(path)
    if sync_core:
        for rel, entry in manifest["core_result_hashes"].items():
            path = raw_dir / rel
            if path.is_file():
                entry["bytes"] = path.stat().st_size
                entry["sha256"] = sha(path)
    write(manifest_path, manifest)
    manifest_sha = sha(manifest_path)
    (raw_dir / "artifact_manifest.json.sha256").write_text(
        f"{manifest_sha}  {verifier.EXTERNAL_ROOT}/artifact_manifest.json\n", encoding="utf-8")
    pins = {}
    for path in sorted(raw_dir.rglob("*")):
        if path.is_file():
            relative = path.relative_to(raw_dir).as_posix()
            pins[relative] = {"bytes": path.stat().st_size, "sha256": sha(path)}
    return pins, verifier.tree_record(raw_dir)


def update_receipt_raw(dossier: Path, pins: dict, tree: dict) -> None:
    path = dossier / "receipt.json"
    receipt = load(path)
    receipt["raw_artifacts"] = pins
    receipt["raw_tree"] = tree
    write(path, receipt)


def mutate_csv_row(path: Path, predicate, mutator) -> None:
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        fieldnames = reader.fieldnames
        rows = list(reader)
    matched = False
    for row in rows:
        if predicate(row):
            mutator(row)
            matched = True
    if not matched:
        raise AssertionError(f"no CSV row matched predicate in {path}")
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def verify_temp(raw_dir: Path, dossier: Path, pins=None, tree=None):
    kwargs = {}
    if pins is not None:
        kwargs["RAW_FILE_PINS"] = pins
    if tree is not None:
        kwargs["RAW_TREE"] = tree
    patcher = mock.patch.multiple(verifier, **kwargs) if kwargs else contextlib.nullcontext()
    with patcher:
        return verifier.verify_dossier(dossier=dossier, raw_dir=raw_dir, validate_docs=False)


class BaceHumanIrisExpressionTests(unittest.TestCase):
    def test_committed_positive_external_pin_and_cli(self) -> None:
        expected = sha(DOSSIER / "receipt.json")
        self.assertIn(expected, WORKFLOW.read_text(encoding="utf-8"))
        result = verifier.verify_dossier(expected_receipt_sha256=expected)
        self.assertTrue(result["ok"])
        self.assertEqual(result["status"], "HUMAN_IRIS_EXPRESSION_AUDIT_COMPLETE_NO_CLINICAL_CLAIMS")
        self.assertEqual(result["raw_files_verified"], 32)
        self.assertEqual(result["outputs_verified"], 2)
        self.assertEqual(result["population_counts_verified"], 14)
        self.assertEqual(result["exact_metrics_verified"], 24)
        self.assertEqual(result["donor_ranges_verified"], 4)
        self.assertEqual(result["donor_heterogeneity_genes_verified"], 24)
        self.assertEqual(result["zero_detection_rows_verified"], 5)
        self.assertEqual(result["limitations_verified"], 9)
        self.assertEqual(result["interpretation_limits_verified"], 6)
        self.assertTrue(result["no_clinical_claims"])
        self.assertEqual(result["unified_counts_expected"],
                         {"runs": 14, "outputs": 85, "tracked_input_pins": 21})
        proc = subprocess.run(
            [sys.executable, "-B", str(ANALYSIS / "verify_bace_human_iris_expression.py"),
             "--receipt-sha256", expected, "--json"],
            capture_output=True, text=True, check=False)
        self.assertEqual(proc.returncode, 0, msg=proc.stderr)
        payload = json.loads(proc.stdout)
        self.assertTrue(payload["ok"])
        self.assertEqual(payload["status"], verifier.STATUS)
        missing = subprocess.run(
            [sys.executable, "-B", str(ANALYSIS / "verify_bace_human_iris_expression.py"), "--json"],
            capture_output=True, text=True, check=False)
        self.assertNotEqual(missing.returncode, 0)
        with self.assertRaisesRegex(ValueError, "64 lowercase hexadecimal"):
            verifier.verify_dossier(expected_receipt_sha256="bad")
        with self.assertRaisesRegex(ValueError, "receipt SHA-256 mismatch"):
            verifier.verify_dossier(expected_receipt_sha256="0" * 64)

    def test_workflow_literal_pin_and_required_lanes(self) -> None:
        text = WORKFLOW.read_text(encoding="utf-8")
        expected = sha(DOSSIER / "receipt.json")
        commands = [
            f"python -B analysis/verify_bace_human_iris_expression.py --receipt-sha256 {expected} --json",
            "python -B -m unittest analysis.test_bace_human_iris_expression -v",
            "python -B analysis/verify_wave_receipts.py --check-explorer --json",
            "python -B -m unittest analysis.test_verify_wave_receipts -v",
        ]
        for command in commands:
            self.assertEqual(text.count(command), 1, msg=command)
        self.assertIn("branches: [main, wave15-expanded-donor-modeling-2026-12-16]", text)
        self.assertNotIn("PENDING", text)

    def test_clean_offline_regeneration_is_deterministic(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            raw = copy_raw(root)
            out = root / "out"
            proc = subprocess.run(
                [sys.executable, "-B", "-S", str(ANALYSIS / "run_bace_human_iris_expression.py"),
                 "--raw-dir", str(raw), "--out-dir", str(out)],
                capture_output=True, text=True, check=False)
            self.assertEqual(proc.returncode, 0, msg=proc.stderr)
            for relative in ["receipt.json", "HUMAN_IRIS_EXPRESSION_AUDIT.md", "source_provenance.json"]:
                self.assertEqual((out / relative).read_bytes(), (DOSSIER / relative).read_bytes(),
                                 msg=relative)
            result = verify_temp(raw, out)
            self.assertTrue(result["ok"])

    def test_raw_hash_inventory_and_manifest_tamper_fail(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            raw = copy_raw(root)
            dossier = copy_dossier(root)
            (raw / "results" / "bace_population_summary.csv").write_text("tampered\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "raw artifact byte/hash drift"):
                verify_temp(raw, dossier)
            (raw / "results" / "bace_population_summary.csv").unlink()
            with self.assertRaisesRegex(ValueError, "raw artifact inventory drift"):
                verify_temp(raw, dossier)
            extra = raw / "results" / "extra.txt"
            extra.write_text("x\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "raw artifact inventory drift"):
                verify_temp(raw, dossier)

    def test_recomputed_metric_donor_zero_population_mutations_fail(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            raw = copy_raw(root)
            dossier = copy_dossier(root)
            combined_path = raw / "results" / "combined_key_findings.json"
            combined = load(combined_path)
            combined["stromal_melanocyte_bace_donor_ranges"]["native_adult_m_str"]["BACE2"][
                "detection_fraction_max"] = 0.6
            write(combined_path, combined)
            pins, tree = repin_raw(raw)
            update_receipt_raw(dossier, pins, tree)
            with self.assertRaisesRegex(ValueError, "combined donor ranges drift"):
                verify_temp(raw, dossier, pins, tree)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            raw = copy_raw(root)
            dossier = copy_dossier(root)
            combined_path = raw / "results" / "combined_key_findings.json"
            combined = load(combined_path)
            combined["zero_detection_population_gene_rows"][0]["n_detected"] = 1
            write(combined_path, combined)
            pins, tree = repin_raw(raw)
            update_receipt_raw(dossier, pins, tree)
            with self.assertRaisesRegex(ValueError, "zero-detection rows drift"):
                verify_temp(raw, dossier, pins, tree)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            raw = copy_raw(root)
            dossier = copy_dossier(root)
            pop_path = raw / "results" / "geo_population_gene_stats.csv"
            lines = pop_path.read_text(encoding="utf-8").splitlines()
            mutated = []
            for line in lines:
                parts = line.split(",")
                if len(parts) > 15 and parts[3] == "M-Str" and parts[6] == "ALL" and parts[14] == "BACE2":
                    parts[11] = "3802"
                    parts[13] = str(1465 / 3802)
                mutated.append(",".join(parts))
            pop_path.write_text("\n".join(mutated) + "\n", encoding="utf-8")
            pins, tree = repin_raw(raw)
            update_receipt_raw(dossier, pins, tree)
            with self.assertRaises(ValueError):
                verify_temp(raw, dossier, pins, tree)
        with self.assertRaisesRegex(ValueError, "core metric drift"):
            mutated = copy.deepcopy(verifier.EXPECTED_METRICS)
            mutated["normal_atlas_uveal_melanocyte"]["BACE2"]["n_detected"] = 11598
            verifier.assert_metrics(mutated["normal_atlas_uveal_melanocyte"],
                                    verifier.EXPECTED_METRICS["normal_atlas_uveal_melanocyte"])
        with self.assertRaisesRegex(ValueError, "donor cell counts drift"):
            mutated = copy.deepcopy(verifier.EXPECTED_DONOR_RANGES["native_adult_m_str"])
            mutated["BACE2"]["donor_cell_counts"]["I94 (GSM8995755)"] = 120
            verifier.assert_range_dict(mutated, verifier.EXPECTED_DONOR_RANGES["native_adult_m_str"])

    def test_raw_limitations_and_no_clinical_claim_mutations_fail(self) -> None:
        with self.assertRaisesRegex(ValueError, "unsupported affirmative claim"):
            verifier.assert_no_unsupported_claims("Clinical efficacy is established.", "test")
        with self.assertRaisesRegex(ValueError, "unsupported affirmative claim"):
            verifier.assert_no_unsupported_claims("Protein was measured in these cells.", "test")
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            raw = copy_raw(root)
            dossier = copy_dossier(root)
            combined_path = raw / "results" / "combined_key_findings.json"
            combined = load(combined_path)
            combined["limitations"][0] = "Changed limitation."
            write(combined_path, combined)
            pins, tree = repin_raw(raw)
            update_receipt_raw(dossier, pins, tree)
            with self.assertRaisesRegex(ValueError, "limitations drift"):
                verify_temp(raw, dossier, pins, tree)
        for field, value, regex in [
            ("exact_metrics", {"bad": True}, "receipt exact metrics drift"),
            ("donor_ranges", {"bad": True}, "receipt donor ranges drift"),
            ("limitations", ["bad"], "receipt limitations drift"),
            ("claim_boundary", "Clinical efficacy is established.", "receipt claim boundary drift"),
            ("status", "CLINICAL_SAFETY_ESTABLISHED", "receipt identity/status drift"),
            ("claim_flags", {"clinical_safety": True}, "receipt claim flags drift"),
        ]:
            with tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                raw = copy_raw(root)
                dossier = copy_dossier(root)
                receipt_path = dossier / "receipt.json"
                receipt = load(receipt_path)
                receipt[field] = value
                write(receipt_path, receipt)
                with self.assertRaisesRegex(ValueError, regex):
                    verify_temp(raw, dossier)

    def test_report_and_provenance_mutation_fail(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            raw = copy_raw(root)
            dossier = copy_dossier(root)
            report_path = dossier / "HUMAN_IRIS_EXPRESSION_AUDIT.md"
            original = report_path.read_text(encoding="utf-8")
            report_path.write_text(
                original.replace("no protein, enzyme function, clinical efficacy, or clinical safety claim",
                                 "clinical efficacy is established"),
                encoding="utf-8")
            rehash_output(dossier, "HUMAN_IRIS_EXPRESSION_AUDIT.md")
            with self.assertRaisesRegex(ValueError, "canonical report drift"):
                verify_temp(raw, dossier)
            report_path.write_text(original, encoding="utf-8")
            rehash_output(dossier, "HUMAN_IRIS_EXPRESSION_AUDIT.md")
            result = verify_temp(raw, dossier)
            self.assertTrue(result["ok"])
            prov_path = dossier / "source_provenance.json"
            prov = load(prov_path)
            prov["source_urls"]["native_adult_geo"] = "https://example.invalid/GSE297613"
            write(prov_path, prov)
            rehash_output(dossier, "source_provenance.json")
            with self.assertRaisesRegex(ValueError, "rederived source provenance drift"):
                verify_temp(raw, dossier)

    def test_missing_output_extra_file_and_strict_json_fail(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            raw = copy_raw(root)
            dossier = copy_dossier(root)
            (dossier / "extra.txt").write_text("x\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "run directory file inventory drift"):
                verify_temp(raw, dossier)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            raw = copy_raw(root)
            dossier = copy_dossier(root)
            (dossier / "HUMAN_IRIS_EXPRESSION_AUDIT.md").unlink()
            with self.assertRaises(ValueError):
                verify_temp(raw, dossier)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            raw = copy_raw(root)
            dossier = copy_dossier(root)
            receipt_path = dossier / "receipt.json"
            receipt_path.write_text('{"packet": "x", "packet": "y"}', encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "duplicate JSON key"):
                verify_temp(raw, dossier)
        for token in ("NaN", "Infinity", "-Infinity"):
            with tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                raw = copy_raw(root)
                dossier = copy_dossier(root)
                receipt_path = dossier / "receipt.json"
                receipt = load(receipt_path)
                receipt["denominators"]["normal_atlas_nuclei"] = float("nan")
                raw_text = json.dumps(receipt).replace("NaN", token)
                receipt_path.write_text(raw_text, encoding="utf-8")
                with self.assertRaisesRegex(ValueError, "non-finite JSON constant"):
                    verify_temp(raw, dossier)

    def test_generator_rejects_tampered_raw_and_manifest(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            raw = copy_raw(root)
            out = root / "out"
            combined_path = raw / "results" / "combined_key_findings.json"
            combined = load(combined_path)
            combined["limitations"] = ["Changed."]
            write(combined_path, combined)
            with self.assertRaisesRegex(ValueError, "raw artifact hash drift"):
                driver.derive(raw)
            pins, tree = repin_raw(raw)
            with mock.patch.object(driver, "REQUIRED_RAW_FILES", set(pins)):
                with self.assertRaisesRegex(ValueError, "limitations drift"):
                    driver.derive(raw)
            out.mkdir()
            (out / "extra").write_text("x", encoding="utf-8")
            self.assertTrue(out.is_dir())

    def test_full_12_gene_population_and_donor_metrics_tyr_dct_mutations(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            raw = copy_raw(root)
            dossier = copy_dossier(root)
            pop = raw / "results" / "cellxgene_population_gene_stats.csv"
            mutate_csv_row(pop, lambda r: r["population"] == "Uveal_Melanocyte" and r["gene"] == "TYR",
                           lambda r: r.__setitem__("mean_cp10k", "22.74491466881149"))
            pins, tree = repin_raw(raw)
            update_receipt_raw(dossier, pins, tree)
            with self.assertRaisesRegex(ValueError, "core metric drift: TYR"):
                verify_temp(raw, dossier, pins, tree)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            raw = copy_raw(root)
            dossier = copy_dossier(root)
            pop = raw / "results" / "geo_population_gene_stats.csv"
            mutate_csv_row(pop, lambda r: r["population"] == "M-Str" and r["gene"] == "DCT",
                           lambda r: r.__setitem__("mean_log1p_cp10k", "0.0"))
            pins, tree = repin_raw(raw)
            update_receipt_raw(dossier, pins, tree)
            with self.assertRaisesRegex(ValueError, "core metric drift: DCT"):
                verify_temp(raw, dossier, pins, tree)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            raw = copy_raw(root)
            dossier = copy_dossier(root)
            donor = raw / "results" / "cellxgene_donor_population_gene_stats.csv"
            mutate_csv_row(donor, lambda r: r["population"] == "Uveal_Melanocyte"
                           and r["donor_resolution"] == "individual"
                           and r["gene"] == "DCT",
                           lambda r: r.__setitem__("mean_log1p_cp10k", "5.0"))
            pins, tree = repin_raw(raw)
            update_receipt_raw(dossier, pins, tree)
            with self.assertRaisesRegex(ValueError, "CELLxGENE heterogeneity drift"):
                verify_temp(raw, dossier, pins, tree)
        mutated = copy.deepcopy(verifier.EXPECTED_DONOR_HETEROGENEITY["normal_atlas_uveal_melanocyte"])
        mutated["DCT"]["mean_log1p_cp10k_max"] += 0.01
        with self.assertRaisesRegex(ValueError, "donor range drift: DCT"):
            verifier.assert_range_dict(mutated, verifier.EXPECTED_DONOR_HETEROGENEITY["normal_atlas_uveal_melanocyte"])
        self.assertEqual(len(verifier.EXPECTED_METRICS["normal_atlas_uveal_melanocyte"]) - 1, 12)
        self.assertEqual(len(verifier.EXPECTED_METRICS["native_adult_m_str"]) - 1, 12)
        self.assertEqual(len(verifier.EXPECTED_DONOR_HETEROGENEITY["normal_atlas_uveal_melanocyte"]), 12)

    def test_every_csv_row_ensembl_id_and_raw_report_mutations(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            raw = copy_raw(root)
            dossier = copy_dossier(root)
            pop = raw / "results" / "geo_population_gene_stats.csv"
            mutate_csv_row(pop, lambda r: r["population"] == "M-Str" and r["gene"] == "BACE2",
                           lambda r: r.__setitem__("ensembl_ids", "ENSG00000000000"))
            pins, tree = repin_raw(raw)
            update_receipt_raw(dossier, pins, tree)
            with self.assertRaisesRegex(ValueError, "Ensembl ID drift for BACE2"):
                verify_temp(raw, dossier, pins, tree)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            raw = copy_raw(root)
            dossier = copy_dossier(root)
            donor = raw / "results" / "geo_donor_population_gene_stats.csv"
            mutate_csv_row(donor, lambda r: r["population"] == "M-Str"
                           and r["gene"] == "TYR",
                           lambda r: r.__setitem__("ensembl_ids", "ENSG00000000000"))
            pins, tree = repin_raw(raw)
            update_receipt_raw(dossier, pins, tree)
            with self.assertRaisesRegex(ValueError, "Ensembl ID drift for TYR"):
                verify_temp(raw, dossier, pins, tree)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            raw = copy_raw(root)
            dossier = copy_dossier(root)
            report = raw / "results" / "REPORT.md"
            text = report.read_text(encoding="utf-8")
            self.assertIn("93.27%", text)
            report.write_text(text.replace("93.27%", "93.28%", 1), encoding="utf-8")
            pins, tree = repin_raw(raw)
            update_receipt_raw(dossier, pins, tree)
            with self.assertRaisesRegex(ValueError, "raw report panel detection drift"):
                verify_temp(raw, dossier, pins, tree)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            raw = copy_raw(root)
            dossier = copy_dossier(root)
            report = raw / "results" / "REPORT.md"
            text = report.read_text(encoding="utf-8")
            self.assertIn("65.11%", text)
            report.write_text(text.replace("65.11%", "65.12%", 1), encoding="utf-8")
            pins, tree = repin_raw(raw)
            update_receipt_raw(dossier, pins, tree)
            with self.assertRaisesRegex(ValueError, "raw report BACE2 detection drift"):
                verify_temp(raw, dossier, pins, tree)

    def test_manifest_external_only_pins_shapes_core_hashes_and_metadata_mutations(self) -> None:
        def run_case(name, mutator, regex):
            with self.subTest(case=name), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                raw = copy_raw(root)
                dossier = copy_dossier(root)
                manifest_path = raw / "artifact_manifest.json"
                manifest = load(manifest_path)
                mutator(manifest)
                write(manifest_path, manifest)
                pins, tree = repin_raw(raw, sync_core=(name != "core_hash_mismatch"))
                update_receipt_raw(dossier, pins, tree)
                with self.assertRaisesRegex(ValueError, regex):
                    verify_temp(raw, dossier, pins, tree)

        def find_external(manifest, rel):
            return next(item for item in manifest["artifacts"] if item["relative_path"] == rel)

        run_case("external_only_hash",
                 lambda m: find_external(m, "downloads/GSE297613_CombinedIris.rds").update({"sha256": "0" * 64}),
                 "external-only manifest artifact pin drift")
        run_case("duplicate_relative",
                 lambda m: m["artifacts"].append(copy.deepcopy(m["artifacts"][0])),
                 "duplicate external manifest relative_path")
        run_case("bad_hash_shape",
                 lambda m: find_external(m, "downloads/GSE297613_CombinedIris.rds").update({"sha256": "xyz"}),
                 "hash shape drift")
        run_case("bad_bytes_shape",
                 lambda m: find_external(m, "downloads/GSE297613_CombinedIris.rds").update({"bytes": 0}),
                 "byte shape drift")
        run_case("bad_path_shape",
                 lambda m: find_external(m, "downloads/GSE297613_CombinedIris.rds").update({"path": "/tmp/wrong"}),
                 "artifact path drift")
        run_case("core_hash_mismatch",
                 lambda m: m["core_result_hashes"]["results/REPORT.md"].update({"sha256": "0" * 64}),
                 "core_result_hashes")
        run_case("core_key_missing",
                 lambda m: m["core_result_hashes"].pop("results/REPORT.md"),
                 "core_result_hashes key set drift")
        run_case("root_field",
                 lambda m: m.update({"root": "/tmp/wrong-root"}),
                 "external manifest root drift")
        run_case("network_field",
                 lambda m: m.update({"network_policy": "unbounded network"}),
                 "external manifest network policy drift")
        run_case("repository_field",
                 lambda m: m.update({"repository_modifications": "edited repository"}),
                 "external manifest repository modification field drift")
        receipt = load(DOSSIER / "receipt.json")
        self.assertEqual(receipt["wave15_preservation"], verifier.PRESERVATION_RECORD)

    def test_iris_zero_detection_heading_and_donor_level_note(self) -> None:
        report = (DOSSIER / "HUMAN_IRIS_EXPRESSION_AUDIT.md").read_text(encoding="utf-8")
        self.assertIn("## Exact population-level zero-detection rows", report)
        self.assertIn("Additional donor-level zero-detection rows: 42 atlas and 35 adult", report)
        self.assertIn("not evidence of absent biology", report)
        self.assertEqual(verifier.EXPECTED_DONOR_ZERO_DETECTION_COUNTS, {"cellxgene": 42, "geo": 35})
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            raw = copy_raw(root)
            dossier = copy_dossier(root)
            report_path = dossier / "HUMAN_IRIS_EXPRESSION_AUDIT.md"
            report_path.write_text(report_path.read_text(encoding="utf-8").replace(
                "## Exact population-level zero-detection rows", "## Exact zero-detection rows"), encoding="utf-8")
            rehash_output(dossier, "HUMAN_IRIS_EXPRESSION_AUDIT.md")
            with self.assertRaises(ValueError):
                verify_temp(raw, dossier)

    def test_expanded_donor_preservation_pins_live_receipt_and_tree(self) -> None:
        donor_dir = REPO_ROOT / "analysis" / "bace-expanded-donor-run-2026-12-16"
        self.assertEqual(sha(donor_dir / "receipt.json"), verifier.EXPECTED_EXPANDED_DONOR_RECEIPT_SHA256)
        self.assertEqual(verifier.tree_record(donor_dir), verifier.EXPECTED_EXPANDED_DONOR_TREE)
        with mock.patch.object(verifier, "EXPECTED_EXPANDED_DONOR_RECEIPT_SHA256", "0" * 64):
            with self.assertRaisesRegex(ValueError, "expanded-donor receipt SHA preservation drift"):
                verifier.verify_dossier(raw_dir=RAW, validate_docs=False)
        with tempfile.TemporaryDirectory() as tmp:
            root = copy_public_repo(Path(tmp))
            donor_copy = root / "analysis" / "bace-expanded-donor-run-2026-12-16"
            shutil.copytree(donor_dir, donor_copy)
            dossier = root / "analysis" / "bace-human-iris-expression-run-2026-12-17"
            result = verifier.verify_dossier(dossier=dossier, raw_dir=RAW, repo_root=root,
                                             validate_docs=False)
            self.assertTrue(result["ok"])
            with (donor_copy / "receipt.json").open("a", encoding="utf-8") as handle:
                handle.write("\n")
            with self.assertRaisesRegex(ValueError, "expanded-donor receipt SHA preservation drift"):
                verifier.verify_dossier(dossier=dossier, raw_dir=RAW, repo_root=root, validate_docs=False)
        with tempfile.TemporaryDirectory() as tmp:
            root = copy_public_repo(Path(tmp))
            donor_copy = root / "analysis" / "bace-expanded-donor-run-2026-12-16"
            shutil.copytree(donor_dir, donor_copy)
            (donor_copy / "extra.txt").write_text("x\n", encoding="utf-8")
            dossier = root / "analysis" / "bace-human-iris-expression-run-2026-12-17"
            with self.assertRaisesRegex(ValueError, "expanded-donor tree preservation drift"):
                verifier.verify_dossier(dossier=dossier, raw_dir=RAW, repo_root=root, validate_docs=False)
        with tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            path = dossier / "receipt.json"
            receipt = load(path)
            receipt["wave15_preservation"]["expanded_donor_receipt_sha256"] = "0" * 64
            write(path, receipt)
            with self.assertRaisesRegex(ValueError, "receipt wave15 preservation drift"):
                verify_temp(RAW, dossier)

    def test_runner_no_clobber_force_exact_inventory_and_atomic_staging(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            raw = copy_raw(root)
            out = root / "out"
            out.mkdir()
            stale = out / "stale.txt"
            stale.write_text("keep\n", encoding="utf-8")
            with self.assertRaisesRegex(FileExistsError, "no-clobber"):
                driver.write_dossier(raw, out)
            self.assertEqual(stale.read_text(encoding="utf-8"), "keep\n")
            proc = subprocess.run(
                [sys.executable, "-B", "-S", str(ANALYSIS / "run_bace_human_iris_expression.py"),
                 "--raw-dir", str(raw), "--out-dir", str(out)],
                capture_output=True, text=True, check=False)
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("FileExistsError", proc.stderr)
            self.assertEqual(stale.read_text(encoding="utf-8"), "keep\n")
            with self.assertRaisesRegex(ValueError, "exact file inventory drift"):
                driver.write_dossier(raw, out, force=True)
            stale.unlink()
            driver.write_dossier(raw, out, force=True)
            self.assertEqual(sorted(p.name for p in out.iterdir()),
                             ["HUMAN_IRIS_EXPRESSION_AUDIT.md", "receipt.json", "source_provenance.json"])
            self.assertEqual((out / "receipt.json").read_bytes(), (DOSSIER / "receipt.json").read_bytes())
            with self.assertRaises(FileExistsError):
                driver.write_dossier(raw, out)
            rewritten = out / "HUMAN_IRIS_EXPRESSION_AUDIT.md"
            rewritten.write_text("stale\n", encoding="utf-8")
            with mock.patch.object(driver, "build_report", side_effect=ValueError("staging failure")):
                with self.assertRaisesRegex(ValueError, "staging failure"):
                    driver.write_dossier(raw, out, force=True)
            self.assertEqual(rewritten.read_text(encoding="utf-8"), "stale\n")
            driver.write_dossier(raw, out, force=True)
            self.assertEqual(rewritten.read_bytes(), (DOSSIER / "HUMAN_IRIS_EXPRESSION_AUDIT.md").read_bytes())
            self.assertEqual([p.name for p in root.iterdir() if p.name.startswith(".out.")], [])

    def test_public_documentation_pin_and_claim_boundaries(self) -> None:
        expected = sha(DOSSIER / "receipt.json")
        verifier.validate_public_documentation(REPO_ROOT, expected)
        with tempfile.TemporaryDirectory() as tmp:
            root = copy_public_repo(Path(tmp))
            verifier.validate_public_documentation(root, expected)
            workflow = root / ".github" / "workflows" / "bace-human-iris-expression.yml"
            workflow.write_text(workflow.read_text(encoding="utf-8").replace(expected, "0" * 64),
                                encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "pin agreement drift|external receipt SHA"):
                verifier.validate_public_documentation(root, expected)
        with tempfile.TemporaryDirectory() as tmp:
            root = copy_public_repo(Path(tmp))
            readme = root / "README.md"
            readme.write_text(readme.read_text(encoding="utf-8") + "\nClinical efficacy is established.\n",
                              encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "unsupported affirmative claim"):
                verifier.validate_public_documentation(root, expected)


if __name__ == "__main__":
    unittest.main()
