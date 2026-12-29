import copy
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import unittest

from analysis import verify_iris_optics_source_audit as audit


class IrisOpticsSourceAuditTests(unittest.TestCase):
    def setUp(self):
        area = tempfile.TemporaryDirectory()
        self.addCleanup(area.cleanup)
        self.archive = Path(area.name) / "relocated"
        shutil.copytree(audit.ARCHIVE, self.archive)
        self.ledger_path = self.archive / "source_ledger.json"
        self.pin = audit.sha256(self.ledger_path.read_bytes())
        self.clean = json.loads(self.ledger_path.read_bytes())

    def rewrite(self, obj):
        raw = json.dumps(obj).encode()
        self.ledger_path.write_bytes(raw)
        return audit.sha256(raw)

    def test_release_pin_and_relocated_archive(self):
        root = audit.ARCHIVE.parents[1]
        readme = (root / "README.md").read_text(encoding="utf-8")
        documented = re.findall(r"verify_iris_optics_source_audit\.py --ledger-sha256 ([0-9a-f]{64})", readme)
        self.assertEqual(documented, [self.pin])
        report = audit.verify(self.archive, self.pin)
        self.assertTrue(report["ok"])
        self.assertEqual(report["sources_checked"], 14)
        self.assertEqual(report["admitted_source_ids"], [])
        self.assertEqual(report["held_out_metrics"], {"held_out_delta_e_ab": None, "held_out_relative_rmse": None})

    def test_stale_pin_rejected_before_json_parse(self):
        self.ledger_path.write_bytes(b"not JSON")
        with self.assertRaisesRegex(ValueError, "ledger digest mismatch"):
            audit.verify(self.archive, self.pin)

    def test_duplicate_keys_and_nonfinite_constants_rejected_even_with_pin(self):
        for raw, message in (
            (b'{"status": "a", "status": "b"}', "duplicate JSON key"),
            (b'{"number": NaN}', "nonfinite JSON constant"),
        ):
            with self.subTest(raw=raw):
                self.ledger_path.write_bytes(raw)
                with self.assertRaisesRegex(ValueError, message):
                    audit.verify(self.archive, audit.sha256(raw))

    def test_repin_cannot_introduce_results_or_change_gate(self):
        for changes, message in (
            ({"status": "fail"}, "data-block status changed"),
            ({"admitted_source_ids": ["medina-2011"]}, "cannot have admitted"),
            ({"target_band_nm": [410, 700]}, "target band changed"),
            ({"g3_thresholds": {"cie1976_delta_e_ab_max": 7.0}}, "thresholds changed"),
        ):
            with self.subTest(changes=changes):
                pin = self.rewrite({**self.clean, **changes})
                with self.assertRaisesRegex(ValueError, message):
                    audit.verify(self.archive, pin)

    def test_repin_cannot_turn_nulls_into_zeros_or_count_false_as_zero(self):
        for field, value, message in (
            ("held_out_delta_e_ab", 0, "unevaluated metrics"),
            ("held_out_relative_rmse", 0.0, "unevaluated metrics"),
            ("model_fits", False, "execution counts"),
        ):
            with self.subTest(field=field):
                changed = copy.deepcopy(self.clean)
                changed["observed"][field] = value
                with self.assertRaisesRegex(ValueError, message):
                    audit.verify(self.archive, self.rewrite(changed))

    def test_repin_rejects_removing_or_duplicating_sources(self):
        for duplicate in (False, True):
            with self.subTest(duplicate=duplicate):
                changed = copy.deepcopy(self.clean)
                changed["sources"].pop()
                if duplicate:
                    changed["sources"].append(changed["sources"][0])
                with self.assertRaisesRegex(ValueError, "source inventory|source IDs"):
                    audit.verify(self.archive, self.rewrite(changed))

    def test_repin_cannot_change_audit_metadata_or_extra_fields(self):
        for changes, message in (
            ({"schema": "iris-optics-source-audit/2"}, "unexpected schema"),
            ({"checked_on": "2026-12-29"}, "unexpected audit date"),
            ({"scope": "all_available_data"}, "unexpected audit scope"),
            ({"unexpected": True}, "unexpected fields"),
        ):
            with self.subTest(changes=changes):
                pin = self.rewrite({**self.clean, **changes})
                with self.assertRaisesRegex(ValueError, message):
                    audit.verify(self.archive, pin)

    def test_repin_rejects_extra_execution_counts_and_bad_report_pin(self):
        changed = copy.deepcopy(self.clean)
        changed["observed"]["numeric_spectra_ingested"] = 1
        with self.assertRaisesRegex(ValueError, "execution counts"):
            audit.verify(self.archive, self.rewrite(changed))
        changed = copy.deepcopy(self.clean)
        changed["observed"]["held_out_groups"] = "0"
        with self.assertRaisesRegex(ValueError, "execution counts"):
            audit.verify(self.archive, self.rewrite(changed))
        changed = copy.deepcopy(self.clean)
        changed["report_sha256"] = "0" * 63
        with self.assertRaisesRegex(ValueError, "invalid report digest"):
            audit.verify(self.archive, self.rewrite(changed))

    def test_repin_rejects_duplicate_or_empty_queries(self):
        for queries, message in (
            ([], "missing discovery queries"),
            ([" "], "missing discovery queries"),
            ([1], "missing discovery queries"),
            (self.clean["discovery_queries"] + [self.clean["discovery_queries"][0]],
             "duplicate discovery queries"),
        ):
            with self.subTest(queries=queries):
                pin = self.rewrite({**self.clean, "discovery_queries": queries})
                with self.assertRaisesRegex(ValueError, message):
                    audit.verify(self.archive, pin)

    def test_repin_validates_source_fields_and_admission_evidence(self):
        def set_field(field, value):
            return lambda row: row.__setitem__(field, value)

        def duplicate_url(row):
            row["urls"].append(row["urls"][0])

        def set_url(url):
            return lambda row: row["urls"].__setitem__(0, url)

        def set_check(name, value):
            return lambda row: row["checks"].__setitem__(name, value)

        cases = (
            ("medina-2011", set_field("citation", "synthetic"), "unexpected fields"),
            ("medina-2011", set_field("access", " "), "missing source description"),
            ("medina-2011", set_field("urls", []), "missing source URLs"),
            ("medina-2011", set_field("urls", "https://example.com"), "missing source URLs"),
            ("medina-2011", duplicate_url, "duplicate source URLs"),
            ("medina-2011", set_url("http://example.com"), "invalid source URL"),
            ("medina-2011", set_url("https://user@example.com"), "invalid source URL"),
            ("medina-2011", set_url("https://example.com/\n"), "invalid source URL"),
            ("medina-2011", set_field("uncertainty", " "), "invalid optional source description"),
            ("medina-2011", set_check("reuse_confirmed", True), "missing reuse record"),
            ("dicecilia-2018", set_field("reported_band_nm", [480]), "invalid reported wavelength band"),
            ("dicecilia-2018", set_field("reported_group_count", True), "invalid reported group count"),
            ("dicecilia-2018", set_check("numeric_records", 0), "invalid admission check"),
            ("unander-2000", set_check("independent_groups", True),
             "unsupported independent grouping"),
        )
        for source_id, mutate, message in cases:
            with self.subTest(source=source_id, message=message):
                changed = copy.deepcopy(self.clean)
                row = next(item for item in changed["sources"] if item["id"] == source_id)
                mutate(row)
                with self.assertRaisesRegex(ValueError, message):
                    audit.verify(self.archive, self.rewrite(changed))

    def test_repin_rejects_qualifying_source_even_when_admission_list_stays_empty(self):
        changed = copy.deepcopy(self.clean)
        row = next(item for item in changed["sources"] if item["id"] == "vilaseca-cgiv")
        row["reuse"] = "synthetic mutation"
        row["checks"] = dict.fromkeys(audit.CRITERIA, True)
        with self.assertRaisesRegex(ValueError, "cannot have admitted"):
            audit.verify(self.archive, self.rewrite(changed))

    def test_empty_oversized_and_nonregular_members_rejected(self):
        def make_empty(path):
            path.write_bytes(b"")

        def make_oversized(path):
            path.write_bytes(b"x" * (audit.MAX_BYTES + 1))

        def make_directory(path):
            path.unlink()
            path.mkdir()

        def make_fifo(path):
            path.unlink()
            os.mkfifo(path)

        for kind, mutate, message in (
            ("empty", make_empty, "invalid archive member size"),
            ("oversized", make_oversized, "invalid archive member size"),
            ("directory", make_directory, "nonregular archive member"),
            ("fifo", make_fifo, "nonregular archive member"),
        ):
            with self.subTest(kind=kind), tempfile.TemporaryDirectory() as area:
                archive = Path(area) / "relocated"
                shutil.copytree(audit.ARCHIVE, archive)
                mutate(archive / "report.md")
                with self.assertRaisesRegex(ValueError, message):
                    audit.verify(archive, self.pin)

    def test_repin_rejects_missing_endpoint_and_fabricated_admission(self):
        changed = copy.deepcopy(self.clean)
        medina = next(row for row in changed["sources"] if row["id"] == "medina-2011")
        medina["checks"]["full_band"] = True
        with self.assertRaisesRegex(ValueError, "unsupported wavelength coverage"):
            audit.verify(self.archive, self.rewrite(changed))
        changed = copy.deepcopy(self.clean)
        vilaseca = next(row for row in changed["sources"] if row["id"] == "vilaseca-cgiv")
        vilaseca["reuse"] = "synthetic mutation"
        vilaseca["checks"] = dict.fromkeys(audit.CRITERIA, True)
        changed["admitted_source_ids"] = ["vilaseca-cgiv"]
        with self.assertRaisesRegex(ValueError, "cannot have admitted"):
            audit.verify(self.archive, self.rewrite(changed))

    def test_report_tampering_and_unexpected_inventory(self):
        (self.archive / "report.md").write_bytes(b"changed")
        with self.assertRaisesRegex(ValueError, "report digest mismatch"):
            audit.verify(self.archive, self.pin)
        (self.archive / "extra.csv").touch()
        with self.assertRaisesRegex(ValueError, "unexpected archive inventory"):
            audit.verify(self.archive, self.pin)

    def test_report_and_archive_symlinks_are_rejected(self):
        external = self.archive.parent / "outside.md"
        report = self.archive / "report.md"
        report.rename(external)
        report.symlink_to(external)
        with self.assertRaises(OSError):
            audit.verify(self.archive, self.pin)
        alias = self.archive.parent / "alias"
        alias.symlink_to(audit.ARCHIVE, target_is_directory=True)
        with self.assertRaises(OSError):
            audit.verify(alias, self.pin)

    def test_cli_fails_with_wrong_pin(self):
        result = subprocess.run(
            [sys.executable, "-B", "-S", audit.__file__, "--archive", str(self.archive),
             "--ledger-sha256", "0" * 64],
            check=False, capture_output=True, text=True, timeout=60,
        )
        self.assertEqual(result.returncode, 1)
        self.assertEqual(json.loads(result.stdout), {"ok": False, "error": "ledger digest mismatch"})

    def test_cli_success_and_malformed_inputs(self):
        command = [sys.executable, "-B", "-S", audit.__file__, "--archive", str(self.archive)]
        success = subprocess.run(
            [*command, "--ledger-sha256", self.pin],
            check=False, capture_output=True, text=True, timeout=60,
        )
        self.assertEqual(success.returncode, 0)
        report = json.loads(success.stdout)
        self.assertEqual(report, {
            "admitted_source_ids": [],
            "held_out_metrics": {"held_out_delta_e_ab": None, "held_out_relative_rmse": None},
            "ok": True,
            "sources_checked": 14,
            "status": "unevaluated_data_block",
        })
        malformed = subprocess.run(
            [*command, "--ledger-sha256", "not-a-sha256"],
            check=False, capture_output=True, text=True, timeout=60,
        )
        self.assertEqual(malformed.returncode, 1)
        self.assertEqual(json.loads(malformed.stdout), {"ok": False, "error": "invalid ledger pin"})
        missing = subprocess.run(
            [sys.executable, "-B", "-S", audit.__file__,
             "--archive", str(self.archive.parent / "missing"), "--ledger-sha256", self.pin],
            check=False, capture_output=True, text=True, timeout=60,
        )
        self.assertEqual(missing.returncode, 1)
        missing_report = json.loads(missing.stdout)
        self.assertIs(missing_report["ok"], False)
        self.assertIsInstance(missing_report["error"], str)


if __name__ == "__main__":
    unittest.main()
