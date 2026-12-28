import copy
import json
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
            check=False, capture_output=True, text=True,
        )
        self.assertEqual(result.returncode, 1)
        self.assertEqual(json.loads(result.stdout), {"ok": False, "error": "ledger digest mismatch"})


if __name__ == "__main__":
    unittest.main()
