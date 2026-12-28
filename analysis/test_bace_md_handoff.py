import contextlib
import io
import json
import tempfile
import unittest
from importlib import metadata
from pathlib import Path
from unittest.mock import patch

from analysis import check_bace_md_handoff as handoff
from analysis import verify_bace_md_system_spec as verifier


REPO = Path(__file__).resolve().parents[1]
DOSSIER = REPO / verifier.default_dossier_rel


class BaceMdHandoffTests(unittest.TestCase):
    def test_complete_metadata_does_not_clear_any_gate(self) -> None:
        with (
            patch.object(handoff, "SITE_ENABLED", True),
            patch.object(metadata, "version", return_value="1.2.3") as version,
        ):
            result = handoff.check_handoff(REPO)
        self.assertTrue(result["wave31_archive_verified"])
        self.assertEqual(result["status"], "blocked")
        self.assertEqual(result["blocking_reasons"], ["OWNER_REVIEW_PENDING", "LOCAL_CPU_SMOKE_TEST_PENDING"])
        self.assertEqual(result["runtime_metadata_openff_route"]["status"], "metadata_found")
        self.assertEqual({call.args[0] for call in version.call_args_list}, set(handoff.OPENFF_STACK))
        self.assertTrue(result["in_silico_only"])
        for flag in (*verifier.DEFAULT_FLAG_FALSE, "local_cpu_smoke_test_executed"):
            self.assertIs(result[flag], False, flag)

    def test_incomplete_metadata_keeps_missing_and_unreadable_distinct(self) -> None:
        with (
            patch.object(handoff, "SITE_ENABLED", True),
            patch.object(metadata, "version", side_effect=["8.0", metadata.PackageNotFoundError("pdbfixer"), OSError()]),
        ):
            result = handoff.check_handoff(REPO)
        self.assertIn("LOCAL_MD_RUNTIME_METADATA_INCOMPLETE", result["blocking_reasons"])
        self.assertEqual(result["runtime_metadata_openff_route"], {
            "status": "metadata_incomplete",
            "packages": {
                "OpenMM": {"status": "metadata_found", "version": "8.0"},
                "pdbfixer": {"status": "metadata_not_found"},
                "openff-toolkit": {"status": "metadata_unreadable"},
            },
        })

    def test_no_site_does_not_report_distributions_missing(self) -> None:
        with (
            patch.object(handoff, "SITE_ENABLED", False),
            patch.object(metadata, "version") as version,
        ):
            result = handoff.check_handoff(REPO)
        version.assert_not_called()
        self.assertEqual(result["runtime_metadata_openff_route"], {
            "status": "not_checked_python_no_site", "packages": {},
        })
        self.assertIn("LOCAL_MD_RUNTIME_METADATA_NOT_CHECKED", result["blocking_reasons"])

    def test_missing_archive_fails_without_probing_environment(self) -> None:
        with (
            tempfile.TemporaryDirectory() as tmp,
            contextlib.redirect_stdout(io.StringIO()) as out,
            patch.object(handoff, "probe_runtime_metadata") as probe,
        ):
            rc = handoff.main(["--repo-root", tmp])
        probe.assert_not_called()
        self.assertEqual(rc, 1)
        report = json.loads(out.getvalue())
        self.assertEqual(report["status"], "archive_unverified")
        self.assertIsNone(report["runtime_metadata_openff_route"])
        self.assertIs(report["gpu_launch_allowed"], False)

    def test_manifest_digest_checked_before_parsing(self) -> None:
        with patch.object(verifier, "parse_strict_json") as parse:
            result = verifier.verify_dossier(REPO, DOSSIER, "0" * 64)
        parse.assert_not_called()
        self.assertFalse(result["ok"])
        self.assertIn("MANIFEST_SHA256_MISMATCH", result["error_codes"])

    def test_verifier_cli_rejects_directory_symlink_before_resolving(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            alias = Path(tmp) / "dossier_alias"
            alias.symlink_to(DOSSIER, target_is_directory=True)
            with contextlib.redirect_stderr(io.StringIO()) as err:
                rc = verifier.main([
                    "--dossier", str(alias), "--manifest-sha256", verifier.expected_manifest_sha256,
                ])
        self.assertEqual(rc, 1)
        self.assertIn("DOSSIER_SYMLINK_FORBIDDEN", err.getvalue())

    def test_self_test_does_not_copy_an_unverified_archive(self) -> None:
        with tempfile.TemporaryDirectory() as tmp, patch.object(verifier.shutil, "copytree") as copy:
            result = verifier.run_self_test(REPO, Path(tmp))
        copy.assert_not_called()
        self.assertFalse(result["ok"])
        self.assertEqual(result["total_cases"], 0)
        self.assertEqual(result["skipped_reason"], "baseline_verification_failed")


if __name__ == "__main__":
    unittest.main()
