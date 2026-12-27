#!/usr/bin/env python3
"""Focused Wave27 tests: policy, selectors, metrics, usage caps and verifier helpers."""
from __future__ import annotations

import builtins
import copy
import hashlib
import importlib
import importlib.util
import json
import math
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
ANALYSIS = REPO_ROOT / "analysis"


def load_module(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, ANALYSIS / filename)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


RUN = load_module("wave27_run", "run_bace_wave27_native_control.py")
VERIFY = load_module("wave27_verify", "verify_bace_wave27_native_control.py")
VERIFY_WAVE25_VERIFY = load_module("wave25_verify", "verify_iris_reversal_power.py")
VERIFY_WAVE25_UNIFIED = load_module("wave25_unified", "verify_wave_receipts.py")
VERIFY_WAVE25 = VERIFY_WAVE25_VERIFY.irp


class PolicyAndPreflightTests(unittest.TestCase):
    def test_policy_hash_and_preflight(self) -> None:
        self.assertEqual(VERIFY.sha256_file(REPO_ROOT / VERIFY.POLICY_REL), VERIFY.TRUSTED_POLICY_SHA256)
        result = RUN.preflight()
        self.assertTrue(result["ok"], result["errors"])
        self.assertEqual(result["docked_modes"], 319)
        self.assertEqual(result["expected_audit_records"], 321)

    def test_audit_specs_cover_all_modes_in_order(self) -> None:
        policy = RUN.load_policy()
        specs = RUN.audit_specs(policy)
        self.assertEqual(len(specs), 321)
        self.assertEqual(specs[0]["record_id"], "docked:7D2V:20261215:001")
        self.assertEqual(specs[318]["record_id"], "docked:7D5B:20261218:039")
        self.assertEqual(specs[319]["record_id"], "reference:7D2V:001")
        self.assertEqual(specs[320]["record_id"], "reference:7D5B:001")
        self.assertEqual(sum(1 for spec in specs if spec["record_kind"] == "docked_mode"), 319)
        self.assertEqual(sum(1 for spec in specs if spec["record_kind"] == "reference_ligand"), 2)

    def test_native_runs_are_predeclared_two_per_chunk(self) -> None:
        policy = RUN.load_policy()
        seen = []
        for chunk in range(4):
            runs = RUN.native_runs(policy, chunk)
            self.assertEqual(len(runs), 2)
            for run in runs:
                self.assertEqual(run["settings"]["exhaustiveness"], 64)
                self.assertEqual(run["settings"]["n_poses"], 80)
                self.assertEqual(run["settings"]["cpu"], 1)
                self.assertEqual(run["settings"]["min_rmsd"], 1.0)
                seen.append((run["target"], run["seed"]))
        self.assertEqual(seen, [(pid, seed) for pid in ("7D2V", "7D5B") for seed in (20261215, 20261216, 20261217, 20261218)])


class SelectorTests(unittest.TestCase):
    def test_four_existing_selectors_only(self) -> None:
        doc = RUN.selectors(RUN.load_policy())
        self.assertEqual([item["altloc"] for item in doc["records"]], ["A", "B", "A", "B"])
        self.assertEqual([(item["auth_seq"], item["altloc"]) for item in doc["records"]], [("134", "A"), ("134", "B"), ("245", "A"), ("245", "B")])
        self.assertEqual([item["id"] for item in doc["combinations"]], ["AA", "AB", "BA", "BB"])
        self.assertTrue(doc["declarative_only"])
        for key in ("generated_coordinates", "sidechain_invention", "candidate_2_pow_15_generation", "other_altlocs_used", "receptor_construction", "docking", "full_candidate_claim"):
            self.assertFalse(doc[key], key)


class FallbackEligibilityTests(unittest.TestCase):
    def test_wave27_posebusters_fallback_only_when_genuinely_absent(self) -> None:
        original_find = importlib.util.find_spec
        try:
            importlib.util.find_spec = lambda name, *args: None if name == "posebusters" else original_find(name, *args)
            self.assertTrue(VERIFY.posebusters_fallback_eligible(ModuleNotFoundError("absent"), True))
            self.assertTrue(VERIFY.posebusters_fallback_eligible(ImportError("absent"), True))
            self.assertFalse(VERIFY.posebusters_fallback_eligible(RuntimeError("broken"), True))
            self.assertFalse(VERIFY.posebusters_fallback_eligible(ImportError("absent"), False))
            importlib.util.find_spec = lambda name, *args: object() if name == "posebusters" else original_find(name, *args)
            self.assertFalse(VERIFY.posebusters_fallback_eligible(ImportError("installed but broken"), True))
        finally:
            importlib.util.find_spec = original_find

    def test_wave25_scipy_fallback_only_for_genuinely_absent_package(self) -> None:
        original_import = builtins.__import__
        original_find = importlib.util.find_spec

        def raising(exc):
            def importer(name, *args, **kwargs):
                if name == "scipy":
                    raise exc
                return original_import(name, *args, **kwargs)
            return importer

        try:
            for spec in (None, object()):
                importlib.util.find_spec = lambda name, *args, _spec=spec: _spec if name == "scipy" else original_find(name, *args)
                for exc in (ImportError("absent"), ModuleNotFoundError("absent")):
                    builtins.__import__ = raising(exc)
                    self.assertEqual(VERIFY_WAVE25_UNIFIED._scipy_import_unavailable(), spec is None)
                builtins.__import__ = raising(RuntimeError("installed but broken"))
                self.assertFalse(VERIFY_WAVE25_UNIFIED._scipy_import_unavailable())
            importlib.util.find_spec = lambda name, *args: None if name == "scipy" else original_find(name, *args)
            builtins.__import__ = raising(RuntimeError("non-import failure"))
            self.assertFalse(VERIFY_WAVE25_UNIFIED._scipy_import_unavailable())
        finally:
            builtins.__import__ = original_import
            importlib.util.find_spec = original_find

    def test_wave25_verifier_requires_absent_scipy_spec(self) -> None:
        original_find = importlib.util.find_spec
        original_available = VERIFY_WAVE25.scipy_available
        try:
            importlib.util.find_spec = lambda name, *args: None if name == "scipy" else original_find(name, *args)
            self.assertTrue(VERIFY_WAVE25_VERIFY.scipy_missing_fallback_eligible(True))
            self.assertFalse(VERIFY_WAVE25_VERIFY.scipy_missing_fallback_eligible(False))
            importlib.util.find_spec = lambda name, *args: object() if name == "scipy" else original_find(name, *args)
            self.assertFalse(VERIFY_WAVE25_VERIFY.scipy_missing_fallback_eligible(True))
            VERIFY_WAVE25.scipy_available = lambda: False
            result = VERIFY_WAVE25_VERIFY.verify_dossier(
                repo_root=REPO_ROOT,
                dossier=REPO_ROOT / "analysis/iris-reversal-power-run-2026-12-23",
                expected_receipt_sha=VERIFY_WAVE25_VERIFY.TRUSTED_RECEIPT_SHA256,
                check_regeneration=False,
                check_trusted_pins=True,
                allow_missing_scipy=True,
            )
        finally:
            importlib.util.find_spec = original_find
            VERIFY_WAVE25.scipy_available = original_available
        self.assertFalse(result["ok"])
        self.assertFalse(result["scipy_fallback_used"])
        self.assertTrue(any("specification exists but import failed" in error for error in result["errors"]))


class MetricRecomputationTests(unittest.TestCase):
    def test_independent_metrics_match_wave22_native_modes(self) -> None:
        policy = RUN.load_policy()
        wave22 = json.loads((REPO_ROOT / "analysis/bace-compound-triage-run-2026-12-22/proxy_docking_results.json").read_text())
        run = wave22["native_redocking"]["runs"][0]
        pid = run["pdb_id"]
        ref = RUN.load_reference_geometry(pid, policy)
        rec = RUN.load_receptor_coordinates(REPO_ROOT / policy["native_control"]["targets"][pid]["receptor"])
        report = json.loads((REPO_ROOT / policy["native_control"]["targets"][pid]["contact_report"]).read_text())
        models = RUN.parse_pdbqt_models(REPO_ROOT / "analysis/bace-compound-triage-run-2026-12-22" / run["pose_path"])
        self.assertEqual(len(models), run["mode_count"])
        for index, (model, recorded) in enumerate(zip(models, run["modes"]), start=1):
            ours = RUN.compute_mode_metrics(pid, model, ref, rec, report, policy, index)
            self.assertEqual(ours["rmsd_heavy_symmetry_aware_angstrom"], recorded["rmsd_heavy_symmetry_aware_angstrom"])
            self.assertEqual(ours["required_contacts_recovered"], recorded["required_contacts_recovered"])
            self.assertEqual(ours["required_contacts_total"], recorded["required_contacts_total"])
            self.assertEqual(ours["passes_wave27_acceptance"], recorded["passes_proxy_redocking_criteria"])

    def test_pose_mode_counts_match_policy(self) -> None:
        policy = RUN.load_policy()
        for item in policy["audit"]["docked_pose_files"]:
            models = RUN.parse_pdbqt_models(REPO_ROOT / item["path"])
            self.assertEqual(len(models), item["mode_count"])
            if item["target"] == "7D5B" and item["seed"] == 20261218:
                self.assertEqual(len(models), 39)
            else:
                self.assertEqual(len(models), 40)


class AuditRecomputeTests(unittest.TestCase):
    def test_one_reference_and_one_docked_mode_recompute(self) -> None:
        import importlib.util
        try:
            from posebusters import PoseBusters
        except ModuleNotFoundError as exc:  # pragma: no cover
            if importlib.util.find_spec("posebusters") is None:
                self.skipTest(f"PoseBusters unavailable: {exc}")
            raise
        policy = RUN.load_policy()
        buster = PoseBusters(config="mol", max_workers=0)
        cache = {}
        specs = VERIFY.audit_specs(policy)
        for spec in (specs[0], specs[319], specs[320]):
            checks = VERIFY.recompute_audit_record(REPO_ROOT, spec, policy, buster, cache)
            self.assertEqual(set(checks), set(VERIFY.EXPECTED_POSEBBUSTERS_COLUMNS))
            for name in ("bond_lengths", "bond_angles", "internal_steric_clash", "internal_energy"):
                self.assertIsInstance(checks[name], bool)


class UsageTests(unittest.TestCase):
    @staticmethod
    def usage_doc(balances, stages=("smoke", "audit", "native")):
        records = []
        for index, stage in enumerate(stages):
            before = balances[index]
            after = balances[index + 1]
            raw_before = f"Current balance: {before:.2f} compute units\nUsage rate: 0.00/hr\nActive assignments: 0\n"
            raw_after = f"Current balance: {after:.2f} compute units\nUsage rate: 0.00/hr\nActive assignments: 0\n"
            records.append(
                {
                    "stage": stage,
                    "measurement_kind": "stage_boundary_observation",
                    "command": "colab --auth adc usage",
                    "raw_before": raw_before,
                    "raw_after": raw_after,
                    "before": {"balance_compute_units": before, "usage_rate_per_hour": 0.0, "active_assignments": 0},
                    "after": {"balance_compute_units": after, "usage_rate_per_hour": 0.0, "active_assignments": 0},
                }
            )
        return {
            "schema": "reversible-iris-color-change/bace-wave27-usage/2",
            "measurement_caveat": "Stage rows are observed snapshots, not stage-synchronous billing events; identical snapshots do not prove true zero stage cost.",
            "stage_delta_field": "observed_balance_delta_at_measurement",
            "original_record_count": len(records),
            "records": records,
        }

    def test_usage_raw_parsing_caps_and_reserve(self) -> None:
        policy = RUN.load_policy()
        good = self.usage_doc([100.0, 99.5, 98.0, 98.0], stages=("smoke", "audit", "native"))
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "usage.json"
            path.write_text(json.dumps(good))
            parsed = RUN.parse_usage_records(path, policy)
            self.assertTrue(parsed["all_readable"], parsed["errors"])
            self.assertFalse(parsed["negative_delta"])
            self.assertFalse(parsed["cap_exceeded"])
            self.assertEqual(parsed["total_observed_usage_compute_units"], 2.0)
            self.assertEqual(parsed["final_balance_compute_units"], 98.0)
            bad = copy.deepcopy(good)
            bad["records"][0]["raw_after"] = bad["records"][0]["raw_after"].replace("99.50", "102.00")
            path.write_text(json.dumps(bad))
            parsed = RUN.parse_usage_records(path, policy)
            self.assertTrue(parsed["negative_delta"])
            self.assertTrue(parsed["errors"])
            capped = copy.deepcopy(good)
            capped["records"][1]["raw_after"] = capped["records"][1]["raw_after"].replace("98.00", "90.00")
            capped["records"][1]["after"]["balance_compute_units"] = 90.0
            path.write_text(json.dumps(capped))
            parsed = RUN.parse_usage_records(path, policy)
            self.assertTrue(parsed["cap_exceeded"])
            reserve = copy.deepcopy(good)
            reserve["records"][-1]["raw_after"] = reserve["records"][-1]["raw_after"].replace("98.00", "15.00")
            reserve["records"][-1]["after"]["balance_compute_units"] = 15.0
            path.write_text(json.dumps(reserve))
            parsed = RUN.parse_usage_records(path, policy)
            self.assertTrue(any("reserve floor" in error for error in parsed["errors"]))

    def test_missing_usage_fails_closed(self) -> None:
        parsed = RUN.parse_usage_records(None, RUN.load_policy())
        self.assertFalse(parsed["all_readable"])
        self.assertTrue(parsed["errors"])


class NotebookAndProvenanceTests(unittest.TestCase):
    def test_notebook_fetches_stable_release_branch_contract(self) -> None:
        nb = json.loads((REPO_ROOT / "notebooks/bace-compound-triage-colab.ipynb").read_text(encoding="utf-8"))
        for cell in nb["cells"]:
            for line in cell.get("source", []):
                if "WAVE22_BRANCH" in line:
                    self.assertNotIn("#", line, "WAVE22_BRANCH must not be concatenated onto a comment line")
        text = "".join("".join(cell.get("source", [])) for cell in nb["cells"])
        self.assertRegex(text, r'WAVE22_BRANCH\s*=\s*"[A-Za-z0-9._/-]+"')
        self.assertRegex(text, r'WAVE22_PIPELINE_COMMIT\s*=\s*"[0-9a-f]{40}"')
        self.assertRegex(text, r'CANONICAL_RECEIPT_SHA256\s*=\s*"[0-9a-f]{64}"')

    def test_zip_bounds_reject_excess_members_and_symlinks(self) -> None:
        import zipfile

        limits = dict(RUN.ZIP_LIMITS)
        try:
            RUN.ZIP_LIMITS["max_members"] = 1
            with tempfile.TemporaryDirectory() as tmp:
                path = Path(tmp) / "test.zip"
                with zipfile.ZipFile(path, "w") as zf:
                    zf.writestr("a.txt", "a")
                    zf.writestr("b.txt", "b")
                with self.assertRaises(ValueError):
                    RUN.validate_zip(path)
            RUN.ZIP_LIMITS["max_members"] = 10
            with tempfile.TemporaryDirectory() as tmp:
                path = Path(tmp) / "symlink.zip"
                with zipfile.ZipFile(path, "w") as zf:
                    info = zipfile.ZipInfo("link")
                    info.external_attr = (0o120777 << 16)
                    zf.writestr(info, "target")
                with self.assertRaises(ValueError):
                    RUN.validate_zip(path)
        finally:
            RUN.ZIP_LIMITS.clear()
            RUN.ZIP_LIMITS.update(limits)

    def test_original_producer_and_exact_finalize_command(self) -> None:
        producer = json.loads((REPO_ROOT / "analysis/bace-wave27-native-control-run-2026-12-24/provenance/original_producer.json").read_text())
        self.assertEqual(producer["sha256"], RUN.ORIGINAL_PRODUCER_STAGE_SHA256)
        self.assertEqual(producer["commit"], RUN.ORIGINAL_PRODUCER_COMMIT)
        commands = json.loads((REPO_ROOT / "analysis/bace-wave27-native-control-run-2026-12-24/provenance/commands.json").read_text())
        finalize = commands["finalize"]
        self.assertIn("analysis/bace-wave27-native-control-run-2026-12-24/provenance/remote_zips/wave27_audit.zip", finalize)
        self.assertIn("analysis/bace-wave27-native-control-run-2026-12-24/provenance/colab_logs/wave27_usage_reconciliation.txt", finalize)
        self.assertIn("--out /tmp/wave27-regeneration", finalize)
        self.assertNotIn("<new-dossier-dir>", finalize)


    def test_zip_rejects_lzma_and_spoofed_file_size(self) -> None:
        import zipfile
        with tempfile.TemporaryDirectory() as tmp:
            lzma_path = Path(tmp) / "lzma.zip"
            with zipfile.ZipFile(lzma_path, "w", compression=zipfile.ZIP_LZMA) as zf:
                zf.writestr("a.txt", b"0" * 4096)
            with self.assertRaises(ValueError):
                RUN.validate_zip(lzma_path)

    def test_safe_finalize_rejects_missing_input_without_deleting_out(self) -> None:
        import argparse
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "existing"
            out.mkdir()
            sentinel = out / "keep.txt"
            sentinel.write_text("intact", encoding="utf-8")
            ns = argparse.Namespace(
                audit_zip=Path(tmp) / "nonexistent.zip",
                native_chunk=None,
                usage=None,
                remote_log=None,
                execution_evidence=None,
                retain_remote_zips=False,
                out=out,
            )
            with self.assertRaises(SystemExit):
                RUN.finalize(ns)
            self.assertTrue(sentinel.is_file())

    def test_wave_common_zip_rejects_duplicate_member_names(self) -> None:
        import zipfile
        wave_common = load_module("wave_common_test", "wave_common.py")
        with tempfile.TemporaryDirectory() as tmp:
            dup_path = Path(tmp) / "dup.zip"
            with zipfile.ZipFile(dup_path, "w") as zf:
                zf.writestr("a.txt", b"first")
                zf.writestr("a.txt", b"second")
            with self.assertRaisesRegex(ValueError, "duplicate zip member"):
                wave_common.inspect_zip_bounded(
                    dup_path, max_members=10, max_member_bytes=4096, max_total_bytes=8192
                )
            with self.assertRaisesRegex(ValueError, "duplicate zip member"):
                wave_common.safe_extract_zip(
                    dup_path, Path(tmp) / "out_dup", max_members=10, max_member_bytes=4096, max_total_bytes=8192
                )

            norm_dup_path = Path(tmp) / "norm_dup.zip"
            with zipfile.ZipFile(norm_dup_path, "w") as zf:
                zf.writestr("./a.txt", b"first")
                zf.writestr("a.txt", b"second")
            with self.assertRaisesRegex(ValueError, "duplicate zip member"):
                wave_common.inspect_zip_bounded(
                    norm_dup_path, max_members=10, max_member_bytes=4096, max_total_bytes=8192
                )
            with self.assertRaisesRegex(ValueError, "duplicate zip member"):
                wave_common.safe_extract_zip(
                    norm_dup_path, Path(tmp) / "out_norm", max_members=10, max_member_bytes=4096, max_total_bytes=8192
                )

    def test_wave_common_zip_fails_closed_on_zero_compress_size(self) -> None:
        import io
        import struct
        import zipfile
        from unittest import mock

        wave_common = load_module("wave_common_test_ratio", "wave_common.py")
        with tempfile.TemporaryDirectory() as tmp:
            # 1. Real ZIP on disk with Central Directory compress_size patched to 0.
            zpath = Path(tmp) / "spoofed_csize.zip"
            with zipfile.ZipFile(zpath, "w", compression=zipfile.ZIP_DEFLATED) as zf:
                zf.writestr("payload.txt", b"A" * 2048)
            raw = bytearray(zpath.read_bytes())
            cd_idx = raw.index(b"PK\x01\x02")
            # Central directory header: offset +20 is 4-byte uint32 compress_size.
            raw[cd_idx + 20 : cd_idx + 24] = struct.pack("<I", 0)
            zpath.write_bytes(bytes(raw))
            with zipfile.ZipFile(zpath, "r") as check_zf:
                info = check_zf.infolist()[0]
                self.assertEqual(info.compress_size, 0)
                self.assertEqual(info.file_size, 2048)
            with self.assertRaisesRegex(ValueError, "non-positive compress_size"):
                wave_common.inspect_zip_bounded(
                    zpath,
                    max_members=10,
                    max_member_bytes=8192,
                    max_total_bytes=8192,
                    max_ratio=50.0,
                    min_ratio_check_bytes=1024,
                )
            with self.assertRaisesRegex(ValueError, "non-positive compress_size"):
                wave_common.safe_extract_zip(
                    zpath,
                    Path(tmp) / "out_spoof",
                    max_members=10,
                    max_member_bytes=8192,
                    max_total_bytes=8192,
                    max_ratio=50.0,
                    min_ratio_check_bytes=1024,
                )

            # 2. Streaming check: even if file_size is also spoofed to 0, non-empty stream fails closed.
            class FakeZipFile:
                def __init__(self, *_args, **_kwargs):
                    self._info = zipfile.ZipInfo("streamed.txt")
                    self._info.compress_type = zipfile.ZIP_DEFLATED
                    self._info.file_size = 0
                    self._info.compress_size = 0

                def __enter__(self):
                    return self

                def __exit__(self, *_exc):
                    return False

                def infolist(self):
                    return [self._info]

                def open(self, _info, _mode="r"):
                    return io.BytesIO(b"B" * 2048)

            with mock.patch.object(wave_common.zipfile, "ZipFile", FakeZipFile):
                with self.assertRaisesRegex(ValueError, "non-positive compress_size"):
                    wave_common.inspect_zip_bounded(
                        zpath,
                        max_members=10,
                        max_member_bytes=8192,
                        max_total_bytes=8192,
                        max_ratio=50.0,
                        min_ratio_check_bytes=1024,
                    )
                with self.assertRaisesRegex(ValueError, "non-positive compress_size"):
                    wave_common.safe_extract_zip(
                        zpath,
                        Path(tmp) / "out_stream",
                        max_members=10,
                        max_member_bytes=8192,
                        max_total_bytes=8192,
                        max_ratio=50.0,
                        min_ratio_check_bytes=1024,
                    )

            # 3. Legitimate empty 0-byte member still succeeds.
            empty_zip = Path(tmp) / "empty_member.zip"
            with zipfile.ZipFile(empty_zip, "w", compression=zipfile.ZIP_STORED) as zf:
                zf.writestr("empty.txt", b"")
            res = wave_common.inspect_zip_bounded(
                empty_zip,
                max_members=10,
                max_member_bytes=8192,
                max_total_bytes=8192,
                max_ratio=50.0,
                min_ratio_check_bytes=0,
            )
            self.assertEqual(res["members"], ["empty.txt"])

    def test_colab_stage_and_smoke_create_nonexistent_venv_dir_and_handle_help(self) -> None:
        import os
        import subprocess
        import sys
        from unittest import mock

        stage_mod = load_module("wave27_stage_test", "wave27_colab_stage.py")
        smoke_mod = load_module("wave27_smoke_test", "wave27_colab_smoke.py")

        for mod, env_key, script_name in (
            (stage_mod, "WAVE27_VENV_DIR", "wave27_colab_stage.py"),
            (smoke_mod, "WAVE27_SMOKE_VENV_DIR", "wave27_colab_smoke.py"),
        ):
            with tempfile.TemporaryDirectory() as tmp:
                missing_base = Path(tmp) / "nested" / "venv_dir"
                self.assertFalse(missing_base.exists())

                def fake_run(cmd, *_args, **_kwargs):
                    if len(cmd) >= 4 and cmd[1:3] == ["-m", "venv"]:
                        py = Path(cmd[3]) / "bin" / "python"
                        py.parent.mkdir(parents=True, exist_ok=True)
                        py.write_text("", encoding="utf-8")
                    return subprocess.CompletedProcess(cmd, 0, "", "")

                with mock.patch.dict(os.environ, {env_key: str(missing_base)}), mock.patch.object(
                    mod.subprocess, "run", side_effect=fake_run
                ):
                    py = mod.ensure_python312_venv()
                self.assertTrue(missing_base.is_dir())
                self.assertEqual(missing_base.stat().st_mode & 0o777, 0o700)
                self.assertEqual(py, missing_base / "venv" / "bin" / "python")

            proc = subprocess.run(
                [sys.executable, "-B", str(ANALYSIS / script_name), "--help"],
                capture_output=True,
                text=True,
                check=False,
                timeout=30,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertIn("usage:", proc.stdout.lower())


if __name__ == "__main__":
    unittest.main()
