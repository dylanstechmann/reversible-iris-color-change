#!/usr/bin/env python3
"""Focused Wave28 tests using deterministic synthetic fixtures only."""
from __future__ import annotations

import copy
import importlib.util
import json
import shutil
import sys
import tempfile
import types
import unittest
import zipfile
from pathlib import Path
from unittest import mock

REPO_ROOT = Path(__file__).resolve().parent.parent
ANALYSIS = REPO_ROOT / "analysis"
DOSSIER = REPO_ROOT / "analysis" / "bace-wave28-four-state-control-run-2026-12-25"


def load_module(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, ANALYSIS / filename)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


RUN = load_module("wave28_run", "run_bace_wave28_four_state_control.py")
VERIFY = load_module("wave28_verify", "verify_bace_wave28_four_state_control.py")
STAGE = load_module("wave28_stage", "wave28_colab_stage.py")


class PolicyAndPreflightTests(unittest.TestCase):
    def test_policy_and_preflight(self) -> None:
        result = RUN.preflight()
        self.assertTrue(result["ok"], msg=result["errors"])
        self.assertEqual(result["raw_cif_chain_rows"], 2921)
        self.assertEqual(result["raw_cif_altloc_residues"], 15)
        self.assertEqual(result["other_altloc_count"], 13)
        self.assertEqual(result["reused_aa_seeds"], [20261215, 20261216, 20261217, 20261218])
        self.assertEqual(result["aa_expected_pdbqt_sha256"], VERIFY.TRUSTED_AA_RECEPTOR)
        self.assertEqual(result["starting_balance_compute_units"], 2217.78)
        policy = RUN.load_policy()
        self.assertEqual(policy["schema"], "reversible-iris-color-change/bace-wave28-four-state-control-policy/1")
        self.assertEqual(policy["wave"], 28)
        self.assertEqual(policy["dossier"]["path"], "analysis/bace-wave28-four-state-control-run-2026-12-25")
        self.assertEqual(policy["authorization"]["caps_compute_units"], VERIFY.EXPECTED_CAPS)
        self.assertEqual(policy["authorization"]["starting_usage"]["balance_compute_units"], 2217.78)
        self.assertEqual(policy["authorization"]["starting_usage"]["active_assignments"], 0)
        self.assertEqual(policy["authorization"]["external_unattributed_usage_compute_units"], 16.07)
        self.assertTrue(policy["authorization"]["external_unattributed_usage_excluded_from_wave28_caps"])
        self.assertEqual(
            [(item["balance_compute_units"], item["disposition"]) for item in policy["authorization"]["external_unattributed_readings"]],
            [(2233.85, "EXTERNAL_UNATTRIBUTED_NOT_WAVE28"), (2217.96, "EXTERNAL_UNATTRIBUTED_NOT_WAVE28"), (2217.78, "EXTERNAL_UNATTRIBUTED_NOT_WAVE28")],
        )
        self.assertEqual(policy["authorization"]["rebaseline"]["fresh_start_balance_compute_units"], 2217.78)
        self.assertEqual(policy["authorization"]["rebaseline"]["previous_start_balance_compute_units"], 2233.85)
        self.assertTrue(policy["authorization"]["rebaseline"]["caps_unchanged"])
        self.assertEqual(policy["native_control"]["vina"], VERIFY.EXPECTED_VINA)
        self.assertEqual(RUN.sha256_file(REPO_ROOT / RUN.POLICY_REL), VERIFY.TRUSTED_POLICY_SHA256)
        self.assertEqual(policy["claims"]["state_receptor_construction_performed"], True)
        self.assertFalse(policy["claims"]["native_gate_cleared"])
        self.assertFalse(policy["claims"]["candidate_promotion_allowed"])
        self.assertFalse(policy["claims"]["clinical_claim"])
        self.assertFalse(policy["claims"]["animal_ready"])
        self.assertTrue(policy["claims"]["combinations_are_not_observed_global_conformers"])
        self.assertTrue(policy["claims"]["waters_excluded"])
        self.assertTrue(policy["claims"]["ph7_single_protonation"])
        self.assertTrue(policy["claims"]["occupancy_rewritten_by_preparation"])
        self.assertTrue(policy["claims"]["pdb2pqr_meeko_repairs_recorded"])
        self.assertFalse(policy["scope"]["local_altloc_selector_coordinate_generation"])
        self.assertFalse(policy["scope"]["local_altloc_selector_sidechain_invention"])
        self.assertTrue(policy["scope"]["preparation_pdb2pqr_rebuilds_missing_heavy_atoms"])
        self.assertTrue(policy["scope"]["preparation_pdb2pqr_moves_retained_heavy_atoms"])
        self.assertFalse(policy["scope"]["candidate_2_pow_15_generation"])
        self.assertTrue(policy["claims"]["pdb2pqr_coordinate_rebuilding_performed"])
        self.assertTrue(policy["claims"]["preparation_repairs_disclosed"])
        self.assertEqual(policy["preparation"]["repairs_disclosure"]["pdb2pqr_rebuilt_missing_heavy_atom_count_excluding_oxt"], 55)
        self.assertEqual(policy["preparation"]["repairs_disclosure"]["pdb2pqr_moved_retained_heavy_atom_count_gt_0.001A"], 6)
        self.assertEqual(policy["preparation"]["repairs_disclosure"]["pdb2pqr_added_oxt_count"], 1)
        for legacy in ("generated_coordinates", "sidechain_invention", "coordinate_generation"):
            self.assertNotIn(legacy, policy["claims"])
            self.assertNotIn(legacy, policy["scope"])
            self.assertNotIn(legacy, policy["labels"])
            self.assertNotIn(legacy, policy["selectors"])
        self.assertTrue(policy["reuse_wave27_aa"]["must_be_copied_not_relabeled_or_recomputed"])

    def test_exact_state_hashes_and_selectors(self) -> None:
        policy = RUN.load_policy()
        doc = RUN.selectors(policy)
        self.assertEqual(doc["schema"], "reversible-iris-color-change/bace-wave28-selectors/1")
        self.assertEqual(len(doc["other_altloc_residues"]), 13)
        self.assertTrue(all(item["selected"] == "A" for item in doc["other_altloc_residues"]))
        var = {item["id"]: item for item in doc["variable_residues"]}
        self.assertEqual(var["ILE134"]["altloc_coordinate_sha256"]["A"], "d994461bfce817adb1d14bd7156cb6d56d0f90c4c69e931a7f267ae32f011690")
        self.assertEqual(var["ILE134"]["altloc_coordinate_sha256"]["B"], "e0599ed6edbf2e72a6e37a529689ba53e9f5b4923118f5642b2bb4e718da3e54")
        self.assertEqual(var["THR245"]["altloc_coordinate_sha256"]["A"], "49e9ca7bfa26b6f2191cc5b93ec0563fbeaf7107aede8063f4440d780feb4a66")
        self.assertEqual(var["THR245"]["altloc_coordinate_sha256"]["B"], "01cdc7aa1f43d2fb3480965de087abe148b0b7e846507514ed9ed641f847a9fd")
        self.assertEqual([c["id"] for c in doc["combinations"]], ["AA", "AB", "BA", "BB"])
        self.assertEqual([c["reused_from_wave27"] for c in doc["combinations"]], [True, False, False, False])
        self.assertTrue(all(c["observed_global_conformer"] is False for c in doc["combinations"]))
        for key in ("local_altloc_selector_generated_coordinates", "local_altloc_selector_sidechain_invention", "local_altloc_selector_coordinate_generation", "candidate_2_pow_15_generation", "altloc_union", "altloc_averaging"):
            self.assertFalse(doc[key])
        self.assertNotIn("generated_coordinates", doc)
        self.assertNotIn("sidechain_invention", doc)
        self.assertTrue(doc["no_2_pow_15"])
        self.assertTrue(doc["combinations_are_not_observed_global_conformers"])

    def test_requirements_pin_pdb2pqr_wheel_hash(self) -> None:
        text = (ANALYSIS / "wave28-colab-requirements.txt").read_text(encoding="utf-8")
        self.assertIn("pdb2pqr==3.8.0 --hash=sha256:e4bb6a51bd40faaf3a9c012c2a5057cb4e0afbb927c7e6706852172d115a253e", text)
        self.assertIn("vina==1.2.7", text)
        self.assertIn("meeko==0.8.0", text)
        self.assertIn("--require-hashes", text)

    def test_build_remote_payloads(self) -> None:
        with tempfile.TemporaryDirectory(prefix="wave28-build-") as temporary:
            smoke = RUN.build_remote("smoke", None, Path(temporary) / "smoke.py")
            self.assertTrue(smoke["ok"])
            self.assertEqual(smoke["stage"], "smoke")
            self.assertTrue(Path(smoke["path"]).is_file())
            for state in ("AB", "BA", "BB"):
                built = RUN.build_remote("native", state, Path(temporary) / f"{state}.py")
                self.assertTrue(built["ok"])
                self.assertEqual(built["state"], state)
                self.assertIn("native_chunk", built["chunk"])
            with self.assertRaises(SystemExit):
                RUN.build_remote("native", "AA", Path(temporary) / "AA.py")
            with self.assertRaises(SystemExit):
                RUN.build_remote("native", None, Path(temporary) / "x.py")

    def test_verifier_does_not_import_generator(self) -> None:
        text = (ANALYSIS / "verify_bace_wave28_four_state_control.py").read_text(encoding="utf-8")
        self.assertNotIn("import run_bace_wave28_four_state_control", text)
        self.assertNotIn("from run_bace_wave28_four_state_control", text)
        self.assertNotIn("import run_bace_compound_triage", text)
        self.assertNotIn("from run_bace_compound_triage", text)


class UsageTests(unittest.TestCase):
    def _records(self):
        policy = RUN.load_policy()
        caveat = "Stage rows are observed raw Colab usage snapshots at measurement time, not stage-synchronous billing events; Wave27 observed usage is not a forecast."
        records = []
        stages = [("smoke", None, 0.10), ("native_chunk1", "AB", 0.20), ("native_chunk2", "BA", 0.20), ("native_chunk3", "BB", 0.20), ("retrieval_idle", None, 0.05), ("post_run_balance", None, 0.0)]
        current = 2217.78
        for stage, state, delta in stages:
            after = round(current - delta, 2)
            raw_before = f"Current balance: {current:.2f} compute units\nUsage rate: 0.00/hr\nActive assignments: 0\n"
            raw_after = f"Current balance: {after:.2f} compute units\nUsage rate: 0.00/hr\nActive assignments: 0\n"
            rec = {"stage": stage, "measurement_kind": "stage_boundary_observation", "raw_before": raw_before, "raw_after": raw_after, "before": {"balance_compute_units": current, "usage_rate_per_hour": 0.0, "active_assignments": 0}, "after": {"balance_compute_units": after, "usage_rate_per_hour": 0.0, "active_assignments": 0}, "observed_balance_delta_at_measurement": round(current - after, 6)}
            if state:
                rec["state"] = state
            records.append(rec)
            current = after
        return policy, {"schema": "reversible-iris-color-change/bace-wave28-usage-receipts/1", "stage_delta_field": "observed_balance_delta_at_measurement", "measurement_caveat": caveat, "records": records}

    def test_missing_usage_fails_closed(self) -> None:
        policy = RUN.load_policy()
        result = RUN.summarize_usage(None, policy)
        self.assertFalse(result["all_readable"])
        self.assertTrue(result["errors"])
        self.assertIsNone(result["total_observed_usage_compute_units"])

    def test_usage_parsing_caps_and_negative(self) -> None:
        policy, doc = self._records()
        result = RUN.summarize_usage(doc, policy)
        self.assertEqual(result["errors"], [])
        self.assertAlmostEqual(result["total_observed_usage_compute_units"], 0.75, places=6)
        self.assertFalse(result["cap_exceeded"])
        self.assertFalse(result["negative_delta"])
        bad = copy.deepcopy(doc)
        bad["records"][1]["raw_after"] = "Current balance: 2240.00 compute units\nUsage rate: 0.00/hr\nActive assignments: 0\n"
        bad["records"][1]["after"]["balance_compute_units"] = 2240.0
        bad["records"][1]["observed_balance_delta_at_measurement"] = -10.0
        negative = RUN.summarize_usage(bad, policy)
        self.assertTrue(negative["negative_delta"])
        self.assertTrue(any("negative" in e for e in negative["errors"]))
        over = copy.deepcopy(doc)
        over["records"][2]["raw_after"] = "Current balance: 2190.00 compute units\nUsage rate: 0.00/hr\nActive assignments: 0\n"
        over["records"][2]["after"]["balance_compute_units"] = 2190.0
        over["records"][2]["observed_balance_delta_at_measurement"] = round(over["records"][2]["before"]["balance_compute_units"] - 2190.0, 6)
        capped = RUN.summarize_usage(over, policy)
        self.assertTrue(capped["cap_exceeded"])
        self.assertTrue(any("cap exceeded" in e for e in capped["errors"]))


class VerifierAndDossierTests(unittest.TestCase):

    def test_wave28_dossier_excluded_from_historical_counts(self) -> None:
        import sys
        sys.path.insert(0, str(ANALYSIS))
        import verify_wave_receipts as unified

        result = unified.verify_all_wave_receipts(verify_additive=False, check_explorer=False)
        self.assertTrue(result["ok"], msg=result["errors"])
        self.assertEqual((result["runs_verified"], result["outputs_verified"], result["tracked_input_pins_verified"]), (14, 85, 21))
        self.assertIn("bace-wave28-four-state-control-run-2026-12-25", result["historical_count_exclusion"]["excluded_from_historical_counts"])

    def test_synthetic_self_test_catches_required_mutations(self) -> None:
        result = VERIFY.run_self_test()
        self.assertTrue(result["ok"], msg=result.get("not_caught"))
        names = {item["name"] for item in result["mutations"]}
        required = {
            "synthetic_baseline", "state_swap", "state_union", "state_averaging", "occupancy_promotion",
            "aa_clone_as_bb", "missing_state", "moved_atom", "dropped_mode", "dropped_contact",
            "fabricated_pass", "seed_cutoff_relaxation", "overspend",
            "false_native_candidate_clinical_claims", "receipt_tamper", "historical_pin_tamper",
            "pending_incomplete_rejected", "contact_atom_move", "nonlocal_atom_move", "nonlocal_atom_delete",
            "rebuilt_ledger_substitution", "omitted_gate_state", "false_pass_booleans", "cleared_reuse_count",
            "wrong_altloc_labels", "pose_index_map_swap", "zip_empty", "zip_missing_smoke_receptor",
            "zip_missing_native_pose", "zip_missing_native_log", "zip_missing_native_summary",
            "zip_missing_native_prep", "zip_unexpected_member", "correction_ab_energies",
            "correction_ab_run_status", "correction_ab_elapsed", "correction_ab_command_args",
        }
        self.assertTrue(required.issubset(names), msg=required - names)
        self.assertTrue(all(item["caught"] for item in result["mutations"]))

    def test_committed_executed_dossier_is_complete_and_verified(self) -> None:
        receipt_path = DOSSIER / "receipt.json"
        self.assertTrue(receipt_path.is_file())
        receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
        self.assertIn(receipt["status"], {VERIFY.PASS_STATUS, VERIFY.FAIL_STATUS})
        self.assertTrue(receipt["executed"])
        self.assertFalse(receipt["claims"]["native_gate_cleared"])
        self.assertFalse(receipt["claims"]["candidate_promotion_allowed"])
        self.assertTrue(receipt["smoke"]["executed"])
        self.assertTrue(receipt["smoke"]["aa_rebuild_byte_identical"])
        self.assertEqual(receipt["native_control"]["runs_completed"], 16)
        self.assertEqual(receipt["usage"]["starting_balance_compute_units"], 2217.78)
        self.assertEqual(receipt["usage"]["total_observed_usage_compute_units"], 0.09)
        self.assertEqual(receipt["usage"]["final_balance_compute_units"], 2217.69)
        self.assertEqual(receipt["usage"]["final_active_assignments"], 0)
        self.assertTrue(receipt["claims"]["pdb2pqr_coordinate_rebuilding_performed"])
        self.assertTrue(receipt["claims"]["preparation_repairs_disclosed"])
        self.assertFalse(receipt["claims"]["local_altloc_selector_coordinate_generation"])
        self.assertEqual(receipt["native_control"]["runs_reused"], 4)
        self.assertEqual(receipt["native_control"]["reused_aa_runs"], 4)
        policy = json.loads((DOSSIER / "policy.json").read_text(encoding="utf-8"))
        self.assertEqual(policy["authorization"]["starting_usage"]["balance_compute_units"], 2217.78)
        self.assertEqual(policy["authorization"]["rebaseline"]["previous_start_balance_compute_units"], 2233.85)
        self.assertEqual(policy["preparation"]["repairs_disclosure"]["pdb2pqr_rebuilt_missing_heavy_atom_count_excluding_oxt"], 55)
        self.assertTrue((DOSSIER / "provenance/blocker_preflight/blocker_preflight.json").is_file())
        self.assertTrue((DOSSIER / "provenance/redaction_ledger.json").is_file())
        self.assertTrue((DOSSIER / "provenance/executed_source_manifest.json").is_file())
        self.assertTrue((DOSSIER / "provenance/remote_zips/manifest.json").is_file())
        self.assertTrue((DOSSIER / "provenance/review_corrections.json").is_file())
        for rel in ("policy.json", "requirements.txt", "run_manifest.json", "run_usage.json", "usage_receipts.json", "colab_active_assignments.json", "native_gate_status.json", "reproduction_manifest.json", "colab_stage.py", "colab_stage_source_hash.txt", "tool_source_hashes.json", "selectors/wave28_selectors.json", "colab_inputs/manifest.json", "native_controls/AA/reuse_binding.json", "native_pose_archive/manifest.json", "native_controls/native_metrics.json", "report.md", "provenance/remote_zips/wave28_smoke.zip", "provenance/remote_zips/wave28_native_AB.zip", "provenance/remote_zips/wave28_native_BA.zip", "provenance/remote_zips/wave28_native_BB.zip"):
            self.assertTrue((DOSSIER / rel).is_file(), msg=rel)
        # Review: derive mechanism summaries from all retained modes (BB fails RMSD, not ASP48 contact universally).
        metrics = json.loads((DOSSIER / "native_controls/native_metrics.json").read_text(encoding="utf-8"))
        bb = metrics["by_state"]["BB"]
        self.assertTrue(bb["mechanism_summary"]["any_all_six_contacts"])
        self.assertFalse(bb["mechanism_summary"]["any_joint"])
        self.assertEqual(bb["mechanism_summary"]["failure_mechanism"], "rmsd_above_2A_with_contact_capable_modes")
        self.assertEqual(bb["mechanism_summary"]["contact_capable_mode_count"], 4)
        self.assertTrue(all(3.95 <= v <= 4.3 for v in bb["mechanism_summary"]["contact_capable_rmsd_range_angstrom"]))
        report = (DOSSIER / "report.md").read_text(encoding="utf-8")
        self.assertIn("failure_mechanism=rmsd_above_2A_with_contact_capable_modes", report)
        self.assertIn("rebuilt_missing_heavy_atoms_excluding_oxt=`55`", report)
        self.assertIn("moved_retained_heavy_atoms_gt_0.001A=`6`", report)
        for legacy in ("no_generated_sidechain_coordinates", "pdb2pqr_rebuilt_atoms_are_proxy_repairs_only"):
            self.assertNotIn(legacy, (DOSSIER / "native_controls/AB/7D5B_AB_rebuilt_atoms_ledger.json").read_text(encoding="utf-8"))
        for state in ("AB", "BA", "BB"):
            self.assertTrue((DOSSIER / "native_controls" / state / "native_summary.json").is_file())
        result = VERIFY.verify_dossier(REPO_ROOT, DOSSIER, VERIFY.sha256_file(receipt_path))
        self.assertTrue(result["ok"], msg=result["errors"])
        self.assertEqual(result["status"], receipt["status"])
        self.assertEqual(result["native_runs"], 16)
        self.assertTrue(result["smoke_ok"])
        for state in ("AA", "AB", "BA", "BB"):
            self.assertEqual(result["states"][state]["runs"], 4)
            self.assertTrue(result["states"][state]["all_modes_retained"])

    def test_unified_wave28_lane_and_ci_pin_are_external(self) -> None:
        import sys
        sys.path.insert(0, str(ANALYSIS))
        import verify_wave_receipts as unified
        spec = unified.ADDITIVE_WAVE28_FOUR_STATE_CONTROL_SPECS[0]
        self.assertEqual(spec["run"], "bace-wave28-four-state-control-run-2026-12-25")
        self.assertEqual(spec["verifier"], "verify_bace_wave28_four_state_control.py")
        self.assertRegex(spec["receipt_sha256"], r"^[0-9a-f]{64}$")
        workflow = (REPO_ROOT / ".github/workflows/bace-wave28-four-state-control.yml").read_text(encoding="utf-8")
        self.assertIn(spec["receipt_sha256"], workflow)
        self.assertIn("verify_bace_wave28_four_state_control.py", workflow)
        self.assertIn("test_bace_wave28_four_state_control", workflow)
        self.assertNotIn("PLACEHOLDER", spec["receipt_sha256"])
        self.assertNotIn("PLACEHOLDER", workflow)

    def test_standalone_cli_requires_receipt_pin_except_self_test(self) -> None:
        import contextlib
        import io
        err = io.StringIO()
        with contextlib.redirect_stderr(err):
            self.assertEqual(VERIFY.main(["--offline"]), 2)
        self.assertIn("--receipt-sha256", err.getvalue())
        err = io.StringIO()
        with contextlib.redirect_stderr(err):
            self.assertEqual(VERIFY.main(["--offline", "--mutation-tests"]), 2)
        self.assertIn("--receipt-sha256", err.getvalue())
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            self.assertEqual(VERIFY.main(["--offline", "--self-test"]), 0)
        payload = json.loads(out.getvalue())
        self.assertTrue(payload["ok"])
        self.assertEqual(payload["not_caught"], [])

    def test_pending_regeneration_is_deterministic(self) -> None:
        policy = RUN.load_policy()
        with tempfile.TemporaryDirectory(prefix="wave28-pending-det-") as temporary:
            a = Path(temporary) / "a"
            b = Path(temporary) / "b"
            res_a = RUN.finalize_pending(a, policy)
            res_b = RUN.finalize_pending(b, policy)
            self.assertEqual(res_a["receipt_sha256"], res_b["receipt_sha256"])
            files_a = {str(p.relative_to(a)): VERIFY.sha256_file(p) for p in sorted(a.rglob("*")) if p.is_file()}
            files_b = {str(p.relative_to(b)): VERIFY.sha256_file(p) for p in sorted(b.rglob("*")) if p.is_file()}
            self.assertEqual(files_a, files_b)
            self.assertNotIn("timestamp", "".join(files_a.keys()).lower())
            aa_binding = json.loads((a / "native_controls/AA/reuse_binding.json").read_text(encoding="utf-8"))
            self.assertEqual(len(aa_binding["runs"]), 4)
            self.assertTrue(all(run["source_pose_sha256"] == run["archived_pose_sha256"] for run in aa_binding["runs"]))


class StageStatusTests(unittest.TestCase):
    def test_native_success_summary_and_zip_are_completed(self) -> None:
        class FakeVina:
            def __init__(self, **kwargs):
                self.kwargs = kwargs

            def set_receptor(self, path):
                return None

            def set_ligand_from_file(self, path):
                return None

            def compute_vina_maps(self, center, box_size):
                return None

            def dock(self, **kwargs):
                return None

            def write_poses(self, path, n_poses, energy_range):
                Path(path).write_text(
                    "MODEL 1\nREMARK VINA RESULT: -9.000 0.000 0.000\n"
                    "ATOM      1  C   UNL     1      19.595  -7.410 -18.102  1.00  0.00    +0.018 A \n"
                    "ENDMDL\nEND\n",
                    encoding="utf-8",
                )

            def energies(self, n_poses):
                return [[-9.0, 0.0, 0.0, 0.0, 0.0]]

        with tempfile.TemporaryDirectory(prefix="wave28-stage-status-") as temporary:
            root = Path(temporary)
            inputs = root / "inputs"
            inputs.mkdir()
            (inputs / "7D5B_66F_native.pdbqt").write_text("END\n", encoding="utf-8")
            work = root / "work"
            work.mkdir()
            prep = {
                "state": "AB",
                "status": "completed",
                "altloc_composition": {"ILE134_altloc": "A", "THR245_altloc": "B", "other_13_altlocs": "A-selected complete proxy"},
                "commands": [],
                "files": {},
                "local_atom_preservation": {},
                "repairs": {},
                "occupancy": {},
                "required_contact_atoms": [],
                "receptor_pdbqt_atom_count": 0,
                "receptor_pdbqt_heavy_atom_count": 0,
                "receptor_pdbqt_sha256": "0" * 64,
            }
            runs = [
                {"state": "AB", "target": "7D5B", "seed": seed, "ligand": "7D5B_66F_native.pdbqt", "receptor": "7D5B_AB.pdbqt", "center": [0.0, 0.0, 0.0], "box_size": [26.0, 26.0, 26.0], "settings": VERIFY.EXPECTED_VINA}
                for seed in RUN.SEEDS
            ]
            payload = {"stage": "native", "state": "AB", "chunk": "native_chunk1", "files": {}, "input_hashes": {}, "settings": VERIFY.EXPECTED_VINA, "runs": runs}
            with mock.patch.object(STAGE, "WORK", work), mock.patch.object(STAGE, "prepare_state_receptor", return_value=prep), mock.patch.dict(sys.modules, {"vina": types.SimpleNamespace(Vina=FakeVina)}):
                result = STAGE.run_native(payload, inputs)
                self.assertEqual(result["summary"]["status"], "completed")
                self.assertFalse(result["summary"]["fail_closed"])
                self.assertEqual(result["summary"]["runs_completed"], 4)
                out = STAGE.write_zip("native", payload, result, {"packages": {}})
                with zipfile.ZipFile(out) as zf:
                    state = json.loads(zf.read("state.json").decode("utf-8"))
                self.assertEqual(state["status"], "completed")


class StageFailClosedTests(unittest.TestCase):
    def _run_native_case(self, pose_text: str, energies=None, patch_dumps: bool = False):
        class FakeVina:
            def __init__(self, **kwargs): pass
            def set_receptor(self, path): return None
            def set_ligand_from_file(self, path): return None
            def compute_vina_maps(self, center, box_size): return None
            def dock(self, **kwargs): return None
            def write_poses(self, path, n_poses, energy_range):
                if pose_text is not None:
                    Path(path).write_text(pose_text, encoding="utf-8")
            def energies(self, n_poses):
                return energies if energies is not None else [[-9.0, 0.0, 0.0, 0.0, 0.0]]
        temporary = tempfile.TemporaryDirectory(prefix="wave28-stage-fail-")
        root = Path(temporary.name)
        inputs = root / "inputs"; inputs.mkdir()
        (inputs / "7D5B_66F_native.pdbqt").write_text("END\n", encoding="utf-8")
        work = root / "work"; work.mkdir()
        prep = {"state": "AB", "status": "completed", "altloc_composition": VERIFY.expected_altloc_composition("AB"), "commands": [], "files": {}, "local_atom_preservation": {}, "repairs": {}, "occupancy": {}, "required_contact_atoms": [], "receptor_pdbqt_atom_count": 0, "receptor_pdbqt_heavy_atom_count": 0, "receptor_pdbqt_sha256": "0" * 64}
        runs = [{"state": "AB", "target": "7D5B", "seed": seed, "ligand": "7D5B_66F_native.pdbqt", "receptor": "7D5B_AB.pdbqt", "center": [0.0, 0.0, 0.0], "box_size": [26.0, 26.0, 26.0], "settings": VERIFY.EXPECTED_VINA} for seed in RUN.SEEDS]
        payload = {"stage": "native", "state": "AB", "chunk": "native_chunk1", "files": {}, "input_hashes": {}, "settings": VERIFY.EXPECTED_VINA, "runs": runs}
        patcher = mock.patch.object(STAGE.json, "dumps", return_value="{}") if patch_dumps else mock.patch.object(STAGE.json, "dumps", wraps=json.dumps)
        with mock.patch.object(STAGE, "WORK", work), mock.patch.object(STAGE, "prepare_state_receptor", return_value=prep), mock.patch.dict(sys.modules, {"vina": types.SimpleNamespace(Vina=FakeVina)}), patcher:
            result = STAGE.run_native(payload, inputs)
        return temporary, result

    def test_missing_pose_file_is_integrity_fail_closed(self) -> None:
        temporary, result = self._run_native_case(None)
        try:
            self.assertEqual(result["summary"]["status"], "integrity_or_infrastructure_fail_closed")
            self.assertTrue(result["summary"]["fail_closed"])
            self.assertEqual(result["summary"]["failure_class"], "integrity_or_infrastructure")
            self.assertEqual(result["summary"]["runs_completed"], 0)
            self.assertTrue(all(r["status"] == "integrity_failed" and r["failure_class"] == "integrity_or_infrastructure" for r in result["summary"]["runs"]))
        finally:
            temporary.cleanup()

    def test_zero_modes_is_infrastructure_not_scientific_failure(self) -> None:
        temporary, result = self._run_native_case("END\n", energies=[])
        try:
            self.assertEqual(result["summary"]["status"], "integrity_or_infrastructure_fail_closed")
            self.assertTrue(result["summary"]["fail_closed"])
            self.assertTrue(all(r["status"] == "integrity_failed" for r in result["summary"]["runs"]))
            self.assertTrue(all(r["mode_count"] == 0 for r in result["summary"]["runs"]))
        finally:
            temporary.cleanup()

    def test_malformed_log_readback_is_integrity_fail_closed(self) -> None:
        temporary, result = self._run_native_case(
            "MODEL 1\nREMARK INDEX MAP 1 1 2 2 3 3 4 4\nREMARK VINA RESULT: -9.000 0.000 0.000\n"
            "ATOM 1 C UNL 1 18.500 2.000 0.000 1.00 0.00 +0.000 A\nENDMDL\nEND\n",
            patch_dumps=True,
        )
        try:
            self.assertEqual(result["summary"]["status"], "integrity_or_infrastructure_fail_closed")
            self.assertTrue(result["summary"]["fail_closed"])
            self.assertTrue(all(r["status"] == "integrity_failed" for r in result["summary"]["runs"]))
        finally:
            temporary.cleanup()

    def test_archive_failure_is_nonzero_and_fail_closed(self) -> None:
        temporary, result = self._run_native_case(
            "MODEL 1\nREMARK INDEX MAP 1 1 2 2 3 3 4 4\nREMARK VINA RESULT: -9.000 0.000 0.000\n"
            "ATOM 1 C UNL 1 18.500 2.000 0.000 1.00 0.00 +0.000 A\nENDMDL\nEND\n"
        )
        try:
            work = Path(temporary.name) / "work"
            payload = {"stage": "native", "state": "AB", "chunk": "native_chunk1"}
            with mock.patch.object(STAGE, "WORK", work), mock.patch.object(STAGE.zipfile, "ZipFile", side_effect=OSError("archive disk failure")):
                with self.assertRaises(Exception):
                    STAGE.write_zip("native", payload, result, {"packages": {}})
            # main maps archive failures to WAVE28_ARCHIVE_FAIL and nonzero return.
            inputs = Path(temporary.name) / "inputs"
            with mock.patch.dict("os.environ", {"WAVE28_STAGE_VENV": "1"}), mock.patch.object(STAGE, "WORK", work), mock.patch.object(STAGE, "load_payload", return_value={"stage": "smoke"}), mock.patch.object(STAGE, "materialize", return_value=(inputs, {"stage": "smoke"})), mock.patch.object(STAGE, "install_requirements", return_value={}), mock.patch.object(STAGE, "run_smoke", return_value=result), mock.patch.object(STAGE, "write_zip", side_effect=RuntimeError("archive failure: boom")), mock.patch("builtins.print") as printed:
                self.assertEqual(STAGE.main([]), 1)
                self.assertTrue(any("WAVE28_ARCHIVE_FAIL" in str(call) for call in printed.call_args_list))
        finally:
            temporary.cleanup()


class RemediationRegressionTests(unittest.TestCase):
    def test_select_state_atoms_produces_distinct_four_states_from_raw_cif(self) -> None:
        raw_cif = REPO_ROOT / "analysis/bace-pair-readiness-run-2026-12-15/raw/structures/7D5B.cif"
        results = {state: STAGE.select_state_atoms(raw_cif, state) for state in VERIFY.STATES}
        for state, sel in results.items():
            self.assertEqual(sel["chain_rows"], 2921, state)
            self.assertEqual(sel["selected_rows"], 2804, state)
            self.assertEqual(sel["dropped_altloc_rows"], 117, state)
        # ILE134 differs between AA/AB (altloc A) and BA/BB (altloc B); THR245 differs between AA/BA (A) and AB/BB (B).
        def res_coords(state, resseq):
            return {a["name"]: (a["x"], a["y"], a["z"]) for a in results[state]["atoms"] if a["resseq"] == resseq}
        self.assertEqual(res_coords("AA", 134), res_coords("AB", 134))
        self.assertNotEqual(res_coords("AA", 134), res_coords("BA", 134))
        self.assertEqual(res_coords("BA", 134), res_coords("BB", 134))
        self.assertEqual(res_coords("AA", 245), res_coords("BA", 245))
        self.assertNotEqual(res_coords("AA", 245), res_coords("AB", 245))
        self.assertEqual(res_coords("AB", 245), res_coords("BB", 245))

    def test_per_state_native_contacts_totals_on_committed_dossier(self) -> None:
        metrics = json.loads((DOSSIER / "native_controls/native_metrics.json").read_text(encoding="utf-8"))
        expected_totals = {"AA": 186, "AB": 186, "BA": 179, "BB": 179}
        for run in metrics["runs"]:
            st = run["state"]
            for mode in run["modes"]:
                self.assertEqual(mode["native_contacts_total"], expected_totals[st], (st, run["seed"], mode["mode_index"]))

    def test_nontrivial_symmetry_automorphism_in_recompute_mode(self) -> None:
        ref = {
            "coords": [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (2.0, 1.0, 0.0), (2.0, -1.0, 0.0)],
            "atom_name_to_index": {"C1": 0, "S1": 1, "O1": 2, "O2": 3},
            "automorphisms": [(0, 1, 2, 3), (0, 1, 3, 2)],
            "heavy_atom_count": 4,
        }
        # Pose has O1 and O2 swapped relative to identity ordering.
        model = {
            "score": -8.0,
            "index_map": {1: 1, 2: 2, 3: 3, 4: 4},
            "atoms": [
                {"serial": 1, "name": "C1", "x": 0.0, "y": 0.0, "z": 0.0, "ad_type": "C"},
                {"serial": 2, "name": "S1", "x": 1.0, "y": 0.0, "z": 0.0, "ad_type": "S"},
                {"serial": 3, "name": "O1", "x": 2.0, "y": -1.0, "z": 0.0, "ad_type": "OA"},
                {"serial": 4, "name": "O2", "x": 2.0, "y": 1.0, "z": 0.0, "ad_type": "OA"},
            ],
        }
        rec_coords = {
            (48, "ASP", "OD1"): (2.0, 2.0, 0.0),
            (48, "ASP", "OD2"): (2.0, 2.5, 0.0),
            (241, "ASP", "OD1"): (0.0, 2.0, 0.0),
            (241, "ASP", "OD2"): (1.0, 2.0, 0.0),
        }
        required = [
            {"receptor": {"chain": "A", "resname": "ASP", "resseq": "48", "atom": "OD1", "altloc": ""}, "ligand_atom": "O1", "recovery_cutoff_angstrom": 4.0},
            {"receptor": {"chain": "A", "resname": "ASP", "resseq": "48", "atom": "OD2", "altloc": ""}, "ligand_atom": "O1", "recovery_cutoff_angstrom": 4.0},
            {"receptor": {"chain": "A", "resname": "ASP", "resseq": "241", "atom": "OD1", "altloc": ""}, "ligand_atom": "C1", "recovery_cutoff_angstrom": 4.0},
            {"receptor": {"chain": "A", "resname": "ASP", "resseq": "241", "atom": "OD2", "altloc": ""}, "ligand_atom": "S1", "recovery_cutoff_angstrom": 4.0},
            {"receptor": {"chain": "A", "resname": "ASP", "resseq": "48", "atom": "OD1", "altloc": ""}, "ligand_atom": "S1", "recovery_cutoff_angstrom": 4.0},
            {"receptor": {"chain": "A", "resname": "ASP", "resseq": "48", "atom": "OD2", "altloc": ""}, "ligand_atom": "S1", "recovery_cutoff_angstrom": 4.0},
        ]
        cr = {"required_catalytic_contacts": required, "native_contact_sets": {"A": required, "B": required}}
        out_sym = VERIFY.recompute_mode(ref, model, rec_coords, cr, 1, state="AA")
        self.assertEqual(out_sym["rmsd_heavy_symmetry_aware_angstrom"], 0.0)
        ref_id_only = dict(ref, automorphisms=[(0, 1, 2, 3)])
        out_id = VERIFY.recompute_mode(ref_id_only, model, rec_coords, cr, 1, state="AA")
        self.assertGreater(out_id["rmsd_heavy_symmetry_aware_angstrom"], 1.0)

    def test_smoke_hash_mismatch_fails_closed(self) -> None:
        with tempfile.TemporaryDirectory(prefix="wave28-smoke-mismatch-") as tmp:
            fx = VERIFY.build_synthetic_fixture(Path(tmp))
            smoke_summary = fx["dossier"] / "native_controls/smoke/smoke_summary.json"
            doc = json.loads(smoke_summary.read_text(encoding="utf-8"))
            doc["rebuilt_aa_pdbqt_sha256"] = "0" * 64
            doc["aa_rebuild_byte_identical"] = False
            smoke_summary.write_text(json.dumps(doc, indent=2, sort_keys=True) + "\n", encoding="utf-8")
            result = VERIFY.verify_dossier(fx["repo"], fx["dossier"], None, trusted=fx["trusted"])
            self.assertFalse(result["ok"])
            self.assertTrue(any("smoke AA" in e for e in result["errors"]), result["errors"])

    def test_preparation_error_with_missing_package_does_not_raise_unboundlocalerror(self) -> None:
        with tempfile.TemporaryDirectory(prefix="wave28-prep-exc-") as tmp:
            root = Path(tmp)
            inputs = root / "inputs"
            inputs.mkdir()
            work = root / "work"
            work.mkdir()
            real_import = __import__

            def fake_import(name, *args, **kwargs):
                if name == "mmcif":
                    raise ImportError("simulated missing mmcif")
                return real_import(name, *args, **kwargs)

            with (
                mock.patch.dict("os.environ", {"WAVE28_STAGE_VENV": "1"}),
                mock.patch.object(STAGE, "WORK", work),
                mock.patch.object(STAGE, "load_payload", return_value={"stage": "smoke", "state": "AA", "input_hashes": {}}),
                mock.patch.object(STAGE, "materialize", return_value=(inputs, {"stage": "smoke", "state": "AA", "input_hashes": {}})),
                mock.patch.object(STAGE, "install_requirements", return_value={}),
                mock.patch.object(STAGE, "run_smoke", side_effect=STAGE.PreparationError("prep boom")),
                mock.patch("builtins.__import__", side_effect=fake_import),
                mock.patch("builtins.print") as printed,
            ):
                rc = STAGE.main([])
                self.assertEqual(rc, 1)
                self.assertTrue(any("WAVE28_FAIL" in str(c) and "prep boom" in str(c) for c in printed.call_args_list))

    def test_finalize_missing_args_preserves_existing_out_dir(self) -> None:
        import argparse
        with tempfile.TemporaryDirectory(prefix="wave28-safe-fin-") as tmp:
            out = Path(tmp) / "existing"
            out.mkdir()
            sentinel = out / "sentinel.txt"
            sentinel.write_text("preserved", encoding="utf-8")
            ns = argparse.Namespace(
                smoke_zip=None, native_state=None, usage_receipts=None,
                active_assignments=None, pending_preflight=False, out=out,
            )
            with self.assertRaises(SystemExit):
                RUN.finalize(ns)
            self.assertTrue(sentinel.is_file())

    def test_offline_guard_restores_socket(self) -> None:
        import socket
        orig = socket.socket
        cm = VERIFY.enforce_offline()
        try:
            self.assertIsNot(socket.socket, orig)
        finally:
            cm.__exit__(None, None, None)
        self.assertIs(socket.socket, orig)

    def test_wave28_stage_cli_help_skips_venv_and_creates_nonexistent_venv_dir(self) -> None:
        import contextlib
        import io
        import os
        import subprocess

        # 1. Subprocess CLI --help must exit 0 without invoking venv setup.
        env = dict(os.environ)
        env.pop("WAVE28_STAGE_VENV", None)
        proc = subprocess.run(
            [sys.executable, "-B", str(ANALYSIS / "wave28_colab_stage.py"), "--help"],
            env=env,
            capture_output=True,
            text=True,
            check=False,
            timeout=30,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("usage:", proc.stdout.lower())

        # 2. Direct main() with argv=None must still parse sys.argv and handle --help before venv setup.
        buf = io.StringIO()
        with (
            mock.patch.object(sys, "argv", ["wave28_colab_stage.py", "--help"]),
            mock.patch.dict(os.environ, {}, clear=False),
            mock.patch.object(STAGE, "ensure_python312_venv", side_effect=AssertionError("must not setup venv on --help")),
            contextlib.redirect_stdout(buf),
        ):
            os.environ.pop("WAVE28_STAGE_VENV", None)
            with self.assertRaises(SystemExit) as cm:
                STAGE.main()
            self.assertEqual(cm.exception.code, 0)
        self.assertIn("usage:", buf.getvalue().lower())

        # 3. ensure_python312_venv() creates non-existent WAVE28_VENV_DIR before chmod 0700.
        with tempfile.TemporaryDirectory(prefix="wave28-venv-dir-") as tmp:
            missing_base = Path(tmp) / "nested" / "w28_venv"
            self.assertFalse(missing_base.exists())

            def fake_run(cmd, *_args, **_kwargs):
                if len(cmd) >= 4 and cmd[1:3] == ["-m", "venv"]:
                    py = Path(cmd[3]) / "bin" / "python"
                    py.parent.mkdir(parents=True, exist_ok=True)
                    py.write_text("", encoding="utf-8")
                return subprocess.CompletedProcess(cmd, 0, "", "")

            with mock.patch.dict(os.environ, {"WAVE28_VENV_DIR": str(missing_base)}), mock.patch.object(
                STAGE.subprocess, "run", side_effect=fake_run
            ):
                py = STAGE.ensure_python312_venv()
            self.assertTrue(missing_base.is_dir())
            self.assertEqual(missing_base.stat().st_mode & 0o777, 0o700)
            self.assertEqual(py, missing_base / "venv" / "bin" / "python")

    def test_privacy_and_unreachable_commit_scan_covers_receipt_and_run_manifest(self) -> None:
        cases = (
            ("receipt.json", "leaked_path", "/home/alice/secret", "privacy redaction violation in receipt.json"),
            ("receipt.json", "leaked_commit", "a" * 40, "unreachable intermediate commit reference in receipt.json"),
            ("run_manifest.json", "leaked_token", "ghp_" + "A" * 24, "privacy redaction violation in run_manifest.json"),
            ("run_manifest.json", "leaked_commit", "b" * 40, "unreachable intermediate commit reference in run_manifest.json"),
        )
        for filename, key, value, expected_err in cases:
            with self.subTest(filename=filename, key=key):
                with tempfile.TemporaryDirectory(prefix="wave28-meta-scan-") as tmp:
                    fx = VERIFY.build_synthetic_fixture(Path(tmp))
                    target = fx["dossier"] / filename
                    doc = json.loads(target.read_text(encoding="utf-8"))
                    doc[key] = value
                    target.write_text(json.dumps(doc, indent=2, sort_keys=True) + "\n", encoding="utf-8")
                    receipt_sha = VERIFY.sha256_file(fx["dossier"] / "receipt.json")
                    result = VERIFY.verify_dossier(fx["repo"], fx["dossier"], receipt_sha, trusted=fx["trusted"])
                    self.assertFalse(result["ok"])
                    self.assertTrue(any(expected_err in err for err in result["errors"]), result["errors"])


if __name__ == "__main__":
    unittest.main()
