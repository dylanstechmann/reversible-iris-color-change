#!/usr/bin/env python3
"""Focused Wave29 audit tests; no network or external compute."""
from __future__ import annotations

import contextlib
import hashlib
import importlib.util
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
ANALYSIS = REPO_ROOT / "analysis"
DOSSIER = ANALYSIS / "bace-wave29-native-recognition-audit-run-2026-12-25"
TRUSTED_RECEIPT = "67bcb7d07908ddc6adaf79876e3828cf45b5eb2b1b8731e02b51c1c53c369818"


def load_module(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, ANALYSIS / filename)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


RUN = load_module("wave29_run", "run_bace_wave29_native_recognition_audit.py")
VERIFY = load_module("wave29_verify", "verify_bace_wave29_native_recognition_audit.py")


def _relocate_repo(dest: Path) -> None:
    policy = RUN.strict_json_load(REPO_ROOT / RUN.POLICY_REL)
    (dest / "analysis").mkdir(parents=True)
    for rel in (RUN.POLICY_REL, RUN.GENERATOR_REL, RUN.VERIFIER_REL, "analysis/wave29_core.py", "analysis/wave_common.py"):
        shutil.copy2(REPO_ROOT / rel, dest / rel)
    for item in policy["inputs"]:
        src, dst = REPO_ROOT / item["path"], dest / item["path"]
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)
    shutil.copytree(DOSSIER, dest / VERIFY.DEFAULT_DOSSIER_REL)


def _rewrite_linked_file(path: Path, text: str) -> None:
    path.unlink()
    path.write_text(text, encoding="ascii")


@contextlib.contextmanager
def _trusted_policy_override(policy_sha: str):
    old_sha = VERIFY.TRUSTED_POLICY_SHA256
    try:
        VERIFY.TRUSTED_POLICY_SHA256 = policy_sha
        VERIFY.get_expected.cache_clear()
        yield
    finally:
        VERIFY.TRUSTED_POLICY_SHA256 = old_sha
        VERIFY.get_expected.cache_clear()


def _sync_policy_hashes_and_reseal(repo: Path, *, changed_inputs: tuple[str, ...] = ()) -> str:
    dossier = repo / VERIFY.DEFAULT_DOSSIER_REL
    policy_path = repo / VERIFY.POLICY_REL
    policy = RUN.strict_json_load(policy_path)
    for rel in changed_inputs:
        path = repo / rel
        data = path.read_bytes()
        record = next(item for item in policy["inputs"] if item["path"] == rel)
        record["sha256"] = VERIFY.sha256_bytes(data)
        record["bytes"] = len(data)
    VERIFY.write_json_canonical(policy_path, policy)
    policy_bytes = policy_path.read_bytes()
    policy_sha = VERIFY.sha256_bytes(policy_bytes)
    audit_path, manifest_path = dossier / "audit.json", dossier / "input_manifest.json"
    verification_path = dossier / "verification.json"
    audit = VERIFY.strict_json_load(audit_path)
    audit["policy"]["sha256"] = policy_sha
    VERIFY.write_json_canonical(audit_path, audit)
    manifest = VERIFY.strict_json_load(manifest_path)
    manifest["policy"]["sha256"] = policy_sha
    manifest["policy"]["bytes"] = len(policy_bytes)
    for record, item in zip(manifest["inputs"], policy["inputs"]):
        assert record["path"] == item["path"]
        data = (repo / item["path"]).read_bytes()
        record["sha256"] = VERIFY.sha256_bytes(data)
        record["bytes"] = len(data)
    VERIFY.write_json_canonical(manifest_path, manifest)
    verification = VERIFY.strict_json_load(verification_path)
    verification["policy"]["sha256"] = policy_sha
    VERIFY.write_json_canonical(verification_path, verification)
    old_trusted = VERIFY.TRUSTED_POLICY_SHA256
    try:
        VERIFY.TRUSTED_POLICY_SHA256 = policy_sha
        VERIFY.write_json_canonical(dossier / "output_manifest.json", VERIFY.build_output_manifest(dossier, policy))
        receipt = VERIFY.build_receipt(repo, dossier, policy)
        VERIFY.write_json_canonical(dossier / "receipt.json", receipt)
    finally:
        VERIFY.TRUSTED_POLICY_SHA256 = old_trusted
    return VERIFY.sha256_file(dossier / "receipt.json")


def _mutate_pdb_coordinate(text: str, resseq: int, resname: str, atom: str, xyz: tuple[float, float, float]) -> str:
    lines = text.splitlines(keepends=True)
    for index, line in enumerate(lines):
        if (
            line.startswith(("ATOM  ", "HETATM")) and int(line[22:26]) == resseq
            and line[17:20].strip() == resname and line[12:16].strip() == atom
        ):
            lines[index] = line[:30] + f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}" + line[54:]
            return "".join(lines)
    raise AssertionError(f"PDB atom not found: {resname}:{resseq}:{atom}")


def _rename_pdb_atom(text: str, resseq: int, resname: str, atom: str, new_atom: str) -> str:
    lines = text.splitlines(keepends=True)
    for index, line in enumerate(lines):
        if (
            line.startswith(("ATOM  ", "HETATM")) and int(line[22:26]) == resseq
            and line[17:20].strip() == resname and line[12:16].strip() == atom
        ):
            lines[index] = line[:12] + f"{new_atom:>4s}" + line[16:]
            return "".join(lines)
    raise AssertionError(f"PDB atom not found: {resname}:{resseq}:{atom}")


def _delete_pdb_atom(text: str, resseq: int, resname: str, atom: str) -> str:
    lines = text.splitlines(keepends=True)
    kept = [
        line for line in lines
        if not (
            line.startswith(("ATOM  ", "HETATM")) and int(line[22:26]) == resseq
            and line[17:20].strip() == resname and line[12:16].strip() == atom
        )
    ]
    if len(kept) == len(lines):
        raise AssertionError(f"PDB atom not found: {resname}:{resseq}:{atom}")
    return "".join(kept)


def _insert_before(text: str, marker: str, new_line: str) -> str:
    lines = text.splitlines(keepends=True)
    for index, line in enumerate(lines):
        if line.startswith(marker):
            lines.insert(index, new_line)
            return "".join(lines)
    raise AssertionError(f"marker not found: {marker}")


class Wave29CommittedDossierTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.receipt_sha = hashlib.sha256((DOSSIER / "receipt.json").read_bytes()).hexdigest()
        cls.audit = json.loads((DOSSIER / "audit.json").read_text(encoding="utf-8"))
        cls.diagnostics = json.loads((DOSSIER / "mode_water_diagnostics.json").read_text(encoding="utf-8"))
        cls.verification = VERIFY.verify_dossier(REPO_ROOT, DOSSIER, cls.receipt_sha)

    def test_policy_and_independent_verifier_contract(self) -> None:
        self.assertEqual(RUN.sha256_file(REPO_ROOT / RUN.POLICY_REL), VERIFY.TRUSTED_POLICY_SHA256)
        policy = json.loads((REPO_ROOT / RUN.POLICY_REL).read_text(encoding="utf-8"))
        self.assertEqual(policy["wave"], 29)
        self.assertEqual(policy["branch"], "wave29-native-recognition-audit-2026-12-25")
        self.assertEqual(policy["base_commit"], "1402bfd5a255f586adbc3771c4ab46b16b7b4cf5")
        self.assertEqual(len(policy["inputs"]), 88)
        self.assertIn(VERIFY.NOTEBOOK_PIN_REL, {item["path"] for item in policy["inputs"]})
        import ast
        source = (ANALYSIS / "verify_bace_wave29_native_recognition_audit.py").read_text(encoding="utf-8")
        tree = ast.parse(source)
        imported = []
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                imported.extend(alias.name for alias in node.names)
            elif isinstance(node, ast.ImportFrom) and node.module:
                imported.append(node.module)
        self.assertNotIn("importlib", imported)
        self.assertFalse(any("run_bace_wave29" in name or "verify_bace_wave29" in name for name in imported))

    def test_receipt_pin_and_committed_verification(self) -> None:
        self.assertEqual(self.receipt_sha, TRUSTED_RECEIPT)
        self.assertEqual(self.verification["ok"], True, msg=self.verification.get("errors"))
        self.assertEqual(self.verification["status"], "verified")
        bad = VERIFY.verify_dossier(REPO_ROOT, DOSSIER, "0" * 64)
        self.assertFalse(bad["ok"])
        self.assertIn("RECEIPT_HASH", bad["error_codes"])

    def test_dossier_file_set_and_manifests(self) -> None:
        names = sorted(p.name for p in DOSSIER.iterdir())
        self.assertEqual(names, sorted(VERIFY.REQUIRED_DOSSIER_FILES))
        policy = json.loads((REPO_ROOT / RUN.POLICY_REL).read_text(encoding="utf-8"))
        manifest = json.loads((DOSSIER / "output_manifest.json").read_text(encoding="utf-8"))
        self.assertEqual(manifest, VERIFY.build_output_manifest(DOSSIER, policy))
        self.assertEqual(manifest["file_count"], 7)
        self.assertNotIn("receipt.json", [item["path"] for item in manifest["files"]])
        self.assertNotIn("output_manifest.json", [item["path"] for item in manifest["files"]])
        receipt = json.loads((DOSSIER / "receipt.json").read_text(encoding="utf-8"))
        self.assertEqual(receipt, VERIFY.build_receipt(REPO_ROOT, DOSSIER, policy))
        self.assertEqual(receipt["output_count"], 8)
        self.assertTrue(receipt["external_receipt_sha256_pin_required"])
        for path in DOSSIER.iterdir():
            self.assertFalse(path.name.endswith(VERIFY.FORBIDDEN_EXTENSIONS))

    def test_required_flags_appear_in_every_json_output(self) -> None:
        policy = json.loads((REPO_ROOT / RUN.POLICY_REL).read_text(encoding="utf-8"))
        expected = {
            "native_gate_cleared": False, "candidate_promotion_allowed": False, "candidate_runs": 0,
            "network_access": False, "colab_allowed": False, "docking_executed": False,
            "new_coordinates_generated": False, "new_structures_written": False,
            "protonated_structures_generated": False, "water_structures_generated": False,
        }
        self.assertEqual(policy["flags"], expected)
        for name in ("audit.json", "mode_water_diagnostics.json", "input_manifest.json", "verification.json", "mutation_catalog.json", "output_manifest.json", "receipt.json"):
            doc = json.loads((DOSSIER / name).read_text(encoding="utf-8"))
            self.assertEqual(doc["flags"], expected, msg=name)
        no_actions = json.loads((DOSSIER / "no_actions.json").read_text(encoding="utf-8"))
        self.assertEqual(no_actions["flags"], expected)
        self.assertFalse(no_actions["network_access"])
        self.assertFalse(no_actions["pdb2pqr_executed"])
        self.assertFalse(no_actions["rdkit_structure_generation_performed"])

    def test_native_ligand_and_water_recognition(self) -> None:
        ligands = self.audit["native_recognition"]["ligand_identity"]
        for target in ("7D2V", "7D5B"):
            item = ligands[target]
            self.assertEqual(item["reference_sdf"]["heavy_atom_count"], 28)
            self.assertEqual(item["explicit_h_sdf"], {"path": item["explicit_h_sdf"]["path"], "total_atom_count": 45, "heavy_reference_atom_count": 28, "hydrogen_count": 17})
            self.assertEqual(item["native_ligand_pdbqt"]["atom_count"], 31)
            self.assertEqual(item["net_charge"], 0.0)
            self.assertEqual(item["heavy_atom_identity_max_abs_delta_angstrom"], 0.0)
            self.assertTrue(item["explicit_h_heavy_prefix_matches_reference_atom_order"])
            self.assertTrue(all(value <= 28 for value in item["pdbqt_serial_to_heavy_reference_sdf_index"].values()))
            self.assertEqual(len(item["pdbqt_serial_to_heavy_reference_sdf_index"]), 28)
            self.assertEqual(len(item["pdbqt_serial_to_explicit_h_sdf_index"]), 31)
            self.assertEqual((item["N8"]["heavy_reference_sdf_index"], item["N8"]["explicit_h_sdf_index"], item["N8"]["pdbqt_serial"], item["N8"]["pdbqt_type"], item["N8"]["charge"]), (8, 8, 10, "NA", -0.24))
            self.assertEqual((item["N9"]["heavy_reference_sdf_index"], item["N9"]["explicit_h_sdf_index"], item["N9"]["pdbqt_serial"], item["N9"]["pdbqt_type"], item["N9"]["charge"]), (9, 9, 16, "N", -0.369))
            self.assertEqual(item["N9"]["pdbqt_hydrogen_serials"], [19, 20])
            self.assertEqual(item["N9"]["pdbqt_hydrogen_types"], ["HD", "HD"])
            self.assertEqual(item["third_polar_hydrogen"], {
                "pdbqt_serial": 24, "pdbqt_type": "HD", "charge": 0.17, "explicit_h_sdf_index": 42,
                "explicit_h_parent_sdf_index": 19, "parent_heavy_reference_sdf_index": 19,
            })
        waters = self.audit["native_recognition"]["water_recognition"]
        self.assertEqual(waters["7D2V"]["selected_water_count"], 9)
        self.assertEqual(waters["7D5B"]["selected_water_count"], 12)
        self.assertEqual((waters["7D5B"]["chain_a_water_oxygen_rows"], waters["7D5B"]["full_occupancy_count"], waters["7D5B"]["partial_occupancy_excluded_count"], waters["7D5B"]["chain_d_water_oxygen_rows_excluded"]), (355, 342, 13, 180))
        self.assertEqual([x["water_id"] for x in waters["7D2V"]["selected_waters"]][:2], ["A:HOH:601:O:blank", "A:HOH:616:O:blank"])
        self.assertTrue(all(x["occupancy"] == 1.0 for x in waters["7D5B"]["selected_waters"]))

    def test_mode_counts_alias_and_no_forbidden_filtering_fields(self) -> None:
        modes = self.audit["native_recognition"]["mode_water_diagnostics"]
        self.assertEqual(modes["total_unique_modes"], 1540)
        self.assertEqual(modes["target_counts"], {"7D2V": 310, "7D5B": 1230})
        self.assertEqual(modes["target_state_counts"]["7D5B"], {"AA": 311, "AB": 309, "BA": 304, "BB": 306})
        self.assertEqual(modes["run_count"], 20)
        self.assertEqual(modes["wave27_bace2_aa_alias"]["runs"], 4)
        self.assertEqual(modes["wave27_bace2_aa_alias"]["modes"], 311)
        self.assertFalse(modes["wave27_bace2_aa_alias"]["duplicated"])
        self.assertEqual(len(self.diagnostics["modes"]), 1540)
        self.assertEqual(self.diagnostics["modes"][0]["target"], "7D2V")
        self.assertEqual(self.diagnostics["modes"][0]["state"], "AA")
        self.assertEqual(self.diagnostics["modes"][0]["mode_index"], 1)
        self.assertEqual(len(self.diagnostics["modes"][0]["per_water_minima"]), 9)
        for key in ("thresholds_emitted", "clash_labels_emitted", "pass_fail_emitted", "filtering_performed", "ranking_performed"):
            self.assertFalse(self.diagnostics[key])
        self.assertTrue(self.diagnostics["distance_contacts_are_not_hbond_validation"])
        forbidden = ("threshold", "clash", "pass_fail", "rank", "filter")
        for mode in self.diagnostics["modes"]:
            self.assertFalse(any(token in key.lower() for key in mode for token in forbidden))

    def test_catalytic_contacts_and_attribution(self) -> None:
        contacts = self.audit["native_recognition"]["receptor_contact_distances"]
        self.assertEqual(contacts["required_pair_count"], 6)
        self.assertEqual(contacts["unique_required_receptor_count"], 4)
        self.assertFalse(contacts["contact_gate_relaxed"])
        self.assertTrue(contacts["distance_contacts_are_not_hbond_validation"])
        self.assertEqual(contacts["required_wording"], "Distance contacts are not H-bond validation.")
        for state in ("AA", "AB", "BA", "BB"):
            item = contacts["states"][state]
            self.assertEqual(len(item["catalytic_contact_distances"]), 6)
            self.assertEqual(len(item["contact_atoms"]), 4)
            for atom in item["contact_atoms"]:
                self.assertEqual(atom["pdbqt_ad_type"], "OA")
                self.assertEqual(atom["attached_hydrogen_count"], 0)
                self.assertEqual(atom["pdbqt_occupancy"], "1.00")
                self.assertEqual(atom["preparation_origin"], "deposited_selected_retained")
                self.assertEqual(atom["selected_to_hydrogenated_delta_angstrom"], 0.0)
                self.assertEqual(atom["hydrogenated_to_pdbqt_delta_angstrom"], 0.0)
        prep = self.audit["preparation_attribution"]
        self.assertTrue(prep["all_four_states_prediction_matched"])
        self.assertFalse(prep["bace1_per_atom_repair_claim"])
        self.assertTrue(prep["attribution_only_not_gate"])
        self.assertFalse(prep["attribution_distances_are_gate"])
        aa = prep["states"]["AA"]
        self.assertEqual(aa["counts"]["retained_heavy"], 2798)
        self.assertEqual(aa["counts"]["moved_retained_heavy_gt_0.001A"], 6)
        self.assertEqual(aa["counts"]["rebuilt_missing_heavy_excluding_oxt"], 55)
        self.assertEqual(aa["counts"]["added_oxt_identity"], "PRO:397:OXT")
        self.assertEqual(aa["counts"]["added_hydrogen"], 2784)
        self.assertEqual(aa["counts"]["receptor_pdbqt_atom_count"], 3453)
        raw = aa["raw_derivation"]
        self.assertEqual(
            (raw["selected_heavy"], raw["hydrogenated_heavy"], raw["hydrogenated_hydrogen"], raw["pdbqt_atom"], raw["pdbqt_heavy"], raw["pdbqt_polar_hydrogen"], raw["retained_heavy"], raw["moved_heavy_gt_0.001A"], raw["added_heavy"], raw["rebuilt_heavy_excluding_oxt"], raw["added_oxt"]),
            (2804, 2860, 2784, 3453, 2860, 593, 2798, 6, 56, 55, 1),
        )
        for key in ("selected_keys_all_present_in_hydrogenated", "pdbqt_heavy_identity_set_matches_hydrogenated", "moved_identity_set_matches_ledger", "rebuilt_identity_set_matches_ledger", "oxt_identity_matches_ledger", "ledger_counts_match_raw_derivation"):
            self.assertTrue(raw[key], msg=key)
        for state in ("AB", "BA", "BB"):
            self.assertTrue(prep["states"][state]["raw_derivation"]["ledger_counts_match_raw_derivation"])
        self.assertEqual(aa["rebuilt_within_8A"], ["LEU:126:CD1", "LEU:126:CD2"])
        self.assertEqual(aa["rebuilt_within_4.5A"], ["LEU:126:CD1"])
        rebuilt = {item["atom"]: item["distance_angstrom"] for item in aa["rebuilt_attribution"]}
        self.assertEqual(rebuilt["LEU:126:CD1"], 4.2707)
        self.assertEqual(rebuilt["LEU:126:CD2"], 6.0145)
        self.assertEqual(aa["closest_moved"]["atom"], "HIS:61:CE1")
        self.assertEqual(aa["closest_moved"]["distance_angstrom"], 11.199)
        self.assertEqual(aa["oxt"]["distance_angstrom"], 23.7177)
        for state in ("AB", "BA", "BB"):
            other = prep["states"][state]
            self.assertEqual(other["rebuilt_attribution"], aa["rebuilt_attribution"])
            self.assertEqual(other["moved_attribution"], aa["moved_attribution"])
            self.assertEqual(other["oxt"], aa["oxt"])

    def test_gaps_blockers_and_report(self) -> None:
        gaps = self.audit["gap_noninterference"]
        self.assertEqual((gaps["gap_count"], gaps["residue_count"], gaps["heavy_atom_count"], gaps["attached_hydrogen_count"], gaps["atom_anchor_bound_count"], gaps["certified_gap_count"]), (3, 16, 104, 97, 208, 0))
        self.assertTrue(gaps["all_three_gaps_remain_UNKNOWN"])
        self.assertEqual([g["range"] for g in gaps["gaps"]], ["A176-182", "A286-287", "A323-329"])
        self.assertTrue(all(g["classification"] == "UNKNOWN" for g in gaps["gaps"]))
        blockers = self.audit["blockers"]
        self.assertEqual((blockers["status"], blockers["blocker_count"], blockers["unresolved_blocker_count"], blockers["acceptance_passed"]), ("PREPARATION_BLOCKED", 19, 19, False))
        self.assertTrue(blockers["all_19_blockers_unresolved"])
        self.assertTrue(blockers["bace1_a157_168_included_in_19"])
        self.assertEqual(sum(1 for item in blockers["blockers"] if item["target"] == "BACE1"), 4)
        bace1_gap = next(item for item in blockers["blockers"] if item.get("pdb_id") == "7D2V" and item.get("range") == "A157-168")
        self.assertEqual((bace1_gap["code"], bace1_gap["target"], bace1_gap["chain"]), ("INTERNAL_CHAIN_GAP_NO_CONSERVATIVE_ENVELOPE", "BACE1", "A"))
        self.assertFalse(blockers["diagnostic_repair_included_as_independent_blocker"])
        report = (DOSSIER / "report.md").read_text(encoding="ascii")
        self.assertIn("Distance contacts are not H-bond validation.", report)
        self.assertIn("45 total atoms; 17 hydrogens (28 heavy + 17 H)", report)
        self.assertIn("BACE1 7D2V chain-A range `A157-168`", report)
        self.assertNotIn("Distance contacts validate hydrogen bonds", report)
        self.assertNotIn("protonation caused", report.lower())
        self.assertNotIn("/workspace", report)

    def test_no_coordinate_arrays_and_end_to_end_no_actions(self) -> None:
        for name in DOSSIER.glob("*.json"):
            doc = json.loads(name.read_text(encoding="utf-8"))
            errors: list[str] = []
            VERIFY.privacy_scan(doc, errors, name.name)
            self.assertFalse(any(error.startswith("COORDINATES") for error in errors), msg=name.name)
            self.assertFalse(any(error.startswith("PRIVACY_PATH") for error in errors), msg=name.name)
        no_actions = json.loads((DOSSIER / "no_actions.json").read_text(encoding="utf-8"))
        self.assertFalse(no_actions["network_access"])
        self.assertEqual(no_actions["candidate_runs"], 0)
        self.assertFalse(no_actions["new_coordinates_generated"])
        self.assertFalse(no_actions["new_structures_written"])
        self.assertFalse(no_actions["protonated_structures_generated"])
        self.assertFalse(no_actions["water_structures_generated"])
        self.assertEqual(no_actions["required_wording"], "Distance contacts are not H-bond validation.")


class Wave29DeterminismAndMutationTests(unittest.TestCase):
    def test_deterministic_generation_matches_committed_bytes(self) -> None:
        policy = RUN.strict_json_load(REPO_ROOT / RUN.POLICY_REL)
        with tempfile.TemporaryDirectory(prefix="wave29-regen-") as temporary:
            out = Path(temporary) / "dossier"
            result = RUN.generate(REPO_ROOT, policy, out)
            self.assertTrue(result["ok"])
            self.assertEqual(result["mode_count"], 1540)
            self.assertEqual(sorted(p.name for p in out.iterdir()), sorted(VERIFY.REQUIRED_DOSSIER_FILES))
            for path in DOSSIER.iterdir():
                self.assertEqual((out / path.name).read_bytes(), path.read_bytes(), msg=path.name)

    def test_mutation_catalog_matches_verifier_and_exceeds_minimum(self) -> None:
        catalog = json.loads((DOSSIER / "mutation_catalog.json").read_text(encoding="utf-8"))
        expected = VERIFY.mutation_catalog()
        expected["flags"] = json.loads((REPO_ROOT / RUN.POLICY_REL).read_text(encoding="utf-8"))["flags"]
        self.assertEqual(catalog, expected)
        self.assertTrue(catalog["catalog_only"])
        self.assertFalse(catalog["contains_execution_results"])
        self.assertEqual(catalog["case_count"], 54)
        self.assertGreaterEqual(catalog["case_count"], 36)
        self.assertEqual(len(catalog["cases"]), catalog["case_count"])
        self.assertEqual([item["id"] for item in catalog["cases"]], [case[0] for case in VERIFY.MUTATION_CASES])
        self.assertTrue(all(item["expected_rejection_code"] for item in catalog["cases"]))

    def test_real_relocated_archive_verifies_offline(self) -> None:
        with tempfile.TemporaryDirectory(prefix="wave29-relocation-") as temporary:
            relocated = Path(temporary) / "relocated"
            _relocate_repo(relocated)
            policy = RUN.strict_json_load(relocated / VERIFY.POLICY_REL)
            self.assertEqual(len(policy["inputs"]), 88)
            self.assertTrue(all((relocated / item["path"]).is_file() for item in policy["inputs"]))
            proc = subprocess.run(
                [
                    sys.executable, "-B", str(relocated / VERIFY.VERIFIER_REL), "--repo-root", str(relocated),
                    "--dossier", str(relocated / VERIFY.DEFAULT_DOSSIER_REL), "--offline",
                    "--receipt-sha256", TRUSTED_RECEIPT, "--json",
                ],
                cwd=relocated, capture_output=True, text=True, timeout=180, check=False,
            )
            self.assertEqual(proc.returncode, 0, msg=proc.stderr + proc.stdout)
            payload = json.loads(proc.stdout)
            self.assertTrue(payload["ok"], msg=payload.get("errors"))
            self.assertEqual(payload["status"], "verified")
            self.assertEqual(payload["wave"], 29)
            self.assertEqual(payload["receipt_sha256"], TRUSTED_RECEIPT)

    def test_privacy_scan_rejects_session_assignment_and_credential_shapes(self) -> None:
        for doc in (
            {"session_id": "session_ABC123"},
            {"assignment_id": "assignment_XYZ987"},
            {"note": "assignment_XYZ987"},
            {"credential": "api_key=sk-test-1234567890abcdef"},
            {"note": "Bearer abcdefghijklmnop"},
            {"note": "HOME=/workspace"},
        ):
            errors: list[str] = []
            VERIFY.privacy_scan(doc, errors)
            self.assertIn("PRIVACY_PATH", {error.split(":", 1)[0] for error in errors}, msg=doc)

    def _assert_raw_mutation_rejected(self, mutate) -> dict:
        with tempfile.TemporaryDirectory(prefix="wave29-raw-mutation-") as temporary:
            repo = Path(temporary) / "relocated"
            _relocate_repo(repo)
            changed_inputs = tuple(mutate(repo))
            receipt_sha = _sync_policy_hashes_and_reseal(repo, changed_inputs=changed_inputs)
            policy_sha = VERIFY.sha256_file(repo / VERIFY.POLICY_REL)
            self.assertNotEqual(policy_sha, VERIFY.TRUSTED_POLICY_SHA256)
            with _trusted_policy_override(policy_sha):
                result = VERIFY.verify_dossier(repo, repo / VERIFY.DEFAULT_DOSSIER_REL, receipt_sha)
            self.assertFalse(result["ok"])
            self.assertIn("RECOMPUTE", result["error_codes"], msg=result)
            return result

    def test_raw_preparation_rejects_gln169_ne2_moved_to_point_001_angstrom(self) -> None:
        base = "analysis/bace-wave28-four-state-control-run-2026-12-25/native_controls/AB/"
        pdb_rel, rebuilt_rel = base + "7D5B_AB_hydrogenated.pdb", base + "7D5B_AB_rebuilt_atoms_ledger.json"
        origin_rel, selected_rel = base + "7D5B_AB_atom_origin_ledger.json", base + "7D5B_AB_selected_input.pdb"

        def mutate(repo: Path) -> tuple[str, ...]:
            selected = VERIFY.parse_pdb_atoms(repo / selected_rel)
            atom = next(item for item in selected if item["key"] == ("A", 169, "GLN", "NE2"))
            xyz = (round(atom["x"] + 0.001, 3), atom["y"], atom["z"])
            pdb_path = repo / pdb_rel
            _rewrite_linked_file(pdb_path, _mutate_pdb_coordinate(pdb_path.read_text(encoding="ascii"), 169, "GLN", "NE2", xyz))
            rebuilt_path, rebuilt = repo / rebuilt_rel, VERIFY.strict_json_load(repo / rebuilt_rel)
            moved = next(item for item in rebuilt["pdb2pqr_moved_retained_heavy_atoms"] if (item["resname"], item["resseq"], item["atom"]) == ("GLN", 169, "NE2"))
            moved["pdb2pqr_xyz"], moved["displacement_angstrom"] = list(xyz), 0.001
            VERIFY.write_json_canonical(rebuilt_path, rebuilt)
            origin_path, origin = repo / origin_rel, VERIFY.strict_json_load(repo / origin_rel)
            origin_atom = next(item for item in origin["atoms"] if (item["resname"], item["resseq"], item["atom"]) == ("GLN", 169, "NE2"))
            origin_atom["displacement_angstrom"] = 0.001
            VERIFY.write_json_canonical(origin_path, origin)
            return pdb_rel, rebuilt_rel, origin_rel

        self._assert_raw_mutation_rejected(mutate)

    def test_raw_preparation_rejects_hidden_rebuilt_atom(self) -> None:
        base = "analysis/bace-wave28-four-state-control-run-2026-12-25/native_controls/AB/"
        pdb_rel, pdbqt_rel = base + "7D5B_AB_hydrogenated.pdb", base + "7D5B_AB.pdbqt"
        pdb_line = f"ATOM  {5645:5d}  CA  GLY A 999    {40.0:8.3f}{0.0:8.3f}{0.0:8.3f}  1.00  0.00           C  \n"
        pdbqt_line = f"ATOM  {3454:5d}  CA  GLY A 999    {40.0:8.3f}{0.0:8.3f}{0.0:8.3f}  1.00  0.00    +0.000 C \n"

        def mutate(repo: Path) -> tuple[str, ...]:
            pdb_path = repo / pdb_rel
            _rewrite_linked_file(pdb_path, _insert_before(pdb_path.read_text(encoding="ascii"), "TER", pdb_line))
            pdbqt_path = repo / pdbqt_rel
            _rewrite_linked_file(pdbqt_path, pdbqt_path.read_text(encoding="ascii") + pdbqt_line)
            return pdb_rel, pdbqt_rel

        self._assert_raw_mutation_rejected(mutate)

    def test_raw_preparation_rejects_oxt_reclassification(self) -> None:
        base = "analysis/bace-wave28-four-state-control-run-2026-12-25/native_controls/AB/"
        pdb_rel, pdbqt_rel = base + "7D5B_AB_hydrogenated.pdb", base + "7D5B_AB.pdbqt"

        def mutate(repo: Path) -> tuple[str, ...]:
            pdb_path = repo / pdb_rel
            _rewrite_linked_file(pdb_path, _rename_pdb_atom(pdb_path.read_text(encoding="ascii"), 397, "PRO", "OXT", "OXT2"))
            pdbqt_path = repo / pdbqt_rel
            _rewrite_linked_file(pdbqt_path, _rename_pdb_atom(pdbqt_path.read_text(encoding="ascii"), 397, "PRO", "OXT", "OXT2"))
            return pdb_rel, pdbqt_rel

        self._assert_raw_mutation_rejected(mutate)

    def test_raw_preparation_rejects_retained_atom_deletion(self) -> None:
        base = "analysis/bace-wave28-four-state-control-run-2026-12-25/native_controls/AB/"
        pdb_rel, pdbqt_rel = base + "7D5B_AB_hydrogenated.pdb", base + "7D5B_AB.pdbqt"

        def mutate(repo: Path) -> tuple[str, ...]:
            pdb_path = repo / pdb_rel
            _rewrite_linked_file(pdb_path, _delete_pdb_atom(pdb_path.read_text(encoding="ascii"), 13, "ALA", "N"))
            pdbqt_path = repo / pdbqt_rel
            _rewrite_linked_file(pdbqt_path, _delete_pdb_atom(pdbqt_path.read_text(encoding="ascii"), 13, "ALA", "N"))
            return pdb_rel, pdbqt_rel

        self._assert_raw_mutation_rejected(mutate)

    def test_gap_and_blocker_policy_hypotheses_reject_consistently_resealed_tamper(self) -> None:
        with tempfile.TemporaryDirectory(prefix="wave29-gap-blocker-tamper-") as temporary:
            copy_dir = Path(temporary) / "dossier"
            shutil.copytree(DOSSIER, copy_dir)
            audit_path = copy_dir / "audit.json"
            audit = json.loads(audit_path.read_text(encoding="utf-8"))
            audit["gap_noninterference"]["heavy_atom_count"] = 105
            audit["gap_noninterference"]["gaps"][0]["classification"] = "CERTIFIED"
            audit["blockers"]["status"] = "RESOLVED"
            audit["blockers"]["blockers"][0]["code"] = "SUBSTITUTED_BLOCKER"
            VERIFY.write_json_canonical(audit_path, audit)
            new_sha = VERIFY.reseal_dossier(REPO_ROOT, copy_dir)
            result = VERIFY.verify_dossier(REPO_ROOT, copy_dir, new_sha)
            self.assertFalse(result["ok"])
            self.assertIn("GAP", result["error_codes"])
            self.assertIn("BLOCKER", result["error_codes"])

        gap_rel = "analysis/bace2-raw-state-audit-run-2026-12-19/gap_noninterference.json"
        blocker_rel = "analysis/bace-receptor-state-policy-run-2026-12-16/blockers.json"

        def mutate_raw_gap(repo: Path) -> tuple[str, ...]:
            gap_path = repo / gap_rel
            doc = VERIFY.strict_json_load(gap_path)
            first_key = sorted(doc["gap_outcomes"])[0]
            doc["gap_outcomes"][first_key]["classification"] = "CERTIFIED"
            doc["certified_gap_count"] = 1
            doc["all_three_gaps_remain_UNKNOWN"] = False
            VERIFY.write_json_canonical(gap_path, doc)
            return (gap_rel,)

        def mutate_raw_blocker(repo: Path) -> tuple[str, ...]:
            blocker_path = repo / blocker_rel
            doc = VERIFY.strict_json_load(blocker_path)
            doc["status"] = "RESOLVED"
            doc["blockers"][0]["code"] = "SUBSTITUTED_BLOCKER"
            VERIFY.write_json_canonical(blocker_path, doc)
            return (blocker_rel,)

        gap_res = self._assert_raw_mutation_rejected(mutate_raw_gap)
        self.assertTrue(any("gap audit differs" in err for err in gap_res["errors"]), msg=gap_res)
        blocker_res = self._assert_raw_mutation_rejected(mutate_raw_blocker)
        self.assertTrue(any("blocker audit differs" in err for err in blocker_res["errors"]), msg=blocker_res)

    def test_negative_001_angstrom_boundary_matches_wave28_epsilon(self) -> None:
        base = REPO_ROOT / "analysis/bace-wave28-four-state-control-run-2026-12-25/native_controls/AB"
        selected = VERIFY.parse_pdb_atoms(base / "7D5B_AB_selected_input.pdb")
        hyd = VERIFY.parse_pdb_atoms(base / "7D5B_AB_hydrogenated.pdb")
        pdbqt = VERIFY.parse_pdbqt_receptor(base / "7D5B_AB.pdbqt")
        # Pick an atom where IEEE-754 abs(x - round(x - 0.001, 3)) > 0.001
        target_atom = None
        for atom in selected:
            shifted = round(atom["x"] - 0.001, 3)
            if abs(atom["x"] - shifted) > 0.001:
                target_atom = (atom["key"], shifted)
                break
        self.assertIsNotNone(target_atom)
        key, shifted_x = target_atom
        hyd_copy = [dict(a) for a in hyd]
        for atom in hyd_copy:
            if atom["key"] == key:
                atom["x"] = shifted_x
                break
        raw = VERIFY.derive_preparation_from_raw(selected, hyd_copy, pdbqt, "AB")
        self.assertNotIn(key, raw["moved_keys"])

    def test_parse_pdbqt_receptor_rejects_12_token_line_fail_closed(self) -> None:
        with tempfile.TemporaryDirectory(prefix="wave29-pdbqt-short-") as temporary:
            bad_path = Path(temporary) / "bad.pdbqt"
            bad_path.write_text("ATOM      1  N   ALA A  13      10.000  20.000  30.000  1.00  0.00 +0.000\n", encoding="ascii")
            with self.assertRaises(ValueError):
                VERIFY.parse_pdbqt_receptor(bad_path)
            with self.assertRaises(ValueError):
                RUN.parse_pdbqt_receptor(bad_path)

    def test_privacy_scan_does_not_echo_secrets_and_scans_report_md(self) -> None:
        secret = "sk-topsecretvalue1234567890abcdef"
        errors: list[str] = []
        VERIFY.privacy_scan({"note": f"api_key={secret}"}, errors, "audit.json")
        self.assertIn("PRIVACY_PATH", {e.split(":", 1)[0] for e in errors})
        self.assertFalse(any(secret in e for e in errors), msg=errors)
        with tempfile.TemporaryDirectory(prefix="wave29-report-privacy-") as temporary:
            copy_dir = Path(temporary) / "dossier"
            shutil.copytree(DOSSIER, copy_dir)
            report_path = copy_dir / "report.md"
            report_path.write_bytes(
                report_path.read_bytes() + f"\nLeaked token {secret} and uuid 12345678-1234-1234-1234-1234567890ab\n".encode("ascii")
            )
            new_sha = VERIFY.reseal_dossier(REPO_ROOT, copy_dir)
            result = VERIFY.verify_dossier(REPO_ROOT, copy_dir, new_sha)
            self.assertFalse(result["ok"])
            self.assertIn("PRIVACY_PATH", result["error_codes"])
            self.assertFalse(any(secret in e for e in result["errors"]), msg=result["errors"])

    def test_notebook_pin_tamper_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory(prefix="wave29-nb-tamper-") as temporary:
            relocated = Path(temporary) / "relocated"
            _relocate_repo(relocated)
            nb_path = relocated / VERIFY.NOTEBOOK_PIN_REL
            nb_path.write_text(nb_path.read_text(encoding="utf-8") + "\n", encoding="utf-8")
            result = VERIFY.verify_dossier(relocated, relocated / VERIFY.DEFAULT_DOSSIER_REL, TRUSTED_RECEIPT)
            self.assertFalse(result["ok"])
            self.assertIn("RECOMPUTE", result["error_codes"])

    def test_lru_cache_is_bounded_and_cli_help_documents_offline_and_mutation_alias(self) -> None:
        self.assertEqual(VERIFY.get_expected.cache_info().maxsize, 2)
        proc = subprocess.run(
            [sys.executable, "-B", str(ANALYSIS / "verify_bace_wave29_native_recognition_audit.py"), "--help"],
            cwd=REPO_ROOT, capture_output=True, text=True, timeout=30, check=False,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr)
        self.assertIn("--offline", proc.stdout)
        self.assertIn("--mutation-tests", proc.stdout)

    def test_semantic_tamper_is_rejected_even_after_reseal(self) -> None:
        with tempfile.TemporaryDirectory(prefix="wave29-tamper-") as temporary:
            copy_dir = Path(temporary) / "dossier"
            shutil.copytree(DOSSIER, copy_dir)
            audit_path = copy_dir / "audit.json"
            audit = json.loads(audit_path.read_text(encoding="utf-8"))
            audit["claims"]["new_coordinates_generated"] = True
            VERIFY.write_json_canonical(audit_path, audit)
            new_sha = VERIFY.reseal_dossier(REPO_ROOT, copy_dir)
            result = VERIFY.verify_dossier(REPO_ROOT, copy_dir, new_sha)
            self.assertFalse(result["ok"])
            self.assertIn("CLAIM", result["error_codes"])

    def test_forbidden_file_and_extra_file_are_rejected(self) -> None:
        with tempfile.TemporaryDirectory(prefix="wave29-extra-") as temporary:
            copy_dir = Path(temporary) / "dossier"
            shutil.copytree(DOSSIER, copy_dir)
            (copy_dir / "unexpected.pdb").write_text("HEADER\n", encoding="ascii")
            result = VERIFY.verify_dossier(REPO_ROOT, copy_dir, TRUSTED_RECEIPT)
            self.assertFalse(result["ok"])
            self.assertIn("FORBIDDEN_FILE", result["error_codes"])

    def test_cli_requires_receipt_pin_outside_self_test(self) -> None:
        proc = subprocess.run(
            [sys.executable, "-B", str(ANALYSIS / "verify_bace_wave29_native_recognition_audit.py"), "--repo-root", str(REPO_ROOT), "--offline", "--json"],
            cwd=REPO_ROOT, capture_output=True, text=True, timeout=60, check=False,
        )
        self.assertEqual(proc.returncode, 2)
        payload = json.loads(proc.stdout)
        self.assertFalse(payload["ok"])
        self.assertIn("--receipt-sha256 is required", payload["errors"][0])


if __name__ == "__main__":
    unittest.main()
