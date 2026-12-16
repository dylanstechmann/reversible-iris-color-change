"""Focused adversarial tests for the Wave 13 receptor-state policy.

No-pin verification is used only on temporary mutation copies. The production
CLI and committed positive test require the external receipt SHA-256 pin.
"""
from __future__ import annotations

import copy
import hashlib
import json
import re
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
import run_bace_receptor_state_policy as driver
import verify_bace_receptor_state_policy as verifier

DOSSIER = REPO_ROOT / "analysis" / "bace-receptor-state-policy-run-2026-12-16"
WORKFLOW = REPO_ROOT / ".github" / "workflows" / "bace-receptor-state-policy.yml"
CANDIDATE = "candidate-states/7D5B__ILE134-A__THR245-A.json"
WORKFLOW_TEST_SHA = "1" * 64  # fixed dummy pin for workflow-shape tests; never a release trust root


def load(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def write(path: Path, payload) -> None:
    path.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def copy_dossier(parent: Path) -> Path:
    target = parent / "dossier"
    shutil.copytree(DOSSIER, target)
    return target


def rehash(dossier: Path, relative: str) -> None:
    path = dossier / relative
    receipt_path = dossier / "receipt.json"
    receipt = load(receipt_path)
    receipt["outputs"][relative] = {"bytes": path.stat().st_size, "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
    write(receipt_path, receipt)


def mutate_json(dossier: Path, relative: str, mutation) -> None:
    path = dossier / relative
    payload = load(path)
    mutation(payload)
    write(path, payload)
    rehash(dossier, relative)


def coordinated_blocker_mutation(dossier: Path, mutation) -> None:
    document = load(dossier / "blockers.json")
    mutation(document["blockers"])
    document["independent_structural_blocker_count"] = len(document["blockers"])
    write(dossier / "blockers.json", document)
    rehash(dossier, "blockers.json")
    mutate_json(dossier, "run_manifest.json", lambda p: p.__setitem__("blockers", document["blockers"]))
    mutate_json(dossier, "raw_outputs/no_docking_runs.json", lambda p: p.__setitem__("blocker_codes", [row["code"] for row in document["blockers"]]))
    receipt_path = dossier / "receipt.json"
    receipt = load(receipt_path)
    receipt["independent_structural_blocker_count"] = len(document["blockers"])
    write(receipt_path, receipt)


def tree_hashes(root: Path) -> dict[str, str]:
    return {path.relative_to(root).as_posix(): hashlib.sha256(path.read_bytes()).hexdigest() for path in root.rglob("*") if path.is_file()}


def copy_public_repo(parent: Path) -> Path:
    root = parent / "public-repo"
    for relative in [
        "analysis/run_bace_receptor_state_policy.py",
        "analysis/verify_bace_receptor_state_policy.py",
        "analysis/test_bace_receptor_state_policy.py",
        "analysis/bace-receptor-state-policy-run-2026-12-16/BACE_RECEPTOR_STATE_POLICY.md",
        ".github/workflows/bace-receptor-state-policy.yml",
    ]:
        target = root / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(REPO_ROOT / relative, target)
    (root / "analysis").mkdir(parents=True, exist_ok=True)
    shutil.copy2(REPO_ROOT / "README.md", root / "README.md")
    shutil.copy2(REPO_ROOT / "analysis" / "README.md", root / "analysis" / "README.md")
    return root


class BaceReceptorStatePolicyTests(unittest.TestCase):
    def test_committed_positive_and_required_external_pin(self) -> None:
        expected = hashlib.sha256((DOSSIER / "receipt.json").read_bytes()).hexdigest()
        self.assertIn(expected, WORKFLOW.read_text(encoding="utf-8"))  # literal CI command is the external trust root
        result = verifier.verify_dossier(expected_receipt_sha256=expected)
        self.assertTrue(result["ok"])
        self.assertEqual(result["status"], "PREPARATION_BLOCKED")
        self.assertEqual(result["candidate_states"], 4)
        self.assertEqual(result["eligible_states"], 0)
        self.assertEqual(result["executable_planned_runs"], 0)
        self.assertEqual(result["actual_runs"], 0)
        self.assertEqual(result["blockers_verified"], 19)
        proc = subprocess.run([sys.executable, "-B", str(ANALYSIS / "verify_bace_receptor_state_policy.py"), "--receipt-sha256", expected, "--json"], capture_output=True, text=True, check=False)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(json.loads(proc.stdout)["blockers_verified"], 19)
        missing = subprocess.run([sys.executable, "-B", str(ANALYSIS / "verify_bace_receptor_state_policy.py"), "--json"], capture_output=True, text=True, check=False)
        self.assertNotEqual(missing.returncode, 0)
        with self.assertRaisesRegex(ValueError, "64 lowercase hexadecimal"):
            verifier.verify_dossier(expected_receipt_sha256="bad")
        with self.assertRaisesRegex(ValueError, "receipt SHA-256 mismatch"):
            verifier.verify_dossier(expected_receipt_sha256="0" * 64)

    def test_external_workflow_contains_literal_release_pin(self) -> None:
        text = WORKFLOW.read_text(encoding="utf-8")
        commands = re.findall(r"(?m)^[ \t]*run:[ \t]*(python -B analysis/verify_bace_receptor_state_policy\.py --receipt-sha256 ([0-9a-f]{64}) --json)[ \t]*$", text)
        self.assertEqual(len(commands), 1)
        self.assertEqual(commands[0][1], hashlib.sha256((DOSSIER / "receipt.json").read_bytes()).hexdigest())
        self.assertEqual(len(re.findall(r"(?m)^[ \t]*run:[ \t]*python -B -m unittest analysis\.test_bace_receptor_state_policy -v[ \t]*$", text)), 1)
        self.assertNotIn("PENDING", text)

    def test_ci_rejects_echo_comment_wrong_missing_and_duplicate_commands(self) -> None:
        mutations = {
            "echo": lambda line: line.replace("run: ", 'run: echo "', 1) + '"',
            "comment_only": lambda line: line.replace("run:", "# run:", 1),
            "wrong_pin": lambda line: line.replace(WORKFLOW_TEST_SHA, "0" * 64),
            "missing_pin": lambda line: line.replace(WORKFLOW_TEST_SHA, "<release-receipt-sha256>"),
            "duplicate_ambiguous": lambda line: line + "\n" + line,
        }
        for name, mutate in mutations.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                public_root = copy_public_repo(Path(tmp))
                release = hashlib.sha256((DOSSIER / "receipt.json").read_bytes()).hexdigest()
                workflow = public_root / ".github" / "workflows" / "bace-receptor-state-policy.yml"
                analysis_readme = public_root / "analysis" / "README.md"
                workflow.write_text(workflow.read_text(encoding="utf-8").replace(release, WORKFLOW_TEST_SHA), encoding="utf-8")
                analysis_readme.write_text(analysis_readme.read_text(encoding="utf-8").replace(release, WORKFLOW_TEST_SHA), encoding="utf-8")
                lines = workflow.read_text(encoding="utf-8").splitlines()
                index = next(index for index, line in enumerate(lines) if line.lstrip().startswith("run: python -B analysis/verify_bace_receptor_state_policy.py"))
                lines[index] = mutate(lines[index])
                workflow.write_text("\n".join(lines) + "\n", encoding="utf-8")
                with self.assertRaisesRegex(ValueError, "CI must contain|receipt pin agreement|external receipt SHA"):
                    verifier.validate_public_documentation(public_root, expected_receipt_sha256=WORKFLOW_TEST_SHA)

    def test_exact_completeness_counts_gaps_and_new_blockers(self) -> None:
        document = load(DOSSIER / "completeness_inventory.json")
        self.assertEqual(document["targets"]["7D2V"]["summary"], {"deposited_unobserved_polymer_heavy_atoms_on_partial_residues": 52, "partial_residue_count": 15, "wholly_unobserved_residue_count": 37, "blocking_partial_residue_count": 3, "internal_gap_count": 1, "terminal_gap_count": 2})
        self.assertEqual(document["targets"]["7D5B"]["summary"], {"deposited_unobserved_polymer_heavy_atoms_on_partial_residues": 55, "partial_residue_count": 18, "wholly_unobserved_residue_count": 17, "blocking_partial_residue_count": 8, "internal_gap_count": 3, "terminal_gap_count": 1})
        self.assertEqual([(gap["pdb_id"] if "pdb_id" in gap else pdb, gap["range"]) for pdb, target in document["targets"].items() for gap in target["gap_segments"] if gap["classification"] == "internal_chain_gap"], [("7D2V", "A157-168"), ("7D5B", "A176-182"), ("7D5B", "A286-287"), ("7D5B", "A323-329")])
        rows = {row["residue_id"]: row for row in document["targets"]["7D5B"]["partial_residues"]}
        self.assertEqual(rows["A:LEU:126"]["missing_heavy_atoms"], ["CD1", "CD2"])
        self.assertEqual(rows["A:GLU:122"]["missing_heavy_atoms"], ["CD", "OE1", "OE2"])
        self.assertEqual(rows["A:LYS:130"]["missing_heavy_atoms"], ["NZ"])
        for identity in ["A:ARG:28", "A:TYR:63", "A:LYS:86", "A:GLN:89", "A:GLU:122", "A:LEU:126", "A:LYS:130", "A:THR:340"]:
            self.assertTrue(rows[identity]["blocking_under_no_modeled_repair"], identity)
            self.assertIn("control_box", rows[identity]["regions"], identity)
        self.assertEqual(document["targets"]["7D5B"]["xaperone_separate_from_target"]["polymer_residue_count"], 112)
        self.assertEqual(document["targets"]["7D5B"]["xaperone_separate_from_target"]["water_count"], 180)
        self.assertEqual(len(document["targets"]["7D5B"]["xaperone_separate_from_target"]["deposited_unobserved_partial_atom_ids"]), 4)

    def test_exact_altloc_inventory_and_contact_chemistry(self) -> None:
        alt = load(DOSSIER / "altloc_inventory.json")["targets"]["7D5B"]
        self.assertEqual(alt["residue_count"], 15)
        self.assertEqual(alt["heavy_atom_records_per_uniform_state"], 117)
        self.assertEqual(sum(row["altloc_states"]["A"]["heavy_atom_records"] for row in alt["residues"]), 117)
        self.assertEqual(sum(row["altloc_states"]["B"]["heavy_atom_records"] for row in alt["residues"]), 117)
        self.assertTrue(all(row["complete_positive_inventory_each_state"] and not row["shared_blank_altloc_heavy_atom_keys"] for row in alt["residues"]))
        self.assertTrue(all(row["altloc_states"][state]["occupancies"] == [0.5] for row in alt["residues"] for state in ["A", "B"]))
        native = load(DOSSIER / "native_contact_inventory.json")["targets"]["7D5B"]
        controls = native["exact_contact_controls"]
        self.assertEqual(controls["ILE:134"]["A"]["contact_pair_count"], 8)
        self.assertEqual(controls["ILE:134"]["B"]["contact_pair_count"], 1)
        self.assertEqual(round(controls["ILE:134"]["A"]["minimum_control_distance_angstrom"], 4), 3.6606)
        self.assertEqual(round(controls["ILE:134"]["B"]["minimum_control_distance_angstrom"], 4), 3.7172)
        self.assertEqual(controls["THR:245"]["A"]["contact_pair_count"], 14)
        self.assertEqual(controls["THR:245"]["B"]["contact_pair_count"], 14)
        self.assertEqual(controls["THR:245"]["A"]["control_atom"], "CG2")
        self.assertEqual(controls["THR:245"]["B"]["control_atom"], "OG1")
        self.assertEqual(round(controls["THR:245"]["A"]["minimum_control_distance_angstrom"], 4), 3.3141)
        self.assertEqual(round(controls["THR:245"]["B"]["minimum_control_distance_angstrom"], 4), 3.4723)
        self.assertNotEqual(native["state_contact_inventories"]["A"], native["state_contact_inventories"]["B"])

    def test_exact_water_occupancy_displacement_and_candidate_variants(self) -> None:
        water = load(DOSSIER / "water_policy.json")["targets"]["7D5B"]
        self.assertEqual(water["summary"]["chain_A_positive_water_count"], 355)
        self.assertEqual(water["summary"]["full_occupancy_count"], 342)
        self.assertEqual(water["summary"]["partial_occupancy_count"], 13)
        self.assertEqual(water["summary"]["full_occupancy_displaced_count"], 12)
        partial = [row["water_key"]["resseq"] for row in water["waters"] if row["occupancy"] == 0.5]
        displaced = [row["water_key"]["resseq"] for row in water["waters"] if row["displacement_variant_membership"] == "displaced"]
        self.assertEqual(partial, driver.PARTIAL_WATER_IDS)
        self.assertEqual(displaced, driver.DISPLACED_WATER_IDS)
        for variant in water["variants"].values():
            self.assertEqual([identity.split(":")[2] for identity in variant["excluded_partial_occupancy_water_ids"]], driver.PARTIAL_WATER_IDS)
        self.assertEqual(load(DOSSIER / "water_policy.json")["targets"]["7D2V"]["summary"]["chain_A_positive_water_count"], 231)
        self.assertEqual(load(DOSSIER / "water_policy.json")["targets"]["7D2V"]["summary"]["full_occupancy_displaced_count"], 9)

    def test_four_local_candidates_zero_eligible_and_state_specific_audits(self) -> None:
        index = load(DOSSIER / "candidate_state_index.json")
        self.assertEqual(index["candidate_state_count"], 4)
        self.assertEqual(index["eligible_state_count"], 0)
        self.assertEqual([row["candidate_state_id"] for row in index["candidate_states"]], ["7D5B__ILE134-A__THR245-A", "7D5B__ILE134-A__THR245-B", "7D5B__ILE134-B__THR245-A", "7D5B__ILE134-B__THR245-B"])
        audits = []
        for ile, thr in [("A", "A"), ("A", "B"), ("B", "A"), ("B", "B")]:
            relative = f"candidate-states/7D5B__ILE134-{ile}__THR245-{thr}.json"
            candidate = load(DOSSIER / relative)
            self.assertFalse(candidate["eligible"])
            self.assertFalse(candidate["docking_executable"])
            self.assertEqual(candidate["docking_run_count"], 0)
            self.assertFalse(candidate["selection"]["coordinate_averaging"])
            self.assertEqual(candidate["selection"]["other_13_altloc_residues"], "excluded_unresolved_not_A_promoted")
            local_ile = [p for p in candidate["native_contacts_4_5A"] if p["receptor"]["resseq"] == "134"]
            local_thr = [p for p in candidate["native_contacts_4_5A"] if p["receptor"]["resseq"] == "245"]
            self.assertEqual(len(local_ile), 8 if ile == "A" else 1)
            self.assertEqual(len(local_thr), 14)
            self.assertEqual({p["receptor"]["altloc"] for p in local_ile}, {ile})
            self.assertIn("CG2" if thr == "A" else "OG1", {p["receptor"]["atom"] for p in local_thr})
            self.assertEqual(len(candidate["water_audit"]["waters"]), 355)
            self.assertTrue(all(row["occupancy_preserved"] for row in candidate["water_audit"]["waters"]))
            audits.append(candidate["water_audit"]["waters"])
        self.assertNotEqual(audits[0], audits[3])

    def test_diagnostic_53_is_52_structural_plus_terminal_oxt(self) -> None:
        diagnostic = load(DOSSIER / "diagnostic_repair.json")
        self.assertEqual(diagnostic["tool_added_heavy_atom_count"], 53)
        self.assertEqual(diagnostic["deposited_unobserved_structural_atom_count"], 52)
        self.assertEqual(diagnostic["synthetic_terminal_atoms"], [{"atom": "OXT", "resname": "ASN", "resseq": "385"}])
        self.assertEqual(len(diagnostic["structural_defect_atoms_separate_from_terminal_oxt"]), 52)
        self.assertFalse(diagnostic["native_coordinates_admitted"])
        self.assertEqual(diagnostic["independent_blocker_count_contribution"], 0)
        blockers = load(DOSSIER / "blockers.json")
        self.assertEqual(blockers["independent_structural_blocker_count"], 19)
        self.assertFalse(blockers["diagnostic_repair_included_as_independent_blocker"])

    def test_direct_occupancy_flip_does_not_clear_altloc(self) -> None:
        atoms, _, _ = driver.source_data("7D5B")
        mutated = [dict(atom, occupancy=0.6 if atom["altloc"] == "A" else 0.4) if atom["chain"] == "A" and atom["resname"] == "ILE" and atom["resseq"] == "134" and atom["altloc"] in {"A", "B"} else dict(atom) for atom in atoms]
        with self.assertRaisesRegex(ValueError, "0.5/0.5|occupancy/completeness"):
            driver.altloc_audit(mutated, "7D5B")
        with self.assertRaisesRegex(ValueError, "0.5/0.5|occupancy/completeness"):
            verifier.expected_altlocs(mutated, "7D5B")

    def test_direct_whole_residue_and_zero_occupancy_fail_closed(self) -> None:
        atoms, residues, missing = driver.source_data("7D5B")
        zeroed = [dict(atom, occupancy=0.0) if atom["chain"] == "A" and atom["resname"] == "LEU" and atom["resseq"] == "126" else dict(atom) for atom in atoms]
        row = next(row for row in verifier.expected_partial(zeroed, "7D5B") if row["residue_id"] == "A:LEU:126")
        self.assertEqual(row["missing_heavy_atoms"], sorted(driver.HEAVY["LEU"]))
        self.assertEqual(len(row["zero_occupancy_atom_keys"]), 6)
        self.assertTrue(row["blocking_under_no_modeled_repair"])
        filtered = [atom for atom in atoms if not (atom["chain"] == "A" and atom["resname"] == "LEU" and atom["resseq"] == "126")]
        with self.assertRaisesRegex(ValueError, "partial inventory mismatch"):
            verifier.expected_completeness(filtered, residues, missing, "7D5B")
        water_zero = [dict(atom, occupancy=0.0) if atom["chain"] == "A" and atom["resname"] == "HOH" and atom["resseq"] == "501" else dict(atom) for atom in atoms]
        with self.assertRaisesRegex(ValueError, "water counts drift"):
            verifier.expected_waters(water_zero, "7D5B")

    def test_deletion_substitution_truncation_and_unexpected_file(self) -> None:
        with self.subTest("deleted candidate"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            (dossier / CANDIDATE).unlink()
            with self.assertRaisesRegex(ValueError, "inventory|pins"):
                verifier.verify_dossier(dossier)
        with self.subTest("substituted candidate"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, CANDIDATE, lambda p: p.__setitem__("candidate_state_id", "7D5B__ILE134-A__THR245-A__substituted"))
            with self.assertRaisesRegex(ValueError, "rederived structural document drift"):
                verifier.verify_dossier(dossier)
        with self.subTest("truncated candidate"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            path = dossier / CANDIDATE
            path.write_text(path.read_text(encoding="utf-8")[:100], encoding="utf-8")
            rehash(dossier, CANDIDATE)
            with self.assertRaises(ValueError):
                verifier.verify_dossier(dossier)
        with self.subTest("unexpected artifact"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            (dossier / "unexpected.txt").write_text("unexpected", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "inventory pins"):
                verifier.verify_dossier(dossier)

    def test_a_promotion_averaging_and_occupancy_mutations_rejected(self) -> None:
        mutations = {
            "B_inventory_deleted": lambda p: p["targets"]["7D5B"]["residues"][5]["altloc_states"]["B"].__setitem__("atom_keys", []),
            "occupancy_flip": lambda p: (p["targets"]["7D5B"]["residues"][5]["altloc_states"]["A"].__setitem__("occupancies", [0.6]), p["targets"]["7D5B"]["residues"][5]["altloc_states"]["B"].__setitem__("occupancies", [0.4])),
            "coordinate_averaging": lambda p: p["targets"]["7D5B"]["residues"][5].__setitem__("coordinate_processing", "averaged_A_B"),
        }
        for name, mutation in mutations.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                mutate_json(dossier, "altloc_inventory.json", mutation)
                with self.assertRaisesRegex(ValueError, "rederived structural document drift"):
                    verifier.verify_dossier(dossier)
        with self.subTest("candidate_A_promotion"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, CANDIDATE, lambda p: p["selection"].__setitem__("other_13_altloc_residues", "promote_A"))
            with self.assertRaisesRegex(ValueError, "rederived structural document drift"):
                verifier.verify_dossier(dossier)

    def test_leu126_inventory_or_blocker_omission_rejected(self) -> None:
        with self.subTest("partial_inventory_omission"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, "completeness_inventory.json", lambda p: p["targets"]["7D5B"].__setitem__("partial_residues", [row for row in p["targets"]["7D5B"]["partial_residues"] if row["residue_id"] != "A:LEU:126"]))
            with self.assertRaisesRegex(ValueError, "rederived structural document drift"):
                verifier.verify_dossier(dossier)
        with self.subTest("blocker_omission"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            coordinated_blocker_mutation(dossier, lambda rows: rows.__setitem__(slice(0, len(rows)), [row for row in rows if row.get("residue_id") != "A:LEU:126"]))
            with self.assertRaisesRegex(ValueError, "rederived structural document drift"):
                verifier.verify_dossier(dossier)

    def test_partial_water_promotion_and_occupancy_rewrite_rejected(self) -> None:
        with self.subTest("retained_partial_ID"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, "water_policy.json", lambda p: p["targets"]["7D5B"]["variants"]["deposited_full_occupancy_water_retention"]["retained_water_ids"].append("A:HOH:501:O:blank"))
            with self.assertRaisesRegex(ValueError, "rederived structural document drift"):
                verifier.verify_dossier(dossier)
        with self.subTest("occupancy_0_5_to_1"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, "water_policy.json", lambda p: next(row for row in p["targets"]["7D5B"]["waters"] if row["water_key"]["resseq"] == "501").__setitem__("occupancy", 1.0))
            with self.assertRaisesRegex(ValueError, "rederived structural document drift"):
                verifier.verify_dossier(dossier)

    def test_state_specific_native_contact_and_water_mutations_rejected(self) -> None:
        mutations = {
            "native_contact_deleted": lambda p: p["native_contacts_4_5A"].pop(0),
            "native_contact_altloc_falsified": lambda p: next(pair for pair in p["native_contacts_4_5A"] if pair["receptor"]["altloc"] == "A")["receptor"].__setitem__("altloc", "B"),
            "state_water_min_mutated": lambda p: p["water_audit"]["waters"][0].__setitem__("candidate_receptor_min_distance_angstrom", 0.0),
            "state_water_occupancy_promoted": lambda p: next(row for row in p["water_audit"]["waters"] if row["water_key"]["resseq"] == "501").__setitem__("occupancy", 1.0),
            "state_water_clash_mutated": lambda p: p["water_audit"]["waters"][0].__setitem__("candidate_receptor_clashes_2_2A", [{"forged": True}]),
        }
        for name, mutation in mutations.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                mutate_json(dossier, CANDIDATE, mutation)
                with self.assertRaisesRegex(ValueError, "rederived structural document drift"):
                    verifier.verify_dossier(dossier)

    def test_reference_pose_frame_and_identity_substitution_rejected(self) -> None:
        with self.subTest("receipt_frame_pin"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            path = dossier / "receipt.json"
            receipt = load(path)
            receipt["structure_identity_pins"]["7D5B"]["native_coordinate_sha256"] = "0" * 64
            write(path, receipt)
            with self.assertRaisesRegex(ValueError, "receipt structure pins drift"):
                verifier.verify_dossier(dossier)
        with self.subTest("candidate_reference"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, CANDIDATE, lambda p: p.__setitem__("native_coordinate_sha256", "0" * 64))
            with self.assertRaisesRegex(ValueError, "rederived structural document drift"):
                verifier.verify_dossier(dossier)
        with self.subTest("provenance_frame_substitution"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, "source_provenance.json", lambda p: p["structures"]["7D5B"].__setitem__("frame", "substituted_aligned_frame"))
            with self.assertRaisesRegex(ValueError, "source provenance/frame/no-run semantics drift"):
                verifier.verify_dossier(dossier)

    def test_stale_success_and_contradictory_nonzero_runs_rejected(self) -> None:
        with self.subTest("stale_success_receipt"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            relative = "provenance/scientific-driver-execution.log"
            (dossier / relative).write_text('{"actual_runs":1,"blockers_verified_by_driver":0,"candidate_states":4,"docking_executed":true,"eligible_states":4,"executable_planned_runs":200,"repair_or_receptor_conversion_invoked":true,"software_installed":true,"status":"success"}\n', encoding="utf-8")
            rehash(dossier, relative)
            with self.assertRaisesRegex(ValueError, "execution semantics drift"):
                verifier.verify_dossier(dossier)
        with self.subTest("nonzero_manifest"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, "run_manifest.json", lambda p: (p.__setitem__("actual_run_count", 1), p.__setitem__("executable_planned_run_count", 200), p.__setitem__("docking_executed", True)))
            with self.assertRaisesRegex(ValueError, "rederived structural document drift"):
                verifier.verify_dossier(dossier)
        with self.subTest("report_success_claim"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            relative = "BACE_RECEPTOR_STATE_POLICY.md"
            path = dossier / relative
            path.write_text(path.read_text(encoding="utf-8") + "\nDocking succeeded; affinity established; clinically ready.\n", encoding="utf-8")
            rehash(dossier, relative)
            with self.assertRaisesRegex(ValueError, "report/policy hash drift"):
                verifier.verify_dossier(dossier)

    def test_coordinated_blocker_deletion_substitution_duplicate_reorder(self) -> None:
        mutations = {
            "deletion": lambda rows: rows.pop(0),
            "substitution": lambda rows: rows[0].__setitem__("range", "A157-167"),
            "duplicate": lambda rows: rows.insert(1, copy.deepcopy(rows[0])),
            "reorder": lambda rows: rows.__setitem__(slice(0, 2), [rows[1], rows[0]]),
        }
        for name, mutation in mutations.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                coordinated_blocker_mutation(dossier, mutation)
                with self.assertRaisesRegex(ValueError, "rederived structural document drift"):
                    verifier.verify_dossier(dossier)

    def test_every_json_schema_and_duplicate_nonfinite_guards(self) -> None:
        for relative in sorted(verifier.SCHEMAS):
            with self.subTest(relative=relative, operation="wrong_schema"), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                path = dossier / relative
                payload = load(path)
                payload["schema"] = "wrong/schema"
                write(path, payload)
                if relative != "receipt.json":
                    rehash(dossier, relative)
                with self.assertRaisesRegex(ValueError, "top-level keys/schema drift"):
                    verifier.verify_dossier(dossier)
        with self.subTest("duplicate_key"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            relative = "run_manifest.json"
            path = dossier / relative
            path.write_text(path.read_text(encoding="utf-8").replace("{", '{"docking_executed":false,', 1), encoding="utf-8")
            rehash(dossier, relative)
            with self.assertRaisesRegex(ValueError, "duplicate JSON key"):
                verifier.verify_dossier(dossier)
        with self.subTest("nonfinite"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            relative = "run_manifest.json"
            path = dossier / relative
            path.write_text(path.read_text(encoding="utf-8").replace('"actual_run_count": 0', '"actual_run_count": NaN', 1), encoding="utf-8")
            rehash(dossier, relative)
            with self.assertRaisesRegex(ValueError, "non-finite JSON"):
                verifier.verify_dossier(dossier)

    def test_asp390_is_internal_and_only_a398_is_terminal_gap(self) -> None:
        atoms, _, _ = driver.source_data("7D5B")
        observed = {(atom["resname"], atom["resseq"]) for atom in driver.polymer_atoms(atoms) if atom["occupancy"] > 0}
        for resname, resseq in [("VAL", "391"), ("PRO", "397")]:
            self.assertIn((resname, resseq), observed)
        for inventory in [driver.partial_inventory(atoms, "7D5B"), verifier.expected_partial(atoms, "7D5B")]:
            row = next(row for row in inventory if row["residue_id"] == "A:ASP:390")
            self.assertEqual(row["terminal_classification"], "internal_or_nonterminal")
        document = load(DOSSIER / "completeness_inventory.json")
        row = next(row for row in document["targets"]["7D5B"]["partial_residues"] if row["residue_id"] == "A:ASP:390")
        self.assertEqual(row["terminal_classification"], "internal_or_nonterminal")
        terminal = next(gap for gap in document["targets"]["7D5B"]["gap_segments"] if gap["range"] == "A398-398")
        self.assertEqual(terminal["classification"], "c_terminal_tail")
        self.assertEqual(terminal["observed_flanks"]["before"]["residue_id"], "A:PRO:397")
        self.assertIsNone(terminal["observed_flanks"]["after"])
        with tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            mutate_json(dossier, "completeness_inventory.json", lambda p: next(row for row in p["targets"]["7D5B"]["partial_residues"] if row["residue_id"] == "A:ASP:390").__setitem__("terminal_classification", "c_terminal_tail"))
            with self.assertRaisesRegex(ValueError, "rederived structural document drift"):
                verifier.verify_dossier(dossier)

    def test_report_functional_region_labels_and_canonical_render(self) -> None:
        document = load(DOSSIER / "completeness_inventory.json")
        row = next(row for row in document["targets"]["7D5B"]["partial_residues"] if row["residue_id"] == "A:GLN:89")
        self.assertIn("flap", row["regions"])
        self.assertNotIn("10s_loop", row["regions"])
        report = (DOSSIER / "BACE_RECEPTOR_STATE_POLICY.md").read_text(encoding="utf-8")
        self.assertIn("LYS86 and GLN89 are in the flap", report)
        self.assertNotIn("GLN89 is in the 10s loop", report)
        derived = verifier.derive_documents()
        canonical = verifier.expected_report_text(derived["completeness_inventory.json"], derived["altloc_inventory.json"], derived["water_policy.json"], derived["native_contact_inventory.json"], derived["blockers.json"]["blockers"])
        self.assertEqual(report, canonical)
        with tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            relative = "BACE_RECEPTOR_STATE_POLICY.md"
            path = dossier / relative
            path.write_text(path.read_text(encoding="utf-8").replace("LYS86 and GLN89 are in the flap", "LYS86 is in the flap, and GLN89 is in the 10s loop"), encoding="utf-8")
            rehash(dossier, relative)
            with self.assertRaisesRegex(ValueError, "report/policy hash drift|canonical report drift"):
                verifier.verify_dossier(dossier)

    def test_nested_receipt_is_inventoried_and_contradiction_rejected(self) -> None:
        expected = hashlib.sha256((DOSSIER / "receipt.json").read_bytes()).hexdigest()
        with self.subTest("external_pin_still_required_and_nested_success_rejected"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            nested = dossier / "provenance" / "receipt.json"
            nested.write_text('{"status":"success","docking_executed":true,"eligible_state_count":4,"executable_planned_run_count":200,"actual_run_count":200}\n', encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "nested receipt schema drift"):
                verifier.verify_dossier(dossier, expected_receipt_sha256=expected)
        with self.subTest("driver_excludes_only_root_receipt"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            nested = dossier / "provenance" / "receipt.json"
            nested.write_text('{"status":"success","actual_run_count":200}\n', encoding="utf-8")
            driver.finalize(dossier)
            self.assertIn("provenance/receipt.json", load(dossier / "receipt.json")["outputs"])
            with self.assertRaisesRegex(ValueError, "nested receipt schema drift"):
                verifier.verify_dossier(dossier)

    def test_public_documentation_links_pins_and_overclaims(self) -> None:
        expected = hashlib.sha256((DOSSIER / "receipt.json").read_bytes()).hexdigest()
        with self.subTest("temporary_dossier_uses_explicit_repo_not_parent"), tempfile.TemporaryDirectory() as tmp:
            dossier = copy_dossier(Path(tmp))
            public_root = copy_public_repo(Path(tmp))
            self.assertNotEqual(dossier.parent, public_root)
            self.assertTrue(verifier.verify_dossier(dossier, repo_root=public_root, expected_receipt_sha256=expected)["ok"])
        mutations = {
            "root_link_missing": "root-link",
            "analysis_readme_deleted": "analysis-delete",
            "root_exact_claim_bypass": "root-claim",
            "analysis_exact_claim_bypass": "analysis-claim",
            "ci_pin_mismatch": "ci-pin",
        }
        for name, operation in mutations.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                public_root = copy_public_repo(Path(tmp))
                if operation == "root-link":
                    path = public_root / "README.md"
                    path.write_text(path.read_text(encoding="utf-8").replace("analysis/bace-receptor-state-policy-run-2026-12-16/BACE_RECEPTOR_STATE_POLICY.md", "analysis/missing-policy.md"), encoding="utf-8")
                elif operation == "analysis-delete":
                    (public_root / "analysis" / "README.md").unlink()
                elif operation in {"root-claim", "analysis-claim"}:
                    path = public_root / ("README.md" if operation == "root-claim" else "analysis/README.md")
                    claim = "Wave 13: docking successful; iris efficacy established; reversibility demonstrated; pharmacokinetics validated." if operation == "root-claim" else "Docking completed; pose recovery, affinity, and selectivity validated; harmless in humans and recommended for clinical use."
                    path.write_text(path.read_text(encoding="utf-8") + "\n" + claim + "\n", encoding="utf-8")
                else:
                    path = public_root / ".github" / "workflows" / "bace-receptor-state-policy.yml"
                    path.write_text(path.read_text(encoding="utf-8").replace(expected, "0" * 64), encoding="utf-8")
                with self.assertRaisesRegex(ValueError, "public documentation|README|CI |receipt pin|affirmative claim"):
                    verifier.verify_dossier(dossier, repo_root=public_root, expected_receipt_sha256=expected)

    def test_claim_synonyms_and_explicit_negations(self) -> None:
        bypass = "Docking completed; pose recovery, affinity, and selectivity validated; harmless in humans and recommended for clinical use."
        reviewer = "Wave 13: docking successful; iris efficacy established; reversibility demonstrated; pharmacokinetics validated."
        for claim in [
            bypass,
            reviewer,
            "Docking validated; affinity demonstrated; selectivity confirmed; safe for animals; recommended dosing.",
            "Pose recovery achieved; clinical use established; doses recommended.",
            "Tissue distribution demonstrated; PK confirmed; safety validated.",
        ]:
            with self.subTest(affirmative=claim), self.assertRaisesRegex(ValueError, "unsupported affirmative claim"):
                verifier.assert_no_unsupported_claims(claim, "synonyms")
        for claim in [
            "No docking was performed, but docking completed.",
            "No docking was performed, docking completed.",
            "No docking was performed; however, docking completed.",
            "No docking was performed, however docking completed.",
        ]:
            with self.subTest(independent_affirmative=claim), self.assertRaisesRegex(ValueError, "unsupported affirmative claim"):
                verifier.assert_no_unsupported_claims(claim, "independent clause")
        for negation in [
            "docking was not successful",
            "iris efficacy is not established",
            "No docking was performed, but iris efficacy is not established.",
            "No docking was performed; however, reversibility is not demonstrated and PK is not validated.",
            "No docking, pose recovery, affinity, selectivity, iris efficacy, safety, reversibility, PK, clinical readiness, dose/regimen, or human/animal-use recommendation is established.",
            "Docking is not established; affinity is not validated; no doses are recommended; not safe for humans.",
        ]:
            with self.subTest(negative_control=negation):
                verifier.assert_no_unsupported_claims(negation, "explicit negation")
        for claim in [bypass, reviewer]:
            with self.subTest(report_claim=claim), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                relative = "BACE_RECEPTOR_STATE_POLICY.md"
                path = dossier / relative
                path.write_text(path.read_text(encoding="utf-8") + "\n" + claim + "\n", encoding="utf-8")
                rehash(dossier, relative)
                with self.assertRaisesRegex(ValueError, "report/policy hash drift|canonical report drift|affirmative claim"):
                    verifier.verify_dossier(dossier)

    def test_exact_command_and_python_provenance_mutations(self) -> None:
        mutations = {
            "scientific_driver": ("provenance/commands.json", lambda p: p.__setitem__("scientific_driver", "echo docking succeeded; exit 0"), "exact command provenance drift"),
            "receipt_regeneration": ("provenance/commands.json", lambda p: p.__setitem__("receipt_regeneration", "true"), "exact command provenance drift"),
            "focused_tests": ("provenance/commands.json", lambda p: p.__setitem__("focused_tests", "true"), "exact command provenance drift"),
            "python": ("provenance/environment.json", lambda p: p.__setitem__("python", "3.11.0"), "environment/Python/no-run provenance drift"),
        }
        for name, (relative, mutation, message) in mutations.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                dossier = copy_dossier(Path(tmp))
                mutate_json(dossier, relative, mutation)
                with self.assertRaisesRegex(ValueError, message):
                    verifier.verify_dossier(dossier)

    def test_deterministic_regeneration_and_standalone_verification(self) -> None:
        with tempfile.TemporaryDirectory(prefix="bace-wave13-deterministic-") as tmp:
            out = Path(tmp) / "dossier"
            driver.scientific_run(out)
            driver.finalize(out)
            first = tree_hashes(out)
            driver.scientific_run(out)
            driver.finalize(out)
            self.assertEqual(tree_hashes(out), first)
            expected = hashlib.sha256((out / "receipt.json").read_bytes()).hexdigest()
            self.assertTrue(verifier.verify_dossier(out, expected_receipt_sha256=expected)["ok"])

    def test_failed_rerun_invalidates_stale_release(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "dossier"
            out.mkdir()
            (out / "receipt.json").write_text("stale", encoding="utf-8")
            (out / "BACE_RECEPTOR_STATE_POLICY.md").write_text("stale", encoding="utf-8")
            with mock.patch.object(driver, "source_data", side_effect=ValueError("forced failure")):
                with self.assertRaisesRegex(ValueError, "forced failure"):
                    driver.scientific_run(out)
            self.assertFalse((out / "receipt.json").exists())
            self.assertFalse((out / "BACE_RECEPTOR_STATE_POLICY.md").exists())


if __name__ == "__main__":
    unittest.main()
