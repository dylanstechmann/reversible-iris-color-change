import ast
import contextlib
import io
import json
import shutil
import tempfile
import unittest
from pathlib import Path

from analysis import build_bace_md_system_spec as builder
from analysis import verify_bace_md_system_spec as verifier


REPO = Path(__file__).resolve().parents[1]
DOSSIER = REPO / builder.default_out_rel
MANIFEST_PIN = "14963a4174703686d0731654268fdaa1368e9ad5d7518709d3d739df7179468a"


class BaceMdSystemSpecTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.artifacts = builder.build_artifacts(REPO)
        cls.spec = json.loads(cls.artifacts["system_spec.json"].decode("ascii"))
        cls.rmaps = json.loads(cls.artifacts["residue_maps.json"].decode("ascii"))
        cls.prot = json.loads(cls.artifacts["protonation_audit.json"].decode("ascii"))
        cls.manifest = json.loads(cls.artifacts["spec_manifest.json"].decode("ascii"))
        cls.targets = {t["pdb_id"]: t for t in cls.spec["targets"]}

    def _assert_mutation_rejected(
        self,
        expected_code: str,
        mutate_manifest=None,
        mutate_json=None,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            dst = Path(tmp) / "dossier"
            shutil.copytree(DOSSIER, dst)
            manifest_path = dst / "spec_manifest.json"
            manifest = json.loads(manifest_path.read_text(encoding="ascii"))
            for name, mutate in (mutate_json or {}).items():
                payload = json.loads((dst / name).read_text(encoding="ascii"))
                mutate(payload)
                blob = verifier.canonical_json_bytes(payload)
                (dst / name).write_bytes(blob)
                for pin in manifest["outputs"]:
                    if isinstance(pin, dict) and pin.get("path") == name:
                        pin["bytes"] = len(blob)
                        pin["sha256"] = verifier.sha256_bytes(blob)
            if mutate_manifest is not None:
                mutate_manifest(manifest)
            manifest_bytes = verifier.canonical_json_bytes(manifest)
            manifest_path.write_bytes(manifest_bytes)
            result = verifier.verify_dossier(REPO, dst, verifier.sha256_bytes(manifest_bytes))
            self.assertFalse(result["ok"])
            self.assertIn(expected_code, result["error_codes"])

    def test_saved_dossier_is_byte_identical_and_matches_manifest_pin(self) -> None:
        self.assertEqual(builder.sha256_bytes(self.artifacts["spec_manifest.json"]), MANIFEST_PIN)
        present = {entry.name for entry in DOSSIER.iterdir()}
        self.assertEqual(present, set(self.artifacts))
        for name, expected in self.artifacts.items():
            with self.subTest(file=name):
                self.assertEqual((DOSSIER / name).read_bytes(), expected)

    def test_safety_and_draft_no_action_boundaries(self) -> None:
        self.assertEqual(self.spec["review_status"], "draft_pending_owner_review")
        self.assertIs(self.manifest.get("wet_lab_ready"), False)
        for flag in (
            "owner_reviewed",
            "gpu_launch_allowed",
            "native_gate_cleared",
            "candidate_promotion_allowed",
            "clinical_claim",
            "animal_ready",
            "wet_lab_ready",
        ):
            self.assertIs(self.spec[flag], False, flag)
            if flag in self.manifest:
                self.assertIs(self.manifest[flag], False, f"manifest.{flag}")
            self.assertIs(self.prot["flags"][flag], False, f"prot.flags.{flag}")
        self.assertIs(self.spec["in_silico_only"], True)
        self.assertEqual(self.spec["execution"], {
            "colab_jobs_launched": 0,
            "compute_units_consumed": 0,
            "trajectories_generated": 0,
            "coordinates_written": 0,
        })
        self.assertEqual(self.spec["upstream_pins"]["structural_blocker_count"], 19)
        self.assertEqual(self.spec["upstream_pins"]["receptor_state_status"], "PREPARATION_BLOCKED")
        self.assertTrue(all(opt["selected"] is False for opt in self.spec["gap_and_termini_policy_options"]))

    def test_structural_inventory_reconciles_disulfides_partial_heavy_and_partners(self) -> None:
        t1, t2 = self.targets["7D2V"], self.targets["7D5B"]
        self.assertEqual((t1["observed_residue_count"], t1["construct_residue_count"]), (379, 416))
        self.assertEqual((t2["observed_residue_count"], t2["construct_residue_count"]), (369, 386))
        self.assertEqual((t1["partial_heavy_residue_count"], t1["missing_heavy_atom_total"]), (15, 52))
        self.assertEqual((t2["partial_heavy_residue_count"], t2["missing_heavy_atom_total"]), (18, 55))
        self.assertEqual(len(t1["disulfide_bonds"]), 3)
        self.assertEqual(len(t2["disulfide_bonds"]), 3)
        for bond in t1["disulfide_bonds"] + t2["disulfide_bonds"]:
            self.assertEqual(bond["md_residue_type"], "CYX")
            self.assertGreater(bond["sg_sg_distance_angstrom"], 1.9)
            self.assertLess(bond["sg_sg_distance_angstrom"], 2.3)
        self.assertEqual(t1["altloc_policy"]["polymer_altloc_residue_count"], 0)
        self.assertEqual(t2["altloc_policy"]["polymer_altloc_residue_count"], 15)
        self.assertEqual(t2["altloc_policy"]["binding_site_states"], ["AA", "AB", "BA", "BB"])
        self.assertEqual(t2["altloc_policy"]["binding_site_altloc_author_ids"], [134, 245])
        self.assertEqual(t2["altloc_policy"]["second_shell_altloc_author_ids"], [168, 320])
        self.assertEqual(len(t2["crystallographic_partners"]), 1)
        self.assertEqual(t2["crystallographic_partners"][0]["chain_id"], "D")
        self.assertEqual(t2["crystallographic_partners"][0]["chain_a_interface_residue_count_within_4a"], 17)
        self.assertEqual(t2["crystallographic_partners"][0]["min_distance_to_66f_angstrom"], 19.5816)
        self.assertEqual(t2["crystallographic_partners"][0]["min_distance_to_dyad_angstrom"], 16.0392)
        self.assertEqual(
            t2["crystallographic_partners"][0]["closest_chain_a_contact_pair"],
            ["D:SER212:OG", "A:GLU98:OE2"],
        )
        expected_hetero = {
            "7D2V": {
                ("IOD", 501): "strip_replace_with_bulk_0_15M_NaCl",
                ("IOD", 502): "strip_replace_with_bulk_0_15M_NaCl",
                ("IOD", 503): "strip_replace_with_bulk_0_15M_NaCl",
                ("GOL", 504): "strip_replace_with_bulk_0_15M_NaCl",
                ("GOL", 505): "strip_replace_with_bulk_0_15M_NaCl",
            },
            "7D5B": {
                ("EDO", 403): "strip_and_verify_pocket_hydration",
                ("CL", 402): "strip_replace_with_bulk_0_15M_NaCl",
                ("NA", 404): "strip_default_with_retention_sensitivity_option",
            },
        }
        for pdb_id, expected in expected_hetero.items():
            actual = {
                (h["comp_id"], h["author_seq_id"]): h["recommended_policy"]
                for h in self.targets[pdb_id]["non_66f_chain_a_heteroatoms"]
            }
            self.assertEqual(actual, expected, pdb_id)
        edo = [h for h in t2["non_66f_chain_a_heteroatoms"] if h["comp_id"] == "EDO"]
        self.assertEqual(len(edo), 1)
        self.assertEqual(edo[0]["min_distance_to_66f_angstrom"], 3.2877)
        self.assertEqual(edo[0]["min_distance_to_dyad_angstrom"], 6.0628)
        self.assertEqual(edo[0]["recommended_policy"], "strip_and_verify_pocket_hydration")
        na404_partners = {
            frozenset((mc["partner1"], mc["partner2"]))
            for mc in t2["metal_coordinations"]
        }
        self.assertIn(frozenset(("A:PRO39:O", "A:NA404:NA")), na404_partners)
        self.assertIn(frozenset(("A:ARG72:O", "A:NA404:NA")), na404_partners)
        self.assertEqual(t1["chain_a_waters"]["full_occupancy_count"], 231)
        self.assertEqual(t1["chain_a_waters"]["partial_occupancy_excluded_count"], 0)
        self.assertEqual(t1["chain_a_waters"]["total_deposited"], 231)
        self.assertEqual(t2["chain_a_waters"]["full_occupancy_count"], 342)
        self.assertEqual(t2["chain_a_waters"]["partial_occupancy_excluded_count"], 13)
        self.assertEqual(t2["chain_a_waters"]["total_deposited"], 355)
        for pdb_id, target in self.targets.items():
            waters = target["chain_a_waters"]
            self.assertEqual(
                waters["total_deposited"],
                waters["full_occupancy_count"] + waters["partial_occupancy_excluded_count"],
                pdb_id,
            )
            map_target = next(t for t in self.rmaps["targets"] if t["pdb_id"] == pdb_id)
            rows = map_target["residues"]
            partial_ids = {
                r["author_seq_id"] for r in rows if r["status"] == "observed_partial_heavy"
            }
            missing_sum = sum(
                len(r["missing_heavy_atoms"]) for r in rows if r["status"] == "observed_partial_heavy"
            )
            self.assertEqual(len(partial_ids), target["partial_heavy_residue_count"], pdb_id)
            self.assertEqual(missing_sum, target["missing_heavy_atom_total"], pdb_id)
            altloc_ids = {
                r["author_seq_id"] for r in target["altloc_policy"]["residues"]
            }
            self.assertFalse(partial_ids & altloc_ids, pdb_id)

    def test_propka_apo_ile134_inversion_holo_convergence_and_wave28_attribution(self) -> None:
        self.assertTrue(self.prot["key_findings"]["bace2_apo_ile134_dyad_inversion_observed"])
        self.assertTrue(self.prot["key_findings"]["bace2_holo_all_four_states_converge_to_asp48_elevated"])
        self.assertTrue(self.prot["key_findings"]["wave28_ran_without_propka_titration"])
        self.assertEqual(self.prot["propka_diagnostic_conditions"], {
            "waters": "stripped_all",
            "non_66f_heteroatoms": "stripped_all",
            "chains": "chain_A_only_except_AA_apo_and_holo_controls_include_chain_D",
            "altlocs": "background_altlocs_forced_to_A_7D5B_varied_ILE134_THR245",
            "interpretation": "static_structure_propka_diagnostic_not_experimental_pka_or_free_energy",
        })
        rows = self.prot["propka_diagnostics"]
        self.assertEqual(len(rows), 12)
        expected = {
            ("7D2V", "A", False, False): ((32, 7.70), (228, 4.43), 32, 3.27),
            ("7D2V", "A", True, False): ((32, 8.95), (228, 5.15), 32, 3.80),
            ("7D5B", "AA", False, False): ((48, 7.54), (241, 4.53), 48, 3.01),
            ("7D5B", "AA", False, True): ((48, 7.54), (241, 4.53), 48, 3.01),
            ("7D5B", "AA", True, False): ((48, 8.74), (241, 5.28), 48, 3.46),
            ("7D5B", "AA", True, True): ((48, 8.74), (241, 5.28), 48, 3.46),
            ("7D5B", "AB", False, False): ((48, 7.53), (241, 4.52), 48, 3.01),
            ("7D5B", "AB", True, False): ((48, 8.74), (241, 5.28), 48, 3.46),
            ("7D5B", "BA", False, False): ((48, 4.50), (241, 7.49), 241, 2.99),
            ("7D5B", "BA", True, False): ((48, 8.68), (241, 5.28), 48, 3.40),
            ("7D5B", "BB", False, False): ((48, 4.50), (241, 7.49), 241, 2.99),
            ("7D5B", "BB", True, False): ((48, 8.68), (241, 5.28), 48, 3.40),
        }
        actual_conditions = set()
        for row in rows:
            key = (
                row["pdb_id"],
                row["altloc_state"],
                row["ligand_66f_present"],
                row["chain_d_present"],
            )
            actual_conditions.add(key)
            self.assertIn(key, expected)
            (a1, p1), (a2, p2), higher, delta = expected[key]
            dyad = row["catalytic_dyad"]
            self.assertEqual((dyad[0]["author_seq_id"], dyad[0]["predicted_pka"]), (a1, p1), key)
            self.assertEqual((dyad[1]["author_seq_id"], dyad[1]["predicted_pka"]), (a2, p2), key)
            self.assertEqual(row["higher_pka_aspartate_author"], higher, key)
            self.assertEqual(row["dyad_pka_delta"], delta, key)
            self.assertEqual(
                row["exposed_break_bbn_warnings"],
                ["A:SER169"] if row["pdb_id"] == "7D2V" else ["A:ASN183", "A:GLU330", "A:THR288"],
                key,
            )
        self.assertEqual(actual_conditions, set(expected))
        # Verify Chain D produces 0.00 pKa shift on both 7D5B AA control dyads
        aa_apo_no_d = next(r for r in rows if r["pdb_id"] == "7D5B" and r["altloc_state"] == "AA" and not r["ligand_66f_present"] and not r["chain_d_present"])
        aa_apo_with_d = next(r for r in rows if r["pdb_id"] == "7D5B" and r["altloc_state"] == "AA" and not r["ligand_66f_present"] and r["chain_d_present"])
        self.assertEqual(aa_apo_no_d["catalytic_dyad"], aa_apo_with_d["catalytic_dyad"])
        aa_holo_no_d = next(r for r in rows if r["pdb_id"] == "7D5B" and r["altloc_state"] == "AA" and r["ligand_66f_present"] and not r["chain_d_present"])
        aa_holo_with_d = next(r for r in rows if r["pdb_id"] == "7D5B" and r["altloc_state"] == "AA" and r["ligand_66f_present"] and r["chain_d_present"])
        self.assertEqual(aa_holo_no_d["catalytic_dyad"], aa_holo_with_d["catalytic_dyad"])
        # Verify Wave 28 pdb2pqr attribution
        w28 = self.prot["wave28_preparation_attribution"]
        self.assertIs(w28["titration_state_method_propka_passed"], False)
        self.assertIs(w28["propka_executed_in_log"], False)
        self.assertEqual(w28["rebuilt_non_oxt_heavy_atom_count"], 55)
        self.assertEqual(w28["added_oxt_count"], 1)

    def test_66f_neutral_and_protonated_variants_preserve_5r_stereo(self) -> None:
        states = {s["state_id"]: s for s in self.prot["native_ligand_66f_states"]["states"]}
        self.assertEqual(states["66F_0"]["formula"], "C17H17F2N5O3S")
        self.assertEqual(states["66F_0"]["inchikey"], "YHYKUSGACIYRML-KRWDZBQOSA-N")
        self.assertEqual(states["66F_0"]["chiral_centers_1based"], [[2, "R"]])
        self.assertEqual(states["66F_plus1"]["formula"], "C17H18F2N5O3S+")
        self.assertEqual(states["66F_plus1"]["inchikey"], "YHYKUSGACIYRML-KRWDZBQOSA-O")
        self.assertEqual(states["66F_plus1"]["chiral_centers_1based"], [[2, "R"]])
        self.assertEqual(states["66F_plus1"]["heavy_atom_count"], 28)

        matrix = self.prot["protonation_hypothesis_matrix"]
        self.assertEqual(len(matrix), 8)
        priority = [m for m in matrix if m["tier"] == "priority_charge_balanced"]
        self.assertEqual(len(priority), 3)
        self.assertEqual(
            {m["microstate_id"] for m in priority},
            {
                "D1_ASH__D2_ASP__66F_0",
                "D1_ASP__D2_ASH__66F_0",
                "D1_ASP__D2_ASP__66F_plus1",
            },
        )
        self.assertTrue(all(m["dyad_plus_ligand_net_charge"] == -1 for m in priority))
        archival = [m for m in matrix if m["tier"] == "archival_wave27_28_baseline_control"]
        self.assertEqual(len(archival), 1)
        self.assertEqual(archival[0]["microstate_id"], "D1_ASP__D2_ASP__66F_0")
        self.assertEqual(archival[0]["dyad_plus_ligand_net_charge"], -2)
        secondary = [m for m in matrix if m["tier"] == "secondary_completeness"]
        self.assertEqual(len(secondary), 4)

    def test_standalone_verifier_does_not_import_generator_and_passes_self_test(self) -> None:
        verifier_src = (REPO / "analysis" / "verify_bace_md_system_spec.py").read_text(encoding="ascii")
        tree = ast.parse(verifier_src)
        imported = set()
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                imported.update(alias.name for alias in node.names)
            elif isinstance(node, ast.ImportFrom):
                if node.module:
                    imported.add(node.module)
                imported.update(alias.name for alias in node.names)
        self.assertFalse(any("build_bace_md_system_spec" in name for name in imported))

        res = verifier.verify_dossier(REPO, DOSSIER, MANIFEST_PIN)
        self.assertTrue(res["ok"], res)
        st = verifier.run_self_test(REPO, DOSSIER)
        self.assertTrue(st["ok"], st)
        self.assertEqual(st["cases_passed"], 20)
        self.assertEqual(st["total_cases"], 20)

    def test_verifier_fails_closed_on_malformed_types(self) -> None:
        def manifest_required_paths_null(manifest):
            manifest["required_paths"] = None

        def manifest_output_non_dict(manifest):
            manifest["outputs"][0] = None

        def spec_blocking_null(spec):
            spec["blocking_reasons"] = None

        def spec_drop_first_pdb_id(spec):
            del spec["targets"][0]["pdb_id"]

        def spec_drop_bace2_pdb_id(spec):
            next(t for t in spec["targets"] if t["pdb_id"] == "7D5B").pop("pdb_id")

        def spec_target_non_dict(spec):
            spec["targets"] = [spec["targets"][0], None]

        def maps_residue_status_null(rmaps):
            target = next(t for t in rmaps["targets"] if t["pdb_id"] == "7D2V")
            target["residues"][0]["status"] = None

        def prot_matrix_null(prot):
            prot["protonation_hypothesis_matrix"] = None

        def prot_propka_diagnostics_null(prot):
            prot["propka_diagnostics"] = None

        def prot_propka_conditions_null(prot):
            prot["propka_diagnostic_conditions"] = None

        def manifest_inputs_null(manifest):
            manifest["inputs"] = None

        self._assert_mutation_rejected(
            "MANIFEST_REQUIRED_PATHS_MISMATCH",
            mutate_manifest=manifest_required_paths_null,
        )
        self._assert_mutation_rejected(
            "OUTPUT_PIN_SET_MISMATCH",
            mutate_manifest=manifest_output_non_dict,
        )
        self._assert_mutation_rejected(
            "MISSING_OWNER_REVIEW_BLOCKER",
            mutate_json={"system_spec.json": spec_blocking_null},
        )
        self._assert_mutation_rejected(
            "TARGET_ENTRY_MALFORMED",
            mutate_json={"system_spec.json": spec_drop_first_pdb_id},
        )
        self._assert_mutation_rejected(
            "TARGET_ENTRY_MALFORMED",
            mutate_json={"system_spec.json": spec_drop_bace2_pdb_id},
        )
        self._assert_mutation_rejected(
            "TARGET_SET_MISMATCH",
            mutate_json={"system_spec.json": spec_target_non_dict},
        )
        self._assert_mutation_rejected(
            "RESIDUE_MAP_MALFORMED:7D2V",
            mutate_json={"residue_maps.json": maps_residue_status_null},
        )
        self._assert_mutation_rejected(
            "PROTONATION_MATRIX_INVARIANT_MISMATCH",
            mutate_json={"protonation_audit.json": prot_matrix_null},
        )
        self._assert_mutation_rejected(
            "PROPKA_CASE_COUNT_MISMATCH",
            mutate_json={"protonation_audit.json": prot_propka_diagnostics_null},
        )
        self._assert_mutation_rejected(
            "PROPKA_CONDITIONS_MISMATCH",
            mutate_json={"protonation_audit.json": prot_propka_conditions_null},
        )
        self._assert_mutation_rejected(
            "INPUT_PIN_COUNT_MISMATCH",
            mutate_manifest=manifest_inputs_null,
        )

    def test_relocated_archive_write_and_verify(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            # Copy only pinned inputs and generator (no .git directory)
            for pin in builder.PINNED_INPUTS:
                src = REPO / pin["path"]
                dst = root / pin["path"]
                dst.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(src, dst)
            gen_dst = root / builder.script_rel
            gen_dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(REPO / builder.script_rel, gen_dst)

            relocated_artifacts = builder.build_artifacts(root)
            self.assertEqual(relocated_artifacts, self.artifacts)
            out_dir = root / builder.default_out_rel
            builder.write_dossier(out_dir, relocated_artifacts)
            ver = verifier.verify_dossier(root, out_dir, MANIFEST_PIN)
            self.assertTrue(ver["ok"], ver)

            # Mutating one pinned input byte breaks generation and verification
            w30 = root / builder.PINNED_INPUTS[1]["path"]
            w30.write_bytes(w30.read_bytes()[:-1] + b" ")
            with self.assertRaisesRegex(ValueError, "size or SHA-256 differs"):
                builder.build_artifacts(root)
            ver_bad = verifier.verify_dossier(root, out_dir, MANIFEST_PIN)
            self.assertFalse(ver_bad["ok"])
            self.assertIn("INPUT_HASH_MISMATCH:wave30_preflight", ver_bad["error_codes"])

    def test_symlink_and_cli_error_handling(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            real = root / "real.txt"
            real.write_bytes(b"ok")
            link = root / "alias.txt"
            link.symlink_to(real)
            with self.assertRaisesRegex(ValueError, "symlinked paths are not accepted"):
                builder.read_bounded(root, "alias.txt", 10)
            out = root / "out"
            out.mkdir()
            (out / ".report.md.tmp").symlink_to(real)
            with self.assertRaisesRegex(ValueError, "symlinked target or temp path rejected"):
                builder.write_dossier(out, {"report.md": b"x"})
            self.assertEqual(real.read_bytes(), b"ok")
            (out / ".report.md.tmp").unlink()
            (out / "report.md").symlink_to(real)
            with self.assertRaisesRegex(ValueError, "symlinked target or temp path rejected"):
                builder.write_dossier(out, {"report.md": b"x"})
            self.assertEqual(real.read_bytes(), b"ok")
            with self.assertRaisesRegex(ValueError, "unsafe artifact filename"):
                builder.write_dossier(out, {"../escape": b"x"})
            out_link = root / "out_link"
            out_link.symlink_to(out)
            with self.assertRaisesRegex(ValueError, "symlinked output directory not accepted"):
                builder.write_dossier(out_link, {"report.md": b"x"})
            link_dir = root / "dossier_link"
            link_dir.symlink_to(DOSSIER)
            ver = verifier.verify_dossier(REPO, link_dir, MANIFEST_PIN)
            self.assertFalse(ver["ok"])
            self.assertIn("DOSSIER_SYMLINK_FORBIDDEN", ver["error_codes"])

        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()) as err:
            rc = verifier.main(["--offline"])
        self.assertEqual(rc, 1)
        self.assertIn("--manifest-sha256 is required", err.getvalue())

        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            rc_bad = builder.main(["--write", "--check"])
        self.assertEqual(rc_bad, 1)


if __name__ == "__main__":
    unittest.main()
