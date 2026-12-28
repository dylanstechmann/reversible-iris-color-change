import contextlib
import io
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import gemmi

from analysis import audit_bace_md_readiness as preflight


REPO = Path(__file__).resolve().parents[1]


class BaceMdReadinessTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.report = preflight.build_report(REPO)
        cls.targets = {target["pdb_id"]: target for target in cls.report["targets"]}
        cls.bace2_cif = (REPO / preflight.RAW_CIF_DIR / "7D5B.cif").read_bytes()

    def test_snapshot_is_byte_reproducible_and_blocked(self):
        self.assertEqual(preflight.wave29.json_bytes(self.report), (REPO / preflight.SNAPSHOT).read_bytes())
        self.assertEqual(self.report["status"], "blocked")
        self.assertIs(self.report["gpu_launch_allowed"], False)
        self.assertIs(self.report["in_silico_only"], True)
        control = self.report["archived_control"]
        self.assertEqual(control["structural_blocker_count"], 19)
        self.assertIs(control["native_gate_cleared"], False)
        self.assertIs(control["candidate_promotion_allowed"], False)
        self.assertEqual(self.report["execution"], {
            "colab_jobs_launched": 0, "compute_units_consumed": 0, "trajectories_generated": 0,
        })

    def test_dyads_use_distinct_target_specific_numbering(self):
        expected = {"7D2V": [(32, 55, 93), (228, 251, 289)],
                    "7D5B": [(48, 36, 110), (241, 229, 303)]}
        for pdb_id, triplets in expected.items():
            with self.subTest(pdb_id=pdb_id):
                self.assertEqual([
                    (row["author_seq_id"], row["label_seq_id"], row["uniprot_position"])
                    for row in self.targets[pdb_id]["catalytic_aspartates"]
                ], triplets)

    def test_internal_breaks_are_not_merged_with_termini(self):
        expected = {"7D2V": (379, [("n_terminal", -22, -6), ("internal", 157, 168), ("c_terminal", 386, 393)]),
                    "7D5B": (369, [("internal", 176, 182), ("internal", 286, 287),
                                   ("internal", 323, 329), ("c_terminal", 398, 398)])}
        for pdb_id, (observed, ranges) in expected.items():
            with self.subTest(pdb_id=pdb_id):
                target = self.targets[pdb_id]
                self.assertEqual(target["observed_ca_count"], observed)
                self.assertEqual([(r["kind"], r["author_start"], r["author_end"])
                                  for r in target["unobserved_residue_ranges"]], ranges)
                self.assertEqual(sum(r["residue_count"] for r in target["unobserved_residue_ranges"]),
                                 target["construct_residue_count"] - observed)

    def test_same_length_but_disagreeing_reference_is_rejected(self):
        prefix, tag, ref = self.bace2_cif.partition(b"\n_struct_ref.pdbx_seq_one_letter_code ")
        self.assertTrue(tag)
        changed = prefix + tag + ref.replace(b";ANFLAMVDNLQGDSGRGYY", b";VNFLAMVDNLQGDSGRGYY", 1)
        self.assertNotEqual(changed, self.bace2_cif)
        with self.assertRaisesRegex(ValueError, "sequence-verified contiguous UniProt alignment"):
            preflight.inspect_deposition(changed, "7D5B")

    def test_alignment_position_drift_is_rejected_even_when_sequence_matches(self):
        for tags, changes in (
            (["db_align_beg", "db_align_end"], ("76", "461")),
            (["pdbx_auth_seq_align_beg", "pdbx_auth_seq_align_end"], ("14", "399")),
        ):
            with self.subTest(tags=tags):
                doc = gemmi.cif.read_string(self.bace2_cif)
                rows = doc.sole_block().find("_struct_ref_seq.", ["pdbx_strand_id", *tags])
                row = next(row for row in rows if row[0] == "A")
                row[1], row[2] = changes
                with self.assertRaisesRegex(ValueError, "sequence-verified contiguous UniProt alignment"):
                    preflight.inspect_deposition(doc.as_string().encode("utf-8"), "7D5B")

    def test_catalytic_oxygen_atoms_must_share_an_alternate(self):
        doc = gemmi.cif.read_string(self.bace2_cif)
        rows = doc.sole_block().find(
            "_atom_site.", ["label_asym_id", "auth_seq_id", "label_atom_id", "label_alt_id"],
        )
        oxygens = {row[2]: row for row in rows if row[0] == "A" and row[1] == "48" and row[2] in {"OD1", "OD2"}}
        oxygens["OD1"][3] = "A"
        oxygens["OD2"][3] = "A"
        preflight.inspect_deposition(doc.as_string().encode("utf-8"), "7D5B")
        for alt in ("B", "?"):
            with self.subTest(alt=alt):
                oxygens["OD2"][3] = alt
                with self.assertRaisesRegex(ValueError, "catalytic ASP 48 has no compatible observed atom set"):
                    preflight.inspect_deposition(doc.as_string().encode("utf-8"), "7D5B")

    def test_missing_table_disagreement_is_rejected(self):
        changed = self.bace2_cif.replace(b"1  1 Y 1 A PRO 176 ? A PRO 164", b"1  2 Y 1 A PRO 176 ? A PRO 164", 1)
        self.assertNotEqual(changed, self.bace2_cif)
        with self.assertRaisesRegex(ValueError, "unobserved residues disagree"):
            preflight.inspect_deposition(changed, "7D5B")

    def test_replaced_upstream_receipt_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            dossier = root / preflight.wave29.DEFAULT_DOSSIER_REL
            dossier.mkdir(parents=True)
            (dossier / "receipt.json").write_text("{}\n", encoding="ascii")
            with self.assertRaisesRegex(ValueError, "Wave 29 receipt differs from the trusted pin"):
                preflight.build_report(root)

    def test_relocated_archive_runs_and_changed_pinned_bytes_are_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            preflight.stage_wave29(REPO, root)
            self.assertFalse((root / ".git").exists())
            self.assertEqual(preflight.build_report(root), self.report)

            dossier = root / preflight.wave29.DEFAULT_DOSSIER_REL
            for path in (
                dossier / "audit.json",
                root / "analysis" / "bace-receptor-state-policy-run-2026-12-16" / "blockers.json",
            ):
                with self.subTest(path=path.name):
                    data = path.read_bytes()
                    self.assertTrue(data.endswith(b"\n"))
                    path.write_bytes(data[:-1] + b" ")
                    try:
                        with self.assertRaisesRegex(ValueError, "does not match the Wave 29 size or digest pin"):
                            preflight.build_report(root)
                    finally:
                        path.write_bytes(data)
            (dossier / "extra.txt").touch()
            with self.assertRaisesRegex(ValueError, "differ from the pinned receipt inventory"):
                preflight.build_report(root)

    def test_archive_reads_are_bounded_and_do_not_follow_symlinks(self):
        with tempfile.TemporaryDirectory() as tmp:
            parent = Path(tmp)
            root = parent / "archive"
            root.mkdir()
            (root / "valid.txt").write_bytes(b"test")
            (root / "directory").mkdir()
            (root / "alias.txt").symlink_to(root / "valid.txt")
            (parent / "outside.txt").write_bytes(b"test")
            (root / "outside-alias.txt").symlink_to(parent / "outside.txt")
            self.assertEqual(preflight.read_bounded(root, "valid.txt", 4), b"test")
            for name, limit, error in (
                ("valid.txt", 3, "exceeds its byte limit"),
                ("directory", 4, "expected a regular file"),
                ("alias.txt", 4, "symlinked paths are not accepted"),
                ("outside-alias.txt", 4, "escapes confinement root"),
            ):
                with self.subTest(name=name), self.assertRaisesRegex(ValueError, error):
                    preflight.read_bounded(root, name, limit)

    def test_cli_distinguishes_verified_no_go_from_verification_error(self):
        with patch.object(preflight, "build_report", return_value=self.report):
            with contextlib.redirect_stdout(io.StringIO()) as out:
                self.assertEqual(preflight.main(["--require-ready"]), 2)
            self.assertEqual(json.loads(out.getvalue()), self.report)
            with tempfile.TemporaryDirectory() as tmp:
                snapshot = Path(tmp) / preflight.SNAPSHOT
                snapshot.parent.mkdir(parents=True)
                snapshot.write_text('{"gpu_launch_allowed": true}\n', encoding="ascii")
                with contextlib.redirect_stdout(io.StringIO()) as out, contextlib.redirect_stderr(io.StringIO()) as err:
                    self.assertEqual(preflight.main(["--check", "--repo-root", tmp]), 1)
                self.assertEqual(out.getvalue(), "")
                self.assertIn("snapshot differs", err.getvalue())

    def test_cli_usage_error_does_not_return_the_verified_no_go_code(self):
        with patch.object(preflight, "build_report") as report:
            with contextlib.redirect_stdout(io.StringIO()) as out, contextlib.redirect_stderr(io.StringIO()) as err:
                self.assertEqual(preflight.main(["--check", "--require-ready"]), 1)
            report.assert_not_called()
        self.assertEqual(out.getvalue(), "")
        self.assertIn("usage:", err.getvalue())


if __name__ == "__main__":
    unittest.main()
