#!/usr/bin/env python3
"""Read-only verification tests for the 2026-12-06 chemistry and RCSB structure follow-up."""
from __future__ import annotations

import csv
import hashlib
import json
import unittest
from pathlib import Path

ANALYSIS_DIR = Path(__file__).resolve().parent
RUN_DIR = ANALYSIS_DIR / "melanin-chemistry-followup-2026-12-06"
SCRIPT_PATH = ANALYSIS_DIR / "run_melanin_chemistry_followup.py"
BINDING_IDENTITIES = ANALYSIS_DIR / "binding-benchmark-run-2026-10-17" / "identities.csv"


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


class MelaninChemistryFollowupTest(unittest.TestCase):
    def test_receipt_hashes_and_guardrails(self) -> None:
        receipt = json.loads((RUN_DIR / "receipt.json").read_text(encoding="utf-8"))
        self.assertEqual(receipt["script_sha256"], sha256_file(SCRIPT_PATH))
        self.assertEqual(receipt["binding_reference_identities_sha256"], sha256_file(BINDING_IDENTITIES))
        self.assertFalse(receipt["docking_scores_generated"])
        self.assertFalse(receipt["affinity_predicted"])
        self.assertFalse(receipt["biological_efficacy_established"])
        self.assertFalse(receipt["human_intervention_authorized"])
        for filename, meta in receipt["outputs"].items():
            fpath = RUN_DIR / filename
            self.assertTrue(fpath.is_file(), f"Missing output {filename}")
            self.assertEqual(fpath.stat().st_size, meta["bytes"], f"Size mismatch {filename}")
            self.assertEqual(sha256_file(fpath), meta["sha256"], f"SHA-256 mismatch {filename}")

    def test_structure_readiness_and_pocket_invariants(self) -> None:
        sr = json.loads((RUN_DIR / "structure_readiness.json").read_text(encoding="utf-8"))
        self.assertFalse(sr["docking_scores_generated"])
        self.assertFalse(sr["human_intervention_authorized"])
        by_gene = {t["gene"]: t for t in sr["targets"]}
        self.assertFalse(by_gene["TYR"]["direct_iris_docking_ready"])
        self.assertIn("7RK7", by_gene["TYR"]["structure_readiness_status"])
        self.assertEqual(by_gene["OCA2"]["rcsb_total_entries"], 0)
        self.assertFalse(by_gene["OCA2"]["direct_iris_docking_ready"])
        mc1r_ids = {e["pdb_id"] for e in by_gene["MC1R"]["audited_entries"]}
        self.assertTrue({"7F4H", "7F4I", "9K3P"}.issubset(mc1r_ids))

        pockets = json.loads((RUN_DIR / "pocket_contacts.json").read_text(encoding="utf-8"))["pockets"]
        p_by_id = {p["pdb_id"]: p for p in pockets}
        self.assertGreater(p_by_id["7F4H"]["n_contact_residues"], 10)
        self.assertGreater(p_by_id["7F4I"]["n_contact_residues"], 10)
        self.assertEqual(p_by_id["9K3P"]["ligand_heavy_atoms"], 0)
        self.assertGreater(p_by_id["5M8Q"]["n_contact_residues"], 3)
        self.assertGreater(p_by_id["1T46"]["n_contact_residues"], 10)
        self.assertGreater(p_by_id["5XPR"]["n_contact_residues"], 10)

    def test_descriptors_nonapeptide_fix_and_binding_coverage(self) -> None:
        with (RUN_DIR / "extended_descriptors.csv").open(encoding="utf-8", newline="") as fh:
            drows = list(csv.DictReader(fh))
        self.assertEqual(len(drows), 22)
        by_id = {r["id"]: r for r in drows}
        # Free N-terminus nonapeptide-1 MW (~1206.5 Da, fixing prior 1248.6 Da Ac approximation)
        nona_mw = float(by_id["nonapeptide_1_free_nterm"]["mw"])
        self.assertGreater(nona_mw, 1200.0)
        self.assertLess(nona_mw, 1212.0)
        # Prodrug HBD reduction check
        self.assertEqual(int(by_id["thiamidol_diacetate"]["delta_hbd_vs_parent"]), -2)
        self.assertEqual(int(by_id["kt939_diacetate"]["delta_hbd_vs_parent"]), -2)
        self.assertEqual(by_id["thiamidol_cationic_amide"]["likely_cationic_ph74_melanin_flag"], "True")

        with (RUN_DIR / "melanin_binding_coverage.csv").open(encoding="utf-8", newline="") as fh:
            crows = list(csv.DictReader(fh))
        self.assertEqual(len(crows), 22 * 11)
        for row in crows:
            self.assertEqual(row["affinity_predicted"], "False")
            for col in ("morgan_r2_tanimoto", "morgan_chiral_tanimoto", "rdkit_path_tanimoto"):
                val = float(row[col])
                self.assertGreaterEqual(val, 0.0)
                self.assertLessEqual(val, 1.0)

    def test_virtual_cell_extension_guardrails(self) -> None:
        vc = json.loads((RUN_DIR / "virtual_cell_extension_requests.json").read_text(encoding="utf-8"))
        self.assertTrue(vc["does_not_modify_settlement_007_pins"])
        self.assertEqual(vc["evidence_tier_ceiling"], "in_silico_or_synthetic_only")
        self.assertFalse(vc["confirmatory_claim_allowed"])
        self.assertFalse(vc["human_intervention_authorized"])
        self.assertEqual(vc["scientific_review"], "not_established_by_this_tool")
        self.assertIn("MC1R", vc["extended_signaling_gene_panel"])
        self.assertIn("EDNRB", vc["extended_signaling_gene_panel"])


if __name__ == "__main__":
    unittest.main()
