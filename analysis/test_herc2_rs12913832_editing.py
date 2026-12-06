"""Unit tests for the HERC2 rs12913832 base-editing & CRISPRi sequence audit."""
from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

ANALYSIS_DIR = Path(__file__).resolve().parent
if str(ANALYSIS_DIR) not in sys.path:
    sys.path.insert(0, str(ANALYSIS_DIR))

import audit_herc2_rs12913832_editing as mod


class Herc2EditingAuditTests(unittest.TestCase):
    def _synthetic_locus(self, center_window: str) -> dict:
        # Build a 201-bp sequence with center_window centered on index 100
        assert len(center_window) % 2 == 1
        half = len(center_window) // 2
        pad_l = "C" * (100 - half)
        pad_r = "T" * (100 - half)
        seq = pad_l + center_window + pad_r
        assert len(seq) == 201 and seq[100] == "A"
        return {
            "rsid": "rs12913832",
            "assembly": "GRCh38",
            "chromosome": "15",
            "position_1based": 28120472,
            "window_start_1based": 28120372,
            "window_end_1based": 28120572,
            "target_index_0based": 100,
            "reference_allele_plus_strand": "A",
            "blue_associated_allele_plus_strand": "G",
            "sequence_plus_strand_ref_A": seq,
            "sequence_plus_strand_alt_G": seq[:100] + "G" + seq[101:],
        }

    def test_revcomp_and_pam_classification(self) -> None:
        self.assertEqual(mod.revcomp("ACGTT"), "AACGT")
        self.assertEqual(mod.classify_pam("AGG"), "SpCas9-NGG")
        self.assertEqual(mod.classify_pam("AGC"), "SpG-NGN")
        self.assertEqual(mod.classify_pam("CAA"), "SpRY-NRN")
        self.assertEqual(mod.classify_pam("TTT"), "SpRY-NYN")

    def test_aaa_homopolymer_flags_bystanders_and_spry_nyn_tradeoff(self) -> None:
        # Real GRCh38 61-bp core around rs12913832: ...CATTAA[A]TGTC... (target is 3'-most A of AAA)
        core = "GAGGCGAGGCCAGTTTCATTTGAGCATTAAATGTCAAGTTCTGCACGCTATCATCATCAGG"
        locus = self._synthetic_locus(core)
        abe = mod.audit_abe_candidates(locus)
        self.assertEqual(len(abe), 5)  # positions 4, 5, 6, 7, 8
        by_pos = {r["target_pos_1based"]: r for r in abe}
        # Zero canonical SpCas9-NGG PAMs
        self.assertEqual(sum(1 for r in abe if r["pam_class"] == "SpCas9-NGG"), 0)
        # Sole SpG-NGN guide (pos 6, CGC) carries bystander A's in both ABE8e and Y149V
        self.assertEqual(by_pos[6]["pam_class"], "SpG-NGN")
        self.assertFalse(by_pos[6]["clean_intended_only_abe8e"])
        self.assertFalse(by_pos[6]["clean_intended_only_y149v"])
        # Bystander-clean windows exist only at SpRY-NYN PAMs (pos 4 CTA for ABE8e; pos 5 GCT for Y149V)
        self.assertTrue(by_pos[4]["clean_intended_only_abe8e"])
        self.assertEqual(by_pos[4]["pam_class"], "SpRY-NYN")
        self.assertTrue(by_pos[5]["clean_intended_only_y149v"])
        self.assertFalse(by_pos[5]["clean_intended_only_abe8e"])
        self.assertEqual(by_pos[5]["pam_class"], "SpRY-NYN")

    def test_cbe_reversal_on_g_allele_identifies_clean_window(self) -> None:
        core = "GAGGCGAGGCCAGTTTCATTTGAGCATTAAATGTCAAGTTCTGCACGCTATCATCATCAGG"
        locus = self._synthetic_locus(core)
        cbe = mod.audit_cbe_reversal_candidates(locus)
        self.assertEqual(len(cbe), 5)
        self.assertTrue(any(r["clean_intended_only_ye1"] for r in cbe))

    def test_cli_offline_from_cache_writes_verified_receipt(self) -> None:
        core = "GAGGCGAGGCCAGTTTCATTTGAGCATTAAATGTCAAGTTCTGCACGCTATCATCATCAGG"
        locus = self._synthetic_locus(core)
        with tempfile.TemporaryDirectory() as tmp:
            cache = Path(tmp) / "cache.json"
            out = Path(tmp) / "out"
            cache.write_text(json.dumps(locus), encoding="utf-8")
            rc = mod.main(["--cache", str(cache), "--out", str(out)])
            self.assertEqual(rc, 0)
            receipt = json.loads((out / "receipt.json").read_text(encoding="utf-8"))
            self.assertEqual(len(receipt["outputs"]), 7)
            for fname, meta in receipt["outputs"].items():
                p = out / fname
                self.assertTrue(p.is_file(), fname)
                self.assertEqual(p.stat().st_size, meta["bytes"])
                self.assertEqual(mod.digest(p), meta["sha256"])


if __name__ == "__main__":
    unittest.main()
