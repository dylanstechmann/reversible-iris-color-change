"""Unit tests for the GSE199013 anterior-stroma selectivity & ocular esterase scan."""
from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

ANALYSIS_DIR = Path(__file__).resolve().parent
if str(ANALYSIS_DIR) not in sys.path:
    sys.path.insert(0, str(ANALYSIS_DIR))

import scan_iris_anterior_selectivity as mod


class IrisAnteriorSelectivityTests(unittest.TestCase):
    def _build_synthetic_h5ad(self, path: Path) -> None:
        cts = (
            ["Uveal_Melanocyte"] * 20
            + ["Iris_PPE"] * 20
            + ["Iris_APE"] * 10
            + ["Iris_Fibro"] * 10
            + ["Iris_Sphincter"] * 10
            + ["Schwann"] * 5
            + ["Macrophage"] * 5
            + ["Lymphocyte"] * 5
            + ["Vasc_Endo"] * 10
        )
        genes = ["TYR", "OCA2", "HERC2", "EDNRB", "CES1", "CES2", "ESD", "STRICT_ANT", "VASC_SHARED", "UBIQ"]
        X = np.zeros((len(cts), len(genes)), dtype=np.float32)
        for i, ct in enumerate(cts):
            if ct == "Uveal_Melanocyte":
                X[i, [0, 1, 2, 3, 6, 7, 8, 9]] = 2.0
                if i < 10:
                    X[i, 4] = 1.0  # 50% CES1
            elif ct == "Iris_PPE":
                X[i, [0, 1, 2, 6, 9]] = 2.0
            elif ct == "Vasc_Endo":
                X[i, [3, 8, 9]] = 2.0  # EDNRB and VASC_SHARED expressed in Vasc_Endo
            else:
                X[i, 9] = 1.0
        adata = ad.AnnData(
            X=sp.csr_matrix(X),
            obs=pd.DataFrame({"author_cell_type": cts, "is_primary_data": True}),
            var=pd.DataFrame({"feature_name": genes, "feature_biotype": ["protein_coding"] * len(genes)}),
        )
        adata.write_h5ad(path)

    def test_strict_filter_separates_anterior_only_from_vascular_shared(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            h5 = Path(tmp) / "syn.h5ad"
            out = Path(tmp) / "out"
            self._build_synthetic_h5ad(h5)
            rc = mod.main(["--h5ad", str(h5), "--anchor-csv", str(Path(tmp) / "none.csv"), "--out", str(out), "--skip-h5ad-hash"])
            self.assertEqual(rc, 0)
            summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
            self.assertIn("STRICT_ANT", summary["top_10_strict_genes"])
            self.assertNotIn("VASC_SHARED", summary["top_10_strict_genes"])
            self.assertNotIn("EDNRB", summary["top_10_strict_genes"])
            receipt = json.loads((out / "receipt.json").read_text(encoding="utf-8"))
            self.assertEqual(len(receipt["outputs"]), 7)
            for fname, meta in receipt["outputs"].items():
                p = out / fname
                self.assertEqual(p.stat().st_size, meta["bytes"])
                self.assertEqual(mod.digest_stream(p), meta["sha256"])


if __name__ == "__main__":
    unittest.main()
