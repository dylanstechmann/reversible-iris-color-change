#!/usr/bin/env python3
"""Inspect CELLxGENE iris labels and raw-value encoding, read-only."""
import json
import sys
from collections import Counter

import h5py
import numpy as np


def strings(dataset):
    return np.asarray(dataset.asstr()[:], dtype=str)


def main():
    path = sys.argv[1]
    with h5py.File(path, "r") as handle:
        report = {"categoricals": {}, "x_data_preview": handle["X/data"][:20].tolist(),
                  "raw_x_data_preview": handle["raw/X/data"][:20].tolist()}
        for field in ("author_cell_type", "cell_type", "donor_id", "development_stage",
                      "assay", "disease", "sex", "suspension_type", "library_uuid"):
            group = handle[f"obs/{field}"]
            categories = strings(group["categories"])
            codes = group["codes"][:]
            counts = Counter(codes.tolist())
            report["categoricals"][field] = [
                {"code": index, "label": label, "cells": int(counts.get(index, 0))}
                for index, label in enumerate(categories)
            ]
            report["categoricals"][field].append(
                {"code": -1, "label": "<missing>", "cells": int(counts.get(-1, 0))}
            )
        for field in ("_index", "feature_name"):
            node = handle[f"raw/var/{field}"]
            if isinstance(node, h5py.Group):
                values = strings(node["categories"])
                report[f"raw_var_{field}_preview"] = values[:20].tolist()
            else:
                report[f"raw_var_{field}_preview"] = strings(node)[:20].tolist()
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
