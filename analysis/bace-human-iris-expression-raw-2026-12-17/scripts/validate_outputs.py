#!/usr/bin/env python3
"""Validate audit completeness, denominators, and primary download integrity."""
import csv
import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
GENES = {"BACE2", "BACE1", "PMEL", "MITF", "TYR", "TYRP1", "DCT", "MLANA",
         "RAB27A", "SLC24A5", "SLC45A2", "OCA2"}
EXPECTED_DOWNLOADS = {
    "downloads/cellxgene_iris_172f5704-8ec1-4f79-bf2c-88fdd19338eb.h5ad": (
        704151872, "dc50696b177eb47b5bc5160df69a3ab74aba60dc6a402ad6ebca0e5057c5ec4c"),
    "downloads/GSE297613_RAW.tar": (
        327731200, "2bb6eee7da899bfadfbd0dcede80419f58a823a343252ed46a95fe8c6728c490"),
    "downloads/GSE297613_CombinedIris.rds": (
        697502367, "eb4fcbe742aa413250e2153e2ab2c6569b892dd6f9cb817c194d59f874d2c404"),
}


def sha256(path):
    hasher = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            hasher.update(chunk)
    return hasher.hexdigest()


def read_stats(name):
    with (RESULTS / name).open(newline="") as handle:
        return list(csv.DictReader(handle))


def validate_stats(rows):
    groups = defaultdict(list)
    for row in rows:
        groups[(row["population"], row["donor_label"])].append(row)
        n_cells = int(row["n_cells"])
        n_detected = int(row["n_detected"])
        assert n_cells > 0 and 0 <= n_detected <= n_cells
        assert math.isclose(float(row["detection_fraction"]), n_detected / n_cells,
                            rel_tol=0, abs_tol=1e-15)
        for key in ("mean_raw_counts", "mean_cp10k", "mean_log1p_cp10k"):
            assert math.isfinite(float(row[key])) and float(row[key]) >= 0
        if n_detected:
            assert float(row["mean_log1p_cp10k_detected"]) > 0
            assert float(row["median_log1p_cp10k_detected"]) > 0
        else:
            assert row["mean_log1p_cp10k_detected"] == ""
            assert row["median_log1p_cp10k_detected"] == ""
    for group_rows in groups.values():
        assert len(group_rows) == 12
        assert {row["gene"] for row in group_rows} == GENES
    population_totals = {}
    for (population, donor), group_rows in groups.items():
        if donor != "ALL":
            population_totals[population] = population_totals.get(population, 0) + int(group_rows[0]["n_cells"])
    return groups, population_totals


def main():
    validation = {"download_integrity": {}, "tables": {}}
    for relative, (expected_size, expected_hash) in EXPECTED_DOWNLOADS.items():
        path = ROOT / relative
        actual_hash = sha256(path)
        assert path.stat().st_size == expected_size
        assert actual_hash == expected_hash
        validation["download_integrity"][relative] = {
            "bytes": expected_size, "sha256": actual_hash, "valid": True,
        }

    configs = [
        ("cellxgene", "cellxgene_population_gene_stats.csv", "cellxgene_donor_population_gene_stats.csv",
         "cellxgene_iris_audit_summary.json", "n_cells"),
        ("geo", "geo_population_gene_stats.csv", "geo_donor_population_gene_stats.csv",
         "geo_adult_iris_audit_summary.json", "n_annotated_cells"),
    ]
    for label, population_file, donor_file, summary_file, total_key in configs:
        population_rows = read_stats(population_file)
        donor_rows = read_stats(donor_file)
        all_rows = population_rows + donor_rows
        groups, donor_totals = validate_stats(all_rows)
        summary = json.loads((RESULTS / summary_file).read_text())
        population_counts = {population: int(next(row["n_cells"] for row in population_rows
                                                   if row["population"] == population))
                             for population in {row["population"] for row in population_rows}}
        assert population_counts == summary["population_cell_counts"]
        assert donor_totals == population_counts
        assert sum(population_counts.values()) == summary[total_key]
        validation["tables"][label] = {
            "population_rows": len(population_rows),
            "donor_rows": len(donor_rows),
            "population_cell_counts": population_counts,
            "complete_12_gene_groups": len(groups),
            "valid": True,
        }
    cellxgene_summary = json.loads((RESULTS / "cellxgene_iris_audit_summary.json").read_text())
    geo_summary = json.loads((RESULTS / "geo_adult_iris_audit_summary.json").read_text())
    assert cellxgene_summary["feature_mapping"] == geo_summary["feature_mapping"]
    with (RESULTS / "geo_adult_cell_annotations.csv").open(newline="") as handle:
        annotations = list(csv.DictReader(handle))
    assert len(annotations) == geo_summary["n_annotated_cells"] == 4590
    annotation_counts = Counter(row["population"] for row in annotations)
    assert dict(annotation_counts) == geo_summary["population_cell_counts"]
    assert len({row["full_barcode"] for row in annotations}) == 4590
    assert all(row["population"] in geo_summary["population_cell_counts"] for row in annotations)
    validation["geo_annotations"] = {
        "rows": len(annotations), "unique_barcodes": 4590,
        "population_counts": dict(annotation_counts), "valid": True,
    }
    validation["feature_mapping_identical_across_tracks"] = True
    validation["status"] = "PASS"
    destination = RESULTS / "validation.json"
    destination.write_text(json.dumps(validation, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"status": "PASS", "destination": str(destination),
                      "tables": validation["tables"]}))


if __name__ == "__main__":
    main()
