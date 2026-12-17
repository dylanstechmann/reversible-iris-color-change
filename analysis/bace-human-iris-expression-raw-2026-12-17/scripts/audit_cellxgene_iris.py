#!/usr/bin/env python3
"""Audit the normal CELLxGENE iris raw counts by author population and donor."""
import csv
import json
import sys
from pathlib import Path

import h5py
import numpy as np
from scipy.sparse import csr_matrix

GENES = ["BACE2", "BACE1", "PMEL", "MITF", "TYR", "TYRP1", "DCT", "MLANA",
         "RAB27A", "SLC24A5", "SLC45A2", "OCA2"]
AGES = {
    "sanes2022_Hu0235": "30",
    "sanes2022_Hu0220": "47",
    "sanes2022_Hu0218": "65",
    "sanes2022_Hu0216": "66",
    "pooled [sanes2022_Hu0216,sanes2022_Hu0218]": "66;65 (pooled)",
    "pooled [sanes2022_Hu0220,sanes2022_Hu0235]": "47;30 (pooled)",
}
POPULATION_DESCRIPTIONS = {
    "Uveal_Melanocyte": "uveal melanocyte (atlas annotation; iris stromal pigment population)",
    "Iris_APE": "anterior iris pigment epithelium",
    "Iris_PPE": "posterior iris pigment epithelium",
    "Macrophage": "macrophage (clump/melanophage not separately resolved)",
    "Vasc_Endo": "vascular endothelial",
    "Iris_Fibro": "fibroblast",
    "Lymphocyte": "lymphocyte",
    "Iris_Sphincter": "iris sphincter smooth muscle",
    "Schwann": "Schwann cell",
}
FIELDS = [
    "source", "dataset_id", "scope", "population", "population_description",
    "cell_type_ontology", "donor_label", "donor_resolution", "age", "assay",
    "suspension_type", "n_cells", "n_detected", "detection_fraction", "gene",
    "ensembl_ids", "mean_raw_counts", "mean_cp10k", "mean_log1p_cp10k",
    "mean_log1p_cp10k_detected", "median_log1p_cp10k_detected",
]


def categorical(handle, field):
    group = handle[f"obs/{field}"]
    categories = np.asarray(group["categories"].asstr()[:], dtype=str)
    codes = group["codes"][:]
    labels = np.full(len(codes), "<missing>", dtype=object)
    valid = codes >= 0
    labels[valid] = categories[codes[valid]]
    return labels


def stats_rows(mask, counts, cp10k, lognorm, genes, ensembl, base):
    n_cells = int(mask.sum())
    rows = []
    for index, gene in enumerate(genes):
        raw = counts[mask, index].astype(np.float64)
        detected = raw > 0
        n_detected = int(detected.sum())
        log_values = lognorm[mask, index]
        detected_log = log_values[detected]
        rows.append({
            **base,
            "n_cells": n_cells,
            "n_detected": n_detected,
            "detection_fraction": n_detected / n_cells if n_cells else None,
            "gene": gene,
            "ensembl_ids": ensembl[gene],
            "mean_raw_counts": float(raw.mean()) if n_cells else None,
            "mean_cp10k": float(cp10k[mask, index].mean()) if n_cells else None,
            "mean_log1p_cp10k": float(log_values.mean()) if n_cells else None,
            "mean_log1p_cp10k_detected": float(detected_log.mean()) if n_detected else None,
            "median_log1p_cp10k_detected": float(np.median(detected_log)) if n_detected else None,
        })
    return rows


def write_csv(path, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)


def main():
    source = Path(sys.argv[1]).resolve()
    output_dir = Path(sys.argv[2]).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    with h5py.File(source, "r") as handle:
        author = categorical(handle, "author_cell_type")
        ontology = categorical(handle, "cell_type")
        donor = categorical(handle, "donor_id")
        n_cells = len(author)
        var_group = handle["raw/var/feature_name"]
        symbols = np.asarray(var_group["categories"].asstr()[:], dtype=str)
        symbol_codes = var_group["codes"][:]
        ensembl_ids = np.asarray(handle["raw/var/_index"].asstr()[:], dtype=str)
        gene_columns = {}
        ensembl = {}
        for gene in GENES:
            matches = np.flatnonzero(symbols == gene)
            if len(matches) != 1:
                raise RuntimeError(f"Expected one feature-name category for {gene}; got {len(matches)}")
            columns = np.flatnonzero(symbol_codes == matches[0])
            if not len(columns):
                raise RuntimeError(f"No matrix feature found for {gene}")
            gene_columns[gene] = columns
            ensembl[gene] = ";".join(ensembl_ids[columns])
        raw = csr_matrix((
            handle["raw/X/data"][:],
            handle["raw/X/indices"][:],
            handle["raw/X/indptr"][:],
        ), shape=(n_cells, len(ensembl_ids)))
        totals = np.asarray(raw.sum(axis=1)).ravel().astype(np.float64)
        if np.any(totals <= 0):
            raise RuntimeError("Cells with zero total counts require explicit handling")
        counts = np.empty((n_cells, len(GENES)), dtype=np.float64)
        csc = raw.tocsc()
        for index, gene in enumerate(GENES):
            columns = gene_columns[gene]
            values = csc[:, columns].sum(axis=1)
            counts[:, index] = np.asarray(values).ravel()
        if np.any(counts < 0) or np.any(counts != np.floor(counts)):
            raise RuntimeError("Target values are not nonnegative raw counts")
        cp10k = counts * (10000.0 / totals[:, None])
        lognorm = np.log1p(cp10k)

    common = {
        "source": "CELLxGENE normal human iris",
        "dataset_id": "9a281de7-cee5-4e80-8584-1929f46f152f",
        "assay": "10x 3' v3",
        "suspension_type": "nucleus",
    }
    population_rows = []
    donor_rows = []
    for population in POPULATION_DESCRIPTIONS:
        pop_mask = author == population
        ontology_labels = sorted(set(ontology[pop_mask]))
        base = {
            **common,
            "scope": "population",
            "population": population,
            "population_description": POPULATION_DESCRIPTIONS[population],
            "cell_type_ontology": ";".join(ontology_labels),
            "donor_label": "ALL",
            "donor_resolution": "four individual donors plus two pooled donor mixtures",
            "age": "30;47;65;66 and pooled adult",
        }
        population_rows.extend(stats_rows(pop_mask, counts, cp10k, lognorm, GENES, ensembl, base))
        for donor_label in sorted(set(donor[pop_mask])):
            mask = pop_mask & (donor == donor_label)
            resolution = "pooled" if donor_label.startswith("pooled") else "individual"
            donor_base = {
                **base,
                "scope": "donor_population",
                "donor_label": donor_label,
                "donor_resolution": resolution,
                "age": AGES[donor_label],
            }
            donor_rows.extend(stats_rows(mask, counts, cp10k, lognorm, GENES, ensembl, donor_base))

    write_csv(output_dir / "cellxgene_population_gene_stats.csv", population_rows)
    write_csv(output_dir / "cellxgene_donor_population_gene_stats.csv", donor_rows)

    heterogeneity = {}
    for gene in GENES:
        rows = [row for row in donor_rows
                if row["population"] == "Uveal_Melanocyte"
                and row["donor_resolution"] == "individual" and row["gene"] == gene]
        heterogeneity[gene] = {
            "n_individual_donors": len(rows),
            "donor_cell_counts": {row["donor_label"]: row["n_cells"] for row in rows},
            "donors_with_any_detection": sum(row["n_detected"] > 0 for row in rows),
            "detection_fraction_min": min(row["detection_fraction"] for row in rows),
            "detection_fraction_max": max(row["detection_fraction"] for row in rows),
            "detection_fraction_range": max(row["detection_fraction"] for row in rows) - min(row["detection_fraction"] for row in rows),
            "mean_log1p_cp10k_min": min(row["mean_log1p_cp10k"] for row in rows),
            "mean_log1p_cp10k_max": max(row["mean_log1p_cp10k"] for row in rows),
        }
    summary = {
        "source": common["source"],
        "dataset_id": common["dataset_id"],
        "dataset_version_id": "172f5704-8ec1-4f79-bf2c-88fdd19338eb",
        "collection_id": "63d03351-06be-478e-a0db-f7a653b6b19b",
        "source_url": "https://cellxgene.cziscience.com/collections/63d03351-06be-478e-a0db-f7a653b6b19b",
        "download_url": "https://datasets.cellxgene.cziscience.com/172f5704-8ec1-4f79-bf2c-88fdd19338eb.h5ad",
        "organism": "Homo sapiens",
        "disease": "normal",
        "assay": common["assay"],
        "suspension_type": common["suspension_type"],
        "n_cells": n_cells,
        "n_individual_donors": 4,
        "individual_donor_labels": [key for key in AGES if not key.startswith("pooled")],
        "pooled_donor_labels": [key for key in AGES if key.startswith("pooled")],
        "population_cell_counts": {label: int((author == label).sum()) for label in POPULATION_DESCRIPTIONS},
        "donor_label_cell_counts": {label: int((donor == label).sum()) for label in AGES},
        "feature_mapping": ensembl,
        "normalization": "CP10K_gene = raw_gene_count / sum(raw_counts_all_59413_features) * 10000; log1p(CP10K) uses natural log",
        "detection": "raw gene count > 0; zeros include sampling/dropout and cannot establish absence of biology",
        "clump_melanophage_limitation": "No separate clump or melanophage annotation is present; only Macrophage is quantified.",
        "uveal_melanocyte_donor_heterogeneity": heterogeneity,
        "outputs": [
            "cellxgene_population_gene_stats.csv",
            "cellxgene_donor_population_gene_stats.csv",
        ],
    }
    (output_dir / "cellxgene_iris_audit_summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "n_cells": n_cells,
        "population_rows": len(population_rows),
        "donor_rows": len(donor_rows),
        "output_dir": str(output_dir),
    }))


if __name__ == "__main__":
    main()
