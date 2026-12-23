#!/usr/bin/env python3
"""Audit GSE297613 native adult iris using the authors' Seurat annotations."""
import csv
import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from scipy.io import mmread

from inspect_rds_slots import attributes, pairlist, rstrings
import rdata

GENES = ["BACE2", "BACE1", "PMEL", "MITF", "TYR", "TYRP1", "DCT", "MLANA",
         "RAB27A", "SLC24A5", "SLC45A2", "OCA2"]
DONORS = {
    "I91": {"prefix": "IRIS91L", "gsm": "GSM8995753", "age": "74"},
    "I92": {"prefix": "IRIS92", "gsm": "GSM8995754", "age": "50"},
    "I94": {"prefix": "IRIS94", "gsm": "GSM8995755", "age": "64"},
}
POPULATION_DESCRIPTIONS = {
    "M-Str": "adult anterior stromal melanocyte (authors' melanocytic stroma annotation)",
    "NM-Str": "adult non-melanocytic stroma",
    "IrisMus": "adult iris muscle",
    "Marco": "macrophage (spelling 'Marco' preserved from authors' Rmd)",
    "Vessel": "vessel/vascular population (authors' annotation; not further resolved)",
}
FIELDS = [
    "source", "dataset_id", "scope", "population", "population_description",
    "cell_type_ontology", "donor_label", "donor_resolution", "age", "assay",
    "suspension_type", "n_cells", "n_detected", "detection_fraction", "gene",
    "ensembl_ids", "mean_raw_counts", "mean_cp10k", "mean_log1p_cp10k",
    "mean_log1p_cp10k_detected", "median_log1p_cp10k_detected",
]


def cluster_mapping():
    result = {str(index): "M-Str" for index in range(19)}
    result["3"] = "NM-Str"
    result["7"] = "NM-Str"
    result.update({"19": "IrisMus", "20": "Marco", "21": "Vessel",
                   "22": "IrisMus", "23": "Vessel"})
    return result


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


def read_lines(path):
    with gzip.open(path, "rt") as handle:
        return [line.rstrip("\n") for line in handle]


def main():
    rds_path = Path(sys.argv[1]).resolve()
    matrix_dir = Path(sys.argv[2]).resolve()
    output_dir = Path(sys.argv[3]).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    parsed = rdata.parser.parse_file(rds_path, expand_altrep=False)
    slots = pairlist(parsed.object.attributes)
    metadata = slots["meta.data"]
    metadata_columns = dict(zip(rstrings(attributes(metadata)["names"]), metadata.value))
    active = slots["active.ident"]
    active_attributes = attributes(active)
    full_barcodes = rstrings(active_attributes["names"])
    levels = rstrings(active_attributes["levels"])
    cluster_codes = np.asarray(active.value, dtype=np.int64)
    if not (len(full_barcodes) == len(cluster_codes) == len(metadata_columns["donor"].value)):
        raise RuntimeError("Annotation vectors have inconsistent lengths")
    if np.any(cluster_codes < 1) or np.any(cluster_codes > len(levels)):
        raise RuntimeError("Unexpected R factor codes")
    mapping = cluster_mapping()
    annotations = []
    for index, full_barcode in enumerate(full_barcodes):
        donor_key, raw_barcode = full_barcode.split("_", 1)
        if donor_key not in DONORS:
            raise RuntimeError(f"Unexpected donor prefix: {donor_key}")
        cluster_id = levels[cluster_codes[index] - 1]
        annotations.append({
            "full_barcode": full_barcode,
            "raw_barcode": raw_barcode,
            "donor_key": donor_key,
            "cluster_id": cluster_id,
            "population": mapping[cluster_id],
            "nCount_RNA": float(metadata_columns["nCount_RNA"].value[index]),
            "nFeature_RNA": int(metadata_columns["nFeature_RNA"].value[index]),
            "percent_mt": float(metadata_columns["percent.mt"].value[index]),
        })

    counts_parts = []
    total_parts = []
    records = []
    feature_validation = {}
    donor_validation = {}
    ensembl = None
    for donor_key, donor_info in DONORS.items():
        prefix = donor_info["prefix"]
        gsm = donor_info["gsm"]
        barcode_path = matrix_dir / f"{gsm}_{prefix}_barcodes.tsv.gz"
        feature_path = matrix_dir / f"{gsm}_{prefix}_features.tsv.gz"
        matrix_path = matrix_dir / f"{gsm}_{prefix}_matrix.mtx.gz"
        raw_barcodes = read_lines(barcode_path)
        barcode_positions = {barcode: index for index, barcode in enumerate(raw_barcodes)}
        if len(barcode_positions) != len(raw_barcodes):
            raise RuntimeError(f"Duplicate raw barcodes for {donor_key}")
        feature_bytes = gzip.open(feature_path, "rb").read()
        feature_hash = hashlib.sha256(feature_bytes).hexdigest()
        feature_lines = feature_bytes.decode("utf-8").splitlines()
        features = [line.split("\t") for line in feature_lines]
        gene_rows = {}
        current_ensembl = {}
        for gene in GENES:
            rows = [index for index, feature in enumerate(features)
                    if len(feature) >= 2 and feature[1] == gene]
            if not rows:
                raise RuntimeError(f"{gene} not found in {feature_path}")
            gene_rows[gene] = rows
            current_ensembl[gene] = ";".join(features[index][0] for index in rows)
        feature_validation[donor_key] = {
            "decompressed_features_sha256": feature_hash,
            "n_features": len(features),
        }
        if ensembl is None:
            ensembl = current_ensembl
        elif current_ensembl != ensembl:
            raise RuntimeError("Feature mappings differ across adult donors")

        matrix = mmread(gzip.open(matrix_path, "rb")).tocsr()
        if matrix.shape != (len(features), len(raw_barcodes)):
            raise RuntimeError(f"Matrix dimensions disagree with features/barcodes for {donor_key}")
        totals = np.asarray(matrix.sum(axis=0)).ravel().astype(np.float64)
        anno_indices = np.array([index for index, annotation in enumerate(annotations)
                                 if annotation["donor_key"] == donor_key], dtype=np.int64)
        selected_barcodes = [annotations[index]["raw_barcode"] for index in anno_indices]
        missing = [barcode for barcode in selected_barcodes if barcode not in barcode_positions]
        if missing:
            raise RuntimeError(f"{len(missing)} annotated barcodes absent from raw matrix for {donor_key}")
        positions = np.array([barcode_positions[barcode] for barcode in selected_barcodes], dtype=np.int64)
        selected_totals = totals[positions]
        seurat_totals = np.array([annotations[index]["nCount_RNA"] for index in anno_indices])
        count_difference = selected_totals - seurat_totals
        absolute_count_difference = np.abs(count_difference)
        max_count_difference = float(np.max(absolute_count_difference))
        donor_validation[donor_key] = {
            "gsm": gsm,
            "raw_filtered_barcodes": len(raw_barcodes),
            "annotated_cells": len(anno_indices),
            "matched_annotated_barcodes": len(selected_barcodes),
            "exact_library_total_matches": int((count_difference == 0).sum()),
            "max_abs_raw_total_minus_seurat_nCount_RNA": max_count_difference,
            "median_abs_raw_total_minus_seurat_nCount_RNA": float(np.median(absolute_count_difference)),
            "max_abs_relative_library_total_difference": float(np.max(absolute_count_difference / seurat_totals)),
            "library_total_pearson_correlation": float(np.corrcoef(selected_totals, seurat_totals)[0, 1]),
        }

        selected_counts = np.empty((len(anno_indices), len(GENES)), dtype=np.float64)
        for gene_index, gene in enumerate(GENES):
            values = matrix[gene_rows[gene], :].sum(axis=0)
            all_cell_counts = np.asarray(values).ravel()
            selected_counts[:, gene_index] = all_cell_counts[positions]
        counts_parts.append(selected_counts)
        total_parts.append(selected_totals)
        records.extend(annotations[index] for index in anno_indices)

    if len(records) != len(annotations):
        raise RuntimeError("Not all annotated cells were matched")
    counts = np.vstack(counts_parts)
    totals = np.concatenate(total_parts)
    if np.any(totals <= 0) or np.any(counts < 0) or np.any(counts != np.floor(counts)):
        raise RuntimeError("Invalid counts or library totals")
    cp10k = counts * (10000.0 / totals[:, None])
    lognorm = np.log1p(cp10k)
    populations = np.array([record["population"] for record in records], dtype=object)
    donors = np.array([record["donor_key"] for record in records], dtype=object)

    annotation_path = output_dir / "geo_adult_cell_annotations.csv"
    with annotation_path.open("w", newline="") as handle:
        fields = ["full_barcode", "raw_barcode", "donor_key", "gsm", "age", "cluster_id",
                  "population", "nCount_RNA", "nFeature_RNA", "percent_mt"]
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for record in records:
            info = DONORS[record["donor_key"]]
            writer.writerow({
                **{key: record[key] for key in ("full_barcode", "raw_barcode", "donor_key",
                                                "cluster_id", "population", "nCount_RNA",
                                                "nFeature_RNA", "percent_mt")},
                "gsm": info["gsm"], "age": info["age"],
            })

    common = {
        "source": "GSE297613 native adult human iris",
        "dataset_id": "GSE297613",
        "cell_type_ontology": "not supplied; authors' integrated Seurat labels",
        "assay": "10x Chromium Single Cell 3' v3",
        "suspension_type": "single cell",
    }
    population_rows = []
    donor_rows = []
    for population in POPULATION_DESCRIPTIONS:
        pop_mask = populations == population
        base = {
            **common,
            "scope": "population",
            "population": population,
            "population_description": POPULATION_DESCRIPTIONS[population],
            "donor_label": "ALL",
            "donor_resolution": "three individual adult donors",
            "age": "50;64;74",
        }
        population_rows.extend(stats_rows(pop_mask, counts, cp10k, lognorm, GENES, ensembl, base))
        for donor_key in DONORS:
            mask = pop_mask & (donors == donor_key)
            if not mask.any():
                continue
            donor_base = {
                **base,
                "scope": "donor_population",
                "donor_label": f"{donor_key} ({DONORS[donor_key]['gsm']})",
                "donor_resolution": "individual",
                "age": DONORS[donor_key]["age"],
            }
            donor_rows.extend(stats_rows(mask, counts, cp10k, lognorm, GENES, ensembl, donor_base))
    write_csv(output_dir / "geo_population_gene_stats.csv", population_rows)
    write_csv(output_dir / "geo_donor_population_gene_stats.csv", donor_rows)

    heterogeneity = {}
    for gene in GENES:
        rows = [row for row in donor_rows if row["population"] == "M-Str" and row["gene"] == gene]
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
        "dataset_id": "GSE297613",
        "bioproject": "PRJNA1265260",
        "article": "https://pmc.ncbi.nlm.nih.gov/articles/PMC12660382/",
        "doi": "10.1038/s41467-025-65653-8",
        "geo_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297613",
        "organism": "Homo sapiens",
        "state": "native adult iris only; SEAM organoid samples excluded",
        "assay": common["assay"],
        "n_annotated_cells": len(records),
        "n_raw_filtered_barcodes": sum(item["raw_filtered_barcodes"] for item in donor_validation.values()),
        "n_individual_donors": 3,
        "population_cell_counts": {label: int((populations == label).sum()) for label in POPULATION_DESCRIPTIONS},
        "donor_validation": donor_validation,
        "feature_validation": feature_validation,
        "feature_mapping": ensembl,
        "normalization": "CP10K_gene = raw_gene_count / sum(raw_counts_all_features) * 10000; log1p(CP10K) uses natural log; matches authors' stated Seurat LogNormalize scale factor",
        "detection": "raw gene count > 0; zeros include sampling/dropout and cannot establish absence of biology",
        "denominator_note": "The deposited filtered matrices contain 6534 adult barcodes; the authors' annotated integrated object contains 4590 cells. Only the annotated 4590 are assigned cell types. Article prose reports an average of 1523 adult cells; no adjustment was made to force agreement with 4590.",
        "annotation_limitations": "No separate iris pigment epithelium or clump/melanophage population is annotated in the native adult object. 'Vessel' and 'Marco' are preserved as author labels.",
        "m_str_donor_heterogeneity": heterogeneity,
        "outputs": ["geo_population_gene_stats.csv", "geo_donor_population_gene_stats.csv",
                    "geo_adult_cell_annotations.csv"],
    }
    (output_dir / "geo_adult_iris_audit_summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "n_annotated_cells": len(records),
        "population_rows": len(population_rows),
        "donor_rows": len(donor_rows),
        "donor_validation": donor_validation,
        "output_dir": str(output_dir),
    }))


if __name__ == "__main__":
    main()
