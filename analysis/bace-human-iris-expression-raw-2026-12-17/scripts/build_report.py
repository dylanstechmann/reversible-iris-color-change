#!/usr/bin/env python3
"""Build concise human- and machine-readable reports from completed audits."""
import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
GENES = ["BACE2", "BACE1", "PMEL", "MITF", "TYR", "TYRP1", "DCT", "MLANA",
         "RAB27A", "SLC24A5", "SLC45A2", "OCA2"]
PIGMENT_POPULATIONS = {
    "cellxgene": {"Uveal_Melanocyte", "Iris_APE", "Iris_PPE"},
    "geo": {"M-Str"},
}


def read_csv(name):
    with (RESULTS / name).open(newline="") as handle:
        return list(csv.DictReader(handle))


def numeric(row):
    output = dict(row)
    for key in ("n_cells", "n_detected"):
        output[key] = int(row[key])
    for key in ("detection_fraction", "mean_raw_counts", "mean_cp10k", "mean_log1p_cp10k",
                "mean_log1p_cp10k_detected", "median_log1p_cp10k_detected"):
        output[key] = float(row[key]) if row[key] else None
    return output


def pct(value):
    return f"{100 * float(value):.2f}%"


def num(value):
    return f"{float(value):.3f}"


def main():
    tracks = {
        "cellxgene": {
            "label": "Normal atlas nuclei",
            "population": [numeric(row) for row in read_csv("cellxgene_population_gene_stats.csv")],
            "donor": [numeric(row) for row in read_csv("cellxgene_donor_population_gene_stats.csv")],
            "summary": json.loads((RESULTS / "cellxgene_iris_audit_summary.json").read_text()),
        },
        "geo": {
            "label": "Native adult cells",
            "population": [numeric(row) for row in read_csv("geo_population_gene_stats.csv")],
            "donor": [numeric(row) for row in read_csv("geo_donor_population_gene_stats.csv")],
            "summary": json.loads((RESULTS / "geo_adult_iris_audit_summary.json").read_text()),
        },
    }
    bace_rows = []
    zero_rows = []
    pigment_panel = {}
    for track_key, track in tracks.items():
        pigment_panel[track_key] = {}
        for population in PIGMENT_POPULATIONS[track_key]:
            pigment_panel[track_key][population] = [
                row for row in track["population"] if row["population"] == population
            ]
        for row in track["population"]:
            if row["gene"] in ("BACE2", "BACE1"):
                bace_rows.append({"track": track_key, **row})
            if row["n_detected"] == 0:
                zero_rows.append({"track": track_key, **row})
    with (RESULTS / "bace_population_summary.csv").open("w", newline="") as handle:
        fields = ["track", "source", "dataset_id", "population", "population_description",
                  "n_cells", "gene", "ensembl_ids", "n_detected", "detection_fraction",
                  "mean_raw_counts", "mean_cp10k", "mean_log1p_cp10k",
                  "mean_log1p_cp10k_detected", "median_log1p_cp10k_detected"]
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(bace_rows)

    donor_ranges = {
        "normal_atlas_uveal_melanocyte": {
            gene: tracks["cellxgene"]["summary"]["uveal_melanocyte_donor_heterogeneity"][gene]
            for gene in ("BACE2", "BACE1")
        },
        "native_adult_m_str": {
            gene: tracks["geo"]["summary"]["m_str_donor_heterogeneity"][gene]
            for gene in ("BACE2", "BACE1")
        },
    }
    limitations = [
        "Detection means raw UMI count > 0. Non-detection includes sampling/dropout and does not demonstrate absence of biology.",
        "The atlas uses 10x 3' v3 single nuclei; GSE297613 uses 10x 3' v3 whole single cells. Donor composition, processing, depth, and feature universes differ, so cross-track values are not biological fold-changes.",
        "Transcript detection in an annotated population is not proof of cell-intrinsic expression: ambient RNA, doublets, pigment ingestion, and annotation error cannot be excluded from these matrices alone.",
        "No clump/melanophage-specific annotation is available. Atlas Macrophage and native-adult Marco are reported without relabeling.",
        "The native-adult object has no separate iris pigment epithelium population. Anterior and posterior iris pigment epithelium are quantified only from the atlas, kept separate from uveal melanocytes.",
        "Atlas pooled donor labels are mixtures, not independent biological donors. Individual-donor ranges exclude pooled labels.",
        "Only 4590 author-annotated native-adult cells were assigned cell types from 6534 deposited filtered barcodes. SEAM organoid/fetal-model samples were excluded.",
        "Raw-versus-Seurat library-total discrepancies are preserved in geo_adult_iris_audit_summary.json; deposited raw counts were used for normalization.",
        "These transcriptomic summaries do not measure protein, enzyme activity, clinical efficacy, or clinical safety.",
    ]
    combined = {
        "scope": "External read-only-to-repository human ocular single-cell expression audit",
        "genes": GENES,
        "normalization": "Per-cell CP10K from raw counts over all matrix features; natural-log log1p(CP10K); population arithmetic means include zeros unless labeled detected-only",
        "sources": {
            "cellxgene": tracks["cellxgene"]["summary"],
            "geo": tracks["geo"]["summary"],
        },
        "bace_population_findings": bace_rows,
        "pigment_compartment_full_gene_panel": pigment_panel,
        "stromal_melanocyte_bace_donor_ranges": donor_ranges,
        "zero_detection_population_gene_rows": zero_rows,
        "limitations": limitations,
        "article_access": {
            "pmc_direct": "HTTP 200 returned a reCAPTCHA challenge rather than article HTML; artifact metadata/pmc_article.html",
            "nature_direct": "HTTP 303 authentication redirect; redirect intentionally not followed",
            "europepmc_fulltext": "HTTP 200 JATS XML retrieved successfully: https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12660382/fullTextXML",
        },
        "primary_outputs": [
            "cellxgene_population_gene_stats.csv",
            "cellxgene_donor_population_gene_stats.csv",
            "geo_population_gene_stats.csv",
            "geo_donor_population_gene_stats.csv",
            "geo_adult_cell_annotations.csv",
            "bace_population_summary.csv",
        ],
    }
    (RESULTS / "combined_key_findings.json").write_text(
        json.dumps(combined, indent=2, sort_keys=True) + "\n")

    lines = [
        "# Human iris BACE/pigmentation single-cell expression audit",
        "",
        "Research-only transcript summary; no clinical efficacy or safety inference.",
        "",
        "## Methods and denominators",
        "",
        "- **Normal atlas:** CELLxGENE dataset `9a281de7-cee5-4e80-8584-1929f46f152f`, version `172f5704-8ec1-4f79-bf2c-88fdd19338eb`; 57,422 normal human iris nuclei; 10x 3' v3; four individually identified donors plus two pooled mixtures.",
        "- **Native adult:** `GSE297613`; three donors aged 50, 64, and 74; 10x 3' v3 whole cells; 4,590 author-annotated cells from 6,534 deposited filtered barcodes; SEAM organoids excluded.",
        "- Detection = raw count > 0. CP10K = 10,000 × gene count / total raw counts per cell. Mean log1p(CP10K) uses the natural log and includes zeros.",
        "",
        "## BACE2 and BACE1 by available population",
        "",
        "Detection values are `detected/n (percent)`; means are log1p(CP10K).",
        "",
        "| Track | Population | n | BACE2 detection | BACE2 mean | BACE1 detection | BACE1 mean |",
        "|---|---|---:|---:|---:|---:|---:|",
    ]
    ordered = sorted(bace_rows, key=lambda row: (row["track"], row["population"], row["gene"]))
    populations = sorted({(row["track"], row["population"], row["n_cells"]) for row in ordered})
    for track_key, population, n_cells in populations:
        pair = {row["gene"]: row for row in ordered
                if row["track"] == track_key and row["population"] == population}
        lines.append(
            f"| {tracks[track_key]['label']} | {population} | {n_cells} | "
            f"{pair['BACE2']['n_detected']}/{n_cells} ({pct(pair['BACE2']['detection_fraction'])}) | {num(pair['BACE2']['mean_log1p_cp10k'])} | "
            f"{pair['BACE1']['n_detected']}/{n_cells} ({pct(pair['BACE1']['detection_fraction'])}) | {num(pair['BACE1']['mean_log1p_cp10k'])} |"
        )
    lines.extend([
        "",
        "## Melanocytic-stroma panel",
        "",
        "The complete 12-gene panel for atlas uveal melanocytes, atlas anterior/posterior pigment epithelium, and native-adult M-Str is in `combined_key_findings.json` and the population CSV files.",
        "",
        "| Track | Population | Gene | Detection | Mean CP10K | Mean log1p(CP10K) |",
        "|---|---|---|---:|---:|---:|",
    ])
    for track_key, population in (("cellxgene", "Uveal_Melanocyte"), ("geo", "M-Str")):
        for row in pigment_panel[track_key][population]:
            lines.append(
                f"| {tracks[track_key]['label']} | {population} | {row['gene']} | "
                f"{row['n_detected']}/{row['n_cells']} ({pct(row['detection_fraction'])}) | "
                f"{num(row['mean_cp10k'])} | {num(row['mean_log1p_cp10k'])} |"
            )
    lines.extend([
        "",
        "## Individually resolved stromal-melanocyte donor ranges",
        "",
        "| Track | Gene | Donor cell counts | Detection range | Mean log1p(CP10K) range |",
        "|---|---|---|---:|---:|",
    ])
    for label, genes in donor_ranges.items():
        for gene, values in genes.items():
            counts = "; ".join(f"{donor}={count}" for donor, count in values["donor_cell_counts"].items())
            lines.append(
                f"| {label} | {gene} | {counts} | {pct(values['detection_fraction_min'])}–{pct(values['detection_fraction_max'])} | "
                f"{num(values['mean_log1p_cp10k_min'])}–{num(values['mean_log1p_cp10k_max'])} |"
            )
    lines.extend(["", "## Exact zero-detection rows", ""])
    if zero_rows:
        for row in zero_rows:
            lines.append(f"- {row['source']} / {row['population']} / {row['gene']}: 0/{row['n_cells']}. This is non-detection, not evidence of absent biology.")
    else:
        lines.append("- None.")
    lines.extend(["", "## Limitations", ""])
    lines.extend(f"- {item}" for item in limitations)
    lines.extend([
        "",
        "## Source access",
        "",
        "- CELLxGENE collection: https://cellxgene.cziscience.com/collections/63d03351-06be-478e-a0db-f7a653b6b19b",
        "- Adult iris article: https://pmc.ncbi.nlm.nih.gov/articles/PMC12660382/ ; DOI `10.1038/s41467-025-65653-8`; data `GSE297613`.",
        "- Direct PMC HTML was a CAPTCHA and Nature returned an authentication redirect (not followed). Full JATS XML was obtained from Europe PMC: https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12660382/fullTextXML",
        "",
        "See `artifact_manifest.json` for exact paths, byte sizes, source/download hashes, scripts, and result hashes.",
    ])
    (RESULTS / "REPORT.md").write_text("\n".join(lines) + "\n")
    print(json.dumps({
        "bace_population_rows": len(bace_rows),
        "zero_detection_rows": len(zero_rows),
        "report": str(RESULTS / "REPORT.md"),
        "combined_json": str(RESULTS / "combined_key_findings.json"),
    }))


if __name__ == "__main__":
    main()
