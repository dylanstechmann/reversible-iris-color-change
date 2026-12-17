#!/usr/bin/env python3
"""Hash all research artifacts except the isolated virtual environment."""
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "artifact_manifest.json"
DOWNLOADS = {
    "cellxgene_iris_h5ad": {
        "path": "downloads/cellxgene_iris_172f5704-8ec1-4f79-bf2c-88fdd19338eb.h5ad",
        "url": "https://datasets.cellxgene.cziscience.com/172f5704-8ec1-4f79-bf2c-88fdd19338eb.h5ad",
    },
    "gse297613_raw_tar": {
        "path": "downloads/GSE297613_RAW.tar",
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE297nnn/GSE297613/suppl/GSE297613_RAW.tar",
    },
    "gse297613_combined_iris_rds": {
        "path": "downloads/GSE297613_CombinedIris.rds",
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE297nnn/GSE297613/suppl/GSE297613_CombinedIris.rds",
    },
}
CORE_RESULTS = [
    "results/REPORT.md",
    "results/combined_key_findings.json",
    "results/bace_population_summary.csv",
    "results/cellxgene_population_gene_stats.csv",
    "results/cellxgene_donor_population_gene_stats.csv",
    "results/cellxgene_iris_audit_summary.json",
    "results/geo_population_gene_stats.csv",
    "results/geo_donor_population_gene_stats.csv",
    "results/geo_adult_iris_audit_summary.json",
    "results/geo_adult_cell_annotations.csv",
]


def digest(path):
    hasher = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            hasher.update(chunk)
    return hasher.hexdigest()


def record(relative):
    path = ROOT / relative
    return {
        "path": str(path),
        "relative_path": relative,
        "bytes": path.stat().st_size,
        "sha256": digest(path),
    }


def main():
    artifacts = []
    for path in sorted(ROOT.rglob("*")):
        if not path.is_file() or path == MANIFEST or path.name == "artifact_manifest.json.sha256":
            continue
        relative = path.relative_to(ROOT)
        if relative.parts[:2] == ("env", "venv"):
            continue
        artifacts.append(record(str(relative)))
    manifest = {
        "schema_version": "1.0",
        "root": str(ROOT),
        "repository_modifications": "none; all work remained under /tmp/bace-iris-expression-2026-12-17",
        "network_policy": "Bounded curl connect/overall timeouts and maximum response sizes; no redirect following; no credentials read, supplied, or persisted",
        "dataset_identifiers": {
            "cellxgene_collection": "63d03351-06be-478e-a0db-f7a653b6b19b",
            "cellxgene_iris_dataset": "9a281de7-cee5-4e80-8584-1929f46f152f",
            "cellxgene_iris_dataset_version": "172f5704-8ec1-4f79-bf2c-88fdd19338eb",
            "native_adult_geo": "GSE297613",
            "native_adult_bioproject": "PRJNA1265260",
            "article_pmcid": "PMC12660382",
            "article_doi": "10.1038/s41467-025-65653-8",
        },
        "source_urls": {
            "cellxgene_collection_api": "https://api.cellxgene.cziscience.com/curation/v1/collections/63d03351-06be-478e-a0db-f7a653b6b19b",
            "cellxgene_collection": "https://cellxgene.cziscience.com/collections/63d03351-06be-478e-a0db-f7a653b6b19b",
            "native_adult_article": "https://pmc.ncbi.nlm.nih.gov/articles/PMC12660382/",
            "native_adult_geo": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297613",
            "europepmc_fulltext_xml": "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12660382/fullTextXML",
        },
        "download_hashes": {
            label: {**record(item["path"]), "source_url": item["url"]}
            for label, item in DOWNLOADS.items()
        },
        "core_result_hashes": {path: record(path) for path in CORE_RESULTS},
        "artifacts": artifacts,
    }
    MANIFEST.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"manifest": str(MANIFEST), "artifacts": len(artifacts),
                      "manifest_sha256": digest(MANIFEST)}))


if __name__ == "__main__":
    main()
