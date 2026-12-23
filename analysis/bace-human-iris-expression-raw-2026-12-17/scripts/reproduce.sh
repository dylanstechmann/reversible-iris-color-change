#!/usr/bin/env bash
# Reproduce the external iris-expression audit without touching /workspace.
# No credentials are read or used. No HTTP redirects are followed.
set -euo pipefail
ROOT=/tmp/bace-iris-expression-2026-12-17
PY="$ROOT/env/venv/bin/python"
mkdir -p "$ROOT"/{metadata,downloads/geo_adult,scripts,results,logs,env}

# Official collection and article metadata; bounded responses and redirect refusal.
curl --silent --show-error --fail-with-body --connect-timeout 20 --max-time 90 --max-filesize 20000000 \
  --dump-header "$ROOT/logs/cellxgene_collection.headers" \
  --output "$ROOT/metadata/cellxgene_collection.json" \
  'https://api.cellxgene.cziscience.com/curation/v1/collections/63d03351-06be-478e-a0db-f7a653b6b19b'
curl --silent --show-error --fail-with-body --connect-timeout 20 --max-time 90 --max-filesize 20000000 \
  --dump-header "$ROOT/logs/pmc_article.headers" --output "$ROOT/metadata/pmc_article.html" \
  'https://pmc.ncbi.nlm.nih.gov/articles/PMC12660382/'
# This endpoint returns a CAPTCHA in the recorded environment; it is not expression evidence.
curl --silent --show-error --fail-with-body --connect-timeout 20 --max-time 90 --max-filesize 20000000 \
  --dump-header "$ROOT/logs/nature_article.headers" --output "$ROOT/metadata/nature_article.html" \
  'https://www.nature.com/articles/s41467-025-65653-8'
# This endpoint returns HTTP 303; intentionally do not follow its authentication redirect.
curl --silent --show-error --fail-with-body --connect-timeout 20 --max-time 90 --max-filesize 20000000 \
  --dump-header "$ROOT/logs/europepmc_fulltext.headers" --output "$ROOT/metadata/PMC12660382_fulltext.xml" \
  'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12660382/fullTextXML'

# Official normal iris H5AD (704151872 bytes expected by collection metadata).
curl --silent --show-error --fail-with-body --connect-timeout 20 --max-time 3600 --max-filesize 704151872 \
  --dump-header "$ROOT/logs/cellxgene_iris_download.headers" \
  --output "$ROOT/downloads/cellxgene_iris_172f5704-8ec1-4f79-bf2c-88fdd19338eb.h5ad" \
  'https://datasets.cellxgene.cziscience.com/172f5704-8ec1-4f79-bf2c-88fdd19338eb.h5ad'

# Official GEO metadata, native-adult matrices, and annotation object.
curl --silent --show-error --fail-with-body --connect-timeout 20 --max-time 90 --max-filesize 10000 \
  --dump-header "$ROOT/logs/geo_filelist.headers" --output "$ROOT/metadata/GSE297613_filelist.txt" \
  'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE297nnn/GSE297613/suppl/filelist.txt'
curl --silent --show-error --fail-with-body --connect-timeout 20 --max-time 90 --max-filesize 100000 \
  --dump-header "$ROOT/logs/geo_iris_rmd.headers" \
  --output "$ROOT/metadata/GSE297613_IntegratedDonorIris_Analysis.Rmd.gz" \
  'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE297nnn/GSE297613/suppl/GSE297613_IntegratedDonorIris_Analysis.Rmd.gz'
curl --silent --show-error --fail-with-body --connect-timeout 20 --max-time 120 --max-filesize 100000000 \
  --dump-header "$ROOT/logs/geo_family_soft.headers" --output "$ROOT/metadata/GSE297613_family.soft.gz" \
  'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE297nnn/GSE297613/soft/GSE297613_family.soft.gz'
curl --silent --show-error --fail-with-body --connect-timeout 20 --max-time 600 --max-filesize 327731200 \
  --dump-header "$ROOT/logs/geo_raw_download.headers" --output "$ROOT/downloads/GSE297613_RAW.tar" \
  'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE297nnn/GSE297613/suppl/GSE297613_RAW.tar'
curl --silent --show-error --fail-with-body --connect-timeout 20 --max-time 3600 --max-filesize 697502367 \
  --dump-header "$ROOT/logs/geo_combined_iris_download.headers" \
  --output "$ROOT/downloads/GSE297613_CombinedIris.rds" \
  'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE297nnn/GSE297613/suppl/GSE297613_CombinedIris.rds'

tar -xf "$ROOT/downloads/GSE297613_RAW.tar" -C "$ROOT/downloads/geo_adult" \
  GSM8995753_IRIS91L_barcodes.tsv.gz GSM8995753_IRIS91L_features.tsv.gz GSM8995753_IRIS91L_matrix.mtx.gz \
  GSM8995754_IRIS92_barcodes.tsv.gz GSM8995754_IRIS92_features.tsv.gz GSM8995754_IRIS92_matrix.mtx.gz \
  GSM8995755_IRIS94_barcodes.tsv.gz GSM8995755_IRIS94_features.tsv.gz GSM8995755_IRIS94_matrix.mtx.gz

# Isolated tooling. SciPy is pinned explicitly here rather than relying on the host package.
python3 -m venv --system-site-packages "$ROOT/env/venv"
"$PY" -m pip install --disable-pip-version-check --no-cache-dir \
  numpy==1.26.4 scipy==1.11.4 h5py==3.15.1 pandas==2.2.3 xarray==2024.7.0 rdata==1.1.0
"$PY" -m pip freeze > "$ROOT/env/package_versions.txt"

"$PY" "$ROOT/scripts/inspect_h5ad.py" \
  "$ROOT/downloads/cellxgene_iris_172f5704-8ec1-4f79-bf2c-88fdd19338eb.h5ad" \
  "$ROOT/metadata/cellxgene_iris_h5ad_inventory.json"
"$PY" "$ROOT/scripts/inspect_cellxgene.py" \
  "$ROOT/downloads/cellxgene_iris_172f5704-8ec1-4f79-bf2c-88fdd19338eb.h5ad" \
  > "$ROOT/metadata/cellxgene_iris_labels.json"
"$PY" "$ROOT/scripts/inspect_rds.py" "$ROOT/downloads/GSE297613_CombinedIris.rds" \
  "$ROOT/metadata/geo_combined_iris_rds_tree.json"
"$PY" "$ROOT/scripts/inspect_rds_slots.py" "$ROOT/downloads/GSE297613_CombinedIris.rds" \
  "$ROOT/metadata/geo_combined_iris_slots.json"
python3 "$ROOT/scripts/extract_article_evidence.py" "$ROOT/metadata/PMC12660382_fulltext.xml" \
  "$ROOT/metadata/article_methods_evidence.json"
"$PY" "$ROOT/scripts/audit_cellxgene_iris.py" \
  "$ROOT/downloads/cellxgene_iris_172f5704-8ec1-4f79-bf2c-88fdd19338eb.h5ad" "$ROOT/results"
"$PY" "$ROOT/scripts/audit_geo_adult_iris.py" "$ROOT/downloads/GSE297613_CombinedIris.rds" \
  "$ROOT/downloads/geo_adult" "$ROOT/results"
"$PY" "$ROOT/scripts/build_report.py"
"$PY" "$ROOT/scripts/build_manifest.py"
sha256sum "$ROOT/artifact_manifest.json" > "$ROOT/artifact_manifest.json.sha256"
