# Notebooks — Wave 22 BACE compound triage (Google Colab)

`bace-compound-triage-colab.ipynb` is a **manual, opt-in** Colab reproducibility and export route for the committed Wave 22 triage pipeline. Core execution uses public repository inputs only and CPU; it needs no host credentials, repository secrets, or paid services. No hosted model inference was executed to produce the committed dossier.

**Current status:** `diagnostic_after_failed_proxy_control`. The proxy redocking control failed the historical all-seed criteria and the native gate remains UNSATISFIED (all 19 Wave13 blockers unresolved). Candidate screening and four-seed diagnostic repeatability are diagnostic only; the procurement output is an **assay calibration/control panel** (never animal-ready, not new validated eye-drug candidates). See `laboratory_handoff.md` and `report.md`.

## What the notebook does

1. Enforces the pinned pipeline commit/tree and pins the base commit `8889e355ce1e55d92967ab8caaf021784126d915`; a local checkout must have no pipeline-path difference from the pinned pipeline commit (the notebook itself may differ only in the notebook-only release commit). A fresh clone checks out the pinned pipeline commit.
2. Verifies the committed `receipt.json` matches `CANONICAL_RECEIPT_SHA256`.
3. Installs pinned public dependencies (`rdkit==2026.9.3`, `vina==1.2.7`, `meeko==0.8.0`, `pdb2pqr==3.8.0`, `gemmi==0.7.5`, `numpy==2.5.5`).
4. Executes the real committed pipeline with `analysis/run_bace_compound_triage.py --execute` into a fresh output directory and asserts the regenerated receipt SHA256 equals the pinned receipt (the pipeline is byte-identical across Python patch versions; exact interpreter patch is recorded only in a noncanonical adjacent observed-runtime note).
5. Offers clearly optional CPU AutoDock Vina re-execution (`RUN_FRESH_VINA = True`), using the predeclared boxes, seeds and policy with no cloud job or automatic retries.
6. Exports a zip of the output dossier and prints the SHA256 checksum of the zip and receipt.
7. Provides optional local intake/export for NVIDIA Boltz-2 and OMTx-style outputs. Those adapters exist in the sibling repository, but **no saved live inference exists for this campaign and neither was executed by this wave or the notebook automatically**. Predicted affinity is not measured affinity.
8. Verifies the committed canonical dossier with `analysis/verify_bace_compound_triage.py --offline --receipt-sha256 <release-pin> --json`.

## Boundaries

- The notebook is a reproducibility/export path, not an executed cloud run in the committed dossier.
- No credentials, tokens or repository secrets are required or written.
- No paid endpoint is called; optional external output intake only inventories files you place locally.
- Computation prioritizes an assay calibration/control panel for inexpensive biochemical assays; it does not establish biological efficacy or animal dosing readiness.
