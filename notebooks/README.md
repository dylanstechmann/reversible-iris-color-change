# Notebooks — Wave 22 BACE compound triage (Google Colab)

`bace-compound-triage-colab.ipynb` is a **manual, opt-in** Colab reproducibility and export route for the committed Wave 22 triage pipeline. Core execution uses public repository inputs only and CPU; it needs no host credentials, repository secrets, or paid services. No hosted model inference was executed to produce the committed dossier.

## What the notebook does

1. Clones the repository and checks out the pinned commit/base recorded in the notebook (base commit `8889e355ce1e55d92967ab8caaf021784126d915` plus the pinned Wave 22 commit used for reproduction).
2. Installs pinned public dependencies (`rdkit==2026.9.3`, `vina==1.2.7`, `meeko==0.8.0`, `pdb2pqr==3.8.0`, `gemmi==0.7.5`, `numpy==2.5.5`).
3. Executes the real committed pipeline with `analysis/run_bace_compound_triage.py --execute` into a fresh output directory. This regenerates the registry, ranking, report, procurement shortlist and receipt from public inputs and committed proxy-docking artifacts.
4. Offers clearly optional CPU AutoDock Vina re-execution (`RUN_FRESH_VINA = True`), using the predeclared boxes, seeds and policy with no cloud job or automatic retries.
5. Exports a zip of the output dossier and prints the SHA256 checksum of the zip and receipt.
6. Provides optional local intake/export for NVIDIA Boltz-2 and OMTx-style outputs. Those adapters exist in the sibling repository, but **no saved live inference exists for this campaign and neither was executed by this wave or the notebook automatically**. Predicted affinity is not measured affinity.
7. Optionally verifies the committed canonical dossier with `analysis/verify_bace_compound_triage.py --offline --receipt-sha256 <release-pin> --json`.

## Boundaries

- The notebook is a reproducibility/export path, not an executed cloud run in the committed dossier.
- No credentials, tokens or repository secrets are required or written.
- No paid endpoint is called; optional external output intake only inventories files you place locally.
- Computation prioritizes compounds for inexpensive biochemical assays; it does not establish biological efficacy or animal dosing readiness.
