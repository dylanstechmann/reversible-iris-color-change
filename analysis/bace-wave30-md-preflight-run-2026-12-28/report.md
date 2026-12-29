# Wave 30: BACE molecular-dynamics readiness preflight

**Decision: do not launch the proposed BACE molecular-dynamics run from these inputs.** The offline preflight verified the Wave 29 receipt and read the pinned experimental deposits. Both chain-A constructs have unresolved internal gaps, and this work did not review or produce a molecular-dynamics system specification. No topology, new coordinates, trajectory, or candidate result was generated; no Colab job ran and no compute units were used.

## What the archive establishes

| Deposited target (model 1, chain A) | Catalytic Asp IDs: author / label / UniProt | Observed C-alpha / deposited construct residues | Internal unobserved author residues |
| --- | --- | ---: | --- |
| BACE1 ([RCSB PDB 7D2V](https://www.rcsb.org/structure/7D2V)) | 32 / 55 / 93 and 228 / 251 / 289 (`P56817`) | 379 / 416 | 157–168 (12) |
| BACE2 ([RCSB PDB 7D5B](https://www.rcsb.org/structure/7D5B)) | 48 / 36 / 110 and 241 / 229 / 303 (`Q9Y5Z0`) | 369 / 386 | 176–182, 286–287, 323–329 (16 total) |

The mapping checks agreement among the polymer-sequence scheme and the author, label, and UniProt alignment positions in the mmCIF. Each catalytic Asp must have a positive-occupancy C-alpha, `OD1`, and `OD2` in compatible alternate sites; the check does not combine mutually exclusive or unknown alternatives. Internal gaps are derived by reconciling unobserved residues against the positive-occupancy C-alpha inventory. The [preflight JSON](preflight.json) lists terminal omissions separately. These checks do not establish peptide connectivity, protonation, or force-field compatibility. The RCSB entry pages were checked on 2026-12-28; the numbers in the table are from the repository's pinned copies.

The [Wave 29 audit](../bace-wave29-native-recognition-audit-run-2026-12-25/report.md) still records 19 unresolved structural blockers and an uncleared native gate. That result is distinct from the topology requirements for a diagnostic simulation, and neither this preflight nor a future trajectory clears the native gate or allows candidate promotion. Distance contacts are not H-bond validation.

## What would justify another preflight

Start with a separately reviewed, hash-pinned system specification for the native controls only. It should record how internal gaps and termini are represented, the author-to-model residue map, the treatment of alternate sites, the crystallographic partner and retained waters, the target-specific protonation assumptions, and the protein and native-ligand parameter sources. Keep modeled coordinates separate from deposited coordinates. Verify the resulting topology and run a small local CPU smoke test before considering a GPU benchmark. These are prerequisites, not tasks performed by this preflight.

## Reproduce the decision

From the repository root, use the local Python environment with Gemmi 0.7.5. The checker verifies sizes and hashes before staging copies of the pinned evidence in a private temporary directory. Wave 29 verification reads those copies, not the live checkout. The preflight does not install dependencies, contact a network service, write to the archive, or start a simulator.

```bash
.venv/bin/python -B analysis/audit_bace_md_readiness.py --check
.venv/bin/python -B -m unittest analysis.test_bace_md_readiness -v
```

`--check` exits `0` if the saved JSON exactly matches the freshly verified result, even if the scientific decision is blocked. With `--require-ready`, exit `2` means a verified no-go and includes the result; a verification or usage error exits `1` and emits no readiness JSON. This AI-assisted work is part of a personal research and learning project and supplies no intervention, efficacy, safety, or clinical authorization.
