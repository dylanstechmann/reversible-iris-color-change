# External provisioning smoke-test receipt

## Verdict and scope

**Smoke-scoped modeler + independent-validator combination: AVAILABLE.** PyRosetta initializes successfully in an isolated CPython 3.12 environment, and the modern CCTBX/MMTBX/Reduce2/Probe2 environment performs real positive and known-bad validation, including deliberate-defect detection. This is not a BACE modeling, docking, production-throughput, or long-loop prediction claim.

- External root: `/tmp/bace-provisioning-smoke-20261216T2140Z`
- Started: `2026-12-16T21:39:57Z`; final verification/resource timestamp: `2026-12-16T22:01:03Z` (21 min 6 s), within the 60-minute cap ending `22:40:00Z`.
- Platform: Linux x86_64; system CPython 3.12.3; validator environment CPython 3.12.16.
- No accounts, credentials, affiliation claims, registrations, or clickwrap acceptance. No BACE modeling/docking, decoy campaign, MolProbity Next upload, repository edit, repository commit, pinned-input edit, generated-coordinate edit, or checkpoint-manifest edit.
- Everything resides under the external root above. `/tmp` is ephemeral; the environments are not vendored into any repository.

## Resource use

- Initial: 694 GiB free on the overlay filesystem, 31 GiB RAM (21 GiB available), 8 GiB swap.
- Final: 681 GiB free; external root `du -sh .` = **13 GiB** with hardlinks counted once.
- Apparent sizes (not additive because the Conda cache and environment share hardlinks): PyRosetta venv 3.3 GiB; CCTBX environment 6.0 GiB; Micromamba package cache 7.3 GiB; fixtures 388 KiB; results about 1 MiB.
- Official PyRosetta wheel: 1,665,670,435 bytes; download 177.510 s (about 9.4 MB/s). CCTBX + chem_data environment creation: 130.048 s. Rotarama cache build: 3.576 s; CaBLAM cache build: 17.542 s.
- Reduce2 positive run: 2.88 s reported wall time and 164.8 MiB peak memory; 315 hydrogens added. Typical individual validation runs were about 2 s. Final PyRosetta initialization completed successfully.
- Principal package sizes: CCTBX Conda package 163,302,168 bytes; chem_data 1,103,470,167 bytes; NumPy wheel 15,720,599 bytes.

## PyRosetta license and package record

Official terms:

- Downloads: `https://www.pyrosetta.org/downloads`
- License: `https://github.com/RosettaCommons/rosetta/blob/main/LICENSE.PyRosetta.md`
- Saved verbatim: `/tmp/bace-provisioning-smoke-20261216T2140Z/LICENSE.PyRosetta.md`
- License SHA256: `41de5b13b7ddb64fab2dda1cb45581b9d4c1ee6be7bd3ad90f562288bcdcffa1`

The license defines Non-Commercial Users to include **individuals**, excluding use by/for/on behalf of a for-profit entity and use intended/directed toward commercial advantage or monetary compensation. Commercial or fee-for-service work requires a separate University of Washington license. The text also states that use requires a valid concurrent non-commercial Rosetta license. This receipt records those terms; it does not determine the owner's eligibility or accept terms on the owner's behalf. Direct public wheel access required no account or affirmative clickwrap.

### Installed modeler

- Environment: `/tmp/bace-provisioning-smoke-20261216T2140Z/pyrosetta-venv`
- `pyrosetta 2026.29+releasequarterly.80a0635615`; Rosetta build stamp `2026.29+releasequarterly.80a0635615099e1b918474a63acba7b1de6fd107`, `2026-07-14T16:24:11`.
- Official wheel: `/tmp/bace-provisioning-smoke-20261216T2140Z/pyrosetta-2026.29+releasequarterly.80a0635615-cp312-cp312-linux_x86_64.whl`
- Wheel SHA256: `bf5a3efc48386e644b18ec0a02ed172fde6fa62da0a0c933c6ab61ad34b46aa0`
- Source URL: `https://west.rosettacommons.org/pyrosetta/quarterly/release/pyrosetta-2026.29%2Breleasequarterly.80a0635615-cp312-cp312-linux_x86_64.whl`
- `numpy 2.5.5`; wheel SHA256 `704d819265e5d1064d932968e9ee85fff2103ccc78c05b878c06943ba27b8507`.
- `pip check`: `No broken requirements found.`
- Final initialization log: `logs/pyrosetta-final-init.txt` contains `FINAL_PYROSETTA_INIT_OK`.
- Direct-URL dependency pins: `pyrosetta-freeze.txt`, SHA256 `b620e39392d25e6c67318c3409926aed07de4db5b5a0ffb5eb834efc1de8c4dd`.

Commands (run from the external root):

```bash
python3 -m venv pyrosetta-venv
pyrosetta-venv/bin/python -m pip install --no-deps ./pyrosetta-2026.29+releasequarterly.80a0635615-cp312-cp312-linux_x86_64.whl
pyrosetta-venv/bin/python -m pip download --no-deps --dest downloads numpy==2.5.5
pyrosetta-venv/bin/python -m pip install --force-reinstall --no-deps downloads/numpy-2.5.5-cp312-cp312-manylinux_2_27_x86_64.manylinux_2_28_x86_64.whl
pyrosetta-venv/bin/python -m pip check
pyrosetta-venv/bin/python -c 'import importlib.metadata,numpy,pyrosetta; print("numpy",numpy.__version__); print("pyrosetta",importlib.metadata.version("pyrosetta")); pyrosetta.init(options="-mute all"); print("FINAL_PYROSETTA_INIT_OK")'
```

No normal-PyPI `pyrosetta` substitute or unrelated PyPI `modeller` package was used.

## Independent validator and reference data

- Environment: `/tmp/bace-provisioning-smoke-20261216T2140Z/cctbx-env`
- Full dependency lock: `cctbx-explicit.txt`; SHA256 `1ef8cdbef3b413cf94d8a84736555fca0902fd76ac9cf761058c37d52c8a0b60`.
- `cctbx-base 2026.11`, build `np2py312hd1c0551_0`, conda-forge. Package SHA256 `85a8b285a926e3ce7143b0fd165a85012916848b3d9ec86fb7b681e42f1eadf5`.
- `chem_data 2026.11`, build `pyh962b75b_0`, official `chem_data` channel. Package SHA256 `3288419d2f9bfd49c44084980dcd62f5368353474bae6e00060cdff4a92d0839`, matching the official v2026.11 release checksum.
- CCTBX release: `v2026.11`, source release commit `03fc16eba50a939d03fde4c37cec56400a3daa93`.
- `mmtbx.verify_mon_lib_data`: `OK`.
- Reduce2 program version `3.25.4`; Probe2 program version `4.13.0`; their `--version` dispatchers report umbrella CCTBX `2026.11`.
- Reference data under `cctbx-env/lib/python3.12/site-packages/chem_data`: monomer library, Rotarama, CaBLAM, and `rama_z/top8000_rama_z_dict.pkl`. Required Rotarama and CaBLAM pickle caches were generated with the official rebuild commands below.
- Principal package/reference hashes and verification: `package-and-reference-hashes.sha256` and `package-and-reference-hash-check.txt`.

Commands:

```bash
export MAMBA_ROOT_PREFIX=/tmp/bace-provisioning-smoke-20261216T2140Z/mamba-root
./bin/micromamba create --yes --prefix /tmp/bace-provisioning-smoke-20261216T2140Z/cctbx-env --channel conda-forge --channel chem_data --strict-channel-priority cctbx-base=2026.11 chem_data=2026.11 python=3.12
cctbx-env/bin/mmtbx.verify_mon_lib_data
cctbx-env/bin/mmtbx.rebuild_rotarama_cache
cctbx-env/bin/mmtbx.rebuild_cablam_cache
```

Micromamba `2.10.0` was used only as the external environment bootstrap; archive SHA256 `9a97976244929bbae28fb1fae504e74a3e7e6d1932870e3a03321f01b7fbd07b`.

## Fixtures and actual outcomes

Public source: RCSB PDB `1CRN` (46-residue crambin, 327 protein atoms), downloaded from `https://files.rcsb.org/download/1CRN.pdb`; SHA256 `42199a30a0701864a2a5cc76cd7f35cc544cd0e65fbcf63e03c166543249b811`. This is a NON-BACE positive parser/processor fixture, not an assertion that the old experimental model has perfect geometry. It has a pre-existing baseline of two bond outliers, ten angle outliers, and one CaBLAM outlier; negative tests below used explicit new-defect counts and per-residue output.

Fixture generators: `make_fixtures.py` and `make_hydrogen_clash.py`. Fixture hashes: `logs/fixtures-hashes-only.sha256`. Raw outputs: `results/`; command logs: `logs/`.

| Check | Positive outcome | Deliberate negative outcome |
|---|---|---|
| Ramachandran | 0 outliers / 44 residues | Single-residue fixture: 1; multi-residue fixture: 9 |
| Rama-Z | Whole `-0.33`, good range | Multi-residue whole `-2.41`, suspicious range |
| Rotamer | 0 / 37 | 1 / 37 |
| Cbeta | 0 / 42 | 1 / 42 |
| Chirality | 0 handedness outliers / 53 centers | 1 handedness outlier |
| Covalent bonds | Baseline 2 / 337 | Elongated-bond fixture 3 / 337; `mp_geo` specifically prints ALA 9 CA--CB, 6.064 A, 137.671 sigma |
| Covalent angles | Baseline 10 / 466 | Nonplanar-ring fixture 13 / 466 |
| Planarity | 0 / 61 | 1 / 61 for PHE 13 distortion |
| Cis/omega | 0 general cis / 40 | 1 general cis / 40 |
| CaBLAM | Baseline 1 CaBLAM and 1 CA-geometry outlier | Cis fixture: 2 CA-geometry and 2 disfavored; multi-Rama fixture: 2 CaBLAM outliers |
| Reduce2 | 315 H added, explicit-H 642-atom model written | Dictionaryless UNL exits 1 with `Restraints were not found` |
| Probe2 | Completed on 642 atoms; no `bad_overlap` class | Completed and reports 31 C + 63 N `bad_overlap` dots |
| All-atom Clashscore2 | 0.0, 0 clashes | 6.230529595015576, 4 clashes |
| Missing restraints | N/A | Reduce2, Clashscore2, and the five-class harness all fail closed nonzero; no partial report is accepted |

### Validator commands

Run from the external root. JSON results are in the named `results/` files.

```bash
# Ramachandran, rotamer, Cbeta, CaBLAM, omega, chirality; replace MODEL and MODULE as listed below.
cctbx-env/bin/python -m mmtbx.command_line.ramalyze fixtures/good_1crn_protein.pdb json=True
cctbx-env/bin/python -m mmtbx.command_line.ramalyze fixtures/bad_rama_cablam.pdb json=True
cctbx-env/bin/python -m mmtbx.command_line.ramalyze fixtures/bad_rama_multi.pdb json=True
cctbx-env/bin/python -m mmtbx.command_line.rotalyze fixtures/good_1crn_protein.pdb json=True
cctbx-env/bin/python -m mmtbx.command_line.rotalyze fixtures/bad_rotamer.pdb json=True
cctbx-env/bin/python -m mmtbx.command_line.cbetadev fixtures/good_1crn_protein.pdb json=True
cctbx-env/bin/python -m mmtbx.command_line.cbetadev fixtures/bad_chiral_cbeta.pdb json=True
cctbx-env/bin/python -m mmtbx.command_line.chiral_validation fixtures/good_1crn_protein.pdb json=True
cctbx-env/bin/python -m mmtbx.command_line.chiral_validation fixtures/bad_chiral_cbeta.pdb json=True
cctbx-env/bin/python -m mmtbx.command_line.omegalyze fixtures/good_1crn_protein.pdb json=True
cctbx-env/bin/python -m mmtbx.command_line.omegalyze fixtures/bad_cis_omega_cablam.pdb json=True
cctbx-env/bin/python -m mmtbx.command_line.cablam fixtures/good_1crn_protein.pdb json=True
cctbx-env/bin/python -m mmtbx.command_line.cablam fixtures/bad_cis_omega_cablam.pdb json=True
cctbx-env/bin/python -m mmtbx.command_line.cablam fixtures/bad_rama_multi.pdb json=True

# Rama-Z (plain output, no json parameter).
cctbx-env/bin/python -m mmtbx.command_line.rama_z fixtures/good_1crn_protein.pdb
cctbx-env/bin/python -m mmtbx.command_line.rama_z fixtures/bad_rama_multi.pdb

# Bond/angle/chirality outliers, plus independent five-class harness including planarity.
cctbx-env/bin/mmtbx.mp_geo fixtures/good_1crn_protein.pdb bonds_and_angles=True outliers_only=True
cctbx-env/bin/mmtbx.mp_geo fixtures/bad_bond.pdb bonds_and_angles=True outliers_only=True
cctbx-env/bin/mmtbx.python run_restraints_validation.py fixtures/good_1crn_protein.pdb
cctbx-env/bin/mmtbx.python run_restraints_validation.py fixtures/bad_bond.pdb
cctbx-env/bin/mmtbx.python run_restraints_validation.py fixtures/bad_chiral_cbeta.pdb
cctbx-env/bin/mmtbx.python run_restraints_validation.py fixtures/bad_planarity.pdb
cctbx-env/bin/mmtbx.python run_restraints_validation.py fixtures/unknown_ligand.pdb

# Explicit-hydrogen model, all-atom contacts, and clashscore.
cctbx-env/bin/mmtbx.reduce2 fixtures/good_1crn_protein.pdb approach=add add_flip_movers=False output.filename=results/good_1crn_protein_H.pdb output.description_file_name=results/good_1crn_protein_H.txt output.overwrite=True
cctbx-env/bin/mmtbx.probe2 results/good_1crn_protein_H.pdb approach=self source_selection=all output.format=json output.count_dots=True output.file_name=results/good.probe2.json output.overwrite=True
cctbx-env/bin/mmtbx.probe2 fixtures/bad_clash_H.pdb approach=self source_selection=all output.format=json output.count_dots=True output.file_name=results/bad_clash_H.probe2.json output.overwrite=True
cctbx-env/bin/mmtbx.clashscore2 model=fixtures/good_1crn_protein.pdb json=True verbose=True ignore_missing_restraints=False
cctbx-env/bin/mmtbx.clashscore2 model=fixtures/bad_clash_H.pdb keep_hydrogens=True json=True verbose=True ignore_missing_restraints=False

# Missing-ligand fail-closed checks (both exit 1).
cctbx-env/bin/mmtbx.reduce2 fixtures/unknown_ligand.pdb approach=add ignore_missing_restraints=False output.filename=results/unknown_ligand_H.pdb output.overwrite=True
cctbx-env/bin/mmtbx.clashscore2 model=fixtures/unknown_ligand.pdb ignore_missing_restraints=False json=True
```

`run_restraints_validation.py` follows the official CCTBX regression pattern using `mmtbx.command_line.load_model_and_data` and `mmtbx.validation.restraints.combined`, emitting JSON for bonds, angles, dihedrals, chiralities, and planarities. Because the generic low-level loader initially omitted the unknown UNL residue silently, the harness now first runs Reduce2 with `ignore_missing_restraints=False` and no file output. Any exception or nonzero preflight result prevents geometry output; the UNL test exits 1.

## Remaining limitations and failure receipts

1. **Legacy aggregate wrapper:** `mmtbx.holton_geometry_validation` fails with `RuntimeError: Probe could not be detected on your system` because it calls legacy Probe. See `results/good.holton.txt`. The required modern checks were run independently with Reduce2/Probe2/Clashscore2 and the named validators, so full PHENIX and legacy Probe are not blockers.
2. **Degenerate-coordinate robustness:** an initial exact atom-on-atom negative caused Reduce2 `ZeroDivisionError` during normalization (`results/bad_clash.clashscore2.txt`). It failed closed rather than passing silently. A nondegenerate 0.8 A overlap then verified actual Probe2/Clashscore2 detection. This edge-case exception should be treated as invalid input, not a successful validation.
3. **Rama-Z is global:** the one-residue Ramachandran negative is caught by Ramalyze but does not move whole-model Rama-Z out of the good range. The ten-residue negative yields nine Ramalyze outliers and suspicious whole Rama-Z `-2.41`. Do not use Rama-Z alone as a per-residue gate.
4. **Unknown-residue preflight is mandatory:** the unwrapped generic low-level loader can omit UNL and reproduce the protein-only baseline. Use the supplied fail-closed harness or an equivalent strict preflight; never set `ignore_missing_restraints=True` silently for validation acceptance.
5. **Positive baseline:** 1CRN has pre-existing covalent and CaBLAM outliers as tabulated above. The smoke test proves execution and sensitivity to added defects, not that every experimental baseline metric is zero.
6. **License eligibility:** the technical environment is runnable only within the recorded non-commercial license scope. Separate commercial licensing is required when applicable. No owner affirmation or institutional affiliation was assumed.

No unresolved technical blocker remains for the requested smoke-scoped modeler + independent-validator combination. No BACE readiness or production prediction claim is made.
