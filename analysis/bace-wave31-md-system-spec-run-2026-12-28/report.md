# Wave 31: Draft native-control BACE1/BACE2 MD system specification and protonation audit

**Status: draft pending owner review; GPU launch remains blocked (`gpu_launch_allowed=false`, `owner_reviewed=false`).** This offline dossier fulfills the Wave 30 specification checklist for the native verubecestat (`66F`) controls only. No coordinates, topologies, trajectories, docking scores, or candidate results were generated; no Colab job ran and zero compute units were used. Distance contacts are not H-bond validation.

## Deposited structural inventory and reconciliation

| Target (Model 1, Chain A) | Resolution / pH | Observed / construct | Internal gaps (author) | Partial-heavy residues (missing heavy atoms) | Conserved disulfides (`CYX`) | Chain-A altlocs | Partner chains | Chain-A waters (full / partial) |
| --- | --- | ---: | --- | ---: | --- | ---: | --- | ---: |
| BACE1 ([RCSB 7D2V](https://www.rcsb.org/structure/7D2V), [UniProt P56817](https://www.uniprot.org/uniprotkb/P56817)) | 2.10 A / pH 6.5 | 379 / 416 | A157-168 (12) | 15 (52) | CYS155-359, CYS217-382, CYS269-319 | 0 | None | 231 / 0 |
| BACE2 ([RCSB 7D5B](https://www.rcsb.org/structure/7D5B), [UniProt Q9Y5Z0](https://www.uniprot.org/uniprotkb/Q9Y5Z0)) | 1.31 A / pH unspecified | 369 / 386 | A176-182, A286-287, A323-329 (16) | 18 (55) | CYS171-371, CYS230-395, CYS282-331 | 15 | Chain D Xaperone (112 res, 17 contacts <=4.0 A) | 342 / 13 |

In `7D5B`, raw-deposit accounting finds exactly `18` partial-heavy polymer residues totaling `55` missing heavy atoms, matching the Wave 28/29 `55` rebuilt heavy atoms (+ `1` terminal `PRO397:OXT`) to the single atom. All six intramolecular disulfides have canonical crystal S-S distances (`2.0437-2.1342 A`) and must be explicitly bonded as `CYX` in any MD topology.

## Internal gap geometry and candidate representation policies

| Target | Gap (author) | Length | Flanks | C-N / CA-CA (A) | Min dist to `66F` / dyad (A) | Nearby disulfide / partial flank |
| --- | --- | ---: | --- | --- | --- | --- |
| 7D2V | `A157-168` | 12 | `GLY156..SER169` | 7.365 / 8.1319 | 8.7932 / 12.9269 | CYS155-CYS359 |
| 7D5B | `A176-182` | 7 | `LEU175..ASN183` | 7.3485 / 8.9761 | 9.24 / 14.9668 | CYS171-CYS371 |
| 7D5B | `A286-287` | 2 | `ASN285..THR288` | 3.3167 / 6.1465 | 22.0616 / 25.4598 | CYS282-CYS331; ASN285 partial |
| 7D5B | `A323-329` | 7 | `MET322..GLU330` | 8.0754 / 7.4491 | 11.4983 / 17.0191 | CYS282-CYS331; GLU330 partial |

Two strictly segregated representation options are specified in `system_spec.json` and `residue_maps.json` for owner selection:

1. **Option A (`neutral_capped_deposited_segments`)**: retain only deposited observed polymer segments (`2` segments in `7D2V`, `4` in `7D5B`) with neutral `ACE`/`NME` caps at every internal break and terminal truncation. Zero loop coordinates are invented, but `7D2V:GLY156` sits one residue from `CYS155-CYS359` and `7D5B:A286-287`/`A323-329` straddle `CYS282-CYS331` with partial-heavy flanking residues `ASN285` and `GLU330`.
2. **Option B (`segregated_loop_modeled_full_construct`)**: model internal gaps (`12` residues in `7D2V`, `16` in `7D5B`) and missing sidechain heavy atoms (`52` / `55`) strictly inside a separate `modeled_coordinates/` tree with per-atom origin tags (`deposited_observed`, `rebuilt_sidechain`, `modeled_internal_loop`). Modeled coordinates are never mixed with deposited coordinates.

## Partner chain, alternate sites, heteroatoms, and waters

- **Alternate conformations (`7D5B`):** all `15` split-occupancy (`0.50/0.50`) polymer residues are catalogued in `system_spec.json`. Binding-site `THR245` (`3.3141 A` to `66F`) and `ILE134` (`3.6606 A`) define the four primary states (`AA`, `AB`, `BA`, `BB`); second-shell `MET168` (`7.7596 A`) and `GLN320` (`8.2960 A`, two residues before gap `A323-329`) are flagged for sensitivity checks; the `11` distal altlocs default to `A`.
- **Crystallographic partner (`7D5B` Chain D Xaperone):** `19.5816 A` from `66F` and `16.0392 A` from the dyad, yet forms `17` direct `<= 4.0 A` contacts with `A:75..163` behind the flap (closest `D:SER212:OG - A:GLU98:OE2` = `2.5294 A`). The spec pairs a monomeric stripped-Chain-D default (with optional weak restraint ablation on `A:75-163`) against a retained-Chain-D interface control.
- **Heteroatoms and cryoprotectants:** strip `7D2V` `IOD501-503` and `GOL504-505` (`>= 11.397 A` from `66F`) and `7D5B` `CL402` (`strip_replace_with_bulk_0_15M_NaCl`); `NA404` (`24.783 A` from `66F`, policy `strip_default_with_retention_sensitivity_option`) is metal-coordinated to `PRO39:O`/`ARG72:O` and documented for optional retention sensitivity. Crucially, `7D5B` `EDO403` sits `3.2877 A` from `66F` (`6.0628 A` from the dyad, policy `strip_and_verify_pocket_hydration`) and must be stripped with explicit verification of pocket water replacement during equilibration.
- **Crystallographic waters:** retain full-occupancy active-site/buried waters (`7D2V`: `231` full-occ, highlighting `HOH722` `2.8665 A` to `ASP228:OD2` and `HOH682` `2.788 A` to `66F:O11`; `7D5B`: `342` full-occ with `13` partial-occ excluded, highlighting `HOH571` `2.6908 A` to `ASP241:OD2`, `HOH579` `2.6983 A` to `66F:O27`, and `HOH727` `2.9687 A` to `66F:O11`), paired against a stripped-water negative control.

## PROPKA 3.5.1 protonation diagnostic and Wave 28 attribution

| Target / state | `66F` | Chain D | N-term dyad Asp pKa | C-term dyad Asp pKa | Higher-pKa Asp | Exposed-break `BBN` warnings |
| --- | --- | --- | ---: | ---: | --- | --- |
| `7D2V A` | apo | no | ASP32 = 7.70 | ASP228 = 4.43 | ASP32 | A:SER169 |
| `7D2V A` | holo | no | ASP32 = 8.95 | ASP228 = 5.15 | ASP32 | A:SER169 |
| `7D5B AA` | apo | no | ASP48 = 7.54 | ASP241 = 4.53 | ASP48 | A:ASN183, A:GLU330, A:THR288 |
| `7D5B AA` | apo | yes | ASP48 = 7.54 | ASP241 = 4.53 | ASP48 | A:ASN183, A:GLU330, A:THR288 |
| `7D5B AA` | holo | no | ASP48 = 8.74 | ASP241 = 5.28 | ASP48 | A:ASN183, A:GLU330, A:THR288 |
| `7D5B AA` | holo | yes | ASP48 = 8.74 | ASP241 = 5.28 | ASP48 | A:ASN183, A:GLU330, A:THR288 |
| `7D5B AB` | apo | no | ASP48 = 7.53 | ASP241 = 4.52 | ASP48 | A:ASN183, A:GLU330, A:THR288 |
| `7D5B AB` | holo | no | ASP48 = 8.74 | ASP241 = 5.28 | ASP48 | A:ASN183, A:GLU330, A:THR288 |
| `7D5B BA` | apo | no | ASP48 = 4.50 | ASP241 = 7.49 | ASP241 | A:ASN183, A:GLU330, A:THR288 |
| `7D5B BA` | holo | no | ASP48 = 8.68 | ASP241 = 5.28 | ASP48 | A:ASN183, A:GLU330, A:THR288 |
| `7D5B BB` | apo | no | ASP48 = 4.50 | ASP241 = 7.49 | ASP241 | A:ASN183, A:GLU330, A:THR288 |
| `7D5B BB` | holo | no | ASP48 = 8.68 | ASP241 = 5.28 | ASP48 | A:ASN183, A:GLU330, A:THR288 |

All `12` diagnostic cases strip crystallographic waters and every non-`66F` heteroatom, retain only Chain A except the two `AA` controls that also retain Chain D, and force all `7D5B` altlocs other than varied `ILE134`/`THR245` to conformer `A`. These static PROPKA estimates are state-selection hypotheses, not experimental pKa measurements or free-energy results.

Three diagnostic findings motivate the protonation matrix in `protonation_audit.json`:

1. **Apo `ILE134` altloc inversion vs holo convergence (`7D5B`):** in apo `AA`/`AB`, PROPKA assigns elevated pKa to `ASP48` (`7.54`/`7.53`) over `ASP241` (`4.53`/`4.52`); switching `ILE134` to altloc `B` (`BA`/`BB`) inverts the assignment to `ASP48 = 4.50` and `ASP241 = 7.49`. With `66F` bound (holo), all four states converge to `ASP48 = 8.68-8.74` and `ASP241 = 5.28` (`0.00` pKa shift from Chain D in `AA`).
2. **Wave 28 dianionic attribution:** the pinned Wave 28 log (`7D5B_AA_pdb2pqr.log`) ran `pdb2pqr30 --ff=PARSE --with-ph=7.0` without `--titration-state-method=propka`, assigning static `ASP48(-)/ASP241(-)` alongside neutral `66F(0)` (net `-2`).
3. **RDKit-verified `66F` microstates:** neutral `66F(0)` (`C17H17F2N5O3S`, InChIKey `YHYKUSGACIYRML-KRWDZBQOSA-N`) and N8-protonated amidinium `66F(+1)` (`C17H18F2N5O3S+`, InChIKey `YHYKUSGACIYRML-KRWDZBQOSA-O`) both preserve `(5R)` stereochemistry and exact 28-heavy-atom correspondence. The spec declares `8` dyad x ligand microstates led by the `3` charge-balanced `-1` states (`D1_ASH__D2_ASP__66F_0`, `D1_ASP__D2_ASH__66F_0`, `D1_ASP__D2_ASP__66F_plus1`) plus the archival `-2` control.

## Parameter sources and prerequisites still blocking GPU launch

- **Proposed parameters (draft, unreviewed):** `AMBER ff14SB` protein (`CYX` disulfides, `ACE`/`NME` caps if Option A) + `TIP3P` or `OPC3` water + Joung-Cheatham `0.15 M NaCl`; native `66F(0)` and `66F(+1)` parameterized separately with `OpenFF 2.2.0 (Sage)` + `AM1-BCC` (fallback `GAFF2` + `AM1-BCC`), asserting exact 28-heavy-atom and `(5R)` stereo retention.
- **Still blocked before any Colab GPU run:** (1) `OWNER_REVIEW_PENDING` on gap Option A vs Option B, Chain D policy, water policy, and force-field pins; (2) `LOCAL_MD_RUNTIME_UNINSTALLED` (`openmm`, `pdbfixer`, and `openff` are not installed in `.venv`, so topology verification and the local CPU smoke test have not executed); (3) all `19` Wave 13/29 structural blockers and failed native controls remain unchanged (`native_gate_cleared=false`, `candidate_promotion_allowed=false`).

## Reproduce and verify offline

```bash
.venv/bin/python -B analysis/build_bace_md_system_spec.py --check
.venv/bin/python -B analysis/verify_bace_md_system_spec.py --offline --manifest-sha256 <manifest-sha256> --json
.venv/bin/python -B analysis/verify_bace_md_system_spec.py --offline --self-test --json
.venv/bin/python -B -m unittest analysis.test_bace_md_system_spec -v
```

This AI-assisted computational specification is part of a personal hobby and learning project and provides no treatment, efficacy, safety, wet-lab, or clinical authorization.
