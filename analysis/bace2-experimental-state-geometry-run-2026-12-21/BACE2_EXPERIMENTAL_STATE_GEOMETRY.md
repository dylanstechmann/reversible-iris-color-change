# Wave 20 — BACE2 experimental-state geometry

## Status: BACE2_EXPERIMENTAL_STATE_GEOMETRY_COMPLETE_PREPARATION_BLOCKED

This additive AI-assisted hobby-research lane independently reparses the pinned raw **7D5B** and **7D2V** mmCIFs and native **66F** reference SDFs. It uses only the deposited model-1 frame: no alignment, coordinate generation, refinement, conversion, docking, structure download, package installation, credentials or Research Desk use occurred.

## Local experimental-state evidence

All **15** deposited 7D5B altloc residues are retained as **30 separate A/B local heavy-atom evidence records**, not receptor candidates. Each uniform inventory contains **117 alternate heavy atoms** at 0.5/0.5 occupancy; zero occupancy is unobserved and no union, averaging, A promotion or occupancy rewrite is allowed. Full entry/model/auth+label chain/entity/auth+label residue/insertion/atom/altloc identities and coordinate/source hashes are retained.

The status distribution is **{'MEASURED_NOT_INDEPENDENTLY_VALIDATED': 30}**. Raw connectivity, bond lengths, two-edge angles, signed chirality triple products, least-squares planarity RMS, available peptide omega values, direct heavy-atom distances and native contacts are measurements only. The extended polymer graph records **60 peptide C-N covalent bond-length measurements** separately and retains **60 close polymer-covalent exclusions** at 2.2 A. Covalent bonds and 1-3 polymer neighbours are excluded from the nonbonded inventory, which contains **0 nonbonded direct-heavy-overlap pairs**; a synthetic 1-3 exclusion and a genuine interresidue nonbonded injection are both regression-tested. No raw peptide measurement is deleted. Deposited chemical-component records provide connectivity and stereo flags but no numeric ideal bond/angle restraints or independent geometry validator. Missing hydrogens, restraints or validators remain **UNRESOLVED** and never become a pass. No clash score, whole-receptor geometry validation, all-atom clash validation, quality rank, affinity/selectivity inference or global physical-conformer claim is made.

ILE134 native-contact counts remain **8/1** for A/B with CD1–C3 minima **3.6606/3.7172 A**. THR245 remains **14/14**, with A CG2–C20 **3.3141 A** and B OG1–C20 **3.4723 A**. Equal counts are not equivalent chemistry.

## Planning-control correction — explicitly retained

The earlier planning table was unsupported and has been corrected, not used to tune thresholds or weaken gates. Its old values were native-contact **218/230/159/187**, positive-water **238/268/192/222**, and water heavy-contact **20/48/0/16**. Raw mmCIF recomputation and the pinned Wave13 exact candidate artifacts independently agree on the corrected values below. `planning_control_correction.json` preserves both tables, source hashes, and exact four-record comparison evidence. No Wave13 artifact was modified.

## Four existing local candidates and waters

Only the four existing ILE134/THR245 combinations **AA, AB, BA and BB** are aggregated. The other 13 altloc residues remain separate unresolved evidence; no 2^15 enumeration or matching-letter coherence is inferred. Corrected candidate native-contact **PAIR** counts at inclusive 4.5 A are **AA 186 / AB 186 / BA 179 / BB 179**. Candidate receptor-positive-water contact **PAIR** counts at inclusive 4.5 A are **3186/3188/3188/3190**. Candidate receptor-water heavy-atom contact **PAIR** counts at inclusive 2.2 A are **0/0/0/0**.

Pair counts are never interchanged with unique-water counts. The separate unique-water controls are **349 unique positive waters with at least one receptor contact per candidate**, and **0 unique waters with a receptor heavy-atom contact at or below 2.2 A**. All four complete raw-derived candidate records, including complete water audits, are independently projected onto the Wave13 schema and required to equal the pinned Wave13 artifacts exactly. These are raw measurements, not plausibility, energy or docking-readiness scores.

The target retains **355 positive waters = 342 full + 13 partial**, **12** full-occupancy displaced sensitivity waters, and separate chain-D helper control with **180 waters**. Partial IDs are **501, 636, 684, 702, 756, 779, 798, 800, 801, 807, 821, 850, 854** and are never promoted. Displaced IDs are **502, 534, 560, 571, 579, 580, 587, 648, 658, 727, 793, 797**. 7D2V remains only the existing BACE1 blank-altloc native control with zero altloc residues and 231 full waters including nine displacement-sensitivity waters; it is not prepared.

## Preservation and no-action boundary

next_modeling_scope=not_authorized; all 19 blockers remain unresolved; four candidates remain ineligible with **0 eligible receptor states**; Wave12 remains **80 planned / 0 actual docking runs**; and there are **0 candidate promotions**. Both native-contact altloc blockers, `OTHER_ALTLOC_COHERENCE_UNRESOLVED`, all gaps/sidechains and partial-water restrictions remain. All three Wave18 outcomes remain **UNKNOWN**. Model accounting remains **10/30 consumed, 20 remaining**, with zero Wave20 models, refinements, transfers, conversions or docking runs. No donor clearance/transfer or clinical, PMEL, pigment, PK, safety, reversibility, dosing or human-use claim is made.

The independent verifier reparses raw sources and recomputes every scientific record, checks strict receipt SHA-256 and exact inventory, runs **75 ordered adversarial mutations**, requires deterministic regeneration and exact relocated-archive verification, and fails closed on stale receipts at execution start. Ten historical dossiers, including pair-readiness, are pinned to independent base-commit `0ac1467eef599c3c87950d2140e2248f5b0f7d44` tree/count constants covering **373 files**; current-disk additions, deletions, receipt edits and content edits fail even after Wave20 rehashing. Finalization synchronizes the release receipt across workflow, analysis index, unified spec and unified test, and exact canonical workflow bytes plus cheap cross-file pin equality reject comment/no-op, deletion, reordering and mixed-generation substitutions.
