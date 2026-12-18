# Wave 17 — BACE2 new-donor experimental census

## Status: BACE2_DONOR_CENSUS_COMPLETE_NO_MODELING_OR_DOCKING

This additive AI-assisted hobby-research dossier canonicalizes exactly **11 new experimental BACE2 entries, 20 receptor chains, 60 chain-region records and 440 target chain-residue records**. It preserves the complete dated raw packet under `analysis/bace2-donor-census-raw-2026-12-18`: exact current RCSB mmCIF bytes, response headers, UTC retrieval and failure dispositions, full sequences and revisions, full Needleman–Wunsch alignments, per-chain author/label maps, per-residue/per-altloc/per-atom ledgers, compact regional CSVs, water/ligand/helper/mutation/asymmetry inventories, and the earlier independent verification and mutation receipts. The original manifests retain **60 A175–A183 files plus 39 additive two-region files**; both original manifests are also retained, giving an original 101-file packet. Independent re-review added two byte-exact superseded verifier copies, an explicit correction record and a current additive manifest, giving **105 current raw files** without changing raw mmCIFs or scientific ledger values.

**No new predictions, modeling, coordinate transfer, refinement, docking, or biological claims occurred.** Generated models in this wave: 0; eligible states: 0; docking runs: 0; candidate promotions: 0. Overall model accounting remains **10/30 consumed and 20 remaining**. All **19 Wave 13 blockers remain unresolved**, all redocking gates are unchanged, and any next modeling scope is **not_authorized**.

## Canonical regional results

### A175–A183 / P176–T182 / G179–T182

The 180 target chain-residue records contain **17 `no_mapped_coverage`, 3 `fragment_only`, and zero atom-complete local chains**. The only segment fragments are **6UJ0A P176/V177/A178; 6UJ0B P176/V177; and 6UJ1A P176/G181/T182**. No chain covers full P176–T182 or G179–T182. **G179 and S180 remain unobserved in all 20 new chains.** These negative results and all absent flank records are retained rather than simplified away.

### A285–A288 / S286–E287

The 80 records contain **12 atom-complete local chains**: 2EWY A/B/C/D; 3ZKQ A; 3ZKX A; 3ZL7 A; 3ZLQ A/B; 6UJ0 A/B; and 6UJ1 A. There is **1 fragment-only chain (6UJ1B)** and **7 no-coverage chains**. Full NSET including both immediate flanks is complete in **11/12** core-complete chains; **6UJ0A lacks N285**. Core/full required-heavy checksums remain SE=15 and NSET=30.

### A322–A330 / M323–Y329

The 180 records contain **6 atom-complete local chains with complete MMGAGLNYE flanks**: 2EWY A/B/C/D and 3ZLQ A/B. The remaining records are **11 fragment-only and 3 no-coverage**. Core/full required-heavy checksums remain MGAGLNY=49 and MMGAGLNYE=66.

Model 1 and standard amino-acid heavy atoms are used throughout. Hydrogens/deuteriums are excluded; zero occupancy is unobserved; exact altlocs and separately tracked states are never unioned or averaged; occupancies are never promoted. Exact per-atom occupancies and B factors and every B>=80 context flag remain in the raw ledgers and the 440-row canonical residue CSV. B>=80 is context, not a completeness or validation cutoff. Immediate-flank distances use only positive-occupancy atoms on the same author chain and matching separate state.

## Source, state and combined entity boundaries

`source_provenance.json` indexes all 11 exact URLs, UTC retrieval records, bytes, SHA-256 values, current and historical mmCIF revisions, entity sequence hashes, methods, resolutions and receptor scopes. Full one-letter and three-letter sequences remain in the raw source packet. No retrieval, source-mapping or coordinate-analysis failure is omitted; resolved development failures are separately dispositioned. `state_context_inventory.json` retains title/ligand state, exact nonwater hetero and water inventories, helper classes, mutations/construct differences and chain asymmetry. No 66F is present in these 11 entries.

Together with the eight prior pinned experimental Q9Y5Z0 entities (7D5B, 6JSZ, 7D5U, 7F1G, 3ZKM, 3ZKN, 4BFB and 7N4N), the combined experimental census is now **19 Q9Y5Z0 entities**. `experimental_entity_census.json` gives exact old and new raw/report/receipt references. Prior Wave 11/14 and additive Wave 15 findings are linked only; they were not rewritten or treated as new Wave 17 raw analysis. **AlphaFold AF-Q9Y5Z0-F1 v6 is `predicted_not_experimental`, is not a donor, and is recorded only as canonical metadata without coordinates or inclusion in the 19-entity count.**

## Claim and readiness boundary

Local donor coordinates—even atom-complete coordinates with complete flanks—do **not** clear `INTERNAL_CHAIN_GAP_NO_CONSERVATIVE_ENVELOPE`, establish native 7D5B geometry, establish transferability or water/state coherence, or establish modeling/docking readiness. Deposited donor coordinates are not observed target coordinates and are not validated native-like templates. Donor waters, ligands, helpers, alternate states and chain asymmetry remain state-specific context, not target-native evidence.

The standalone standard-library verifier independently reparses all 11 raw mmCIFs, recomputes full mappings, 60 chain classifications, 440 residue ledgers, occupancies, altlocs, B factors, flanks, CSVs, source hashes and all claim/cap boundaries. It verifies the 60+39 preserved raw artifacts, both original manifests and the additive correction/supersession inventory, binds every canonical output and analysis source to `receipt.json`, freshly derives all 440 residue and 60 chain B-extrema records from raw atoms, and includes **13 mutation checks** for swapped residues, missing atoms, zero occupancy, altloc union, wrong mapping, source-hash change, omitted chains, stale/contradictory receipts, report tampering, raw-artifact deletion and a B-extrema-only mutation with internally rehashed manifests/source integrity. Online mode re-fetches the exact URLs without redirects and compares bounded bytes/hashes; offline mode forbids network access. Relocated verification uses only repository-relative evidence.

**No model or docking action was authorized or performed in Wave 17. No pose recovery, affinity, selectivity, iris efficacy, safety, reversibility, PK, clinical readiness, dose/regimen or human/animal-use recommendation is established.**
