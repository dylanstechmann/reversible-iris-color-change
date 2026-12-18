# Wave 18 — 7D5B missing-segment covalent-envelope box analysis

## Status: PREPARATION_BLOCKED

Independent-review correction: raw 7D5B chemical-component records prove GLU OE2–HE2 and TYR CZ–OH/OH–HH; GLU HE2 is now included and nonexistent TYR CZ–HZ is removed. Corrected GLU287 OE2 has C-side radius 14.300000001 A, anchor-box distance 14.276166783913 A and 1 A sensitivity margin -0.023833217087 A; N-side margin is also negative. Therefore A286–287 is UNKNOWN and its blocker remains. The initial positive-clearance result is superseded but preserved under analysis/wave18-review-history-2026-12-18.

This additive AI-assisted geometry-only packet analyzes exactly 7D5B chain-A A176–182 (PVAGSGT), A286–287 (SE), and A323–329 (MGAGLNY). A176 and A323 are unresolved controls. No donor/template coordinates, alignments, coordinate transfer, conformer generation, PDB2PQR, MODELLER, ESMFold, refinement, receptor conversion, docking, network/model calls, or biological inference were used.

Every standard heavy atom is represented in an exact named amino-acid covalent graph. Every internal residue heavy-atom graph and every per-parent named-H inventory is independently checked against raw chemical-component atom/bond records; terminal OXT/HXT and internal peptide N-terminal hydrogens are handled explicitly. Every internal peptide bond and both observed immediate-flank peptide connections use a documented uniform 2.0 A upper length, including chemistry margin. Weighted shortest paths start at the actual positive-occupancy model-1 N-side carbonyl C or C-side amide N. Each heavy-atom ball also covers all standard attached hydrogens by an explicit 1.3 A extension. Radii are analytically inflated by 1.0 A sensitivity plus 1e-9 A floating-point tolerance; neither radii nor box are shrunk.

Anchor altlocs are evaluated as the full Cartesian product of every admitted positive-occupancy N-anchor state × every admitted C-anchor state, with unique N:/C: pair identities. Each directional bound is evaluated by exact N/C anchor-hypothesis membership in every pair, never by a last-pair map. Every pair must provide at least one valid N- or C-side exclusion for every atom; one clearing pair cannot hide another overlapping pair. The present six anchors form the explicit N:blank|C:blank pair and no actual state is hidden.

For every atom/direction/anchor state, the exact anchor-to-box distance uses the clamped closest point on the unchanged 26 A AABB. A strictly positive distance-minus-inflated-radius margin certifies that one ball is disjoint from the box. The best valid N/C result is selected within each coherent state, and the worst admitted state determines the atom outcome; pairwise ball overlap, averaged radii, tangency, missing atoms, nonfinite values, disconnected graphs and ineligible anchors never certify clearance.

## Actual outcomes

- **A176-182 / PVAGSGT:** `UNKNOWN`; 40 standard heavy atoms and 39 named standard attached hydrogens covered; worst required-margin: not applicable (UNKNOWN).
- **A286-287 / SE:** `UNKNOWN`; 15 standard heavy atoms and 12 named standard attached hydrogens covered; worst required-margin: not applicable (UNKNOWN).
- **A323-329 / MGAGLNY:** `UNKNOWN`; 49 standard heavy atoms and 46 named standard attached hydrogens covered; worst required-margin: not applicable (UNKNOWN).

The derivative blocker list contains all **19** historical records; **zero gap blockers are cleared**. Historical Wave13 and Wave17 packets and their expected 19-blocker receipts are unchanged. Any overlap/tangent/UNKNOWN is a failure to certify exclusion, not evidence of a real clash or a biological negative.

## Claim boundary

Clearance means only box exclusion under the declared graph-length, hydrogen and sensitivity assumptions. It does not establish observed/native segment geometry, loop closure, steric validity, binding, pose recovery, affinity, selectivity, iris efficacy, safety, reversibility, pharmacokinetics, clinical readiness, dose/regimen, or human/animal-use recommendations. `native_segment_geometry_established=false` and `missing_coordinates_assigned=false`.

Model accounting remains 10/30 consumed and 20 remaining; Wave18 consumed zero slots. Eligible states, docking runs and candidate promotions remain zero. `coordinate_transfer_invoked=false`, `model_generation_invoked=false`, next modeling is `not_authorized`, and every redocking gate is unchanged.

The standalone standard-library verifier independently reparses raw mmCIF and native SDF, recomputes the box, raw-template-validated graphs and named-H inventories, coherent altloc combinations, paths, radii, exact AABB distances, per-atom margins, classifications and derivative blockers. Thirty focused synthetic/adversarial checks cover straight/branched graphs, both directions, peptide/off-by-one edges, raw acidic/polar templates, omitted sidechains/hydrogens/atoms, occupancy/full-Cartesian-altloc/partial anchors, face/edge/corner/tangent boxes, NaN/disconnected graphs, radius/box/center/tolerance tampering, swapped anchors, control-clearing and unrelated-blocker edits. Derive-level regressions cover all-four-pair clearance, AA/BB-clear with AB-overlap, unmatched N:A/C:B and unchanged blank-pair membership; a verifier-source mutation disables the primary analysis comparison to ensure the semantic regression fails. Seven semantic mutations execute full offline dossier verification with consistently updated receipt/canonical pins; byte-hash rejection is separate. Deterministic clean regeneration, offline and no-network online-labelled verification, relocated exact archives, historical 14/85/21 unified accounting and additive Wave18 integration are required.
