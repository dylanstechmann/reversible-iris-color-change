# Wave 18 — 7D5B missing-segment covalent-envelope box analysis

## Status: PREPARATION_BLOCKED

This additive AI-assisted geometry-only packet analyzes exactly 7D5B chain-A A176–182 (PVAGSGT), A286–287 (SE), and A323–329 (MGAGLNY). A176 and A323 are unresolved controls. No donor/template coordinates, alignments, coordinate transfer, conformer generation, PDB2PQR, MODELLER, ESMFold, refinement, receptor conversion, docking, network/model calls, or biological inference were used.

Every standard heavy atom is represented in an exact named amino-acid covalent graph. Every internal peptide bond and both observed immediate-flank peptide connections use a documented uniform 2.0 A upper length, including chemistry margin. Weighted shortest paths start at the actual positive-occupancy model-1 N-side carbonyl C or C-side amide N. Each heavy-atom ball also covers all standard attached hydrogens by an explicit 1.3 A extension. Radii are analytically inflated by 1.0 A sensitivity plus 1e-9 A floating-point tolerance; neither radii nor box are shrunk.

For every atom/direction/anchor state, the exact anchor-to-box distance uses the clamped closest point on the unchanged 26 A AABB. A strictly positive distance-minus-inflated-radius margin certifies that one ball is disjoint from the box. The best valid N/C result is selected per atom; pairwise ball overlap, averaged radii, tangency, missing atoms, nonfinite values, disconnected graphs and ineligible anchors never certify clearance.

## Actual outcomes

- **A176-182 / PVAGSGT:** `UNKNOWN`; 40 standard heavy atoms and 39 named standard attached hydrogens covered; worst required-margin: not applicable (UNKNOWN).
- **A286-287 / SE:** `DISJOINT_UNDER_ASSUMPTIONS`; 15 standard heavy atoms and 11 named standard attached hydrogens covered; worst required-margin: 1.276166782913 A.
- **A323-329 / MGAGLNY:** `UNKNOWN`; 49 standard heavy atoms and 47 named standard attached hydrogens covered; worst required-margin: not applicable (UNKNOWN).

The derivative blocker list contains **18** records: the historical 19 records minus only independently cleared gap records. Historical Wave13 and Wave17 packets and their expected 19-blocker receipts are unchanged. Any overlap/tangent/UNKNOWN is a failure to certify exclusion, not evidence of a real clash or a biological negative.

## Claim boundary

Clearance means only box exclusion under the declared graph-length, hydrogen and sensitivity assumptions. It does not establish observed/native segment geometry, loop closure, steric validity, binding, pose recovery, affinity, selectivity, iris efficacy, safety, reversibility, pharmacokinetics, clinical readiness, dose/regimen, or human/animal-use recommendations. `native_segment_geometry_established=false` and `missing_coordinates_assigned=false`.

Model accounting remains 10/30 consumed and 20 remaining; Wave18 consumed zero slots. Eligible states, docking runs and candidate promotions remain zero. `coordinate_transfer_invoked=false`, `model_generation_invoked=false`, next modeling is `not_authorized`, and every redocking gate is unchanged.

The standalone standard-library verifier independently reparses raw mmCIF and native SDF, recomputes the box, graphs, coverage, paths, radii, exact AABB distances, per-atom margins, classifications and derivative blockers. Focused synthetic/adversarial mutations cover straight/branched graphs, both directions, peptide/off-by-one edges, omitted sidechains/hydrogens/atoms, occupancy/altloc/partial anchors, face/edge/corner/tangent boxes, NaN/disconnected graphs, radius/box/center/tolerance tampering, swapped anchors, control-clearing and unrelated-blocker edits. Deterministic clean regeneration, offline and no-network online-labelled verification, relocated exact archives, historical 14/85/21 unified accounting and additive Wave18 integration are required.
