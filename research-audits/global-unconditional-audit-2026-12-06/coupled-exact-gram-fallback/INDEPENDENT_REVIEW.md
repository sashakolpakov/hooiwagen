# Independent post-run review

The single sealed run and the independent full tree replay both passed.
The original 32-dimensional coupled input has exact minimum **44**. The
producer found its sole strict improvement at processed node 17,659 and
then exhausted the remaining strict-improvement tree. Its final stop code
is zero and its frontier is empty. This is a bounded ordinary enumeration
result, not a quasipolynomial algorithm or an extrapolated performance claim.

The independently reconstructed search used the verified original G,
saved unimodular U, and exact rational square completion. It followed
every interval and chronological incumbent change, including the stricter
cap after the improvement. It imported no producer or historical solver.
The complete matching counts are:

| Quantity | Count |
|---|---:|
| Processed nodes | 790,092 |
| Candidate offers | 790,091 |
| Leaves / nonzero leaves | 2 / 1 |
| Used-cost rejections | 3 |
| Empty intervals | 178,524 |
| Grid tightenings | 0 |
| Improvements | 1 |
| Digest events | 2,370,276 |

The matching event digest is 1514139613850735798. It is an ordering check;
the independent exhaustive tree computation supplies the exclusion proof.
The three corruptions of the original word, square completion and digest
binding were rejected. No timeout, partial-replay, node-budget or
inherited-lower-stop branch was exercised by this completed run.

Read-only postreview recomputed all **34 sealed hashes**, all **12 initial
inventory** entries and all **17 final inventory** entries, with no mismatch.
It also directly evaluated the saved original-coordinate witness to energy
44, checked its U-transport from the recorded reduced coordinates, and
checked the final checkpoint/payload binding. This postreview did not
rerun the producer, checker, LLL or any search tree.

Nested timings are reported separately rather than added twice:

| Scope | Seconds |
|---|---:|
| Outer run wrapper | 35.231071833 |
| Panel through completion | 35.155306500 |
| Preparation process / internal | 0.402641250 / 0.061733375 |
| Producer process / internal | 19.251349333 / 19.086043958 |
| GP subprocess | 19.056111125 |
| Independent checker process / internal | 15.493976250 / 15.346734166 |

The GP-reported core elapsed time is 18.983 seconds. The independently
replayed tree and all source/provenance checks are included in the checker
timing. Inherited earlier stages are already recorded in input.json and
must not be counted again as disjoint work when combining total costs.

Bindings:

* freeze.json: `052c895658bb74cd90addd4c02af53e969a53c7deebb905cf269b796c08a8088`
* run/results.json: `da2e6de6d76245f1658ce25e0441f03f9281989ab6fd34096301c89e95590c4c`
* run/independent_results.json: `f6f3a2c07137fdecc7af521c8ec71b534cd5bdad1cba563c3b84bf2f2f1999c9`
* run/producer.json: `c03650aec8813ff52695ebc8056c58813c749f5c5a22c7b754220d032272683e`
* run/final_inventory.json: `c6488288489c90cd6045116eb230c7990a5ce47598d2ba1567facb0e25be34fe`

All older frozen UNKNOWN intervals and their costs remain unchanged.
This new result supplies the exact value for their same original input;
it does not retroactively promote an incomplete older method to success.
