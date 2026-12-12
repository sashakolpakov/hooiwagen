# Exact acquisition improves after recomputing the square

The single frozen run passed in **1.0498 seconds**, including startup;
the calculation took 0.6280 seconds. Both frozen source hashes remained
unchanged. The reviewer checked the source without executing it before
freezing, including the inverse-metric contraction and exhaustive bounds.

The input dictionary is P1=f+x^6, P2=x^6 over Z[i], with the degree-six f
and metric specified in the [protocol](PROTOCOL.md). The algorithm searches
coefficients, rather than accepting f as its proposed answer.

| Exact test | Passing coefficient vectors | Rational span rank |
|---|---:|---:|
| Original norm | 0 | 0 |
| Recomputed square norm | 4 | 2 |

The four acquired vectors represent f,-f,if,-if, with exact threshold
ratio **128/231**. Thus they span one Gaussian polynomial equation. The
original norm of f has threshold ratio 4/3; inheriting its square would
give 16/9 and fail.

The Jensen ellipsoid gives coordinate bounds [-2,2] in four real integer
coordinates. All 625 box vectors were examined; 20 nonzero vectors lie
in the ellipsoid. Every passing vector must lie there, so the search is
complete for each declared test, without a heuristic coefficient bound.
Thirteen base/square product-Gram entries agree between independent
diagonal-chart and original-metric constructions. The run also verifies
the rounded graph power ratios 2,16/9,32/25,1024/1225 and derives the
projected polynomial demonstrating why powered Schur projection can lose
convexity.

See [results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/powered-mixture-acquisition/results.json), [process record](../../../../code/research-audits/global-unconditional-audit-2026-12-06/powered-mixture-acquisition/process.json), [frozen source
hashes](freeze.json) and [the general acquisition theorem](../POWERED_CONVEX_COEFFICIENT_ACQUISITION.md).
This is a tiny exact coefficient-enumeration control. It does not benchmark
the general convex integer optimizer or establish arbitrary-input coverage.
No old experiment was rerun or modified.
