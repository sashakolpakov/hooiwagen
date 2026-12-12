# Index-four orbit products: one frozen run

The [single run](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-index-four-orbit-products/run/outer_process.json) and [independent checker](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-index-four-orbit-products/run/independent_results.json)
passed. All 36 input-derived offers were processed and reduced to four distinct
projective/Galois rays. All four exact sharp gates refused. The frozen software
result remains **UNKNOWN 3–9**, with its original basis witness of energy 9 and
no main child acquired. The separate [saved-base metric argument](../PERTURBED_UNARY_METRIC_BASE_PROVENANCE.md)
proves the stronger analytic interval **7–9**; it did not change this run's
protocol, inputs, dictionary or inherited software bound.

This is a completed finite acquisition test, not a global selector or a solution
of the remaining unary input. There were no failures, timeouts, retries, numerical
precision ceilings or historical mathematical replays. All refusals are retained.

## Acquired rays and exact decisions

The input is `perturbed_nonprincipal_degree32`: ordinary dimension 32,
E=Q(zeta64), F=Q(zeta16), and F-rank four. The cyclic chart has index 37,249;
the source is its complete fractional coordinate lattice. Each local orbit
product has degree four; its Gaussian relative norm has degree 16. No degree-16
coefficient expansion or candidate powers were used.

The gate tests the exact sign of

    8^4 U − Norm(A),

where A is the complete image ideal of the acquired covector and U is the
product of the four selected local maxima. Equivalently, its reduced score is
R=8^4 U/Norm(A), the positive fourth root of the normalized squared-norm score.
All four signs below are strictly positive. The complete exact algebraic values,
coefficients and signed-chain certificates remain in the linked records and in
[POST_RUN_SUMMARY.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-index-four-orbit-products/POST_RUN_SUMMARY.json); no floating evaluation was needed.

| Ray | First offer, zero based | Covector source | Norm(A) | Four winning indices | Exact gate |
|---|---:|---|---:|---|---|
| [0](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-index-four-orbit-products/run/row_000.json) | 0 | X0 | 1/37249 | 2,2,1,3 | R > 1 |
| [1](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-index-four-orbit-products/run/row_001.json) | 4 | Metric covector of original e0 | 1/15752961 | 3,1,0,0 | R > 1 |
| [2](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-index-four-orbit-products/run/row_002.json) | 34 | Metric covector of original e30 | 1/30448904 | 0,3,0,0 | R > 1 |
| [3](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-index-four-orbit-products/run/row_003.json) | 35 | Metric covector of original e31 | 1/1540642 | 0,1,0,1 | R > 1 |

Each image ideal used all 32 original source images. Its exact orbit-product
value ideal is recorded as A^4, without a principal generator or expanded ideal
power. The four image denominators are respectively 193, 21, 7612226 and 1540642.
The deduplication keeps the first offered representative and supplies an exact
rotation/scale witness for every duplicate.

The separately recorded first Fock diagnostics also refuse. Their full
normalized squared-norm scores, in ray order, are exactly:

```
531819805516269887166182997484556911327511538827264 / 45593504056101228129372775761
927375318714129997465911296 / 81
261475899081613185468153160524200148992 / 81
506578977733039961524597110279036207104 / 81
```

These diagnostic scores are not the fourth-root scores R in the table. Under
the same unconditioned norm reference, powering any of these four rays cannot
make this strict test pass. This does not exclude other covectors, coefficient
combinations or arithmetic cuts.

## Controls and coverage

All four [positive controls](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-index-four-orbit-products/run/controls.json) completed:

| Control | Reduced sharp score | First Fock score | Additional check |
|---|---:|---:|---|
| Canonical cap 4 | 1, exact boundary | 32/3 | All four local branches tie; energy-4 word has nonzero unit product |
| Canonical cap 2 | 1/2, pass | 2/3 | Permanent/24 normalization; saturated ordinary-rank-6 child |
| Fractional chart, cap 2 | 1/2, pass | 2/3 | Chart and raw-child index 257; unrestricted rational parameter saturation |
| Mixed branches, cap 2 | Strictly greater than 1 | 21307424/81 | Winners 0,3,1,3; real exponents 1,19,21,23 |

The two passing controls each acquired all four isometric child transports and
verified lower bound 1. The independent checker rejected all four fixed
corruptions: altered image norm, wrong mixed winner, omitted saturation, and a
false unary determinant bound on a rank-three module. The last control first
checks its valid lower-1/energy-1 fixture outside the rejection catcher.

Main positive-gate acceptance, ordinary-rank-24 child acquisition, main witness
improvement and exact-minimum readout were **not exercised**. Rank-three
saturation, Smith/Gershgorin bounds and J-transports were exercised only by the
small controls. Interrupted-stage, malformed-output and process-failure paths
were reviewed statically but were not exercised by this completed run.

## Work, bits and costs

The main direction phase acquired four full image ideals (128 source images),
96 permanent terms, 16 signed chains, 232 polynomial divisions and 1,462
polynomial endpoint evaluations. Its explicit field instrumentation records
3,340 multiplications, 117,530 coefficient products and 13 inversions.
The separate 36-offer dictionary records 1,951 multiplications, 38,018 coefficient
products and 1,084 inversions. These counters do not count FLINT/Fraction internals.
All completed and refused directions are included.

The independent checker verified eight complete gates and eight diagonal
quartic contractions, using 143 monomials, plus 36 offers, 11 Smith image-index
checks, two primitive intersections and eight child transports. Its totals
include corruption attempts: 27 signed chains, 294 remainder identities and
89 sign decisions. The shared field setup certifies all 20 real-root intervals
across degrees 4 and 16. There was no old producer, checker or verifier replay.

The largest recorded payload numerator/denominator length was **867 bits**.
The instrumented polynomial operand/result maximum was also 867 bits. These
are not peak arithmetic-memory measurements. Per-ray payload maxima were
708, 599, 809 and 867 bits.

| Charged interval | Seconds |
|---|---:|
| Input/control constructor | 0.012362042 |
| Constructor plus source/input prepublication | 0.040570458 |
| Preparation process, cap 5 | 0.426048542 |
| Controls process, cap 15 | 0.356147292 |
| Directions process, cap 60 | 1.156579417 |
| Readout process, cap 15 | 0.202076042 |
| Producer envelope | 2.151739333 |
| Checker process, cap 120 | 1.498979250 |
| Checker internal | 1.298202500 |
| Panel envelope | 3.657913333 |
| **Whole run after sealing, cap 225** | **3.791010375** |

Startup, imports, hashing, serialization and failed mathematical tests are charged.
The intervals above overlap: the constructor is inside prepublication, and stage,
checker and panel times are inside the outer run. Do not add nested times twice.

Inherited acquisition and power-run envelopes remain separately charged at
35.210821750 s and 13.054707291 s. Their respective source prepublication costs
were 0.100704041 s and 0.021378958 s, including constructors 0.097190625 s and
0.007828250 s. Earlier saved-child envelopes of 0.242367667 s and 1.762358750 s
remain separately identified in the provenance. This is not a cold-run claim.

## Integrity and review

The implementer's read-only audit matched all **89 sealed hashes**, all
68 initial-inventory entries (1,406,680 bytes) and all 75 final-inventory entries
(1,422,327 bytes), plus duplicated process/result/log bindings. Six checkpoints
remain; no orphan temporary was found. The inventories have their stated
exclusions for mutable/future outer artifacts; outer/completion records bind
those separately. [POST_RUN_SUMMARY.json](../../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-index-four-orbit-products/POST_RUN_SUMMARY.json) records this
metadata audit and every exact per-ray value without rerunning mathematics.

The [protocol](PROTOCOL.md), [source schema](SOURCE_SCHEMA.md),
[source reviews](SOURCE_REVIEW.md) and [independent design review](PROPOSAL_INDEPENDENT_REVIEW.md)
preceded the one seal and one execution. All those files and theorem dependencies
are now frozen. The completed [independent read-only postreview](INDEPENDENT_REVIEW.md)
confirms the hashes, accounting, exact refusals and stated limits without replay.
Root fully read this report, the metadata summary, independent postreview
and saved aggregate/checker/outer records. No mathematical execution was
repeated for those reviews.

```
freeze:      8759ca7a137e6dd1410e85f6fb2e2432775c31fba936b3e2c76bd1fb3a9984b0
results:     a2c3349c8b8d9b5d5185311ac3bd3d0bb6865c2f08e43627e4b57c37ff53a138
independent: b07ce10c55e51ab6c1c84189e20e018b7abb8ab2d0626c0b27e9b96ac6be43b7
```
