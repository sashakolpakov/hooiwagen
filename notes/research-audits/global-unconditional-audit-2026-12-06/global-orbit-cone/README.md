# Exact symmetry pruning on arbitrary marked Grams

[orbit_cone_v2.py](../../../../code/research-audits/global-unconditional-audit-2026-12-06/global-orbit-cone/orbit_cone_v2.py) is an exact classical search for a positive
integral Gram G and compatible integral dyadic action J. It assumes neither a
free ring basis nor a coefficient chart, restricted condition number, or random
input. It has **no quasipolynomial running-time guarantee**. A completed call
certifies the shortest shell; a stopped call returns only a checked incumbent.

The implementation extends ordinary exact LDL enumeration with scalar-orbit
symmetry breaking. Both ideas have prior implementations in this repository;
this is a combined implementation and arithmetic optimization, not a claim to
have invented symmetry breaking or a new general complexity theorem.

## Correctness of the global cut

Work after a verified unimodular basis change U. Transport both objects:
G'=U^T G U and J'=U^-1 J U. Initialization calls only `qflllgram`, verifies U,
and takes a least-energy basis column as incumbent B. It never invokes
`qfminim` or another exact-SVP oracle to acquire that incumbent.

Each point through B satisfies |z_i| <= floor(sqrt(B (G'^-1)_ii)). Let C be the
largest of these bounds and b=2C+2. The integer reading

    ell(z) = sum_i b^i z_i

is injective on that entire integer box: a nonzero leading digit dominates the
sum of all lower digits of a difference whose coordinates have magnitude at
most 2C. Every nonzero scalar orbit has size 2n, and J' preserves the ball.
Consequently each orbit has exactly one point satisfying all 2n-1 inequalities

    ell(z - J'^k z) >= 1,    1 <= k < 2n.

It suffices to enumerate that cone and expand its winning orbits afterward.
The `coordinate` mode instead maximizes one coordinate using weak inequalities;
it resolves ties lexicographically at leaves. `none` is the unpruned control.

Write G'=L diag(d_i) L^T and r=L^T z. For a cone row a, let c=L^-1 a. Then
a^T z=c^T r. At a descending enumeration node, the suffix of r is fixed and
the free coordinates satisfy sum d_i r_i^2 <= R. The maximum possible reading
in the continuous completion is exactly

    fixed_tail + sqrt(R * sum_free c_i^2/d_i).

If it is below the row threshold the branch cannot contain a valid integer
representative. The comparison uses rational squares and is strict; equality
survives. Testing rows separately is only a sufficient rejection test. It does
not presume that separately feasible rows have a common completion.

The lex reading and rows stay fixed using the initial incumbent. Later
incumbent improvements shrink a contained ball, so the coverage proof persists.
At every node, enumeration and rejection use exact arithmetic.

## Integer arithmetic removes most of the new overhead

The original [orbit_cone.py](../../../../code/research-audits/global-unconditional-audit-2026-12-06/global-orbit-cone/orbit_cone.py) repeatedly computes rational tails.
V2 computes a positive integer M clearing every denominator of c_i L[j,i],
for j>=i. This includes c_i itself. Set C_i=M c_i and multiply the row's
threshold by M. Then C_i r_i is an integer for every integer assigned suffix.
Maintain the tail with integer additions during descent and undo them on return.

Store each prefix sum of C_i^2/d_i as a numerator and denominator. For positive
gap g from the fixed tail to the scaled threshold, rejection is precisely

    R_numerator * prefix_numerator
      < g^2 * R_denominator * prefix_denominator.

There is no approximate arithmetic or changed pruning rule. The number and
bit lengths of setup operands are polynomial in the written input. The number
of visited enumeration nodes remains unbounded by the desired quasipolynomial.

## Measurements and independent checks

The [frozen ten-case protocol](PROTOCOL.md) uses scrambled filter metrics and
scalar graphs at degrees 2 through 16. All 30 original runs completed; every
three-way whole-shell comparison passed. All initializations used LLL only.

| Ten-case total | No cone | Rational lex cone | Integer lex cone |
|---|---:|---:|---:|
| Search nodes | 3,438 | 1,207 | 1,207 |
| Enumeration time | 0.315 s | 0.919 s | 0.074 s |
| Cone setup plus enumeration | 0.315 s | 1.016 s | 0.220 s |

These are single-run measurements, excluding separately recorded common
preparation. The integer version was designed after inspecting the rational
version's overhead; it is a post hoc implementation comparison, not a holdout.
Every counter, result and shell hash agrees with the frozen rational version.
It still loses on some small fixtures when setup is included. See
[original results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/global-orbit-cone/results.json), [V2 protocol](V2_PROTOCOL.md) and
[V2 results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/global-orbit-cone/v2_results.json).

The root independently checked eight further coupled invariant metrics against
the existing exact enumerator: 56 mode and stopped-run checks passed.
[Replay](../../../../code/research-audits/global-unconditional-audit-2026-12-06/global-orbit-cone/check_independent.py) · [Record](../../../../code/research-audits/global-unconditional-audit-2026-12-06/global-orbit-cone/independent_results.json).
Another 30 V2 comparisons, including 20 incomplete runs, retain identical
answers, counters and incumbent witnesses. [Record](../../../../code/research-audits/global-unconditional-audit-2026-12-06/global-orbit-cone/v2_budget_checks.json).

An additional known nonprincipal-source test uses I=(193,X-94) in degree 32
with its coefficient metric, supplied as G,J. The class certificate belongs
to the earlier [frame-index note](../../../SCALAR_GRAPH_FRAME_INDEX.md); this
test verifies the algorithm, not that class certificate. No shortest word was
supplied to initialization. All versions recover squared minimum 3 and the
same 192 shortest vectors:

| Method | Nodes | Cone setup | Enumeration |
|---|---:|---:|---:|
| No cone | 34,267 | negligible | 2.680 s |
| Rational lex cone | 1,838 | 0.164 s | 4.757 s |
| Integer lex cone | 1,838 | 0.257 s | 0.300 s |

Preparation took 0.77–0.92 seconds separately. This selected known fixture is
not a distributional or worst-case result. The integer run reproduces every
original lex search counter and shell hash.
[Protocol](NONFREE_PROTOCOL.md) · [Original results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/global-orbit-cone/nonfree_results.json) ·
[Integer replay protocol](NONFREE_V2_PROTOCOL.md) · [Integer results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/global-orbit-cone/nonfree_v2_results.json).

## Use and limitation

From this directory, import `orbit_cone_v2.solve` and call
`solve(gram, action, degree, mode='lex', node_limit=..., time_limit=...)`.
The response distinguishes `complete` and `incomplete`; `minimum` is null for
an incomplete search. Python, SymPy and PARI/GP are required when using LLL.
Do not rerun benchmark drivers over frozen records; use their isolated worker
commands or a separate output directory for new timings.

This routine applies to the original marked input model. Its improved
arithmetic and exact symmetry cuts do not bound the global search tree. The
requested quantum quasipolynomial theorem and uniform practicality are still
unproved. The full-shell expansion is used for verification; the original
target itself requires only one shortest witness.
