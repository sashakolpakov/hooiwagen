# Physical batching is the missing compressed-SA operation

The scalar certificate constructor already produces polynomial-size flat rational
proofs for quotient positional integrality. A proof DAG can reuse those proofs.
That does not yet construct a compact general graph-threshold refutation: the
support-descent theorem conditions on a complete nonzero physical word before
selecting a violated congruence.

For the fixed dense graph n=8, Q=16 and threshold B=26, the centered row has sum
of absolute coefficients 24. The original encoding's rule gives physical
magnitude bound 5 and quotient magnitude bound floor(5*25/16)=7. There are 64
physical bits, 32 quotient bits, and 96 total bits. The theorem gives degree 56,
whose displayed LP has 75,972,159,617,676,553,947,463,094,438 moments. The original
nonnegative public row instead has absolute sum 58 and quotient bound 18, giving
112 total bits. Both presentations encode the same graph; rewriting the row
changes the quotient variables. These counts use the stated box-based quotient
bound, not the later numerical-energy refinement.

An exact truncated-theta recurrence counts 56,967,553,920 nonzero physical integer
words in dimension 16 through energy 26. Each has one distinct choice of positive
magnitude-bit support and signs of the represented coordinates. Thus a literal,
unpruned implementation of the theorem's low-energy support/sign cases has that
many contexts before selecting a violated graph row. This is **not** a lower
bound on all SA proofs, all proof DAGs, or all algorithms. A new symbolic inference
could combine those contexts. Caching scalar proofs alone gives no such inference.

`sa_dag_cost_check.py` records these counts using O(n B sqrt(B)) integer work,
without generating coefficient vectors, testing graph membership, or solving
an LP. It is construction-size evidence, not a proof that the threshold is empty.
The threshold is already independently known to be empty from the archived solver.

## What a state DAG would need to retain

A direct exact construction processes coordinates and merges partial assignments
with the same residual syndrome, energy and nonzero flag. Every node can be
checked from its outgoing transitions, making the finite dynamic program a proof
DAG. The full residue group here has 16^8=4,294,967,296 elements. Reachable-state
sparsity can help individual inputs, but constructing and pricing those states
remains essential.

This implements the existing syndrome dynamic program in
`dyadic-single-row/INTEGRAL_BULK_CONGRUENCE_PRICES.md`; it is not a new global
arithmetic operation. Small retained projections leave omitted congruences, and
existing projection results explain why those can be too weak. Relabeling
coefficient enumeration or supplying an unpriced completion oracle would not
resolve the issue. No enormous LP or coefficient-ball run was launched here.

## Relative denominators and shortest-profile allocation

`dyadic-single-row/RELATIVE_DENOMINATOR_DESCENT.md` supplies an input-only reduction
test in a written field chart. It computes the lower-field intersection, its
extension and the annihilator of their quotient. When its numerical and metric
inequalities pass, exact SVP reduces to the smaller module. The existing
`experiments/relative_denominator_descent.gp` implements contraction by an integral
nullspace on examples, then identifies a prime-order quotient annihilator from
a constructed generator and known scalar action. It is not a general pseudo-Smith
implementation or a solver for arbitrary child metrics.

For the dense ordinary-metric graph above, field rank r=2 and delta=1. In its
natural physical coefficient chart, base degrees m=2 or 4 give the bound
c<=n/(2 r m^2)<1, forcing c=0 and exact descent. The public row is not in either
subfield modulo 16, so the graph does not exactly descend **in this chart**.
At m=1 the inequalities permit only annihilator norm at most 2. These observations
do not exclude descent after a chart change. In particular, the graph module is
free: using its own R-basis makes the module standard, while changing the metric,
whose comparison test must then be checked separately.

The subsequent exact calculation in `GRAPH_RELATIVE_DESCENT_SCOPE.md` sharpens
this observation: the natural chart only passes exact modular subfield
extensions for any scalar graph, and the standard free graph basis fails the
metric test whenever the chosen integral row has foreign coefficients. General
full-field chart changes remain outside both exclusions.

The shortest-profile allocation results show that independent local allocations
and explicit equality-class merging can be exponentially wasteful even for a
true shortest profile. Their positive operation uses a supplied chart to recover
a lower-degree lattice and solves that base lattice. Polylogarithmic base degree
gives a genuine quasipolynomial regime. The arguments do not show that every
input admits such a reduction, that a suitable chart is always cheaply acquired,
or that an arbitrary growing base can be solved in quasipolynomial time.
