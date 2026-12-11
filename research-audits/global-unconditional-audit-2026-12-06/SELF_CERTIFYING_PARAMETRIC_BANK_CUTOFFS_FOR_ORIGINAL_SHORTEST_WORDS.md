# Self-certifying parametric bank cutoffs for original shortest words

Alexander Kolpakov — Advent 2026

Analytical extension, 11 December 2026. Root proposed applying the through-grade subgroup filtration at the true ORIGINAL first grade, rather than at an unknown surrogate grade. Combined with the acquired finest bank partition, this gives a bounded algorithm with an exact outcome: either the original minimum and all ties, or a certified empty nonzero ball at an acquired cutoff. The method does not guarantee a cutoff reaching the first grade within small written budgets.

## 1. Fixed source, budgets and acquired filtrations

Use the homogeneous source and actual packet envelope

    L subset P=direct_sum_(i<N) P_i,   H=P/L,
    g <= q <= kappa g,   kappa>=1,                              (1)

of [CONNECTED_SUPPORT_COMPONENTS_OF_AN_ORIGINAL_SHORTEST_WORD.md](../dyadic-single-row/CONNECTED_SUPPORT_COMPONENTS_OF_AN_ORIGINAL_SHORTEST_WORD.md), frozen758cb55782e7179385925f3b6b0da13774b90385c66db95f77733f735ea5a2e4. The form comparison uses a written rational kappa>=1. The rational form g supplies the fixed packet graph of maximum degree Delta. Each packet has ordinary rank at most f. Let U be the original q-cost of a verified nonzero source incumbent, so the original squared minimum mu satisfies0<mu<=U.

Suppose positive rational lambda,m0, positive rational packet forms h_i, and the following exact comparison and lower bounds have been acquired:

    g(x)>=lambda sum_i h_i(x_i),
    h_i(y)>=m0>0 for every nonzero y in P_i,
    eta=lambda m0>0.                                         (2)

The quantities and their acquisition costs are retained, not inferred from real projections. In particular every nonzero original word with q-cost<=t occupies at most min(N,floor(t/eta)) packets.

Choose written integer budgets 0<=s0<=N and c0>=0. These are algorithmic limits, not a claim that every first satisfies them. Enumerate the fixed family E0 of all connected candidate supports S with1<=|S|<=s0. For each form the SAME source lattice

    M_S={z in P^S : phi(z) in phi(P^([N]\N[S]))},             (3)

where N[S] is the closed neighborhood in the original graph. Acquire the full recorded filtration

    A_S(t)=<phi(z): z in M_S, g(z)<=t>,   0<=t<=U,             (4)

by the predecessor's parity-leader calculation, once per S. The source M_S, graph, envelope and subgroup map do not change when t changes. Include all false candidate supports in the cost. The finite stored data gives exact answers to every cutoff query by comparisons with its recorded grades and HNF subgroup addition.

Choose a rational delta>0 with BOTH q(P) and g(P) contained in delta Z. Clearing the rational coefficients of both forms in a written basis of P supplies such a delta; an exact greatest value-content is unnecessary. Put K_U=floor(U/delta). Thus mu/delta is a positive integer, and no numerical scan through K_U is authorized.

## 2. A threshold predicate computable from the source

At t=k delta,0<=k<=K_U, set

    s(t)=min(N,floor(t/eta)).                                 (5)

If s(t)>s0, declare this threshold outside the support budget, without pretending that the first has smaller support. Otherwise take the active candidate family E(t)={S in E0: |S|<=s(t)} and its actual groups A_S(t). Acquire their finest direct-sum bank partition by the deterministic grouped HNF construction of [FINEST_DIRECT_SUM_BANKS_FOR_CONNECTED_SUPPORT_SEARCH.md](FINEST_DIRECT_SUM_BANKS_FOR_CONNECTED_SUPPORT_SEARCH.md), frozen919ad2f838a7d9ba462c8c8dbcc30e624938dcbbc346ebb8ebb23ad6ca28c073.

When E(t) is nonempty, define

    M(t)=max_(banks B) |sum_(S in B) A_S(t)|,
    c(t)=min{s(t),floor(kappa [1+floor(log_2 M(t))])}.         (6)

Zero subgroups are included with order one. If E(t) is empty then s(t)=0; set c(t)=0. The admissibility predicate is

                  s(t)<=s0 and c(t)<=c0.                    (7)

It is entirely source-computable. Floors of integer-order logarithms are exact bit-length operations, not approximate real queries. No original first, winning support, favorable bank or occupied label is supplied.

If an independently proved source-wide support allowance s_cert is available, one may instead use min(N,s_cert,floor(t/eta)) throughout and price its acquisition. Without that additional theorem, replacing s(t) by min(s0,s(t)) is unsound. We use(5) in the remaining proof.

## 3. Monotonicity and one acquired maximal cutoff

The support function s(t) is nondecreasing. For t1<=t2 with s(t2)<=s0, every candidate active at t1 is active at t2 and A_S(t1) subset A_S(t2). Take any direct bank partition at t2, discard its labels not active at t1, and omit empty banks. Its through-t1 bank groups remain internally independent, being subgroups of the independent through-t2 groups, and each has no larger order. Optimality of the acquired finest partition therefore gives

                         M(t1)<=M(t2)                        (8)

when both active families are nonempty. The support bound and the uncapped component expression in(6) are both nondecreasing; their minimum, with the empty-family convention, makes c(t) nondecreasing as well. Hence(7) is a prefix predicate on the integer indices0,...,K_U, with index0 accepted.

Use exact integer bisection to acquire the largest accepted index k_* and set t_*=delta k_*. Every query either rejects the support budget immediately or uses the exact stored subgroup filtrations and deterministic HNF. There are O(log(K_U+1)+1) queries, polynomial in written input bits. No source SVP/CVP is called inside this bisection, beyond the already acquired parity-leader data. A failure of(7) means only that the written search budget is unavailable there.

There is also a finite-event description. Let events include every positive recorded subgroup jump, every support-change grid point delta ceil(j eta/delta) for1<=j<=min(N,s0+1), and the upper endpoint. Discard out-of-range events and deduplicate. The first unaffordable support event is needed when s0<N. On the grid between consecutive events, the entire active subgroup family and(7) are constant. The last grid point before a next event is that event minus delta. Thus one could equivalently test these interval endpoints and floor(U/delta)delta. This description shows why a large incumbent's bank need not be used for a smaller protected grade; the bisection above avoids even a numerical grade scan.

## 4. One exact section search at the acquired cutoff

At t_*, enumerate unions of at most c(t_*) connected sets of total size at most s(t_*), using the predecessor's charged walk/root enumeration. For every union T form the actual original section L intersect span_Q P^T. Skip zero-rank sections and solve the homogeneous nonzero SVP in each, using the ORIGINAL q. Section vectors are not required to have surrogate or original cost<=t_* during this solve. Keep the least returned original cost b, or infinity if no nonzero section occurs. Original membership and exact q are always checked.

The decisive equivalence is

                  b<=t_*  if and only if  mu<=t_*.            (9)

The forward implication follows because every returned vector is an original nonzero word. For the reverse implication, let x be ANY original first when mu<=t_*. Then g(x)<=q(x)=mu<=t_*, and(2) bounds its support by s(t_*). Every actual connected component lies in the fixed corresponding M_S and has g-cost<=t_*, so its syndrome belongs to A_S(t_*). The acquired bank is internally direct. The predecessor's signed-component argument with the original minimum mu bounds its component count by the uncapped expression in(6); it is also at most its support size, hence at most c(t_*). Its whole support is one of the enumerated unions. That original section contains x and hence has minimum exactly mu. This applies to every first, regardless of whether their surrogate g-costs agree.

Consequently, if b<=t_* the returned minimum is exactly the GLOBAL mu. List all tied shortest vectors of the winning sections using the predecessor's paid modulo-three CVP procedure, restore original coordinates, discard zero and deduplicate. Every original first is included. If b>t_* or b=infinity, (9) proves that the NONZERO original ball q<=t_* is empty. A returned vector above the cutoff is merely a verified possible incumbent improvement, not an exact-minimum certificate. The zero vector is not an output or a counterexample to this empty-nonzero-ball statement.

At t_*=0 the negative conclusion follows already from positive definiteness. No claim about an unprocessed threshold or an arbitrary affordable word is made: the proof specifically uses coverage of a first if any nonzero word exists below the threshold.

## 5. Exact measured success condition, without a supplied first

For analysis only, evaluate(5)--(7) at t=mu. If s(mu)<=s0 and c(mu)<=c0, the integer mu/delta is accepted. Therefore t_*>=mu, and the sole final section search returns the exact minimum and every tie. This is an input-derived sufficient condition, implemented without knowing mu or its components.

Unlike the condition at the surrogate value g(x), this ORIGINAL-grade condition protects every first simultaneously. It is also self-certifying on an actual run: the original q-cost comparison b<=t_* proves that all firsts lie in the covered regime. A negative result is an exact cap lower bound, with the remaining obstruction recorded as the stated support/component budget at larger thresholds. There is no claim that small budgets always reach mu.

The common grid for q and g is convenient for the event proof. In the event interval containing the original mu, choose its largest grid point before the next event, or the upper endpoint. It is at least mu and has the same active subgroup family and support allowance as at mu. Thus the measured condition at mu has a trial endpoint that passes without an unknown-grade input. The monotone bisection computes the largest such budget-passing endpoint directly.

## 6. Full cost and preserved scope

Let W be the complete stored group/grade data. The extra bisection costs poly(W,beta,log(K_U+1)) with an absolute exponent. In particular it does not enumerate the numerical interval U/delta. Exact rational grade sorting, support-floor calculations, every rejected budget query and all HNF output heights are charged. The dominant parity-leader preprocessing still uses s0, even if the eventual cutoff has much smaller support allowance. A large s0 is not made free by a small winning interval.

With the predecessor's source parameters, the complete cost is bounded by

    2^{O(log(2N)+s0 log(2+Delta)+f s0)} poly(beta)
      + 2^{O((1+c0)log(2N)+s0 log(2+Delta)+f s0)} poly(beta), (10)

plus the separately acquired chart, form comparison, packet lower bounds and original incumbent. Polynomial bisection and finest-bank processing are absorbed into these expressions by changing absolute constants. The original-beta exponent is fixed. Only the one final section search is needed; all its unsuccessful sections and zero-rank cases are paid. Explicit all-ties output pays its actual output size as in the predecessor. Upstream bounded-error chart/list acquisitions retain their stated amplification; the new HNF, bisection, comparisons and ordinary exact section operations are deterministic once their written inputs are correct.

This construction removes dependence on applying the bank only at a possibly excessive incumbent and removes a supplied favorable cutoff. It does not remove the source support/group-growth constraints, make arbitrary section SVP inexpensive, or imply unrestricted practical exact recovery. It is homogeneous; no affine CVP generalization is asserted. All frozen antecedents remain unchanged; their exact reviewed hashes are retained above.

## 7. Exact antecedents and the scope of this composition

The cutoff architecture is prior. [ACQUIRING_DIGIT_TREES_FROM_SMALL_PROJECTIONS_OF_THE_ORIGINAL_GRAM.md](../dyadic-single-row/ACQUIRING_DIGIT_TREES_FROM_SMALL_PROJECTIONS_OF_THE_ORIGINAL_GRAM.md), SHA256f8af93a19cf1c7a92b48419db1b801e9a6657f722abc3ee6277fbbe5842ebfaf, section "Selecting the descriptions before combining the planes," already clears original grades, bisects to the largest passing cap and uses complete original recovery there to certify the minimum and all ties without a supplied first grade. That full40-line source was freshly read for this note.

[INTEGRAL_MASKS_CERTIFYING_SPARSE_FIRST_WORDS.md](../dyadic-single-row/INTEGRAL_MASKS_CERTIFYING_SPARSE_FIRST_WORDS.md), SHA256d5fc0e89d76db5b69627b884e34c0209f3a425d67e45344852e2958a9eb9c040, sections "Active components and actual section solves" and "Strict margins and bit cost," already gives all-first support coverage followed by saturated original section SVPs and complete tie readout. [TOTALLY_UNIMODULAR_FIBERS_AT_THE_FIRST_MINIMUM.md](../dyadic-single-row/TOTALLY_UNIMODULAR_FIBERS_AT_THE_FIRST_MINIMUM.md), SHA256a9d5d2985bd59165bca45e3807538c31ba4e8bd0229ce2324c9310b07762b23c, section "Acquiring a formulation from the written congruence," already sweeps grade regimes up to an original incumbent and tests their measured search costs. These operative sections were freshly read; no full audit of their unrelated later results is claimed here.

The specific addition is monotonicity of the ACTUAL through-grade support-group bank, obtained from once-acquired parity-leader data and finest direct-sum partitions, and its use with a first-only original section terminal. Root supplied the common-original-grade/self-certifying refinement; the canonical auditor identified the exact cutoff and support-cover antecedents. This is neither a new generic bisection method nor a generic proof that an arbitrary first-only predicate is monotone. Sources758cb and919 remain unchanged.

Publication provenance: the reviewed original text has SHA256 b7af5d572525353e254f543d1a0e22bdfb7005486e06d0f7924a0c41fcd0086a. This copy changes only the private-status wording and source-reference presentation; the mathematical statements, proofs and cost bounds are unchanged.
