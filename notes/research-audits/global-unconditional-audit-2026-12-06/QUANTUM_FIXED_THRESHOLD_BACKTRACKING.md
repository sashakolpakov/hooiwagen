# Quantum backtracking for the exact pruning tree

This gives an unconditional, bounded-error quantum optimizer whose cost is
charged to a precisely defined classical tree. It supplies neither a
quasipolynomial bound on that tree nor a quantum implementation of the GP
benchmark. The new exponential-core theorem below prevents these
particular tests from supplying such a tree-size bound on all inputs.

## Freeze the decision tree before searching it

Input an integral positive definite Gram `G`, with its valid cyclotomic
marking `J` when the marked tests are used. Fix once and for all an integral
change of basis `U`, the resulting Gram `H=U^T G U`, a coordinate order, and
all deterministic preprocessing. Polynomial-time LLL preprocessing is
permitted; no particular reduction quality is needed for correctness.
Let `U0=min_i H_ii`, with the corresponding original-basis vector retained.
Write `L` for the total written bit length of this prepared input.

For each integer `0<=B<=U0`, define `T_int(B)` to be the number of vertices
in the **entire** following finite tree, including rejected children:

* A vertex fixes an integer suffix of the coordinate vector.
* Apply the rational LDL energy test, global energy grid and determinant
  floor, affine progression, and four-orbit test from
  [the certificate note](INCREMENTAL_ENERGY_AND_ORBIT_CERTIFICATES.md),
  with the permanent cap `B`. Its strict-improvement parameter is always
  `M=B+1`; it is never changed after finding a word.
* If the vertex survives and a coordinate remains, its children are all
  integer values in the exact LDL interval for that coordinate, in a
  fixed order. At a complete assignment mark precisely the nonzero words
  of energy at most `B`.

The integer interval endpoints are computable using rational arithmetic,
integer square roots and exact endpoint comparisons. Determining an
interval does not enumerate its values. A rejected vertex has no children;
a marked full assignment is a leaf. There is no history-dependent early
termination in the definition of this tree.

All tests are sound, so a marked leaf exists exactly when `mu(G)<=B`.
The unmarked versions apply to arbitrary integral lattices; the marked
versions include arbitrary ring rank and nonfree modules presented by
`(G,J)`, under the hypotheses of the certificate note.

## Numerical branching has a polynomial-bit representation

For a surviving parent with `m` integer children, replace its star by a
balanced binary interval tree with these `m` leaves. The intermediate
vertices carry a subinterval of child indices. Split that interval in
half; at a singleton assign the corresponding integer and resume the
coordinate tree. Handle `m=1` by one edge and `m=0` by rejection. Apply the
listed pruning tests at completed coordinate assignments; no additional
interval pruning is assumed.

This preserves every original vertex, and the binary tree size `T_B`
satisfies

    T_int(B) <= T_B <= 2 T_int(B).

The harmless factor two counts the internal binary split vertices. There
is no factor equal to the largest numerical branching degree.

For example set

    C = max_i ceil(sqrt(U0 (H^(-1))_ii)),
    b = ceil(log_2(2C+1)),
    D = d (b+1),       d = rank_Z(G).

Every original suffix visited by LDL has continuous minimum energy at
most `B`; its assigned coordinates consequently have absolute value at
most `C`. Thus the binary depth is at most `D`. Rational inverse and LDL
entries have polynomial bit length, `log U0=O(L)`, and `D=poly(L)`.
Numerically large coordinates therefore increase the binary depth only
through their bit length. They can still produce a very large tree.

A binary path determines its suffix, interval and parent uniquely. Replay
the path to evaluate the predicate and its children, recomputing affine
and correlation quantities from that suffix if necessary. This uses
`poly(L)` bit operations and storage, even without the benchmark's
incremental caches. In particular, the operation never calls an exact
SVP, ideal-allocation or subtree-counting oracle. Reversible simulation
gives polynomial-size coherent arithmetic circuits. Approximation of the
walk's elementary rotations needs only `poly(L)+O(log(1/epsilon))`
precision bits, because `log T_B<=D+1`. No stored tree or QRAM containing
its vertices is assumed.

## Search, unknown tree size, and complete optimization cost

Montanaro's Theorem 1.2 and Section 2.3 give, for a binary tree of depth at
most `D`, a bounded-error procedure returning a marked leaf or reporting
none in

    O(sqrt(T_B) D^(3/2) log(D+1) log(1/eta))

predicate/branching evaluations. The theorem does not require `T_B` as
input: its doubling procedure verifies returned leaves and handles
undersized guesses. The known-size detection theorem has a smaller depth
factor, but detection alone does not extract a word. We use the general
multiple-solution theorem; scalar rotations do not give a unique marked
leaf. [Montanaro, *Quantum-Walk Speedup of Backtracking Algorithms*,
Theorems 1.1–1.2 and Section 2.3](https://theoryofcomputing.org/articles/v014a015/v014a015.pdf)

Binary-search the integral minimum between `1` and the attaining bound
`U0`. Use the witness-returning procedure at every queried threshold and
retain the latest verified witness, initially the basis vector above.
There are at most

    s = ceil(log_2(U0+1))+1

calls. Allocate error at most `epsilon/s` to each. On their joint success,
the final threshold is the exact minimum and the retained witness has
that energy. Convert `z` to `Uz` and verify its nonzero status and energy
in `G` exactly. The emptiness decisions, hence the optimality conclusion,
remain bounded-error; witness substitution alone does not certify them.

For the queried thresholds `B_1,...,B_h`, `h<=s`, the resulting bound is

    poly(L,log(1/epsilon))
       * D^(3/2) log(D+1) log(s/epsilon)
       * sum_{j=1}^h sqrt(T_(B_j)).

One may instead state a uniform bound with `s sqrt(T_*)`, where
`T_*=max_(0<=B<=U0) T_B`. This also covers every possible adaptive query
sequence. For the precise fixed-order tests above, the coordinate tree
is monotone in the cap: the affine cap, LDL intervals and allowed
correlation range only enlarge as `B` increases. Hence an explicit
alternative is `T_*<=2 T_int(U0)`. The prepared basis remains fixed
throughout. All threshold calls and witness extraction are included.

## A stronger bound using a priced branch-and-bound conversion

There is a justified improvement over paying for all the potentially
large trees at the binary search's early thresholds. Freeze the binary
tree at cap `U0`, including its interval splits. At a vertex `v`, test a
smaller cap `B` by checking every completed suffix on its path with the
above tests, and checking that each interval on the path intersects the
corresponding smaller-cap LDL interval. For an already selected integer,
check membership in that smaller interval. These are all polynomial-bit
operations. This path predicate is monotone in `B`.

At an internal vertex set `cost(v)` to the least `B` in `[0,U0]` passing
that predicate, or infinity if none passes. Compute it by ordinary binary
search, using `O(log(U0+2))` predicate calls. At full-word leaves use the
actual energy if the word is nonzero, and infinity otherwise. Invalid
leaves created by rejection at cap `U0` also have infinite cost. Path
checks ensure child costs never decrease. Soundness of each test ensures
that `cost(v)` never exceeds the energy of a valid completion of `v`.
Thus this is an explicit integer-valued branch-and-bound oracle, with
polynomial reversible cost; computing it does not solve the subtree.

Let `T_opt` count this fixed binary tree after removing vertices with
`cost(v)>mu(G)`. Montanaro's later branch-and-bound algorithm returns an
optimal leaf with bounded error in

    ~O(sqrt(T_opt) D^(3/2) log(U0+2))

cost and branching calls. It combines quantum tree-size estimation with
search, includes optimization and extraction, and needs neither the
optimum nor `T_opt` as supplied data. Supply the next power of two above
`U0` as its cost-range bound and `2^(D+1)` as its full-tree size bound;
both have polynomial-length descriptions. The estimate is an algorithmic
subroutine, not an exact subtree-counting oracle.
[Montanaro, *Quantum speedup of branch-and-bound algorithms*,
statement of results and Appendix B](https://arxiv.org/pdf/1906.10375)

There is also a direct comparison to the coordinate tree: 

    T_opt = O((b+1) T_int(mu(G))).

For each surviving coordinate parent, at the optimal cap only binary
split intervals meeting its smaller integer-child interval remain.
Each such interval lies on a path to one of those integer children;
charging its at most `b+1` ancestors to that child proves the bound.
Completed children rejected by the next test can only decrease the
left-hand side. Parents with no admissible child contribute only their
own coordinate vertex. This better accounting still refers to a fixed
tree and its priced lower bounds, not the measured dynamic run.

## What the measurements and the new node theorem imply

The existing [GP search](../../../code/research-audits/global-unconditional-audit-2026-12-06/marked-prefix-pruning/search.gp) updates `best`
when it finds a shorter word. Its subsequent branch predicate therefore
depends on the traversal's history. Its reported node count is not
`T_int(B)` or `T_B`, and taking the square root of that count has no
justification from this construction. Montanaro explicitly discusses the
same incumbent-update problem for lattice enumeration in Section 1.4 of
the cited paper.

A useful future measurement would freeze a threshold, disable incumbent
updates and early success, and count the complete specified tree. Even
then its square root is only one factor in a quantum bound: binary depth,
reversible predicate cost, accuracy and all threshold calls remain.
This note does not claim to have run such a quantum circuit or completed
those fixed-threshold measurements.

The [exponential-core theorem](INCREMENTAL_ENERGY_AND_ORBIT_CERTIFICATES.md#an-exponential-core-survives-these-precise-rules)
now proves more than the absence of an upper bound. On the polynomial-size
canonical selfdual unary inputs with `mu=Omega(n)`, every ordered integral
basis has `exp(Omega(n))` surviving coordinate nodes even at the last
empty cap `B=mu-1`, for exactly these tests. The surviving prefixes have
continuous energy below `mu-4` and free dimension greater than `n/2`.
Their affine content is at most two, and the correlation test cannot
reject that core. Binary conversion preserves those vertices, so its
`T_(mu-1)` is exponential too. The stronger branch-and-bound conversion
also retains this core in `T_opt`, since every path test passes already
at cap `mu-1`.

Consequently the displayed square-root-in-tree-size guarantee supplies
no uniform quasipolynomial algorithm from these pruning rules. This is
not a lower bound on the quantum walk's runtime on those particular
inputs, nor on other quantum algorithms, stronger predicates, or other
representations of the search. It is a fully priced way to use the
current predicates, together with a precise limit on deriving the
original target from their tree size.

The proof auditor independently checked both primary-source applications,
the monotone path-cost construction, and the interval-ancestor charge.
In the stronger bound, each cost call itself includes the additional
`O(log(U0+2))` underlying predicate calls described above; this is part
of the polynomial bit overhead, not a unit-cost arithmetic assumption.
