# Invariant metric width and exact acceptance width can differ

There are free unary dyadic cyclotomic inputs whose original quadratic
interaction matrix has linear rational cut rank on EVERY balanced
coefficient cut. Choosing a different order or binary tree of these
coefficient leaves therefore cannot give a polylogarithmic raw cross-rank
interface. Nevertheless, every input in the construction has an immediately
certified minimum and an explicitly acquired two-state first-shell tensor.
The same inequality also bounds the energy-filtered Gram-interface tables
polynomially.

This is a distinction between representations, not a tensor or SVP lower
bound. It concerns fixed original power-coefficient leaves and raw cross
ranks or unfiltered exterior responses. It is not invariant under arbitrary
changes of lattice coordinates. No mathematical executable, import,
experiment, candidate probe, or historical replay was used.

## Prior results and the added statement

[SCALAR_SCHUR.md](../../SCALAR_SCHUR.md) already gives a unary invariant
metric with full cross rank at a prescribed dyadic split, and explains
why the integral Schur correction cannot be dropped.
[HIDDEN_DIAGONAL_DOMINANCE.md](../../HIDDEN_DIAGONAL_DOMINANCE.md) already
recovers and solves a broader class of diagonally dominant unary charts.
The elementary dominance certificate below is a special case, not a new
family solver.

[SPARSE_LEAF_TENSOR_FIRST_SHELL.md](SPARSE_LEAF_TENSOR_FIRST_SHELL.md)
already constructs the two-state signed-axis indicator by multiplying
one-coordinate leaves. We apply that counter to a dense invariant metric.
[GRAM_INTERFACE_PREPARATION.md](../../GRAM_INTERFACE_PREPARATION.md)
already retains the least internal energy for each actual exterior
interaction and uses an exact real-exterior lower bound to prune. Its
runtime depends on retained keys, rather than rational cross rank alone.

The additional statement is simultaneous over ALL balanced coefficient
cuts, with a polynomial-time sampling rule and polynomial written height.
Its positive repair is included, so this cannot be mistaken for an
obstruction to compact accepted tensors or to the existing energy-aware
Gram-interface procedure.

## A sampled family with a known exact minimum

Let n>=16 be a power of two, let R=Z[zeta_(2n)] and L=R=Z^n, and let
J be the signed negacyclic shift in the original power basis. Thus J
is integral orthogonal and J^n=-I. Put

    M=2^(n+2) n,          k=floor(n/12).

Independently sample w_d uniformly from {1,...,M}, for 1<=d<n/2. Define

    A_d=J^d+J^(-d),
    W=sum_(d=1)^(n/2-1) w_d,
    c=4W+1,
    G=c I+sum_(d=1)^(n/2-1) w_d A_d.                 (1)

Each w_d has O(n) bits, as do c and every entry of G. Since M is a
power of two, sampling uses a fixed number of unbiased random bits,
without rejection. Sampling and matrix assembly have polynomial bit
cost in n. This is an analytic sampling construction, not an executed
experiment.

Every sample is an integral symmetric invariant Gram, J^T G J=G.
Each A_d has operator norm at most two. Hence

    G >= (c-2W) I = (2W+1) I.                       (2)

The A_d have zero diagonal, so q_G(+/-e_i)=c. Every other nonzero
integer word has Euclidean squared norm at least two, giving

    q_G(x) >= 2(2W+1)=c+1.                          (3)

EVERY sample consequently has minimum c and precisely the 2n signed
coefficient axes as its minimum shell. The original incumbent e_0 and
(2)--(3) certify this without scanning the numerical energy range c.

## Linear rank at every balanced cut

Fix S subset {0,...,n-1} with n/3<=|S|<=2n/3. At most n/2 of its
|S|(n-|S|) crossing pairs are antipodal, with site difference n/2.
Every other crossing pair occurs in exactly one A_d, 1<=d<n/2, with
entry +1 or -1. The two shifts in such an A_d have disjoint support;
the excluded half-turn instead satisfies J^(n/2)+J^(-n/2)=0.

The total number of nonantipodal crossing entries is at least

    |S|(n-|S|)-n/2 >= 2n^2/9-n/2 >= n^2/6.          (4)

Here n>=16 suffices. These entries are partitioned among fewer than
n/2 lag matrices. Some d therefore has at least n/3 nonzero entries
in B=(A_d)_(S,S^c). Every row and column of B has at most two entries
of absolute value one, so

    ||B||_F^2 >= n/3,
    ||B||_op^2 <= ||B||_1 ||B||_infinity <= 4,
    rank_Q(B) >= ||B||_F^2 / ||B||_op^2 >= n/12.     (5)

Choose a nonzero k-by-k minor of B. The same minor of
G_(S,S^c)=sum_d w_d (A_d)_(S,S^c) is a polynomial P_S of degree k
in the weights and is not identically zero. Indeed, specializing the
selected weight to one and all others to zero gives the nonzero minor
of B. This specialization need not belong to the sampling range.

For independent weights in a set of size M, the polynomial zero bound
gives Pr[P_S=0]<=k/M. There are at most 2^n cuts, and thus

    Pr[some balanced cut has rank less than k]
        <= 2^n k/M = k/(4n) <= 1/48.                (6)

With probability at least 47/48,

    rank_Q G_(S,S^c) >= floor(n/12)
    for EVERY balanced S.                          (7)

The sampler does not enumerate these cuts or minors; they occur only
in the proof. No polynomial-time certification of (7) is asserted.
The exact minimum certificate (2)--(3) holds regardless of (7).

Every binary tree with n scalar coefficient leaves has an edge with
between n/3 and 2n/3 leaves on either side. Descend through a child
having more than 2n/3 leaves while possible; at the last such node,
one child lies in the stated interval. Thus (7) applies to every leaf
permutation and every binary coefficient tree. The raw rational
cross-rank width is at least floor(n/12).

For an unfiltered exterior-response table, a cross matrix of rank at least k has
k independent columns. Varying only those input digits in {-1,0,1}
gives 3^k distinct exterior responses. This counts unfiltered keys,
not keys surviving the original cap or an energy-aware elimination.

## An acquired bond-two exact acceptance tensor

Equation (2) and the incumbent c imply that every through-cap word has

    ||x||_2^2 <= c/(2W+1) < 2.

The ternary product grid {-1,0,1}^n contains the whole original cap,
and its nonzero accepted set is exactly the signed-axis shell.
Membership is exact here because the original lattice is Z^n.

On any bounded integer grid containing those axes, define

    a_i(x_i)=1_(x_i=0),
    b_i(x_i)=1_(|x_i|=1),
    H(x)=[z] product_i (a_i(x_i)+z b_i(x_i)) mod z^2. (8)

This coefficient is one exactly when one coordinate is +/-1 and all
others are zero. On the ternary grid use a_i=1-x_i^2 and b_i=x_i^2,
giving total polynomial degree 2n without monomial expansion.

The two-state update is

    (u_0,u_1) initially (1,0),
    u_0'=a_i u_0,
    u_1'=a_i u_1+b_i u_0.

Its final u_1 is H. The written train has bond at most two, O(n)
local operations, and constant-height leaf data. Since sum a_i=1
and sum b_i=2, contraction gives 2n. Prefix contractions return an
original signed axis, which the original Gram verifies at energy c.
On a larger written integer interval the local indicator tests and
their sums still require no numerical-c scan. No low-degree polynomial
representation on an arbitrary enormous alphabet is asserted.

The tensor has full coordinate support and high total degree, while
each leaf uses one coordinate. Thus (7) coexists with an explicitly
acquired constant-bond exact minimum indicator. Raw metric rank is
not an acceptance-rank lower bound.

## The filtered Gram-interface contraction is also small

The distinction already applies to the procedure in
[GRAM_INTERFACE_PREPARATION.md](../../GRAM_INTERFACE_PREPARATION.md).
For a partial integer word z_S its real-exterior minimum satisfies

    min_(y in ℝ^(S^c)) q_G(z_S,y)
        >= (2W+1) ||z_S||_2^2.                     (9)

Passing that procedure's necessary cap test at c therefore requires
||z_S||_2^2<2. Such a partial word is zero or a signed coordinate axis
in S. At most 2|S|+1 physical partial words, and no more distinct
interaction/flag keys, survive at a node. This holds for EVERY tree
and sample, independently of (7).

The prior bottom-up contraction consequently uses polynomially many
child pairs and polynomial written-bit arithmetic here. Its generic
O(n W_table^2) estimate gives O(n^3) pairs. This is not unsafe
partial-energy pruning: (9) bounds the full real extension and is
an admissible necessary test. The original procedure keeps negative
cross terms exactly.

## Acquired acceptance versus existential singleton rank

On any correctly isolated singleton arm of a finite product grid,
whose sole accepted word is f, the exact acceptance function is

    product_i 1_(y_i=f_i).

It has bond one regardless of how difficult f is to find. Appending
unique deterministic verifier records likewise does not alter the fact
that the accepted full assignment is a singleton. Thus proving only
the existence of low acceptance rank after isolation is not the missing
construction theorem.

The bond-two tensor (8) is different in its acquisition: its actual
leaves are computed from G and the proved inequality (2), without a
supplied minimum or a native equivalence oracle. Cheap value tests on
named assignments do not by themselves supply this construction. In
particular, an equivalence test of the zero candidate against a nonempty
singleton acceptance function would already have to return its witness.
This is a scope distinction, not a general black-box or tensor hardness
claim.

The constructive target is therefore an input-computed inequality or
other certified operation that acquires acceptance or bounds the LIVE
states. Merely choosing a better coefficient tree cannot uniformly
bound raw metric cross ranks. On this family the original integral
domain and cap provide the stronger collapse directly. No such collapse
for all dyadic marked inputs is proved here; nonfree image constraints
and arbitrary coordinate changes remain part of any broader theorem.

## Review status

The root proposed the sampling constants and requested this note. The
Socratic peer derived the all-balanced-cut argument, and the independent
proof auditor checked that derivation before writing. The proof auditor
then completed full saved-text review: PASS, including the sampling
probability, every-tree scope, bond-two acceptance, filtered-interface
bound and singleton-rank distinction. The positive dominance and
two-state operations have the explicit prior credits above. The root also
completed full saved-text review: PASS, including the live-state pruning
and original-bit costs. No experiment or mathematical execution accompanies
the note.
