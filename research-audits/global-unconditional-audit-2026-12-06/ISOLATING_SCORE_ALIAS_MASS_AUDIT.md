# An isolated true word can retain exponential grid mass

This analytic audit concerns a polynomial-range isolating score, a compact
exact membership residual, and low-order squared-mass fitting. An
input-built canonical example has an honest adaptive dual grid. Every
isolating bin containing a true minimum also contains exponentially many
native ABOVE-CAP points, for every choice of score weights. A precise
evaluation-kernel bound prices the failure of low-order energy fitting.

The original-coordinate energy counter solves this same easy family.
This is not a hardness example, a bound against full-support tensor
networks, or a claim that a particular frame algorithm must select this
frame. No mathematical executable, experiment or frozen edit was used.

## Prior interfaces and scope

[TERNARY_MINIMUM_ISOLATION.md](../../TERNARY_MINIMUM_ISOLATION.md) already
proves the additive isolation lemma and separates true singleton isolation
from inexpensive carry/moment readout.
[CODED_AFFINE_TOWER_READINGS.md](../../CODED_AFFINE_TOWER_READINGS.md)
already prices squared-mass fitting and exception readout, with the
required mass and degree charged.
[SPARSE_LEAF_TENSOR_FIRST_SHELL.md](SPARSE_LEAF_TENSOR_FIRST_SHELL.md)
already gives the ANOVA evaluation-kernel method and an acquired two-state
full-support first-shell tensor. The new example applies that same method
to a Boolean alias cube surviving EVERY tag, using an actual unimodular
orbit frame and exact adaptive widths. The general warning and the kernel
method are not new claims.

## The input and acquired frame

Let n>=64 be a power of two, E=Q(zeta_(2n)), L=O_E in its original power
basis, G=I, and J multiplication by zeta. At cap B=1 the nonzero words
are exactly +/-e_t. Define

    u=1+zeta+...+zeta^8=(1-zeta^9)/(1-zeta),
    D=I+J+...+J^8,  y=Dx.

The numerator and denominator have the same absolute norm because
zeta -> zeta^9 is a Galois automorphism. Hence u is an integral unit and
D is unimodular. Its rows form one signed isometric orbit, each with
squared dual norm nine. This full dual frame is acquired from the input.

Every exact adaptive width at B=1 is three, giving the independent grid

    Q={-3,-2,-1,0,1,2,3}^n.

Every grid point is native because D^-1 is integral. The intervals have
not been padded and no image congruence is discarded. The exact energy is

    E(y)=||D^-1 y||^2.

## A constant-degree residual and a polynomial score counter

Set

    f_3(t)=binom(t+3,7)=t(t^2-1)(t^2-4)(t^2-9)/7!,
    F(y)=sum_i f_3(y_i)^2.

For |t|<=3 the three absolute quadratic factors are at most 8,5,9, so
|f_3(t)|<=|t|/14. The sum of nine isometries D has operator norm at most
nine. On the physical unit ball this proves

    0<=F(Dx)<=||Dx||^2/196<=81/196<1.                  (1)

F is integer-valued and J-invariant, has degree fourteen and a bond-two
sum-of-local-functions representation, and has exact real zero set Q in
the y chart. Its independent unpowered equations define the radical grid.
Thus this is a completely acquired passing residual, not just a small
circuit whose acceptance behavior is unknown.

Since D is unimodular, y gives intrinsic integer coordinates. Distinct
words through cap one have distinct trit strings. Use the prior isolation
weights w_(i,a) in {1,...,6n} and score

    T(y)=sum_i w_(i,y_i mod3).

Its range is inside [0,6n^2], and its exact bin predicate is an additive
counter with at most 6n^2+1 states in the y order. The prior probability
and guessed-score costs apply. Below, ANY bin isolating a true cap word
has the asserted aliases, not only the least occupied bin.

## Exponential aliases for every seed

Fix a minimum x_*=+/-e_t and y_*=Dx_*. Its support is a cyclic interval
of length nine, possibly split at the negacyclic boundary. Partition the
first 9 floor(n/9) positions into length-nine blocks beginning at 9j.
Discard blocks meeting supp(y_*); at most three are lost. Retain
M>=floor(n/9)-3 blocks. For every subset S of their labels put

    x_S=x_*+3 sum_(j in S)e_(9j),
    y_S=y_*+3 sum_(j in S)D e_(9j).

The D e_(9j) are disjoint unsigned block indicators, disjoint from
supp(y_*). Thus all y_S lie in Q. Their source coordinates 9j differ
from t. Consequently

    F(y_S)=0,  T(y_S)=T(y_*),  E(y_S)=1+9|S|.           (2)

The score equality holds for EVERY weight table since y_S=y_* mod3.
All 2^M points are distinct and native; only the empty subset is through
cap one. Exact score conditioning and membership therefore still leave
exponential above-cap grid mass.

## A quantitative low-order fitting bound

Let h(F,E,T) be any polynomial amplitude whose degree in E is at most d,
and normalize h(0,1,T(y_*))=1. Degrees in F and T can be arbitrary: on
this alias cube those arguments are fixed. Its restriction is p(|S|),
with p(0)=1 and degree at most d. For d<=M put

    K_d=sum_(j=0)^d binom(M,j).

On the Boolean M-cube the multilinear functions of degree at most d have
orthonormal character basis indexed by subsets of size at most d. Every
character has squared value one at the empty subset. Cauchy--Schwarz at
that point gives the exact lower bound

    sum_(S subset [M]) |h(0,1+9|S|,T(y_*))|^2
        >= 2^M/K_d.                                   (3)

It also holds for a sum of squared amplitudes of these degrees when their
total squared value at the retained word is at least one. For d=o(M),
log K_d=o(M), so this mass is exp(Omega(n)). A quasipolynomial total
missed-mass budget in this feature space requires d=Omega(n). The same
argument covers any enlarged feature space whose restrictions to the
alias switches remain in Boolean degree at most d; it does not cover
arbitrary full-support products merely because their leaves are sparse.

The genuine isolated word is the only accepted cap word in its bin.
Thus squared-amplitude sampling from that bin has success probability at
most K_d/2^M for this feature space. This is a parameter obstruction to
the generic dimension^O(d) low-order fitting route after isolation.
It is not a lower bound on every moment supplier: the older packed-graph
supplier can be polynomial in numerical order where its graph interface
is already acquired.

## Explicit energy-counter escape on the same family

The same cube tests a proposed direct Gram-kernel shortcut. On it take
the energy defect g=(E-1)^2=81|S|^2. Multiplication by g on the full
Boolean function algebra has a one-dimensional kernel, supported only
at S=empty. But every such nonzero function is a scalar multiple of
product_j(1-b_j), whose unique multilinear representation has degree M.
Consequently a feature bank restricting to Boolean degree less than M
has no nonzero supported function: its Gram sum_S g(S)^2 phi(S) phi(S)^T
has zero kernel modulo identities of that bank. Small solution count or
small full quotient dimension therefore does not imply early closure
of this degree-based feature search. This is a corollary of the same
alias construction, not a lower bound against adaptive product features.

The Boolean alias cube itself needs only an additive counter for |S|:
energy is exactly 1+9|S|, so retaining energy one means retaining count
zero. Equivalently product_j(1-b_j) is the exact alias acceptance, with
bond one and interaction order M. The switches in this explanatory cube
are based on the chosen target, so that observation alone is not an
input-only unknown-target acquisition theorem.

There is also a fully input-only escape for this actual canonical input.
Return to its original known x coordinates. The cap implies
x_i in {-1,0,1}; on that product cube the coefficient of z in

    product_i [1-x_i^2+z*x_i^2]

is exactly the nonzero energy-one indicator. Truncation modulo z^2 is
the already reviewed two-state counter, acquired from G=I without an
unknown word. It yields count 2n and an original witness in O(n)
arithmetic operations. Thus a representation change and a full-support
energy acceptance solve this family despite (3).

The conclusions are deliberately separate. Small residual rank and a
polynomial-range scalar tag do not force low-order positive fitting to
work. They also do not preclude a compact, input-acquired energy-aware
filter. A global theorem still needs to acquire that latter operation
on arbitrary marked metrics and retain its exact original membership.

## Review status

Root independently checked the orbit-unit/frame and all-seed alias
construction before this text was saved, then read and checked the complete
saved note. The evaluation-kernel bound, its degree restriction, and both
explicit energy-counter escapes pass that review. The kernel argument
uses the previously independently reviewed Boolean/ternary method. No
experimental result or uniform SVP conclusion is claimed.
The Socratic peer also independently full-read and approved the complete
saved construction, mass bound and input-acquired canonical escape.
