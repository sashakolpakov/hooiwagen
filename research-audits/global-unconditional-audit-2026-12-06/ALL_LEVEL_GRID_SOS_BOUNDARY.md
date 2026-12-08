# Exact scalar grids still require large SOS degree

Independent proof audit, 2026-12-06; developed and cross-checked with the
critical peer. This strengthens the existing odd-dual obstruction. It is
a theorem about specified polynomial certificate systems, not a lower
bound for every exact-SVP algorithm or certificate representation.

There are polynomial-size canonical unitary dyadic rank-one inputs for
which even **all exact one-dimensional arithmetic images of the primitive
coset** require linear quadratic-module degree. Granting every true
class-norm metric floor does not remove that obstruction. The full
preordering of the scalar-grid inequalities alone requires square-root
degree. Unlike replacing oddness by just `ell(x)^2 >= 1`, these grid
inequalities characterize the actual coset exactly at real points.

## The complete scalar-grid system and the nonzero condition

Use a lattice L in a written integer basis, positive Gram G, and a full
sublattice K. Fix a nonzero coset C=delta+K. Write K* for its ordinary
metric dual, equivalently the rational linear functionals integral on K.
For each nonzero ell in K* and integer j, put

    g_(ell,j)(x) = (ell(x)-ell(delta)-j)
                  (ell(x)-ell(delta)-j-1).

Every g is nonnegative on C. Conversely, the intersection of all these
inequalities over real x is exactly C: a real number satisfies every
adjacent-integer gap inequality precisely when it is integral, and a
dual basis of K then forces x-delta in K. Any rational one-dimensional
reading whose image on C lies in an arithmetic progression is included
after dividing by that progression's step. Zero is excluded because
delta is not in K. A constant reading contributes only a nonnegative
constant and causes no exception.

Put `q(x)=x^T G x`, and suppose `q<=B` has no point of C. We consider
SOS infeasibility identities for -1 using B-q, the g's, and optionally
`N-||x||^2`, where `eta G-I` is positive semidefinite and `N>=eta B`.
Every individual identity uses finitely many generators. Degree means
the largest total degree of any summand, including its multiplier.
Coefficients and polynomial Gram representations may be arbitrary real
ones; a lower bound therefore applies to rational certificates too.

## A uniform shifted Gaussian localizer

Let Y be a standard n-dimensional Gaussian. In its polynomial L2 space,
the adjoint of partial differentiation D_i is `D_i*=Y_i-D_i`.
For any polynomial p of total degree at most t, Hermite orthogonality gives

    sum_i ||D_i p||^2 <= t ||p||^2,
    ||D_i* p||^2 = ||D_i p||^2 + ||p||^2.

For every real a, the commutator `[D_1,Y_1-a]=1` gives

    ||p||^2 = <(D_1*-D_1)p, (Y_1-a)p>.

Cauchy--Schwarz therefore proves, uniformly in the shift,

    E[(Y_1-a)^2 p(Y)^2] >= E[p(Y)^2]/[4(t+1)].       (1)

The sum of the creation/annihilation bounds also gives

    E[||Y||^2 p(Y)^2] <= (2n+4t) E[p(Y)^2].         (2)

Let `nu=min_(0!=ell in K*) ell^T G^-1 ell`. Take
`X=tau G^-1/2 Y`, with `tau^2=B/(2n+4t)`. Equation (2) makes the
B-q localizer nonnegative on every square of degree at most t. Equation
(1), after rotation and scaling, makes every g localizer nonnegative if

    B nu >= (t+1)(2n+4t).                           (3)

Indeed g is the square of a shifted linear reading minus 1/4. All plain
squares have nonnegative expectation. The optional coordinate-ball
generator is covered by the exact identity

    N-||x||^2 = eta(B-q) + x^T(eta G-I)x + (N-eta B).

Consequently (3) excludes every quadratic-module refutation of degree
at most 2t+2. This includes sparse certificates at that degree: the
argument is independent of how a polynomial is represented.

## Full preordering of the grids

For this statement take instead

    tau^2 = B/(4n+8t+8).

Then (2) gives `E[q(X)P(X)^2] <= (B/2) E[P(X)^2]` for degree P at
most t+1. Rescale each grid generator positively as `4g_i=L_i^2-1`,
where L_i is affine linear. For any such L_i and polynomial P of degree
at most t, (1) gives

    E[P^2] <= c E[L_i^2 P^2],
    c = (t+1)/(tau^2 nu).

Consider a preordering summand `p^2 product_(i in S)(L_i^2-1)`, and
write j=|S| and h=degree(p). Its degree budget gives h+j<=t+1.
Set `F_T=E[p^2 product_(i in T)L_i^2]`. Removing factors using the
previous inequality gives `F_T<=c^(j-|T|)F_S`. Expansion then bounds
the expectation of the summand below by

    F_S [2-(1+c)^j].

If the summand also contains B-q, then h+j<=t. Put
`H_T=E[(B-q)p^2 product_(i in T)L_i^2]`. The radial estimate and
pointwise q>=0 give `B F_T/2 <= H_T <= B F_T`. The analogous expansion
is bounded below by

    B F_S [3/2-(1+c)^j].

Both are nonnegative when `c<=1/[4(t+1)]`, since exp(1/4)<3/2.
Even repeated powers of generators are absorbed into their SOS
multipliers. The optional coordinate-ball generator is eliminated by
the displayed identity; if B-q then appears twice, its square is
absorbed too. This preserves the total-degree budget. Thus

    B nu >= 4(t+1)^2(4n+8t+8)                      (4)

excludes a full-preordering refutation of degree at most 2t+2.

## Canonical unitary inputs already exhibit both bounds

Take a canonical unitary ideal I in degree n, let L be its coefficient
lattice, and set `K=(1-zeta)I`. It has index two, so C=L\K is its
unique nonzero coset. Also `2L subset K` and `L*=L`; hence

    K* subset (1/2)L*,       nu >= mu(L)/4.

The existing [ideal-class theorem](../../IDEAL_CLASS_MINIMUM.md) gives
absolute c>0 and, outside an exponentially small proportion of the
unitary class subgroup, canonical representatives with `mu>=c n`.
They have `mu<=n` and polynomial written basis/Gram length. Put
`B=mu-1`. It has O(log n) bits, the instance is NO, and the kernel-gap
promise holds because K is a sublattice of L. For large n,
`B mu>=c^2 n^2/2`.

Equation (3) therefore holds for t a sufficiently small constant times n;
(4) holds for t a sufficiently small constant times sqrt(n). Explicitly,
the sufficient conditions after using self-duality are

    B mu >= 4(t+1)(2n+4t),
    B mu >= 16(t+1)^2(4n+8t+8),

respectively. This proves linear quadratic-module and square-root
preordering degree lower bounds on the canonical unitary subclass.
The threshold here is existential, not an algorithm for obtaining mu.
For the scalar-grid conclusions in this section, one may instead use a
fixed smaller linear threshold from the class theorem. The class-floor
extension below uses B=mu-1 and does not automatically allow that change.

## Even all exact class-norm floors do not repair the quadratic module

This further assertion concerns the quadratic module, not its full
preordering. Let

    kappa = min_(A integral, [A]=[I]^-1) Norm(A)^(2/n).

For every positive Hermitian scalar weight beta, each nonzero x in I
satisfies the valid class-norm floor

    q_beta(x) = av(beta x conjugate(x))
              >= kappa GM(beta).                  (5)

The existing
[class-norm gap argument](../dyadic-single-row/CONVEX_CERTIFICATE_COST.md#granting-class-norms-and-small-rank-integer-minima-on-each-branch)
gives an absolute delta>0 with `kappa<=(1-delta)mu` on an intersection
of class families whose excluded proportion is still exponentially
small. It uses the distance-from-proper-subfields part of the ideal-class
theorem and the arithmetic/geometric mean gap. We grant the exact kappa
and every constraint (5) without charging their acquisition.

A sharper Gaussian estimate handles them simultaneously. For nonzero p
of degree at most t, put

    A_p = E[YY^T p(Y)^2]/E[p(Y)^2],
    r_t = (sqrt(1+t/n)-sqrt(t/n))^2.

Diagonalize A_p orthogonally and put `d_i=||D_i p||^2/||p||^2` in
those axes. The same commutator gives

    (A_p)_ii >= (sqrt(1+d_i)-sqrt(d_i))^2.

Since sum d_i<=t and `asinh(sqrt(d))` is concave on d>=0, multiplying
these inequalities gives `det(A_p)^(1/n)>=r_t`. Applying the triangle
inequality to all creation/annihilation operators together also gives

    tr(A_p) <= (sqrt(n+t)+sqrt(t))^2 = n/r_t.

Choose `tau^2=B r_t/n`. The ball localizer remains nonnegative. If
`q_beta(x)=x^T S_beta x` in the written basis, its physical matrix here is
`S=G^-1/2 S_beta G^-1/2`. In applying A_p to an original multiplier p(x),
use the transformed polynomial `p(tau G^-1/2 Y)`; its degree is unchanged
and all preceding bounds hold uniformly. Matrix AM--GM gives

    E[q_beta(X)p(X)^2]/E[p(X)^2]
      = tau^2 tr(S A_p)
      >= B r_t^2 det(S)^(1/n)
      = B r_t^2 GM(beta).

Thus all class-norm localizers are nonnegative when `B r_t^2>=kappa`.
All scalar-grid localizers remain nonnegative if

    B mu r_t >= 4n(t+1).

Take t=floor(alpha n), with a sufficiently small positive absolute
alpha depending on the constants c and delta above. Then r_t is as
close to 1 as needed; for large n both inequalities hold, since
`B=mu-1`, `mu>=c n`, and `kappa<=(1-delta)mu`. Therefore the
quadratic module still needs linear degree after granting **all**
true class-norm floors in addition to **all** scalar arithmetic grids.
These are global class data, so this conclusion is stronger than the
local Hermitian-profile counterexample alone.

## What cyclic averaging and the result do not imply

The Gaussian distribution used above is invariant under every isometry
of G, including the scalar root action. Averaging a candidate certificate
under that action cannot remove the obstructing functional.

There is also a representation-size warning. The n/2 real coordinates
of `h=x conjugate(x)` are algebraically independent quadratic invariants:
under the Fourier embedding, the independent complex coordinates of the
real ambient space have squared magnitudes ranging over the open positive
orthant. A polynomial relation in h would vanish on that open set and
therefore be zero. Hence homogeneous invariant polynomials of degree 2k
contain at least

    binomial(n/2+k-1,k)

independent monomials. Materializing the entire invariant moment basis
does not make degrees of order sqrt(n) quasipolynomial. This dimension
bound does not prohibit a sparse high-degree certificate or a compressed
proof representation.

The obstruction concerns the precise scalar-grid and class-floor
generators specified here. It does **not** prove a rank bound for the
exact Boolean arithmetic encoding, or exclude additional global
ideal-allocation equations, branching with separately charged guards,
compressed high-degree proofs, or another quantum algorithm. In
particular it supplies no unrestricted exact-SVP algorithm. A universal
certificate route must exploit arithmetic beyond these scalar images
and additive class-norm metric floors, with its acquisition and size
priced explicitly.

The root independently checked the commutator, Gaussian scalings,
preordering products and degree accounting, covariance determinant bound,
and class-norm floor budget against the cited source. The critical peer
independently checked the same arguments, including the shifted-grid
extension. This is an independently reviewed mathematical proof, not a
formal proof-assistant artifact or an algorithm benchmark.
