# Gaussian tensor minima and the trace-covariance boundary

This independent audit separates an exact Gaussian tensor reduction from
a cheaper covariance relaxation. It uses established convex integer
optimization, not a new general oracle theorem. No experiment is run.

## Binary factor and arbitrary base metric

Let A be a binary positive Hermitian lattice over Z[i], and L any positive
Hermitian Gaussian lattice. With the tensor product metric,

    mu(A tensor_(Z[i]) L)=mu(A)*mu(L).                  (1)

For a tensor of field rank one the inequality is immediate after integral
factor extraction over the PID Z[i]. For rank two, saturate its two
L-coordinates to a Gaussian rank-two submodule S of L. In bases of A,S,
its coefficient matrix C is integral with nonzero Gaussian determinant.
The trace/determinant inequality gives

    q(tensor)>=2 sqrt(det H_A det H_S)*|det C|
             >=2 sqrt(det H_A det H_S).

The exact binary Gaussian Hermite bound is mu(M)^2<=2 det H_M.
Indeed a shortest vector is primitive and extends to a Gaussian basis;
reduce the other basis vector modulo it. If its Gram is (a,c;cbar,b),
then b>=a=mu(M) and |c|^2<=a^2/2, so det H_M>=a^2/2.
Applying this to A and S proves the lower inequality in (1), since
mu(S)>=mu(L). A simple tensor of two shortest vectors proves equality.

This proves minimum-value multiplicativity. The determinant estimate is
not strict: it does not assert that every shortest tensor is decomposable
or establish an E-type theorem in that stronger sense.

For integral G,J with J^2=-I and J^T GJ=G, the graph
y=(aI+bJ)x+Qz is exactly the binary Gaussian graph factor tensor L.
Thus its minimum is the computed binary-factor minimum times mu(L).
The reduction preserves the unresolved base minimum. When L has growing
cyclotomic degree, this is not a solution of that remaining problem.

## Exact binary acquisition in polynomial written bits

For a rational Hermitian Gram H=(a,c;cbar,b), use q(z)=z*Hz.
Nearest-Gaussian size reduction gives |c/a|^2<=1/2. Swap basis vectors
only when b<3a/4 and repeat. At termination the Schur pivot satisfies

    d=b-|c|^2/a>=a/4.

The first basis vector gives an incumbent a, so every shortest vector
has |z2|^2<=4. There are 12 nonzero Gaussian choices in this closed
disk, each with at most four nearest choices of z1 to -(c/a)z2.
For z2=0, exclude the origin and test the four units. At most 52
candidates therefore include a shortest vector. The closed disk is
essential: the four norm-four endpoints cannot be dropped. Keeping all
nearest ties is needed if claiming all minima, although one witness
suffices for exact SVP. Equality b=3a/4 may stop.

Clear one original denominator D. Every basis norm remains on the
positive (1/D)-integer grid. Swaps shrink a by a factor below 3/4, so
there are O(log(D*a_initial)) swaps. Size reduction never increases b;
swaps only exchange norms. Both basis norms therefore stay below the
initial maximum B. The smallest eigenvalue of the original H is at
least det(H)/trace(H). Every unimodular basis column thus has ordinary
squared norm at most B*trace(H)/det(H), a polynomial-bit bound. This
also bounds reduction quotients and all intermediate exact arithmetic.

For a marked integral 4-dimensional input, a Gaussian basis can be
acquired without a supplied module chart. Choose a rational cyclic
chart C=[e1,Je1,ej,Jej], then clear a denominator in C^-1 Z^4. Its four
public generators form an integral 2-by-4 Gaussian matrix. Extended-gcd
unimodular column operations reduce the first row, then the remaining
second row. Apply the same Gaussian combinations to the original
integer vectors, with (a+bi)v=av+bJv. Their Gaussian span is exactly
Z^4 by J-stability, so no saturation is omitted. The resulting u,v
must pass the exact checks

    B=[u,Ju,v,Jv] integral unimodular,  JB=BJ0.

The eliminated original columns must be zero. Fixed matrix dimensions,
determinant bounds, and Gaussian Euclidean coefficient bounds give
polynomial written heights. The acquired H12=<u,v>+i<Ju,v> is correct
for the conjugate-linear-first convention z*Hz; the completion uses
c/a without conjugation. This convention differs from the linear-first
Hermitian polynomial used in the cyclotomic norm-kernel notes.

## A polynomial-bit four-correlation relaxation

For y=(aI+bJ)x+Qz define S=q(x), U=<x,z>, V=<Jx,z>, W=q(z).
The physical correlations R=<x,y>, I=<Jx,y>, T=q(y) obey

    R=aS+QU, I=bS+QV,
    T=(a^2+b^2)S+2Q(aU+bV)+Q^2 W.                     (2)

Thus source integrality implies the stronger inverse-graph condition
T-2aR-2bI+(a^2+b^2)S=0 mod Q^2, as well as the two mod-Q tests.
For even Q it implies the previous T=(a^2+b^2)S mod2Q constraint.

Compute the exact integer span Lambda of all (S,U,V,W): expand their
four integer quadratic polynomials in (x,z), place each monomial's
coefficient vector in Z^4, and compute HNF. Square coefficients are
values at basis vectors; mixed coefficients follow by polarization.
Hence those O(d^2) vectors generate exactly the span, in polynomial
written bits. They do not describe all represented covariances.

The complex PSD condition is

    S>=0, W>=0, SW>=U^2+V^2.                            (3)

Here the covariance matrix is C=(S,U-iV;U+iV,W), so E=tr(H_A C)
for the standard binary graph Gram H_A with upper off-diagonal Q(a-bi).

It is an inequality in arbitrary complex rank. Equality for S>0
implies z=(U/S)x+(V/S)Jx; physical equality has the analogous formula
for y. When S=T, the special endpoints R=+-S force y=+-x by
q(y+-x)=0. These are valid alignment implications; imposing equality
on every higher-rank word would discard valid inputs.

Parameterize Lambda by at most four integer variables and impose (3)
and 1<=E<=B, where
E=(1+a^2+b^2)S+2Q(aU+bV)+Q^2W. This is a convex semialgebraic set
given explicitly by fixed-degree polynomials. The linear lower bound
excludes the zero covariance without making the set nonconvex.
The binary coefficient matrix of E is positive definite with determinant
Q^2; its least eigenvalue is at least Q^2/(1+a^2+b^2+Q^2). Therefore
the cap gives polynomial-bit coordinate bounds, including singular faces.

Khachiyan--Porkolab's Theorem 1.2 gives polynomial-bit integer
optimization for this fixed-dimensional explicit convex semialgebraic
description; Corollary 1.3 includes the semidefinite case. The result
handles lower-dimensional feasible sets and does not assume an external
SDP oracle or a strictly positive feasible point. This is an application
of that established algorithm, not an implementation claim.
[Primary paper, pp.208--209](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Khachiyan/00230207.pdf).

For the standard Gaussian coefficient base Z[i], this integral
two-by-two PSD optimization is exact. A rank-one integral Hermitian
matrix is alpha*c*c*, with primitive Gaussian c and positive integer
alpha, so it supplies a word of no larger energy. For rank two,
det C>=1 gives E>=2sqrt(det H_A)>=sqrt(2)*mu(A). A minimizer must
therefore have rank one and alpha=1. Gaussian gcds recover c. The
52-candidate algorithm above is a simpler concrete way to solve this
same binary problem; no convex-integer implementation is needed here.

## Why coarse projections do not solve arbitrary metrics

For arbitrary G, the integer span Lambda loses norm realization. An
explicit example is G=diag(aI2,(a+1)I2), a>=1, with blockwise Gaussian
quarter-turn J. The source covariance span is Z^4 for every a: the two
blocks supply each elementary Hermitian coefficient with relatively
prime multipliers a,a+1. With H=0 and Q=2, the projected PSD lattice
and objective E=S+4W are therefore independent of a. They admit the
false covariance (S,U,V,W)=(1,0,0,0). The actual graph minimum is a.
This is a failure of that precise projection, not an algorithmic hardness
claim. Tensor multiplicativity (1) correctly retains the base minimum.

The existing [quartic formulation](../../QUARTIC_HERMITIAN_TRACE.md)
retains all physical-slot Hermitian coordinates over the fixed quartic
PID, and proves global extraction. Its n^2/8 integer variables remain
the selection cost. More generally a full Hermitian covariance for a
module of rank k over a CM field of degree f takes f*k^2/2 integer
coordinates. Merely moving down the cyclotomic tower decreases f but
increases k; it does not produce polylogarithmically many variables.

The [field-rank cut](../../COVARIANCE_FIELD_RANK_CUT.md) can reduce k
when an affordably acquired native law is sufficiently concentrated in
a small field subspace. Its source, leakage, and near-containment
hypotheses are substantive. A full invariant orbit spans the full
lower-field rank; a rank-r subspace captures at most r/k of its uniform
orbit. The moment procedure does not establish the required concentration
for arbitrary inputs.

Conversely the [full-field gap](../dyadic-single-row/HERMITIAN_COVARIANCE_GAP.md)
already supplies integral, PSD, field-rank-one tensors below the graph
minimum that factor locally at every completion. Therefore imposing
those properties, their algebraic consequences, and further local
tests cannot suffice. Coarse relative traces inherit PSD and integral
coefficients, so simply taking more such projections does not create a
global factor. This does not imply that the full physical-slot covariance
over a smaller field passes: retaining those slots introduces additional
entries, and converting multiplication matrices can increase rank/trace
or introduce denominators. The exact quartic theorem is not contradicted.

Compact tensor identities may retain global consistency beyond this
relaxation; the cited counterexamples do not bound their circuit size.
What is still missing is a theorem that a globally sufficient collection
of such constraints can always be acquired with polylogarithmic numbers
of variables/types or otherwise quasipolynomial total work. Neither the
priced four-coordinate optimizer nor the Gaussian tensor reduction
provides that theorem.

## Independent update: compact boundaries and Gram corrections

The following checks concern the declared compact columns in
[the profile construction](COMPACT_HIGH_DEGREE_PROFILE_ACQUISITION.md)
and [positive-reference readout](POSITIVE_REFERENCE_BOUNDARY_READOUT.md).
They add no numerical test or uniform certificate-selection claim.
Let Q(x,t)=q(x)+lambda*t^2, K be the column degree, H the canonical
symmetric-tensor Gram, and A=aH+CRC^T be a PSD supporting pencil.

**Canonical positive-reference readout.** If a>0 and A vanishes on
v_K(x,1), then H v_K(x,1) lies in im C. Its top Riesz polynomial is
(x^T G y)^K. If every column's t=0 restriction is invariant under a
common complex structure T, T^2=-I, then that pure power is invariant.
A nonzero real linear form ell cannot satisfy ell(Ty)^K=ell(y)^K:
it would obey ell composed with T=+-ell, contradicting T^2=-I.
Hence the group contains no actual nonzero real word. E-linear norm-map
factors, their products and translates satisfy the top invariance;
padding columns t^K and x_j*t^(K-1) vanish at t=0 for K>=2.
The exact support query may therefore prefer a>0 and discard any such
residue group, even if its integer-profile relaxation is nonempty.
The remaining a=0 supports still need a separate readout.

**Circle correction and normalization.** For K=2m, these norm top
parts are invariant under exp(theta*T), not just the quarter-turn.
The canonical pure-power projection onto that invariant subspace has
squared norm c_K*q(x)^K, where

    c_K=binomial(K,K/2)/2^K.

Thus a canonical PSD pencil satisfies
f_A(x,t)>=a*(1-c_K)*q(x)^K. The homogeneous corrected reference kernel

    ((x^T G y)^2+(x^T G T y)^2)^m

is PSD and has diagonal q(x)^K. Its dual Gram on invariant columns is
c_K times the canonical Gram. The reference is singular off that
support: this uses the inverse on its range, not an ordinary full inverse.
The factor is c_K, not 2^(-m), despite the kernel being a power of a
degree-two corrected kernel.

Replacing only the t=0 block of Q^K yields

    K_new=K_old-(1-c_K)K_top,
    N_new=binomial(d+K,K)-binomial(d+K-1,K)
                              +binomial(d/2+m-1,m)^2.

The last term is the real dimension of the circle-invariant homogeneous
sector. All declared columns are supported there or in retained lower
x-degrees. The projected Veronese vectors span this active space, so
nonzero PSD pencils still define nonzero polynomials. Closed-image,
small-pencil, trace and convex-integer arguments apply on that space,
using N_new and K_new. The top Gram must be acquired at its stated cost.

**All-sector refinement for translated norm products.** Such columns
have holomorphic and antiholomorphic degrees at most m. In x-degree j,
retain exactly the charges with a+b=j and 0<=a,b<=m. Their canonical
projection norm is c_(j,m)*q(x)^j, with

    c_(j,m)=2^(-j) sum_(a=max(0,j-m))^min(j,m) binomial(j,a).

Normalize each retained sector by 1/c_(j,m). The diagonal remains Q^K,
the active real dimension is binomial(d/2+m,m)^2, and the column Gram
is sum_j c_(j,m) K^(x-degree j). Existing kernel formulas index t-degree
ell, so their coefficient ell receives weight c_(K-ell,m). The top
sector is the circle correction and sectors j<=m are unchanged.
This rescaled sector projector is generally different from simply
raising the degree-two augmented corrected kernel to the mth power;
that power assigns different weights to individual charges.

**The nontransfer caveat and a separate common-top proof.** Canonical
a>0 emptiness does not automatically hold for either corrected Gram.
For two Gaussian coordinate norms q=q1+q2 at K=2, the circle-corrected
pencil q^2-q1^2 is PSD with a=1 and vanishes on the nonzero line q2=0.
Such corrected faces can give useful children.

There is nevertheless a new rational readout for common strictly-positive
norm tops. Suppose all top columns are proportional to P0(y)^s, with
P0 positive on nonzero rational y, and d>=4. Corrected a>0 containment
would make ((x^T G y)^2+(x^T G T y)^2)^(K/2) proportional to P0(y)^s.
For nonzero rational x and rational G,T, the two orthogonal hyperplanes
contain a nonzero rational y. That forces the proportionality constant
to zero, contradicted at y=x. Thus these corrected groups contain no
nonzero rational word. This argument covers both corrections, whose
top blocks coincide; it does not cover dimension two or varied-map
banks with different top polynomials.

For a written structured bank of E-linear maps, its norm product has
degree K=sf and dual norm kappa. The strict tests kappa*B^K<1, or
c_K*kappa*B^K<1 with the homogeneous circle correction, are correctly
normalized. Their rational zero sets are exactly the union of the
written kernels, with polynomial-bit lattice-intersection readout.
A merely proper half-field kernel can have ring rank 2r-1; a complete
descent must additionally control child rank, branching and height.

Finally, any K+1 distinct projective pure powers are linearly independent
by a separating pair of linear forms and a Vandermonde argument. Thus
canonical a>0 containment in a span of dimension rho<=K permits at most
rho projective lines. An e-dimensional projective component needs span
dimension at least binomial(K+e,e). These are useful geometric bounds,
not a priced recovery algorithm from compact circuits. They do not
replace the explicit readout arguments above or prove successful bank
selection for every original input.
