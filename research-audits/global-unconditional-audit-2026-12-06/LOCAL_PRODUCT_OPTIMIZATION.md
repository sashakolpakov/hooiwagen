# Nearly optimal pointwise bounds for a written product of linear forms

The [two-factor correction](HOLOMORPHIC_MIXED_PRODUCT_CAPTURE.md) has an
explicit optimal local formula. For a written product of more factors,
small module rank gives a different fully priced operation: optimize in
each embedding's few local variables, then acquire a rational field upper
certificate. This improves testing of a supplied bank; it does not select
a successful bank on every input.

## Input and local optimization

Let E be a dyadic CM field containing Q(i), let F=E^+ have degree m,
and let h be a totally positive Hermitian form on E^R. Put q=av_F(h).
Let ell_1,...,ell_k be written nonzero E-linear forms and set

    f(z)=product_(j=1)^k ell_j(z),
    P(v)=Norm_(E/Q(i)) f(v).

Include acquired denominator clearings in the ell_j so that each ell_j
takes lattice words into O_E. Then P is Gaussian-integer-valued. All
clearing factors and their bit sizes remain part of the input to this
operation; no integrality is supplied for free by local optimization.

For each real embedding sigma of F, define

    c_sigma=max{ |f_sigma(z)|^2 : h_sigma(z)=1 }.       (1)

The ellipsoid is compact and f is not the zero polynomial, so c_sigma
exists and is positive. The variables are the 2R real and imaginary
parts of z. The two real polynomials h_sigma and |f_sigma|^2 have degrees
two and 2k. Their coefficients lie in the specified real embedding of F:
real and imaginary parts of a in E are (a+bar(a))/2 and (a-bar(a))/(2i).
Expanding these LOCAL polynomials takes (k+1)^O(R) field operations.
There is no expansion in all 2mR physical variables.

Use one-block real quantifier elimination on

    exists z: h_sigma(z)=1 and |f_sigma(z)|^2 > T.     (2)

The truth set is precisely T<c_sigma. Its endpoint is therefore acquired
by exact univariate algebraic root isolation and sign determination.
The critical-point/one-block bounds in
[Basu, Theorem 2.16 and Section 2.3](https://www.math.purdue.edu/~sbasu/raag_survey2011.pdf)
give (k+1)^O(R) structural cost, algebraic degrees and coefficient-height
factors, with polynomial dependence on the field/input bit size. Running
over all m embeddings adds polynomial factors. This does not invoke an
unproved general optimization extension of the quadratic-map sampler.

The resulting positive algebraic endpoints can be enclosed in rational
intervals to any prescribed relative error. Their degrees and heights
give a lower bound 2^(-poly(input size)*(k+1)^O(R)) on every c_sigma.
Thus the extra bit cost depends polynomially on log(1/epsilon), not on
the numerical reciprocal of the smallest endpoint. Each embedding is
handled separately; their individual fields are never combined into one
potentially exponential-degree compositum.

There is also a direct positive bracket avoiding a bound on the optimum's
minimal polynomial. A nonzero degree-k polynomial cannot vanish on the
whole grid {0,...,k}^R. Find w in that grid with f(w)!=0 in E; then every
embedding is nonzero. For every sigma,

    |f_sigma(w)|^2/h_sigma(w)^k <= c_sigma
         <= product_j (ell_j H^(-T) conjugate(ell_j)^T)_sigma.

These algebraic bounds have polynomial logarithmic sizes in the written
field data and numerical k. Exact rational enclosures and threshold tests
from (2) therefore obtain relative-error upper intervals with polynomially
many additional bits. No numerical scan down to a small positive value is
required.

## Acquire a single totally positive field upper certificate

For rational 0<epsilon<=1, acquire t in F with

    c_sigma <= sigma(t) <= (1+epsilon)c_sigma          (3)

at every embedding. Here is explicit control of the interpolation step.
For m>1, write E=Q(zeta), zeta^m=i. The real basis

    1, zeta+zeta^-1, ..., zeta^(m-1)+zeta^(-(m-1))

has embedding matrix with columns 1 and 2cos(j theta_a), where
theta_a=(2a+1)pi/(2m), 0<=a<m. Its columns are orthogonal, with squared
lengths m and 2m. Consequently inversion has polynomial norm bounds;
no badly conditioned generic Vandermonde matrix is assumed away.

Acquire rational upper approximations to the c_sigma with sufficiently
small relative error, interpolate their real coefficient vector in this
basis to sufficient precision, and round the coefficients to rationals.
Every basis conjugate has absolute value at most two. Choosing rounding
error O(epsilon*c_min/m) and adding a positive rational bias of order
epsilon*c_min bounds the error at all embeddings and guarantees (3).
The preceding endpoint lower bound prices every required bit. For m=1,
an ordinary rational upper interval endpoint suffices.

Finally verify t>0 and, separately at every specified embedding, the
emptiness of

    h_sigma(z)=1 and |f_sigma(z)|^2 > sigma(t).        (4)

This uses the same exact local algorithm and degree bounds as (2).
The certificate is the written field element t together with these
reproducible exact checks. Floating-point signs never certify acceptance.
No general SOS representation or low SOS degree is asserted for (4).

## Global bound, optimality and the remaining strict comparison

Homogeneity gives |f_sigma(z)|^2<=sigma(t)*h_sigma(z)^k. Multiplication
and AM--GM therefore give the exact rational upper bound

    |P(v)|^2 <= kappa*q(v)^(km),
    kappa=Norm_(F/Q)(t).                              (5)

The optimal POINTWISE coefficient in (5), over the full real embedding
space, is exactly

    kappa_opt=product_sigma c_sigma.                  (6)

The inequality follows from (1) and AM--GM. For equality, independently
choose a local maximizer in each embedding with h_sigma=1. These choices
are valid coordinates in the full real embedding space and give q=1.
They need not be a rational field word or a lattice word. Hence

    kappa_opt <= kappa <= (1+epsilon)^m*kappa_opt.

Choosing epsilon of order 1/m gives a constant multiplicative loss at
total cost (k+1)^O(R) times a polynomial in m, written bits and
log(1/epsilon). If R and log(k+1) are polylogarithmic in conductor
degree, this cost is quasipolynomial. Exact norm determinants and output
coefficient heights are included.

For energy cap B, the rational comparison kappa*B^(km)<1 certifies
P(v)=0 by Gaussian integrality. Every candidate then belongs to one of
the known proper E-kernels ker(ell_j); their lattice intersections and
all children still need acquisition and charging. A sufficient margin
for this acquired comparison is

    kappa_opt*B^(km)<(1+epsilon)^(-m).

Failure of the acquired comparison does not prove that the exact optimum
fails the strict test. Computing the exact branch product in (6), or
refining until a potentially tiny strict gap is resolved, has not been
assigned a uniform polynomial precision bound here. The output is a
guaranteed relative upper approximation and an exact valid certificate,
not an exact global threshold-decision oracle.

## Scope

This operation gives a nearly optimal individual bound for ANY written
factored norm product in small E-rank, beyond the inherited Hilbert norm.
It does not give an all-combination dual Gram for sums of different norm
products. It does not acquire the covectors, prove a useful margin for
some bounded portfolio on every input, or replace the exact-SVP recursion.
No real-algebraic optimizer or new benchmark was executed for this note.

The Socratic peer independently checked the local dimensions and degree
bounds, positive grid brackets, field interpolation, exact validation and
global sharpness argument, including the unknown-margin limitation.
