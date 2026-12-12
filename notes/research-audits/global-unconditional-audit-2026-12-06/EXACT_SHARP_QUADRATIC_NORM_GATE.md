# Proposed exact sharp quadratic norm gate

This is a symbolic proof and an operation design, not an executed test.
No saved direction, power, norm or interval has been evaluated. It can
replace a short power menu in a separately reviewed operation without
changing the acquired coefficient lattice or the original quadratic
readout. It does not guarantee that a reduced row passes.

For the ORIGINAL unary metric and intrinsic pencil, the subsequently
proved [exact original-field sharp-product theorem](EXACT_INTRINSIC_UNARY_QUADRATIC_SHARP_PRODUCT.md)
is stronger: after verifying the original root-isometry identity, it
decides the sharp score exactly in E^+, including equality, with
polynomial written-bit cost and no precision-ceiling UNKNOWN. The
degree32 native-reduction proposal should use that structural gate.
The fixed-ceiling design below remains a sound general binary fallback;
it is not an additional prescribed candidate test or a change to any
frozen experiment.

## Direct certificate and source normalization

Use the conventions and exact invariants of
[the quadratic power theorem](EXACT_BINARY_QUADRATIC_POWER_KERNELS.md).
Let F=Q(zeta_32), m=[F:Q(i)]=8, let L be the actual rank-two O_F source,
and let q=av(h) for its positive Hermitian metric. For a nonzero written
quadratic f, acquire kappa, delta in F^+ and the COMPLETE value ideal
J=<f(L)>_(O_F). At each real embedding sigma, put

    D_sigma = kappa_sigma^2 - 4 delta_sigma,
    lambda_sigma = (kappa_sigma + sqrt(D_sigma))/2.       (1)

Takagi diagonalization proves D_sigma>=0 and lambda_sigma>0. These are
the squared larger singular values of the metric-normalized quadratic;
in particular

    |f_sigma(z)|^2 <= lambda_sigma h_sigma(z)^2.

Taking the product and applying AM--GM to the eight nonnegative local
energies proves

    |Norm_(F/Q(i))(f(z))/gamma_J|^2
      <= [product_sigma lambda_sigma] q(z)^16/Norm_(F/Q)(J),  (2)

where gamma_J generates Norm_(F/Q(i))(J). This quotient is Gaussian
integer-valued on the ACTUAL source, including when J is fractional.
Thus a rational certificate

    product_sigma U_sigma * B^16 < Norm_(F/Q)(J),
    0 <= lambda_sigma <= U_sigma,                         (3)

forces f=0 on every original word through cap B. In the proposed
degree32 case B=8. There is no Fock prefactor and no numerical power
parameter. The original equivariant quadratic has the same paired-line
readout as before. Every field coefficient, source ideal and energy
normalization must still be independently bound to the inherited input.

Equation (3) supplies a sufficient exact certificate even if the
intermediate intervals are loose. No floating product or approximate
ideal can replace it. The sharp score is also the limit governing the
same-variable power recurrence, but that fact is not needed for (2).

## Real-field representation and fixed-degree isolation

Set theta=zeta_32+zeta_32^(-1). Its real conjugates are the eight distinct
roots in (-2,2) of

    p(X)=X^8-8X^6+20X^4-16X^2+2.                        (4)

This follows by applying the doubling recurrence to 2 cos(pi/16).
The real basis is 1,C_1(theta),...,C_7(theta), with

    C_0(X)=2, C_1(X)=X, C_j=X C_(j-1)-C_(j-2).

The constant basis element is 1, not C_0. Convert kappa and delta by
exact cyclotomic coefficient arithmetic and verify the conversion back
to the original field; conjugation-fixedness is an exact check.

An exact rational Sturm chain for (4) certifies eight pairwise disjoint
rational intervals, each containing exactly one root and together
containing all eight roots. Endpoints must not be roots. Subsequent
bisections are justified by the same root counts. There is no
assignment of independently sampled algebraic roots to coefficients:
both kappa and delta are evaluated in the SAME interval at each
embedding.

For each interval, exact rational Horner arithmetic gives intervals
K=[k_lo,k_hi] and V=[v_lo,v_hi]. Interval squaring and subtraction give
an enclosure [d_lo,d_hi] for K^2-4V. The mathematical invariant (1)
allows the lower endpoint to be replaced by max(0,d_lo); a negative
upper endpoint signals invalid source arithmetic, not a passing row.
Choose a nonnegative dyadic q_hi with q_hi^2>=max(0,d_hi), and set

    U=max(0,(k_hi+q_hi)/2).                              (5)

The root bound and (1) prove lambda<=U. An integer square root after
denominator clearing produces q_hi; the verifier only needs its exact
rational square inequality. The product comparison (3) is exact
integer/rational arithmetic. Rank-one quadratics with delta=0 and
repeated Takagi values with D=0 need no special algebraic extension.

Optionally, dyadic lower square bounds and k_lo supply lower lambda
bounds L_sigma>=0. The explicitly normalized inequality

    [product_sigma L_sigma]*B^16/Norm_(F/Q)(J) >= 1

certifies refusal of every same-variable power of that fixed direction.
Failure of an upper test alone does not supply that refusal.

## Price, precision ceiling and audit record

Freeze a refinement schedule, maximum root-interval depth and dyadic
square-root precision before the operation. All row tests use this
schedule, and all prescribed rows finish or retain an explicit failure
record before any selected readout. At the ceiling, unresolved (3)
returns UNKNOWN; elapsed time or an almost-strict comparison is not a
certificate. A row may instead pass its already prescribed exact Fock
test, if that test is separately part of the frozen schedule.

Let beta be the written bit height of kappa, delta, J and the field
conversion, and let P be the chosen maximum precision/refinement depth.
There are only eight embeddings and degree-seven coefficient
polynomials. Root counts, interval operations, dyadic square roots,
ideal-norm comparison and certificate verification have polynomial
bit cost in beta+P. This is a fixed numerical-precision bound, not a
polynomial-in-log(P) claim. Field/ideal acquisition and native LLL
remain separately charged operations.

For an explicit sensitivity bound, |C_j'(x)|<=j^2 on [-2,2]. Hence
sum_j |c_j| j^2 bounds the effect of root-interval width on a written
coefficient polynomial. Ordinary interval Horner also converges at a
rate polynomial in the written coefficient magnitudes. The square-root
map is at worst one-half Holder at D=0. Therefore any STRICT sharp
margin is eventually certifiable with increasing precision, and the
required precision is bounded in terms of beta and the logarithm of
the inverse margin. No input-uniform favorable margin or fixed ceiling
success is inferred.

The record should retain: exact real-basis coefficients and conversion
identities; the root polynomial and Sturm chain; isolating intervals
and variation counts; all rational K,V,D enclosures; dyadic square
bounds; the exact final product inequality; and the full ideal-norm
binding. These witnesses permit a verifier to avoid numerical
Takagi diagonalization, transcendental evaluation and power expansion.

This gate was proposed by the parent and independently checked here
from the already reviewed two-invariant/Takagi formula. The parent and
proof auditor both completed full-text review of the normalization,
eight-embedding exponent, exact enclosures, repeated-singular-value
case, and bit costs. The optional lower-bound normalization above
incorporates the auditor's wording clarification. No intervals or row
values were evaluated, and no experiment or frozen file changed.
