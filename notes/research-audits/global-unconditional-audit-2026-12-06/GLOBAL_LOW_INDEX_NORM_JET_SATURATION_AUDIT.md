# Independent global-composition audit for low-index coordinate jets

The proposed [global saturation composition](GLOBAL_LOW_INDEX_NORM_JET_SATURATION.md)
is valid with the degree and local-coordinate qualifications below. It
acquires the complete lattice of Gaussian-integer-valued polynomials in
a written independent span; it does not assert that the span contains a
successful SVP certificate. No experiment or frozen artifact is involved.

## Coordinate and degree interface

Let E=Q(zeta_(4e)) and let L be the acquired full O_E-module of rank R.
It need not be globally free. Choose an E-coordinate map for which the
completion of L at the unique dyadic prime has image B^R. Such a local
basis is sufficient: global words in L are dense in this completion,
so their finite-precision value modules equal those on B^R. The
coordinate map and any global denominators must be recorded.

The local basis can be chosen from GLOBAL E-rational words: compute
L/pi L, select R global lifts of an F_2 basis, and apply local Nakayama.
These words form a basis after dyadic localization, and their E-linear
coordinate inverse is well defined. An arbitrary basis with genuinely
p-adic coefficients would not automatically extend to an E-coordinate
map. Normal forms and linear algebra price the global-lift choice.

At odd primes these coordinates need NOT give a product module.
Acquire a local basis of each unramified E-block and substitute it in
the coordinate forms. The resulting forms may be correlated. The
unramified theorem permits this: its free variables are the acquired
local module coordinates, not the original selected coordinate forms.

Use low-index coordinate polarizations covered by
[ALL_PRECISION_TRACE_PRODUCT_VALUE_MODULES](ALL_PRECISION_TRACE_PRODUCT_VALUE_MODULES.md),
with total positive coefficient-index budget J. The dyadic application
requires actual independent local coordinates; an arbitrary rational
chart whose dyadic image is a proper sublattice is not sufficient.

Distinguish two degree bounds:

* D_phys bounds the ordinary physical degree of every supplied bank
  polynomial; it prices rank sampling and evaluation heights.
* D_par bounds the full parameter degrees required for the odd-prime
  interpolation, such as e*sum_i s_i in a mixed norm polarization.

Both bounds must be charged. For the stated genuine coordinate
polarizations they are comparable. For N(1+T ell)^s at low index h,
D_phys can be h whereas the raw interpolation degree is es; the low
physical degree alone does not price that alternative interpolation
route. Degree-zero and zero-dimensional identity quotients are direct.

## Independent bank and capped actual-word sampling

Acquire physical identities by the Laurent/embedding monomial method,
then retain h independent columns. Clear a known global Gaussian scalar
denominator so their coefficients in the ORIGINAL integer word basis
are Gaussian integers. The rational span is unchanged. Denominator
clearing, dependencies and the output map back to the original bank
must be retained explicitly.

For h>0, sample actual word coordinates independently from
{0,...,2D_phys}, with the constant case handled separately. Conditional
on any incomplete row span, some nonzero linear combination of the
independent polynomials annihilates that span. Its degree is at most
D_phys. Schwartz--Zippel therefore bounds the probability that the next
evaluation fails to increase rank by less than one half.

At each of h rank stages allow

    m=ceil(log_2(h/delta))

independent attempts. Exact rank tests either acquire a nonsingular
Gaussian-integer evaluation matrix E_0 or return NO OUTPUT. The latter
event has probability at most h*2^(-m)<=delta. Adaptivity of the current
span is harmless because the estimate is conditional on all previous
samples. A finite cap never converts failure to find a row into a
mathematical exclusion.

Actual bank evaluations, including known coefficient divisions, are
computed exactly. Numerical degrees and original coefficient heights
give polynomial bit bounds on these evaluations, det(E_0), and
Norm_(Q(i)/Q)(det E_0), in the charged structural parameters.

## Every relevant prime is acquired

Let M be the value-row lattice of the scaled independent bank. Then

    row_(Z[i])(E_0) subset M subset Z[i]^h.                  (1)

Consequently M is full at every Gaussian prime not dividing det(E_0).
Factor its rational norm using the charged quantum factoring procedure,
and verify primality and the complete factor product. Recover Gaussian
factors as follows: 2 supplies 1-i; a rational prime p=3 mod4 remains
Gaussian prime; a prime p=1 mod4 supplies both conjugate Gaussian
primes. Their actual valuations in det(E_0) are computed exactly, so
orientation is not guessed. Primes of valuation zero require no work.

For rho dividing det(E_0), put b_rho=v_rho(det(E_0)). The adjugate
identity and (1) give

    rho^(b_rho) A_rho^h subset M_rho.

Thus precision T_rho=b_rho+1 determines the ENTIRE local value module:
lift the acquired residue module and adjoin rho^T_rho A_rho^h. The
adjoined module already lies in M_rho. This is not a one-layer Smith
acceptance test and does not assume a small fixed-divisor depth.

All randomized/quantum suppliers may be capped and may decline.
Accepted factor data must have verified prime factors and complete
product, so an accepted normalization is exact. Include rank, factoring
and any local-data supplier failures in one declared error budget.

## Complete local procedures

At the dyadic prime, the chosen coordinates identify the completed
module with B^R. The low-index Laurent coordinate corollary of the
all-precision trace-product theorem therefore applies. It handles all
valuation patterns and zero-coordinate endpoints, not merely units.
Its dependence on requested precision and recorded coefficient
denominators is polynomial; no exponential-in-precision Boolean method
is substituted here.

At an odd Gaussian prime every E-block is unramified. Introduce a
parameter for each positive-index coefficient extraction. The total
number of parameters is at most J; index-zero factors are direct
evaluations at parameter zero. Interpolate each parameter to its FULL
degree, using a tensor product of ordinary integer grids. There are
at most (D_par+1)^J grid columns per written product, a charged QP
quantity in the stated regime.

Every grid value is a raw relative norm of a written polynomial:

    product_i N(x_(a_i)+t_i x_(b_i))^s_i
       =N(product_i (x_(a_i)+t_i x_(b_i))^s_i).

Its local degree is the numerical sum of the multiplicities. After
substituting the acquired local module basis, clear known local
coefficient denominators and invoke
[TEICHMULLER_DIGIT_VALUE_MODULES](TEICHMULLER_DIGIT_VALUE_MODULES.md).
The complete joint raw value module, including dependencies among
grid columns, is acquired at every requested precision. No independence
of the substituted coordinate forms is required.

For several local blocks, FIRST combine raw norm-value modules by CRT
independence and Hadamard products. THEN apply the rational coefficient-
extraction map, known trace divisors, global scaling and column changes.
Applying individual coefficient extraction before the global norm
product would generally be wrong. Vandermonde interpolation denominators
and local-coordinate denominators are included in one common raw
precision shift. The unramified input-digit bound depends on degree,
not this output-precision shift, so original height stays polynomial.

## Global intersection, dual, and costs

Each exact local module imposes a Gaussian congruence lattice in
Z[i]^h. Intersect these lattices by Gaussian HNF. At all omitted primes
(1) already gives the full standard module, so the result is exactly M.
The integer-valued coefficient lattice is the BILINEAR evaluation dual

    M^vee={c in Q(i)^h : sum_j m_j c_j in Z[i] for all m in M}.

Finally transport the resulting polynomial basis through the recorded
independent-bank map and scalar clearing. Add the exact identity kernel
only if the output convention asks for coefficient vectors in the
original dependent presentation rather than actual polynomial classes.

The number of Gaussian primes is bounded by the bit length of the
sampled determinant norm. Their exponents, interpolation denominators,
and all shifted precisions have bit/numerical lengths bounded by QP
structural factors times a polynomial in original coefficient height.
The local algorithms depend polynomially on these precisions and on
log Norm(rho). Finite-field factorization/local descriptions and their
verification are charged; no large residue field is enumerated.

For R,J polylogarithmic and numerical degrees and written bank sizes
QP in conductor n, the total is QP(n) times a FIXED polynomial in
original written height, with the declared sampling/factoring error
budget. Both full-degree interpolation and all explicit column/output
counts are included. This is complete normalization of the declared
bank, not uniform successful-bank selection or a global exact-SVP
algorithm.

Reviewed independently by socratic_peer on 2026-12-07 from the root
proposal, the complete saved theorem, and the cited complete local
procedures. The mixed zero-coordinate shifts, full-degree interpolation,
map-after-CRT ordering, and value-dual transport also passed the full
saved-theorem check. No arithmetic run was performed.
