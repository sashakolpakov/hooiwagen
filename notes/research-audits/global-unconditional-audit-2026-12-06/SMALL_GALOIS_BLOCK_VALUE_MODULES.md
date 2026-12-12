# Exact joint acquisition on small Galois tensor blocks

This arithmetic composition performs a partial field norm, acquires all
integer-valued combinations on that block, and only then forms the remaining
norm. It is an unconditional operation on supplied banks, not an unrestricted
SVP theorem. Numerical degrees, expanded coefficients and charts are charged.
No experiment or quantum subroutine is executed here.

## Explicit dyadic restriction

Let E=Q(zeta_(2n)), n a power of two, and let h divide n/2. Put

    F=Q(zeta_(2n)^h), [E:F]=h,
    H=Gal(E/F),      Q(i) subset F.

The known integral orders satisfy

    O_E = direct_sum_(j=0)^(h-1) zeta^j O_F.

The original O_E-module L, including a nonfree module, is an O_F-module
of rank hR. Its original marking restricts to J^h. The given ordinary
basis supplies O_F-generators, and the charged
[pseudo-HNF interface](RELATIVE_DESCENT_COMPUTATION_AUDIT.md) acquires a
nonfree O_F-pseudo-basis. Both fields have supplied maximal power-basis
orders, primitive elements and polynomial-size multiplication constants.
No class-group oracle or generator of a nonprincipal ideal is assumed.

## The block polynomial

Supply P E-coefficient polynomial expressions f_i built from the R source
coordinates and their H-conjugates, with total degree at most K. Their
expanded local expressions, or the cost of acquiring those expressions,
are input data. An H-conjugate is F-linear. In the acquired hR-dimensional
F-chart, each f_i is an ordinary polynomial in hR variables with
E coefficients and degree at most K.

Define the partial norm polynomial

    g_i(U) = Norm_(E/F)(f_i(U)).

Here H fixes the formal variables U and acts on their E coefficients.
Thus g_i belongs to F[U], has degree at most hK, and on each actual
source word equals the partial field norm of f_i evaluated at that word.
Conjugate source coordinates have not been treated as independent.

Acquire the coefficient array by the determinant of multiplication by
f_i in the relative power basis. Polynomial-matrix determinant arithmetic
or interpolation costs polynomial in h and the number of monomials of
degree at most hK in hR variables. The multiplication table, denominators,
coefficient-height growth and source-chart conversion are included.
A circuit encoding of enormous degree does not remove these charges.

## Complete block saturation and later combinations

Apply the [joint q-ordering theorem](Q_ORDERING_JOINT_E_VALUE_MODULES.md),
with base field F and source rank hR, to g. It returns exactly

    V_H = span_(O_F) { (g_1(x),...,g_P(x)) : x in L }.

The lower simplex uses binomial(hR+hK,hR) evaluations; normalized local
precision is w_q(hK)+1. Every evaluation is at an actual original lattice
word. Only prime ideals of norm at most hK require correction. The
polynomial identity quotient and bilinear dual are retained exactly.

Every subsequently supplied c in F^P then has a known value ideal

    J_c = c.V_H,
    g_c = sum_i c_i Norm_(E/F)(f_i).

For a nonidentity g_c, ordinary F-polynomial continuity and module CRT give
the COMPLETE Gaussian norm-value ideal

    < Norm_(F/Q(i))(g_c(x)) : x in L >_(Z[i])
        = Norm_(F/Q(i))(J_c).

This is a joint module of partial norm tensors. Its dual includes all
O_F-integer-valued combinations in their declared F-span, beyond separate
ray normalization. The outer norm preserves cancellations acquired inside
the blocks. In general,

    Norm_(F/Q(i))(sum_i c_i Norm_(E/F)(f_i))

is not a Gaussian linear combination of the original full norms. The
operation does not acquire the joint Gaussian module of those full norms.

## Cost and geometric interface

The cost is polynomial in

    n, P, h, R, hK, binomial(hR+hK,hR)

and original written bits, with a FIXED exponent on the latter. It is
quasipolynomial when hR, log(K+1) and log(P+1) are polylogarithmic in n.
Expanded coefficient height must fit the charged input size. No exponent
on original height grows with hR.

Since F contains Q(i), the invariant metric remains Hermitian in the
F-chart, with local rank hR. Its correctly normalized form is
h_F=(1/h) Tr_(E/F)(h_E), whose average is the original q; recovery from
the original Gram and J^h includes this factor. Existing exact local
contractions and tensor powers apply at this rank with their stated
degree costs. Arithmetic
saturation alone guarantees neither a strict geometric bound, a useful
zero set nor affordable complete child readout.

The case h=1 is the original local coefficient bank. Larger small h
combine a few embedding factors before saturation, without expanding the
remaining global tensor. At h=n/2 the operation acquires the whole
Gaussian norm bank, but the displayed simplex cost can be exponential.
That endpoint is not claimed affordable.

The [full independent review](NONHOLOMORPHIC_AND_GALOIS_BLOCK_VALUE_AUDIT.md)
accepts the source restriction, norm polynomial, joint module, metric
normalization and cost accounting. This composition does not upgrade any
earlier coverage claim.
