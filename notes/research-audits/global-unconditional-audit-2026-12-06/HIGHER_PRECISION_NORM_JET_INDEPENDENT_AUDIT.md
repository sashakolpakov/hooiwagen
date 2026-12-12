# Independent audit of higher-precision polynomial norm jets

The complete saved [higher-precision theorem](HIGHER_PRECISION_POLYNOMIAL_NORM_JETS.md)
passes this independent mathematical review. No experiment, old executable,
or frozen checker was run.

For a monomial evaluated on an integral affine binary grid, multinomial
valuations give divisibility 2^(|S|-w) on support S, where w is its binary
exponent weight. Constants and repeated bits do not weaken this bound;
the normalized trace is integral and preserves it. Applying the argument
directly to F(T)^r retains the divisible coefficients that a mere count
of the expanded monomials could lose.

The Newton-partition scalar has valuation at least w-1 for total index
at most e, and at least w for a proper index below e. Jensen's inequality
and the factorial valuation bound prove the claim; the small cases w=1,2
use the strict total-index inequality. Thus both N(F) and its normalized
trace-adjugate derivative have support bounded by (b+1)(log_2(e)+1) at
integer 2-adic filtration b. After fixing the common low 2R input bits,
every nonconstant high-support coefficient of a raw norm is even. This
gives the multiplicatively stable bound 2b(log_2(e)+1), and yields

    d_a = 2R + [2(a-1)+v](log_2(e)+1)

for products of at most v specified normalized jets modulo 2^a.
The derivative branch divides only by an odd integer after the known
coefficient divisor is removed. At higher precision that inverse must
be computed; replacing it by one would be incorrect.

The higher-power extraction identity is valid over the commutative
integral coefficient ring. It uses Frobenius only modulo two and then
lifts by repeated squaring. Coefficients are raised to literal powers,
not acted on by an assumed Frobenius automorphism modulo four. The
resulting carry width O(2^a eK) is explicit, so binary multiplicities
are priced without concealing exponential dependence on precision a.

The deterministic low-support value set generates the full module by
finite differences. For random acquisition at characteristic four and
higher, the maximal-submodule/Nakayama argument is the correct one:
the ambient additive group is not an F_2 vector space. There are at most
2^P residue-linear tests on M/rho M. Each nonzero test composed with
the actual value function is a nonzero Boolean polynomial of degree
at most d_a, giving the stated sample count and failure probability.

New linear divisions in the original span are valid through the TOTAL
charged depth. The finite-difference coefficients are divisible whenever
all values are, so division preserves the available support bound.
Multiplication after division changes the product count and denominator
depth and must be charged anew. Neither unlimited fresh divisions nor
polynomial dependence on unrestricted precision follows.

The separate [all-precision trace-product operation](ALL_PRECISION_TRACE_PRODUCT_VALUE_MODULES.md)
removes precision from the support exponent when an exact bounded-trace
representation is supplied. The embedding-block argument correctly
prevents treating every norm as an exact product of fewer than e traces
of ordinary B-polynomials in the original sources. Coordinate norm
characters can be added separately but do not supply arbitrary affine
norm correlations. These are complementary scoped acquisition results;
neither proves global successful-bank coverage.

Reviewed by proof_audit on 2026-12-07, from the complete saved source note.
