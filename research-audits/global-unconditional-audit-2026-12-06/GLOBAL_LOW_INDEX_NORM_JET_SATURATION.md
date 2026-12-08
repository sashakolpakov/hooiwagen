# Global value saturation for low-index coordinate norm jets

This composes the new dyadic operation with the existing unramified one.
It acquires the COMPLETE global integer-valued polynomial lattice in a
supplied low-index coordinate-jet span, including nonfree global modules.
It does not establish that the span contains the equations needed for
unrestricted exact SVP.

Integer factorization is quantum-assisted. Random acquisition has explicit
failure budgets; accepted normalizations are exact. This is a mathematical
algorithm, not a quantum execution or a practical implementation claim.

## Bank and coordinate scope

Let E=Q(zeta_(4e)), e dyadic, O=O_E and A_0=Z[i]. Give a full O-module L
of rank R by its original integer basis and field action. At the unique
dyadic prime compute L/pi L, select R GLOBAL words lifting an F_2-basis,
and use those words as a local basis by Nakayama. Integer normal forms
of the original multiplication-by-pi matrix acquire these lifts. Their
E-linear coordinate inverse is therefore defined over E, rather than
being an arbitrary completed p-adic change of basis. Its coordinates x_1,...,x_R identify
the completed module with B^R, B=Z_2[zeta_(4e)]. Check this local module
equality and charge its normal forms/heights. A rational chart with an
unpriced finite-index image would not suffice. No free global O-basis or
principal ideal is assumed.

A family in the bank is

    W(T,x)=product_i N_(E/Q(i))(x_(a_i)+T x_(b_i))^s_i,
    W=sum_h W_h T^h,  g=gcd_i(s_i),
    Phi_h=W_h / (eg/gcd(eg,h)).                         (1)

Weights are positive integers and coordinates may be reused. Columns are
products of these coefficients and supplied Gaussian-rational combinations.
Let J bound the total coefficient-index budget in each product. Charge
BOTH the total physical degree D_phys and parameter degree D_par. For
these genuine coordinate polarizations each family's two degrees equal
e*sum_i s_i; take D to bound their sums across a product. Numerical D,
written factors, bank size and coefficient heights are charged. Here R,J
are polylogarithmic and D and the explicit bank size are quasipolynomial
in the conductor. The different family N(1+T ell)^s can have small physical
coefficient degree but huge parameter degree; it is not licensed by this
degree equality or the interpolation cost below.

The derivative proves the stated divisors coefficient-integral in integral
coordinate variables. They are not assumed to be full value divisors.
All further divisions in the supplied rational span are acquired below.

## Dyadic acquisition at every precision

On a nonzero coordinate stratum, factor the leading coordinate out of
each factor of W. The formal logarithm of the remaining product is

    e sum_(k>=1) (-1)^(k+1)
        tau(sum_i s_i (x_(b_i)/x_(a_i))^k) T^k/k,
    tau=Tr/e.

Its coefficient of index h expands over partitions of h and uses at most
h traces. A product of selected coefficients uses at most J traces. On
x_r=pi^(v_r)u_r, variable denominators involve only UNITS u_r. Powers of
pi become known coefficient denominators. Coordinate norm powers are
scalar characters of the independent unit actions.

If a leading coordinate is zero and its second coordinate is nonzero,
remove its factor T^(e s_i)N(x_(b_i))^s_i, shift the requested index by
e s_i and retain that norm character. Negative remaining indices give
zero. Two zero coordinates make the whole family zero. A zero second
coordinate with nonzero leading coordinate contributes a constant norm
character. These rules handle products, endpoints and the origin.

The [all-precision trace-product theorem](ALL_PRECISION_TRACE_PRODUCT_VALUE_MODULES.md)
applies chartwise. Its representative-grid lemma uses the original
POLYNOMIAL degree D, not the Laurent chart. Only

    (1+2e ceil(log_2(D+1)))^R

valuation strata are required, independently of output precision. The
unit-action space has QP dimension: total trace count is at most J, and
Laurent exponents in each trace have magnitude at most J. Exact finite-ring
closure gives the entire dyadic value module with polynomial dependence
on precision and original height.

The Laurent embedding-monomial expansion also acquires physical identities.
Identities on the dense coordinate torus are identities of the original
polynomials. Merge monomials and use exact linear algebra, retaining an
independent subset and every dependency. There is no assumed rank oracle
or expanded tensor over all physical variables.

## An acquired finite set of relevant primes

Let h be the known polynomial rank; rank zero is immediate. Retain h
independent columns and clear a known common Gaussian denominator q so
their physical coefficients are in A_0. Chart denominators raised to D,
the written normalizers and scalar denominators provide such a q with
polynomial height in the charged data. Call this integral bank Q and let
M be the A_0-span of Q(z) for ORIGINAL integer lattice words z. Then
M is full rank and contained in A_0^h.

Sample original integer coordinates independently from {0,...,2D}. At
any deficient rank, a nonzero Gaussian linear combination of Q annihilates
the current row span. This is a nonzero polynomial of degree at most D,
so a new row increases rank with probability at least 1/2 by the elementary
polynomial zero bound. Permit k=max(1,ceil(log_2(h/delta))) trials at each
of h rank stages. Conditional failure is at most 2^(-k), hence total
failure at most delta. All h k trials count.

Accept only a verified nonsingular h-by-h Gaussian-integer evaluation
matrix E_0. A capped failure returns an explicit acquisition failure,
never a guessed normalization. Retrying instead gives a Las Vegas
expected-time supplier; the capped version is the stated interface.

Entry heights are polynomial in numerical D and written input heights.
At the sample grid acquire a bound U for every conjugate of a coordinate.
For each original coefficient use

    |W_h| <= product_(i,sigma)
             (|sigma(x_(a_i))|+|sigma(x_(b_i))|)^s_i.

This bounds the actual polynomial without applying a degree bound to
Laurent expressions near zero conjugates. Include q, chart heights and
all written scalar factors. Numerical D controls the resulting bit size.

Factor the nonzero integer Norm_(Q(i)/Q)(det E_0) by quantum integer
factorization with a separately assigned error budget. Verify the complete
factor product and primality of every factor. For split rational primes,
acquire both Gaussian factors by modular square-root/Gaussian-gcd arithmetic
and verify their norms and product. Inert primes and 2 are direct. Retain
only Gaussian primes dividing det E_0. Random finite-field subroutines have
capped error budgets and checked outputs as well.

For every retained Gaussian prime p set t_p=v_p(det E_0)+1. The adjugate
identity gives p^(t_p-1)A_p^h subset M_p. At every other prime E_0 is
invertible, so M_p=A_p^h. This is a complete finite list, without searching
all primes up to a numerical height bound.

## Odd primes: interpolate before applying the old norm algorithm

Every odd prime is unramified in E/Q(i). For each family W(T) in (1),
its full parameter degree is D_par=e*sum_i s_i. Its coefficient W_h is
a rational linear combination of the evaluations at integer parameters
0,...,D_par, by exact Vandermonde interpolation. Compute that row and
include the known divisor from (1). For a product of coefficients use
one parameter per nonconstant coefficient and the corresponding product
grid. The number of such parameters is at most J; index-zero factors
are already coordinate norm characters and need no interpolation grid.

Every grid column is a relative norm

    N_(E/Q(i))(product_i (x_(a_i)+t_i x_(b_i))^s_i),

with a local polynomial of degree sum_i s_i. Its expansion in R source
variables costs at most (D+1)^O(R), and the grid costs (D+1)^O(J).
Both are QP in the declared regime. Exact interpolation denominators
and coefficient heights have polynomial numerical-degree cost; no
polynomial-in-log(D_par) claim is made.

At a retained odd p, decompose E tensor Q(i)_p into its unramified field
blocks and acquire a local module basis in each block. The original
coordinate forms can be correlated in these bases. The
[unramified value-module theorem](TEICHMULLER_DIGIT_VALUE_MODULES.md)
allows arbitrary integral local polynomial forms, so no coordinate-unit
assumption is imposed here. Clear any local denominators, recording the
known norm scalings in the output map.

Apply that theorem to the JOINT grid bank in each block. CRT makes the
source components independent, and exact Hadamard products of their row
modules give the joint global-norm grid module. Only AFTER this composition
apply the rational interpolation/normalization matrix. If its local
denominator is p^b, compute the raw module to t_p+b, apply the integral
numerator matrix and divide by p^b. Include chart and column scalings in
the same precision accounting. This returns exactly M_p modulo p^t_p.
Doing interpolation separately on each norm block before multiplying
would in general compute a different coefficient and is not the procedure.

This step does not enlarge the dyadic coordinate restriction: the dyadic
bank is evaluated directly by the Laurent trace operation, while the
unramified operation handles the full interpolating bank at odd primes.
Finite-field factorization, Hensel lifting, field norms and exact module
normal forms have their ordinary polynomial degree/precision/bit costs.

## Global reconstruction and all subsequent divisions

At every retained p, lift the computed residue module and adjoin
p^t_p A_p^h. The latter was already contained in M_p by the determinant
bound, so this reconstructs the exact local module. Intersect the resulting
Gaussian congruence lattices with A_0^h by exact CRT and integer/Gaussian
normal forms. Outside the retained primes the module is full. The result
is exactly M: full integral lattices are determined by their localizations.

For completeness, the computed local domains really are the completions
of the original word domain. Original lattice words are dense in each
completed module. Polynomial evaluation is continuous, and a finite-rank
local value module is closed. Thus local evaluations generate precisely
the localization of the global value module; they introduce no new
unlicensed input words. Global nonfreeness is retained through the
original basis and acquired local module bases.

Undo q and the recorded dependency maps on the VALUE module, then take
its dual. Equivalently, for the independent unscaled bank with module
q^(-1)M, the coefficient lattice is

    {c in Q(i)^h : c dot (q^(-1)M) subset Z[i]}.

This is the complete Gaussian-integer-valued lattice in that rational
polynomial span. It includes every further divided linear mixture, with
no assumption that the mixture still looks like a norm product. An
independent column subset is used only with the complete dependency map;
discarding that map could lose the original image lattice.

## Complexity and the remaining global SVP requirement

The dyadic feature rank/stratum counts, odd interpolation grids and local
polynomial expansions are QP for polylogarithmic R,J and QP numerical D
and explicit bank size. The sampled determinant has QP times polynomial
original bit length. It has no more prime factors than that bit length;
the sum of their valuation-weighted logarithms is bounded by it. All raw
precision shifts, local transforms and global normal forms have polynomial
bit dependence with fixed exponents. The quantum factoring work is also
polynomial in its integer bit length. Charge log(1/delta) and the analogous
factorization/factor-field error budgets.

Hence this is an unconditional quantum-assisted QP(conductor) times
poly(original bits) ACQUISITION algorithm for the stated supplied bank,
with arbitrarily small capped failure probability. On success its full
normalization is exact. Failure returns no normalization; it is neither
a false SVP exclusion nor an accepted undersaturated module. A deterministic
QP replacement for the sampling/factorization steps is not asserted.

The theorem does not promise a useful low-index coordinate bank for every
metric, a positive geometric margin, or a bounded sequence of tensor
extensions until a minimum is recovered. The coordinate condition is
dyadic-local and checked, not a promise that arbitrary correlated norm
forms fit this dictionary. Uniform SVP certificate coverage and practical
quantum execution remain outside this result.

The root derived this composition. The peer independently full-read the
saved theorem and checked its local/global domains, degree charges,
prime supplier, map-after-CRT order and dual transport in the
[global audit](GLOBAL_LOW_INDEX_NORM_JET_SATURATION_AUDIT.md). The peer's
global-lift/Nakayama clarification is included above. No numerical
experiment or frozen artifact was changed to establish the theorem.
