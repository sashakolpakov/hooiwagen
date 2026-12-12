# Independent audit of ramified Boolean norm modules

The raw-bank and individually primitive-normalized product theorems in
[RAMIFIED_BOOLEAN_NORM_VALUE_MODULES](RAMIFIED_BOOLEAN_NORM_VALUE_MODULES.md)
check. They acquire complete joint value modules at the stated numerical
output precision. They do not yet acquire full ramified saturation of
arbitrary divided mixtures, or supply universal SVP certificate coverage.
This review performs no numerical experiment or frozen-file change.

## Trace powers and Boolean support

For B=Z_2[zeta_(4e)] over A=Z_2[i], the basis 1,zeta,...,zeta^(e-1)
has trace e on its constant element and zero on the others. Thus
Tr(B)=eA. The inclusion pi^j B subset rho^floor(j/e) B immediately
gives the displayed trace-valuation bound, without relying on an
analytic logarithm or on the cited trace-ideal formula.

The auxiliary variable U is essential. Norm(1+U pi z) has degree at
most e in U, even when z is a polynomial in many Boolean variables.
The formal characteristic-zero trace exponential computes its first e
coefficients exactly; only after that computation is U set equal to
one. No convergence, omission of torsion units, or infinite substitution
at U=1 is being assumed.

For a multinomial term in z^j using ell distinct monomials, Kummer's
valuation is sum s_2(nu)-s_2(j), at least ell-s_2(j). After multiplication
of trace factors, the distinct monomials counted separately inside each
factor cover the final Boolean support S. They therefore number at least
ceil(|S|/k). Repeated factors or overlapping supports do not invalidate
that lower bound. Division by j and by the exponential multiplicity
factorials gives exactly the valuation expression in the source.

Writing w for the number of trace factors, the two relevant estimates are

    sum m_j log_2(e/j) >= w log_2(w),
    sum v_2(m_j!) <= w-1.

The first follows from sum j m_j<=e and weighted AM--GM; the second
uses sum s_2(m_j)>=1. For positive integer w,
2(w log_2(w)-2w+1)>=-2. Consequently every term contributing to support
S has valuation at least 2 ceil(|S|/k)-2. Sums can only increase that
valuation. The separate unit-norm congruence modulo rho ensures
valuation at least one for each nonconstant Boolean coefficient. Hence
the stated support cutoff k ceil(T/2) is valid. At T=1 the actual
nonconstant degree is zero; the raw displayed cutoff is simply loose.

## Complete raw-bank values

The common partition x=x_0+pi^T y preserves a column valuation whenever
it is below T. A column whose value is zero modulo pi^T remains zero
there, and its norm is zero modulo rho^T. Otherwise division by pi^v
gives an integral polynomial congruent to one modulo pi, because the
residue field is F_2. Its coefficients really have the required form
1+pi G; this is not merely a pointwise assertion about a unit.

The relative norm has physical degree at most ek. The logarithmic-grid
lemma therefore applies to 2e*ceil(log_2(ek+1)) Boolean pi-digits per
coordinate, even though that grid is too large to enumerate. On this
grid the Boolean support cutoff applies. Evaluations on subsets of size
at most the cutoff generate all coefficient rows by Boolean finite
differences, and those coefficient rows generate every value. This
proves exact module equality, including higher valuation information.
Taking the sum over the shared cells proves the joint bank statement;
it does not replace correlations by independent coordinate value ideals.

The cost is the stated

    2^(RT) (2+eR log(ek+1))^O(kT)

times polynomial evaluation and module-arithmetic costs. Numerical T
remains in the exponent. The input coefficient heights occur only in
the charged arithmetic, not in the number of cells or supports.

## Weighted near-minimum cells

The near-minimum argument also checks. At a valuation-recursion node,
the active affine forms have primitive derivatives; their Haar mean
weighted valuation is the sum W of their weights. This valuation
function is not constant, so its integer minimum is strictly below W.
An all-active-zero child therefore has Bellman regret at least one.

Along a fixed word, these regrets telescope to V(x)-delta. A word with
excess below T can take at most T-1 all-active-zero steps. Every other
step retaining a chosen factor removes at least one of the other active
factors. This proves the safe bound v_pi(f_l(x))<t+T. It holds for every
near-minimizer, not merely for one selected minimizing branch.

Thus the common physical partition modulo pi^(t+T) suffices for all
columns with at most t distinct active factors each. It is unnecessary
to enumerate the union of the banks' factor choices. If a factor still
vanishes to this depth, the entire cell has normalized output zero
modulo rho^T. Otherwise all factor valuations are fixed, so the weighted
excess test is exact. Affine normalization must use the ideal generated
by the derivative image and the constant: either the derivative becomes
primitive, or the normalized factor is a unit everywhere. The latter
factors belong in the unit calculation, not the active valuation tree.

## Unit products and normalization costs

After dividing each unit norm by its Boolean constant, all nonconstant
coefficients have valuation at least max(1,2|S|-2). In an integral
binomial expansion of arbitrary positive powers, a surviving term uses
at most T-1 nonconstant factors. Its support S has valuation at least
2|S|-2w. Therefore |S|<=floor(3(T-1)/2), independently of the numerical
multiplicities and the number of unit factors. Overlap and Boolean
idempotence only reduce support. All binomial coefficients are integral,
so no denominator was omitted in this estimate.

Primitive normalization is substantive here. For a retained cell, the
large known valuation of the product is removed symbolically, leaving
rho^r times a unit, with r<T. Exact norm/pi identities and factored
powers allow modular evaluation without computing an enormous raw value
and then dividing it at precision T+delta. The fixed unit of a supplied
Gaussian divisor must still be acquired or calibrated as described;
an unspecified ideal generator is not a free oracle. If expanded powers
or divisors are requested, their full written output cost remains due.

The displayed cost (12) is accurate. One precision for subsequent
summaries is that its support count contains

    (2+eR log(eK+1))^O(T).

Thus arbitrary binary multiplicities retain a (log K)^O(T) contribution;
the theorem does not give a fixed-exponent polynomial in log K for
unrestricted T. With K at most quasipolynomial in the conductor and
t,R,T polylogarithmic, the structural cost is quasipolynomial, with
polynomial dependence on the separate original coefficient heights.

## Remaining boundary

Known arbitrary rational mixtures are not automatically primitive
product rays. A new denominator rho^b can require output precision T+b
in these algorithms, and their structural cost then grows exponentially
in b. Individual ray normalization does not bound joint Smith exponents.
The source correctly leaves complete ramified saturation in that regime
and useful-bank capture unresolved. The theorem is a complete
fixed-precision acquisition operation within its declared parameters.
