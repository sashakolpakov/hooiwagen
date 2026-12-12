# Acquired profile readout controlled by value-prime support

The complete integral-value bank can be acquired at any actual
discriminant. Its support parameter counts base primes above the odd
rational prime divisors of the norm. Polylogarithmic profile and support
parameter give complete quasipolynomial readout. Unit norms give
polynomial readout at fixed profile, even at full real-field degree.

Author, root, proof auditor and as-of auditor completed full saved-text
reviews of this repository copy with PASS. No mathematical program,
experiment, import, producer, verifier, build or replay was executed.

Use the actual O,I,beta,E/K and original integral Hermitian lattice of
[conductor-free allocation readout](CONDUCTOR_FREE_VALUE_ALLOCATION_READOUT.md).
Thus K=Q(zeta_(2n)), n>=4
dyadic, R=O_K, E/K is a compatible quadratic CM algebra, S is maximal,
and beta I I^dagger=Different(O/R)^(-1). Supply integer k>=2.

The goal here is the complete INTEGRAL-VALUE slice:

    z in ORIGINAL I, H(z,z)=k,
    gamma=beta z z^dagger is integral in S.         (1)

Regular words have strictly positive dagger-fixed gamma. Split endpoint
words are added by the existing original unary profile-k tests at
2^{O(k)} fixed-polynomial input cost. Acceptance retains the actual
order and module. A profile-k word is not claimed shortest without
an independent lower bound.

## 1. Acquire all integral values at any actual discriminant

Put B=k^2/4. For a regular integral gamma in (1),

    u=Norm_(E/K)(gamma) in R intersect K^+,
    0<tau(u)<=B at every embedding,
    gamma^2-k gamma+u=0.                            (2)

In the integral real basis u=c+sum a_j(zeta^j+zeta^(-j)), with
1<=j<n/2, the coefficients are integers and

    0<=c<=floor(B),
    c^2+2 sum a_j^2=av(u^2)<=B c,
    sum a_j^2<=c(B-c)/2<=k^4/128.                  (3)

Enumerating (3) and checking conjugates acquires the complete norm
bank in (n(1+k))^{O(1+k^4)} proposals of bounded numerical height.
At k=6, nonconstant u has 0<u<9 at every embedding: equality at a
rational endpoint would force u constant. Thus av(u^2)<9c, improving
the integer coefficient cap to sum a_j^2<=9. Including the constant
candidates gives O(n^9) proposals. Zero is discarded in the regular
slice; split endpoints have their separate tests.

For each retained u solve X^2-kX+u over the ACTUAL E. A field has at
most two roots; a split algebra at most four raw component pairs,
reduced to at most two by actual trace and norm. Check dagger reality,
positivity, trace, norm and actual codifferent membership. Every
retained gamma is maximal-order integral by its monic equation, and
every value in (1) occurs. This uses NO small-discriminant gate: that
earlier [tiny-discriminant gate](QUADRATIC_NORM_TENSOR_PROFILE_EXCLUSION.md)
was needed to FORCE integrality for all codifferent
values, not to enumerate values already integral.

## 2. An input-derived support parameter

For retained u put M=Norm_(K/Q)(u), so 1<=M<=B^n. Factor M using the
charged bounded-error quantum factorization. For odd rational p|M
let g_p(K) count K-primes above p, and define

    G(u)=sum_(odd rational p|M) g_p(K).             (4)

This is acquired from the rational prime factors and their orders
modulo2n; no allocation or partial-completion oracle is supplied.
Every base-prime valuation of u is at most log_2 M<=n log_2 B.
The conductor-free difference rules therefore give the complete
quotient-baseline bound

    (1+n log_2 B)^{G(u)+1}.                        (5)

The additional factor covers the unique dyadic prime. Other conductor
shifts and all ramified ranges are read jointly. Complete original
words are filtered for selected DIFFERENCES, ranges, value and actual
membership. The complete unary profile-k shell costs 2^{O(k)} times
fixed polynomial work. Hence the entire acquired slice with G(u)<=G_0
has complete cost

    (n(1+k))^{O(1+k^4)}
      (1+n log_2 B)^{G_0+1} 2^{O(k)}
      poly(n, original written bits, log(2+k)).    (6)

The original written-bit exponent is FIXED. Every failed value,
quotient baseline, generator/square test, phase and membership check
is charged. Value-prime exponents depend on n log B, not numerical
conductor size; conductor data enters fixed polynomial arithmetic.

## 3. Unit and smooth norms, including full-degree values

If u is a unit, M=1 and all value-prime valuations vanish. There is
at most ONE quotient baseline; ramified parities and extended base
ideals are still processed jointly. Thus for fixed k, and in particular
at six, the ENTIRE acquired unit-norm slice has polynomial original-word
decision and search, including nonprincipal I and arbitrary conductor.

Unit norms need not belong to a small coefficient field. Put
t_j=zeta^j+zeta^(-j). The element

    u=(1-t_1)^2=3+t_2-2t_1                        (7)

is integral with every conjugate strictly between zero and nine.
Indeed 1-t_1=-zeta^(-1)Phi_6(zeta), and
Phi_6(zeta)=(1+zeta^3)/(1+zeta). Numerator and denominator both have
absolute norm two because 3 is odd. The polynomial value is integral,
so it is a unit. The real dyadic field is cyclic of degree n/2 and
has a unique maximal proper subfield. Its fixing involution sends
zeta to -zeta, fixes t_2 and negates t_1. It does not fix (7), hence
Q(u)=K^+. This is a full-degree NORM candidate; actual roots and
original representation still require the algorithm's exact filters.

A second full-degree control is

    u=4-2t_1=2(1-zeta)(1-zeta^(-1)),
    Norm_K(u)=2^{n+2}.                             (8)

Its conjugates lie strictly between zero and eight, and G(u)=0.
Therefore it has only O(n) quotient baselines at profile six, despite
its exponential absolute norm. It is exactly the norm paired with
d=5+2t_1 in [dyadic sparse-norm rigidity](DYADIC_SPARSE_NORM_RIGIDITY.md).
That field's exclusion under
the tiny-D gate does not prevent a polynomial fixed-value realization
test at large D. Again no representation on every input is asserted.

More generally require all odd rational prime divisors of M to satisfy
p<=P. The elementary bound g_p(K)<=p+1 gives

    G(u)<=sum_(odd p<=P)(p+1)=O(P^2).              (9)

No enumeration up to P is needed: factor each acquired M and compare
its prime factors with P. For P and k bounded by fixed powers of
log(2n), (6) is QP with a fixed original-bit exponent. This is a
complete acquired smooth-norm slice without a low-coefficient-field
or small-discriminant premise. Large primes can also pass the G_0
test when their residue degrees make g_p(K) small; smoothness is only
one sufficient support condition.

## 4. Complete integral-value fallback and limits

Apply the general supplied-integral-value bound
exp(O(n log k/log(2n)+k)) to EVERY gamma acquired in section1. The
ENTIRE slice (1), including all failed choices, then has cost

    (n(1+k))^{O(1+k^4)}
       exp(O(n log k/log(2n)+k))
       poly(n, original written bits, log(2+k)).   (10)

For fixed k this is exp(O(n/log n)) times a fixed polynomial at ANY
actual discriminant and conductor. The stronger QP claims concern
the unit/smooth/bounded-G slices, not (10). Nonintegral gamma may
represent other original profile-k words and remain outside (1).
Under the established tiny-D integrality gate all profile-six values
fall into (1), but their norm support need not satisfy a QP bound.
Neither numerical-minimum compression nor the unrestricted projected-
image optimizer is obtained here.

Prior credit: the coefficient bank is the positive real-value menu;
local differences, complete line shells and fixed-bit costs are the
conductor-free processor and its class/squareclass antecedents. The
addition is complete ANY-D integral-value acquisition, the explicit
value-prime support parameter, and its unit/smooth consequences.

The [small-coefficient-field branch](LOW_SUBFIELD_NORM_PROFILE_READOUT.md)
uses another complete value restriction. Example(7) shows why the
present support condition is not confined to that branch. Neither
condition is proved to capture every original minimum or profile word.

All four reviewers completed full saved-text reviews of this repository
copy with PASS. No mathematical execution was used.
