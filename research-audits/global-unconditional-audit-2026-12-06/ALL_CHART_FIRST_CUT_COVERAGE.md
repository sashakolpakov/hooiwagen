# Finite coverage of every proper first denominator cut

The specified relative-denominator descent test cannot cover arbitrary inputs
merely by acquiring a better field chart. For every fixed field rank r, the
fraction of unitary Steinitz classes admitting any passing first cut to any
proper standard dyadic child is at most

    4 * 2^(n/2) * h_minus(n/2) / h_minus(n).

All field-linear charts, metrics and proper standard child degrees are included.
Ignoring the metric and generator-count gates only enlarges coverage. This is a
bound on the specified test, not a complexity lower bound for exact SVP.

It is a finite consequence of the source's newly appended
[chart-optimization argument](../dyadic-single-row/RELATIVE_DENOMINATOR_DESCENT.md#optimizing-the-choice-of-chart),
the [asymmetric class count](../../SLOPE_IDEAL_DESCENT.md#a-lower-bound-on-the-asymmetric-cofactor),
and the uniform estimate zeta_K(2)<4 in [the chain audit](RELATIVE_DESCENT_CHAIN_COVERAGE.md).

## Class-group calculation

Let j be complex conjugation, tau fix K_(n/2), and H_n=(1-j)Cl(K_n).
Dyadic cyclotomic class numbers and those of their real subfields are odd.
This uses Weber's proved parity theorem and class-number divisibility in nested
subfields, not the conjecture that all real class numbers equal one. Both
statements appear in [Yokoi's introduction, page 31](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/26F70340E002627B37E8274675B652DF/S0027763000024119a.pdf/div-class-title-on-the-class-number-of-a-relatively-cyclic-number-field-div.pdf).

For a quadratic extension in the tower, norm after extension is squaring.
Extension is injective because its kernel is killed by two and the lower class
group has odd order. Every involution-fixed class upstairs is extended: its
square is the extension of its norm, and squaring is invertible on the quotient
by extended classes. Applying this first to j gives

    |H_n| = h(K_n)/h(K_n^+) = h_minus(n).

Applying it to tau, then intersecting with the conjugation-minus part, gives

    ker(1-tau) on H_n = extension of H_(n/2),
    |(1-tau)H_n| = h_minus(n)/h_minus(n/2).

Injectivity and commutation with conjugation justify the intersection step.
On an odd-order group every conjugation-anti-invariant class is in the image
of 1-j, by taking its unique square root. No top-degree class-group computation
is assumed.

## One correction universe covers all charts and cuts

In any chart put V=R_n(L intersect K_m^r), A=Ann(L/V), and
D=det(V)det(L)^(-1). Local elementary divisors show that D is integral and
N(D)<=N(A)^r. Thus the denominator gate implies

    log_2 N(D) <= r log_2 N(A) <= delta*n/(4m) <= n/4.

The [general-rank audit](GENERAL_RANK_DESCENT_COVERAGE.md) checks this local
formula, quotient finiteness and rank preservation. The Steinitz class s(L)
satisfies [D]s(L)=ext(s(L intersect K_m^r)). Every proper standard child is
contained in K_(n/2), so tau fixes this extended class. In additive notation,

    (1-tau)s(L) = -(1-tau)[D].

Each D therefore selects at most one image value, covering at most a fraction
1/|(1-tau)H_n| of H_n. Chart changes contribute only principal determinant
ideals. All m and all charts use the same universe N(D)<=2^(n/4), so there is
no additional union factor. Rankin's bound gives fewer than 4*2^(n/2) such
integral ideals. This proves the stated fraction.

Its asymptotic form is exp(-(n/8)log n+O(n)), using the repository's relative
class-number estimate. The finite computation below does not use that asymptotic.

## Exact finite computation

The [separately frozen protocol](descent-class-count/ALL_CUTS_PROTOCOL.md) uses
exact generalized-Bernoulli resultants. The original run computed relative
class numbers through degree 4096 and certified full base class numbers through
degree 16 with PARI `bnfcertify`. It took 1.626 seconds in this workspace: a
single arithmetic-check timing, not an SVP benchmark.

| Degree n | Fraction admitting any proper first cut | Fraction admitting a chain ending at degree <=16 |
| ---: | ---: | ---: |
| 512 | <= 2^(-43) | Bound is trivial |
| 1024 | <= 2^(-216) | <= 2^(-187) |
| 2048 | <= 2^(-689) | <= 2^(-879) |
| 4096 | <= 2^(-1891) | <= 2^(-2772) |

The chain column uses 4 sum_(m=1,2,4,8,16) h_m 2^(n/m), divided by |H_n|.
It is distinct from the first-cut bound. The original conservative subgroup
estimate and its degree-4096 bound 2^(-723) remain in the original output.

An [independent implementation and proof audit](descent-class-count/INDEPENDENT_AUDIT.md)
recomputed every relative class number with separate cyclotomic-factor norms,
checked resultants over three finite fields at every degree, recertified the
base class numbers, and verified the ratios by rational doubling. The
[Socratic peer](ALL_CUTS_CLASS_IMAGE_PEER_AUDIT.md) separately checked the
class-image theorem and final integer inequalities. No quantum routine ran.

These count ordinary ideal classes, not probabilities for an unspecified input
sampler, and identify no particular failed class. Polynomial-bit integral
inputs realizing every unitary class exist. The padding in the general-rank
audit preserves their unary minima at every fixed rank. Thus the count concerns
inputs within the requested scope while excluding only this particular method.
