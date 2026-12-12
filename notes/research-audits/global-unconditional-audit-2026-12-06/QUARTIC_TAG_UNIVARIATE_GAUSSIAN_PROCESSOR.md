# A compact quartic-tag Gaussian processor and its degree-flag radius bound

Analytical source note, 2026-12-09. All four full final source-copy reviews through (9), Sections 1--4, by author/Socratic peer, root, proof auditor and results auditor: PASS. This combines the existing exact quartic inverse with a complete univariate coefficient module and a mean-profile Gaussian bound. It prices finite readout when its certificate passes and bounds this particular certificate's radius. No uniform short-tag selector is inferred; no mathematical execution was used.

## 1. Actual univariate coefficient module

Let K=Q(zeta), [K:Q]=n>=8 dyadic, O=Z[zeta], tau(zeta)=zeta^(-3), and Phi(x)=x^3 tau(x). Supply an actual fractional O-ideal I and positive metric q(x)=av_K(alpha x bar(x)), alpha in K^+ totally positive. Define

    J=I^3 tau(I), gamma=alpha^3 tau(alpha),
    g=GM_K(alpha) Norm(I)^(2/n).                         (1)

Norm(I)>0 is the absolute fractional ideal norm. No generator of I is assumed. The O-span of Phi(I) is exactly J, by simultaneous local valuation attainment and ideal CRT. More generally the O-span of Phi(x)^j over x in I is J^j: at each prime one word attains the smallest valuation of J, and its j-th power attains that of J^j.

For numerical k>=1 acquire

    M_k={P(Y) in K[Y],deg P<=k:P(Phi(x)) in O for all x in I}.
                                                               (2)

The integer simplex in an ordinary basis of I through total degree4k gives a finite complete set of vector evaluations (1,Phi(x),...,Phi(x)^k). Take their O-span and its bilinear O-dual. The ordinary integer Newton identity proves completeness; O-module normal forms retain all fractional ideal conditions. This is inherited polynomial-image acquisition, with (n+k+2)^O(k) beta^O(1) cost and fixed exponent on original height beta. M_k is projective of native O-rank k+1, unlike the whole Gaussian coordinate bank of rank binom(n/2+k,k).

## 2. A mean-only Gaussian evaluation bound

At every embedding use the orthogonal monomial metric

    ||Y^j||_sigma^2=(4j)! rho^(4j)/sigma(gamma)^j,
    rho>0 rational, 0<=j<=k.                            (3)

Its Gram is an exact positive Hermitian metric over K, with polynomial bit height in original inputs, k and rho. For h=alpha x bar(x), the squared evaluation kernel satisfies

    E_sigma(Phi(x))=sum_(j=0)^k sigma(h^3 tau(h))^j/((4j)!rho^(4j))
       <=exp(sigma(h^3 tau(h))^(1/4)/rho).

Weighted arithmetic-geometric mean gives av_K(h^(3/4)tau(h)^(1/4))<=av_K(h)=q(x). Consequently

    GM_sigma E_sigma(Phi(x))<=exp(q(x)/rho).             (4)

There is no house bound or fourth profile moment in(4). Let lambda_1(M_k,rho) be the first normalized SQUARED Hermitian slope, in the same convention as the published Gaussian evaluation lemma. If

    lambda_1(M_k,rho) exp(B/rho)<1,                     (5)

every vector in the first canonical-filtration term vanishes on the entire actual B-ball. This is the existing semistability/evaluation argument applied to(3)--(4). Obtain the first term with the uniform-rank filtration algorithm; native rank k+1 costs exp(O((k+2)^4 log^2(2n)+(k+2)^8)) beta^O(1). Its correct-or-failure quantum contract and all unsuccessful repetitions remain those of that theorem. Use a certified logarithmic strict slack rather than an exact transcendental equality comparison.

Any nonzero output polynomial has at most k roots in K, acquired by number-field polynomial factorization. For every root use the existing exact fractional-tag inversion of [ROTATION_INVARIANT_QUARTIC_TAG.md](../../ROTATION_INVARIANT_QUARTIC_TAG.md), then check the ORIGINAL ideal, metric and cap. This lists the full original B-ball, with zero handled separately, and at most2nk nonzero candidates. A constant nonzero polynomial cannot pass(5) at positive B. All false roots, failed tag inversions and original checks have polynomial written-bit cost; output and factorization work are charged. A passing certificate has a complete readout, not merely an unspecified zero locus.

## 3. The leading-coefficient arithmetic bound

If P in M_k has actual degree r and leading coefficient c_r, then for each x in I the polynomial t maps to P(t^4 Phi(x)) is O-valued on all t in Z and has degree4r. Its top finite difference gives

    (4r)! c_r Phi(x)^r in O for every x in I,
    c_r in ((4r)!)^(-1) J^(-r).                         (6)

The second claim follows from the exact value ideal of Phi(x)^r. This uses the ACTUAL top degree r. It does not claim that lower coefficients of a degree-k integer-valued polynomial have denominators depending only on their own degree.

Intersect any projective O-submodule N of M_k with the degree flag K[Y]_(<=r). Every nonzero successive quotient has native rank one. Its leading-coordinate map is injective and, by orthogonality in(3), contractive into the monomial line. The image ideal satisfies(6), so its quotient squared slope is at least

    a_r=(rho/g)^(4r)/(4r)!, r>=1; a_0=1.                (7)

Indeed the line metric contributes (4r)!rho^(4r)/GM(gamma)^r; the largest permitted leading ideal contributes ((4r)!)^(-2) Norm(J)^(-2r/n). Use GM(gamma)=GM(alpha)^4 and Norm(J)=Norm(I)^4. A smaller image ideal or a larger quotient norm only increases this scale. Orthogonal quotient covolumes multiply along the saturated degree flag, without a global free basis. Thus every N has squared slope at least min_r a_r, and

    lambda_1(M_k,rho)>=min(1,min_(1<=r<=k)a_r).           (8)

This flag argument is necessary: the full mixed-degree M_k need not lie in the naive direct sum of the leading-coefficient ideals.

## 4. Exact radius scope

If(5) passes, (8) forces some r>=1 with B<rho[log((4r)!)-4r log(rho/g)]. Maximizing this expression over rho>0 gives

    B/g < max_(1<=r<=k) (4r/exp(1))*((4r)!)^(1/(4r))
          <=16k^2/exp(1)<16k^2.                         (9)

The maximum occurs at rho/g=((4r)!)^(1/(4r))/exp(1); the final inequality uses ((4r)!)^(1/(4r))<=4r. This applies to COMPLETE mixed-degree value saturation, every projective coefficient submodule and every rho, for arbitrary I and alpha. It bounds the declared origin-centered monomial metric and the mean-only estimate(4). It does not bound all metrics, translated or arithmetic-restricted evaluations, sparse banks with other features, or tag selection outside polynomial annihilation.

In particular polylogarithmic k gives at most a polylogarithmic ratio B/g, although the declared processor and complete readout remain quasipolynomial. The known [unitary ideal family](../../IDEAL_CLASS_MINIMUM.md) with minimum proportional to n shows why that certified radius alone cannot cover every original minimum. This is a scope comparison with an existing analytic family, not a new general impossibility claim. Root-invariant tagging removes root-phase multiplicity from the degree count, but does not supply a uniformly adequate coefficient slope.

Dependencies: published [ROTATION_INVARIANT_QUARTIC_TAG.md](../../ROTATION_INVARIANT_QUARTIC_TAG.md), [INTEGER_VALUED_POLYNOMIAL_IMAGE_ACQUISITION.md](INTEGER_VALUED_POLYNOMIAL_IMAGE_ACQUISITION.md), [SHARED_ODD_WITT_INTERPOLATION.md](SHARED_ODD_WITT_INTERPOLATION.md) for the uniform filtration/evaluation contract, and [FACTORIZATION_ODD_MOMENT_READOUT.md](FACTORIZATION_ODD_MOMENT_READOUT.md) for the written-bit factorization interface. The leading-degree proof(6)--(9) is given here. All four full final source-copy reviews: PASS.
