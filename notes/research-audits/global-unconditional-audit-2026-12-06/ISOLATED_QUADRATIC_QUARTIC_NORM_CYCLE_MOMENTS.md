# Exact quartic norm moments with a rank-one isolated quadratic

Analytical proof audit, 2026-12-09. All four full private and final source-copy reviews by root, proof auditor, Socratic peer and results auditor: PASS. Mathematics and citations are frozen; the final update records review status only.

The outer ball can be either the original invariant energy ball or the homogeneous isolated quadratic ball. These are distinct calculations below. This is an explicit contraction for a quartic cycle graph, not an assumption that arbitrary coupled relative norms have cheap moments. No successful certificate, support, strict margin, or minimum coverage is claimed.

## 1. Input and exact Gaussian coordinates

Let K be dyadic cyclotomic of degree n>=4, m=n/2, H=Gal(K/Q(i)), and tau=sigma_(-3) in H. On an actual fractional O_K-ideal I retain the original invariant metric

    q(x)=av(alpha*x*bar(x))=(1/m) sum_(sigma in H) sigma(alpha)|z_sigma|^2,
    W(x)=x^3 tau(x),   z_sigma=sigma(x).                         (1)

Here alpha is totally positive. Let ell be a written rational linear reading in ordinary source coordinates, epsilon>0 rational, and Q=q+epsilon ell^2. Exact trace-dual linear algebra writes

    ell(x)=sum_sigma(c_sigma z_sigma+bar(c_sigma)bar(z_sigma)).

Its convention is absorbed into c in K. No principal generator of I is assumed. Let F(S,V) in K[S,V] be written, of total degree <=D; constants and unequal degrees are allowed. Put P_F(x)=Norm_(K/Q(i))F(Q(x),W(x)). Its physical real degree is <=L=4mD. Assume separately, when claiming arithmetic vanishing, that F(Q,W) is O_K-valued on the original source. Then P_F is Z[i]-valued there. The published ONE-quadratic arithmetic module supplies this premise when its full written downward bank and coefficient lattice are acquired; their size is not omitted here.

Use the normalized Gaussian with density proportional to exp(-q). Its independent complex coordinates have kappa_sigma=m/sigma(alpha), with E z^u bar(z)^v=1_(u=v) u! kappa_sigma^u. All computations below are exact over K and rational formal variables. Numerical degree d and D, all field coefficients, the cap, and original input height beta are charged.

## 2. The common cycle transfer

For a positive integer d write F_sigma(S,Y)^d=sum_(b<=dD) A_(sigma,b)(S)Y^b. Each tag W_sigma=z_sigma^3 z_(sigma tau) is an edge of the permutation sigma -> sigma tau. The factors of P_F^d and its conjugate therefore lie on disjoint directed cycles. An edge state is a pair (b,c), each between 0 and dD, specifying the holomorphic and conjugate tag exponents.

For any supplied local moment polynomial J_(u,v;sigma), define a transfer matrix with incoming state (b0,c0), outgoing state (b,c), by

    T_sigma[(b0,c0),(b,c)]
      =V^(b+c) A_(sigma,b)(S) bar(A_(sigma,c)(S))
        J_(3b+b0,3c+c0;sigma).                         (2)

Conjugation fixes the real formal variable S. A matrix product in cycle order followed by its trace closes that cycle. Multiply over all cycles. The result Z is the exact Gaussian integral generating polynomial of the formal squared norm: S records powers of Q and V the total number of W/conjugate-W factors. The incoming exponent is contributed by the predecessor tag, explaining the indices in (2). Cycles of length one use the same trace rule.

The matrices have size (dD+1)^2. The counter degrees below are O(mdD). Naive matrix products and polynomial convolution therefore use a fixed polynomial in n,D,d operations over K. No exponential dependence on cycle length or ambient dimension is hidden. This relies on unary embedding blocks and the single automorphism edge, not a generic permanent algorithm.

## 3. Original q-ball: radial and linear-reading counters

For this mode introduce t and use the local source moment, truncated at T0=4mdD,

    J_(u,v;sigma)(t)
      =sum_(h<=T0) t^h sum_(r+s=h)
        c_sigma^r bar(c_sigma)^s/(r!s!)
        *1_(u+r=v+s)*(u+r)! kappa_sigma^(u+r).          (3)

It is E[z_sigma^u bar(z_sigma)^v exp(t ell_sigma)] through the required degree. Let Z_(A,B,j)=[S^A V^B t^j]Z from (2). This is 1/j! times the Gaussian mean after multiplication by ell^j. Before inserting ell, the corresponding tag term is homogeneous of physical degree 4B.

For a rational original energy cap C>0, the exact normalized ball moment is

    E_(q<=C)|P_F|^(2d)
      =sum_(A,B) sum_(r=0)^A binom(A,r) epsilon^r (2r)! Z_(A,B,2r)
        *(m+2B+r)_(A-r)
        *C^(A+2B) Gamma(m+1)/Gamma(m+A+2B+1).          (4)

Here B is a power counter; C is the cap, and (a)_s is a rising factorial. Indeed Q^A=sum_r binom(A,r)q^(A-r)epsilon^r ell^(2r). The remaining polynomial has homogeneous degree 4B+2r. Under exp(-q), q has Gamma(m) distribution, so multiplication by q^(A-r) supplies (m+2B+r)_(A-r). The total homogeneous degree is 2(A+2B). Uniform q-ball averaging changes a Gaussian homogeneous moment of degree 2s by C^s Gamma(m+1)/Gamma(m+s+1), proving (4). The A=B=r=0 term is included.

Affine and constant terms in the feature can also be handled in this mode. For ell=ell0+ell_lin and Q=q+epsilon ell^2+c0, construct (3) with ell_lin. Replace each summand for A,B by the sum over a0+a1+a2=A and 0<=h<=a2 of

    A!/(a0!a1!a2!) c0^a0 epsilon^a2
    *binom(2a2,2h) ell0^(2a2-2h) (2h)! Z_(A,B,2h)
    *(m+2B+h)_(a1)
    *C^(a1+2B+h) Gamma(m+1)/Gamma(m+a1+2B+h+1).        (5)

The odd ell_lin terms vanish by Gaussian symmetry. This explicitly retains their actual homogeneous degree instead of treating an affine expression as homogeneous. The basic isolation uses ell0=c0=0. In this section Q is a feature; only the outer q is used as the radial metric.

## 4. Actual homogeneous Q-ball: one covariance correction

This mode uses Q=q+epsilon ell^2 with ell linear, without affine shifts. Write G for the ordinary rational Gram of q and l for the coefficient column of ell. Put

    Sigma=(1/2)G^-1,  v=Sigma*l,  T=l^T G^-1 l,
    eta=epsilon/(1+epsilon T).

The covariance of the Gaussian exp(-Q) is, exactly,

    Sigma_Q=Sigma-2eta vv^T.                          (6)

This is Sherman--Morrison; all its data have polynomial bit height. For every polynomial R in the ordinary source, the Gaussian exponential generating function consequently gives

    E_Q R(x)=sum_(r>=0) (-eta)^r (2r)!/r!
                       *[u^(2r)] E_q R(x+u v).       (7)

The sum stops at half the physical degree. Formula (7) is a finite signed Wick identity; no probabilistic meaning is assigned to a negative auxiliary variance and no approximate cancellation is used.

Translation preserves the cycle graph. At each vertex replace the local moment in (2) by

    J_(a,b;sigma)(u)=E_q[(z_sigma+u v_sigma)^a
                             (bar(z_sigma)+u bar(v_sigma))^b],

and expand by the binomial theorem and the independent complex Gaussian moment. Thus J is an explicitly acquired polynomial in u. If Z_(A,B,j) now denotes the coefficient [S^A V^B u^j] of this second transfer, set ZQ_(A,B)=sum_r (-eta)^r(2r)!/r! Z_(A,B,2r). It is the exp(-Q) Gaussian mean of the homogeneous degree-4B tag term. Since Q itself is now radial, for cap C>0 the desired moment is

    E_(Q<=C)|P_F|^(2d)
      =sum_(A,B) ZQ_(A,B) (m+2B)_A
         *C^(A+2B) Gamma(m+1)/Gamma(m+A+2B+1).         (8)

The degree of u is at most 4B=O(mdD), so this has the same fixed-polynomial acquisition cost. In particular, the operation does not loop 1/epsilon times. Section 3 and Section 4 certify different balls and must not be interchanged when invoking coverage or readout.

## 5. Exact field output and original-height cost

No independent algebraic field is constructed for an embedding: the embeddings and all transfer entries are handled in the supplied exact K representation. For a fixed squared norm, H-invariance makes the output belong to Q(i), and conjugation makes it rational. Cross moments between different Gaussian-valued norm columns may lie in Q(i); pairing conjugate cross terms gives rational realified Grams and objectives. Equivalently, all these are integrals of rational-coordinate polynomials with Gaussian-rational coefficients on a rational ellipsoid. The normalizing volume of the ellipsoid cancels from these probability moments, so no square-root determinant is an extra coefficient field.

The input reading ell and v in Section 4 are acquired in ordinary coordinates and then mapped to K exactly. All field inverses, input denominators, factorials, caps, and powers of epsilon or eta are charged. Counter and local-moment degrees are O(ndD). A common rational denominator from the original data, raised to a polynomial in n,d,D, together with factorials of polynomial numerical size, bounds every intermediate and output height by a polynomial in n,d,D,beta. The product contains only polynomially many original-height factors. This gives a fixed exponent on ORIGINAL beta, not a recursion that repeatedly raises beta to a growing exponent. Large inverse-isolation gaps enter bit lengths only in this moment calculation.

## 6. All-point certificates, mixtures, and their different contracts

For a real n-dimensional ellipsoid ball, uniform probability is the projection of uniform probability on S^(n+1) in R^(n+2), after whitening. The sphere polynomial reproducing kernel for degree <=T has constant diagonal

    M_T=binom(n+2+T,T)-binom(n+T,T-2)
       =binom(n+1+T,n+1)+binom(n+T,n+1).               (9)

A binomial coefficient with negative lower index is zero, including the cases T=0,1.

Thus for either ball mode and any complex polynomial P of degree <=L,

    max_ball |P|^(2d) <= M_(dL) E_ball |P|^(2d).       (10)

This is the explicit sphere-lift bound proved in GLOBAL_BALL_NONHOLOMORPHIC_POWER_ACQUISITION. It is not the smaller dimension of the polynomial space on the ball; boundary evaluations are included. The mean Gram has exactly the physical identity kernel because the ball has interior.

For one written nonzero F the exact rational test M_(dL) E_ball|P_F|^(2d)<1 forces P_F=0 at every original word in that ball, hence F(Q,W)=0 there. The resulting equation has degree D, not proof degree dL. The zero F is excluded before invoking any supplied-equation reader. If a supplied sharp bound max_ball|P_F|^2<=1-delta has 0<delta<1, the inherited reproducing estimate makes this test pass at d=O((1+n/delta)log(2+L+n/delta)). Numerical inverse margin is charged; an unspecified tiny gap is not a quasipolynomial guarantee.

For u written integral norm columns P_j=Norm F_j(Q,W), let P_c=sum_j c_j P_j with Gaussian-integer coefficients c_j. Expand P_c^d and its conjugate by multiplicities. At each embedding the local factors become products of the corresponding F_j powers; total local degree is <=dD, and the graph remains the same cycle graph. The number of multiplicity pairs is (d+1)^O(u). Therefore the full rational realified coefficient polynomial M_(dL)E_ball|P_c|^(2d) is acquired at cost

    (d+1)^O(u) poly(n,D,d,beta).                       (11)

Use L=4mD with D the largest column degree. This objective is even and convex in the 2u real coefficient variables. Acquire its exact mean Gram G at d=1 and quotient the physical identity lattice by integer normal forms before using coercivity. Jensen gives M_(dL)E|P_c|^(2d)>=M_(dL)(c^T Gc)^d. The positive rational Gram gives a polynomial-bit containing integer box for every passing vector. The exact small-dimensional convex integer procedure in [POWERED_CONVEX_COEFFICIENT_ACQUISITION](POWERED_CONVEX_COEFFICIENT_ACQUISITION.md) then searches this declared lattice, with all unsuccessful sign branches, denominator clearing, and resulting coefficient heights charged. For polylogarithmic u,log D,log d this is quasipolynomial in n and polynomial in original heights.

This does not make the coefficients of F_c inside Norm(F_c) a convex search problem. Nor does a generic scalar mixture of different norms automatically retain the readout of a single F. Fixed-F verification, Gaussian-integer norm-mixture acquisition, and native K-coefficient acquisition are distinct operations. A support portfolio and the reader for a resulting scalar equation must each be supplied and priced. For a single nonzero F, the isolated-Q rational-content decoder and the existing primitive-resultant reader may be composed only with the ball and cap on which F was certified.

## 7. Antecedents and scope

[GLOBAL_BALL_NONHOLOMORPHIC_POWER_ACQUISITION](GLOBAL_BALL_NONHOLOMORPHIC_POWER_ACQUISITION.md) supplies the all-point reproducing factor and the powered convex template. [POWERED_CONVEX_COEFFICIENT_ACQUISITION](POWERED_CONVEX_COEFFICIENT_ACQUISITION.md) supplies the exact integer optimization and original-height contract. [TRACE_NORM_BALL_POWER_ACQUISITION](TRACE_NORM_BALL_POWER_ACQUISITION.md) supplies the radial moment principle; its independent local norm factors are not silently substituted for the cycle contraction proved here. [QUADRATIC_AND_READING_VALUE_MODULES](QUADRATIC_AND_READING_VALUE_MODULES.md) supplies actual ONE-quadratic arithmetic, with its own written-bank cost. The [isolated-quadratic value decoder](ISOLATED_QUADRATIC_VALUE_READOUT.md) has a separate supplied-value/readout contract.

The graph proof uses unary invariant embedding blocks, one quartic automorphism edge, and a quadratic feature differing from the original metric by one squared rational linear reading. Section 3 allows affine/constants in that feature; Section 4 is explicitly the homogeneous rank-one update. Arbitrary dense non-invariant outer covariance, arbitrary many Galois edges, and higher original module rank are not covered. Joint integer-valued coefficients are permitted; they are not replaced by a separately integral Cartesian-product bank.

This prices genuine same-variable norm powers on the declared balls and mixtures in a small ordinary coefficient dimension. It does not supply a successful F, a useful generic scalar mixture, an inverse-quasipolynomial margin, a minimum-bearing support, or an unconditional global shortest-word algorithm.

All four full private and final source-copy analytical reviews: PASS. Mathematics and citations are frozen. No implementation, benchmark or unconditional global SVP algorithm is asserted.
