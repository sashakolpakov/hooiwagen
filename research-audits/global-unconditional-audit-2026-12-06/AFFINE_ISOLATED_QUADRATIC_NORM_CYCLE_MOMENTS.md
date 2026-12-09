# Exact cycle moments on an affine isolated-quadratic ball

Analytical proof audit, 2026-12-09. All four full private and final source-copy reviews by root, proof auditor, Socratic peer and results auditor: PASS. Mathematics and citations are frozen; the final update records review status only.

## 1. Input, completion of the square, and the degenerate caps

Let K be dyadic cyclotomic of degree n>=4, m=n/2, H=Gal(K/Q(i)), and tau=sigma_(-3). Retain an original fractional ideal I and its positive invariant quadratic q(x)=av(alpha x bar(x)), with ordinary rational Gram G. At sigma in H, write z_sigma=sigma(x), so q=(1/m)sum_sigma sigma(alpha)|z_sigma|^2. Put W(x)=x^3 tau(x). Let l be a written rational column defining the linear reading ell(x)=l^T x, let c be rational, and let epsilon>0 be rational. The feature and actual outer ball in THIS note are

    Q(x)=q(x)+epsilon(c+ell(x))^2,       Q(x)<=C.        (1)

All original coordinates, nonfree ideal membership, and word maps are retained. Let F(S,Y) in K[S,Y] be a supplied nonzero polynomial of total degree <=D, with constants and unequal degrees allowed, and put P_F=Norm_(K/Q(i))F(Q,W). Its physical real degree is at most L=4mD. When making an arithmetic zero claim, acquire separately that F(Q,W) is O_K-valued on I; the ONE-quadratic arithmetic interface permits the affine terms but charges its actual downward feature bank.

Define exact rational data

    T=l^T G^(-1)l, eta=epsilon/(1+epsilon T),
    Hq=G+epsilon l l^T,
    h=-eta c G^(-1)l, kappa=epsilon c^2/(1+epsilon T),
    Q(h+y)=kappa+R(y), R(y)=y^T Hq y.                 (2)

Thus h is an acquired original-coordinate vector, also represented exactly as an element of K. If C<kappa, the real ball is empty. If C=kappa, it is the singleton h: evaluate supplied polynomials directly, and test h in the original ideal when an original-word conclusion is needed. No normalized zero-volume integral is used. Henceforth C>kappa and rho=C-kappa>0. Uniform averaging on Q<=C means uniform probability on R<=rho after translation by h.

## 2. Exact centered Wick correction and cycle transfer

The normalized Gaussian exp(-q) has ordinary covariance Sigma=(1/2)G^(-1) and independent complex moments E[z^a bar(z)^b]=1_(a=b) a! (m/sigma(alpha))^a at sigma. Put v=Sigma l. Sherman--Morrison gives

    Sigma_R=Sigma-2eta v v^T,
    E_R A(y)=sum_(r>=0) (-eta)^r(2r)!/r!
                           [u^(2r)]E_q A(y+u v)       (3)

for every polynomial A. The sum is finite. This is a signed identity of exact Gaussian generating functions; it assigns no probability interpretation to a negative auxiliary variance.

For an integer power d>=1, write F_sigma(S,Y)^d=sum_b A_(sigma,b)(S)Y^b, b<=dD. Along each cycle sigma->sigma tau, use edge state (b,c), with both entries in 0..dD. The transfer at sigma with incoming (b0,c0) and outgoing (b,c) is

    V^(b+c) A_(sigma,b)(S) bar(A_(sigma,c)(S))
       *J_(3b+b0,3c+c0;sigma)(s,u),
    J_(a,b;sigma)(s,u)
       =E_q[(h_sigma+s(z_sigma+u v_sigma))^a
            (bar(h_sigma)+s(bar(z_sigma)+u bar(v_sigma)))^b]. (4)

Acquire J by the binomial theorem and the displayed independent complex moments. Trace the matrix product around each cycle and multiply the cycle traces. This produces Z(S,V,s,u). The state size is (dD+1)^2. The formal s scales only the centered variable y, not h, and therefore records the centered homogeneous physical degree even after the covariance derivatives. The counters S,V record the Q power and total tag/conjugate-tag power respectively.

For each A,B,k define

    G_(A,B,k)=sum_(r>=0) (-eta)^r(2r)!/r!
                   [S^A V^B s^(2k) u^(2r)] Z.         (5)

This is the exp(-R) Gaussian mean of the centered homogeneous degree-2k part of the corresponding translated tag term, before multiplying by Q^A. Odd centered degrees have zero Gaussian mean. Both k and r are bounded by 2B, and all counters have numerical degree O(mdD). Keeping s is essential: replacing every translated tag term by its unshifted degree 4B would give an incorrect radial conversion.

## 3. The actual affine-ball moment

For a centered homogeneous polynomial H_(2k), Gaussian angular separation gives E_R[R^j H_(2k)]=(m+k)_j E_R H_(2k), where (a)_j is a rising factorial. Uniform R-ball conversion gives a factor rho^(k+j) Gamma(m+1)/Gamma(m+k+j+1). Expand Q^A=(kappa+R)^A. Consequently the exact rational normalized moment is

    E_(Q<=C)|P_F|^(2d)
      =sum_(A,B,k) G_(A,B,k)
         *sum_(j=0)^A binom(A,j) kappa^(A-j) (m+k)_j
          *rho^(k+j) Gamma(m+1)/Gamma(m+k+j+1).         (6)

The A=B=k=j=0 term is included. Formula(6) treats constants and every mixed degree of F without a homogeneity assumption on Q or W(h+y). At c=0 it reduces to the homogeneous-Q cycle formula because h=kappa=0 and only k=2B survives. At epsilon=0 the same formulas are interpreted with h=kappa=eta=0 and give the original centered q-ball contraction.

## 4. Exact output, costs, and the supplied-polynomial test

Every local coefficient in(4) is computed in the supplied exact field K; h and v are acquired in ordinary rational coordinates and mapped into K. No field for a separate algebraic embedding is introduced. The norm polynomial has Gaussian-rational coefficients as an ordinary-coordinate polynomial, so its squared moment on the rational affine ellipsoid is rational. H-invariance followed by conjugation gives the same conclusion in the cycle representation. Cross moments between norm columns lie in Q(i), and conjugate pairing gives rational realified objectives. Probability normalization cancels the ellipsoid volume; a square-root determinant is not an output coefficient.

Naive cycle matrix multiplication and polynomial convolution with the fixed set of four counters have a fixed polynomial cost in n,D,d. All counter degrees are O(ndD). Inverses in(2), factorials, powers of kappa,rho and eta, and all cancellation in(3) are exact. Their bit heights are polynomial in n,D,d and ORIGINAL input height beta: a common input denominator raised to polynomial numerical degree and factorials of polynomial numerical size suffice. No loop of numerical length 1/epsilon, 1/rho, or the fine-code denominator occurs. A tiny positive rho or isolation gap changes the written heights, not that fixed exponent on beta. Any later degree chosen from an inverse margin remains separately charged.

For rho>0 the translated ellipsoid has interior. The sphere-lift all-point factor of the frozen cycle proof is

    M_T=binom(n+2+T,T)-binom(n+T,T-2),
    sup_(Q<=C)|P_F|^(2d)<=M_(dL) E_(Q<=C)|P_F|^(2d).  (7)

A binomial with negative lower index is zero. Thus the exact strict test on the right of(7) being less than1 forces the supplied integer-valued nonzero F(Q,W) to vanish on every original word in this Q-ball. The polynomial passed to a reader is the original F of degree D. The zero F is excluded. The original ideal, cap, and Q-filter checks in the supplied-value/resultant reader remain mandatory; the contraction alone neither acquires F nor establishes a successful margin.

For u supplied integral norm columns P_j=Norm F_j(Q,W), the identical multiplicity expansion computes moments of their Gaussian-integer mixtures at cost (d+1)^O(u) poly(n,D,d,beta). The one extra s counter changes only the fixed polynomial factor. The mean Gram has the physical identity kernel; quotient it before applying the inherited exact bounded convex integer search. Jensen supplies the containing Gram ellipsoid as in the frozen proof. This searches a small ordinary coefficient space of norm mixtures, not the nonconvex coefficients INSIDE Norm(F_c). A general mixture still lacks the automatic reader of a single F.

## 5. Dependencies and limits

The [quartic cycle proof](ISOLATED_QUADRATIC_QUARTIC_NORM_CYCLE_MOMENTS.md) supplies the original cycle contraction, explicit boundary Christoffel factor and powered convex cost; Sections1--4 above reproduce the changed Gaussian and radial steps. Its published inputs are [GLOBAL_BALL_NONHOLOMORPHIC_POWER_ACQUISITION](GLOBAL_BALL_NONHOLOMORPHIC_POWER_ACQUISITION.md), [POWERED_CONVEX_COEFFICIENT_ACQUISITION](POWERED_CONVEX_COEFFICIENT_ACQUISITION.md) and the ONE-quadratic arithmetic theorem QUADRATIC_AND_READING_VALUE_MODULES. The present affine completion is also applicable to the [coarse-score/fine-code isolation lemma](COARSE_SCORE_FINE_CODE_QUADRATIC_ISOLATION.md), whose supplied-value decoder and gap probability have separate contracts.

The graph remains unary with one quartic automorphism edge and a rank-one rational quadratic update. Arbitrary dense covariance updates or higher original module rank are not asserted. No support enumeration is hidden in(6), but neither a passing support nor a passing F is supplied. A polynomial gap between the first original Q-word values does not imply an inverse-polynomial continuous certificate margin. This companion completes exact geometry for that affine isolation feature without resolving the global relation-supply problem.

All four full private and final source-copy analytical reviews: PASS. Mathematics and citations are frozen. No implementation, benchmark or unconditional global SVP algorithm is asserted.
