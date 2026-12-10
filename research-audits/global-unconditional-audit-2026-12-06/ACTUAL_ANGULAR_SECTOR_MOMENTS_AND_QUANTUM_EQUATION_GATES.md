# Actual angular sectors: compact moments and a valid equation gate

Analytical construction, 10 December 2026. Root derives a processor for actual two-reading sectors, rather than their ellipsoid relaxation. This prices a reference Gram and sufficient equation test; it does not guarantee a passing minimum-bearing branch.

## 1. Geometry of the original branch

Use the rational physical power chart of a canonical unary dyadic input, where q0 is Euclidean norm squared in dimension n. Take k>=1, 2k<=n, globally orthogonal rational readings ell_i with dual lengths s_i in [1,2), and numerical M>=2. Each pair has a=j/M in [-1,1], either order, and the ACTUAL constraint Q=(ell_2-a ell_1)^2-M^(-2)(ell_1^2+ell_2^2)<=0. Let C be their cone intersection and Omega_B=C intersect {q0<=B}. The earlier ratio-rounding disjunction covers every real vector with [2(2M+1)]^k branches, without acquiring occupied values.

Put epsilon=M^(-2). The raw ratio t=ell_2/ell_1 lies between t_+-=(a+-sqrt(epsilon(1+a^2-epsilon)))/(1-epsilon). Endpoints have absolute value below three and separation at least 2/M. Physical slope is (s_1/s_2)t, with endpoints of absolute value at most six and separation at least 1/M. Thus wedge angle theta>=1/(37M), by the derivative of arctan. Each oriented wedge has angle less than pi and is convex; the pair sector is that wedge and its opposite, with boundaries included.

C is the union of 2^k orientation pieces of equal spherical measure. Each K_epsilon=C_epsilon intersect {q0<=1} is convex and contains a ball of rational radius rho=1/[1024 M(k+1)]. For proof choose the central unit ray of each wedge with length 1/(2 sqrt(k)) and sum them. The center has norm 1/2 and distance at least theta/[2 pi sqrt(k)]>=1/[74 pi M sqrt(k)]>rho from every wedge boundary. Its distance from the sphere boundary is 1/2. Unused orthogonal directions do not affect the wedges. The interior ball is not a shortest-word hint.

## 2. Uniform evaluation bound

Let F be homogeneous of degree T>=1 with Euclidean output norm, including q0 for a field output. Let H_C,B be its squared-norm mean on q0=B conditioned on C. For one orientation piece at B=1, take x maximizing ||F|| with value m, and a real unit output functional f with f(x)=m. For every y in its radius-rho interior ball, p_y(t)=f((1-t)y+t x) has degree at most T and |p_y|<=m on [0,1]. Univariate Markov gives |p_y'|<=2T^2 m. At delta=1/(8T^2), f((1-delta)x+delta y)>=3m/4, hence at least m/2. These points form a radius-delta*rho ball in K_epsilon. Since K_epsilon lies in the unit ball, m^2<=4(8T^2/rho)^n times its uniform volume mean of ||F||^2.

Radial integration makes that volume mean n/(n+2T) times the sphere-sector mean. Choose the orientation piece attaining the global maximum and use its conditional weight 2^-k. Homogeneous scaling yields

    sup_Omega_B q0(F)<=kappa H_C,B(F),
    kappa=2^k * 4 * (8T^2/rho)^n.                          (1)

The binary length of kappa is O(k+n log(2TM(k+1))). No high-degree maximization oracle is used. Univariate Markov is the only derivative estimate imported here.

## 3. Dense moments in 2k variables

Supply P homogeneous Galois monomials of degree T, allowing conjugate taps, and an actual ordinary coefficient basis of dimension d. Independent-embedding contractions use S=binom(2T+2k,2k) formal monomials without n-variable physical expansion. All coefficients and basis transports are charged.

Let v_i be the rational dual vector of ell_i divided by s_i^2, V=(v_i), D=diag(s_i^2), and a_i=ell_i(X). For standard real Gaussian X, these a_i are independent with variances s_i^2. Decompose X=X_perp+Va with Cov(X_perp)=I-VDV^t. The cone depends only on the a pairs; X_perp remains independent. For a polynomial pairing P of degree at most 2T compute g(t)=E_standard-X P(X+Vt) by the earlier independent-embedding contraction. Then

    E_Xperp P(X_perp+Vt)
      =exp[-(1/2) sum_i s_i^2 partial_(t_i)^2]g(t).          (2)

This finite differential identity follows from Gaussian generating functions, not a distribution with negative covariance. Apply one-variable differential sums successively, with polynomial cost in T,k,S and at most S entries throughout.

Conditioned pairs remain independent. Write a_1=s_1 R cos(theta), a_2=s_2 R sin(theta). Radius has its unchanged two-dimensional Gaussian law; angle is uniform on the wedge and its translate by pi. Odd total pair moments vanish. For p+q=2j, E R^(2j)=2^j j!. The angular factor is the normalized integral of cos(theta)^p sin(theta)^q. Finite Fourier expansion through frequency 2T expresses it using endpoint sine/cosine powers, rational frequency reciprocals, and angle length. Endpoints are arctangents of explicit slopes built from quadratic radicals, of degree at most four over Q. This is symbolic integration, not quadrature or sampling.

Each pair probability theta/pi is at least 1/(37 pi M), so normalization costs only O(log M) precision bits per pair. Algebraic square roots and polynomial-bit elementary-function algorithms give certified rational intervals for all moments. Evaluate pairs separately without forming a compositum of endpoint fields. Coefficient amplification and intermediate magnitudes have logarithms polynomial in n,d,P,T,k and input height; the calculation certifies absolute entrywise error, without testing an individual transcendental entry for equality to zero. Certified entrywise error 2^-Q therefore costs polynomial in n,d,P,T,S,Q and written height, with fixed height exponent.

Homogeneity keeps Gaussian radius independent of direction after conditioning. Multiply each degree-2T pairing by B^T/[n(n+2)...(n+2T-2)] to obtain H_C,B. The sector information is in the angular moments, not merely a different Gaussian covariance.

## 4. Rational upper Grams and explicit precision

Since C contains an open set, its identity space is the global polynomial identity space. Use its actual acquired image and original lifts. Let H_0 be the exact positive full-sphere Gram at B in the ordinary coefficient basis, computed by independent-embedding contractions.

A polynomial bounded on the radius-rho interior ball of one K_epsilon is bounded on the whole unit ball by (5/rho)^T times that bound. Restrict to a line through the interior center and use univariate Chebyshev extrapolation from [-1,1] to a parameter of absolute value at most 2/rho. For vector F choose a real unit output functional at the point being bounded. Combining this with (1) gives the quadratic-form comparison

    H_C,B >= (rho/5)^(2T) H_0/kappa.                        (3)

Set b0=det(H_0)/trace(H_0)^(d-1), b=(rho/5)^(2T)b0/kappa. The determinant/trace bound gives lambda_min(H_C,B)>=b>0, including d=1. These exact rational bounds have logarithms polynomial in numerical degrees/dimensions and original height.

For rational 0<eta<=1, approximate entries with certified error at most epsilon where 2d epsilon<=eta b. Symmetrize the rational approximation E and put Hplus=E+d epsilon I. Then

    H_C,B <= Hplus <= (1+eta)H_C,B.                         (4)

Required precision has the preceding polynomial bound plus log(1/eta). The true Gram is invariant under OUTPUT multiplication by zeta. Average Hplus over that known order-2n action; (4) is preserved. The final rational marked Gram is positive and satisfies (1). No invariance of the temporary identity matrix is assumed.

## 5. Supplied operation and unresolved coverage

For k=O(log n), polynomial M, quasipolynomial numerical T,P,d and an actual coefficient lattice acquired at that cost, S and all moment/precision operations are quasipolynomial with fixed original-height exponent. Polynomial T,P,d give strict exp(O(log^2 n)) moment cost. All branches and failed tests are charged.

The prior semistable rule applies to the rational upper Gram: kappa*nd_min^2<1 makes its nonzero low-slope prefix vanish on original words in this actual sector through B. Processed R-rank, nonidentity, arithmetic acquisition and original reader keep their established costs. The integral-unit alternative keeps its content and nonempty-shell requirements. A paid reader composes with a passing equation without an unknown-root probability penalty.

No passing high-minimum family or all-input feasibility theorem is claimed. This shows that an ellipsoid relaxation is not forced by the moment budget. The whole-Gaussian-ellipsoid Fock bound does not automatically apply to this truncated measure; nor does this computation prove the sector gate succeeds.

Operative retained predecessor: [disjunctive original reading cuts and low rank dense moments](DISJUNCTIVE_ORIGINAL_READING_CUTS_AND_LOW_RANK_DENSE_MOMENTS.md), reviewed private-precursor SHA256 `44e0fd3a9307c48e9b684877260c2f7ee146a451fea357f5a019090df8c16ce6`. Its disjunction, base contractions, identity image and output-mark contracts are retained. The new statements are the actual-sector integration, evaluation constant and precision comparison above.

Reviewed private precursor of this note: SHA256 `14b7cb78afefede953abd235e8c419235b2219e1716b75252faff3c5b9bdfc14`. Precursor hashes identify the frozen analytical versions; linked repository copies may have only the declared portable-citation and provenance changes.
