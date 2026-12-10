# Lag profiles retain quartic phase rank; uniform-degree conductors price joint masks

Analytical companion, 9 December 2026. Root requested the phase-rank scope proof and simultaneous-mask cost. The Socratic peer is the author. The proof auditor independently checked the degree-only conductor, including its global integer interpolation coefficients. No mathematical execution is claimed. All-four FULL current private saved-copy analytical reviews: PASS. All-four FULL final repository-copy and exact README reviews: PASS.

## 1. Every occupied profile fiber retains the full quartic phase torus

Let n>=8 be dyadic, K=Q(zeta_(2n)), R=Z[zeta], and I an actual fractional ideal with I bar(I)=R. Its canonical squared energy is q_0(x)=Tr(x bar(x))/n. Put tau(zeta)=zeta^(-3), W(x)=x^3 tau(x), and H=Gal(K/Q(i)). Thus |H|=n/2 and tau belongs to H. The usual integral lag readings are q_j(x)=Tr((zeta^j+zeta^(-j))x bar(x))/n, for 1<=j<k, with 1<=k<=n/2; the argument also permits ANY specified readings of the entire profile x bar(x).

Suppose an exact profile-reading branch contains a nonzero original word x_0, and the original real energy cap q_0<=B contains x_0. Choose the n/2 embeddings indexed by H. In K tensor_Q R, write their coordinates of x_0 as r_a exp(i theta_a), with r_a>0. Vary each theta_a freely and give each conjugate embedding the conjugate coordinate. This continuous torus preserves x bar(x) as an element of the complete real product algebra. It therefore preserves every q_j and q_0, and lies in that same real cap and exact branch. No claim is made that the other points are actual I-words.

The phase map for the n/2 coordinates of W is

    theta -> (3 Id+P_tau) theta modulo 2pi,              (1)

where P_tau permutes the H coordinates. Every eigenvalue of P_tau has absolute value one, so 3 Id+P_tau is nonsingular. It is an integral matrix; its induced map of real tori is surjective, as is seen by solving the real linear system for any chosen target phases. The radii of W are R_a=r_a^3 r_(a tau)>0. Thus ALL n/2 output phases are independent. The same conclusion holds with a signed permutation if another choice of complex-embedding representatives is used.

Fix one embedding and s distinct conjugate-independent H-taps gamma_1 W,...,gamma_s W, s<=n/2. Their values on this orbit fill the product of circles with radii R_1,...,R_s. Consequently no nonzero complex polynomial F(Y)=sum_alpha c_alpha Y^alpha vanishes identically there, at ANY numerical degree. Orthogonality of characters gives the exact normalized torus integral

    integral |F(R_1 exp(i phi_1),...,R_s exp(i phi_s))|^2 dphi
       =sum_alpha |c_alpha|^2 product_j R_j^(2 alpha_j). (2)

In particular the supremum is at least the square root of the right side. This is a per-embedding assertion; it is not silently replaced by a bound on the product of evaluations at the same physical point across all embeddings.

The native monomials in these taps therefore retain their full rank after restricting to ANY exact lag branch containing a nonzero original word, even after fixing the ENTIRE profile. If coefficients also depend on the fixed lag values, first specialize those values: the assertion applies when the resulting tap polynomial is nonzero. This excludes an automatic algebraic tag-rank drop from the lag equations themselves. It does NOT exclude an integer-valued polynomial with a strict real-cap norm bound whose zeros capture the discrete words. Arithmetic denominators and an acquired passing coefficient vector remain separate questions. On the flat branch q_0=B>0, q_j=0 for 1<=j<k, the continuous fiber contains r_a=sqrt(B), so each quartic radius is B^2; this last example does not assert occupancy of that branch in a particular I.

## 2. A conductor depending only on physical degree

This lemma is independent of the preceding field/profile setting. Let v:Q^d->Q^m be a written polynomial vector of total physical degree at most T, with integral values v(Z^d) subset Z^m after supplied column scalings. Put V=span_Z v(Z^d). Let A subset Z^d contain one full affine coset z_*+p Z^d, where p is a supplied prime and z_* an actual integer witness. Let V_A=span_Z{v(z):z in A}. Then

    p^nu V subset V_A subset V,
    nu=T+v_p(T!) <= T+T/(p-1).                          (3)

The right inclusion assumes A subset Z^d, as stated. For T=0 put nu=0. The exponent is independent of the coefficient height, d, m, the values of z_*, and the number of equations defining A. A sufficient physical degree bound is enough; minimality of nu is not claimed.

Apply the exact multivariate Newton formula to g(Y)=v(z_*+pY):

    v(z)=sum_(|alpha|<=T) Delta_Y^alpha g(0)
                     product_i binom((z_i-z_*i)/p,alpha_i). (4)

Each vector Delta_Y^alpha g(0) is an INTEGER combination of values on the acquired coset, hence belongs to V_A. These are p-step differences of v, not unit-step differences at z_*. The rational scalar coefficient in (4) has p-denominator at most |alpha|+sum_i v_p(alpha_i!), which is at most T+v_p(T!), since product_i alpha_i! divides |alpha|! and |alpha|! divides T!. At any other prime l, (z_i-z_*i)/p lies in Z_l, and binom(Y,a) is Z_l-valued there. The latter follows by continuity from its integer values on Z, which is dense in Z_l. Thus multiplying the scalar by p^nu makes it an ordinary integer globally. Equation (4) proves (3) directly, without any factoring, coefficient-height conductor, or additional local-to-global assumption.

The proof uses a potentially huge Newton simplex only as an identity. No grid is enumerated by the conductor algorithm: compute the numerical bound T and v_p(T!) by repeated divisions of T by powers of the KNOWN p. This costs polynomial time in the written degree bound. If v has K-valued outputs, realify in its written integral basis before applying the lemma; the ordinary integer-module conclusion remains unchanged.

## 3. Exact multi-profile masks and the required baseline intersection

Supply globally integral scalar quadratic features Q_j=N_j S_j, 0<=j<k, where N_j is a power of two and S_j is dyadic-valued on the actual affine integer-coordinate source. Supply an odd prime p. For each coordinate choose any fixed complete set of p integer representatives, and let t range over their Cartesian product. Balanced representatives may be used for signed lag grades. Let A_t be the joint residue source S_j=t_j modulo p, and require an acquired actual witness z_t for every branch used. Polynomial coefficient reduction at p shows that A_t contains z_t+p Z^d. Empty branches are reported separately. These are unbounded residue witnesses, not capped or exact-shell occupancy tests.

For the ORIGINAL feature vector of physical degree T use the SAME nu in (3) for every branch, and define

    M_t(Q)=product_(j=0)^(k-1) [1-(Q_j-N_j t_j)^(p-1)]^nu.
    D_t=p^(-nu) D intersect {c:M_t(Q) F_c is integral
                                      on the whole source}. (5)

Here D is the whole-source coefficient-integrality dual in a fixed polynomial identity quotient, and D_t is the conditional dual on A_t. First take ordinary Q-linear scalar coefficients, with integrality meaning Z-valuedness. Formula (3) gives D subset D_t subset p^(-nu)D. On A_t every factor of M_t is 1 modulo p. Outside A_t at least one factor is divisible by p^nu; all other factors are integral. This proves the forward direction of (5). Conversely the mask is a p-unit on A_t, while membership in p^(-nu)D controls all other primes. That baseline intersection is essential. The same proof works for R-valued K-coefficient duals after realification, but those depend on the R-span; recovering the ENTIRE ordinary V_t by biduality uses the ordinary scalar dual, not an R-dual twice.

Every nonempty A_t has the same polynomial identity space as the whole source because it contains a full-rank affine integer coset. The mask is nonzero at its witness modulo p, so multiplication preserves that identity kernel. On the EXACT joint grade S_j=t_j for all j, the mask is exactly one. The integers N_j t_j must not be replaced by their least residues when that particular exact-grade preservation is intended. No geometric improvement is inferred: the mask transfers the same original values and norms on that grade.

## 4. Charged feature size and the fixed original-height exponent

Suppose the original downward dictionary has M columns and total feature degree at most D in the k quadratics and ell additive readings. Then T<=2D is a valid physical bound. Put K_0=nu(p-1). The common enlarged dictionary is the union of the original dictionary shifted by every vector in {0,...,K_0}^k in the quadratic coordinates. It is downward closed, independent of t, and has

    M_plus <= (K_0+1)^k M,
    feature degree <=D+kK_0, physical degree <=T+2kK_0.   (6)

It also fits in the full total-degree dictionary with at most (D+kK_0+1)^(k+ell) columns (with the evident harmless constant-factor change if D+kK_0=0). A nonempty original dictionary includes the constant. Importantly, nu is computed from the ORIGINAL T, not from the enlarged degree, so this construction is not circular.

One complete whole-source acquisition on that enlarged dictionary can be reused for ALL p^k branches. The original module is a coordinate projection. Each mask gives an explicit coefficient multiplication map, and (5) is computed by pulling back the enlarged dual and intersecting with the known p-power baseline. Original coefficient scalings and identity sections are retained. This is the same exact pullback construction as the one-quadratic predecessor, now with a product scalar mask. It is an algebraic reduction to a separately priced complete MULTI-quadratic acquisition interface; the frozen ONE-quadratic theorem alone does not provide that interface.

For k=O(log n), fixed ell, and numerical D,T,p polynomial in n, both p^k and M_plus are exp(O(log^2 n)). The coefficient bit height of an expanded mask is O(k nu p[1+max_j log(2+|N_j t_j|)]), so original input height beta enters only polynomially with an absolute exponent. A whole-bank interface with cost (D_plus+1)^(O(k)) poly(n,M_plus,beta_plus) and an absolute beta_plus exponent therefore composes within the same strict quasipolynomial regime. For canonical unitary ideals satisfying the tested common-bandwidth hypotheses with w=O(log n), the [finite-window companion](FINITE_WINDOW_INVARIANT_ENERGIES_AND_UNITARY_IDEAL_VALUE_MODULES.md) supplies that complete mixed acquisition and the separately charged residue-witness construction. Its chart bound is zero-error expected classical. All witnesses, failed/empty branches, p^k pullbacks, degrees, and written dictionary dimensions must be charged.

A calibration-only conductor nu=poly(beta) would instead allow (nu p)^k to introduce beta^(O(log n)). Formula (3) removes precisely that hazard when the original physical degree has the stated bound. It does not make binary-large numerical D or p free, nor give an efficient way to find every residue witness without its own algorithm. No claim is made that factoring a product mask avoids the charged expanded dictionary in an acquisition theorem that requires downward closure.

## 5. Credit and exact remaining scope

The full published [CANONICAL_UNITARY_PROFILE_TUBE_SELECTION_SCOPE.md](CANONICAL_UNITARY_PROFILE_TUBE_SELECTION_SCOPE.md), SHA256 84e6fc43ae265c73de52996fdd5e3f7d97bb674b06518f2000043b2e24ace6a0, was freshly read. It distinguishes the entire profile from original-word mixed readings and proves whole-profile value-module equality without capped occupancy. Section1 above is an archimedean phase-orbit argument, not an application of local density to a cap. The quartic character is the established x^3 tau(x); no new tag is claimed.

The full [INTEGER_VALUED_POLYNOMIAL_IMAGE_ACQUISITION.md](INTEGER_VALUED_POLYNOMIAL_IMAGE_ACQUISITION.md), SHA256 2b9d0ecbc4e85f5da869db9f8bff9ea63d30ca63af56393158e4fd9339f12c3e, was freshly read, including its total-degree Newton identity and explicit dense-grid cost. The degree-only conductor is the p-dilated-coset consequence proved in (3)--(4), not a free dense evaluation algorithm. The full newly frozen [EXACT_CONDITIONAL_DUALS_FROM_FERMAT_MASKS.md](EXACT_CONDITIONAL_DUALS_FROM_FERMAT_MASKS.md), SHA256 ce2389d35ee71e6eb0295ec57d93c39be34e0f05bc2b217818b902774b8a6d61, was read completely through its final status freeze. It supplies the original quotient/pullback and ordinary-versus-ring dual conventions, reproduced here where needed. This note leaves it and every published source unchanged.

Exact lag conditioning retains a full continuous phase image for the declared independent quartic taps. The uniform conductor and product mask nevertheless give a degree-priced arithmetic transfer for every acquired nonempty joint residue branch. Neither fact decides whether that branch contains a first word, whether its integral coefficient bank has a strict passing norm, or whether a resulting relation has a small original-word fiber. These are compatible statements; no general tensor, arithmetic-certificate, or classical-solver impossibility follows. All-four FULL current private saved-copy analytical reviews: PASS. All-four FULL final repository-copy and exact README reviews: PASS.
