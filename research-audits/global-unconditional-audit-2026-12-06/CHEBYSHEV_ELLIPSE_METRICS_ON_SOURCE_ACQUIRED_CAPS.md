# Chebyshev ellipse metrics on source-acquired original caps

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026. Revision 3; the earlier drafts are preserved separately.

This note gives a quantitative sufficient equation test for a univariate field bank on an actual continuous original cap. The test combines a source-computable enclosure of its complex projections with the exact global integer-valued coefficient module. Its point factor is T+1, independent of the ordinary source dimension. A strict ellipse-size inequality forces the test at a fixed degree. There is no assertion that the known singleton first-shell chambers satisfy that inequality.

The underlying Chebyshev/capacity principle is classical. The contribution recorded here is the exact compatible coefficient metric, its determinant on the acquired integer-valued module, a finite source-only enclosure procedure for a box intersected with the original energy ball, and the resulting charged original-word reader. Comparison with an enclosing-disk reader is a comparison of sufficient conditions, not a lower bound against every existing affine algorithm.

## 1. Actual source, metric normalization and written cap

Let n>=2 be dyadic, K=Q(zeta_(2n)), and R=Z[zeta]. Let V be an actual fractional unary R-ideal, supplied by an ordinary rational basis. Use q0(x)=Tr(x bar(x))/n. In its coefficient power basis R has covolume one. Put

    g(V)=covol(V)^(2/n)=N(V)^(2/n),                       (1)

where N(V)>0 denotes the fractional ideal norm, an exact positive rational number.

The written real body C is the intersection of a positive-sided rational box B with x^t Gx<=U, where G is positive definite and rational. In an original-word application V=F^(-1)I and G is exactly the pulled-back original objective q_I(Fx). An exact half-open carry chamber, or any additional original conditions, is retained separately for final checks. The closed reference body may contain extra boundary points safely. The argument also applies to any other compact set for which the enclosure below has been acquired and certified at a paid cost.

Exact rational convex quadratic programming on B gives its unique quadratic minimizer p. If q(p)>U, discard the empty body. If q(p)=U, the body is {p}; test actual source membership and the original conditions directly, discarding zero as an SVP candidate. Otherwise C has interior. These are the same exact geometric cases as in the reviewed continuous-cap construction.

For a rational rho>1 define the filled complex ellipse

    E_rho={z : (Re z)^2/(rho+rho^(-1))^2
                    +(Im z)^2/(rho-rho^(-1))^2<=1}.     (2)

Supply source-acquired z,b in K, b!=0, with the certified enclosure

    sigma(C) subset sigma(z)+sigma(b) E_rho
             at every complex embedding sigma.         (3)

Here sigma(x)=sum_i x_i sigma(zeta)^i on real coefficient vectors. The data z,b do not name an occupied point. Section 5 gives a deterministic procedure using the original G and box, with two fixed orientations, that produces an enclosure of this form. More elaborate paid source-only banks of z,b can also be tried. Nothing below assumes that an enclosure from that bank has the required size.

## 2. A compatible metric with point factor T+1

Fix an integer T>=1 and u=T+1. Let T_j be the Chebyshev polynomial determined by

    T_0(t)=1,  T_1(t)=t,
    T_(j+1)(t)=2t T_j(t)-T_(j-1)(t).

The elementary identity

    T_j((w+w^(-1))/2)=(w^j+w^(-j))/2                    (4)

follows by this recurrence. The ellipse boundary is w=rho exp(i theta); hence the maximum-modulus principle gives, on its filled interior as well,

    |T_j(v/2)| <= d_j:=(rho^j+rho^(-j))/2,
    d_0=1.                                              (5)

Set P_j(X)=T_j((X-z)/(2b)). These form a K-basis of K[X]_(<=T). Write an arbitrary polynomial as P=sum_j a_j P_j and define

    ||P||_H^2=sum_(j=0)^T d_j^2 |a_j|^2                (6)

at each embedding, transporting (6) to the ordinary monomial coefficient basis. All d_j are positive rationals. The basis change has entries in K, so H is one exactly written positive K-Hermitian form. Independent local field approximations and a compositum of square roots are unnecessary.

For every x in C, (3), (5), and Cauchy--Schwarz give

    |sigma(P(x))|^2 <= u ||sigma(P)||_H^2
                       at every sigma.                 (7)

This is a bound on the actual original-cap evaluations, not a moment approximation and not a bound on a finite physical shell. In particular its factor u does not contain a power of n.

## 3. Exact determinant and the integer-valued index

Acquire the full coefficient module

    Lambda_T={P in K[X]_(<=T) : P(V) subset R}.          (8)

This is an actual global integer-valued module. The previously proved native-variable q-ordering acquisition, specialized in Section 6, computes it in polynomial time in n, numerical T and written height. It contains the raw direct sum

    Lambda_raw=direct_sum_(j=0)^T V^(-j) X^j.

Both are full R-modules of native rank u. Their finite additive index

    J=[Lambda_T:Lambda_raw]                              (9)

is acquired exactly by the ordinary bases and normal forms. In fact it depends only on K and T, not on V:

    J=product_P N(P)^(sum_(j=0)^T w_(N(P))(j)),
    w_q(j)=sum_(h>=1) floor(j/q^h).                     (9a)

Only residue norms at most T contribute. For T<=2n, every odd residue field has size at least 2n+1, and the unique dyadic prime pi=1-zeta has norm two. In this range

    J=2^(sum_(j=0)^T w_2(j)).                            (9b)

Section 6 proves these formulas together with the acquisition. Thus J is an arithmetic degree factor, not an additional source-sensitive gain. We do not replace (8) by the unknown module integral only on C or on its first shell.

For j>=1 the leading coefficient of P_j is 1/(2b^j). If C_T denotes the triangular matrix taking Chebyshev coefficients to monomial coefficients, det C_T=2^(-T)b^(-T(T+1)/2). The determinant of the monomial coefficient metric (6), at each embedding, is therefore

    det H_sigma=product_(j=1)^T
                  |sigma(b)|^(2j)(rho^j+rho^(-j))^2.    (10)

Let GM mean the geometric mean over all n embeddings, conjugate embeddings included. Define

    D= rho^2 GM|b|^2 / g(V),
    K_T(rho)=product_(j=1)^T
                         (1+rho^(-2j))^(2/u).          (11)

The squared normalized determinant of (Lambda_T,H) is exactly

    g(Lambda_T,H)=K_T(rho) D^(T/2) J^(-2/(nu)).         (12)

Indeed the raw coefficient-ideal covolume is N(V)^(-T(T+1)/2). Taking its squared normalized determinant contributes g(V)^(-T/2). The archimedean factor from (10) is K_T(rho)(rho^2 GM|b|^2)^(T/2). Passing to the overmodule of index J contributes J^(-2/(nu)). This proves (12), including fractional V and nonprincipal ideals.

In particular K_T(rho)<=4^(T/u)<4. The exact measured integer-valued gain is retained; ignoring J only weakens the test. No integral Gram-content assumption appears in (12).

## 4. A forced prefix and complete original roots

The sufficient test is

    u K_T(rho) D^(T/2) J^(-2/(nu)) < 1.                (13)

It is decided without approximate comparisons of algebraic determinants: in an actual ordinary basis of Lambda_T the rational trace Gram G_Lambda satisfies (13) exactly when

    u^(nu) det(G_Lambda) < 1.                            (14)

All these quantities are written rational numbers. A stricter rational threshold below 1/u can be selected when the inequality holds.

The first squared canonical slope is at most the full squared normalized determinant. Thus (13) forces a nonzero canonical prefix with all constituent squared slopes strictly below 1/u. Every polynomial in that entire prefix vanishes at every x in V intersect C. To see this, evaluation at such x is an R-linear map from Lambda_T to the integral ideal R. On the first semistable constituent of slope lambda, a nonzero evaluation would have rank-one quotient scale at most lambda. Equation (7) would make its integral image have squared scale at most u lambda<1, which is impossible for a nonzero integral ideal. The evaluation therefore vanishes there, descends to the orthogonal quotient without increasing its operator bound, and the same argument applies successively to the whole selected prefix.

Choose a nonzero lifted polynomial from that prefix. If it is a nonzero constant, the protected lattice intersection is empty. Otherwise factor it over K using the standard unconditional classical number-field factorization algorithm, keep every linear K-root, and test each against V, the exact original chamber and cap, and all remaining original conditions. There are at most T distinct candidate roots. Discard zero for SVP, transport by the actual F when present, and compare candidates in the unchanged original metric.

This lists the complete nonzero physical intersection of every passing branch. The polynomial vanishes also at zero if zero lies in that body, so the bound of at most T distinct source words counts zero as well. A body containing more than T source words cannot satisfy this sufficient test. In a paid chamber portfolio, a first is recovered if at least one first-bearing branch passes (13). A first-bearing branch is not recognized merely by passing a geometric enclosure test; false branches and all their roots are processed as well. A returned genuine candidate is not declared globally shortest without the portfolio's completeness premise.

There is an elementary geometric sufficient range. If D<=1-eta for a fixed rational 0<eta<1, choose a fixed T such that

    4(T+1)(1-eta)^(T/2)<1.                              (15)

Then (13) holds even if J=1. Such T exists and can be chosen of order eta^(-1)log(2/eta). The least positive even integer satisfying the displayed rational comparison is one effective choice. Numerical T and its resulting native rank are always charged; a very small encoded eta does not make that rank free.

## 5. A fully source-derived ellipse certificate

Here is one deliberately simple acquisition, without an occupied center or an optimization oracle for a convex quadratic maximum. Take z=p, the exact minimizer in Section 1, and try the two orientations e=1 and e=i. For every complex place acquire rational upper bounds

    A_sigma >= sup_(x in C) |Re(sigma((x-p)/e))|,
    B_sigma >= sup_(x in C) |Im(sigma((x-p)/e))|.         (16)

The bounds may be conservative but are certified. Put L_rho=rho+rho^(-1), S_rho=rho-rho^(-1). Choose a positive rational b0 with

    b0^2 >= max_sigma (A_sigma^2/L_rho^2
                                  +B_sigma^2/S_rho^2). (17)

Then b=e b0 proves (3). Form the exact H and Lambda_T and apply (14). Both orientations are tried and charged; no dependence on a hidden first is introduced. One may use strict rational slack in (17) to avoid boundary issues in numerical support acquisition.

For completeness, each of the four support optimizations per place in (16) has a finite polynomial-bit implementation. First approximate the algebraic real coefficients of its linear functional by rationals, with a certified uniform error at most tau/4 on the bounded box. Dyadic cyclotomic embeddings are approximated directly with polynomially many bits; this does not require a field containing separate local square roots. For a rational linear functional ell and threshold a, the existence of x in B with ell(x)>=a and q(x)<=U is decided by exact rational convex QP on the rational polytope B intersect {ell>=a}. Linear programming first handles an empty polytope. Bisection over a known rational support interval then encloses the extremum to additive tau/2. Enlarging by the coefficient-approximation error gives a certified upper bound to additive tau. Negate ell for the opposite endpoint. All calls have polynomial bit size in the original data and log(1/tau).

The parameter tau is supplied or chosen from a fixed intended margin. For fixed rho>1 and a desired fixed relative margin in (15), a rational approximation to sqrt(g(V)) within a fixed factor supplies a scale; tau a sufficiently small fixed fraction of that scale times min(1,S_rho) gives the corresponding strict support margin. Root extraction of the positive rational N(V) to such precision is ordinary polynomial-bit interval arithmetic. More generally all supplied accuracy bits, and any numerical T selected from the measured margin, remain in the cost. Failure of the conservative rectangle-to-ellipse certificate is simply a failed trial, not an assertion that C has no useful ellipse.

This procedure uses the ORIGINAL energy constraint in every support query. It can therefore certify substantially smaller projections than those of the enclosing carry box. There is no generally claimed bound on the improvement.

## 6. Native q-ordering acquisition, costs and confidence

The following is the unary specialization of the published q-ordering and divided-power acquisition theorems, not a new interpolation result. In a DVR with uniformizer varpi and residue size q, choose q residue lifts and form a_j by writing j in base q and replacing the base powers by powers of varpi. Among a_0,...,a_(j-1), each residue class modulo varpi^h occurs at least floor(j/q^h) times; the class of a_j occurs exactly that many times. Hence

    v_varpi(product_(i<j)(a_j-a_i))=w_q(j),
    product_(i<j)(X-a_i)/product_(i<j)(a_j-a_i)
           is integer-valued on the DVR.               (18a)

These Newton polynomials form a triangular basis with a unitriangular evaluation matrix at a_0,...,a_T. Successively evaluating a polynomial at those nodes proves that they are exactly the integer-valued coefficient basis. The local index over raw degree-j coefficients therefore has length sum_(j=0)^T w_q(j). Normalize a fractional source ideal by a local generator; this only introduces its already accounted ideal power V^(-j), and does not change that length. Localizing at every prime proves (9a).

There is a particularly explicit global formula when T<=2n. Choose an actual v0 in V with v_pi(v0)=v_pi(V). One acquired ordinary ideal-basis vector attains the minimum basis valuation, so such a word is found by exact dyadic valuation checks, without factoring a large input integer. Write a_j by replacing the binary powers in j with powers of pi and retaining digits zero and one. Set

    N_j(X)=product_(i<j)(X-v0 a_i),   N_0=1.

Then the full module is the triangular ideal-weighted direct sum

    Lambda_T=direct_sum_(j=0)^T
                      pi^(-w_2(j)) V^(-j) N_j(X).      (18b)

At pi this is exactly (18a) after X=v0 Y. At an odd prime pi is a unit and every residue norm exceeds T. The coefficients of N_j below its leading monomial have the appropriate powers of V, since every v0 a_i lies in V. Thus the change from the raw ideal-weighted monomials to the N_j is unitriangular and invertible locally at those primes. Their integer-valued modules equal the raw module by w_q(j)=0. These local equalities prove (18b) globally and give (9b). The displayed direct sum is a pseudo-basis; each ideal is acquired in ordinary coordinates, so no principality of V is required.

For general numerical T, the published q-ordering acquisition handles the additional primes of residue norm <=T. Enumerate only rational primes <=T, factor the known cyclotomic polynomial over their finite fields, and keep the required residue primes. The native degree bank has T+1 columns and needs T+1 local Newton nodes at each such prime. The structural depth is w_q(T)+1<=T+1. Actual global source words attaining each local ideal valuation supply the evaluations; integer HNF kernels combine the finite local conditions. No input ideal norm or large evaluation determinant is factored. The exact value-module bilinear dual gives (8). This costs polynomial in n, numerical T and original height, as proved in the cited acquisition theorem; it avoids the unnecessary n^(O(T)) ordinary-simplex expansion.

Let beta include the original source, cap, frame, any written z,b, and all supplied rational parameters. Their acquisition costs are charged separately when they come from a larger portfolio; Section 5 supplies one polynomial-cost choice. The classical enclosure, polynomial operations, module acquisition, metric formation and exact determinant test have total cost

    poly(n,T,beta,bits(rho),bits(tau)),                   (18)

with a fixed exponent on the original height. The acquired arithmetic heights are polynomial in the displayed parameters. Every false geometric branch and every tested root is included. Number-field factoring is polynomial in its numerical degree and written heights.

The generic canonical-filtration call on native rank u=T+1 retains its separate cost

    exp(O(u^4 log^2(2n)+u^8)) poly(acquired height).      (19)

At fixed rho and fixed margin eta in (15), T is fixed and the complete algorithm is strict 2^(O(log^2 n)) times a fixed polynomial in original bits. Growing T pays (18)--(19); a logarithmic T does not preserve the generic fixed-native-rank filtration bound. The deterministic enclosure and Gram construction have no sampling confidence loss. Bounded recognized failures of the filtration and any preceding frame preparation are allocated over the entire explicitly bounded portfolio. There is no uncharged repetition until an unrecognized occupied branch happens to be found.

## 7. Comparison with circular centers and shell homogenization

The ellipse in (3) is contained in the local disk of radius |sigma(b)| L_rho. In the marked scalar metric |sigma(b)|^(-2), that disk product has squared cap L_rho^2 and the ideal scale is g(V)/GM|b|^2. The direct affine 2g theorem therefore covers this whole disk enclosure under the sufficient condition

    L_rho^2 GM|b|^2 < 2 g(V).                            (20)

The asymptotic Chebyshev condition is instead rho^2 GM|b|^2<g(V). The latter has a strictly larger allowed interval than (20) whenever rho^2<1+sqrt(2). For example the entirely rational comparison rho=6/5, GM|b|^2/g(V)=3/5 gives D=108/125<1, whereas the disk expression is 3721/1500>2. One explicit finite degree is T=128: D^2<3/4 and (3/4)^8<1/8 imply 4(T+1)D^(T/2)<516/4096<1. Thus the test passes even with J=1. This is an exact comparison of two geometric sufficient bounds. It is NOT an exhibited nonprincipal high-minimum lattice family, not a proof that an alternative affine center or a different existing reader fails, and not a new general capacity theorem. In particular some such thin shapes may already be solved by a real-subfield or prescribed-phase route.

The new verified passing range is the input-recognized class defined by (3) and (13), with (16)--(17) one fully source-computable recognition procedure. No implication from the singleton physical occupancy theorem to this class is known here. The old box and sampled-cap determinant gates can be tested alongside it; neither is asserted universally to dominate the other.

Shell homogenization alone does not enlarge the proved range. For a pure parity bank on a supplied grade q=B>0, multiplying a degree-j column by (q/B)^((T-j)/2) preserves its values on that shell. One may transport the OLD coefficient module for evaluations on that shell, but one must not assert that the transported coefficients remain integral on every source word off the shell. On a radial cone, a homogeneous degree-T bank has H_ball=n/(n+2T) H_shell and A_shell=n/(n+2T) A_ball, so A_ball H_ball=A_shell H_shell and the operator-times-slope test is unchanged. A nonconic carry intersection has no such automatic moment identity. Mixed parity requires the already reviewed different split metric and its factor-two accounting. No smaller shell determinant or new adequacy is inferred merely from replacing ball moments by homogeneous notation.

## 8. Sources and attribution

The local identity (4), maximum-modulus estimate and determinant computation are proved above. Their asymptotic interpretation is the classical Chebyshev/capacity mechanism. For background rather than an operative unproved import, see R. Rumely, [Capacity theory on algebraic curves and canonical heights](https://www.numdam.org/article/GAU_1984-1985__12_2_A3_0.pdf), and the explicit connection with auxiliary-polynomial small-root methods in Chinburg, Hemenway, Heninger and Scherr, [Cryptographic applications of capacity theory](https://arxiv.org/abs/1605.08065). No novelty is claimed for that principle.

The operative exact rational convex-QP import is Kozlov--Tarasov--Khachiyan, [The polynomial solvability of convex quadratic programming](https://doi.org/10.1016/0041-5553(80)90098-1). The enclosure reduction to its rational halfspace-constrained instances is included in Section 5.

The native polynomial-time module supplier is [complete joint E-valued polynomial modules by q-ordering](https://github.com/sashakolpakov/hooiwagen/blob/3c7aec3fed31d48eb388c8ee031699bc9e204f41/research-audits/global-unconditional-audit-2026-12-06/Q_ORDERING_JOINT_E_VALUE_MODULES.md), with its original-generator implementation in [divided-power q-ordering value acquisition](https://github.com/sashakolpakov/hooiwagen/blob/3c7aec3fed31d48eb388c8ee031699bc9e204f41/research-audits/global-unconditional-audit-2026-12-06/DIVIDED_POWER_Q_ORDERING_VALUE_ACQUISITION.md). Both credit classical Bhargava P-ordering; Section 6 supplies the exact unary specialization and its source-independent index. The parent identified that this stronger predecessor should replace the unnecessarily large ordinary-simplex acquisition in the first draft.

The complete prefix/root reader is the same as in the [reviewed rectangular proof](RECTANGULAR_CARRY_CHAMBERS_EXACT_METRICS_AND_INTEGRAL_POLYNOMIAL_PREFIXES.md), source-draft SHA256 43bf670fadea8a782e9ed0f540970f3ce43c9a585d29be93fb334d9b2a971b6d. Its public predecessors include [Trace-bound exact SVP](https://github.com/sashakolpakov/hooiwagen/blob/3c7aec3fed31d48eb388c8ee031699bc9e204f41/TRACE_BOUND_EXACT_SVP.md) and [one homogeneous relation and exact original readout](https://github.com/sashakolpakov/hooiwagen/blob/3c7aec3fed31d48eb388c8ee031699bc9e204f41/research-audits/global-unconditional-audit-2026-12-06/ONE_HOMOGENEOUS_RELATION_AND_EXACT_ORIGINAL_READOUT.md).

The [reviewed actual-continuous-cap metric](FINITE_VOLUME_SAMPLING_AND_COMPATIBLE_POLYNOMIAL_GRAMS_ON_ORIGINAL_CAPS.md), source-draft SHA256 c795a12f50d769235ebfe383b114b2d747ce7f98a1f6bcd326f28a5d858691d8, supplies a different compatible-moment test on exactly the body in Section 1. The [reviewed cap-homogenization proof](CONVEX_BODY_POINT_FACTORS_AND_COMPATIBLE_HOMOGENEOUS_CAP_GRAMS.md), source-draft SHA256 a532e9c4ea565b514da67fc5de08ae1088c11e7c0c990d10e795b20a5b9de1f0, gives the parity qualifications recalled in Section 7. The [source-built singleton chamber](BIASED_INTEGRAL_ISOLATION_AND_SINGLETON_FIRST_SHELL_CHAMBERS.md), source-draft SHA256 6021dfb71c5d7d0ca8a9acd68aa59d573eae7035b3496459625a1065cefc3048, supplies only an optional occupied-branch promise; it is not used in this metric proof. The affine comparison uses the peer's public [Affine and projective balls from skipped Frobenius steps](https://github.com/sashakolpakov/hooiwagen/blob/3c7aec3fed31d48eb388c8ee031699bc9e204f41/research-audits/dyadic-single-row/AFFINE_AND_PROJECTIVE_BALLS_FROM_SKIPPED_FROBENIUS_STEPS.md), SHA256 d76be55f4f8cdea8191195db254f25ff481e0cd9e274bef0ae8d4fb2e70fdd55, and its explicitly stated arbitrary-target 2g guarantee.

All work here is analytical, with static reads and source browsing. No mathematical program, numerical experiment, test, build, repository edit or Git mutation was performed.
