# Optimizing a measured Gaussian interpolation slope

Analytical audit, 2026-12-09. Full final repository-copy analytical reviews by root, proof auditor, Socratic peer and results auditor: all PASS. This optimizes an acquired certificate and does not assert that its radius reaches an original minimum. No mathematical program or experiment was run.

## 1. Acquired positive-degree input

Use the dyadic common-word setting and Gaussian metric of [SHARED_ODD_WITT_INTERPOLATION.md](SHARED_ODD_WITT_INTERPOLATION.md): K=Q(zeta_(2n)), R=O_K, original ideal I with positive metric q(x)=av(alpha x bar(x)), and a rational center v in K. Let M be its written integral-valued coefficient module, or a supplied submodule in the same monomial bank. Its maximum TAP WEIGHT is at most D>=1, hence its maximum ordinary degree is at most D. At a rational parameter rho>0 its squared metric makes shifted monomials of ordinary degree j orthogonal with weights proportional to rho^j. Work on the acquired module M_+ of polynomials vanishing at the Gaussian center. For center zero in the weighted-Witt construction, this is the positive-weight direct summand. For a general rational center v, acquire M_+=M intersect ker(ev_v) by exact module/HNF arithmetic. This restriction has shifted ordinary degrees in 1,...,D. The full constant-containing module does not satisfy the lower scaling inequality below.

Assume M_+ is nonzero. For mathematical positive real rho, let lambda(rho)>0 be its first squared canonical slope, equivalently the minimum normalized squared submodule determinant. At rational rho it is acquired by the existing canonical-filtration algorithm. Its first term is semistable. Fix a rational 0<t<1 and write S=sum_a t^a for the finite tap set. For original words with q(x-v)<=B, the inherited Gaussian evaluation bound is

    GM ||ev_x||^2 <= t^(-D) exp(B S/rho).

Every integral evaluation therefore vanishes on the first term whenever lambda(rho)t^(-D)exp(B S/rho)<1. Define

    a(rho)=D log t-log lambda(rho),
    b(rho)=rho a(rho)/S.                                  (1)

Every rational 0<B<b(rho) is a certified common-word annihilator radius. No positive-ball premise is needed, and no original-word decoder is asserted here.

## 2. Scale control and finite cutoffs

For c>=1, the metric inequalities c G(rho)<=G(c rho)<=c^D G(rho) hold on M_+. They hold on every subspace and hence on every normalized squared submodule determinant. Taking the first slope gives

    c lambda(rho)<=lambda(c rho)<=c^D lambda(rho).          (2)

In particular log lambda is Lipschitz as a function of log rho, so b is continuous. In an ordinary integer basis of M_+, acquire an integer L>=1 with

    2^(-L)<=lambda(1)<=2^L.                               (3)

An explicit choice is available. Write the ordinary Gram at rho=1 as G_1=A/q with A an integral positive definite m-by-m matrix and q>=1 integral. Choose integers h_A>=1, h_q>=0 with |A_ij|<=2^(h_A), q<=2^(h_q), and set

    L=1+h_q+m(h_A+ceil(log_2(m+1))).

Indeed lambda_max(G_1)<=m2^(h_A), while det(A)>=1 gives lambda_min(G_1)>=1/[q(m2^(h_A))^(m-1)]. An ordinary eigenvalue lower bound bounds every integer-submodule normalized determinant below: its coordinate exterior vector is nonzero integral and has squared Euclidean norm at least one. The full module determinant supplies the upper bound. These facts give (3). This is the coefficient-trace squared determinant normalization of the dyadic bank. All common denominators and L have polynomial written height; no shortest-vector computation is used for (3).

For rho>=1, (2) gives lambda(rho)>=rho 2^(-L), so b(rho)<0 when rho>=2^L. For rho<=1 it gives

    lambda(rho)>=rho^D 2^(-L),
    b(rho)<=rho(L log2+D log(1/rho))/S.                    (4)

The other side of (2) gives lambda(rho)<=rho 2^L for rho<=1, so b(rho) is eventually nonnegative as rho tends to zero. Together with (4), this proves b(rho) tends to zero. There is also an explicitly positive value: set rho_0=t^D 2^(-L-2). The same upper bound gives lambda(rho_0)<=rho_0 2^L, hence a(rho_0)>=2log2 and b(rho_0)>b_0=rho_0/S.

Let h_t>=1 be an integer with log_2(1/t)<=h_t, acquired from the rational input height, and put H=L+D(h_t+1)+10. Every rho<=2^(-4H) has b(rho)<b_0. Indeed the upper expression in (4) is increasing on that interval, and at its upper endpoint it is at most 2^(-4H)(L+4DH)/S<=2^(-3H)/S. Here L,D<=H and 5H^2<=2^H for H>=10; while b_0>=2^(-Dh_t-L-2)/S>2^(-H)/S.

Consequently b has a positive global maximum b_* at some rho_* in [2^(-4H),2^L]. At any maximizer,

    a(rho_*)>=log2.                                      (5)

Otherwise (2) implies a(rho_*/2)>=a(rho_*)+log2 and b(rho_*/2)>b(rho_*), a contradiction.

## 3. Priced rational grid and strict certification

Fix rational 0<epsilon<=1/2; numerical 1/epsilon is charged. Starting at 2^(-4H), multiply by r=1+epsilon/(8D) until reaching or exceeding 2^L. There are O(DH/epsilon) grid points. Every point has rational bit height polynomial in H,D,1/epsilon and the written epsilon height, since its numerator and denominator are products of at most that many written factors.

For each grid point acquire the first term, compute its normalized determinant, and approximate a from below to additive error at most delta=epsilon/16. If this rational lower bound is a_-, retain the rational radius

    B_rho=(rho/S) max(0,a_- -delta).                      (6)

A positive retained radius has strict logarithmic slack at least delta and is therefore certified by the first-term evaluation lemma. Logs of the rational determinant and rational t have polynomial written-bit approximation cost; the normalized root only divides a logarithm by the ordinary submodule dimension. No exact transcendental equality test is required.

Let rho_g be the first grid point at least rho_*. Then rho_g<=r rho_*, and (2) gives a(rho_g)>=a(rho_*)-D log r>=a(rho_*)-epsilon/8. Therefore (5)--(6) imply

    B_(rho_g)>=rho_*/S (a(rho_*)-epsilon/4)
              >=(1-epsilon)b_*.                         (7)

Choose the largest retained rational radius and return its acquired nonzero first term. This approximates the best radius certified by this fixed bank, center, t and evaluation bound, not the best possible relation radius. All grid calls are charged, including arithmetic failures. The inherited correct-or-failure filtration calls may be repeated for zero-error expected time, or given a union-bounded explicit failure budget.

For the bit accounting, let beta denote the ORIGINAL written input height, including the center, t and epsilon. Rational module arithmetic makes m and the Gram height structural-polynomial times beta^O(1), with an absolute exponent. Thus L,H have the same form; the number of grid points is polynomial in these quantities and numerical 1/epsilon. Written rho heights are O(H+(DH/epsilon)log(1+8D/epsilon)) plus the explicitly charged rational-epsilon height contribution. Substituting rho into a degree-D metric and taking rational determinants retain polynomial heights with an absolute exponent on beta. Applying the inherited filtration cost at these inputs, a polynomial number of times, preserves its fixed exponent on the ORIGINAL input height. For constant epsilon the additional overhead is polynomial in the written bank parameters and original bits. No factor beta^N or beta^D is introduced.

The operation does not show that b_* is larger than the ambient determinant guarantee on any particular class, nor that high original minimum forces such an improvement. It supplies an input-dependent optimized certificate, which may be combined with separately priced readout only when its cap is adequate.

Prior operations are the Gaussian metric and evaluation bound in [SHARED_ODD_WITT_INTERPOLATION.md](SHARED_ODD_WITT_INTERPOLATION.md), Section 3, and the canonical-filtration evaluation lemma in [TRACE_BOUND_EXACT_SVP.md](../../TRACE_BOUND_EXACT_SVP.md#an-evaluation-lemma-for-the-canonical-filtration). The new parameter search does not alter their integral module, exact evaluation contract or original-word acquisition scope.

Review record: the complete working proof through (7), Sections 1–3 has all four full saved-copy reviews PASS. Full final repository-copy analytical reviews by root, proof auditor, Socratic peer and results auditor: all PASS. Mathematics and links are frozen.
