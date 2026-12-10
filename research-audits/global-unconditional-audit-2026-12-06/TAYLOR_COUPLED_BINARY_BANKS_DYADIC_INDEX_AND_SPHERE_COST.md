# Taylor-coupled binary banks: exact arithmetic and its sphere price

Analytical control, 10 December 2026. Root proposed fixing the first few pi-adic power coordinates by an integral low-rank perturbation of sigma. The proof auditor verifies the exact source arithmetic, a uniform upper bound on its dyadic division, and the corresponding original-metric cost. The final sphere comparison uses the peer's residual-variance and finite-index arguments, reproduced in the required baseline form. This is a scoped calculation for one explicit bank, not a general equation impossibility.

## 1. The written integral map and its local depth

Let n=2^d>=16, K=Q(zeta_(2n)), R=Z[zeta], pi=1-zeta, sigma(zeta)=zeta^5, m=n/2 and h=m+1. Use q0(z)=Tr_(K/Q)(z bar(z))/n. Fix 1<=s<=n/8. The ordered powers 1,pi,...,pi^(n-1) form an INTEGRAL Z-basis of R: their change from the zeta power basis is triangular with diagonal entries +/-1. Write x=sum_(a=0)^(n-1)c_a(x) pi^a and define

    A_s x=sigma(x)+sum_(a=1)^s c_a(x)[pi^a-sigma(pi^a)].      (1)

Thus A_s fixes pi^a for 0<=a<=s and agrees with sigma on the remaining basis powers. It is a written integral Q-linear map, with rank_Q(A_s-sigma)<=s. No shortest word is supplied. The output correction coefficients are integral field elements, generally NOT root units.

Normalize the dyadic valuation by v(pi)=1, so v(2)=n. Put u=sigma(pi)/pi. Then v(u-1)=3, because u-1=zeta(1+zeta)(1+zeta^2). For every integer a>=1, v(u^a-1)>=3, with equality when a is odd. For even a, the lower bound improves to6; this follows by first squaring u, since3<n, and then taking another integral power. Consequently

    (A_s-Id)R subset pi^(s+4)R_2.                           (2)

More exactly its local image ideal is pi^(a_0+3)R_2, where a_0 is the least odd integer greater than s. Indeed a_0<=s+2<n, its basis difference attains that valuation, and a=s+1, if even, has valuation at least s+7. All later basis differences have valuation at least a_0+3. Reduction of high powers of zeta cannot invalidate these valuation statements in the actual field.

The map also preserves the valuation of EVERY nonzero x in R_2. In the pi-basis, the valuations a+n v_2(c_a) of its nonzero summands are distinct modulo n, hence have a unique minimum. Replacing each pi^a by itself or sigma(pi^a) preserves these summand valuations and therefore preserves their minimum. This observation controls nonunit source words as well as units.

## 2. Complete value lattice and the upper dyadic index

For the repaired columns x^h and x(A_s x)^m define the actual difference ideal

    D_s=span_R{ x[(A_s x)^m-x^m]:x in R }.

Sections2-3 prove that, for an integer v_s,

    D_s=pi^(v_s)R,
    2n+1<=v_s<n ceil(log_2(s+7)).                            (3)

For the lower dyadic bound, the argument is included explicitly. If e=v(x)>=4, valuation preservation gives both terms valuation he>=2n+4. In all other cases, (A_sx-x)/x has valuation at least3: each nonzero basis difference has valuation at least its original summand valuation plus3. For e=0, (2) even gives valuation at least s+4>=5. A unit ratio in1+pi^4 becomes1 modulo2 after m/2 powers; its next square has difference4z(z+1), divisible by4pi. For e=1,2,3, successive squaring of a ratio in1+pi^3 gives an m-th-power difference of valuation at least3m. Adding the valuation he gives at least h+3m=2n+1. These are the same elementary local power bounds as in the preceding one-reading control; they do not use a global source element outside R.

For an upper bound choose an odd integer a with s<a<=s+4 such that t_0=a+3 is NOT a power of two. There are two odd choices in this interval; their t_0 values differ by2 and are at least6, so they cannot both be powers of two. Also a<n. The ACTUAL unit word x=1+pi^a satisfies A_sx=sigma(x), because its nonconstant pi-coordinate is above s. Its ratio obeys

    v(sigma(x)/x-1)=a+3=t_0.

Let l=ceil(log_2 t_0). Here t_0<n and t_0 is not a power of two. On squaring a unit whose difference from1 has valuation w, the new valuation is exactly2w for w<n and exactly n+w for w>n. Only w=n permits extra cancellation. This equality case never occurs in the present sequence. After the log_2(m)=d-1 squarings that produce the m-th power, its exact final valuation is

    w=n(l-2)+2^(d-l+1)t_0<n l<=n ceil(log_2(s+7)).           (4)

Indeed the first term exceeding n is 2^(d-l+1)t_0, strictly between n and2n, after which each remaining squaring adds n. Since x is a unit, its actual difference has the same valuation w. Thus v_s<=w and the upper bound in (3) holds. Formula (4) is a proof using one explicitly written word, not a numerical experiment or an asserted exact formula for v_s.

As A_s(1)=1, the complete R-value module and coefficient lattice are

    V_s=R(1,1)+(0,D_s),
    Gamma_s={ (c_0,c_1):c_0+c_1 in R, c_1 in D_s^-1 },
    J_s=[Gamma_s:R^2]=2^(v_s)
             <=2^[n ceil(log_2(s+7))].                     (5)

This follows by subtracting x^h times the actual value (1,1), as before. No saturation or replacement by a natural coefficient lattice occurs. The exact integer v_s and actual module are acquired by the existing two-reading translation theorem if desired; the explicit upper bound suffices below.

## 3. All odd primes give unit differences

Fix an odd prime p and a place P above it. Let f be its residue degree. The dyadic Galois group has exponent m, so f<=m and f divides m. On R/pR, the conditions c_1=...=c_s=0 define a subspace V of dimension n-s over F_p. For residues in V one has A_sx=sigma(x). A prescribed tuple in V always lifts to an actual element of R; only these congruences modulo p are needed.

If f<m, then f<=n/4. The place cannot be fixed by sigma, since a decomposition group containing sigma has order m. The subspace V contains

    W=pi^(s+1){polynomials in pi of degree<n-s-1}.

The two distinct residue factors for P and sigma^-1(P) have coprime degree-f minimal polynomials in pi. Since pi is a unit at odd primes and 2f<=n-s-1, ordinary polynomial CRT in degree below2f gives an element of W with x_P=1 and x_(sigma^-1 P)=0. Then sigma(x)_P=0 and the difference is -1 at P. This is exact interpolation; no entire residue field is scanned by the acquisition algorithm.

It remains to handle f=m, when there are exactly two residue fields F_(p^m). In the full n-dimensional residue source, x_P=0 has codimension m. For each of the at most m roots lambda of lambda^m=1 in F_(p^m), the relation sigma(x)_P=lambda x_P has codimension at least m-1. If sigma exchanges the two places, that map is surjective onto F_(p^m), of rank m. If sigma fixes P, it generates the local Galois group, and the kernel on that component has dimension at most1 over F_p, by taking ratios of nonzero solutions. Restricting any such map to the codimension-s space V decreases its rank by at most s.

Consequently the fraction of V excluded by x_P=0 or one of these ratio equations is at most

    p^[-(m-s)]+m p^[-(m-1-s)]
       <=(m+1)p^[-(m-1-s)]<1.                              (6)

For the final strict inequality, s<=m/4 and m>=8 imply m-1-s>=m/2, while 3^(m/2)>m+1 and p>=3. Thus some ACTUAL residue in V has x_P nonzero and sigma(x)_P^m!=x_P^m, giving a unit difference. This handles both possible actions on the two places, including all small odd primes. It proves D_s is a unit ideal at every odd place. With the dyadic proof, this completes (3).

## 4. The original-metric cost of the readings

If x=sum_j z_j zeta^j, the inverse triangular change gives

    c_a(x)=(-1)^a sum_(j=a)^(n-1) binom(j,a) z_j.

Thus the Euclidean norm of its row in the original q0 chart is at most sqrt(n) binom(n-1,a)<=n^(a+1/2). The coefficient vector b_a=pi^a-sigma(pi^a) has q0 norm at most2^(a+1), using the binomial coefficients of pi^a and the q0-isometry sigma. In particular

    ||A_s-sigma||_(q0,op)
           <=s 2^(s+1) n^(s+1/2).                         (7)

Every matrix entry has O(s log(2n)+log(s+1)) bits. For s=O(log n) the numerical operator bound is quasipolynomial, not a dimension-independent small perturbation. For a different original positive Gram G, transport costs its actual condition: one valid bound is sqrt(lambda_max(G)/lambda_min(G)) times (7). No free metric normalization is inferred from the small rational rank. The exact four-form sphere moments are still acquired from G^-1 and the written A_s with polynomial numerical-degree and written-height cost; no expansion in all physical monomials is necessary.

The bank has h=m+1, two R-columns and downward closure3h-1. The complete graph arithmetic, its exact rational Gram and J_s are acquired in polynomial numerical n and original written bits. A nonzero binary equation has at most m field ratios and the original semilinear reader has rank at most s+2 per root. That reader has the inherited quasipolynomial bound when s=O(log n); no such dimension bound is claimed for every s<=n/8. The arithmetic bound (3) itself holds on the entire stated range.

## 5. The declared full-sphere gate still fails at high normalized cap

Retain the ACTUAL source R and any original positive invariant metric q_alpha(x)=av(alpha x bar(x)), with g=N(alpha)^(1/n) and beta=B/g. Let H_A be the normalized mean of q0(c_0 x^h+c_1 x(A_sx)^m) on q_alpha=B. Use the declared full-sphere evaluation factor kappa_n=binomial(n+h-1,h). The finite-index argument and the residual-variance proof apply here with the VALID baseline R^2, even though the integral b_a in (1) are not root units. We spell out that distinction.

For T=A_s-sigma, write each integral reading c_a(x)=av(d_a x) with d_a in R. In T=sum_tau t_tau tau, one has n t_tau=sum_a b_a tau(d_a) in R. T has rank at most s and is nonzero. Its split matrix has as many nonzeros in each row and column as there are nonzero t_tau. A spanning set of at most s columns therefore forces at least ceil(n/s) such coefficients. Remove the positions {id,bar,sigma}; at least s_0=ceil(n/s)-3>=n/(2s) remain, since n>=8s. Each remaining coefficient has absolute field norm at least n^(-n). Regression of (A_sx)_eta off the real pair generated by x_eta therefore leaves independent Gaussian residual variance r_eta with geometric mean at least s_0/(ng), by generalized Holder. These steps do not assume that an individual embedding coefficient is bounded below.

The highest residual-Hermite component of x(A_sx)^m is orthogonal to x^h. With the baseline coefficient lattice R^2, the same rank-one and Schur determinant calculation gives

    kappa_n nu_1(R^2,H_A)^2 >= L,
    L=[n/(2h)] beta [beta/(4s)]^m.                          (8)

Only integrality of b_a and the baseline ideal norm1 are used here; the joint-source difference ideal for root-unit offsets is NOT imported for these b_a. Positivity and nonidentity hold because every A_s-lambda has rational kernel dimension at most s+2<n. This also justifies the complete field-ratio reader mentioned above.

For any R-rank-t submodule of Gamma_s, its intersection with R^2 has index at most J_s. Normalized squared covolume changes by that index to the power2/(nt). The first canonical term is R-stable under output multiplication by zeta, so t is1 or2. Hence (5) and (8) imply

    kappa_n nu_1(Gamma_s,H_A)^2
       >= L J_s^(-2/n) >= L/[4(s+7)^2].                    (9)

If beta>=8s, then L>=4s 2^m. Since s>=1 and s<=m/4,

    L/[4(s+7)^2] >= 2^m/(64s) >=2^m/(16m)>1

for m>=8. Thus the specified first-slope gate, and its whole-determinant sufficient version, fail at this normalized cap even after acquiring the COMPLETE graph coefficient lattice. The test beta>=8s is exact using written nth powers. This does not exclude a sharper bank-specific evaluation factor, another reference, a different bank or another equation method.

## 6. Attribution and exact scope

Root supplied the Taylor family, the local upper-witness strategy and the high-cap comparison; the proof auditor checked the source interpolation, dyadic recurrence and metric price. The direct-sphere residual and finite-index argument is the Socratic peer's separately frozen [graph source coefficient index and direct sphere slope threshold](GRAPH_SOURCE_COEFFICIENT_INDEX_AND_DIRECT_SPHERE_SLOPE_THRESHOLD.md), SHA256 `b417dac80f3ea7b44299aa7e3256c9c7d088479ad65a531206eb5b983739cc9b`, freshly read in full. Sections4-5 above reproduce the required specialization to integral nonunit b_a and the baseline R^2, rather than invoking its root-unit joint-arithmetic hypothesis. Its predecessor [integral reading graphs and joint coefficient slope bound](INTEGRAL_READING_GRAPHS_AND_JOINT_COEFFICIENT_SLOPE_BOUND.md), SHA256 `76379aba7a7f52820eaa57f9568de04a7c889eebe65d1d330f8d342541e678ab`, has the retained FULL body plus sole trace-dual clarification review.

The preceding explicit one-reading value-ideal control is [integral reading coupling and an exact dyadic binary value ideal](INTEGRAL_READING_COUPLING_AND_AN_EXACT_DYADIC_BINARY_VALUE_IDEAL.md), SHA256 `eedf66b4ff00192746893deaf0f89e80c38f284edfea1b630a628740843d3483`, fully reviewed; its elementary valuation and actual value-module pattern are reused with new bounds. Complete value acquisition and original readout retain [ADDITIVE_TRANSLATION_POLYNOMIAL_VALUE_ACQUISITION](ADDITIVE_TRANSLATION_POLYNOMIAL_VALUE_ACQUISITION.md) and the affine/perturbed-semilinear composition, with their original-height and numerical-degree charges.

The arithmetic calculation is positive and exact: the map, module and dyadic index are acquired on the original source, with no supplied winner and no saturation. The comparison shows that this particular low-rank Taylor correction does not make the DECLARED full-sphere gate pass in the stated high-cap range. It is neither a new minimum family nor an unrestricted quantum lower bound.

Related bundled sources: [affine reading slices and perturbed semilinear binary banks](AFFINE_READING_SLICES_AND_PERTURBED_SEMILINEAR_BINARY_BANKS.md).

Provenance: the reviewed private precursor has SHA256 `da63181ccabb7c3acab542d20e9bb805d69e399f25a5d46ab1f4111cee746390`. This repository copy changes only publication metadata and citations. Hashes attached to private predecessors identify those reviewed snapshots; linked repository copies may include their recorded metadata or scope clarifications.
