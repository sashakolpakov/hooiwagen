# One normalized native cover and certified radius optimization

Constructive corollary, 10 December 2026. This removes numerical grade enumeration from the native homogeneous tensor processor. One acquired cap-one graph and one fixed actual value lattice serve every radius. A bounded convex search acquires a certified rational radius to a written logarithmic accuracy, together with its retaining metric and original reader. The optimization is complete for a declared weight box and positive covolume margin. It does not assert that the certified radius reaches the original minimum on every input. No mathematical execution or numerical replay is used.

## 1. Freeze the source arithmetic and normalize once

Use the fixed-native-rank Hermitian source and field packing of the pinned native companion. The actual original source L, metric q, map y=d sum eta^j x_j, degree-h homogeneous binary tensor, whole-source R'-value lattice Gamma and any actual projected Gamma_b are fixed throughout. Write n'=2m' for the packed field degree and P for the chosen full or block R'-rank. All tensor coordinates have the SAME homogeneous degree h>=1. A grade-dependent coefficient image or value container is not silently kept fixed as the radius changes.

Construct the native graph at cap B=1. Thus acquire the rational local matrices C_a with (1/2)I<=C_a^(-*)H_a C_a^(-1)<=2I, choose one dyadic rational s0 with 2m<=s0^2<=8m, and use t_a=C_a x_a/s0. The exact scores are

    e_a(t)=(s0^2/m)t*C_a^(-*)H_a C_a^(-1)t,
    sum_a e_a(t_a)=q(x),       I<=e_a<=16I.                  (1)

Choose and charge numerical grid/score parameters and local maximization precision exactly as in the native theorem. Its cyclic graph, including the r' subedges per base edge, covers the ENTIRE real cap q<=1. Edge bounds a_e,b_e are rational upper bounds on the fixed projector's parallel/perpendicular tensor energies at that normalized cap. Its actual value lattice remains that of the original unscaled source; the real normalization does not change the lattice.

For an original word x with q(x)<=B, the real vector x/sqrt(B) lies in q<=1. The packing is linear and the tensor degree is h, so each squared local tag energy at x is B^h times the energy at the normalized real vector. Every path has m' local-energy factors. Hence the same graph certifies the cap q<=B by multiplying its path products by B^(h m'). This uses homogeneity, not a claim that x/sqrt(B) is an original lattice word.

## 2. A jointly convex radius-and-weight problem

For the graph's fixed site projectors use the log-weight variables z=(x_sigma,y_sigma) of the profile optimizer, and write

    f0(z)=max_paths sum_(e at sigma) log(a_e exp(-x_sigma)
                                             +b_e exp(-y_sigma)),
    D(z)=log D0-sum_sigma[r_sigma x_sigma+(P-r_sigma)y_sigma],
    s=h m'.

Here D0 is the ACTUAL baseline covolume, including the projected value index. Zero-product paths are handled as in the optimizer. With rho=log B the retaining constraint becomes

    f0(z)+s rho<=0,                   D(z)>0.                 (2)

The left side of the first inequality is jointly convex in z,rho, and D is affine. The score graph and all polynomial edge bounds are independent of rho. Dense original heights appear only in the acquired data, not in a numerical scan of B.

Supply rational L>=1, 0<gamma<=1, a finite rational interval [rho_lo,rho_hi], and logarithmic accuracy 0<epsilon<=1. Define the stricter comparison class

    z in [-L,L]^(2m'), rho in [rho_lo,rho_hi],
    f0(z)+s rho<=0,       D(z)>=gamma.                        (3)

If this class is nonempty, its largest rho, denoted rho_*, is attained. Compactness of the box and continuity give attainment; if every path is automatically zero, only the affine determinant constraint remains. The algorithm below returns a valid metric and rational B with log B>=rho_*-epsilon. Its output may lie outside the stricter class because the robust solver permits a slightly enlarged weight box and a smaller positive determinant gap. This does not invalidate the comparison guarantee. No exact symbolic maximizer of the generally transcendental problem is claimed.

## 3. A complete monotone search using the existing robust solver

For a fixed rational query rho, run the profile-metric optimizer with f0 replaced by f0+s rho. This is an EXACT rational additive offset to its log objective. All weight gradients, longest-path recurrences, inscribed-ball bounds and rational central cuts are unchanged. In particular, a witness z in the original box with f0(z)+s rho<=0 and D(z)>=gamma guarantees success. The common upward weight shift still lowers the left side by m' times that shift and costs m'P times it in D.

On success, retain the rational query z and the rounded exact field-Hermitian metric supplied by that proof. Before the final field rounding its true values satisfy

    f0(z)+s rho<=-gamma/(32P),        D(z)>=gamma/8.           (4)

The field rounding decreases each local metric and costs at most gamma/32 in log covolume. The result therefore remains product-retaining at B=exp(rho), with positive full covolume. A failure rules out every witness in the stricter class at that query. The routine need not prove infeasibility outside its declared box or at a smaller determinant margin.

First query rho_lo. If it fails, (3) is empty: feasibility at any larger radius would imply feasibility at rho_lo. Otherwise save its successful metric and bisect the remaining radius interval. On each successful midpoint move the saved lower endpoint upward; on failure move the upper endpoint downward. Stop when the interval width is at most epsilon/2, keeping the last successful metric. The number of calls is O(1+log_2^+((rho_hi-rho_lo)/epsilon)); a zero-width interval needs just the first call.

Here is the comparison invariant, including the robust solver's extra successes. A failed query proves that the stricter optimum is below that query, so the upper endpoint remains at least rho_*. A successful query supplies a genuinely valid certificate whether or not it belongs to the stricter class. Thus the saved lower endpoint is within epsilon/2 of rho_* when the loop stops, or already exceeds it. Extra successes cannot spoil this lower guarantee. If (3) is empty the algorithm may still return a valid certificate, but none is promised. All failures are fully priced and are not global-SVP failure claims.

## 4. Rational radius, finite certificates and binary height

Let rho be the final successful rational query. Using certified range reduction and exponential intervals, compute positive rationals b_lower<=exp(rho)<=b_upper with b_upper/b_lower<=1+epsilon/4. Set B=b_lower. Then

    rho-epsilon/2<=log B<=rho,
    log B>=rho_*-epsilon   whenever (3) is nonempty.          (5)

This downward rounding preserves retention. It costs polynomial time and output bits in the NUMERICAL bound max(1,|rho_lo|,|rho_hi|), the written query height and log(1/epsilon). The exponential/log primitives and interval certificates are exactly those already charged in the profile optimizer. A polynomial dependence only on the logarithm of that log-radius bound is not claimed: the rational radius itself can need that many bits.

The final retention certificate can avoid logarithms. Approximate each exp(-x_sigma),exp(-y_sigma) from above by positive rationals U_sigma,V_sigma with enough relative slack to preserve (4). The longest-PRODUCT dynamic program computes the exact rational maximum of the products of a_e U_sigma+b_e V_sigma. Verify

    B^(h m') max_paths product_e(a_e U_sigma+b_e V_sigma)<1,  (6)

and that the exact ordinary Gram determinant of the rounded metric is greater than one. The rounding certificate bounds the final local metric by the pre-rounding one. This gives a finite checkable metric/radius object on the actual value lattice. All exponentiation in (6) is charged in numerical h,m' and the written bits of B, not its numerical magnitude. No physical state, count, normalized sampling probability or grade-membership oracle is required.

A bounded log interval can itself be acquired from the original input without a supplied grade. Let G be the positive rational ordinary Gram in the actual source basis, of ordinary rank N. Set

    b_low=det(G)/(tr G)^(N-1),   b_inc=min_i G_ii.

Every nonzero source word has q>=b_low, and an actual basis word has grade b_inc. Thus b_low<=mu(L)<=b_inc. Both rational bounds have polynomial original written height. Choose an integer R larger than 2 plus the sum of their numerator and denominator bit lengths. Then exp(-R)<b_low<=mu(L)<=b_inc<exp(R), so [-R,R] is an acquired log interval. Its NUMERICAL size is polynomial in original dimension and bit height. An optimizer may need different weight-box or determinant-margin parameters, which remain separately charged.

If desired, test the known rational incumbent b_inc directly as an additional classical metric query: multiply each normalized edge bound by b_inc^h and use the original robust optimizer. This costs one extra call at written rational data and avoids losing an exact incumbent endpoint to downward radius rounding. It does not presume that its sufficient gate passes.

## 5. Original minimum recovery and the precise gap promise

After the metric/radius search, apply the inherited canonical-filtration and binary-reader processor once to the final metric. Its full covolume is greater than one, so the retaining prefix is proper. Its nonzero homogeneous annihilator vanishes on EVERY original word with q<=B. Process all field roots and all exact original rank-at-most-two sections and compare their nonzero minima in the original metric.

There is an observable acceptance condition: if any returned original word has grade <=B, then mu(L)<=B. Retention captures an original minimum, so the least returned original word is a true minimum on the inherited successful-completeness event. This does not require knowing mu in advance or reaching the written incumbent. If all complete reader outputs are absent or above B, there is no nonzero source word in that cap on the same event. Quantum recognized failures and any inherited completeness budgets are handled exactly as in the predecessor; metric-search failures have the narrower meaning stated above.

For an a priori guarantee without knowing the first grade, suppose (3) contains a certificate at a radius B_* with log(B_*) in the stated interval, and B_*>mu(L). If a written rational Delta>0 satisfies log(B_*/mu)>=Delta, choose epsilon<Delta. Equation (5) then gives B>mu and hence exact recovery. Equivalently, if B_*>=(1+delta)mu with written 0<delta<=1, epsilon<=delta/4 suffices, since log(1+delta)>=delta/2. Only log(1/delta) precision/search dependence is added. The existence of this metric and gap is a substantive promise, not a conclusion from triangulation or module rank.

All graph acquisition is performed once. The classical optimization costs its polynomial data/precision budget times the logarithmic number of radius queries. The final quantum and original-reader costs are unchanged: small symmetry-block rank gives the inherited quasipolynomial canonical call, and all at-most-h field roots and original intersections are paid. For fixed native rank, a quasipolynomial NUMERICAL graph/degree/weight-box portfolio, the acquired polynomial-numerical log interval above, and charged accuracy/margin bit lengths retain the predecessor's fixed polynomial exponent on original height and general quasipolynomial regime. Arbitrary supplied log intervals and weight boxes retain their numerical price. No numerical first-grade loop and no re-acquisition of a grade-dependent module is part of this theorem.

## 6. Exact scope and inherited proofs

Root proposed normalized cap-one acquisition and joint log-radius optimization. The proof auditor supplies the monotone robust-search comparison, rational radius certificate and original-input log interval. This is separate from the frozen cover and metric proofs and changes none of their files.

The native source is [native Hermitian cap supplier](NATIVE_HERMITIAN_CAPS_AND_CYCLIC_PROFILE_DAG_ACQUISITION.md) (reviewed private source), SHA256 112c34a94fe082e11583815599e10e6e3b500036f90b4d9ccbf60407e8fd78e7, reviewed through its complete fd88f77d body and sole 858a7523 refinement delta. The robust optimizer is [profile-DAG metric optimizer](PROFILE_DAG_METRIC_OPTIMIZATION_AND_EXACT_TENSOR_EQUATIONS.md) (reviewed private source), SHA256 a88129d79487c79bd42be9d4b01c601894cb9dd1a8c21f78f6aa3ae99fbb54d1, freshly FULL-reviewed with its complete operative ellipsoid source this turn. The basic cyclic source is [cyclic profile supplier](CYCLIC_EMBEDDING_GRIDS_AND_ACQUIRED_PROFILE_COVERS.md) (reviewed private source), SHA256 51885d38c2d67e7a7492b8b33ef2dc70913644fe51dc2941e1b80a0c10a6f879, freshly FULL-reviewed. Their actual value acquisition, field packing, canonical prefix, original reader, interval arithmetic and fixed-dimensional real-algebraic contracts retain the exact source-review scope recorded there. No new primary algorithm or uniform passing theorem is imported.

Reviewed private source: SHA256 `748cd0159bd742569345e68b2f85d4fba6e05ad39902820396f8dc4b8c434119`. This repository copy changes only publication metadata and citations. Historical private hashes identify the reviewed source bodies; linked published copies retain their recorded proof scope.
