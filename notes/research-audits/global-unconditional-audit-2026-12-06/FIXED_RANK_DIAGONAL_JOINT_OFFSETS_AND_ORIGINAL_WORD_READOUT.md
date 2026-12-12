# Fixed-rank diagonal equations with simultaneous integer offsets

Analytical companion, 10 December 2026. Root proposed the diagonal fixed-rank extension of the frozen unary joint-offset theorem. This note proves acquisition, a common minimum-retaining reference, and complete original-word recovery CONDITIONAL on one valid nonzero homogeneous equation for every coordinate. It also records an auxiliary-only obstruction to a natural endpoint bank.

## 1. Actual source and one shared reference

Let K=Q(zeta_(2n)), n>=8 dyadic, R=O_K, and sigma(zeta)=zeta^5, with fixed field Q(i). Let L be a full R-lattice in K^r, supplied by an ordinary Z-basis; it need not be free over R. Its ordinary dimension is rn. Retain an arbitrary written positive rational original squared norm q with Gram G in that basis. Supply a rational B>0 containing an original shortest nonzero word, for example from a basis incumbent.

Choose written rational scalar readings ell:L tensor Q -> Q^k, positive rational M, nonzero gamma_j in K for 1<=j<=r, and b_ji in K. On the ACTUAL ordinary lattice Lhat=L direct-sum Z^k define

    X_j(x,t)=x_j,
    Y_j(x,t)=gamma_j sigma(x_j)+sum_i b_ji t_i,
    Qhat(x,t)=q(x)+M||t-ell(x)||_2^2,
    C=B+Mk/4,  N=rn+k.                                      (1)

All equations below use this SAME reference and the SAME auxiliary vector t. If E is the matrix of ell, the joint Gram is [[G+M E^t E,-M E^t],[-M E,M I_k]], with determinant M^k det G>0. This follows from the invertible rational map (x,t)->(x,t-E x). For every original q(x)<=B, nearest-integer rounding of each ell_i(x) supplies one t in Z^k with Qhat(x,t)<=C. Thus every original minimum in the cap has a joint lift. No t values are enumerated. If ell is integral on L, t=ell(x) is an exact zero-penalty lift. For k=0 omit the auxiliary block. For k>0, M=4B/k gives C=2B, but Section5 explains an important bank-specific obstruction to using this default blindly.

The joint source need not be an R-module, and Qhat need not be invariant under an input scalar action. Neither is required. Original-zero points (0,t) may lie in the reference; they are excluded only at original-word recovery. Different equations having separate existential lifts t_j would not suffice. A sufficient, explicitly used hypothesis is that every chosen equation vanishes at EVERY actual joint word satisfying (1).

## 2. Per-coordinate arithmetic and exact moments

For coordinate j choose a numerical degree h_j>=1 and nonempty selected exponents S_j subset {0,...,h_j}, with p_j=|S_j|. The columns are X_j^(h_j-a)Y_j^a, a in S_j. Their downward closure in TWO additive K-valued readings is the union of the corresponding rectangles. Its size is at most min(binomial(h_j+2,2),sum_(a in S_j)(h_j-a+1)(a+1)). The endpoint choice {0,h_j} has 2h_j+1 columns. Apply the published additive-translation acquisition to an ordinary basis of L direct-sum Z^k, project ACTUAL values to S_j, take their R-span, and then dualize. This acquires the complete coefficient lattice

    Gamma_j={c in K^(p_j):F_c(X_j(x,t),Y_j(x,t)) in R
                               for every (x,t) in Lhat}.     (2)

No projective-module decomposition of L, saturation of the value module, projection of a coefficient dual, or range enumeration of t is used. A written common denominator clears the readings; all column scalings are reversed exactly. The cost is polynomial in rn+k, numerical h_j, the written closure size and original input bit length, with a fixed exponent on the latter.

There is no nonzero formal homogeneous source identity in any such selected bank. Indeed, for F!=0, P(Z)=F(1,Z) is nonzero. On x_j!=0 a zero requires one of at most h_j K-roots lambda and the equation (gamma_j sigma-M_lambda)x_j+sum_i b_ji t_i=0. The homogeneous semilinear block on K has rational nullity at most2: it is invertible at lambda=0, and the ratio of two nonzero solutions at any other lambda is sigma-fixed. With the other r-1 coordinates free, each corresponding rational subspace has dimension at most (r-1)n+k+2<N. The subspace x_j=0 has dimension N-n. A finite union of proper rational subspaces cannot contain a full ordinary lattice spanning K^r direct-sum Q^k. Hence Gamma_j is full of projective R-rank p_j. This argument uses the full source, not an assumption that all original minima have every coordinate nonzero.

Let H_j be the normalized spherical mean of q0(F_c(X_j,Y_j)) on Qhat=C, where q0(z)=Tr_(K/Q)(z bar(z))/n is the OUTPUT field norm. Homogeneity and the preceding nonidentity argument make H_j positive. For a real Gaussian Z of covariance Ghat^-1,

    H_j(c)=C^(h_j) E[q0(F_c(Z))]
                 /[N(N+2)...(N+2h_j-2)].                    (3)

Each output pairing depends on at most four real linear forms, the real and imaginary parts of X_j and Y_j at that embedding. Equivalently use the four K-valued forms X_j,Y_j,bar(X_j),bar(Y_j), compute their covariances from the rational inverse joint Gram, and contract by a four-index Wick recurrence. Taking the field trace gives exact rational entries on the acquired Gamma_j basis in polynomial numerical h_j cost. No expansion into all N physical variables is required. The dimension in (3) is rn+k; the output trace denominator remains n.

The full degree-h_j homogeneous polynomial space gives the pointwise bound q0(F_c)<=kappa_j H_j(c) throughout the joint cap, with kappa_j=binomial(N+h_j-1,h_j). Multiplication of all coefficients by zeta preserves the FIELD OUTPUT norm pointwise, so each H_j is compatible with its coefficient scalar marking regardless of the joint source geometry. For example, the existing canonical-prefix theorem extracts a nonzero universally vanishing row whenever kappa_j nu_(j,1)^2<1, where nu_(j,1) is the first normalized covolume of (Gamma_j,H_j). The more restrictive whole-determinant test also suffices. These are separately priced selectors; this note does NOT prove that all r tests pass or that another selector supplies all the equations.

## 3. Root branches and the actual integer projection

Suppose now that for EVERY j one nonzero homogeneous field polynomial F_j of the declared degree has been obtained and vanishes on the common joint integer cap. Factor each nonzero P_j(Z)=F_j(1,Z) over K and retain all its K-roots, without repetition. A constant P_j contributes no ratio root. For each coordinate branch into either:

* the zero-coordinate condition x_j=0; or
* a retained root lambda_j and (gamma_j sigma-M_(lambda_j))x_j+sum_i b_ji t_i=0.

There are at most product_j(h_j+1) branches. The root branches may include x_j=0 and thereby overlap the zero branch; disjointness is unnecessary. In a zero-coordinate branch impose ONLY x_j=0. When the coefficient of Y_j^(h_j) is nonzero, the exact equation would additionally require Y_j=0, but omitting that condition is a deliberate enlargement of the recovery branch. When that coefficient vanishes, Y_j=0 would not follow at all. Thus these are not claimed to be an exact disjoint decomposition of the common equation zero set.

If a branch has a active coordinates, its diagonal semilinear equations, including x_j=0 on the inactive coordinates, have a homogeneous x-kernel of rational dimension at most2a. Adjoining the k free scalar parameters gives joint kernel dimension at most

    2a+k <= 2r+k.                                           (4)

This is simply the kernel bound for a block diagonal map plus a map with k-dimensional domain. It requires each gamma_j!=0. It is not a claim for an arbitrary coupled matrix of Galois operators; invertibility of the relevant active blocks would need a separate proof there.

For each branch, clear rational denominators, acquire the EXACT integer kernel in the written L direct-sum Z^k, project its generators to L, and compute their exact ordinary image by HNF. Call the resulting lattice L_branch. Do not replace this image by the original lattice intersected with the rational projected span. The actual image may have additional index constraints, and those constraints are retained. Its rank is at most2r+k, even for nonfree original L. Discard the zero image; otherwise solve exact SVP in L_branch with the ORIGINAL q, with all ties if required. Parameter-only solutions never become accepted original words.

## 4. Capture, costs and limits

For an original minimum x_* with q(x_*)<=B, Section1 supplies one t_* in the shared reference. All equations hold at this same pair. Select the zero branch for every zero coordinate of x_*, and its actual K-ratio for every nonzero coordinate. Then x_* belongs to the actual projected lattice of that branch. Original SVP there has grade at most q(x_*), and no nonzero word in any projected sublattice of L can have smaller original grade. Taking the least original grade over all branches therefore returns an original minimum.

The enlarged zero branches are safe for precisely this reason: they may add original words, but cannot add a nonzero word outside L or below its true minimum. It is likewise safe to drop the auxiliary cap when minimizing on an acquired image. Do not reject the result because an arbitrarily stored parameter lift misses Qhat<=C. The reader optimizes q, not Qhat, and neither a random root choice nor an inverse branch-count success penalty occurs.

All root-finding costs pay the numerical degrees h_j and coefficient heights. Every branch, failed root, zero image and exact integer normal form is charged. Each original solve has rank at most2r+k and cost 2^O((2r+k)^2) times a fixed polynomial in its written height under the inherited exact low-dimensional interface. For fixed r, k=O(log n), quasipolynomial numerical h_j and written input-derived portfolios, the branch count and acquisition/readout costs are general quasipolynomial in n. A primary coefficient selector additionally pays its actual rank p_j dependence; fixed p_j gives the intended small-rank case. All intermediate heights are polynomial in the displayed dimensions, numerical degrees and charged original bit heights. Bounded-error selector calls are amplified over the complete declared coordinate/branch portfolio; failures are reported rather than silently interpreted as equations.

No assertion is made that coordinatewise passing equations exist for every input, that all minimum coordinates are nonzero, or that a mixed nonhomogeneous field polynomial has this same reader. The result is a simultaneous conditional composition retaining the original field, module and objective.

## 5. Auxiliary-only obstruction and a rank-two repair of the bank

There is an elementary obstruction that is invisible if one reasons only about lifts of nonzero original words. Fix a coordinate j with some b_ji!=0. If M<=C, the actual joint source point x=0,t=e_i lies in the reference and has Y_j=b_ji. Therefore ANY field relation valid on the entire joint integer cap must have its top coefficient c_(h_j)=0, because evaluation there is c_(h_j) b_ji^(h_j)=0. A strict integer-valued norm certificate or a canonical-prefix zero certificate entails this same conclusion.

For the endpoint bank F_j=a X_j^(h_j)+b Y_j^(h_j), this forces b=0. If the reference also contains any actual word with x_j!=0, it forces a=0 as well. Thus no nonzero universally vanishing endpoint relation exists in this situation. In the unary minimum-retaining setting that nonzero-coordinate word is guaranteed. In fixed rank it is guaranteed only for coordinates actually present in some captured original word; a coordinate vanishing on the whole original cap is a distinct case. With the default M=4B/k,C=2B, the auxiliary-point condition holds for k>=2; for k>=4 it holds for every positive M because C=B+Mk/4. No claim is made about the complementary parameter regime.

For h>=2 a simple different rank-two bank is

    {X_j^h, X_j Y_j^(h-1)},
    F_j=X_j[a X_j^(h-1)+b Y_j^(h-1)].                        (5)

It vanishes automatically whenever x_j=0. Its downward closure has (h+1)+2h-2=3h-1 columns, and nonidentity on the full source still follows from Section2. For x_j!=0 the ratio polynomial is a+b Z^(h-1), with at most h-1 K-roots; the same reader applies. The optional torsion refinement bounds nonzero K-roots by gcd(h-1,2n) when both coefficients are nonzero, while numerical-degree root-finding remains charged. This removes the specific auxiliary-only obstruction without proving a passing norm, slope or coefficient-content inequality. Any chosen bank whose every column contains X_j has the same automatic vanishing on the zero-coordinate locus, with its actual closure size paid separately.

## 6. Dependencies and attribution

The direct parent is the frozen unary composition [joint integer offsets and perturbed binary equation readout](JOINT_INTEGER_OFFSETS_AND_PERTURBED_BINARY_EQUATION_READOUT.md), SHA256 `fe26016f1a70830db8927da9825a4f602abe8128816e57d9310d52b9d88c8e43`, whose complete saved body was freshly reread for this extension. Its acquisition, four-form moments, canonical-prefix selector and original-metric projection reader are retained. The published [ADDITIVE_TRANSLATION_POLYNOMIAL_VALUE_ACQUISITION](ADDITIVE_TRANSLATION_POLYNOMIAL_VALUE_ACQUISITION.md), SHA256 `1a5e2c5077ecf398fe552067ff15f17c2377adc7e68ec3b6b49ecee2112d3811`, was freshly reread in full; its theorem applies to the actual ordinary source here. The earlier affine-bank and sparse-bank compositions, SHA256 `d804fb9599a123b1bf382330a096f78bb21cf4b9ea37ce7d55871644079e962a` and `14eca9b96a5cdcda064cd8de7faeb3e212d523662a8288cd4f0e4f06f6b636f6`, retain their own FULL reviews. The root-count refinement is the separately reviewed power/torsion note, SHA256 `f336ee141aecd04a6dd0d7ce7988cd9deb05bd908ac65a424f4b0bd4c2b57c34`.

Unknown integer lifts, exact projection and original-metric minimization are inherited operations, with the rational-progression and graph-price prior credit recorded in the unary parent. The additions here are the diagonal fixed-rank branch composition, the shared-reference guard, the enlarged-zero-branch proof, and the explicit auxiliary-only test with replacement bank.

Related bundled sources: [affine reading slices and perturbed semilinear binary banks](AFFINE_READING_SLICES_AND_PERTURBED_SEMILINEAR_BINARY_BANKS.md), [sparse high degree perturbed binary banks](SPARSE_HIGH_DEGREE_PERTURBED_BINARY_BANKS.md), [sparse binary power ideals and torsion root refinements](SPARSE_BINARY_POWER_IDEALS_AND_TORSION_ROOT_REFINEMENTS.md).

Provenance: the reviewed private precursor has SHA256 `30eb01489eda857ac267ae5e09f2cdf4cbbe0081297307be7a1aab4b1b9d8955`. This repository copy changes only publication metadata and citations. Hashes attached to private predecessors identify those reviewed snapshots; linked repository copies may include their recorded metadata or scope clarifications.
