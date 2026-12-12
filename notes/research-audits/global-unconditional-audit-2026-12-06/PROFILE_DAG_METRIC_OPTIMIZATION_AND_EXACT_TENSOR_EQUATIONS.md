# Acquiring tensor metrics jointly from a compressed profile cover

Constructive composition, 10 December 2026. A finite profile DAG and certified local tensor-energy bounds are input. This note acquires the site weights by a bounded, robust convex search, then constructs one exact rational marked metric and its original-word equation. It does not enumerate profile paths and does not presume that a minimum-covering graph is available on every input. No mathematical program, experiment, test or numerical replay is used.

## 1. Exact arithmetic and the fixed local data

Let K=Q(zeta_(2n)), n=2m>=8 dyadic, R=Z[zeta], and let Gamma be an ACTUALLY acquired full-rank R-value module in Lambda=R^P. In the binary applications Gamma is the whole-source value span, or an actual projected block from the frozen symmetry companion. Its source acquisition, ordinary HNF basis and output scalar mark are retained. A separately acquired finite-source value module is allowed only with its full acquisition price; deficient K-rank already gives a nonzero equation and is handled first.

Use a fixed positive rational diagonal local baseline matrix G0, with entries at least one. The binary orbit-SUM choice has entries binom(h,j), either all j or the selected block indices. Acquire the exact ordinary baseline covolume D0=det(Gamma,G0). For these applications D0=I C^m, where I=[Lambda:Gamma] and C is the product of the selected binomial weights. In particular the actual index is retained. More generally log D0 can be evaluated from one-half the logarithm of the exact rational ordinary Gram determinant.

At every complex representative sigma fixing Q(i), supply ONE FIXED G0-orthogonal projector Pi_sigma on C^P, of rank r_sigma. Its entries may be rational Gaussian numbers; projectors derived by exact algebraic arithmetic are also allowed with their degrees, heights and approximation cost charged. Thus Pi_sigma^2=Pi_sigma and G0 Pi_sigma=Pi_sigma* G0 are verified. Different sites may have different planes and ranks. All edges at the same site must use this SAME projector. Path-dependent planes cannot be silently assigned one metric. No descent of the Pi_sigma to a single K-section is assumed.

Supply a finite layered DAG with m edge layers, each accepting path using one edge at each site in a fixed order. For every edge e at site sigma supply rational a_e,b_e>=0. Its certified meaning is that a represented original word, whose tensor has local value z_sigma, satisfies

    ||Pi_sigma z_sigma||_G0^2<=a_e,
    ||(1-Pi_sigma)z_sigma||_G0^2<=b_e.                       (1)

Every protected original word must have at least one accepting path satisfying these bounds at all sites. The graph may cover extra profiles. It may express adjacency, a shared amplitude cell, score states or other actual source restrictions, but all of those assertions must be justified by its construction. Graph vertices alone are not a proof of physical coverage. Bounds on semialgebraic cells can be supplied with exact certificates or computed by a separately priced fixed-dimensional maximization. The optimization below uses their actual rational values and charges the graph's full size and height.

A path containing an edge with a_e=b_e=0 has product bound zero and imposes no weight constraint. Remove such edges when maximizing the products of the other paths; all removed paths are automatically safe. If no paths remain, set f=-infinity below: retention is vacuous for this optimization and any later claim of a nonzero protected tensor must still meet (1).

## 2. Convex weights and longest-path separation

For each site use real variables x_sigma,y_sigma and the local positive metric

    M_sigma=G0[exp(-x_sigma) Pi_sigma
                         +exp(-y_sigma)(1-Pi_sigma)].

The variables equal log(2u_sigma),log(2v_sigma) in the earlier notation. The edge log-energy and maximum path log-energy are

    ell_e(z)=log(a_e exp(-x_sigma)+b_e exp(-y_sigma)),
    f(z)=max_(accepting paths p) sum_(e in p) ell_e(z).      (2)

Every ell_e is convex. Its two gradient entries are in [-1,0], sum to -1, and have Euclidean norm at most one. Since a path uses each site once, its gradient has norm at most sqrt(m); f has the same Lipschitz bound. The longest-path recurrence evaluates this maximum in real arithmetic. Its implementation uses certified edge approximations and returns an approximation to f and a near-maximizing path using polynomial work in the graph size, without enumerating its paths. That path supplies an approximate supporting gradient of controlled error.

The exact ideal log-covolume is the affine function

    D(z)=log D0-sum_sigma[r_sigma x_sigma+(P-r_sigma)y_sigma]. (3)

Its gradient has norm at most P sqrt(m). Thus f(z)<=0 proves product-energy retention for every represented target, while D(z)>0 proves full covolume greater than one. For a length-m cyclic graph, fix each allowed start vertex, run the layered dynamic program requiring return to that vertex, and maximize over starts. This adds a polynomial factor in the written vertex count, not an enumeration of closed paths.

## 3. A complete bounded-margin search and its bit cost

Supply a rational box parameter L>=1 and a rational gap 0<gamma<=1. The promised success condition is the EXISTENCE of z0 in [-L,L]^(2m) with f(z0)<=0 and D(z0)>=gamma. No witness z0 is input. There is a deterministic algorithm that finds a metric certificate if this condition holds. It may also succeed outside this promised set; otherwise it reports failure for this declared box/gap. Work is polynomial in numerical ceil(L), m,P, graph size, written source/projector/edge heights and log(1/gamma). Numerical L is charged: writing exp(L) can require Theta(L) bits, so a mere polynomial dependence on log L is not claimed.

Here is the explicit robust-feasibility argument. Put dvar=2m and alpha=gamma/(4mP). Adding alpha to all coordinates reduces f by m alpha and D by mP alpha. A promised witness therefore moves inside the enlarged box [-L-1,L+1]^(2m) with f<=-gamma/(4P) and D>=3gamma/4. The closed convex inner body

    K_inner={z in enlarged box:
                  f(z)<=-gamma/(8P), D(z)>=gamma/2}        (4)

contains a Euclidean ball of radius rho=gamma/(32mP), by the preceding Lipschitz bounds. A rational outer ball of radius Rbox=2m(L+2) contains it. These are quantitative promises derived from the original box/gap, not a supplied feasible point.

At a rational query, first separate from the enlarged box if necessary. Evaluate f and D with certified absolute error at most gamma/(512P). If the approximations satisfy f_hat<=-gamma/(16P) and D_hat>=gamma/4, return that query. Its TRUE values obey f<=-gamma/(32P) and D>=gamma/8. Otherwise a selected near-maximal path or the affine determinant constraint separates the query from K_inner by a gap at least a fixed positive multiple of gamma/P. Approximate the path gradient sufficiently that its error times 2Rbox is below half that gap, then normalize the rational normal. This gives a rational central cut containing K_inner. No exact sign test at a transcendental zero or exact comparison of equal path weights is required.

Run the standard rounded central-cut ellipsoid updates. Stop externally on the preceding successful query; this is not a false assertion that the accepted point belongs to K_inner. Every cut actually supplied to the routine is valid for K_inner. If no query succeeds, after a polynomial number of updates the enclosing volume is below (rho/(2dvar))^dvar. That contradicts the inscribed ball whenever the promised box/gap witness exists. The imported rational routine uses a fixed polynomial number of updates in dvar, log Rbox and dvar log(2dvar/rho), with polynomial-bit centers, matrices and cut normals. Thus unsuccessful trials are also fully priced. A failure does not assert infeasibility at an arbitrarily smaller gap or outside the written box.

For clarity about the analytic primitives, each log-sum-exp is evaluated after extracting the larger exponent. A positive rational coefficient of height beta has logarithm of magnitude O(beta); zero coefficients are omitted. On the box, polynomially many bits in ceil(L), beta and the requested precision suffice for log, exp and the gradient fractions, using certified range reduction and convergent series. Edge errors of order gamma/(poly(m,P)) bound the path error; choosing a path with largest rational approximated sum loses at most the corresponding sum of errors. Cut-normal precision additionally charges log Rbox. The rational ellipsoid bookkeeping has a fixed polynomial exponent on original written height. All these operations are classical.

The imported optimization contract is the polynomial-bit rounded ellipsoid routine for explicitly bounded convex sets and rational separating cuts; a convenient precise statement is Atserias--Fijalkow, Theorem3.1 and its following implementation clauses, which restate Groetschel--Lovasz--Schrijver Theorem3.2.1. We use its enclosing-volume/cut mechanism, with the explicit relaxed stopping test above. Only this contract is imported; no full audit of that monograph or the later logical results is claimed. [Theorem3.1, printed pages9--10](https://arxiv.org/pdf/1802.02388v2).

## 4. Sitewise rounding produces one exact rational marked metric

The returned x,y are rational, but their exponentials and independently supplied local projectors need not descend to K. Approximate the ENTIRE tuple M_sigma, not merely two field weights attached to planes that do not descend. Pair the conjugate embeddings and use the cyclotomic Fourier coefficient approximation from the menu companion entry by entry. Hermitian symmetrization gives a matrix Mhat over K with Mhat*=Mhat. Let delta=gamma/(128mP). Choose enough certified precision to ensure, at every site,

    (1-delta)M_sigma <= sigma(Mhat) <= (1+delta)M_sigma.     (5)

An explicit safe entry tolerance follows from M_sigma>=exp(-L-1)G0>=exp(-L-1)Id: absolute error at most delta exp(-L-1)/(8P) per entry, including Fourier and Hermitian-rounding allowances, is sufficient. Projector entry heights and ||G0|| are charged. The precision uses polynomially many bits in ceil(L), n,P, original heights and log(1/gamma); binomial baselines add O(h) bits. Certified interval approximations provide the Loewner margins, without deciding a transcendental equality.

Set the final field Hermitian matrix Hstar=Mhat/(1+delta). Then Hstar is positive and sitewise Hstar<=M, so all product-retention bounds remain valid. Also Hstar>=(1-delta)/(1+delta) M. Its log-covolume loses at most 4mP delta=gamma/32, leaving a positive gap because D>=gamma/8. Taking the normalized trace produces one exact rational ordinary Gram on the actual Gamma; output multiplication by zeta is isometric. Exact Gram determinants and positivity checks verify the resulting written object. No nonintegral metric is silently replaced by an integral rescaling.

A final retention certificate can be recorded without logarithms: obtain rational upper approximations to exp(-x_sigma),exp(-y_sigma) with enough remaining slack and run the longest-PRODUCT dynamic program with edge weights a_e U_sigma+b_e V_sigma. Products along length-m paths have polynomial binary height and are compared by exact rational arithmetic. The maximum is strictly below one. Together with (5) and the exact final determinant, this supplies a finite checkable certificate for the acquired metric.

For a fixed actual coordinate block, perform this construction within that block. Off-block entries stay exactly zero. Its baseline is I_b C_b^m and its value lattice is the projected Gamma_b, not an intersection or a saturation. The exact glue accounting of the symmetry companion remains in force if several blocks are combined. Arbitrary site projectors within one block may be used; they need not be restrictions of a common global polynomial-menu section. The actual edge-energy and coverage certificates are then recomputed for those projectors.

## 5. Exact equation and original minimum recovery

Apply the primary canonical filtration to (Gamma,Hstar) and retain the prefix of graded normalized determinants at most one. Its positive full-covolume gap makes the prefix proper. Every target with product of local squared norms at most one belongs to it: a nonzero image in the quotient would generate a rank-one cyclic module of covolume at most one, contradicting the quotient's minimum normalized determinant. A nonzero K-linear annihilator therefore gives an exact field equation on every protected target, without requiring a short annihilating coefficient.

For the binary tag (y,Ay), use the already acquired mod-five operator and its original rank-two reader. For a symmetry block use A=sigma_5, whose nonzero pure tensor has nonzero projection in every nonempty block; the annihilator is still a nonzero homogeneous degree-h binary polynomial. Factor all field roots, intersect every resulting kernel with the actual original source, and compare all returned nonzero original words in the original metric. One protected original minimum suffices. The quantum call costs exp(O((P^2 log(2n)+P^4)^2)) beta'^C; it is quasipolynomial for P=polylog n. On the symmetry blocks P<=ceil((h+1)/m), allowing h=O(n polylog n). Metric acquisition above is polynomial in the explicit data and charged precision; every failed box/gap/graph/block trial is counted.

There is also a direct ordinary-input scope reduction. Given any positive rational ordinary Gram G on Z^N, form the Gaussian lattice Z[i]^N with q_G(x+iy)=q_G(x)+q_G(y). Its minimum equals the original minimum. A Gaussian minimum has exactly one nonzero real component, since two nonzero components would each have at least the original minimum. The Gaussian action and basis are explicit, with polynomial original height and dimension doubled. Padding, tensor construction and this processor apply. Reading a Gaussian candidate back by its nonzero real components preserves an original minimum whenever one was captured. This gives no new cover supplier, but it shows that the acquired-metric interface is not limited to inputs initially supplied with a Gaussian mark.

## 6. Scope, source pins and the remaining geometric task

The new operation jointly acquires local metric adjustments from a supplied compressed cover, including its inter-site restrictions, instead of assuming weights are already known. Its success is guaranteed for the explicit bounded strict-margin condition in Section3. A generic triangulation does not by itself certify (1), a compact graph, minimum retention, or that margin. The method makes none of those substitutions. Nor does it equate local modular nilpotence or profile counts with a complex spectral gap.

The local menu, actual value module, product-prefix theorem, coordinate-block projection/glue and original reader are retained in the frozen private predecessors: [local root menus](LOCAL_ROOT_MENUS_AND_GLOBAL_BINARY_TENSOR_EQUATIONS.md) (reviewed private source) SHA65ae3f12ec0d80152f29a0b9f174b22190c33e2b8cc2779d093c4f02acaca297; [quantitative tensor patches](QUANTITATIVE_TENSOR_PATCHES_AND_EXACT_ARITHMETIC_SECTIONS.md) (reviewed private source) SHA7bbde3181034bc119c3353147472b807f724800ed0e8eeb74ad72b65b2639f59; [symmetry-block processor](SYMMETRY_BLOCK_TENSOR_MENUS_AND_LARGE_DEGREE_QUANTUM_SECTIONS.md) (reviewed private source) SHA54110bcaacf0b60cff949d29662c35a132b42507eb685dd5a93bcd7a751691b5. Their full reviews and primary sampler scope are retained; none is changed here.

The newly consulted optimization source is the immutable arXiv v2 PDF [Atserias–Fijalkow PDF](https://arxiv.org/pdf/1802.02388v2), SHA8fa1ea102360aeaf6efa5022ab90bf0bde7f396c2194fe1d10a536fd1b784ed6. Section3.1 was read completely in the extracted two-page snapshot (private extracted-text audit provenance), SHA8754aee482de9cccaa9b0f88587e0e13c444a97cf3f0448fa55d90aed4712c5f. Other portions are not newly certified. The root and proof auditor independently challenged the convex, fixed-projector and rounding interfaces during development. The root supplied the ordinary Gaussianization observation, checked directly above. These derivation checks are not described as full reviews of this newly saved body.

Reviewed private source: SHA256 `a88129d79487c79bd42be9d4b01c601894cb9dd1a8c21f78f6aa3ae99fbb54d1`. This repository copy changes only publication metadata and citations. Historical private hashes identify the reviewed source bodies; linked published copies retain their recorded proof scope.
