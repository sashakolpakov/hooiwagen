# Local ellipse orientations and product-radius original readout

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026.

The common-radius ellipse factory can be replaced by independently optimized local enclosures without enumerating their exponentially many combinations. Each local enclosure covers the ENTIRE original cap projection. A polynomial-bit inverse Fourier approximation combines the resulting conjugate-symmetric array into one field element, with an explicit containment margin. Its coefficient metric is therefore one compatible Hermitian form, not an unrelated family of local matrices.

The exact sufficient determinant test uses a product of local radii instead of their maximum. A conservative version is monotone in the original energy even when the chosen local orientations change. It supports the same polynomial-bit unknown-grade search and complete original-word reader. A quantitative weighted shape condition is proved below; no new nonprincipal high-minimum family or universal passing assertion is inferred from it.

## 1. Physical source and the actual coefficient module

Let L=B Z^d subset Q^d, d>=2, be the actual physical source, with positive rational original objective q(x)=x^t Gx. Ordinary rank-one SVP is already solved by its two signed basis vectors. Let K=Q(eta), eta=zeta_(2N), be dyadic of degree N>=2, with R=Z[eta], and let Y:Q^d -> K be a written injective rational map with a retained rational inverse on its image. The unary ideal case has d=N=n and Y(x)=x. For an ordinary source one can take d<=N<2d and Y(x)=sum_i eta^(i-1)x_i; a fixed-rank marked source uses the previously proved fixed-relative-degree packing. No ideal closure of V=Y(L) is taken.

Fix numerical T>=1, put u=T+1, and acquire the full global coefficient module

    Lambda={P in K[X]_(<=T): P(Y(L)) subset R}.          (1)

This is an R-module of native rank u even if V is only an additive lattice. It contains a full denominator-cleared coefficient lattice; evaluation at 0,v,2v,...,Tv for any nonzero v in V bounds it above by an inverse Vandermonde lattice. The ordinary-simplex/Newton/HNF construction acquires it exactly at cost (d+N+T+1)^(O(T+1)) poly(beta). If V is an actual unary R-ideal, the published native q-ordering algorithm instead costs poly(N,T,beta). The arithmetic module and its ordinary basis are independent of the energy parameter below.

Let B_0=product_i[l_i,h_i] be a positive-sided rational box, and let p minimize q on B_0. Exact rational convex quadratic programming finds p with polynomial bit height. Put

    C_U=B_0 intersect {q<=U},       z=Y(p).              (2)

If U<q(p), the body is empty. At U=q(p), strict convexity makes it {p}; test actual membership, discard zero for SVP and apply the original filters directly. For U>q(p), the body has interior. The center p and field element z are fixed before U is queried. Exact half-open chamber boundaries and other original conditions are retained for final checks.

Throughout, a representative of each complex-conjugate embedding pair is chosen once. Arrays defined at representatives are mirrored by conjugation. For real physical x, sigma(Y(x)) at the paired embedding is its complex conjugate.

## 2. Monotone source-derived local support rectangles

Fix rational rho>1 and abbreviate

    L_rho=rho+rho^(-1), S_rho=rho-rho^(-1),
    kappa=L_rho/S_rho>=1.

The filled ellipse E_rho has semiaxes L_rho and S_rho along the real and imaginary axes. At each representative sigma fix, before U, positive rational support accuracy tau_sigma and radius grid h_sigma. Conjugate places use the same grids. These may vary over the places; all written bits are charged.

Acquire rational monotone upper bounds

    A_sigma(U)>=sup_(x in C_U)|Re sigma(Y(x)-z)|,
    B_sigma(U)>=sup_(x in C_U)|Im sigma(Y(x)-z)|.         (3)

Here is the finite implementation, including endpoints. Approximate each real coefficient functional on the physical box once by a rational functional a dot (x-p), with uniform error <=tau_sigma/8. Use a fixed support grid of step tau_sigma/4 and a fixed rational bound from the box. For each sign, exact rational convex QP decides whether C_U meets the halfspace a dot (x-p)>=j tau_sigma/4. Integer binary search finds the largest feasible j. Use (j+1)tau_sigma/4 plus tau_sigma/8 as its upper bound, and maximize the two signs. Equality at a grid point is feasible; the extra grid step remains safe. Since p belongs to every nonempty C_U, these supports are nonnegative. The resulting A_sigma,B_sigma are nondecreasing in U and exceed the corresponding exact supports by at most tau_sigma/2.

The coefficient approximants, support grids and bounds are fixed before the energy search. Exact QP handles empty or lower-dimensional halfspace intersections. This is a polynomial-bit procedure, including arbitrary binary-high input conditioning. It does not maximize a convex quadratic over C_U or query physical lattice occupancy.

The two local orientation candidates have squared radius bounds

    R_sigma,0(U)=A_sigma(U)^2/L_rho^2
                                   +B_sigma(U)^2/S_rho^2,
    R_sigma,1(U)=B_sigma(U)^2/L_rho^2
                                   +A_sigma(U)^2/S_rho^2. (4)

Choose orientation e_sigma=1 when R_sigma,0<=R_sigma,1 and e_sigma=i otherwise, with this fixed tie rule. Define

    R_sigma(U)=min(R_sigma,0(U),R_sigma,1(U)),
    r_sigma(U)=h_sigma[1+floor(sqrt(R_sigma(U))/h_sigma)]. (5)

The integer floor is obtained by exact rational squared comparisons. Thus r_sigma is positive and nondecreasing in U. A minimum of two nondecreasing functions is nondecreasing; the orientation itself need not be. At a conjugate place set e_bar(sigma)=bar(e_sigma) and use the same r_sigma.

The rectangle inequality proves

    sigma(Y(C_U))-sigma(z) subset e_sigma r_sigma E_rho. (6)

Every chosen local ellipse contains the WHOLE local projection of C_U. We are not combining sites attained by different unknown lattice words. All original cap words satisfy all of (6) simultaneously.

The grid errors have a useful explicit bound. If r_sigma^*(U) denotes the minimum rectangle radius in (4) computed from the exact supports, then

    r_sigma(U)<=r_sigma^*(U)+tau_sigma/S_rho+h_sigma.     (7)

Indeed the Euclidean norm of (A/L_rho,B/S_rho) is Lipschitz in its two nonnegative coordinates, and two errors at most tau_sigma/2 change it by at most tau_sigma/S_rho. Taking a minimum does not enlarge that common error; the final radius grid adds at most h_sigma. Local grids can therefore be chosen relative to highly unequal known local scales, without changing monotonicity.

## 3. One field element from the local choices

Fix rational 0<theta<=1/4 and put

    epsilon=theta/(4kappa),
    b_sigma^*=(1+theta)e_sigma r_sigma.                 (8)

For each fixed queried body there is a deterministic polynomial-bit construction of b in K with

    |sigma(b)-b_sigma^*|<=epsilon |b_sigma^*|
                         at every embedding.           (9)

The target array in (8) is conjugate-symmetric and has rational real and imaginary parts. To see the construction explicitly, index all embeddings by sigma_k(eta)=eta^(2k+1), 0<=k<N. The inverse coefficient transform of the target array is

    t_j=(1/N)sum_(k=0)^(N-1)
                    b_k^* eta^(-(2k+1)j), 0<=j<N.     (10)

Conjugate pairing makes t_j real. Fourier orthogonality shows that these real coefficients map back exactly to the target array in K tensor_Q R. Approximate the t_j by rational b_j with

    |b_j-t_j|<=epsilon(1+theta)r_min/(2N),
    r_min=min_sigma r_sigma>0,

and put b=sum_j b_j eta^j. At every embedding the error is at most the sum of the N coefficient errors, hence at most epsilon(1+theta)r_min/2. This proves (9) with spare margin.

The trigonometric algebraic coefficients in (10) are evaluated by certified intervals and rational rounding. Only their individual approximations are needed. There is no field compositum containing independent local radicals. The number of required bits is polynomial in N and the written data, including log(r_max/r_min), log(1/epsilon) and all denominator heights. In particular r_sigma>=h_sigma supplies a pre-search lower bound for the precision cost, and the box supplies an upper bound. Large local weight ratios cost their logarithmic encoding, not a scan through that ratio. Exact inversion of the resulting nonzero field element also has polynomial height by rational linear algebra.

This procedure produces ONE b after O(N) local orientation decisions. It does not enumerate a bank of 2^(N/2) orientation patterns. A finite written menu of additional unit complex orientations could be treated in the same way, paying its actual number of support queries; only the two choices in (4) are used here.

## 4. Containment survives interpolation

Write sigma(b)=(1+theta)e_sigma r_sigma(1+delta_sigma), where |delta_sigma|<=epsilon. Let D=diag(L_rho,S_rho) as a real 2-by-2 matrix. Multiplication by a complex scalar a has ordinary real operator norm |a|, so

    ||D^(-1) M_a D||op<=kappa |a|.

For v in E_rho, multiplication by ((1+theta)(1+delta_sigma))^(-1) has ellipse-norm operator bound at most

    [1+kappa epsilon/(1-epsilon)]/(1+theta)
       <=(1+theta/2)/(1+theta)<1.                      (11)

Here epsilon<=1/16 and kappa epsilon=theta/4. Thus (6) implies the actual compatible enclosure

    sigma(Y(C_U)) subset sigma(z)+sigma(b)E_rho.         (12)

The same estimates give the simple determinant bound

    |sigma(b)|<=(1+theta)(1+epsilon)r_sigma
                      <=c r_sigma,  c=1+2theta.         (13)

In particular all sigma(b) are nonzero. No integrality or unit condition is asserted for b: it is a coefficient-metric parameter, not a new source multiplier or a lattice automorphism.

## 5. Exact coefficient metric and product determinant gate

Use the Chebyshev basis P_j(X)=T_j((X-z)/(2b)) and rational weights d_j=(rho^j+rho^(-j))/2, 0<=j<=T. Transport sum_j d_j^2 |a_j|^2 to monomial coefficients to obtain one exactly written K-Hermitian form H_b. The boundary identity T_j((w+w^(-1))/2)=(w^j+w^(-j))/2 and maximum modulus give, by (12),

    |sigma(P(Y(x)))|^2<=u ||sigma(P)||_(H_b)^2
                    for every x in C_U and every sigma. (14)

Let K_Lambda be the determinant of the actual rational trace Gram on Lambda at center z and b=1, using Tr_(K/Q)/N. It is a positive rational, acquired once. The triangular leading coefficients 1/(2b^j), j>=1, give the exact identity

    det G_(Lambda,H_b)
        =K_Lambda product_sigma |sigma(b)|^(T(T+1))
        =K_Lambda |N_(K/Q)(b)|^(T(T+1)).                (15)

This holds for every full coefficient module Lambda. It does not require V to be an ideal.

Define the rational product

    Pi(U)=product_(all N embeddings) r_sigma(U)
         =product_(conjugate pairs) r_sigma(U)^2.

The conservative sufficient predicate is

    u^(Nu) K_Lambda [c^N Pi(U)]^(T(T+1)) < 1.           (16)

By (13)--(15), (16) implies the exact actual-Gram test u^(Nu) det G_(Lambda,H_b)<1. Every quantity in (16) is rational and explicitly acquired. No numerical comparison of an unknown field norm is needed.

On a passing branch the first squared canonical slope is below 1/u. Take the complete prefix whose constituent squared slopes are strictly below that cutoff. Evaluation at any original x in L intersect C_U is an R-linear map from Lambda into R, by (1). Equation (14) and successive semistable rank-one quotient contraction force the whole prefix to vanish at every such x: a nonzero image ideal would have squared scale below one. The output action by eta is integral and isometric on the coefficient module, so the canonical marked-lattice input is valid even for an unmarked original source.

Choose a nonzero prefix polynomial, factor it classically over K, and keep all linear roots. A nonzero constant yields no candidates. For every root solve the exact rational equation Y(x)=root, reject roots outside the image, test actual source membership and all original cap/chamber conditions, discard zero for SVP, and evaluate the unchanged original q. There are at most T distinct roots and there is no root-hit probability. A passing reference cap contains at most T distinct original source words, counting zero if present. No finite-cap value module has been assumed or acquired.

## 6. Monotone energy search despite changing orientations

All local support approximants, grids, theta,rho,T and the center p are fixed before U. Each r_sigma(U) is nondecreasing, hence Pi(U) is nondecreasing. The left side of (16) is therefore nondecreasing. This remains true when an e_sigma changes. The actual interpolated b(U) and its exact norm need not be monotone; the algorithm uses the CONSERVATIVE rational predicate (16), and constructs b only at a final passing energy.

Let D_q clear the denominators of the original Gram B^t G B. Then q(L) subset (1/D_q)Z. Choose any actual nonzero incumbent of norm M, for example an original basis word. The integer K_max=D_q M has polynomial binary length. Declare empty and tangent bodies passing, with tangent p handled directly. Binary search finds the largest k in 0<=k<=K_max at which the conservative predicate passes for U=k/D_q. The empty/tangent convention preserves its initial-interval property.

At the final energy, handle an empty or tangent body directly; otherwise interpolate one b, form H_b, compute its prefix and read all roots. If the rounded conservative predicate passes at the unknown original first grade in one first-bearing member of a paid chamber bank, the largest passing grade is at least that first grade, and the final root list contains the first. Compare all genuine candidates in the original objective. No numerical grade scan, occupied-branch label or minimum value is supplied. There is at most one final metric/prefix call per chamber, not one for each orientation pattern.

The global conclusion retains this first-bearing passing premise. Neither scalar packing nor singleton physical occupancy establishes it. The argument does not assert monotonicity of normalized continuous-volume Grams or of arbitrary independently rounded field metrics.

## 7. A genuinely weighted sufficient shape condition

Specialize to a unary ideal V in degree n=N with original invariant metric

    q_alpha(x)=Tr(alpha x bar(x))/n,
    alpha in K^+ totally positive,
    g_alpha(V)=GM(alpha) g(V).

The source supports in (3) still use this ORIGINAL q_alpha and its box. Suppose their acquired radii satisfy the measurable weighted bounds

    alpha_sigma r_sigma(U)^2 <= R_0^2
                                      at every place. (17)

Here R_0^2 is a certified rational upper bound; the positivity and embedding comparisons have polynomial-bit interval or exact algebraic implementations. Then

    GM r_sigma^2 <= R_0^2/GM(alpha).

The exact unary q-ordering index J depends only on n,T. With K_T(rho)=product_(j=1)^T(1+rho^(-2j))^(2/u), the determinant proof gives the sufficient bound

    u K_T(rho)
       [rho^2 c^2 R_0^2/g_alpha(V)]^(T/2)
                              J^(-2/(nu)) < 1.         (18)

Thus the relevant scale is the geometric mean of the original weights, not their minimum. The condition can be tested using the acquired supports and rational powers of known norm quantities. It includes all nonuniformity of alpha in the original bit costs, without introducing any extra local-choice branches.

For a concrete strict window, take rho=6/5, theta=1/100, and suppose R_0^2/g_alpha(V)<=3/5. Then

    rho^2 c^2 R_0^2/g_alpha(V)
       <=(108/125)(51/50)^2=280908/312500<9/10.

The fixed degree T=256 suffices even if J=1: (9/10)^8<1/2 gives 4(T+1)(9/10)^(T/2)<1028/65536<1. In contrast, the same unpadded local ellipse enclosure gives the weighted disk bound

    (rho+rho^(-1))^2 R_0^2/g_alpha(V)=3721/1500>2

at equality in the stated R_0 ratio. This is a strict comparison with that same weighted enclosing-disk 2g sufficient condition, not a proof against every alternate center or existing reader.

The improvement over a common radius is separately quantitative. Define the common-radius comparison factory from these SAME rounded local radii by taking max_sigma r_sigma; a factory restricted further to one global orientation can only increase this bound. This statement concerns that defined comparison factory, not every possible enclosing radius, since our local radii include deliberate grid slack. Its determinant pays max r_sigma^2 instead of GM r_sigma^2, up to our fixed factor c^2. The measurable contrast

    Xi=max_sigma r_sigma^2 / GM r_sigma^2               (19)

can be arbitrarily large. For weighted profiles near r_sigma^2=R_0^2/alpha_sigma it is near GM(alpha)/min_sigma alpha_sigma. Dyadic fields of degree at least four contain the totally positive units (3+2sqrt(2))^m, whose geometric mean is one and whose minimum conjugate tends exponentially to zero with m, while their written height grows linearly in m. Consequently the weighted condition (18) does not lose this potentially binary-large contrast. This is a quantified recognized shape regime; we do not assert that arbitrary first-bearing chambers realize those profiles.

Rounding can preserve the weighted regime without a numerical inverse-weight cost. If exact-support radii obey r_sigma^*<=R_*/sqrt(alpha_sigma), fix the local grids before U with tau_sigma/S_rho+h_sigma<=eta R_*/sqrt(alpha_sigma), for a desired rational eta>0. Certified rational lower approximations to the positive local scales suffice to choose them. Equation (7) gives r_sigma<=(1+eta)R_*/sqrt(alpha_sigma), so (18) holds with R_0=(1+eta)R_* whenever its strict margin permits it. Required precision is polynomial in original weight height and log(1/eta), not in the numerical weight ratio. If R_* is itself supplied or selected from a source-computable scale, its encoding is charged.

For perspective, the trivial original-ellipsoid support bound already yields some instances of (17). At the minimizer p, first-order optimality on the box gives q_alpha(x)-q_alpha(p)>=(x-p)^t G(x-p). Thus for Delta=U-q_alpha(p), each local real or imaginary support has squared size at most n Delta/(2alpha_sigma). Ignoring rounding slack, this gives R_0^2=`[n Delta/2](L_rho^(-2)+S_rho^(-2))`, independently of the weight spread. Since `[rho^2/2](L_rho^(-2)+S_rho^(-2))`>=1, the elementary sufficient capacity range rho^2 c^2 R_0^2<g_alpha(V) obtained this way has Delta<g_alpha(V)/n. It is already inside the existing affine-center reader and is not claimed as a new hard family. This comparison does not bound every possible degree-dependent arithmetic gain from J. A further geometric gain over that route requires the actual thin cap supports in (3); those are acquired, but no all-input upper bound on them is supplied here.

## 8. Bits, clocks and scope of the acquisition

Here beta includes the original source and metric, packing and its rational inverse, box, incumbent, rho,theta, all local support/radius grids, and every other supplied scale or accuracy parameter. Written preprocessing heights and their acquisition costs remain charged. Numerical T and all displayed field/module dimensions are separate parameters, not merely short binary inputs.

The support step makes O(N) exact rational convex-QP bisections per queried energy, in physical dimension d. The numbers of bisection steps are polynomial in the written box/packing/metric height and all local accuracy bits. The products in (16) have O(N) factors and numerical exponent T(T+1), so their bit heights and exact comparisons are polynomial in the charged sizes. The energy search makes O(log(K_max+1)) calls.

All inverse Fourier operations use O(N^2) elementary terms with certified precision. The absolute coefficient accuracy in (10) depends on r_min only through log(1/r_min); r_min>=min h_sigma. The maximal target size is bounded from the written box. Field inverses, coefficient metrics, ordinary trace Grams and normal forms therefore have polynomial bit height. There is no numerical loop over a field norm, a denominator, a weight condition number or a local-orientation product set.

For an actual unary ideal, all classical work including the full native q-ordering module is poly(n,T,beta) with a fixed original-height exponent. For an arbitrary packed additive source it is (d+N+T+1)^(O(T+1)) poly(beta). Both include every false geometric branch and every root inverse. The single final canonical-filtration call per chamber retains the generic cost

    exp(O((T+1)^4 log^2(2N)+(T+1)^8))
                       poly(acquired height,confidence bits). (20)

At fixed T and N=O(d), this is strict quasipolynomial in physical dimension with a fixed polynomial original-bit factor. Fixed source native rank gives the analogous bound in the original conductor degree. Growing T retains (20). The deterministic geometry and interpolation introduce no sampling failures; recognized frame/preprocessing and filtration failures are allocated over the whole bounded, possibly adaptive portfolio.

The construction acquires its local orientations, radii and one common field parameter from the written original caps. It proves a complete reader under the measured product-radius test and the stated weighted sufficient condition. It does not compute a finite first-shell coefficient lattice, make a first-bearing cap pass universally, or establish a new high-minimum nonprincipal family. All original objectives and membership conditions remain unchanged.

## 9. Predecessors and analytical record

The exact Chebyshev metric, q-ordering determinant and classical root reader are in the [Chebyshev ellipse proof](CHEBYSHEV_ELLIPSE_METRICS_ON_SOURCE_ACQUIRED_CAPS.md), reviewed source-draft SHA256 2be0495055c44f6a8dcba60a3fdca8ba05bd9d5110f42fd1885f373bdfb905d7. The fixed-grid original-grade search is the [monotone energy-search proof](MONOTONE_ENERGY_SEARCH_FOR_CERTIFIED_ELLIPSE_CAPS.md), reviewed source-draft SHA256 5259c46a21e4ba7958c30df0a8ae1a2d05b462eb5fe94bdbfbca4caa72a27e6e. The additive-source adapter is the [scalar-packed ellipse proof](SCALAR_PACKED_ELLIPSE_GATES_AND_MONOTONE_ORIGINAL_CAP_READOUT.md), reviewed source-draft SHA256 a1e8dd105d9c35aae92bd2ee689075c92132de4f151a6628b27a7a158a4accb8. Their operative arguments are recalled above where they enter.

Rational inverse-Fourier approximation of a conjugacy-compatible archimedean array by one field element is already used in the public [common-field whitener proof](COMMON_FIELD_WHITENERS_AND_JOINT_PROJECTIVE_CELLS.md), reviewed precursor SHA256 2701c737260bdae355b24202e5b31b62fcf0b34bc7e83ff9965a37defeee4ab9. The new calculation here is its explicit ellipse-containment padding, product determinant and monotone energy composition. The classical Chebyshev/capacity principle and Bhargava q-ordering antecedents remain credited in the parent note; they are not claimed as new.

All work was analytical with static reads and private text writes. No mathematical program, numerical experiment, test, build, repository edit or Git mutation was performed.
