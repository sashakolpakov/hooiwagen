# Full convex-cap metrics from support polygons

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026.

This note removes the small-projection certificate from the metric supplier for a convex original cap. It keeps every written original inequality. The image of the cap under one complex reading is approximated from outside by a polygon whose construction uses convex support optimization, rather than elimination of all physical variables. A uniform polynomial extrapolation bound makes the loss in the final ordinary coefficient determinant arbitrarily small.

The conclusion is a source-derived, near-optimal metric for the entire actual projected body. It is not a theorem that the resulting coefficient determinant is below one on every shortest-word input. Actual coefficient-module formation and the final quantum filtration retain their stated costs.

## 1. Inputs and theorem

Work over K=Q(zeta_(2N)), N>=2 a power of two, with R=Z[zeta]. Let an actual rational lattice or affine lattice L have a written rational coordinate space of dimension d>=1, an injective rational packing Y into K, and the original positive rational quadratic objective q. Fix a coefficient center z in K, a polynomial degree T>=1, and u=T+1. Use the full coefficient module

    Lambda={P in K[X]: deg P<=T, P(Y(L)) contained in R}

in the basis (1,X-z,...,(X-z)^T). Its actual ordinary identity-metric determinant is K_Lambda. No finite-shell module is presumed.

The physical cap is

    C_U=P intersect {x:q(x)<=U},

where P is a written rational polytope in the actual affine coordinate space. It has full relative interior; exact lower-dimensional affine constraints have first been incorporated into the source. Zero-dimensional affine branches are checked directly. P may be intersected with a rational box containing the whole incumbent cap, so boundedness is harmless. At each embedding sigma let

    K_sigma(U)=sigma(Y(C_U)-z),

viewed as a convex compact subset of the complex plane. It is either a two-dimensional body or a nontrivial segment when C_U has positive volume. Its dimension is determined exactly from the two real reading rows. A nonzero field element has nonzero value at every embedding, so the image cannot be a point on a positive-dimensional source.

Let D_*(U) be the infimum ordinary coefficient determinant over all compatible K-Hermitian metrics H with

    v(w)^t sigma(H)^(-1) bar(v(w))<=1,
    v(w)=(1,w,...,w^T)^t,  w in K_sigma(U),

at all embeddings. For any rational 0<theta<=1/4, the algorithm below acquires a compatible metric with this exact point bound and a rational certificate D(U) such that

    det G_(Lambda,H)<=D(U)<=(1+theta)D_*(U).             (1)

For a supplied Lambda, its classical running time is polynomial in d, N, the numerical degree T, the written input bit length, and 1/theta. The exponent on the written input height is fixed. This is deliberately a numerical-accuracy bound; it is not claimed polynomial in log(1/theta).

All positive original grades up to a written incumbent are processed using polynomially many metric queries and at most one final canonical-prefix call per chamber. The first-word implication remains the concrete condition D_*(mu)<1/(1+theta) on a first-bearing chamber. No unknown occupied score, projection chart, or near-optimal matrix is supplied.

## 2. Physical conditioning and support optimization

The pre-energy conditioning used in [the exact-projection proof](CERTIFIED_SMALL_PROJECTIONS_AND_OPTIMAL_ORIGINAL_CAP_METRICS.md) does not use its later minimum-lift certificate. Recall its interface. Exact rational convex quadratic minimization on P gives p and E=min_P q. Clear both the actual source grades and the incumbent denominator by a positive integer D_q, and put

    U_0=(floor(D_q E)+1)/D_q.

At U=E, test the unique real minimizer directly for original membership. Below E the cap is empty. If U_0 exceeds the incumbent, there is no positive-volume source grade to process. Otherwise a rational inner ball in P, a convex combination toward p, and the positive rational gap U_0-E give an explicitly written rational ball contained in C_(U_0). Its radius has polynomial binary length. Positive definiteness of q and the incumbent give a rational outer ball. These same bounds work for every U in [U_0,U_max].

There is a polynomial-bit exact separation oracle for C_U: test its linear inequalities and q(x)<=U at a rational point. A violated linear row is already a separator. If q(x)>U, convexity gives

    grad q(x) dot (y-x)<=U-q(x)<0,  y in C_U.

The rounded ellipsoid optimization theorem, with the acquired inner and outer balls, therefore supplies an actual rational feasible point whose value for any rational linear objective is within any positive binary tolerance of its maximum. An upper support bound is the attained value plus the guaranteed tolerance. Exact membership is retained: use exact separation, and the same interior-ball argument for near-optimal objective superlevel sets. Empty high-dimensional boundary sets are not optimized without the positive-volume gap.

Support objectives involving one embedding are real algebraic. Approximate their coefficients rationally so that their error on the written outer ball is at most one quarter of the requested tolerance. Rational support optimization and certified evaluation then supply an actual feasible rational lift and an upper bound for the true algebraic objective, with the desired error after constant rescaling. The cost is polynomial in N, the written heights and the logarithm of the tolerance reciprocal. No numerical scan of an input denominator occurs.

All real and imaginary parts used at a fixed embedding belong to the single ordered real field K^+. Rational linear algebra and root isolation give a polynomial-bit positive lower singular-value bound for the nonzero reading matrix. The physical inner ball consequently supplies a known relative inner ball of its image, and a known relative outer ball as well. Exact rank tests handle a segment. The field degree is charged; no compositum of independent optimizers is formed.

For the optimization import, see Groetschel, Lovasz and Schrijver, [*The ellipsoid method and its consequences in combinatorial optimization*](https://ir.cwi.nl/pub/10046/10046D.pdf), printed pages 173-177 and Theorem 3.1. Only the rounded containment, volume and bit bounds and their separation/optimization consequence are used.

## 3. A constant-aspect affine chart from three actual image points

Here K is a full-dimensional planar image with known B(a,r) contained in K contained in B(a,R), 0<r<=R. Coordinate arithmetic is allowed in its one ordered real field. Every support query is implemented as in Section 2.

Acquire approximate extrema in each of the four coordinate directions to error r/100. Among the two attained coordinate widths choose the larger W, and let q_0,q_1 be its actual feasible image points. Set d_0=q_1-q_0 and L_0=|d_0|. Each true coordinate width is at most W+2r/100, whereas W>=2r-2r/100. Therefore

    diameter(K)<=2W<=2L_0.                             (2)

Use the linear functional

    nu(v)=det(d_0,v)/|d_0|^2.

The quantity H=max_(q in K)|nu(q-q_0)| is at least r/L_0>=r/(2R). Two more support queries, at tolerance r/(100R), give an actual point q_2 with |nu(q_2-q_0)|>=H/2. In particular e_0=q_2-q_0 is independent of d_0.

Write every point in the affine coordinates

    q=q_0+a d_0+b e_0.

Then |b|<=2. Taking the component parallel to d_0 and using (2) gives |a|<=6. The transformed body contains the standard triangle with vertices (0,0),(1,0),(0,1), since its three preimages are actual points of K. Hence, with c=(1/3,1/3),

    B(c,1/8) contained in K' contained in B(c,16).       (3)

The loose rational constants avoid any square-root computation. The chart uses only field operations on actual image points. Its denominator and inverse have polynomial height: the known inner ball and the achieved altitude provide an explicit lower bound on its determinant. All future support objectives in this chart therefore retain polynomial bit cost. The chart is an internal geometric coordinate system, not a replacement of the actual coefficient module or its common field center z.

## 4. An outer polygon with relative dilation error

Translate the chart by c, so (3) reads B(0,1/8) contained in K_0 contained in B(0,16). For 0<delta<=1/4 choose a rational unit-direction net of mesh tau<=delta/2048 on the circle, including both coordinate directions and their negatives. Such a net with O(1/delta) entries and logarithmic coefficient height is obtained from the rational parametrization

    ((1-t^2)/(1+t^2),2t/(1+t^2)),  -1<=t<=1,

and its negative, sampling t on a uniform rational grid. For every net direction v obtain an upper support bound beta_v with

    h_(K_0)(v)<=beta_v<=h_(K_0)(v)+epsilon,
    epsilon<=delta/2048.

Let P_0 be the intersection of v dot x<=beta_v. It contains K_0. For any x in P_0, a net direction near x/|x| gives |x|<=32. For any unit direction u and a net direction v within tau,

    u dot x<=h_(K_0)(u)+epsilon+48tau
             <=h_(K_0)(u)+delta/8
             <=(1+delta)h_(K_0)(u).                  (4)

Thus

    K_0 contained in P_0 contained in (1+delta)K_0.     (5)

Transporting back gives an actual outer polygon P_sigma and an actual point c_sigma in K_sigma such that

    K_sigma contained in P_sigma
      contained in c_sigma+(1+delta)(K_sigma-c_sigma). (6)

Perform the chart and polygon construction at one representative of each complex-conjugate pair and mirror the result at its conjugate. The original images are conjugate because Y and z are field-valued. Mirroring the local matrices as well makes their interpolation data compatible without relying on independent geometric tie-breaking.

The polygon has O(1/delta) sides. Its vertices are found by planar half-space intersection, or by testing all pairwise line intersections, still polynomial in its number of sides. All coefficients and vertices remain in the same ordered real field. Its defining support bounds may be chosen rational in chart coordinates. No unknown support value is used as an exact coefficient.

For a segment, keep its exact affine line. Approximate its two support endpoints from outside and retain the midpoint of two sufficiently accurate actual endpoints as center. The known positive segment length makes binary refinement sufficient to obtain the one-dimensional counterpart of (6). This uses no two-dimensional thickening, which would introduce uncontrolled conditioning. Polynomial testing on the whole segment replaces testing polygon edges.

## 5. Uniform polynomial extrapolation

Suppose K is convex, c in K, and P is contained in c+(1+delta)(K-c). Let Q be any positive semidefinite Hermitian matrix, feasible with point bound one on K. For x in K, the real polynomial

    p(t)=v(c+t(x-c))^t Q bar(v(c+t(x-c)))

has degree at most m=2T, and 0<=p(t)<=1 on 0<=t<=1. The elementary Chebyshev extremal inequality gives

    |p(t)|<=T_m(2t-1),  1<=t<=1+delta.

For completeness, map [0,1] to [-1,1]. If a polynomial bounded by one there exceeded T_m at an outside point, subtract a multiple a T_m with a>1 that agrees at that point. At the m+1 alternating extrema of T_m the difference alternates sign, giving m interior zeros, and the outside agreement gives one more. This contradicts its degree. Apply the same argument to the negative polynomial for the opposite sign.

Consequently the same constant works for EVERY feasible matrix, with no eigenvalue or coefficient-size dependence:

    sup_(w in P) phi_Q(w)<=C_delta,
    C_delta=T_(2T)(1+2delta).                         (7)

This is an exactly computable positive rational when delta is rational. Since arcosh(1+2delta)<=2sqrt(delta) and log cosh t<=t^2/2,

    log C_delta<=8T^2 delta.                         (8)

In particular Q/C_delta is feasible on the outer polygon whenever Q was feasible on the actual image. The radial segment lies inside K by convexity, even when the body is not centrally symmetric. A real affine change of geometric coordinates need not be complex-linear; (7) uses the original polynomial evaluation in w, and its degree along a real line is unchanged.

## 6. Exact metric acquisition on the polygons

For a positive semidefinite Q, phi_Q is a sum of squared absolute antiholomorphic polynomials, so its maximum on a polygon lies on the boundary. Parametrizing each edge gives a real polynomial of degree at most 2T. Exact one-variable sign testing decides a violation. With one ordered coefficient field, degree and height are polynomially charged. A violating algebraic point yields a rational central cut in the real Q-coordinates as follows.

Write its evaluation as a dot X and its violation at the query as a dot Q=1+Delta, Delta>0. Algebraic separation gives a positive rational lower bound for Delta with polynomial bits. After testing the written outer coordinate ball |X|<=R_out, approximate a by a rational vector a_tilde to error epsilon_a with 2R_out epsilon_a<Delta. Then

    a_tilde dot X<=1+R_out epsilon_a

contains every feasible matrix and is violated at Q. Its central weakening is valid. This is the same bounded-precision cut conversion as Section 11 of [the polynomial-degree edge-separation proof](POLYNOMIAL_DEGREE_RECTANGLE_METRICS_BY_EXACT_EDGE_SEPARATION.md); no algebraic optimizer is requested.

Compact matrix bounds are also acquired. A fixed rational physical direction in the pre-energy inner ball supplies u distinct actual image points and an invertible complex Vandermonde matrix V. Evaluation there gives Q<=M I with a rational upper bound for u tr((bar(V)V^t)^(-1)). A rational bound on all incumbent images, enlarged by a fixed factor for (6), supplies a feasible diagonal Q_0. Thus the eigenvalue, determinant and inner-ball bounds of the polynomial-degree metric proof hold with polynomial binary size. For a segment the same Vandermonde argument is valid. Algebraic field operations are used only to certify rational bounds.

The rational central-cut determinant optimization of that proof therefore computes local near-optimal rational Q matrices in polynomial time in the number of sides, T, N and all written heights. Compatible inverse-Fourier interpolation, downward rescaling and inversion give a single K-Hermitian H and an exact rational ordinary determinant upper bound. The native module remains Lambda and the original packing remains Y.

## 7. Ordinary determinant error and original-grade search

Choose

    delta=theta/[32 N u T^2].                        (9)

The polygon has polynomial size in N,T,1/theta. If D_*P denotes the best compatible determinant for the outer polygons, (6)-(8) imply

    D_*(U)<=D_*P(U)<=C_delta^(Nu) D_*(U)
                         <=exp(theta/4)D_*(U).       (10)

Run the polygon metric acquisition with internal ordinary-determinant margin theta/4. Its rational certificate D satisfies

    det G_(Lambda,H)<=D
      <=(1+theta/4)D_*P
      <=exp(theta/2)D_*(U)<=(1+theta)D_*(U),          (11)

proving (1). The separate local optima can be approximated by compatible field matrices arbitrarily closely, so using their product to define the infimum does not assume an unavailable compatible optimizer.

The actual projected bodies are nested in U; their optimum D_*(U) is nondecreasing. The constructed polygons, their charts and the computed D(U) need not be nested or monotone. This is harmless. If a first-bearing grade mu satisfies D_*(mu)<1/(1+theta), every tested positive-volume grade U<=mu returns D(U)<1. Empty and tangent grades are processed as above. In integer-grade bisection, start with 0 declared YES and K_max+1 declared NO. Every encountered NO is then strictly above the first grade. At consecutive terminal indices, the last YES is at least the first grade and carries an actual passing metric; tangent membership is checked directly. This is the robust bisection argument of the polynomial-degree proof.

At that last passing cap, strict-prefix evaluation contraction supplies a nonzero equation vanishing on every original word in the cap. Factor over K, invert Y, and check all roots against original lattice or affine membership, every written inequality and the original objective. Discard zero for shortest-word comparison. Only the final prefix is needed per chamber; all other work is classical. A constant equation or failed original root check is a paid branch.

The scalar evaluation polynomial has degree at most T, so a passing injective cap can contain at most T actual source points. The construction does not infer that such a cap exists at the original minimum.

## 8. Scope and attribution

This supplies the best full point-factor-one coefficient metric on the actual convex projected images, to any prescribed ordinary determinant margin, with polynomial numerical degree and inverse-margin cost. It works with arbitrarily many original linear inequalities. No small retained set, universal minimum-lift certificate, independent projective center menu, or high-dimensional quantifier elimination is required.

The existing exact-projection controls remain examples: their successful metrics still fall within this class, including the disk example for which every enclosing rectangle fails. The new algorithm acquires the class from the original convex source. It does not replace the full-source coefficient module by the finite lattice points of the cap, and it does not claim a uniform determinant pass. Nonconvex domains require a separately priced decomposition or a different oracle.

The [actual angular-sector proof](ACTUAL_ANGULAR_SECTOR_MOMENTS_AND_QUANTUM_EQUATION_GATES.md), Section 4, already uses radial univariate Chebyshev extrapolation from an acquired interior ball for the coarse conditioning factor (5/rho)^T. The present combination uses relative-dilation support polygons, the uniform all-Q bound C_delta in (7), and the near-optimal ordinary-determinant comparison.

The earlier [mixed-relation design proof](OPTIMAL_DESIGN_FOR_AUTOMATIC_MIXED_RELATION_CAPTURE.md) and [cap-design companion](OPTIMAL_DESIGN_ON_CAPS_AND_CONSTANT_DEGREE_CAPTURE.md) already established compatible metric optimization and the importance of actual physical caps. The present increment is the support-polygon approximation with a degree-uniform extrapolation estimate, removing the small-projection representation condition while charging all approximation and original-grade work. The polynomial-degree rational optimizer is the [reviewed edge-separation proof](POLYNOMIAL_DEGREE_RECTANGLE_METRICS_BY_EXACT_EDGE_SEPARATION.md), from frozen source 6bbc499c; the pre-energy ball construction is the [reviewed exact-projection proof](CERTIFIED_SMALL_PROJECTIONS_AND_OPTIMAL_ORIGINAL_CAP_METRICS.md), from frozen source 473d4116. Independent analytical reviews sharpened the Chebyshev composition to the linear-in-theta choice (9) and verified the actual support-chart construction.

All work here is analytical proof and source inspection. No mathematical program, experiment, test or build was run.
