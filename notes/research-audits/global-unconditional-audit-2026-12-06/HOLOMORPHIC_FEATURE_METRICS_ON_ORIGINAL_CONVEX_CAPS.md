# Holomorphic feature metrics on original convex caps

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026.

The support-polygon construction also acquires near-optimal metrics for a written polynomial of the packed original word. The polynomial image need not be convex. Optimizing on the polygon before applying the polynomial keeps its actual pointwise geometry, with a paid degree increase and a complete original-word reader.

## 1. Input, actual arithmetic, and conclusion

Let K=Q(zeta_(2N)), N>=2 dyadic, and R=O_K. An actual lattice or affine lattice L has written rational coordinates of dimension d>=1, an injective rational affine packing Y into K, and the unchanged original positive rational quadratic objective q. Let

    C_U=P intersect {q<=U},

where P is a bounded rational polytope in the actual affine source space, with full relative interior. Incorporate exact affine-hull equations into the source first; dimension-zero branches are checked directly. The number of original linear inequalities is unrestricted and charged.

Supply a nonconstant polynomial g in K[X] of degree D>=1, a field center z, and an integer T>=1. Put Z(x)=g(Y(x)), u=T+1, and use the actual coefficient module

    Lambda_Z={P0 in K[S]: deg P0<=T,
                    P0(g(Y(L))) contained in R}.         (1)

Its coordinate basis is (1,S-z,...,(S-z)^T). The source in (1) is unbounded. No integral value module of a finite cap, no supplied root, and no integrality of g itself are presumed.

For a compatible K-Hermitian coefficient metric H, require

    v(g_sigma(w)-sigma(z))^t H_sigma^(-1)
          bar(v(g_sigma(w)-sigma(z)))<=1,
    v(s)=(1,s,...,s^T)^t,
    w in sigma(Y(C_U)).                                (2)

Let D_*(U) be the infimum of the actual ordinary coefficient determinant over all such H. For rational 0<theta<=1/4, the construction below returns H and a rational upper certificate D_hat(U) satisfying

    det G_(Lambda_Z,H)<=D_hat(U)<=(1+theta)D_*(U).       (3)

For a supplied Lambda_Z, metric acquisition has classical cost polynomial in d, N, the numerical product DT, the number of written inequalities, written input bits, and 1/theta, with a fixed exponent on original input height. Actual coefficient acquisition and the final quantum canonical call retain the separate costs in Section6. The body used in (2) is the actual nonlinear image, not its convex hull.

## 2. Polynomial-size outer polygons in the linear reading

Clear both the actual source grade denominators and the chosen incumbent denominator before fixing the grade search. Exact convex quadratic minimization on P yields its rational minimizer p and E=q(p). Empty and tangent grades are handled directly. For

    U_0=(floor(D_q E)+1)/D_q,

the reviewed original-cap construction acquires a rational inner ball in C_(U_0), provided U_0 does not exceed the incumbent. Its radius and a common outer radius have polynomial binary length. These bounds remain valid at every larger tested grade. They depend on the written original source, not a minimum.

At each embedding the linear image

    K_sigma(U)=sigma(Y(C_U))

is convex. The support-polygon theorem acquires actual supporting-point charts and an outer polygon B_sigma, or an exact-line outer segment, such that

    K_sigma contained in B_sigma
      contained in c_sigma+(1+delta)(K_sigma-c_sigma),
    c_sigma in K_sigma.                                (4)

It uses original convex support queries with every original inequality retained. A constant-aspect chart gives O(1/delta) sides, polynomial-bit coefficients in one ordered real field, and polynomial cost in the written data and 1/delta. Conjugate embeddings are mirrored. No nonlinear support query has been invoked in obtaining (4).

## 3. Uniform extrapolation for every coefficient matrix

Suppose Q=H^(-1) is feasible in (2) on K_sigma. For x in K_sigma define the real polynomial

    p_x(t)=v(g_sigma(c_sigma+t(x-c_sigma))-sigma(z))^t Q
                 bar(v(g_sigma(c_sigma+t(x-c_sigma))-sigma(z))).

Its degree is at most 2DT, and 0<=p_x(t)<=1 for0<=t<=1 by convexity of K_sigma. The elementary Chebyshev extremal inequality on this real interval gives

    p_x(1+delta)<=C_delta,
    C_delta=T_(2DT)(1+2delta),
    log C_delta<=8(DT)^2 delta.                         (5)

Here T_j denotes the j-th Chebyshev polynomial, not the degree parameter T. Its value in (5) is an exact positive rational when delta is rational. The extremal inequality follows by comparing a hypothetical excess with a multiple of T_j at its j+1 alternating extrema; the extra outside agreement would force too many zeros. The logarithmic bound follows from arcosh(1+2delta)<=2sqrt(delta) and log cosh(t)<=t^2/2.

Every point of B_sigma has the radial representation in (4). Consequently Q/C_delta is feasible on the entire polynomial image g_sigma(B_sigma). This estimate holds uniformly over EVERY feasible Q, independently of its smallest eigenvalue, g's local derivative, or a condition number of the nonlinear image. The polynomial image itself need not be convex, and no statement that g preserves radial dilations is used.

Choose

    delta=theta/[32 N u (DT)^2].                        (6)

If D_*B is the optimum ordinary coefficient determinant on the larger polygon images, then

    D_*(U)<=D_*B<=C_delta^(Nu)D_*(U)
                         <=exp(theta/4)D_*(U).          (7)

The exponent Nu is the ordinary determinant exponent of scalar multiplication of a native-rank-u coefficient metric. It is not a squared-normalized determinant exponent.

## 4. Exact separation and conditioned matrix acquisition

For Q positive semidefinite, the function

    Phi_Q(w)=v(g_sigma(w)-sigma(z))^t Q
                              bar(v(g_sigma(w)-sigma(z)))

is a sum of squared absolute holomorphic or antiholomorphic polynomials. It is subharmonic. Its maximum on a polygon therefore lies on the boundary. Restriction to each edge gives a real polynomial of degree at most 2DT. Exact univariate sign determination finds an algebraic violating point or certifies the point bound. A segment is handled by the same univariate procedure. A constant restriction has an immediate exact test.

All coefficients lie in the same written ordered real field at that embedding. The inherited root isolation and positive-violation separation bounds have polynomial degree and bit cost in N, DT and the written data. If an algebraic evaluation normal a violates a rational query Q by Delta>0, approximate a rationally within epsilon_a, with 2R_out epsilon_a<Delta, where R_out bounds the feasible matrix coordinates. The inflated cut

    a_tilde dot X<=1+R_out epsilon_a

contains every feasible matrix and strictly excludes Q. Its central weakening is therefore valid. No exact algebraic optimizer or product of optimizer fields is required.

Here are explicit reasons the needed compact matrix bounds have polynomial binary size. Fix a rational line segment in the pre-energy inner ball, with nonzero rational direction e. The field element alpha=Y_lin(e) is nonzero. Along this line, g(Y(c)+t alpha)-z is a nonconstant field polynomial of degree D, with nonzero leading coefficient at every embedding. At DT+1 distinct rational parameters inside the segment, at least T+1 of its values are distinct: each fixed value has at most D inverse images. Choose T+1 distinct values by exact field equality tests. Every embedding preserves their distinctness. The resulting u by u Vandermonde evaluation matrix V is invertible at all embeddings.

Every feasible Q satisfies

    Q<=M I

for a rational M bounding u times tr((bar(V)V^t)^(-1)) at all embeddings. Exact field inversion and coefficient-height bounds acquire such M with polynomial binary length. The DT+1 rational points, their g-values, and all matrix entries have polynomial height in DT,N and original bits. This is a finite source-derived interpolation construction, not a sample from unknown cap words.

A common bound on |w| over all incumbent linear images and their outer polygons gives a rational bound R_Z>=1 on |g_sigma(w)-sigma(z)|. Its logarithm is polynomial in D and written heights. Thus

    Q_0=diag(1/(u R_Z^(2j)))_(j=0)^T

is feasible. Its positive rational determinant, together with M, supplies the usual rational least-eigenvalue and interior-ball bounds. These are fixed before energy search. Different degrees and centers merely change their polynomial bit sizes.

The reviewed rational central-cut determinant algorithm now supplies local near-optimal Q in polynomial time, including all edge queries. Compatible inverse-Fourier interpolation, downward rescaling of Q, and inversion acquire one H over K, with the prescribed exact point bound at every embedding. Run this matrix acquisition with ordinary-determinant loss at most 1+theta/4. Combining it with (7) yields

    det G_(Lambda_Z,H)<=D_hat(U)
       <=(1+theta/4)exp(theta/4)D_*(U)
       <=(1+theta)D_*(U),                              (8)

as asserted. Conjugate target matrices are mirrored before interpolation. Small denominators and very narrow original caps cost binary precision, not numerical denominator scans.

## 5. Original-grade search and complete word recovery

The sets g_sigma(K_sigma(U)) are nested as U increases, even when they are nonconvex or g is not injective. Hence D_*(U) is nondecreasing. Constructed polygons and D_hat(U) need not be monotone. The robust integer-grade bisection remains valid: if an original first in the chamber has grade mu and

    D_*(mu)<1/(1+theta),                               (9)

then every tested positive-volume grade U<=mu returns a passing certificate D_hat(U)<1. Empty/tangent branches retain their direct treatment. Start with the artificial lower YES at0 and upper NO one past the cleared incumbent index. Every encountered NO is above mu, and the terminal last YES is at least mu and has its actual passing metric, unless a tangent word has already supplied the answer. No numerical grade scan or knowledge of mu is used.

Call the canonical coefficient-prefix algorithm only on the final passing cap, at native rank u=T+1, with its charged completeness-confidence budget. Integral evaluation and the strict determinant gate give a nonzero polynomial P0 in Lambda_Z vanishing on every actual cap word. The composition

    F(X)=P0(g(X))                                      (10)

is nonzero and has degree at most DT, since g is nonconstant. Factor F over K, list every K-root, invert the written rational packing Y, and check original lattice or affine membership, every original inequality, and the unchanged original objective. Discard zero for shortest-word comparison. A root can have several inverse g-images; factoring (10) includes all of them, with their total number at most DT. There is no additional unknown-root hit probability. Exact output checks do not certify completeness outside the allocated confidence event.

Thus a passing injective original cap has at most DT source words, not necessarily at most T. The metric may have only T distinct feature values while retaining several original words above each one. A constant P0 on a nonempty captured cap is impossible; constant, failed-factor, and failed-membership branches are nevertheless fully processed.

## 6. Actual module formation and full cost

The substitution map P0(S) -> P0(g(Y(x))) is injective on the formal degree-at-most-T space. Indeed the actual unbounded source contains an infinite rational line of lattice points with nonzero packed direction; a nonzero univariate composition cannot vanish on all of them. Therefore Lambda_Z has the full native rank T+1, without an unpriced formal-identity quotient.

In integer coordinates on L, each feature (g(Y(x))-z)^j is an explicit field-valued polynomial of total degree at most DT. The ordinary multivariate Newton/forward-difference construction acquires the exact R-span of all its evaluation columns from the finite total-degree index set. Taking its actual integral coefficient dual yields (1). Denominators of Y, g, z and the affine origin are included. The generic classical cost is

    (d+N+DT+1)^(O(DT+1)) poly(original written bits),    (11)

with a fixed exponent on those original bits. This is not asserted polynomial in the numerical product DT.

When Y(L) is a unary fractional R-ideal, the published P-ordering construction instead acquires the whole scalar integer-valued module through degree DT in polynomial numerical N,DT and bit cost. Form the explicit substitution matrix into that degree-DT bank and compute its exact module preimage. This gives Lambda_Z at the same polynomial classical cost. The temporary scalar bank has native rank DT+1, but it is used for classical arithmetic only; no quantum filtration at that rank is called.

For a supplied module, the metric cost is polynomial in d,N,DT, written inequality count, original heights and 1/theta. The final coefficient call has native rank T+1 and the inherited bound

    exp(O((T+1)^4 log^2(2N)+(T+1)^8))
                  poly(acquired heights, confidence bits).          (12)

Classical number-field factorization and exact original inverse checks in (10) have polynomial numerical degree DT, field degree and output-bit cost. Every grade query and false root is counted. A bounded chamber portfolio multiplies these costs by its written size, with the total completeness error allocated across all quantum calls. The theorem supplies no first-bearing passing chamber on arbitrary input.

## 7. Prior scope

The operative [support-polygon theorem](FULL_CONVEX_CAP_METRICS_FROM_SUPPORT_POLYGONS.md) has reviewed source SHA256 a9900b48a23d6fdcadbd2351581f1f2ea141293b9f6e5d2cfaf6a8376ce81471. Its original-cap support, conditioning, geometric charts, ordinary determinant normalization and robust grade search are retained. The polynomial-degree rational optimizer and algebraic-cut conversion are developed in the published [exact-edge-separation proof](POLYNOMIAL_DEGREE_RECTANGLE_METRICS_BY_EXACT_EDGE_SEPARATION.md), reviewed source6bbc499c. The generic actual additive-source arithmetic is the published [scalar-packing construction](SCALAR_PACKING_ORIGINAL_CAP_GRAMS_AND_FIXED_RANK_WORD_READOUT.md); unary acceleration is the published [P-ordering value-acquisition interface](Q_ORDERING_JOINT_E_VALUE_MODULES.md), with the [divided-power specialization](DIVIDED_POWER_Q_ORDERING_VALUE_ACQUISITION.md).

Polynomial-feature optimal design, simultaneous bounds for all combinations, and compatible cyclotomic interpolation already occur in [automatic mixed-relation optimal design](OPTIMAL_DESIGN_FOR_AUTOMATIC_MIXED_RELATION_CAPTURE.md) and [optimal design on caps](OPTIMAL_DESIGN_ON_CAPS_AND_CONSTANT_DEGREE_CAPTURE.md). The present extension does not claim those principles as new. Its precise composition replaces the scalar linear evaluation by a written nonconstant holomorphic g while retaining every original convex inequality, polynomial numerical-degree metric cost, native quantum rank T+1, and an explicit degree-DT original-word reader.

No diagonal quadratic profile-to-word terminal, arbitrary nonlinear convex-hull acquisition, or uniform passing metric is inferred.
