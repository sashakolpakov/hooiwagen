# Certified small projections and optimal original-cap metrics

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026.

This note replaces a rectangular enclosure by a certified exact low-dimensional projection of an original quadratic cap. The certificate is an explicit minimum-energy lift. It can pass even when many omitted inequalities exclude other lifts of the same projected point. Once it passes, fixed-degree coefficient metrics are acquired within any specified relative ordinary-determinant margin of the best metric on the entire projected cap. The conservative determinant test remains monotone in the original energy. Two elementary controls separate this construction from bounding rectangles; neither is a new hard-source family.

## 1. Written source and the projection certificate

Let K=Q(eta) be a dyadic cyclotomic field of degree N>=2, with R=Z[eta]. Let an actual rational lattice or affine lattice source have coordinates y in R^d, d>=1, and let Y(y)=y_0+Y_lin(y) be a written injective rational affine map into K on rational coordinates. On the real body it denotes the affine extension into K tensor_Q R; each sigma(Y(y)) is its corresponding real-linear complex reading. The original positive objective has the form

    q(y)=E_aff+(y-p_aff)^t G(y-p_aff),                 (1)

where G is rational positive definite and p_aff,E_aff are rational. Offsets and constants are retained. Let

    P={y: l_j<=h_j(y)<=u_j, 1<=j<=m},
    C_U=P intersect {q<=U},                           (2)

where the h_j are rational affine readings and P is bounded. Exact rational affine-hull reduction and source intersection are performed first. Empty sources and zero-dimensional sources are checked directly; in the remaining coordinates P has nonempty interior. These operations do not replace the source lattice by the real body. Fix z in K, a degree T>=1, and a cap U_max before any energy search.

Choose one representative sigma of each complex-conjugate pair with sigma(i)=i. For a subset J of at most k reading indices, form the affine map

    f(y)=(Re sigma(Y(y)-z), Im sigma(Y(y)-z),
                                  (h_j(y))_(j in J)). (3)

All coefficients of (3) belong to the one ordered real field sigma(K^+). They have a common algebraic representation: real and imaginary parts of a in K are represented by (a+bar a)/2 and (a-bar a)/(2i), respectively. Take a maximal independent set of linear rows D_0 of (3), write its affine map as f_0, and retain the exact affine relations expressing the other rows from f_0. Put

    r=rank D_0<=k+2,     S=D_0 G^(-1)D_0^t.

The matrix S is positive definite. The complete joint image of the ellipsoid in (1) is described in its r independent coordinates t by

    (t-f_0(p_aff))^t S^(-1)(t-f_0(p_aff))<=U-E_aff.   (4)

The other coordinates of f are fixed affine functions of t. Intersect (4) with the retained interval bounds indexed by J, and call the resulting domain D_(sigma,J)(U). Its first two reconstructed coordinates give a complex number w(t).

The unique minimum-energy lift of t is

    y_min(t)=p_aff+G^(-1)D_0^t S^(-1)
                                      (t-f_0(p_aff)). (5)

This follows by writing any other lift as y_min+v with D_0 v=0. The two summands are G-orthogonal, so its energy is the left side of (4), plus E_aff, plus v^t Gv.

The source-only certificate is the exact statement

    for every t in D_(sigma,J)(U_max),
          l_j<=h_j(y_min(t))<=u_j for every j notin J. (6)

If (6) holds, then for every U<=U_max,

    f(C_U)=D_(sigma,J)(U),                            (7)

with the dependent coordinates restored. An actual point of C_U gives a point of the right side. Conversely (5), (6) and the retained bounds supply a point of C_U having every specified projected coordinate. The same certificate works at lower energy because the domains in (4) are nested and (5) is fixed.

Crucially, (6) asserts that ONE specified lift obeys the omitted inequalities. It does not assert that those inequalities hold on the whole ellipsoid, nor on every lift. No finite-shell occupancy is used.

All subsets of size at most k may be tried, at cost at most (m+1)^k per conjugate pair. Their order is fixed before the search; choose the first passing subset at that pair and mirror it to the conjugate embedding. There is no product enumeration over local subset choices. If no subset passes at a place, this factory declines that chamber. It does not conclude that the physical cap is empty. Failed certificates and empty intermediate domains are paid trials.

## 2. Exact decisions use only k+2 real projection variables

The coefficients of (4)--(6) are computed by rational linear algebra in K^+. Matrix inverses are field elements written in the ordinary power basis, not new algebraic extensions. Rank and dependent-row relations can be computed in that field; a nonzero field determinant stays nonzero at every embedding. All written heights are polynomial in the original bit height and the displayed dimensions.

For an exact real decision at sigma, add one variable xi constrained to the minimal polynomial of a fixed primitive element of K^+ and a rational interval isolating its chosen real embedding. Replace every field coefficient by its rational polynomial in xi. Thus (6), or its negation, has one field-parameter coordinate and at most k+2 geometric coordinates. Denominators are cleared by positive rational integers. No field containing independent radicals from different embeddings is formed.

The same device will be used below for a coefficient-matrix optimization. The two quantified blocks then have sizes u^2+1 and at most k+2, where u=T+1. Expanded positive-semidefinite constraints have 2^u principal minors. The polynomial degrees and coefficient heights are explicitly bounded by polynomial functions of N,T and the written input. Exact fixed-block real quantifier elimination therefore has a fixed exponent on the input bit height; its dimension-dependent factor is separately charged. The precise import is Basu's September 4, 2014 survey, Section 2.5.2, Theorem 2.27, including its integer-bit bound on PDF page 16. [Exact fixed-block quantifier elimination](https://www.math.purdue.edu/~sbasu/raag_survey2011_final-sep4-2014.pdf#page=16)

This is an exact decision contract, including equality and lower-dimensional projection domains. It is not an assumed numerical optimization or approximate-feasibility oracle.

## 3. Compact matrix bounds are fixed before the grade search

Let E=min_P q, and let p be its unique minimizer. Exact rational convex quadratic programming computes E,p with polynomial bit height. Rationality also follows from the active-face linear optimality equations. Clear the original objective in the actual integer source coordinates once, obtaining

    q(source) subset D_q^(-1) Z.

Before defining (8), the inner ball or any search grid, enlarge D_q to lcm(D_q, denominator(U_max)). An incumbent may lie outside the current affine source. This enlargement preserves the source grade inclusion and makes D_q U_max an integer of polynomial binary length.

The first possible original grade strictly above E is

    U_0=(floor(D_q E)+1)/D_q.                         (8)

If U_0>U_max, no source word of energy at most U_max can have energy strictly above E. The unique tangent point p is checked directly if relevant, and the chamber is finished. Otherwise the following bounds are constructed once at U_0 and work for every positive-volume grade subsequently searched.

Here is an explicit polynomial-bit inner ball, so arbitrarily thin caps are not hidden in a condition-number oracle. Rational linear programming supplies b and r_P>0 such that B(b,r_P) is contained in P; row l1 norms can replace Euclidean row norms in its constraints. Let Delta_0=U_0-E>0 and set

    lambda=min{1/2, Delta_0/[4(1+q(b)+q(p))]},
    c=(1-lambda)p+lambda b.

Then q(c)<=E+Delta_0/4 and B(c,lambda r_P) is contained in P. Write q(y)=y^t Gy+2g^t y+q_const. Choose rational A>=||G||_op and C>=||Gc+g||, and take

    r_0=min{lambda r_P/2,
                  Delta_0/[8(1+C+A)],1}.             (9)

For ||h||<=r_0, the increase 2C r_0+A r_0^2 is at most Delta_0/4. Thus B(c,r_0) lies strictly inside C_(U_0). Every number in (8)--(9) has polynomial bit height. In particular, log(1/r_0), not 1/r_0, is charged. For a single fixed rational cap U>E, the same construction uses U-E instead of (8).

Fix any rational coordinate direction e_1. Injectivity makes alpha=Y_lin(e_1) a nonzero field element. Choose u distinct rational t_j in [-r_0/2,r_0/2] and put

    z_j=Y(c+t_j e_1)-z,
    V=(v(z_0),...,v(z_T)),    v(w)=(1,w,...,w^T)^t.   (10)

These are source-body points at every subsequent grade; they need not be lattice points. The Vandermonde matrix V is invertible over K and at every embedding, because z_j-z_i=alpha(t_j-t_i) is nonzero. Put W=bar(V), so W W*=bar(V)V^t. This conjugation is required by the evaluation convention below.

If a positive Hermitian matrix Q has v(w)^t Q bar(v(w))<=1 on the exact local image, summing the constraints at (10) gives

    tr(Q sigma(W W*))<=u.

Let h=tr((W W*)^(-1)) in K^+. A rational house bound on h is obtained, for example, by summing the absolute rational power-basis coefficients, since every conjugate of eta has modulus one. Hence a single rational M>=max{1,u max_sigma sigma(h)} gives Q<=M I at every place. Its bit height is polynomial in N,T and the original data, including (9).

A rational R_*>=1 bounds |sigma(Y(y)-z)| on P for all sigma; it follows from coordinate bounds for the written bounded polytope and coefficient house bounds. The feasible matrix and lower bounds

    Q_0=diag(1/(u R_*^(2j)))_(j=0)^T,
    ell=det Q_0=u^(-u)R_*^(-T(T+1)),
    delta=ell/(2M^(u-1))                             (11)

are fixed before the search. Every local maximum of det Q has determinant at least ell and eigenvalues at most M, hence least eigenvalue at least 2delta. Compactness proves attainment, and restricting to delta I<=Q<=M I does not change the optimum.

## 4. The exact projected-cap metric and its rational acquisition

Acquire the actual full-source coefficient module

    Lambda={P in K[X], deg P<=T:
                         P(Y(source)) subset R}.      (12)

The entire unbounded lattice or affine lattice is meant in (12). The ordinary Newton simplex acquires it in (d+N+T)^(O(T+1)) poly(original bits); the native unary-ideal q-ordering algorithm has polynomial cost in N,T. Formal independence follows from any nonzero rational source direction. No finite first-shell module is presumed.

Use the fixed coefficient basis Phi(X)=(1,X-z,...,(X-z)^T)^t, and let K_Lambda be the exact ordinary normalized-trace Gram determinant of Lambda for coefficient matrix I. At a place define

    m_sigma(U)=min det H, H positive Hermitian,
       v(w(t))^t H^(-1)bar(v(w(t)))<=1
                         for every t in D_sigma(U).  (13)

The selected certificate makes this the optimization on the exact projected cap, not an outer rectangle. Projection multiplicities play no role.

For a rational positive trial R, decide existence of Hermitian Q satisfying delta I<=Q<=M I, det Q>=1/R and the universal inequality in (13). Section 2 prices that exact decision with the additional isolated real-field parameter. All principal minors, field coefficients and equality cases are included.

Fix p>=1 and an integer E_grid of polynomial numerical size in the bit heights of (11), so that

    2^(-E_grid)<M^(-u)<=m_sigma(U)<=ell^(-1)<2^E_grid.

Use the ordered grid 2^e(1+j/2^p), -E_grid<=e<=E_grid and 0<=j<2^p, represented by its binary index. Its first feasible point R_sigma(U) is found by binary search, with

    m_sigma(U)<=R_sigma(U)<=(1+2^(-p))m_sigma(U).      (14)

There are O(log(E_grid+1)+p) decisions, not 2^p trials. All grid values have O(E_grid+p) bits. Since the domains D_sigma(U) expand with U, both m_sigma and the fixed-grid R_sigma are nondecreasing.

Only at the final energy acquire matrix witnesses. Repeatedly bisect rational boxes for the u^2 entries of Q and retain a closed half having an exact feasible witness. The final midpoint is close to at least one common feasible Q_sigma^*, with det Q_sigma^*>=1/R_sigma; it does not assemble unrelated coordinate witnesses. Mirror the chosen matrix by complex conjugation at the paired place, whose actual image is the conjugate domain.

Take midpoint error at most epsilon delta/2 in operator norm. Simultaneously interpolate all entries to one K-Hermitian Q_hat with further operator error at most epsilon delta/2. In the cyclotomic power basis, inverse Fourier interpolation of conjugate-symmetric values has real coefficients; approximating each coefficient to epsilon delta/(16Nu) bounds every local entry error by epsilon delta/(16u). Certified root-of-unity evaluation and final Hermitian symmetrization preserve the stated allowance. Required precision is polynomial in the original bit height, N,T and log(1/epsilon); no compositum of optimal matrices is constructed.

Set

    Q=Q_hat/(1+epsilon), H=Q^(-1),
    kappa=(1+epsilon)/(1-epsilon).                    (15)

Then sigma(Q)<=Q_sigma^*, so the acquired compatible metric has point factor exactly one on every protected image and

    det sigma(H)<=kappa^u R_sigma(U).                (16)

## 5. Determinant completeness, monotone energy and original words

The exact ordinary determinant identity is

    det G_(Lambda,H)=K_Lambda product_sigma det sigma(H),

where the product includes all N embeddings. Define the rational conservative value

    D(U)=K_Lambda kappa^(Nu) product_sigma R_sigma(U).
                                                               (17)

For rational 0<theta<=1/4, choose epsilon=theta/(16Nu) and 2^(-p)<=theta/(8N), all before the search. If D_*(U)=K_Lambda product_sigma m_sigma(U), then

    D_*(U)<=D(U)<=(1+theta)D_*(U).                    (18)

Indeed the ratio is at most kappa^(Nu)(1+2^(-p))^N; its logarithm is at most 5theta/16<theta/2. Simultaneous interpolation with arbitrarily small error also shows that D_* is the infimum over compatible K-metrics on these same exact local images. Its algebraic product is never computed. The margin in (18) concerns the ORDINARY determinant, not its normalized root.

Thus any compatible point-factor-one metric on these images with ordinary determinant below 1/(1+theta) guarantees a passing acquired metric. A point-factor-A metric is compared after multiplying H by A. The theorem does not compare metrics on a smaller, unnamed set.

If D(U)<1, the actual coefficient lattice has a nonzero strict canonical prefix below squared slope one. Every evaluation at an actual protected source word is integral. The rank-one norm bound for a nonzero integral image is at least one; applying quotient contraction successively through the semistable prefix makes the WHOLE prefix vanish there. Choose a nonzero polynomial from it, factor over K, enumerate all at most T field roots, and apply the exact inverse of Y. Test original lattice or affine membership, all inequalities and original q. Discard zero for shortest-word search. This returns the complete nonzero physical intersection at that cap. Constants and empty root lists are paid false branches. In particular a passing cap has at most T source words, including zero if present.

The rational test (17) is monotone, although the synthesized H need not be. In an original-grade search, assign empty grades and the unique tangent grade Boolean true. Independently check the rational tangent point once when E<=U_max and retain any verified nonzero source word. All positive-volume grades begin at (8). Binary search to the largest passing grade below an actual incumbent; only there synthesize a metric and call the canonical-prefix/root reader. If the conservative gate passes at the minimum on a first-bearing chamber, the resulting cap contains a first, unless it was already obtained at the tangent point. If no lattice grade lies above E below the incumbent, the direct case in Section 3 applies. A written fixed cap can instead be processed without any energy search.

For a finite chamber bank, process every member and all failed certificates. Take the smallest verified nonzero original output, together with the incumbent. Conditional completeness of this operation requires a first-bearing member with the stated passing margin; it is not implied by singleton occupancy alone. The only probabilistic algorithm here is the separately priced canonical-filtration call. Its total completeness failure is assigned across all final calls in the bank. The exact real decisions, matrix synthesis and original checks have no sampling failure.

## 6. First control: a rotated Gaussian box defeats its axis enclosure

Take the Gaussian source Z[i], q(a+ib)=a^2+b^2, z=(1+i)/2, and U=2. Retain

    |a-b|<=6/5,     |a+b-1|<=1/100.                  (19)

These two readings already give a constant-dimensional exact projection. Put

    t=(a-b)/sqrt(2), s=(a+b-1)/sqrt(2),
    e=(1-i)/sqrt(2),  x-z=e(t+is),
    A=6/(5sqrt(2)), B=1/(100sqrt(2)), h=B/A=1/120.

The original objective is 1/2+t^2+s^2+sqrt(2)s. Its maximum on this box is 24601/20000<2, so the energy restriction removes none of it. Integer a+b must equal one and the odd integer a-b must be plus or minus one. Its actual words are precisely 1 and i.

Its axis-aligned bounding rectangle has both coordinates in [-21/200,221/200]. It contains 0,1,i,1+i, all of original energy at most two. No degree-two point-factor-one metric on that whole rectangle can have actual ordinary coefficient determinant below one: otherwise the prefix argument would produce a nonzero quadratic vanishing at four distinct Gaussian words. This assertion concerns the axis-aligned enclosure; the original rotated rectangle is the passing domain.

For a direct passing metric in the rotated coordinate tau=t+is, use the three real nodes -A,0,A. Their coefficient moment matrix is

    H_0=[[3,0,2A^2],[0,2A^2,0],[2A^2,0,2A^4]],
    det H_0=4A^6.                                   (20)

The squared evaluation dual is the sum of squared Lagrange functions at those nodes. On the real segment their sum is 1-(3/2)v^2+(3/2)v^4<=1, v=t/A. Moving the argument by an imaginary amount at most h changes the central Lagrange function by at most 3h and each of the other two by at most 2h, since h<=1. The triangle inequality in C^3 therefore bounds that evaluation by (1+5h)^2. Consequently

    H_tau=(25/24)^2 H_0,
    det H_tau=4[A(25/24)]^6=15625/8192<2.             (21)

Transform coefficients back by diag(1,e,e^2). Despite the notation sqrt(2), the resulting H is exactly Gaussian rational: its only off-diagonal entries connect degrees zero and two, e^2=-i, and A^2 is rational. No independent square root is an arithmetic input.

The full degree-two integer-valued module on Z[i] has basis 1,X,X(X-1)/(1+i), and raw ordinary index two. For completeness, write a polynomial as c_0+c_1 X+c_2 X(X-1). Evaluation at zero and one puts c_0,c_1 in R; evaluation at i then forces c_2 into (1+i)^(-1)R. Conversely X(X-1) is divisible by 1+i on every Gaussian integer because the residue field is F_2. Translation by the nonintegral z changes the coefficient basis by determinant one, so K_Lambda=1/4 remains exact. It does not assert raw R^3 is contained in the translated coefficient module.

The actual ordinary determinant is therefore

    (15625/16384)^2<1.                               (22)

Since 15625/16384<24/25, even theta=1/16 in (18) gives the strict conservative upper bound (17/16)(24/25)^2=9792/10000<1. The acquired degree-two reader returns the two original minima 1,i. This compares with EVERY metric on the stated axis enclosure, not merely with a particular Chebyshev factory. It does not compare with prior optimal design applied directly to (19).

## 7. Second control: many omitted constraints, an exact disk, no rectangle gate

Let K have dyadic degree N=n>=8 and take the ordinary coefficient norm q_0 on R. In the actual affine source fix the coefficient of 1 to one and the coefficient of eta^(n/2) to zero. The remaining d=n-2 coefficients y_j are integral. Impose |y_j|<=1/d for all remaining indices, and choose the written cap

    U=1+3/(8d),     z=1.                             (23)

At every complex place the two real rows mapping the remaining coefficients to sigma(x-1) have covariance (d/2)I_2: the full power basis has covariance (n/2)I_2, and deleting 1 and eta^(n/2) subtracts I_2. With J empty, the ellipsoid projection is exactly the disk

    |w|^2<=3/16.                                    (24)

Its minimum lift has coordinate y_j=(2/d)Re(overline(sigma(eta^j))w), so |y_j|<=sqrt(3)/(2d)<1/d. Certificate (6) therefore passes for ALL the omitted bounds. Those bounds are not redundant on the entire ellipsoid: the coordinate extreme sqrt(3/(8d)) exceeds 1/d because d>=6. This verifies the distinction in Section 1 on an actual many-facet input.

The full degree-one coefficient module in basis (1,X-1) is R^2. Indeed the affine source contains 1, and its difference module contains eta, a unit; its ideal span is R. Thus no affine integer-valued index gain is being used. The compatible metric

    H=diag(2,3/8)                                   (25)

has point factor one on (24), local determinant 3/4, and actual ordinary determinant (3/4)^n<1. The degree-one reader returns the sole word 1. For example any theta<=1/4 preserves a strict passing margin.

Every rectangle enclosing this disk, at any orientation or center, has both half-widths at least sqrt(3)/4. For a centered degree-one rectangle, symmetry removes the off-diagonal of Q without reducing det Q. Writing its diagonal as alpha,beta, the constraint is alpha+beta(A^2+B^2)<=1, so det H>=4(A^2+B^2). Translation and unit rotation of a degree-one coefficient basis have determinant of modulus one; hence the same minimum depends only on the half-widths. Every enclosing rectangle therefore has local optimum at least 3/2, and its full ordinary determinant test fails.

This is a fixed-cap geometric separation even from rectangles with freely chosen orientation. The affine tangent point 1 is already integral, and the cap in (23) lies below the next integral grade. A minimum-grade optimizer would return that tangent point directly. Accordingly this example claims neither a new difficult search family nor a benefit over the direct tangent branch; it demonstrates the exact projection and determinant gain without a coefficient-module gain.

## 8. Cost and relationship to earlier design constructions

Let beta include the original lattice and affine offset, q, Y and its rational inverse, all inequalities, the incumbent or written cap, z, theta, and the actual coefficient description if supplied. Arithmetic field and inner-ball heights are polynomial in d,m,N,T,beta. For fixed T,k, certificate acquisition, exact local decisions, determinant-grid searches, witness extraction and compatible interpolation have polynomial cost in d,m,N,beta, with an absolute exponent on beta. More generally a safe displayed bound for these stages is

    N(m+1)^k exp(poly(T+k))
          (d+m+N+T)^(poly(T+k)) poly(beta).           (26)

The polynomial exponent on beta does not depend on T,k. The original-grade search and the witness boxes add only polynomially many decisions in their written bit lengths. Large denominators, tiny positive gaps and small theta contribute logarithmic precision, not scans through their numerical values. The generic Newton acquisition cost stated after (12) is separate. Each final canonical call has native rank u=T+1 and degree N, with cost

    exp(O(u^4 log^2(2N)+u^8))
                         poly(acquired height, confidence bits).           (27)

At fixed T,k this remains strict quasipolynomial in the dimension with fixed original-height exponent. Growing T or k is explicitly priced. A certificate, a passing metric or an occupied member of a paid bank is not supplied for free.

The published [automatic mixed-relation optimal design](OPTIMAL_DESIGN_FOR_AUTOMATIC_MIXED_RELATION_CAPTURE.md) and [optimal design on caps](OPTIMAL_DESIGN_ON_CAPS_AND_CONSTANT_DEGREE_CAPTURE.md) already develop compatible contact-design metrics on exact projected spheres and caps using a few real forms, the same fixed-block real quantifier elimination, and one-field Fourier rounding. Those are antecedents. [Chapter 45](../../manuscript/advent-2026-working/ACQUIRING_RECTANGLE_METRICS_AND_RECOVERING_ORIGINAL_WORDS.md) and its [rectangle-metric proof](ACQUIRING_OPTIMAL_FIXED_DEGREE_RECTANGLE_METRICS_AND_ORIGINAL_WORDS.md) give quantitative 1+theta ordinary-determinant completeness, rational decision-only witness extraction and monotone energy search; the present proof retains those interfaces. The increment here is the explicit source-acquired minimum-lift certificate for retaining a bounded number of readings while omitting many others, its pre-energy compact bounds on the exact projection, and the two concrete enclosure separations. This is not a new general optimal-design principle and does not dominate a separate proper-first-slope criterion.

The operative companion proofs are [fixed-degree metric acquisition](ACQUIRING_OPTIMAL_FIXED_DEGREE_RECTANGLE_METRICS_AND_ORIGINAL_WORDS.md), [degree-two metrics from four tests](DEGREE_TWO_RECTANGLE_METRICS_FROM_FOUR_TESTS.md), [scalar packing and original-cap readout](SCALAR_PACKING_ORIGINAL_CAP_GRAMS_AND_FIXED_RANK_WORD_READOUT.md), and [actual affine-source coefficient gains and conditional moments](AFFINE_FIBER_COEFFICIENT_GAINS_AND_EXACT_CONDITIONAL_CAP_MOMENTS.md). The relevant constructions are reproduced above rather than relying on an unnamed projection or optimizer oracle.

All work was analytical proof development, static source reading and private text preparation. No mathematical programs, numerical experiments, tests, builds or repository/Git mutations were performed.
