# Acquiring fixed-degree rectangle metrics and original words

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026.

For a fixed scalar polynomial degree, this note acquires a coefficient metric within any specified relative ordinary-determinant margin of the best local rectangle metrics. The input supplies the source and the rectangles, not the metric. Exact real-algebraic decisions, rational approximation and one-field interpolation suffice. The resulting conservative test is monotone in the original energy, so the unknown minimum grade need not be scanned numerically. No passing rectangle is asserted for arbitrary inputs.

## 1. Actual source, fixed basis and rectangles

Let K=Q(eta) have dyadic degree N>=2, let R=Z[eta], and let Y map an actual d-dimensional rational lattice L injectively into K, with d>=1. The ordinary source may be a fractional ideal, a fixed-rank marked module packed into K, or a positive-dimensional additive affine source with its offset retained. A zero-dimensional source is tested directly. Let q be its original rational positive form. Fix T>=1 and u=T+1, and acquire the full coefficient module

    Lambda={P in K[X], deg P<=T: P(Y(L)) subset R}.       (1)

For an affine source, Y(L) in (1) denotes that entire affine set. Its integer-valued module is still an R-module of native rank u. Full-source Newton evaluation acquires (1); the native q-ordering shortcut applies when the source is a unary ideal. No coefficient module integral only on a finite cap is used.

Fix a center z in K before varying the energy. Use the coefficient basis

    Phi(X)=(1,X-z,...,(X-z)^T)^t.

Write K_Lambda for the exact rational determinant of the ordinary normalized-trace Gram on the actual Z-basis of Lambda when its coefficient Hermitian matrix is the identity. This is an ordinary determinant, not a squared normalized scale.

At each conjugate pair of embeddings supply rational rectangle widths A_sigma(U), B_sigma(U), enclosing

    sigma(Y(C_U)-z) subset
        [-A_sigma(U),A_sigma(U)] + i[-B_sigma(U),B_sigma(U)],                 (2)

where C_U is the original physical body through energy U. The widths are nondecreasing in U. Their evaluation has polynomial bit cost and they satisfy fixed pre-energy bounds

    0<a_0<=A_sigma(U),   0<b_0<=B_sigma(U),
    A_sigma(U)<=A_max,  B_sigma(U)<=B_max.                (3)

Conjugate places use the same widths. All bounds are rational and written; their numerical sizes may be exponential in their bit lengths.

These hypotheses have a source-only implementation for the reviewed cap bodies: choose the original quadratic minimizer p on a written box and z=Y(p), fix rational approximations to the local real and imaginary functionals, and fix positive support grids before U. Exact convex quadratic feasibility determines the largest feasible grid value for each signed functional. Add the next grid step and the fixed functional-error allowance. Taking the two signed maxima gives (2), with monotone widths and strict positive grid floors. The enclosing source box supplies the fixed upper bounds. Empty and tangent bodies are handled directly. This is the same conservative support construction as the reviewed monotone-energy and local-ellipse proofs.

## 2. The local optimization problem has written compact bounds

Put v(w)=(1,w,...,w^T)^t. For a Hermitian positive matrix H on coefficients, write Q=H^(-1). The squared evaluation norm is

    v(w)^t Q bar(v(w)).                                  (4)

The conjugations in (4) follow from P=a^t v and coefficient norm a* H a. For one rectangle define

    m_sigma(U)=min det H
      subject to v(w)^t H^(-1)bar(v(w))<=1
      for every w in that rectangle.                    (5)

Equivalently maximize det Q. The same problem is used independently at each place; no algebraic optimizer is supplied.

There are uniform rational bounds on all the required matrices. Choose u distinct rational nodes t_j in [-a_0,a_0] and form V=(v(t_0),...,v(t_T)). It is invertible. The constraints at these real nodes imply

    tr(Q V V^t)<=u,
    0<=Q<=M I,   M=max{1,u tr((V V^t)^(-1))}.            (6)

Indeed V V^t is positive and its least eigenvalue is at least the reciprocal of the displayed inverse trace. Take R_*=1+A_max+B_max and

    Q_0=diag(1/(u R_*^(2j)))_(j=0)^T,
    ell=det Q_0=u^(-u) R_*^(-T(T+1)),
    delta=ell/(2 M^(u-1)).                               (7)

The matrix Q_0 is feasible on every rectangle. Every maximizing Q therefore has determinant at least ell; (6) makes its least eigenvalue at least 2delta. Consequently (5) is attained, and its optimum is unchanged if we impose

    delta I<=Q<=M I.                                    (8)

Compactness and continuity justify attainment, including boundary optima. The rational numbers in (6)--(8) have bit length polynomial in T and the original rectangle data. Tiny physical widths cause only logarithmic precision costs.

## 3. Exact local feasibility and its bit contract

For a positive rational trial r, decide

    exists Hermitian Q:
       delta I<=Q<=M I, det Q>=1/r,
       for all (a,b) in [-A,A]x[-B,B],
          v(a+ib)^t Q bar(v(a+ib))<=1.                  (9)

A Hermitian u-by-u matrix has u^2 real coordinates. Positive semidefiniteness in (8) is expressed by all principal minors; their 2^u count is charged. After positive denominator clearing, all coefficients in (9) are integers. There are two quantifier blocks, of sizes u^2 and 2, with polynomial degree O(T) and exp(O(T)) defining polynomials. No coefficient-field embedding occurs inside (9): its rectangle, unknown matrix and monomial coordinates are entirely real rational data.

We use the fixed-block quantifier-elimination theorem in Basu's survey, September 4, 2014 version, Section 2.5.2, Theorem 2.27, PDF page 16. Its arithmetic bound is singly exponential for this fixed block structure, and its intermediate integer bit bound is linear in the input coefficient bit bound times a degree-dependent factor. Thus (9) is decided deterministically in

    exp(poly(T)) poly(written rational bits),             (10)

with an absolute exponent on the bit-size factor. This also applies after adding coordinate-box inequalities for Q. The version and theorem number matter: the earlier 2011 file numbers this result Theorem 2.18. [Basu, exact fixed-block quantifier elimination and bit bound](https://www.math.purdue.edu/~sbasu/raag_survey2011_final-sep4-2014.pdf#page=16)

This import is an exact rational decision procedure, not a numerical SDP oracle. Singular feasible boundary sets and equality in the determinant threshold are included.

## 4. A fixed floating grid, with no numerical-size enumeration

Choose an integer precision p>=1 before varying U. Choose an integer E bounded numerically by a polynomial in the bit lengths of (6)--(7), so that

    2^(-E)<M^(-u)<=m_sigma(U)<=ell^(-1)<2^E             (11)

for all places and energies. Form the ordered rational grid

    r_(e,j)=2^e(1+j/2^p),
    -E<=e<=E,   0<=j<2^p.                              (12)

The grid is represented by the binary index (e+E)2^p+j, not enumerated. Each value has O(E+p) bits; each index has O(log(E+1)+p) bits. Consecutive values have ratio at most 1+2^(-p).

Predicate (9) is false exactly below m_sigma(U) and true at or above it. Binary search for the first feasible grid point produces a rational r_sigma(U) satisfying

    m_sigma(U)<=r_sigma(U)<=(1+2^(-p))m_sigma(U).         (13)

It uses O(log(E+1)+p) decisions. In particular, large p never causes 2^p trials or exponentially long powers of a near-one rational number.

As U increases, the rectangle expands, the feasible matrices decrease, and m_sigma(U) is nondecreasing. The grid is fixed, so r_sigma(U) is also nondecreasing, including equality endpoints. This monotonicity does not require any chosen optimizer matrix to vary monotonically.

## 5. Rational approximations to feasible matrices

After choosing the final energy, obtain approximate local witnesses for (9) at r_sigma(U). Start with the coordinate cube [-M,M]^(u^2). Bisect one coordinate interval at a time and retain a closed half for which (9), with all current box constraints, remains feasible. The current feasible set is nonempty and compact. After enough bisections every coordinate interval has the chosen rational width, and the midpoint matrix is within that width of at least one common feasible matrix Q_sigma^*. The separate coordinate choices do not silently use different final witnesses.

This construction uses only rational decisions of the same two-block type. It does not construct or multiply algebraic optimizer values. In particular

    det Q_sigma^*>=1/r_sigma(U),
    delta I<=Q_sigma^*<=M I.                            (14)

Mirroring one chosen witness to the conjugate place is valid because the rectangle is conjugation-symmetric. Fix rational 0<epsilon<1/4. Take coordinate boxes fine enough that the Hermitian midpoint matrices have operator error at most epsilon delta/2 from these witnesses. For example component width epsilon delta/(4u) is sufficient, allowing both real and imaginary parts.

Approximate these matrices simultaneously by one Hermitian matrix Q_hat in M_u(K), with additional operator error at most epsilon delta/2 at every embedding. Here is an explicit arithmetic implementation. For each matrix entry, mirror the target values under complex conjugation and apply inverse Fourier interpolation at the N roots eta^(2k+1). The power-basis interpolation coefficients are real; approximate each by a rational number with error at most epsilon delta/(16Nu). Summing N coefficient errors bounds every local entry error by epsilon delta/(16u), and the operator error by epsilon delta/16. Certified root-of-unity evaluation is included in that coefficient tolerance. Apply (Q_hat+bar(Q_hat)^t)/2 if necessary; Hermitian symmetrization preserves the operator error bound.

Only rational coefficients and certified root-of-unity approximations are used. Required binary precision is polynomial in N,T, the written heights, and log(1/epsilon). There is no field containing independent radicals from all embeddings. Combined with (14), the construction gives

    (1-epsilon)Q_sigma^*<=sigma(Q_hat)<=(1+epsilon)Q_sigma^*.

Set

    Q=Q_hat/(1+epsilon),    H=Q^(-1),
    kappa=(1+epsilon)/(1-epsilon).                       (15)

Then Q is a positive compatible K-Hermitian matrix, sigma(Q)<=Q_sigma^*, and

    v(w)^t sigma(Q)bar(v(w))<=1,
    det sigma(H)<=kappa^u r_sigma(U)                    (16)

on every rectangle. Thus the actual coefficient metric has point factor one, exactly, not merely approximately.

## 6. The rational ordinary-determinant gate

For any compatible H in the fixed coefficient basis, normalized-trace restriction gives

    det G_(Lambda,H)=K_Lambda product_sigma det sigma(H).                    (17)

The product includes all N embeddings, so each conjugate pair contributes twice. This identity already includes the actual coefficient ideal or additive-module index in K_Lambda. No fictitious raw free coefficient module is substituted.

Define the exact rational conservative quantity

    D(U)=K_Lambda kappa^(Nu) product_sigma r_sigma(U).     (18)

If D(U)<1, (16)--(17) give an actual metric with ordinary determinant below one and evaluation norm at most one on every protected image. Its squared normalized determinant is det(G)^(1/(Nu)), also below one. The standard strict canonical prefix below slope one is therefore nonzero. Successive semistable quotient contraction of each integral evaluation map makes the entire prefix vanish on every actual source word in C_U.

Factor any nonzero polynomial in that prefix over K. Enumerate all its at most T field roots, apply the exact rational inverse of Y, and test original source membership, the original chamber and original q. Discard zero when searching for a shortest word. No root-hit probability or radical/Groebner assumption is used. As usual, any passing cap contains at most T actual words, counting zero if it belongs to the cap.

The only probabilistic part of this final step is the already priced canonical-filtration algorithm. Exact feasibility, matrix synthesis and original-word filtering are deterministic. The constant or empty-root case is a paid false branch.

## 7. Completeness up to a specified determinant margin

Define the product optimum

    D_*(U)=K_Lambda product_sigma m_sigma(U).             (19)

This is an analytical number; the algorithm never constructs its algebraic product. It is the infimum ordinary determinant over all compatible K-metrics with point factor one on the same full rectangles. One direction follows from the independent local optima. The reverse infimum statement follows from the simultaneous approximation (15) with arbitrarily small rational error.

Given a rational 0<theta<=1/4, set

    epsilon=theta/(16Nu),
    choose p with 2^(-p)<=theta/(8N).                   (20)

For these choices, log kappa<=3epsilon and log(1+2^(-p))<=2^(-p). Consequently

    1<=D(U)/D_*(U)
       <=kappa^(Nu)(1+2^(-p))^N<=1+theta.              (21)

For the last bound the logarithm is at most 5theta/16<theta/2, and exp(theta/2)<=1+theta in the stated range. All powers and products used in (18) are rational with polynomial binary length.

Thus D_*(U)<1/(1+theta) guarantees a passing acquired metric. In particular, if ANY compatible metric on this same entire rectangle family has point factor A and

    det G_(Lambda,A H)<1/(1+theta),                     (22)

then this algorithm passes: A H has point factor one, so its determinant bounds (19) from above. For the earlier degree-T Chebyshev metric one may take A=u. The comparison concerns the same entire rectangles, not an arbitrary smaller cap whose enclosing rectangle may lose information.

The slack theta controls the ORDINARY determinant, not its normalized Nu-th root. Its cost is polynomial in log(1/theta), so an exponentially small written margin is still allowed. No promise is made to decide whether an unrestricted algebraic product is infinitesimally below one with no charged margin. A supplied height bound on a passing compatible rational-field metric is an alternative quantitative promise: the actual ordinary Gram determinant is rational of bounded bit height, hence any strict gap from one is at least 2^(-poly(that height)). A preselected theta below that gap yields (22). This does not require supplying the metric itself.

## 8. Monotone original-energy search

All support grids, z, M, delta, determinant grids and precision choices are fixed before the energy search. Formula (18) is nondecreasing because each r_sigma(U) is. Neither the actual synthesized matrix nor a normalized volume Gram is asserted to be monotone.

Clear the ordinary original Gram denominators once, obtaining q(L) subset D_q^(-1) Z. Supply any actual nonzero incumbent of original energy U_max. Its grade index D_q U_max has polynomial binary length. For a written chamber, exact quadratic minimization determines the real minimum energy E. Empty bodies are assigned a passing Boolean value. The tangent grade is also assigned true regardless of membership; its unique point is independently checked once whenever E<=U_max, and any verified nonzero candidate is retained. Positive-volume bodies use (18). These conventions preserve an initial passing interval, whether or not the tangent point is integral, and they do not require the binary search itself to visit E.

Binary search the integer grades from zero through the incumbent for the largest passing value. If the conservative test passes at the original minimum on a first-bearing chamber, the final retained cap contains a first. Only at that final energy synthesize Q and run one canonical-prefix/root reader. Every chamber in a paid finite bank is processed, including all empty, failed and rootless trials; the smallest verified nonzero original output is returned. No numerical scan through a large denominator or grade interval occurs.

For an affine source, clear its actual quadratic grade denominator in its integer coordinates. Offset and constant terms are included. The same argument applies. A passing optimum promised only after an unpriced choice of an occupied chamber is not an input-acquired guarantee; the chamber bank and all its trials must be charged separately.

## 9. Costs and exact scope

Let beta include the original lattice, packing and inverse, box or affine-source data, incumbent, support-approximation grids, the written rational slack theta, and the actual coefficient-module description. Thus an unnecessarily long encoding of theta is charged too; the displayed log(1/theta) records its additional accuracy dependence. The coefficient module can instead be acquired with the previously proved costs: poly(N,T,beta) for a unary ideal by native q-ordering, or (d+N+T)^(O(T+1)) poly(beta) for an additive source by the ordinary Newton simplex.

The local feasibility and witness stage costs

    N exp(poly(T)) poly(d,N,beta,log(1/theta)),           (23)

with a fixed exponent on all written bit heights. The energy search adds a polynomial number of such decisions. Matrix interpolation, exact coefficient conversion and all false-root checks are polynomial in their actual written sizes. The sole canonical call per final chamber has native rank u over degree N, hence retains the separate cost

    exp(O(u^4 log^2(2N)+u^8))
                 poly(acquired height, confidence bits).                   (24)

Growing T is charged in (23)--(24), not treated as fixed for free. At fixed T these are strict quasipolynomial in the field dimension with a fixed original-height exponent. There is no exponential list of local orientation choices and no algebraic product of N separate optimal values.

This removes a supplied-metric assumption within the entire fixed-degree Hermitian class for a written family of whole local rectangles, up to the explicit margin. It neither proves that an arbitrary first-bearing rectangle passes nor acquires the finite first-shell value lattice. The source restriction, rectangle geometry and degree remain substantive inputs to the passing condition.

## 10. Sources and scope

The actual module, original inverse, support grids and energy-search interfaces are the [Chebyshev ellipse proof](CHEBYSHEV_ELLIPSE_METRICS_ON_SOURCE_ACQUIRED_CAPS.md), reviewed source SHA256 2be0495055c44f6a8dcba60a3fdca8ba05bd9d5110f42fd1885f373bdfb905d7; [monotone-energy proof](MONOTONE_ENERGY_SEARCH_FOR_CERTIFIED_ELLIPSE_CAPS.md), reviewed source SHA256 5259c46a21e4ba7958c30df0a8ae1a2d05b462eb5fe94bdbfbca4caa72a27e6e; [scalar-packed ellipse proof](SCALAR_PACKED_ELLIPSE_GATES_AND_MONOTONE_ORIGINAL_CAP_READOUT.md), reviewed source SHA256 a1e8dd105d9c35aae92bd2ee689075c92132de4f151a6628b27a7a158a4accb8; and [local product-radius proof](LOCAL_ELLIPSE_ORIENTATIONS_AND_PRODUCT_RADIUS_ORIGINAL_READOUT.md), reviewed source SHA256 fec92e9bb3423c6fbf3d4a7028a8a2418011bc17430d64111ead04d9525ffd38. These hashes identify the reviewed source drafts; the linked publication copies have documented editorial transformations. The common-field Fourier interpolation is also developed in the published [common-field whitener predecessor](COMMON_FIELD_WHITENERS_AND_JOINT_PROJECTIVE_CELLS.md).

Two published optimal-design predecessors were subsequently read in full: [OPTIMAL_DESIGN_FOR_AUTOMATIC_MIXED_RELATION_CAPTURE.md](OPTIMAL_DESIGN_FOR_AUTOMATIC_MIXED_RELATION_CAPTURE.md), SHA256 8395e702568842b28cc761045f71062fa50b7ce372abed52c5dfb49dcea31b6b, and [OPTIMAL_DESIGN_ON_CAPS_AND_CONSTANT_DEGREE_CAPTURE.md](OPTIMAL_DESIGN_ON_CAPS_AND_CONSTANT_DEGREE_CAPTURE.md), SHA256 a4932a5432f32d242e3366bc104f43297a566a9478f9494943cff8a9f7a91c17, both under research-audits/global-unconditional-audit-2026-12-06. They already acquire compatible all-combination design metrics on projected spheres and caps, price fixed-block real quantifier elimination with the SAME Basu2014 Theorem 2.27, and interpolate separate local matrices to one cyclotomic metric. The first also credits earlier prescribed-diagonal maxdet and local-product optimization work. Those ingredients are antecedents, not new general principles here.

The specific increment in this note is the complete comparison, within 1+theta in ORDINARY determinant, against the entire Hermitian metric class on the written rectangles; rational decision-only witness extraction without algebraic sample coordinates; the fixed floating-grid product test with monotone original-energy search; and complete scalar-field-root inversion on the actual source. This is a composition and quantitative sharpening of the prior machinery. It does not dominate the predecessors' distinct first-slope/unknown-numerator capture criterion: a proper low-slope term can pass even when a full determinant criterion does not. Any explicit comparison with a standard Chebyshev metric factory is likewise not a comparison against the earlier optimal-design family.

The exact quantifier-elimination theorem linked in Section 3 has all its hypotheses, two blocks, coefficient heights and expanded PSD constraints charged here. No generic numerical optimizer or approximate-feasibility oracle is assumed.
