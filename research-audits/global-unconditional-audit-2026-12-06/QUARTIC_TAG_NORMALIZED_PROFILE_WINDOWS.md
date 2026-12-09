# Short inverse-profile windows at a normalized unary cap

Analytical source note, 2026-12-09. All four full final source-copy reviews through (6), Sections 1--3, by author/Socratic peer, root, proof auditor and results auditor: PASS. This prices a fixed-relative-accuracy objective on supplied quartic tags, using a normalized original energy profile. It neither finds an attained tag nor turns relative approximation into exact-grade selection. No mathematical execution was used.

## 1. An original-height-independent profile range

Let K=Q(zeta) have dyadic degree n>=8, O=Z[zeta], tau(zeta)=zeta^(-3), and Phi(x)=x^3 tau(x). Supply a fractional O-ideal I and positive unary metric q(x)=av_K(alpha x bar(x)). Put

    g=GM_K(alpha) Norm(I)^(2/n), gamma=alpha^3 tau(alpha).

For any nonzero x in I, (x)I^(-1) is an integral ideal. Hence |Norm(x)|>=Norm(I), so for h=alpha x bar(x),

    GM_K(h)>=g.                                       (1)

Suppose the searched cap satisfies B<=C n g for a fixed positive rational C>=1. This is a written cap condition, testable by raising to the n-th power because g^n is positive rational. No original word is supplied by this condition. Set R=C n^2 and L=(n-1)log R. Since each conjugate of h is at most n q(x), every nonzero x through B has

    -(n-1)log R<=log(sigma(h)/g)<=log R,
    ||z||_infinity<=L, z_sigma=log(sigma(h)/g).           (2)

The lower bound follows by summing all logarithms, whose total is nonnegative by(1), and bounding the other n-1 terms above. Both n and original source data are retained; no global principal generator, unit normalization or balanced ideal basis is required. For fixed C, L=O(n log n), independent of original written bit height. Such a cap can cover the original minimum: the dyadic coefficient normalization gives ordinary Gram determinant g^n, and Minkowski applied to an orthonormal cube gives mu(I)<=ng. A rational upper approximation g<=g_+<=2g supplies the covering cap B=ng_+ with C=2, in polynomial written-bit cost. This cap construction does not find a word.

For y=Phi(x), put v_sigma=log(sigma(gamma)|sigma(y)|^2/g^4). Then

    v=(3 id+tau)z, ||v||_infinity<=4L.                 (3)

The permutation tau acts on embeddings. The use of the weighted profile h/g is essential; raw log|sigma(x)| can depend directly on the input height.

## 2. An explicit short inverse and relative objective

On real embedding vectors the convergent inverse is

    (3 id+tau)^(-1)=(1/3)sum_(j>=0)(-tau/3)^j.

For m>=1 let S_m=(1/3)sum_(j=0)^(m-1)(-tau/3)^j. Its norm is at most1/2, and

    ||(3 id+tau)^(-1)v-S_m v||_infinity
       <=||v||_infinity/(2*3^m).                       (4)

For any nonzero candidate y in K, define its continuous profile objective

    F(y)=g av_sigma exp(((3 id+tau)^(-1)v)_sigma),
    F_m(y)=g av_sigma exp((S_m v)_sigma).               (5)

For attained y=Phi(x), F(y)=q(x). For a general candidate this equality does not assert the existence of an original preimage.

Use certified approximate logarithms to retain only candidates with ||v||_infinity<=4L+2, while rejecting none satisfying(3): preliminary error at most1/4 and a unit guard band suffice. For 0<epsilon<=1/2 choose m such that

    3^m>=32(L+1)/epsilon.

Then (4) is at most epsilon/16 on the retained domain. Therefore exp(-epsilon/16)F(y)<=F_m(y)<=exp(epsilon/16)F(y). Allowing a further certified relative numerical error epsilon/16 in evaluating(5) yields rational lower/upper bounds for F(y) whose ratio is at most1+epsilon. In particular, this brackets the ORIGINAL q(x) for every attained cap tag.

## 3. Written cost and exact limitations

Each summand in(5) uses only m consecutive conjugates under tau. For fixed C,

    m=O(log(n+2)+log(1/epsilon)).                       (6)

The weights 3^(-j-1), signs and permutation indices are exact and have polynomial written height. Certified evaluation uses O(nm) logarithmic/exponential terms, plus ordinary field-embedding approximation, and has cost polynomial in n,m, original input/candidate height and log(1/epsilon), with an absolute exponent on the original height. No algebraic extensions for the fractional powers implicit in exp(S_m v) are formed. The guarded exponents have magnitude O(n log n), and multiplication by g is retained with its original bit cost. Repeated or cyclically wrapped terms can be combined; using(6) remains a valid conservative charge.

This is an exact error guarantee, not an exact symbolic objective formula from m taps. If energies lie in Delta Z and the task is to distinguish adjacent grades through B, a sufficient relative tolerance is smaller than Delta/(4B). In that use(6) becomes O(log n+log(B/Delta)); for binary B and a written rational Gram this can be linear in original bit height. Evaluation of a named candidate still has polynomial-bit cost, but a proposed n^O(m) search would NOT thereby have a fixed exponent on original height. The fixed-relative statement does not justify such a search at exact-grade precision.

Neither a polynomial-time objective nor the bounded partial inverse fibres in [ROTATION_INVARIANT_QUARTIC_TAG.md](../../ROTATION_INVARIANT_QUARTIC_TAG.md) acquire an attained value. Candidate counts, membership in Phi(I), and every proposed search or RANSAC branch remain charged separately. Complete coordinate value modules describe justified integral polynomial combinations, not an optimizer or a positive hit mass on attained short tags. The continuous objective can be small at unattained candidates, which must not be accepted as original words.

If a separate procedure produces finitely many candidates, the inherited exact fractional-tag inverter and original ideal/metric tests finish each branch with polynomial written-bit cost. Their success is not implied here. The present result is unary; coupled tags and original membership in higher rank retain their separate acquisition obligations.

The profile inequalities(1)--(4) and error bounds are proved above. Prior exact tag inversion and every-depth fibre bounds come from the tracked repository-root [ROTATION_INVARIANT_QUARTIC_TAG.md](../../ROTATION_INVARIANT_QUARTIC_TAG.md). All four full final source-copy reviews: PASS.
