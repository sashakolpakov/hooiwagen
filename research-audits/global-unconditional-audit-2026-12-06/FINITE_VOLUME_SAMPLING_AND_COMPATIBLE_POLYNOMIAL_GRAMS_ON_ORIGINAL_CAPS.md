# Finite volume sampling and compatible polynomial Grams on original caps

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026.

This note acquires, with the declared confidence, a compatible upper coefficient metric on the CONTINUOUS intersection of a rational box and the original rational energy ball. It uses bounded classical operations, exact convex quadratic optimization, a standard relative-volume approximation algorithm, and matrix concentration. Its sample points are rational and lie in the body. The upper-metric comparison is probabilistic, not certified by an exact output test. It does not assume a continuous random-point oracle, enumerate the body's lattice points, or acquire a finite first-shell value module.

The point-evaluation inequality is the convex-body bound independently derived in the companion cap note by Pieri and the parent. Its full short proof is included here. The new operation is a finite volume-to-metric construction which preserves the original energy cap and rational field compatibility. A measured canonical-prefix test remains necessary for obtaining a useful integral equation.

## 1. Written body and three exact geometric cases

Let n>=2 be dyadic, K=Q(zeta_(2n)), R=Z[zeta], and let V be an actual unary R-ideal in ordinary rational coefficient coordinates. Supply a rational confidence parameter 0<delta<1/2, a positive rational Gram G, rational U, and a positive-sided rational box

    B=product_(i=1)^n [l_i,h_i],       l_i<h_i.

The reference body is

    C={x in B : q(x)=x^t Gx<=U}.                         (1)

For a carry application, B is the closed rectangle of an actual normalized carry-one chamber, and q(x)=q_I(Fx) is the unchanged original objective. Final physical checks retain the exact half-open chamber. Neither a coefficient norm nor a surrogate objective replaces q in (1).

Use exact rational convex quadratic programming to acquire the unique minimizer p of q on B. The standard polynomial-time theorem of Kozlov, Tarasov and Khachiyan is the external optimization result used here. Strict positivity of G gives uniqueness. The optimizer is rational: after fixing its active box faces, the free gradient equations are a nonsingular rational linear system. Cramer's rule bounds its numerator and denominator lengths polynomially in the written input, without enumerating active sets. The cited algorithm, rather than active-set enumeration, finds it.

- If q(p)>U, the body is empty and is discarded.
- If q(p)=U, strict convexity gives C={p}. Check p in the actual source, exact chamber, and original filters, discarding zero as an SVP candidate; there is no volume normalization or sampling in this case.
- If q(p)<U, the body has nonempty interior and the following procedure supplies an explicit rational inner ball.

For the last assertion put Delta=U-q(p)>0, let b be the box midpoint, and choose

    t=min(1/2, Delta/[4(1+q(b))]),       z=(1-t)p+t b.

Convexity gives q(z)<=q(p)+Delta/4. The point z has distance at least t min_i(h_i-l_i)/2 from every box face. Acquire rational L>=max(1,||G||op) by the sum of absolute matrix entries, and R0>=max(1,sup_(x in B)||x||) by elementary endpoint bounds. Set

    r=min(1, t min_i(h_i-l_i)/4,
               Delta/[4L(2R0+1)]).                       (2)

For ||e||<=r, the box inequalities remain valid and

    q(z+e)-q(z)<=L(2R0+1)r<=Delta/4.

Thus the Euclidean ball B_2(z,r) is contained in C, strictly below its quadratic boundary. A rational outer radius R1 for C-z follows from B. Both log(1/r) and log R1 are polynomial in the written data. The same construction applies to every positive-sided rational subbox encountered later. If its minimum equals U, its intersection has zero volume; such a subbox is ignored only by the sampler. Boundary lattice words in the original body remain protected by the pointwise inequality below.

## 2. A uniform point-evaluation factor

For every compact convex body C in R^n with interior and every complex polynomial P of total degree at most T,

    |P(x)|^2<=A E_C|P|^2  for every x in C,
    A=binom(n+T,T)^2,                                   (3)

where E_C is normalized volume integration.

Here is the finite constant. On [0,1] with probability weight n t^(n-1), the Rodrigues polynomials

    J_j(t)=[j! t^(n-1)]^(-1)
                (d/dt)^j [t^(n+j-1)(t-1)^j]

have endpoint value (-1)^j binom(n+j-1,j) and squared norm n/(n+2j). Integration by parts proves orthogonality and this norm. Complex Cauchy--Schwarz in the resulting orthonormal basis gives

    |p(0)|^2<=sum_(j=0)^T [(n+2j)/n]
                  binom(n+j-1,j)^2 E|p|^2
             =binom(n+T,T)^2 E|p|^2.                     (4)

The last sum telescopes, since its j-th summand is the difference of binom(n+j,j)^2 and binom(n+j-1,j-1)^2 for j>=1. For any x in C, disintegrate volume into rays from x. Convexity makes each positive-length ray an interval; after scaling its radial coordinate to [0,1], its conditional density is exactly n t^(n-1). Apply (4) on each ray and integrate its angular weight. Zero-length rays have zero contribution. This also proves (3) at boundary points.

No moments or unknown maximizer are required to compute A. For T=O(log n), A=n^(O(T)) is quasipolynomial, and log A=O(T log(n+T)). The inequality applies to mixed physical degrees; no parity split is needed for this volume measure.

## 3. Relative perturbation without a small-eigenvalue estimate

Let f_1,...,f_u be a formally independent written K-polynomial basis of physical degree at most T. Discard a zero selected span, so u>=1. Its actual volume Gram at embedding sigma is

    H_sigma=E_C [bar(sigma(f_i)(x)) sigma(f_j)(x)]_(i,j).

It is positive definite, although its entries need not belong to K. Equation (3) says that every local evaluation outer product is bounded above by A H_sigma in Loewner order.

Rational approximation of sample points can be controlled relative to this unknown Gram. If B_2(z,r) is the inner ball in (2), then every degree-at-most-T complex polynomial obeys

    |D_v P(x)|<=2T^2 sup_C|P|/r
           for x in C and every real unit direction v.  (5)

For a unit real direction v, restrict P to the two segments from x to z+rv and z-rv. The endpoint Markov inequality on [0,1] bounds each directional derivative by 2T^2 sup_C|P|. For a complex derivative, multiply by a unit complex scalar making that derivative real and apply the real inequality. Subtract the two segment derivatives and divide by 2r. This proves (5); no identification of a complex coordinate-gradient norm with a real directional supremum is needed.

Consequently, for x,y in C,

    |P(x)-P(y)|<=2T^2 ||x-y|| sqrt(A) ||P||_(L2(C))/r.  (6)

In normalized local feature coordinates H_sigma^(-1/2), (3) bounds each evaluation vector by sqrt(A), and (6) bounds their difference by 2T^2||x-y||sqrt(A)/r. Their outer products therefore differ in operator norm by at most

    4T^2 A ||x-y||/r.                                  (7)

Thus replacing each point by ANY feasible point in the same cell of diameter at most r/(1024T^2 A) changes its normalized covariance by at most 1/256. This requires only logarithmic precision in 1/r and A. There is no inverse numerical least-eigenvalue factor or symbolic field containing independent square roots. For T=0 the features are constant and their Gram is acquired directly; below assume T>=1.

## 4. The explicit finite-bit volume interface

The external integration primitive is the Lovasz--Vempala volume algorithm, Theorem 1.1 in the cited primary paper. Given a well-bounded convex body with a weak membership oracle, it returns a relative-epsilon volume estimate with failure probability at most eta in time polynomial in n, epsilon^(-1), log(R1/r), and log(1/eta). The paper explicitly prices weak-membership arithmetic and finite digits. Only this numerical volume output is imported; a finite rational output is never claimed to be close in total variation to a continuous law.

For our bodies, rational membership is decided exactly by box comparisons and q(x)<=U. Equation (2) supplies an actual inner center/radius and an outer radius for each strict subbox. Translate and scale by rational r before applying the primitive; restore the volume factor r^n afterward. All transforms, membership arithmetic and output exponents have polynomial bit length. A fixed-dimensional exceptional case in the cited presentation can be padded by a unit box, which leaves volume unchanged. The algorithm's relative accuracy is numerical and is explicitly charged below.

This uses the primary convex-volume algorithm as a standard classical import, not as an unexplained oracle. Its own rounding and random-walk stages are those of that theorem. We do not infer logarithmic dependence on inverse relative accuracy from its sampling subroutine.

## 5. Rational finite-cell sampling, with every adaptive call charged

Let D_B=1+sum_i(h_i-l_i), an upper bound for the box diameter. Choose the least integer Lcell>=1 with

    D_B 2^(-Lcell)<=r/(1024 T^2 A),
    d=n Lcell.                                         (8)

There is a fixed binary partition tree of depth d: bisect each coordinate interval Lcell times. It need not be stored. A positive-volume leaf has a rational feasible representative, obtained by the exact minimizer/interior-point construction of Section 1 for that leaf. Every point of the leaf body lies within the diameter in (8) of this representative.

The IDEAL finite distribution assigns each leaf its exact volume divided by vol(C). It is precisely the law obtained by taking a uniform continuous point and replacing it by the representative of its cell. This distribution exists only in the proof; no volume is treated as exactly available.

To generate one actual sample, traverse the tree. At each node, solve the exact quadratic program for its two children. Discard zero-volume children, and, for every positive child, call the volume primitive with relative accuracy

    epsilon_vol=1/[2^14 A max(1,d)].                     (9)

If both children are positive, use their estimated volumes to choose a child. On accurate estimates the resulting Bernoulli probability differs from the exact volume ratio by at most 4 epsilon_vol. Round that probability to a dyadic rational within epsilon_vol and use the corresponding fixed finite bit register. A lone positive child is chosen without randomness. Invalid numerical estimates may be replaced by any fixed positive fallback; they are included in the declared estimator-failure event. Exact quadratic checks guarantee that every branch chosen in this way has a feasible representative. No physical-lattice membership is used in this traversal.

For the confidence proof, consider an auxiliary process which replaces an inaccurate volume estimate by its true volume. This replacement is only an analysis device. Each full sample has its own fresh independent random seed, so these auxiliary samples are independent. Every transition in the auxiliary process differs from the ideal transition by at most 5 epsilon_vol. Sequential coupling gives total variation distance at most

    5d epsilon_vol<=1/(1024 A)                           (10)

from the ideal finite-cell law. There is no conditioning on a global success event that would falsely assert independence afterward.

If s samples are planned, there are at most 2sd volume calls, even though their bodies are chosen adaptively. Give each call conditional failure allowance eta=delta/[16s max(1,d)]. The volume theorem is uniform over every written body reached, so a union bound makes the probability that actual and auxiliary processes ever differ at most delta/8. All exact optimization calls, false children, relative-volume accuracies, confidence bits and dyadic choices are charged. The body tree has exponentially many possible leaves but only s paths of fixed length d are traversed.

## 6. Relative matrix concentration and one compatible field metric

For a rational sample y, define the exact matrix over K

    Q(y)=[bar(f_i(y)) f_j(y)]_(i,j).                     (11)

Every sample is feasible, hence 0<=sigma(Q(y))<=A H_sigma. By (7)--(8), the ideal finite-cell covariance differs from H_sigma by at most H_sigma/256 in relative Loewner order. By (10), changing to the auxiliary finite distribution changes the normalized covariance by at most 2A/(1024A)=1/512; the factor 2 is a harmless convention-independent bound for total variation. Thus its expectation G_sigma satisfies

    (127/128)H_sigma <= G_sigma <= (129/128)H_sigma.     (12)

Use the matrix Chernoff theorem with summand bound A and these expectation bounds, simultaneously at all at most n embeddings. For example the explicit choice

    s=ceil(2^14 A [1+ceil(log_2(8nu/delta))])             (13)

suffices to make the empirical covariance satisfy

    (3/4)H_sigma <= sigma(Hhat) <= (5/4)H_sigma
    for every sigma                                    (14)

except with probability at most delta/2 in the auxiliary process. Indeed apply relative deviation 1/8 to the sum with expectation (12); the usual Chernoff exponents are at least a constant times s/A, and (13) is deliberately larger than required. Combining with the delta/8 coupling budget gives total failure below delta.

The algorithm computes, exactly in K,

    Hhat=(1/s)sum_(j=1)^s Q(y_j),       Hplus=(4/3)Hhat. (15)

On the declared event, at every embedding,

    H_sigma <= sigma(Hplus) <= (5/3)H_sigma.             (16)

This is one compatible K-Hermitian form. It is not obtained by separately rounding local matrices. Positivity of its ordinary rational trace Gram can be checked exactly; a nonpositive result is discarded. That structural check does not certify the unknown comparison (16), whose confidence is explicitly charged.

All primary concentration calculations concern the continuous-volume reference and its finite rational representatives. No physical word was sampled, no first-bearing branch was selected, and no finite-shell moment matrix was estimated.

## 7. Integral coefficients, original-word readout and costs

Acquire the full global integer-valued coefficient module on V in the written polynomial span by the simplex/Newton/HNF construction. It uses at most binom(n+T,T) actual source evaluation points and its complete cost is (n+T+u)^(O(T+1)) poly(beta). This is the published integer-value acquisition, not a saturation based on the finite physical cap.

On event (16), equation (3) makes every actual evaluation at x in V intersect C contract under A Hplus. The complete canonical prefix with squared constituent slopes strictly less than 1/A therefore vanishes on every such x, by successive semistable rank-one quotient contraction into an integral ideal of R. The exact same argument applies to the chamber box alone, but the present metric incorporates the ORIGINAL energy bound in its reference measure. Neither metric is asserted to dominate the other by a useful universal factor.

For a bank in one scalar X=x, any nonzero prefix polynomial is read by classical number-field factorization and its K-roots are checked against the original source, exact chamber and original objective, with zero discarded as an SVP candidate. For a general multivariate bank, its finite original-word reader must be supplied and priced separately. A successful original minimum is recovered if some charged first-bearing branch has a passing nonzero prefix; singleton physical occupancy alone does not establish this extra condition.

Here beta includes the original source, frame, exact rational energy, selected forms, box and all written parameters. Every node has rational endpoint height polynomial in beta+Lcell. Its exact quadratic minimizer, energy slack and inner-ball radius have polynomial binary height. Therefore the number of bits for membership, volume normalization, representatives, evaluations and exact field sums is polynomial in n,T,u,beta,log(1/delta) and the explicitly written combinatorial sizes. No loop has numerical length 1/r or 1/Delta.

The volume accuracy in (9) costs polynomial in A d, not merely logarithmic in A; this is retained. With the s d calls and (13), the complete classical metric acquisition has cost

    (n+T+u)^(O(T+1)) poly(beta,log(1/delta)),             (17)

with a fixed exponent on original height. The generic native-rank-u canonical-filtration clock remains

    exp(O(u^4 log^2(2n)+u^8)) poly(acquired height).      (18)

At fixed T,u, total cost is strict quasipolynomial in n and polynomial in original bits. At T=O(log n), (17) remains strict quasipolynomial; a growing u still pays (18). Allocate delta and the separate filtration/factoring budgets over every actually tested cap or bank member. An adaptive bounded portfolio uses a global union bound, not an unadjusted confidence per candidate.

The result is a source-computable cap-sensitive REFERENCE metric, with confidence and clocks, on the actually acquired global integral coefficient module. It neither equals the unknown finite-shell value metric nor guarantees a small canonical slope on all inputs. No exact-SVP conclusion is drawn from geometric isolation alone.

## 8. Primary imports and provenance

1. M. K. Kozlov, S. P. Tarasov and L. G. Khachiyan, [The polynomial solvability of convex quadratic programming](https://doi.org/10.1016/0041-5553(80)90098-1), USSR Computational Mathematics and Mathematical Physics 20(5), 1980, 223--228. The imported result is exact rational convex QP in polynomial binary complexity; the rationality and inner-ball deductions used here are given in Section 1.
2. L. Lovasz and S. Vempala, [Simulated annealing in convex bodies and an O*(n^4) volume algorithm](https://www.math.cmu.edu/~af1p/Teaching/MCC17/Papers/LovaszVempala.pdf), JCSS 72, 2006, 392--417, Theorem 1.1, Section 2.1 and Section 5. Theorem 1.1 explicitly states weak membership, confidence, accuracy and finite-digit arithmetic. Sections 4--5 here reduce its numerical volume outputs to rational finite-cell samples; no independent ideal sampler contract is assumed.
3. J. A. Tropp, [User-friendly tail bounds for sums of random matrices](https://arxiv.org/pdf/1004.4389), Theorem 1.1 and Corollary 5.2. The imported matrix Chernoff bound is applied only to independent positive matrices with the explicit pointwise bound A and expectation bounds (12).

The complete convex point factor is in the [convex-body companion](CONVEX_BODY_POINT_FACTORS_AND_COMPATIBLE_HOMOGENEOUS_CAP_GRAMS.md), reviewed source-draft SHA256 a532e9c4ea565b514da67fc5de08ae1088c11e7c0c990d10e795b20a5b9de1f0. Section 2 reproduces the operative proof. The exact rectangular metric and full Newton-module construction are in the [rectangle companion](RECTANGULAR_CARRY_CHAMBERS_EXACT_METRICS_AND_INTEGRAL_POLYNOMIAL_PREFIXES.md), reviewed source-draft SHA256 43bf670fadea8a782e9ed0f540970f3ce43c9a585d29be93fb334d9b2a971b6d, with all original public predecessors credited there. The parent supplied the convenient derivative proof (5) and independently proposed exact convex-QP handling of the tangent case. The finite-volume bisection and relative compatible-metric acquisition were developed here as a separate follow-on.

All work was analytical with static source browsing and private text writes. No mathematical program, numerical experiment, test, build, repository edit or Git mutation was performed.
