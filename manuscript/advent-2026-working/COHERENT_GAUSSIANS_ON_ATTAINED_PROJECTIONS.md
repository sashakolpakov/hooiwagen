# Coherent Gaussians on attained projections

**Alexander Kolpakov — Advent 2026**

**WORKING MANUSCRIPT.** This chapter gives the complete preparation proof for a written rational cold subspace, with its exponential rank and inverse-accuracy costs. It does not establish unrestricted exact SVP. The remaining orthogonal lattice must satisfy its stated broad-width guard.

The [Gaussian chapter](GAUSSIAN_CLASS_STATE.md) fixes the positive-amplitude convention and finite-register model. The separately proved [fixed-width correction and positive polar circuit](../../research-audits/global-unconditional-audit-2026-12-06/FIXED_WIDTH_GAUSSIAN_CORRECTION_AND_ELEMENTARY_POSITIVE_POLAR_PREPARATION.md) supplies the one constant-success cleanup used below. Deterministic exact CVP in the cold dimension is an explicit classical input theorem. The counting reduction is proved here, rather than importing a clean classical sampler.

## 1. Two statements

**Low-rank preparation.** Let G be a positive rational k by k Gram matrix, k>=1, let t be rational, and let 0<epsilon<1/4. There is a finite quantum circuit preparing the positive state on Z^k with amplitudes proportional to

    exp(-pi (z-t)^t G (z-t)/2)

to vector-norm error epsilon, with all work registers clean to the same error. Its cost is

    2^{O(k)} poly(beta,1/epsilon),                         (1)

where beta is the complete input bit length and the polynomial exponents are absolute. The circuit is uniform on bounded-height coherently controlled inputs. The inverse-polynomial precision dependence in (1) is intentional: this is not the fixed-width poly(log(1/epsilon)) theorem.

**Projected cooling.** Let L be a written rational lattice in a positive rational metric q, and let U be a written rational subspace of its span, of dimension k. Put

    P=pr_U L,       K=L intersect U^perp.

Give U any positive rational quadratic form A. On K give the form q/w^2, where the written basis of K satisfies the fixed broad-width guard of the fixed-width correction note. Then the positive original-word state with amplitudes proportional to

    exp(-pi [ A(pr_U(x-t))
                     + q(pr_(U^perp)(x-t))/w^2 ]/2), x in L,       (2)

can be prepared at cost (1), times a polynomial in the full original input, the fixed-width guard parameter and log(1/epsilon). There is no enumeration of an index between an auxiliary orthogonal lattice and L. The lattice P is the actual attained projection, and every p in P has an actual original lift. No claim that the broad residual contains a minimum with useful probability is made.

For k=O(log N), inverse-quasipolynomial epsilon and polynomial additional data, these costs are quasipolynomial in N. More generally the exponent in (1), and 1/epsilon, are charged literally. Taking k=N gives an exponential algorithm, not an unrestricted quasipolynomial one.

## 2. Classical counting, with the affine-hash proof

Stephens-Davidowitz, *Discrete Gaussian Sampling Reduces to CVP and SVP*, arXiv:1506.07490v4, Theorem 3.5, establishes the dimension-preserving approximate-counting reduction. We give the elementary independent-affine-hash version needed here, including its closed-ball convention. The deterministic exact CVP algorithm of Micciancio–Voulgaris supplies each query in 2^{O(k)} times a fixed polynomial in written bits. No quantum state-preparation conclusion is imported from either classical algorithm.

The first source was checked at https://arxiv.org/pdf/1506.07490v4, pages 13–16; the second is https://cseweb.ucsd.edu/~pvoulgar/files/voronoi.pdf, with its exact CVP interface reviewed in the [square-line neighbor note](../../research-audits/global-unconditional-audit-2026-12-06/SQUARE_LINE_NEIGHBOR_BANKS_AND_EXACT_CYCLIC_RESIDUE_MINIMIZATION.md). For any rational positive Gram, rational affine shift and rational squared radius, a nonempty ball's count can be approximated multiplicatively within exp(eta), with failure at most nu, in

    2^{O(k)} poly(beta,1/eta,log(1/nu)).                    (3)

Here is a proof of that counting interface. Write source points as Bz with z in Z^k, and order them by increasing squared distance to the target, breaking ties by any fixed order. The first M<p points have distinct residues modulo p. Otherwise two of these points differ by p times a nonzero lattice word. The p-1 internal division points on their segment are lattice points, and strict convexity of squared distance makes ALL their distances smaller than the larger endpoint distance. The other endpoint is no later than that endpoint. The latter therefore has rank at least p+1, a contradiction. The order and the first M points are only used in the proof; they are not acquired.

Choose independent uniform a in F_p^k and c in F_p, and test the affine condition a dot z=c. Each fixed word satisfies it with probability 1/p. Two words with distinct residues satisfy it together with probability 1/p^2, since their two augmented vectors (z,1) are linearly independent. If a is nonzero, the condition defines an explicitly computed affine coset of an index-p full-rank sublattice; exact CVP tests its intersection with the CLOSED ball. If a=0,c=0, test the full source; if a=0,c!=0, the test is false. Thus the exceptional zero normal is handled exactly, rather than conditioning the hash and changing its probabilities.

Let C_ball be the unknown count, let N0>=1 be a rational comparison threshold, and let 0<eta<=1/4. Choose a prime

    100N0/eta <= p <= 200N0/eta,

with harmless integer rounding of the endpoints. If C_ball<=N0, a union bound gives hit probability at most N0/p, without any distinctness assumption. If C_ball>(1+eta)N0, select its first M=ceil((1+eta)N0)<p points. They are distinct modulo p by the segment argument. The first two Bonferroni terms give hit probability at least

    M/p - M(M-1)/(2p^2)
       >= (1+eta)N0/p - 9N0^2/(2p^2)
       >= N0/p + (9/10)eta N0/p.

We used M<=3N0 and p>=100N0/eta. The gap between the low and high cases is at least a fixed multiple of eta^2, because p<=200N0/eta. O(eta^{-4} log(1/nu)) independent exact closed-ball tests therefore distinguish these cases with failure at most nu, by the elementary bounded-variable concentration inequality. A frequency below the middle threshold means LOW count, and a frequency above it means HIGH count; answers in the promise gap may be arbitrary. These conventions avoid the reversed displayed decision label and boundary inequality in the cited paper's pseudocode; its probability argument and theorem agree with this comparison.

Empty balls are detected by exact CVP. The coordinate box containing the ball bounds the binary length of C_ball. A geometric sequence of rational count thresholds converts the comparison to (3), with a union-bound failure allocation; its length is polynomial in that bit bound and 1/eta. Every CVP query has the same rank and metric. This proof works also in rank one; no auxiliary dimension or assumed independent distribution of more than two hash events is needed.

For clarity about uniform circuit costs, prime searches and probabilistic loops in this interface are capped with an explicit additional failure allocation. Candidate primes have polynomial binary length, are checked exactly, and can be sought by independent trials with a polynomially bounded expected waiting time. The capped algorithm has a fixed polynomial bound on random bits and operations. Exact CVP is deterministic. Thus (3) is a bounded classical circuit with random bits, not an expected-time subroutine silently inserted into a unitary.

## 3. Relative Gaussian mass from positive ball counts

We derive the mass interface needed below. Let Q(z)=(z-t)^t G(z-t), d^2=min_(z in Z^k) Q(z), and

    Z=sum_z exp(-pi Q(z)).

Exact CVP obtains d^2. A rational lower bound ell>0 on the lattice minimum is available from ell^2<=1/trace(G^{-1}). Its binary length is polynomial. Packing disjoint ell/2-balls gives

    #{z:Q(z)<=r^2} <= (1+2r/ell)^k.                       (4)

Consequently there is a polynomial numerical cutoff T in k, the written bit length and log(1/delta) such that

    sum_(Q(z)>d^2+T) exp(-pi Q(z)) <= delta exp(-pi d^2).  (5)

Here only logarithms of ell^{-1} and d occur. For an explicit coarse choice, choose an integer A>=1 with ell^{-1}<=2^A and d<=2^A, and set

    T=100 (k+1)^2 (A+ceil(log_2(1/delta))+2)^2.

To verify (5), divide the tail into excess-energy intervals [T+j,T+j+1]. After dividing by exp(-pi d^2), the j-th interval contributes at most

    (1+2 sqrt(d^2+T+j+1)/ell)^k exp(-pi(T+j)).

The logarithm of its polynomial factor is at most

    k[3+2A+log(T+2)+log(j+1)]

after enlarging harmless absolute constants. Using k log(j+1)<=j+O(k log(k+1)) bounds the sum by a constant times exp(-pi T+O(k(A+log(T+2)+log(k+1)))). The displayed T exceeds this bound with the required margin. This deliberately loose cutoff has polynomial numerical size and avoids any scan to the possibly binary-large number d^2.

For the requested log accuracy eta, use delta<=eta/100 in(5), choose the rational Delta=eta/100, put M=ceil(T/Delta), r_i^2=d^2+i Delta, and N_i=#{z:Q(z)<=r_i^2}. With exact counts put

    W=sum_(i=0)^(M-1) N_i [exp(-pi i Delta)-exp(-pi(i+1)Delta)]
                                      +N_M exp(-pi M Delta).        (6)

Every point through r_M contributes exp(-pi ceil((Q(z)-d^2)/Delta) Delta), with an exact grid point assigned its exact index. Thus its contribution differs from exp(-pi(Q(z)-d^2)) by a factor between exp(-pi Delta) and 1. Equation (5) controls the omitted tail relative to Z, because Z>=exp(-pi d^2). Replacing all N_i by multiplicative eta/20 approximations and using the positivity of every weight in (6) gives log W to additive O(eta), with failure at most nu after a union bound.

In particular we compute

    log Z=-pi d^2+log W+O(eta)                            (7)

in the cost (3), with a larger fixed polynomial. Large d^2 causes no numerical loop and no loss of relative significance: retain the large term -pi d^2 separately, evaluate (6) with positive scaled weights, and request enough binary digits of pi for an additive eta error in its product with d^2. That requires polynomially many bits. The binary length of every N_i is polynomial by (4). Differences of adjacent exponentials in (6) are evaluated with a relative-error expm1 calculation or the elementary power series, not by an unguarded subtraction.

This gives a randomized additive-log-mass estimator uniform for every bounded-height shifted lattice and positive rational metric. It is not a multidimensional exact theta evaluator, and its accuracy cost is polynomial in 1/eta.

## 4. Preparing residue bits using mass ratios

We now give the quantum construction, including removal of the estimator's random coins. First choose a centered integer coordinate cube

    C={z:-2^(m-1)<=z_i<2^(m-1), all i}

containing the ball Q(z)<=d^2+T from (5), with delta<=epsilon^2/100. Rational Cauchy gives

    |z_i|<=|t_i|+sqrt((d^2+T)(G^{-1})_(ii)),

so m is polynomial in beta and log(1/epsilon). The bound need not be numerically small. Let J=km be the number of residue bits.

Prepare the low-to-high bits of each coordinate modulo 2^m. At any prefix, the compatible integer vectors form an ACTUAL full-rank affine lattice a+diag(2^{ell_i})Z^k. Its two children are disjoint cosets whose union is the parent. Write their Gaussian masses Z_0,Z_1. An ideal controlled rotation appends

    sqrt(Z_0/(Z_0+Z_1))|0>+sqrt(Z_1/(Z_0+Z_1))|1>.        (8)

The products telescope. After all J bits, the amplitude at residue a is exactly the square root of the FULL Gaussian probability of that residue. No finite box count or artificial truncation is used in (8).

Use (7) for both child masses, each with additive error eta and failure probability nu. On a good estimator seed, the two-component vector in (8) changes in norm by at most 3eta for eta<=1/10: both normalized probabilities change multiplicatively by at most exp(2eta). On a bad seed, the norm error is at most 2. Numerical rotations use an additional small uniform error; a very large log-mass difference may be clipped once the discarded amplitude is below that allocation.

For each stage introduce fresh uniformly superposed random bits R. Reversibly compute the two estimators, perform (8) using their outputs, and reverse the complete estimator computation. Its work registers return to zero. The random register is still present; apply its inverse uniform preparation. We do NOT assert that its state is exactly zero. Instead compare this whole operation to the ideal one, which is independent of R and therefore returns R exactly to zero. For any fixed prefix the squared norm error, averaged over R, is at most

    9eta^2+4(2nu).                                       (9)

The factor two accounts for the two mass estimators. Prefix labels are retained and orthogonal. Therefore the SAME bound holds on any superposition of prefixes and under external entanglement. This is the needed clean-state argument: it uses approximate evaluation of the probabilities, not reversible execution of a sampling algorithm.

Choose eta=epsilon/(100(J+1)) and nu=epsilon^2/(10^6(J+1)^2), and allocate the same order of error to finite gates. A hybrid argument through the J controlled rotations bounds the total vector error by O(epsilon). The capped classical circuits have uniform size on every prefix because their bit lengths grow only polynomially with m. All random, arithmetic and CVP work registers are clean to that error.

Finally convert each residue to its unique centered representative in C, reversibly. If p_a is the probability of that representative and o_a the probability of its outside aliases, the prepared amplitude is sqrt(p_a+o_a). Since

    (sqrt(p_a+o_a)-sqrt(p_a))^2<=o_a,

the squared distance to the full Gaussian, embedded in l2(Z^k), is at most twice its probability outside C. Equation (5) bounds this by 2delta. Registers contain the finite cube, but the comparison to the infinite ideal state is explicit. This proves the low-rank preparation statement with its charged polynomial 1/epsilon dependence.

## 5. Actual attained projections remove quotient enumeration

Rational orthogonal projection, HNF and integer preimage solving acquire bases of P=pr_U L and K=L intersect U^perp, together with a Z-linear section iota:P->L. Such a section exists because P is free. Thus

    (p,z) |-> iota(p)+z, p in P, z in K                  (10)

is a bijection onto L. This is not a saturation or a list of arbitrary ambient projected points. All matrices and lifted basis vectors have polynomial written height.

Prepare the positive Gaussian on P with exponent A(p-pr_U t), using Sections 2–4. Conditional on p, prepare the RAW sequential finite Gaussian proposal on the coset

    pr_(U^perp)iota(p)-pr_(U^perp)t+K

at width w. The fixed-width note supplies its explicit finite denominator D_fin(p,z) and one common rational envelope K_hat, satisfying

    1/2 <= D_fin(p,z)/K_hat <=1                          (11)

uniformly in p and in all branch centers. The envelope depends on the K basis and w, not on the affine shift p. Before correction, the joint probability is proportional to

    exp(-pi A(p-pr_U t))
       exp(-pi q(pr_(U^perp)(iota(p)+z-t))/w^2) / D_fin(p,z).

Multiplying a success amplitude by sqrt(D_fin/K_hat) removes the only variable denominator. There is ONE constant-success correction, followed by the positive polar construction already proved in the fixed-width note. Its successful state is the globally normalized state (2), with positive phase. Neither a conditional multidimensional mass nor the total mass of (2) is evaluated.

For the infinite reference, the residual denominator lies between q0 K and K, with q0>0.97. Accordingly the desired joint probability divided by the product of the projected Gaussian and the infinite sequential residual proposal is at most 1/q0. This controls both the projected truncation tail and all residual conditional tails. Replacing the projected ideal state by its finite approximation changes the pre-correction vector by the same error, since the raw proposal and flag circuit are unitary. Projection to success is contractive, and normalization changes this error by at most an absolute constant because both success probabilities are bounded below. Apply the polar lemma to the ACTUAL finite circuit; it prepares that circuit's normalized successful vector. This comparison does not assume that two different preparers and their inverses are close on arbitrary work states. Its finite precision errors have already been charged. Equation (10) packs the actual original word and erases p and z using the inverse map.

The resulting cost has no numerical factor [L:C] or [E:C]. The only new exponential factor is in k. In particular a binary-large gluing index does not, by itself, obstruct cooling a logarithmic number of attained projected directions. The residual width must still satisfy its actual K-basis guard; replacing K by a smaller-index lattice or an unacquired short basis is not permitted.

If K=0, the residual correction is unnecessary and (1) is the full low-dimensional Gaussian algorithm. If k=0, this is exactly the prior broad-width theorem. For intermediate k, no statement here bounds the probability of an original minimum inside a remaining broad fiber, or guarantees a sequence of subspaces that makes k reach N at quasipolynomial total cost.

## 6. Relation to the finite-group construction and the main objective

The [simultaneous orthogonal-line construction](../../research-audits/global-unconditional-audit-2026-12-06/JOINT_LOW_RANK_COOLING_THROUGH_TWO_FINITE_QUOTIENTS.md) uses one finite-group weighted DP and one correction, thereby avoiding a product of acceptance probabilities. It can cool many lines when its measured congruence indices are affordable, with poly(log(1/epsilon)) precision. The present theorem instead pays exponential dependence on the total cold rank and polynomial dependence on 1/epsilon, while removing quotient cardinalities. These are complementary contracts.

The construction is unconditional on its explicitly stated metric/width inputs. It does not establish unrestricted exact SVP, an occupied first-shell relation, or a quantum advantage over exact CVP in the small projected dimension. Its contribution is an actual coherent composition usable by tensor and equation procedures: a logarithmic-rank projected Gaussian can be normalized and attached to the original lattice without an unpriced congruence projection, without unknown relative theta factors, and without retained sampler history.

## 7. Three complementary acquired constructions

The following results use actual original lattices or actual value lattices. Their separate proofs retain their numerical parameters and original-height bounds.

| Construction | Proved operation | Quantitative scope |
| --- | --- | --- |
| [Joint cooling through two finite quotients](../../research-audits/global-unconditional-audit-2026-12-06/JOINT_LOW_RANK_COOLING_THROUGH_TWO_FINITE_QUOTIENTS.md) | A weighted finite-group dynamic program cancels all one-dimensional normalizers; one final correction prepares the original-word state. | Polynomial in both numerical quotient sizes and polylogarithmic in inverse accuracy, for a supplied orthogonal-line chart and a broad residual basis. |
| [Affine grade-two harmonic kernels](../../research-audits/global-unconditional-audit-2026-12-06/AFFINE_GRADE_TWO_HARMONIC_KERNELS_AND_ACTUAL_CONGRUENCE_VALUE_LATTICES.md) | An exact congruence value lattice has an integral positive harmonic metric; its unit list recovers every grade-two word in a tested slice through constant and linear coordinates. | Ordinary feature dimension O(N^3), polynomial numerical congruence modulus, and explicit positive coefficients. Some occupied slices have perpendicular squared residual greater than one; an occupied passing branch is not guaranteed on every input. |
| [Large odd row tags](../../research-audits/global-unconditional-audit-2026-12-06/LARGE_ODD_ROW_TAGS_EXACT_PARITY_VALUES_AND_INTEGRAL_PRODUCT_METRICS.md) | N^2 actual values acquire the complete parity-coupled lattice at every odd degree h>=3; a nonzero row gives an exact original-line reader. | Degree and metric bits are charged. The stated product metrics cannot protect an original grade above one; that limitation does not extend to arbitrary nonproduct metrics. |

Gaussian normalization and original-word recovery are distinct operations. Sections 2--5 acquire a clean physical state without an unpriced congruence projection or unknown relative theta factor. The harmonic construction instead proves a finite integral unit-list readout on its measured slice. Neither statement supplies unrestricted minimum coverage by itself.

This chapter reproduces the complete proof of [coherent low-rank Gaussians and index-free projected cooling](../../research-audits/global-unconditional-audit-2026-12-06/COHERENT_LOW_RANK_GAUSSIANS_AND_INDEX_FREE_PROJECTED_COOLING.md). Its standard classical CVP dependency remains identified in Section 2; the earlier ordinary quantum decoder exposition is unchanged.
