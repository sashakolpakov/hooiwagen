# A complete low-slope equation prefix and univariate readout

Research note, 10 December 2026. This note proves a conditional equation-and-readout theorem on an **actual** coefficient lattice. It does not assert that the determinant or codimension test passes on every shortest-vector input. No mathematical program, numerical experiment, test, or build was used. The algebraic readout was independently reviewed.

The gain over selecting one polynomial is precise: the whole sufficiently low canonical prefix vanishes simultaneously on the protected tuples. If its missing dimension is small enough, ordinary linear algebra extracts a univariate equation in every coordinate. This gives finite readout without a radical-ideal assumption or a Gröbner-basis computation. The required low codimension remains a separate, measured condition.

## 1. The actual module, its metric, and evaluation scales

Let n>=2 be a power of two, K=Q(zeta_(2n)), and R=Z[zeta_(2n)]. Put

    V_k = span_K {X_1^a_1 ... X_s^a_s : 0 <= a_i <= k},
    P = dim_K V_k = (k+1)^s,                         (1)

where s>=1 and k>=0. Let M be a written full R-lattice in V_k, of ordinary rank nP. A written ordinary Z-basis of M includes its faithful polynomial coefficient map. Thus a nonzero coefficient vector really is a nonzero formal polynomial; no unknown source identities have silently been quotiented out. M need not have a free R-basis. Its ordinary mark is multiplication of coefficients by zeta_(2n).

Give V_k a positive invariant Hermitian metric H whose ordinary Gram G_M in the **actual Z-basis of M** is rational. With one embedding sigma from each conjugate pair, write

    q_H(f) = (2/n) sum_sigma H_sigma[f_sigma].

For any nonzero lattice A in this metric, set

    g_H(A) = det(Gram_H(A))^(1/rank_Z A).

This is its squared normalized covolume, not its covolume and not its minimum. In particular g_H(M)^P=det(G_M)^(1/n).

Let T be a set of protected tuples a in K^s. T may be unknown and may be specified by an original lattice, cap, congruences, or other conditions. For each a, evaluation ev_a:V_k -> K is K-linear. Assume the following **uniform certified bounds**:

1. The image ev_a(M) is contained in a nonzero fractional ideal J_a of K, equipped with the weighted norm q_a(y)=(2/n) sum_sigma b_(a,sigma)|sigma(y)|^2, where b_(a,sigma)>0. Its squared scale satisfies g_a(J_a)>=E>0.
2. At every complex place there is u_(a,sigma)>0 such that, on the whole local coefficient space,

       b_(a,sigma)|ev_(a,sigma)(v)|^2
            <= u_(a,sigma) H_sigma[v],
       GM_sigma u_(a,sigma) <= U.                   (2)

Here GM is the geometric mean over n/2 complex places. The constants E,U are positive written rational numbers, or certified rational lower/upper bounds for the respective quantities. Define

    Gamma = E/U.                                    (3)

The ideals J_a and individual local factors need not be constructed for every unknown a if the same bounds are already proved uniformly. The theorem does not acquire those bounds. Since M spans a space containing 1, its evaluation image is nonzero and has ordinary rank n. Every nonzero R-submodule image contained in J_a has squared scale at least E, by its finite index in J_a. Thus one may equally take J_a=ev_a(M), provided its lower bound has actually been justified.

The normalized trace convention removes an extra discriminant factor: the power basis of R is orthonormal for q_0(y)=Tr(y bar(y))/n. A weighted fractional ideal consequently has

    g_a(J_a) = Norm(J_a)^(2/n) GM_sigma b_(a,sigma).

A single ordinary operator inequality q_a(ev_a(f))<=U q_H(f) implies (2), because a scalar-invariant real map and metric decompose place by place. The product version (2) is more general: the individual operator factors may differ greatly, and only their geometric mean is bounded.

## 2. Every sufficiently low canonical term vanishes

Use the canonical filtration of the actual marked lattice:

    0=M_0 < M_1 < ... < M_l=M,
    S_j=M_j/M_(j-1),
    delta_j=g_H(S_j).                                (4)

Each quotient uses the original orthogonal quotient metric. Every M_j is saturated in M and invariant under its mark, hence its rational span is K-linear. Each S_j is semistable, and delta_1<...<delta_l. Let Z be the largest prefix M_j whose graded squared scales satisfy delta_i<Gamma; allow Z=0. Write W=K Z subset V_k.

**Theorem 1 (complete vanishing prefix).** Every polynomial in Z, and therefore every polynomial in W, vanishes at every protected tuple a in T.

**Proof.** Fix a but not a word or coefficient vector witnessing it. Induct through the filtration terms below Gamma. Suppose evaluation vanishes on M_(j-1). It descends to S_j, since its real-linear extension vanishes on the whole span of that prefix. Orthogonal representatives are obtained by local H_sigma-orthogonal projection: the projection is K-linear and commutes with the place decomposition. Consequently (2) holds on the quotient with the same factors u_(a,sigma).

If the descended evaluation on S_j were nonzero, let B be its saturated kernel, of K-rank r-1 when S_j has K-rank r. Its image A is a nonzero fractional-ideal lattice contained in J_a. Semistability gives g_H(B)>=delta_j when r>1. Determinant multiplicativity for actual saturated sublattices gives

    delta_j^r = g_H(B)^(r-1) g_H(S_j/B),
    g_H(S_j/B) <= delta_j.                           (5)

When r=1 the quotient is S_j and the same conclusion holds. The induced map S_j/B -> A is an isomorphism on the one-dimensional K-spaces. Its squared local expansion factor is at most u_(a,sigma). Multiplication of its real determinants over all places yields

    E <= g_a(A)
       <= (GM_sigma u_(a,sigma)) g_H(S_j/B)
       <= U delta_j < E,                            (6)

a contradiction. Thus evaluation vanishes on M_j. Induction proves the result for this a, and exactly the same computed prefix works for every a in T. K-linearity then gives vanishing on W. QED.

The result uses the entire prefix, including long vectors in any acquired basis. There is no short-basis hypothesis, no approximation factor for a returned coefficient vector, and no need to choose a single semistable row. The strict inequality is essential: a term with delta_j=Gamma is excluded. No conclusion about its evaluations follows from this proof.

All slope comparisons are exact. For a quotient of ordinary rank d_j, compare its positive rational Gram determinant with Gamma^d_j. An actual quotient basis, not an arbitrarily saturated image lattice or a convenient free replacement, is used throughout.

## 3. Small codimension gives separate univariate equations

Put m=codim_K W=P-dim_K W. Suppose that the **measured** value satisfies

    m <= k.                                         (7)

**Theorem 2 (univariate readout).** If m=0 then T is empty. If m>=1, exact linear algebra extracts for each i a nonzero polynomial f_i(X_i) in W of degree at most m. If one f_i is constant then T is empty. Otherwise all protected tuples are contained in the Cartesian product of the K-root sets of the f_i, of cardinality at most m^s<=P. All those candidates can be produced and checked with polynomial bit cost in the written coefficient data, apart from the separately specified original-word reader.

**Proof.** If m=0 then 1 is in W and cannot vanish at a tuple. For m>=1, the m+1 elements

    1, X_i, X_i^2, ..., X_i^m

belong to V_k by (7). Their classes in the m-dimensional space V_k/W are dependent. A nonzero dependency supplies f_i. The displayed monomials are formally independent, so this dependency is a nonzero polynomial, not a zero coefficient representation. A nonzero constant in W again proves T empty.

Otherwise factor each f_i over the written field K and retain its distinct linear factors. Every protected coordinate a_i lies in that K-root list. Its size is at most deg f_i<=m, regardless of repeated roots. Enumerate the Cartesian product and test a K-basis of W at each tuple. Reject any tuple failing even one equation. Finally apply the stated original validity predicates and, if the coordinates are tags, the original-word reader. No false tuple is accepted merely because it belongs to this larger Cartesian product. Since m<=k, its size m^s is at most k^s<=P. QED.

The dependency initially gives f_i in the K-span W. It can also be placed in the **actual lattice Z** without changing its zeros or degree. Express its ordinary rational coordinate vector in a Z-basis of Z, and clear one nonzero integer denominator. Saturation ensures M intersect W=Z; no ideal principalization is needed. Rational elimination and denominator clearing have polynomial bit complexity in the displayed dimensions and heights.

This reader enumerates K-rational tuples. It does not claim a polynomial-time list of arbitrary algebraic tuples with unbounded extension fields. The geometric statement in the next section is useful algebraic information, not a hidden extension-field readout algorithm.

## 4. At most m geometric common zeros

There are in fact at most m common zeros of W in an algebraic closure of K. Here is a proof that uses no ideal algorithm. Suppose z_0,...,z_m were distinct common zeros. For each pair j!=l choose a coordinate i(j,l) on which they differ, and put

    p_j(X) = product_(l!=j)
      (X_(i(j,l))-z_(l,i(j,l))) /
      (z_(j,i(j,l))-z_(l,i(j,l))).                   (8)

Each p_j has total degree m, hence individual degree at most m<=k. It belongs to V_k over the algebraic closure and satisfies p_j(z_l)=1 for l=j and 0 otherwise. The evaluation map on these m+1 points therefore has rank at least m+1. Since W vanishes at all of them, it factors through the scalar extension of V_k/W, which has dimension m. This is impossible.

An optional stronger algebraic observation includes multiplicities. Let I(W) be the ideal generated by W in K[X_1,...,X_s]. In the nonconstant case, divide each f_i by its leading coefficient. Reduction by these separate monic univariate polynomials expresses every residue class modulo I(W) as a polynomial whose exponent in X_i is less than deg f_i<=m. Such polynomials belong to V_k. Thus V_k maps onto K[X]/I(W), while W is in the kernel, and

    dim_K K[X]/I(W) <= dim_K V_k/W = m.             (9)

If a constant occurs, the quotient is zero. This proves the finite-dimensional assertion without assuming I(W) radical. Neither (8) nor (9) is used as a Gröbner-basis subroutine. The actual reader is the explicit univariate extraction in Section 3.

If the finite quotient itself is wanted, it is also acquired by elementary linear algebra at polynomial cost in P and the written heights. First form A_0=K[X]/(f_1,...,f_s), using the separate monic univariate reduction rules; it has the explicit monomial basis with exponent less than deg f_i in each variable, of size at most m^s<=P. Reduce a basis of W into A_0. The ideal it generates is the span of all products of those reduced vectors with the displayed monomial basis of A_0, so at most P^2 full products suffice. Their exact linear span gives A_0 divided by that ideal, which is K[X]/I(W). This reduction uses the proved relations f_i=0; it is not coordinate truncation. The multiplication matrices, quotient basis and pivot minors can all be retained for later specialization.

## 5. A determinant condition forcing small codimension

Let 0<lambda_0<Gamma be a certified lower bound on **every** graded squared scale delta_j. For s>=1, P>=k+1. A sufficient condition for (7) is

    g_H(M)^P < lambda_0^(P-k-1) Gamma^(k+1).         (10)

Indeed the prefix has K-rank P-m and every omitted term has squared scale at least Gamma. Determinant multiplicativity, with the native ranks of the graded factors, gives

    g_H(M)^P >= lambda_0^(P-m) Gamma^m.

If m>=k+1, the right side is at least lambda_0^(P-k-1) Gamma^(k+1), because Gamma/lambda_0>1, contradicting (10). This argument permits gaps in the graded ranks; it never pretends that the canonical factors have K-rank one.

The test is rational: (10) is equivalent to

    det G_M < lambda_0^(n(P-k-1)) Gamma^(n(k+1)).   (11)

Equality is not a pass. Condition (10) is only sufficient; the actual measured m can satisfy (7) even if (10) fails.

There are two explicit ways to supply lambda_0.

**An unconditional bound from the written Gram.** In an actual Z-basis of M, take

    lambda_0 = 1/Tr(G_M^(-1)).                      (12)

Every eigenvalue of G_M is at least lambda_0, since the largest eigenvalue of G_M^(-1) is at most its trace. For an ordinary rank-d sublattice with integer coordinate matrix A,

    det(A^t G_M A) >= lambda_0^d det(A^t A)
                      >= lambda_0^d.

The last determinant is a positive integer, by Cauchy–Binet. Thus the first squared canonical slope is at least lambda_0, and all later slopes are larger. Formula (12) is positive rational and exactly computable with polynomial bit cost. It can be very small and make (10) unhelpful; validity does not imply adequacy. If it is not below Gamma, no useful passing determinant gate of the stated form is inferred.

**A containment bound respecting unary scales.** Suppose in the same metric one has a certified containment

    M subset d^(-1) M_ref,
    M_ref = orthogonal direct sum_(i=1)^P L_i,       (13)

where d>0 is rational and each L_i is an actual unary R-lattice of squared scale g_i. A unary R-lattice is semistable: its ordinary canonical terms are R-invariant and therefore cannot have an intermediate positive rank less than n. The direct sum in (13) has first squared slope min_i g_i, by grouping its summands in increasing order of their scales. Every sublattice of M is a sublattice of d^(-1)M_ref, so

    lambda_0 = d^(-2) min_i g_i                     (14)

is valid. A certified positive rational lower bound for the right side can be used in (10). The containment, orthogonality, actual unary ideals and their metrics are data to be proved or acquired. Replacing M by a larger lattice in the determinant numerator would lose the actual-index improvement and is not part of this argument.

For perspective, if M has actual finite index I in a fixed reference lattice of the same dimension and metric, then g_H(M) is multiplied by I^(2/(nP)). Equation production often uses a dual coefficient lattice, so the direction of the index effect must be checked on the actual module at hand. The small-determinant test (10) cannot be transferred between a value lattice and its dual without explicitly inverting the relevant determinant.

## 6. Sound multiplication without truncation

The vanishing subspace W need not be an ideal or stable under multiplication. Nevertheless one may enlarge the acquired equation space by a **priced finite** closure operation. Choose a finite written multiplier family, form all requested full polynomial products with the current equations, and put them in a sufficiently large finite coefficient space that contains every term. Compute the span of those full products and intersect it exactly with the target space V_k. The intersection consists of genuine polynomial combinations vanishing on every protected tuple. High-degree terms may cancel in the intersection; they may not simply be discarded.

For example, X-1 vanishes at X=1, and so does X(X-1)=X^2-X. Truncating the latter to degree at most one gives -X, which does not vanish. A truncated multiplication matrix therefore is not a sound equation-supplier unless its boundary terms have independently been proved zero on the source.

One can repeat a specified finite multiplication/intersection rule until its subspace of V_k stabilizes. Every strict update increases dimension, so there are at most P such updates. Time is polynomial in the explicitly written ambient dimensions, product dictionaries and coefficient heights; growing degrees and dictionaries must be charged. This does not identify the output with the full ideal intersection I(W) intersect V_k without a separate degree bound and acquisition proof. Any enlarged subspace with measured codimension at most k can be fed to Sections 3–4, since those sections require vanishing, not a canonical origin.

If an actual integral equation module is desired after such an enlargement, intersect the acquired K-subspace with the original M by exact integer normal forms. This records its real arithmetic lattice instead of treating a rational span as a free integral one.

## 7. Acquisition and original-bit complexity

The theorem separates three tasks: acquiring M and H with proved bounds E,U; computing their canonical filtration; and reading original words from the resulting tuples. Only the middle task and the elementary polynomial readout are addressed here.

Let beta encode the entire actual ordinary basis, polynomial coefficient map, mark, rational Gram, rational thresholds and the promised evaluation certificates. Put D=nP. Exact rational/number-field linear algebra, HNF intersections, quotient Gram calculations, the dependencies in Section 3, and factorization of the s univariate polynomials over K have bit complexity polynomial in their written dimensions and coefficient heights. Standard exact univariate factorization over a number field is used; no scan over numerical coefficient sizes or over a residue field is involved. Evaluating a basis of W at all at most P candidate tuples has the same polynomial-size bound. This includes constants, empty root sets, repeated factors and all false tuples.

The primary canonical-filtration theorem, with its proved sampling routine, gives a certified quantum call of cost

    exp(O(P^4 log^2(2n) + P^8)) beta^C,              (15)

with an absolute exponent C on beta. It returns the correct filtration or a recognized failure, the latter with probability at most 1/2 under the bounded-call contract. Independent retries give an expected Las Vegas call of the same order, or O(log(Q/epsilon)) bounded repetitions per query suffice for Q explicitly charged calls and total recognized-failure probability at most epsilon. Exact determinant comparisons and polynomial extraction take place after an accepted correct filtration; there is no uncharged conditioning on a useful prefix.

At **fixed P**, (15) is the strict 2^(O_P(log^2(2n))) poly(beta) regime. If P grows polylogarithmically with n, it is general quasipolynomial time with the displayed dependence; it is not automatically strict exp(O(log^2 n)). A polynomial-sized P cannot be put into (15) at unit or quasipolynomial cost. Since P=(k+1)^s, both k and s must be included when claiming an affordable rank. The root grid itself is small relative to P, but this does not reduce the filtration rank.

If acquisition writes data of size A(n) beta_original^C0 in time of that order, composition retains a fixed polynomial exponent in the original input height, with the A(n) dependence charged. Such an acquisition theorem is not proved merely by defining the desired coefficient module or continuous metric. The supplied ratio bounds, image ideals, any reference-identity quotient and any product closure must preserve their actual lattice and height contracts.

Chapters 19–20 of the working manuscript prove the relevant determinant geometry, sampling interface, actual flag-lattice constructions and verification infrastructure. They do not, by themselves, finish the integral-form improvement and `Find` construction required for (15). Until that continuation is complete, (15) is an explicit import from the primary canonical-filtration theorem, not a newly proved algorithm from these two chapters alone.

## 8. Original-word readout and a root-orbit obstruction

The output of Section 3 is a finite list of protected **tag tuples**. It solves original SVP only if every candidate tag has a complete priced original-word reader, and a proved original minimum is protected in at least one paid branch. Verification may safely reject false tags. Neither finite algebraic fibers of the tag coordinates nor a successful determinant inequality automatically produces their original lattice preimages.

There is a useful immediate obstruction to trying this with the original word coordinates. If the protected source is closed under multiplication by zeta and contains a nonzero word x, then its original-coordinate tuples include all 2n distinct rotations zeta^j x. By Section 4 any vanishing space satisfying m<=k must have m>=2n. In particular a small fixed k cannot pass the codimension/readout gate on a nonempty full orbit of original words. This is a precise obstruction for this coordinate choice, not a general impossibility for acquired tags or branch restrictions.

For the half-step involution tau(zeta)=-zeta, the nonzero unary tag

    a(x)=x/tau(x)

satisfies a(zeta^j x)=(-1)^j a(x). It therefore sends a full root orbit to at most the two values a and -a. This statement uses that specific involution; a different automorphism has a different root multiplier orbit. Even for this tag, the fiber equation x=a tau(x) gives a section over Fix(tau), whose degree is n/2. Recovering a shortest original word in it is a separate problem unless a complete charged reader has been supplied. The orbit collapse is not itself a Gaussian-line or constant-dimension decoder.

Likewise, constants and known identities must be handled faithfully. A constant in the vanishing space certifies the protected branch empty. A polynomial that is formally nonzero can still be a known identity of the source chart; the finite-codimension theorem handles this through its actual common-zero bound, but a general one-equation reader cannot ignore that distinction. Working in a quotient that no longer contains the full independent degree box changes the hypotheses of Sections 3–5 and requires a new proof.

## 9. Finite-place specialization is an additional exact interface

The univariate polynomials can be reduced at a finite place only after their denominators and leading coefficients have been accounted for. At a place where these are units, a reduction has the same degree and at most m roots in the residue field; the coordinate grid therefore has at most m^s candidates. To retain the stronger length bound m under reduction, choose an explicit finite integral model of the quotient in (9) and exclude its denominator and rank-loss primes as well. Such a model and a finite set of excluded primes can be obtained from the displayed finite reduction relations and exact pivot minors. This is algebraic specialization of an already acquired finite quotient, not a new source of a finite quotient.

Exceptional places need their own normalized equations or another explicit reader. A polynomial whose coefficients all vanish at a place supplies no residue constraint there. At prime powers, repeated roots can have large lifting fibers; neither the field-root bound nor degree alone prices all higher-precision addresses. A ramified root-tree or other precision-specific bound is a separate obligation.

For a genuine global K-tuple on the finite list, its readings at any number of places are correlated by that same tuple and can simply be evaluated, with poles and denominator valuations recorded. In contrast, independently combining local root lists at many places can multiply their sizes and admit tuples with no global lift. That Cartesian product is not free, and the present theorem supplies no extra global cap coverage from local specialization.

## 10. Precise remaining research question

This operation turns a measured large vanishing prefix into a complete small tuple list. It removes the need to guess which one equation has finite fibers, and it can exploit sound full-product closure. Its sufficient determinant test is explicit and testable on acquired data.

The missing all-input assertion is that every original fixed-rank dyadic SVP input admits an affordably acquired, minimum-bearing choice of coefficient module, metric, protected tag chart and evaluation bounds for which the measured codimension is at most k (or for which a charged sound closure reaches that value), with an affordable original-word reader. None of the proofs above establishes that assertion, nor a uniform bound on how many failed charts must be tried.

## Sources and provenance

The elementary canonical geometry and first-term evaluation argument are the subject of [Chapter 19, Canonical filtration, vanishing equations, and the quantum sampling interface](https://github.com/sashakolpakov/hooiwagen/blob/05ec3a79475ecc9af5f45c294a538b2261968019/manuscript/advent-2026-working/CANONICAL_FILTRATION_FOUNDATIONS_AND_SAMPLING.md). The actual-lattice and exact-coordinate discipline is developed in [Chapter 20, Actual flag lattices and integral certificates](https://github.com/sashakolpakov/hooiwagen/blob/05ec3a79475ecc9af5f45c294a538b2261968019/manuscript/advent-2026-working/ACTUAL_FLAG_LATTICES_AND_INTEGRAL_CERTIFICATES.md). Both links are pinned at `05ec3a79475ecc9af5f45c294a538b2261968019`. The full Chapter 19 source was read in the working tree and checked against its confirmed publication path.

The imported algorithmic contract is [the primary paper, Definition 9.3, Theorem 10.1, Theorem A and Corollaries 9.9–9.11](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf). The local readable extraction used for static source review has SHA-256 `bf9ab4e627ab14acbbdc19a1b67fed12251549a4df33df71af1dbc09a6f23729`.

The full-prefix induction is the existing rule in `research-audits/global-unconditional-audit-2026-12-06/CANONICAL_LOW_SLOPE_PREFIXES_AND_AFFINE_LABEL_DECODING.md`, Sections 1–2, extended here to the product of local squared operator factors. The product-determinant normalization agrees with `research-audits/dyadic-single-row/TENSOR_SECTIONS_FROM_THE_PRODUCT_OF_LOCAL_PATCH_WIDTHS.md`. The new composition here is the explicit codimension gate, univariate readout and careful finite closure interface. Independent algebra review confirmed the constant case, denominator clearing, at-most-m geometric zeros, and the distinction between full products and truncation.
