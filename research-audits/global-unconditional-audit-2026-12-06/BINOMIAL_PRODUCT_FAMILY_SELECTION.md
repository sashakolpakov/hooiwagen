# Binomial-product selection in a certified tap relation space

Analytical audit, 2026-12-09. Full final repository-copy analytical reviews by root, proof auditor, Socratic peer and results auditor: all PASS. It specializes the previously acquired whole-product-family selector to small Galois taps and composes it with the published singular-binomial line cover. It is not a new real-algebraic sampling principle or a theorem raising a relation supplier's energy label. No mathematical program or experiment was run.

## 1. Written input and exact alternatives

Let n>=4 be dyadic, K=Q(zeta_(2n))=F(i), F=K^+, and R=O_K. Supply a nonzero fractional R-ideal I with positive invariant rational metric q, a rational H>=0, distinct positive odd taps A contained in [1,D], and an integer 1<=D<2n. Let V_D be the K-space of all monomials in the variables X_a, a in A, of tap weight at most D. Write N=dim_K V_D and include the constant column.

Supply a K-linear subspace Z of V_D, with a written basis, certified by

    P((sigma_a x)_a)=0 for EVERY P in Z and every x in I with q(x)<=H.    (1)

No claim is made that such a space is acquired at an adequate H. All costs include its original written basis. Let beta include the original ideal, metric, cap, taps and relation data.

Consider all templates

    P_b(X)=product_(j=1)^s (X^(mu_j)-b_j X^(nu_j)),
    1<=s<=D, mu_j!=nu_j, b_j!=0,
    sum_j max(wt(mu_j),wt(nu_j))<=D.                         (2)

All exponent vectors are nonnegative and their monomials lie in V_D. Distinct monomials make every factor a nonconstant nonzero polynomial; consequently P_b is never the zero polynomial. Templates with repeated factors are permitted. Constants as one term of a factor are permitted.

There is an algorithm that either certifies that no template (2) belongs to Z tensor_K C, or selects one such template and returns a GLOBAL original minimum if the nonzero original H-ball is nonempty, and otherwise certifies that this ball is empty. The first outcome is only failure of this family, not an empty-ball certificate. No complete listing of the H-ball is asserted. The coefficient embedding of K into C is fixed throughout.

A conservative total bound is

    (n+N+D+2)^{O(D^2)} beta^{O(1)},                         (3)

including zero-error expected quantum binomial arithmetic and all original-line SVP calls. The exponent on ORIGINAL beta is absolute. An unfinished or bounded-failure arithmetic call cannot certify emptiness. This is quasipolynomial for D=polylog(n) and log N=polylog(n), with the displayed structural exponent charged.

## 2. Exact whole-family membership with few parameters

Acquire a K-matrix C whose kernel is Z in the written N-column dictionary. Enumerate the exponent-pair patterns in (2). There are at most sum_(s=1)^D N^(2s)=N^{O(D)} such patterns, before rejecting explicit weight failures. Each factor has positive maximum weight, so s<=D loses none of the declared family.

For one pattern, expand P_b symbolically in the dictionary. Its coefficient vector v(b) has entries in Z[b_1,...,b_s], each of total parameter degree at most s; the formal expansion has at most 2^s terms. Coefficient sums and bit heights are bounded structurally. The exact membership system is

    C v(b)=0, b_j!=0 for every j.                           (4)

There is no guessed rational-parameter box and no rational-point oracle. Write b_j=u_j+i w_j with real variables. Encode the chosen embedding of F by ONE additional real primitive variable alpha, its minimal polynomial and a rational isolating interval. Reduce all F-coefficients in the power basis of alpha. Real and imaginary parts of (4), together with u_j^2+w_j^2>0, give at most 2s+1 real variables, O(N+s) tests and degree O(n+D).

Singly exponential component sampling decides emptiness and produces a joint algebraic sample when nonempty. The parameter locus may be positive-dimensional: any sample is sufficient. The component-sampling degree/height bounds give (n+N+D+2)^{O(D^2)} arithmetic and fixed-original-height bit cost. The exponential product expansion is included. Every feasible sample satisfies the exact equations, so its nonzero product belongs to the complexified certified space.

For n=2 one may omit alpha and work over Q(i); excluding it from the main statement only avoids separate primitive-coordinate notation.

## 3. Field membership without a product of sample degrees

Keep one rational univariate representation of all real sample coordinates, including alpha. Select its irreducible rational factor and isolated real root, giving E=Q(theta), a real field containing the selected F. Let m=[F:Q], Delta=[E:Q], and e=Delta/m. Since E=F(theta), the products

    alpha^r theta^t, 0<=r<m, 0<=t<e,                       (5)

form a Q-basis of E. Rational matrix inversion in the theta basis acquires relative F-coordinates. It tests u_j,w_j in F and returns their exact coordinates when they belong. This conversion is polynomial in Delta and the sampled written heights, with a fixed original-height exponent; no field composita across coordinates are formed.

Because E is real and K=F(i), b_j belongs to K exactly when u_j and w_j both belong to F. Discard every factor whose b_j does not belong to K. This discards factors, not the successful product or its certification.

## 4. Every successful algebraic sample covers every physical target

Fix any nonzero original x through H. Equation (1) and membership (4) imply P_b((sigma_a x)_a)=0 for EVERY successful complex sample, even when its coefficients are not in K. All sigma_a(x) are nonzero. Therefore some j satisfies

    product_a sigma_a(x)^(mu_(j,a)-nu_(j,a))=b_j.            (6)

The left side lies in K^*. Thus that factor's parameter b_j necessarily belongs to K and was retained. This proves a cover by the retained K-binomial factors for every sample; no sample-density, probability or isolated-point condition is needed. If no factor is retained, the certified nonzero H-ball is empty.

For each retained factor put Theta_j=sum_a(mu_(j,a)-nu_(j,a)) sigma_a. The distinct positive taps are less than 2n and hence give distinct automorphisms; mu_j!=nu_j therefore makes Theta_j NONZERO. Exponents have size at most D. Apply the published small-tap singular-binomial operation to (Theta_j,b_j,H). It acquires at most 2n standard E_j-lines, [E_j:Q]<=2D, covering all original capped solutions of (6).

Intersect every proposed line with the ORIGINAL I and retain the original metric. Run exact SVP on every nonzero intersection, including spurious lines, and keep its minimum if its energy is at most H. At most 2ns line calls are required. Their height and arithmetic bounds are polynomial in the sampled input data; their exponential dimension cost is 2^{O(D)}. All these costs are absorbed in (3).

Do not reject a returned shorter original word merely because it fails the particular binomial: the inherited line cover intentionally permits such words. If any output survives, then mu(I)<=H. Every actual global minimum consequently satisfies (1), lies in a retained binomial line, and is no longer than that line's SVP output. Taking the least energy among ALL retained line minima therefore gives the GLOBAL original minimum. If no output survives after all calls complete, the entire nonzero H-ball is empty. There is no need to know mu in advance.

## 5. Scope, prior credit and what is not acquired

The whole-family membership step and the usefulness of arbitrary algebraic samples are established paradigms in [GLOBAL_SLOPE_RELATION_SEARCH.md](GLOBAL_SLOPE_RELATION_SEARCH.md) and [ADAPTIVE_NORM_BANK_ACQUISITION.md](ADAPTIVE_NORM_BANK_ACQUISITION.md). Those sources search products of lower-field linear norm factors. This note instead uses binomials in written small Galois-tap monomials, the exact K-membership implication (6), and [SMALL_TAP_BINOMIAL_LINE_COVERS.md](SMALL_TAP_BINOMIAL_LINE_COVERS.md). [FIELD_VALUED_PSD_FACE_CLOSURE.md](FIELD_VALUED_PSD_FACE_CLOSURE.md) already prices the one-primitive-coordinate/relative-basis technique used in Section 3. [NORM_FACTOR_BOUNDARY_RECOGNITION.md](NORM_FACTOR_BOUNDARY_RECOGNITION.md) recognizes selected norm equations, while [POWERED_CONVEX_COEFFICIENT_ACQUISITION.md](POWERED_CONVEX_COEFFICIENT_ACQUISITION.md) acquires an integer passing span by a different convex test; neither supplies the missing uniform capture here.

This searches the entire declared product family in Z, not only products present in a chosen basis, and not only one/two-column intersections. Its success contract has NO arity loss in H. Its failure says only that no declared product is in the complexified acquired space. It does not assert that a favorable product exists there whenever an original short word exists.

For an elementary separation from two-column tests, take n>=8, I=R, the coefficient metric q_0, H=1, taps {1,3,5}, D=8, and Z spanned by (X_1^3-X_3)(X_1^5-X_5). The cap-one words are zero and roots of unity, so this four-monomial polynomial is certified. Its one-dimensional span meets no one/two-column coordinate space nontrivially, but (2) passes with both ratios one and the original-line readout recovers the minimum. This is only an illustrative selection gate: factoring this particular supplied polynomial also works, and no new portfolio coverage beyond all earlier operations is asserted.

For labeled Witt spaces, every selected product still has the same valid common label H as Z. The origin-centered coefficient-envelope ceiling on those labels is unchanged. Taking products of separate certified equations is sound on their common target set but changes total weight and does not raise that cap. This operation therefore cannot by itself cover high-minimum inputs outside the existing certificate radius. It remains a separate readout/selection composition, not a global SVP algorithm or an escape from the supplier ceiling.

Review record: the complete working proof through (6), Sections 1–5 has full saved-copy reviews from root, proof auditor, Socratic peer and results auditor: all PASS. Full final repository-copy analytical reviews by root, proof auditor, Socratic peer and results auditor: all PASS. Mathematics and links are frozen.
