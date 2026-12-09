# A uniform dyadic conductor for the rotation-invariant quartic tag

Analytical source note, 2026-12-09. All four full final source-copy reviews through (5), Sections 1--5, by author/Socratic peer, root, proof auditor and results auditor: PASS. The quartic tag, exact inversion and bounded partial fibres are inherited from [ROTATION_INVARIANT_QUARTIC_TAG.md](../../ROTATION_INVARIANT_QUARTIC_TAG.md). This note proves a constant dyadic inverse denominator and its whole-coordinate polynomial-value conductor. It does not acquire an attained short tag. No mathematical execution was used.

## 1. Actual source and the declared bank

Let K=Q(zeta), zeta^e=i, e>=4 dyadic, n=2e, O=Z[zeta], A_0=Z[i], rho=1-i and pi=1-zeta. Let A=Z_2[i] and B=O tensor Z_2. Write tau(zeta)=zeta^(-3) and

    Phi(x)=x^3 tau(x),  T=3 id+tau.                       (1)

The original input is a fractional O-ideal I with its acquired ordinary basis, positive unary trace metric q_I(x)=av_K(alpha x bar(x)), and original-word map. Acquire v=v_pi(I), choose b=pi^v, and put J=b^(-1)I, alpha'=alpha b bar(b). Then J_(pi)=B, q_J(z)=q_I(bz), and Phi(bz)=Phi(b)Phi(z). This local normalization retains every odd ideal condition and does not choose a global generator of I.

Expand Phi(z)=sum_(j=0)^(e-1) phi_j(z)zeta^j in the Gaussian power basis. Each phi_j is an integral quartic polynomial on the e Gaussian coordinates of B. For numerical k>=1 take ALL monomials in these e output coordinates of total degree at most k, including the constant. Their number is N=binom(e+k,k). Define V_k(J) to be the Gaussian span of their actual value vectors on J. This is a whole Gaussian coordinate bank; it differs from the much smaller K-univariate bank 1,Phi,...,Phi^k.

The O-span of Phi(I) is exactly the fractional ideal I^3 tau(I). Containment is immediate. For reverse local equality, at any prime choose a word attaining the ideal valuations simultaneously at that prime and its tau-preimage, using ideal CRT. Its tag attains the required valuation. This does not assert that the Gaussian span of the coordinate value vectors is an unrestricted product, or that every member of the ideal is attained by Phi.

## 2. A dyadic inverse denominator independent of e

The derivative of Phi at1 is T. We claim

    rho^4 T^(-1) belongs to End_A(B).                    (2)

This is a statement over the DYADIC localization or completion, not over global Z[i]. In particular the odd factors of the denominators below are units only locally.

Use the basis zeta^a, 0<=a<e. The index a=0 is fixed with multiplier1, so its T-pivot is4 and requires exactly rho^4. The index a=e/2 is fixed with multiplier-1, so its pivot is2 and requires rho^2.

For every other nonzero index write a=2^t u, u odd, and q=e/2^t>=4. Multiplication by-3 on indices modulo e has orbit length d=ord_q(-3). For q=4, d=1 and v_2((-3)^d-1)=2. For q>=8, d=q/4 and the elementary repeated-squaring identity gives v_2((-3)^d-1)=log_2(q). Consequently the total multiplier after one index orbit is zeta^(a[(-3)^d-1])=i^odd, hence epsilon=+i or-i.

If P is this monomial orbit block, P^d=epsilon I. The finite geometric identity inverts 3I+P with integral numerator and denominator 3^d-(-1)^d epsilon. Its rho-valuation is exactly1: its Gaussian norm is 3^(2d)+1, which has 2-adic valuation1. Thus every nonexceptional block loses at most one rho. Together with the two exceptional blocks this proves (2), and the constant block shows that rho^4 is the sharp scalar inverse-denominator exponent. The same conclusion holds directly for e=1,2, although the applications here assume e>=4.

## 3. A fixed output ball and all-degree stopping bound

Logarithm and exponential are inverse isometries between 1+rho^3 B and rho^3 B: their normalized 2-adic valuation exceeds1, so their convergent series preserve these ideals. For any y in1+rho^7 B, set u=T^(-1)log(y) in rho^3 B and z=exp(u). Then Phi(z)=exp(3u+tau(u))=y. Thus

    Phi(B) contains 1+rho^7 B.                         (3)

Generic inverse-denominator Hensel gives the weaker depth9; (3) uses the multiplicative form. The actual e-coordinate image therefore contains (1,0,...,0)+rho^7 A^e. Put w_2(k)=sum_(r>=1)floor(k/2^r). Product Gaussian q-ordering, integral translation and common output scaling give

    rho^L A^N subset V_k(B) subset A^N,
    L=7k+w_2(k)=O(k).                                  (4)

A product Newton basis indexed by |nu|<=k loses sum_j w_2(nu_j)<=w_2(k); scaling its degree costs at most7k. The bound is independent of e except for the written rank N. The image ball is only a conductor witness; replacing the actual image by that ball generally computes the wrong exact value module.

The nonzero Jacobian proves algebraic independence of the e coordinate polynomials phi_j. Thus V_k(B), and the global V_k(J), have full Gaussian rank N. No universal polynomial identity is mistaken for an acquired short-word equation.

## 4. Exact acquisition is already a priced Newton operation

Use the actual ordinary integer basis of J, of rank n=2e. Every declared output monomial has total ordinary source degree at most4k. Evaluate its vector on the integer simplex

    {c in Z_(>=0)^n:sum c_j<=4k},
    M=binom(n+4k,4k).                                  (5)

The multivariate integer Newton identity proves that these actual-word evaluations generate V_k(J): every integer source point has an integer combination of simplex evaluation vectors. Conversely every sampled vector is an actual value. Gaussian normal forms acquire V_k(J) and its bilinear coefficient dual exactly. This is the published higher-degree operation in [INTEGER_VALUED_POLYNOMIAL_IMAGE_ACQUISITION.md](INTEGER_VALUED_POLYNOMIAL_IMAGE_ACQUISITION.md), applied to a fixed quartic circuit; no new generic extraction algorithm is claimed.

Circuit evaluation, powers through k and normal forms cost (n+k+2)^O(k) beta^O(1), where beta includes original ideal/metric/chart heights and the exponent on ORIGINAL beta is absolute. Sample words have coefficient sizes O(k); evaluating a degree4k expression multiplies input height by O(k), rather than raising its exponent. The full N columns and all M points are charged. This is quasipolynomial for numerical k polylogarithmic in n, not polynomial in log(k).

Alternatively, any exact dyadic residue acquisition for this same bank need only reach precision rho^L from(4), then adjoin rho^L A^N. This does not price an unprovided faster residue algorithm or remove independent odd/global conditions. Formula(5) already handles all those conditions directly on actual J. The original metric is transported exactly; no geometric radius follows from the arithmetic conductor.

## 5. Partial fibres, tensoring and the selection boundary

The existing quartic-tag proof gives polynomial-bit exact inversion and, at EVERY supplied dyadic tag, at most (2n)^3 preimage cosets. This is a width bound for one named tag, including unattainable tags; it does not bound the number of tag values. At depth rho^L, the contained unit ball in(3) alone has 2^(e(L-7)) distinct tag residues when L>=7. These local residues need not contain an original cap word. No algorithmic lower bound follows from this count; it only prevents treating inverse-fibre width as a bound on tag-choice branching.

Repeated products within the declared coordinate algebra increase the charged total degree k. The same complete value module and conductor(4) include every joint division at that degree. Tensoring cannot be priced by its depth while ignoring total degree, written N, or the number of selected tag residues. A useful attained-tag selector, a geometric inequality forcing one of its branches, or a different input-derived feature remains an additional requirement.

The whole-coordinate bank may have quasipolynomial rank, so the upstream exponential-in-rank-powers HN procedure is not thereby quasipolynomial. Sparse coefficient search, a compact K-feature bank, or another separately priced optimization is required. None is supplied merely by(2)--(5). Higher module rank likewise requires original coupled-coordinate tags and membership data; this unary local argument is not a general higher-rank solver.

Prior references: repository-root [ROTATION_INVARIANT_QUARTIC_TAG.md](../../ROTATION_INVARIANT_QUARTIC_TAG.md) for Phi and complete/partial inversion; audit-dir [INTEGER_VALUED_POLYNOMIAL_IMAGE_ACQUISITION.md](INTEGER_VALUED_POLYNOMIAL_IMAGE_ACQUISITION.md) for(5); [Q_ORDERING_JOINT_E_VALUE_MODULES.md](Q_ORDERING_JOINT_E_VALUE_MODULES.md) and [FULL_NORM_JET_POLYNOMIAL_VALUE_CLOSURE.md](FULL_NORM_JET_POLYNOMIAL_VALUE_CLOSURE.md) for the product conductor and inverse-denominator comparison. All four full final source-copy reviews: PASS; no mathematical experiment was run.
