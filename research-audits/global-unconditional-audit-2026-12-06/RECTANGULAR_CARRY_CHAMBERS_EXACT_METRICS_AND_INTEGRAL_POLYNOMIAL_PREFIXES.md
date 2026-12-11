# Rectangular carry chambers, exact metrics and integral polynomial prefixes

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026.

An earliest normalized adjacent carry determines an actual rational rectangle in ordinary coefficient coordinates. On that rectangle, product Legendre polynomials give a degree-sensitive evaluation bound independent of its side widths. The resulting selected-span Gram belongs exactly to the coefficient field. Combining it with the already available full integer-valued polynomial lattice gives a source-computable canonical-prefix test and, for a univariate bank, a complete classical word reader after a passing test. No passing test is inferred from singleton physical occupancy.

Exact product moments and simplex/Newton acquisition have published predecessors, cited in Section 7. The contribution here is their explicit conjunction with the source-built carry rectangle and its product reproducing-kernel bound. Neither a first-shell value lattice nor a new general minimum selector is asserted.

## 1. The exact carry rectangle

Let n be dyadic, K=Q(zeta_(2n)), R=Z[zeta], and let I be an actual unary R-ideal with its original positive rational invariant metric. A supplied nonzero frame F in I gives V=F^(-1)I and the exact original objective u -> q_I(Fu). Write u=sum_(i=0)^(n-1) u_i zeta^i, using ordinary real coefficient coordinates on K tensor_Q R. All lattice coordinates u_i are rational.

For a positive half-integer c>=1/2, put [z]_R for coefficientwise centered reduction into [-1/2,1/2). The normalized carry-one chamber is

    C_c={u : cu in [-1/2,1/2)^n,
                 (c+1)u-[(c+1)u]_R=1}.                    (1)

It is exactly the half-open product rectangle

    u_0 in [1/(2(c+1)),1/(2c)),
    u_i in [-1/(2(c+1)),1/(2(c+1)))  for 1<=i<n.        (2)

For i>0, the zero carry at c+1 imposes the second interval, which already implies centeredness at c. For i=0, carry one gives 1/2<=(c+1)u_0<3/2. Intersecting with cu_0<1/2 gives (2), since 1/(2c)<=3/(2(c+1)) for c>=1/2. The lower bound also guarantees the other centeredness inequality.

Let B_c be the CLOSED rectangle obtained by closing all intervals in (2). Every physical word in (1), including every possible equality at a lower endpoint, lies in B_c. Its first side has length 1/[2c(c+1)], and each other side has length 1/(c+1). All lengths are strictly positive. Closing the box changes neither its product moments nor any supremum estimate, and only adds safe reference points. It does not alter the exact half-open chamber used in final membership checks.

The earlier source-built chamber banks provide F and a paid finite menu of c. On a successful singleton-isolation draw, one unrecognized menu member has exactly one original first in V intersect C_c after root normalization. The present construction applies to every written member, empty or occupied; it does not recognize that event or its index.

## 2. A pointwise bound on a product interval

For any positive-sided real rectangle B in R^n, let E_B denote normalized product-uniform integration. Every complex polynomial P of total physical degree at most T satisfies

    sup_(x in B) |P(x)|^2 <= A_(n,T) E_B |P|^2,
    A_(n,T)=sum_(|alpha|<=T) product_i(2alpha_i+1)
           <=3^T binom(n+T,T).                            (3)

This includes T=0, for which A_(n,0)=1. Affinely map each interval to [-1,1]. Let L_j be the ordinary Legendre polynomial, with L_j(1)=1. Its normalized squared norm on [-1,1] is 1/(2j+1), and |L_j(t)|<=1 there. The latter follows, for example, by expanding the elementary identity

    L_j(t)=(1/pi) integral_0^pi
           (t+i sqrt(1-t^2) cos(theta))^j dtheta;

the base has modulus at most one. Orthogonality and the norm follow by integrating the Rodrigues formula by parts. Thus

    phi_alpha(x)=product_i sqrt(2alpha_i+1) L_(alpha_i)(x_i)

is an orthonormal basis for the degree-at-most-T polynomial space, with |alpha|<=T. Cauchy--Schwarz in this basis gives the first inequality in (3). Since 2j+1<=3^j for every integer j>=0, the number of multi-indices gives the second inequality. At a common corner every squared basis value attains its bound, so A_(n,T) is also the exact maximum reproducing-kernel diagonal for this full polynomial space.

No Legendre expansion is required by the algorithm. The rational integer A_(n,T), or its displayed rational upper bound, is used only to certify evaluation. For T=O(log n), its logarithm is O(T log(n+T)); there is no exponent proportional to n coming from the thickness of B.

## 3. The exact selected-span metric

Supply a written K-linear span of polynomials in the n ordinary coefficient variables, each of total degree at most T. Remove its exact formal identity kernel and select a K-basis f_1,...,f_u, retaining exact lifts to the written columns. This is a FORMAL polynomial quotient, not a quotient by values on a finite physical cap. A polynomial vanishing on the open interior of B_c is formally zero, so this quotient is precisely the kernel of the following reference Gram:

    H_ij=E_(B_c) bar(f_i) f_j in K.                       (4)

Conjugation in (4) acts on K-coefficients and fixes the real coordinate variables. For any coefficient vector a in K^u,

    a^* sigma(H) a
       =E_(B_c) |sum_j a_j sigma(f_j)(x)|^2               (5)

at every complex embedding sigma, with a interpreted in that local coefficient space. Each sigma(H) is positive definite. The same real box is used at every embedding; no independently chosen local coordinates or incompatible local matrix approximations occur.

All entries in (4) are EXACT field elements. For a coordinate interval [l_i,h_i] and integer k>=0, its normalized moment is

    E x_i^k=(h_i^(k+1)-l_i^(k+1))/((k+1)(h_i-l_i)).      (6)

Multiply these rational moments coordinatewise and contract against the coefficients of bar(f_i)f_j. Consequently H is one exactly written compatible K-Hermitian metric. It needs neither numerical integration nor a transcendental-to-field rounding step. The side lengths enter the bit height, not a loop over their reciprocals.

Applying (3) to every embedded polynomial proves, simultaneously for every x in B_c,

    |sum_j sigma(a_j f_j)(x)|^2
       <=A_(n,T) sigma(a)^* sigma(H) sigma(a).           (7)

For lattice words x in K, the left side is the actual embedded field value. This is a pointwise coefficient-metric statement; it is not a claim that most physical lattice words lie in the box.

## 4. The actual global integer-valued coefficient module

The full module for the selected span can be acquired, rather than merely postulated. Let b_1,...,b_n be an actual ordinary Z-basis of V, obtained by exact normal forms, and substitute x=sum_i b_i z_i into each f_j. Each resulting polynomial in z has total degree at most T and coefficients in K.

For any such polynomial P, the multivariate Newton identity is

    P(z)=sum_(|alpha|<=T) (Delta^alpha P)(0)
                          product_i binom(z_i,alpha_i). (8)

Therefore P(Z^n) is contained in R if and only if P(beta) belongs to R for all nonnegative integer beta with |beta|<=T. Necessity is immediate. For sufficiency, each difference coefficient in (8) is an integral linear combination of these simplex values, and each binomial is an integer even at negative integer arguments. Evaluation on the simplex is also unisolvent: the Newton evaluation matrix is unitriangular in an order refining coordinatewise comparison.

Form the evaluation matrix E, with rows indexed by these beta and columns by f_j, using the actual words sum_i b_i beta_i. The module

    Lambda={a in K^u : E a in R^M},
    M=binom(n+T,T),                                    (9)

is exactly the full R-module of selected polynomials integral on ALL of V. It is not the potentially larger module of polynomials integral only on V intersect C_c, or only on the first shell.

Here is an explicit normal-form acquisition of (9). The matrix E has full K-column rank after the formal quotient. Choose an invertible u-by-u row submatrix E0. Write b=E0 a, so b belongs to R^u. The remaining conditions are (E E0^(-1))b in R^M. Express multiplication and all entries in the power basis of R, clear a common rational denominator, and compute the ordinary integer congruence kernel by HNF or Smith normal form. No denominator factorization or residue-class enumeration is used. Pull this kernel back by E0^(-1). The result is an actual ordinary Z-basis with its integral R-action, of native rank u, together with exact polynomial lifts. A common denominator times R^u is contained in Lambda, so its rank is full.

This is the published simplex integer-value acquisition applied to the actual input ideal and coefficient field. In particular its saturation is justified by all source values in (8), not by an unproved finite-cap interpolation claim.

## 5. Canonical-prefix vanishing and an original-word terminal

Equip Lambda with H. Use squared normalized determinant slopes. Compute its canonical filtration and retain the complete prefix whose constituent slopes are STRICTLY below 1/A_(n,T). Equality is discarded, or a stricter rational threshold may be used. For every actual x in V intersect B_c, all polynomials in that prefix vanish at x.

Indeed evaluation at x maps Lambda R-linearly into R. On the first semistable term with squared slope lambda, (7) bounds the squared operator norm by A_(n,T) at every place. If evaluation were nonzero, quotient by its saturated kernel with the orthogonal quotient metric. Semistability bounds the squared normalized determinant of this rank-one quotient above by lambda. Contraction then bounds its nonzero image ideal's squared normalized determinant above by A_(n,T)lambda<1. A nonzero integral ideal of R has scale at least one, a contradiction. Thus the first term lies in the evaluation kernel. Evaluation descends to its orthogonal quotient with no increase in operator norm; repeat for each subsequent term below the threshold. The same computed prefix works simultaneously for every x in the reference box which belongs to V.

For a general multivariate selected span, this supplies actual equations only; a separately priced original-word reader remains necessary. There is a direct terminal for the univariate bank

    span_K{1,X,...,X^T},     X(x)=sum_i x_i zeta^i=x.   (10)

If the prefix is nonzero, choose any nonzero lifted polynomial P(X). On every occupied branch it cannot be a nonzero constant. Factor P over K by the standard unconditional classical number-field polynomial-factorization algorithm, and retain its linear roots in K. There are at most T distinct roots. Check each root for membership in V, exact half-open chamber (1), every supplied original cap/grade restriction, and the original objective of F times that root. On a false or empty branch a constant polynomial simply gives no roots; nonlinear factors with no K-root are ignored. Every retained output is an actual original word, and every original word in that branch is among the roots.

Trying every member of a charged chamber bank and comparing genuine nonzero candidates returns an original first if at least one first-bearing member has a nonzero prefix. This last passing hypothesis is additional to the known singleton-occupancy event. A word returned from a false branch is not declared minimum without that global completeness premise.

## 6. Heights, clocks and exact scope

Let beta include the original input, actual frame and ideal basis, selected polynomial coefficients and circuit-to-polynomial expansion data, and the rational endpoints. An explicit ordinary monomial expansion has at most binom(n+T,T) terms per selected polynomial. Exact expansion, formal quotient, moments through degree 2T, simplex evaluations and the integer kernel therefore have total cost

    (n+T+u)^(O(T+1)) poly(beta),                         (11)

with a fixed exponent on the original binary height. Elementary field operations are charged in degree n. The selected expressions must be given explicitly or with a paid expansion of numerical degree T; an exponentially high-degree circuit is not a free input. No evaluation over the whole (T+1)^n box is used. Difference coefficients, if used directly, require at most 2^T evaluations per simplex multi-index.

All field coefficients, moments, powers, common denominators and normal-form output heights have bit lengths polynomial in their explicit matrix sizes, n, T and beta. Large sums contribute their logarithmic term counts to height. A very thin rational interval costs its endpoint bits times a polynomial in T, not its numerical inverse width. No independence from the original frame's written height is assumed.

Canonical filtration has its separately charged native-rank cost

    exp(O(u^4 log^2(2n)+u^8)) poly(acquired height).      (12)

Recognized preprocessing failures and bounded error of every call are allocated over all paid bank members. At fixed T and fixed selected rank u, (11)--(12) give strict 2^(O(log^2 n)) times a fixed polynomial in original height. At T=O(log n), the classical Gram/module stage is still strict quasipolynomial, but u=T+1 in (10) gives the larger generic filtration clock in (12). Its rank dependence must not be suppressed. Classical factoring and all false root branches are polynomial in the numerical degree and written field/coefficient heights.

The polynomial numerical output modulus in the new cubic-section construction does not change (9) into a finite-shell module. It can supply a concrete written source and exact objective, but an n-dimensional residue group of modulus Q still has Q^n elements. No enumeration or sparse-state claim follows from numerical Q being polynomial. Likewise, singleton occupancy says nothing by itself about the determinant of H on Lambda. This note supplies the metric, the full global integral coefficient lattice, and a measured sufficient equation/readout gate; it does not prove that gate on every original input.

## 7. Predecessors and review scope

The following public sources are pinned at commit 3c7aec3fed31d48eb388c8ee031699bc9e204f41 in sashakolpakov/hooiwagen:

- [Integer-valued polynomial image acquisition](https://github.com/sashakolpakov/hooiwagen/blob/3c7aec3fed31d48eb388c8ee031699bc9e204f41/research-audits/global-unconditional-audit-2026-12-06/INTEGER_VALUED_POLYNOMIAL_IMAGE_ACQUISITION.md) already proves simplex/Newton acquisition with its full degree cost. Section 4 reproduces the argument over K on the actual ideal.
- [Grid image and moment contraction](https://github.com/sashakolpakov/hooiwagen/blob/3c7aec3fed31d48eb388c8ee031699bc9e204f41/research-audits/global-unconditional-audit-2026-12-06/GRID_IMAGE_AND_MOMENT_CONTRACTION.md) prices exact product moments and keeps their distinction from filtered physical counts. Earlier rectangular Ritz search similarly uses product intervals; no novelty is claimed for product moments themselves.
- [Isolated spherical-cap compatible Gram](https://github.com/sashakolpakov/hooiwagen/blob/3c7aec3fed31d48eb388c8ee031699bc9e204f41/research-audits/global-unconditional-audit-2026-12-06/ISOLATED_SPHERICAL_CAP_COMPATIBLE_GRAM.md) already combines singleton physical occupancy, a selected-span reference Gram and a sufficient canonical test. The rectangle here has exact rational moments and the product bound (3); this is not a new implication from singleton occupancy to adequacy.
- [Randomized compact frames with unique root-carry chambers](https://github.com/sashakolpakov/hooiwagen/blob/3c7aec3fed31d48eb388c8ee031699bc9e204f41/research-audits/global-unconditional-audit-2026-12-06/RANDOMIZED_COMPACT_FRAMES_WITH_UNIQUE_ROOT_CARRY_CHAMBERS.md) supplies the earlier root-chamber bank. The later [biased-integral-isolation refinement](BIASED_INTEGRAL_ISOLATION_AND_SINGLETON_FIRST_SHELL_CHAMBERS.md), first frozen at source-draft SHA256 dbe81692a85a12c842704bb2b2a849d9da4c66afd00b256f7090bd6778a01f81 and subsequently revised, supplies singleton occupancy; it is used only for that optional coverage promise, not any metric proof above.
- [Trace-bound exact SVP](https://github.com/sashakolpakov/hooiwagen/blob/3c7aec3fed31d48eb388c8ee031699bc9e204f41/TRACE_BOUND_EXACT_SVP.md) gives the semistable integral-evaluation argument, while [one homogeneous relation and exact original readout](https://github.com/sashakolpakov/hooiwagen/blob/3c7aec3fed31d48eb388c8ee031699bc9e204f41/research-audits/global-unconditional-audit-2026-12-06/ONE_HOMOGENEOUS_RELATION_AND_EXACT_ORIGINAL_READOUT.md) records the classical number-field factoring interface. The affine polynomial terminal in Section 5 uses that same standard factoring operation.

This proof was developed analytically, with static source reads only. No mathematical program, experiment, test, build, repository edit or Git mutation was performed.
