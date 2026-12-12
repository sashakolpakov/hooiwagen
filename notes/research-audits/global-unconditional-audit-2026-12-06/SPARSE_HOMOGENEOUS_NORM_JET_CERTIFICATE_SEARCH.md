# Complete sparse coefficient search after norm-jet value acquisition

Analytical proof, 2026-12-09. All four full final-copy reviews through (9), Sections 1--6, by author/Socratic peer, root, proof auditor and results auditor: PASS. Author full frozen-copy readback: PASS. This combines the complete norm-jet value module with existing compact product-reference Grams and bounded-dimensional coefficient SVP. It decides every declared sparse strict norm test; it does not prove that a support passes at an adequate original cap. No mathematical execution or experiment is used.

## 1. Actual module, invariant metric and homogeneous bank

Use K=Q(zeta), zeta^e=i, e>=4 dyadic, O=Z[zeta], and A_0=Z[i]. Supply an acquired full O-module M in K^2, its ordinary basis and original-word map, with the original positive metric

    q(z)=av_K h(z,z), h(z,z)=z H conjugate(z)^T.             (1)

Here h is a positive K-Hermitian form in the linear-first convention. This K-invariance is a hypothesis, not an automatic property of an arbitrary ordinary lattice Gram. Change to the acquired dyadic-local chart of the full norm-jet theorem and transport h and the original-word map exactly. M need not be globally free. All global ideal conditions and finite-index glue remain in M.

Let G_0,...,G_e be the normalized coefficients of Norm_(K/Q(i))(x+Ty), with d_j=e/gcd(e,j), G_j=A_j/d_j and endpoint divisors one. For numerical k>=1 consider homogeneous jet degree k:

    P_nu=product_(j=0)^e G_j^(nu_j), sum_j nu_j=k,
    N_k=binom(e+k,k).                                    (2)

Each P_nu has physical holomorphic degree e k in the e complex embedding blocks. Different k are not mixed under one homogeneous evaluation bound. Supply a positive rational energy cap B and numerical support limit 1<=u<=N_k. Include all source, metric, cap and chart heights in the ORIGINAL bit parameter beta.

The conclusion is a complete search over supports of at most u columns of (2), using EVERY Gaussian-integer-valued coefficient combination on the actual source. It either supplies a nonzero such polynomial P satisfying the strict squared-norm test below, or certifies that none of those supports contains a vector passing that exact test. The latter is not an empty-ball certificate.

## 2. Exact coefficient lattice on every support

Acquire the complete degree-at-most-k value lattice V_k(M) by the [complete norm-jet value closure](FULL_NORM_JET_POLYNOMIAL_VALUE_CLOSURE.md). Its rank is N=binom(e+k+1,k), and its cost is

    (e+k+2)^O(k log^2(e+2)) beta^O(1).                    (3)

For a selected support S of s<=u degree-k coordinates, project this actual value lattice onto those coordinates:

    V_S=span_(A_0){(P_nu(z))_(nu in S):z in M},
    C_S={c in Q(i)^s: c v belongs to A_0 for all v in V_S}.
                                                               (4)

Gaussian normal forms acquire both lattices exactly. Here c is a coefficient row and c v is the bilinear polynomial evaluation pairing; no unintended conjugation is inserted into the integrality condition. For a column basis W of V_S, the condition is c W in A_0^s. This is the FULL integer-valued coefficient lattice on that support, not only a span of previously normalized individual columns. It includes joint divisions arising from the actual correlated norm-jet image.

The full-G Jacobian theorem proves algebraic independence of all G_j. Thus the columns in (2), and every selected subset, are physically independent. V_S has full Gaussian rank s, and a nonzero c gives a nonzero polynomial. No formal identity is mistaken for an acquired equation. All original nonfree conditions enter through V_k(M) and survive the projection and dualization.

## 3. Compact exact product-reference Gram

Interpolate each G_j from Norm(x+t y), 0<=t<=e, retaining its rational Gaussian coefficients and the known d_j. Expanding (2) expresses all requested columns as known Gaussian-rational combinations of at most R_k<=(e+1)^k ordered raw products. Multiplicities can reduce this count but are unnecessary for the bound. Each raw product is Norm_(K/Q(i))(F), where F is a homogeneous product of k K-linear forms on the SAME pair (x,y). Its local degree is k. Every interpolation divisor and coefficient transport is retained.

Put S_H=H^(-T). The local degree-k polynomial space Sym^k(C^2) has dimension k+1. Its product-reference inner product has monomial Gram

    <X^alpha,X^gamma>_(S_H)
      =gamma!/k! * [Y^gamma] product_(j=1)^2
                                 (sum_(l=1)^2 (S_H)_(jl)Y_l)^(alpha_j),
    |alpha|=|gamma|=k.                                  (5)

At H=I the squared monomial norm is alpha!/k!, fixing the normalization. Its evaluation inequality is |f(z)|^2<=||f||^2 h(z,z)^k. Coefficient powering, (5), and pairwise contractions of raw local polynomials take polynomially many operations in k per raw pair because the local rank is two. This is the compact Sym^k contraction from [the compact tensor processor](SPARSE_HIGH_MULTIPLICITY_TENSOR_PROCESSOR.md), not a generic large-factor permanent algorithm.

If c_ab in K is the local pairing of raw polynomials F_a,F_b, their global product-reference Gram is

    Gamma_raw(a,b)=Norm_(K/Q(i))(c_ab).                   (6)

The global holomorphic polynomial is the tensor product over the e embeddings fixing i, so its inner product is the product of local pairings. Formula (6) is exact, Hermitian and positive semidefinite. Apply the known interpolation matrix on both sides to get the exact Gram Gamma on the G-monomial columns. On every selected support it is positive definite by physical independence.

This is a product of local symmetric-tensor reference metrics. It is not identified with an unnormalized global Fischer or Bombieri metric. The embedding blocks are orthogonal because (1) is a traced K-Hermitian form. That factorization is not asserted for an arbitrary ordinary Gaussian metric with cross-embedding terms.

All R_k^2 pairings and written G-monomial transports can be computed within (e+k+2)^O(k) beta^O(1) time. Their bit heights are a structural factor times a fixed polynomial in ORIGINAL beta: degree-k multiplication adds O(k) times input height, factorials add O(k log k), and a field norm has degree e. No full degree-e k array in 2e variables is materialized.

## 4. The exact strict test and coefficient SVP

For c in C_S let kappa(c)=c Gamma_S conjugate(c)^T be its SQUARED product-reference norm. Tensor evaluation gives

    |P_c(z)|^2 <= kappa(c) product_(sigma:K->C, sigma(i)=i)
                                                    sigma(h(z,z))^k
                <= kappa(c) q(z)^(e k).                 (7)

The second inequality is arithmetic-geometric mean on the e nonnegative energies; their average is q(z). No field house or higher profile moment replaces that mean. All values P_c(z) on M are Gaussian integers by (4). Consequently

    kappa(c) B^(e k)<1                                  (8)

forces P_c(z)=0 for EVERY original z in M through energy B. The exponent e k is the physical degree and is fully charged. Using a length norm instead of kappa would require squaring it; (8) already uses the squared-norm convention.

Realify C_S as an ordinary rank-2s lattice with its exact rational Gram. Exact SVP returns a nonzero vector of minimum kappa. A support therefore passes if and only if its coefficient lattice contains any vector satisfying (8); coefficient sizes are not replaced by a guessed box. The rational strict comparison, including equality rejection, costs polynomial time in the written numbers and e k. Binary B contributes O(e k) times its bit height to B^(e k), not enumeration through numerical B.

For definiteness use the exact Voronoi algorithms of Micciancio--Voulgaris, Theorem 3.9 and Section 4; their printed-page-5 entry-size paragraph charges polynomial input-bit dependence. The inner-product and lattice-coordinate operations work on a rational Gram representation, without algebraic Cholesky coordinates. The conservative bound 2^O(s^2) times a fixed polynomial in written Gram/basis heights suffices and is already used in the inherited sparse coefficient processor. Nonpassing supports incur their full cost; no positive hit probability is assumed.

## 5. Exhaustive support selection remains priced

Enumerate every nonempty support of size at most u in (2). There are at most (N_k+1)^u such supports. Obtain each coefficient lattice directly from the same acquired V_k(M), and use its corresponding exact Gram. One may stop after any strict certificate, or complete the enumeration to certify absence of a passing vector in the entire declared sparse family.

The value module and global Gram can be reused. Repeated support restrictions use minors and normal forms of already acquired matrices; they do not recursively raise the original-height exponent. Combining (3), the raw contractions and all support SVPs gives the conservative cost

    (e+k+2)^O(k log^2(e+2)+k u) * 2^O(u^2) * beta^O(1).
                                                               (9)

The exponent on ORIGINAL beta is absolute. Output coefficients and all failed-support arithmetic have the same fixed-height form. Numerical k and u are explicit parameters. If k,u are polylogarithmic in e, (9) is quasipolynomial even though N_k and the full value-module rank N may themselves be quasipolynomial. This does not make an HN call on rank N affordable; it replaces that proposed call by complete dimension-at-most-2u searches in a declared family.

One can instead use any supplied list of supports, charging its cardinality rather than (N_k+1)^u. No claim is made that a universal affordable list contains a useful support at every original minimum. Exhausting the entire family only certifies failure of criterion (8) in that family. Every inherited arithmetic acquisition must finish successfully before that negative family conclusion is returned; an unfinished or failed bounded call is not such a certificate.

## 6. Original scope and prior credit

This is a composition of the complete ACTUAL norm-jet value acquisition, the existing compact mixed-product Gram, and the existing sparse coefficient-SVP processor. The connection is that sparse search now uses the complete joint integer-valued lattice of the normalized jet bank, including all degree-k resaturation, instead of only individually divided columns. It is not a new SVP algorithm or a new tensor contraction theorem.

An original unary ideal over the next quadratic dyadic field K'/K restricts to a full possibly nonfree O-module of rank two. Its invariant original metric becomes the trace of a positive K-Hermitian form, so (1) remains valid. Preserve that metric and original-word map. A correlated rank-one pair (x,cx) from a unary K-ideal does not satisfy the full rank-two hypothesis used to acquire V_k(M); this proof does not repair that mismatch or acquire a minimum-bearing rank-two image in higher rank.

Every accepted output is a nonzero polynomial annihilator of the full original B-ball. It need not have a useful zero set, a finite original-word decoder or a lower-field line factor. Neither an affordable passing support at B>=mu(M), nor a useful subsequent readout, is established. The Witt-envelope ceilings apply only when their own coefficient-envelope hypotheses hold; the present complete value module is not asserted to lie inside that envelope. No quantitative radius gain follows merely from leaving it.

Dependencies: [complete norm-jet value closure](FULL_NORM_JET_POLYNOMIAL_VALUE_CLOSURE.md), [compact tensor processor](SPARSE_HIGH_MULTIPLICITY_TENSOR_PROCESSOR.md) and [mixed-product capture](HOLOMORPHIC_MIXED_PRODUCT_CAPTURE.md). Primary exact lattice algorithm: [Micciancio--Voulgaris, A deterministic single exponential time algorithm for most lattice problems based on Voronoi cell computations](https://cseweb.ucsd.edu/~pvoulgar/files/voronoi_full.pdf), printed page 5 and Theorem 3.9. All four full final saved-copy reviews through (9), Sections 1--6, by author/Socratic peer, root, proof auditor and results auditor: PASS. Factual review metadata frozen; mathematics and citations unchanged.
