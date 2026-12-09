# The complete affine quartic-norm family has exponential linear rank

Analytical composition, 2026-12-09. Root proposed the complete norm-family test; Socratic peer checked the additive parameter span, field descent and persistence under exact-score restrictions. The squarefree-character rank mechanism has the explicit tracked antecedent credited in Section5. All four FULL private saved-copy reviews (root, proof auditor, Socratic peer and results auditor): PASS. All four FULL final repository-copy reviews: PASS.

## 1. The declared family and exact claim

Let K=Q(zeta_(2n)), E=Q(i), R=O_K, and n>=8 be dyadic. Put m=[K:E]=n/2 and H=Gal(K/E). Let I be an actual fractional R-ideal, tau=sigma_(-3), W(x)=x^3 tau(x), and J=I^3 tau(I). Fix any NONZERO c in J^(-1). For each a in R consider the E-valued polynomial

    P_a(x)=N_(K/E)(a+c W(x)).                            (1)

The polynomial is taken on the E-vector space K, not only on a finite set of original words. It is holomorphic for the complex structure given by multiplication by i. On x in I, a+cW(x) lies in R, so P_a(x) lies in Z[i]. The fixed c may be supplied or acquired as a nonzero element of the written ideal J^(-1); its written height is charged. No useful norm or shortness of c is assumed.

The COMPLETE E-linear span of all polynomials(1) has dimension

    dim_E span_E{P_a:a in R}=2^m.                       (2)

The same rank holds after restriction to any positive-radius original Hermitian sphere q=B, to its intersection with one real linear equation S=s when that intersection has positive radius, and to any nonempty relatively open subset of such a reference. In particular a proper cap with nonempty relative interior does not lower this rank. Empty or zero-radius references are outside this statement.

## 2. Squarefree parameter coefficients and quartic injectivity

Extend scalars from E to K and use the independent embedding coordinates z_h=h(x), h in H. They are an invertible linear change from any E-basis coordinates, by separability. Write c_h=h(c), a_h=h(a), and y_h=h(W)=z_h^3 z_(h tau). Expanding the norm gives

    P_a= sum_(U subset H) (product_(h in U)c_h)
               (product_(h notin U)a_h) y^U.            (3)

Every coefficient product in c is nonzero. The monomials y^U are distinct even after substituting the quartic tags. Indeed the exponent map on rational vectors is 3 Id plus a permutation matrix (with either transpose convention). It is invertible: each permutation eigenvalue has absolute value one, so none is -3. Hence different subset indicator vectors give different z-exponents. These 2^m monomials are linearly independent over K.

The coefficient functions a -> product_(h notin U)h(a) are also independent over K. In the independent coordinates (a_h), they are the distinct squarefree monomials. The integral parameter set R is Zariski dense in this E-affine space after scalar extension: choose an integral E-basis beta_1,...,beta_m of K inside R; already the points a=sum_j t_j beta_j with t_j in Z are dense, since a polynomial vanishing on the full integer Cartesian grid is zero by induction on m. The embedding change is invertible. Thus no nonzero linear functional on the 2^m coefficient coordinates in(3) vanishes on every a in R. Those coefficient vectors span all K^(2^m), proving rank 2^m after extension to K.

Each original P_a has coefficients in E in the original E-basis coordinates. Rank of a coefficient matrix over E is unchanged by extension to K. Therefore the calculation descends to the E-linear rank asserted in(2). It does not merely prove a larger rank after allowing unrelated embedding coefficients.

A finite small-height witness exists without any hidden unbounded parameter: the coefficient functions have total degree at most m in the t_j above, so the grid 0<=t_j<=m already spans all coefficient vectors. A subset of 2^m of its rows is independent. This is a theoretical finite witness, not a claim of an efficient scan of its (m+1)^m points. Its individual parameter heights are polynomial in m, the written basis height and log(m+1); the number of required independent rows remains exponential.

## 3. No holomorphic identity is created by one exact score

Identify the real scalar extension of K with C^m through H. The original invariant positive metric q is a positive Hermitian form for this complex structure. In independent complexified coordinates z,w it has the form z^T A w, with A invertible, while a nonzero real linear score has the form ell^T z+b^T w, with b nonzero. Here w is independent of z in the complexification; on the real locus it is the conjugate coordinate. Constants are absorbed in the right-hand sides. The complexified exact reference has equations

    z^T A w=B,       ell^T z+b^T w=s.                   (4)

For generic z the two rows z^T A and b^T are independent. Since m>=2, the two linear equations in w are then solvable. Thus the projection of(4) to the holomorphic z-coordinates is dominant: it contains a nonempty Zariski-open set. With no score equation the same conclusion follows from the single nonzero row z^T A for generic z.

To pass from the real sphere to(4), impose the real affine score first and complete the positive square. Positive radius gives a real sphere in 2m-1 affine coordinates; its complexification is an irreducible nonsingular quadric because its quadratic rank is 2m-1>=3. Its real points are Zariski dense. One elementary justification is to solve locally for one coordinate by a square root at a smooth real point: a polynomial zero on a real open patch is zero on the corresponding complex analytic patch by repeated one-variable identity theorems, and hence on the irreducible quadric. The score-free sphere has the same argument in 2m coordinates.

Consequently a holomorphic polynomial zero on the real reference is zero on its complexification, then zero on a Zariski-open set of z by(4), and therefore is the zero polynomial. A polynomial zero on any nonempty relatively open reference patch is already zero on the entire real sphere, by real-analytic continuation on the connected positive-radius sphere; alternatively the same local complexification argument applies directly. This proves the restriction map is injective on ALL holomorphic polynomials, hence on the span in(2).

This is the original Hermitian q and at most one real linear equality. It is not a statement for an arbitrary collection of exact readings, a finite occupied shell, a zero-radius reference, or every nonholomorphic bank. A rank-one non-invariant isolated quadratic may define the cap, but only its nonempty open patch on the stated original sphere is used here.

## 4. What the rank does and does not price

Every member of(1) has physical degree at most 4m=2n. Each fixed member admits a compact norm/determinant representation; its compact representation alone does not require 2^m coefficients. Nevertheless an EXPLICIT COMPLETE LINEAR coefficient bank containing all of them must have E-rank at least 2^m, even after the exact-score sphere or open-cap identity quotient. Treating it as a polylogarithmic native-rank family is therefore invalid. A full explicit basis already has exponential output size before pricing a Gram or a filtration call.

This does NOT exclude an implicitly represented family, nonlinear optimization over the parameter a, sparse chosen subfamilies, tensor-network contraction, or an input-derived selection of a small successful set. It also does not assert that every successful norm relation requires the complete span. Such methods need their own price and coverage proof; the rank calculation supplies neither. The same warning applies to a norm of a general mixed F: its compact individual circuit does not make the span of all candidate norms small, but no universal lower bound for implicit norm search is proved here.

The coefficient-span statement is independent of the geometry of I and does not say the ideal-sensitive arithmetic, first filtration scale or a passing relation is unchanged. It is an output-rank check for this declared complete family, not a continuous-certificate ceiling or a general obstruction to exact SVP.

## 5. Prior credit and review scope

The tracked [AFFINE_UNIT_NORM_ACTION_SCOPE](AFFINE_UNIT_NORM_ACTION_SCOPE.md) already proves an exact 2^e squarefree-character span for multiplicative translates of N(1+u), and explicitly distinguishes that explicit action representation from compact implicit tensors and scalar image acquisition. That is the structural rank antecedent, not a new principle proved here for the first time. The additional composition is the global additive a-family, its injective quartic substitution and E-descent, and persistence after the present affine-sphere/open-cap restriction.

The tracked [GLOBAL_SPHERE_AFFINE_POWER_ACQUISITION](GLOBAL_SPHERE_AFFINE_POWER_ACQUISITION.md) already records that a holomorphic polynomial of zero full-sphere norm is a global identity, and warns that this fails for general real polynomials. Section3 supplies the one-exact-score version needed here. [RELATIVE_NORM_POLYNOMIAL_LATTICE_ACQUISITION](RELATIVE_NORM_POLYNOMIAL_LATTICE_ACQUISITION.md) prices a different Gaussian-scalar pencil whose common scalar parameter has only m+1 norm coefficients; it does not vary a over the full field as in(1).

All four FULL private and final repository-copy analytical reviews, plus the exact README integration: PASS.
