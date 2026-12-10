# Harmonic cubes and exact higher-degree value modules on large even shells

Analytical theorem, 10 December 2026. This extends the [quadratic rectangle theorem](LARGE_EVEN_SHELL_QUADRATIC_RECTANGLES_AND_POLYNOMIAL_MODULE_EXPONENT.md) and [exact quadratic module theorem](EXACT_QUADRATIC_VALUE_MODULES_ON_SUFFICIENTLY_LARGE_EVEN_SHELLS.md), denoted rectangle66 and exact-module73 below. Root proposed the Gram-cofactor tensors and their Gaussian contraction; the proof auditor and Socratic peer independently checked the integer conventions, multiplier, completion and induction. The result concerns the WHOLE sufficiently large even shell, with its numerical threshold and basis bound paid.

## 1. Input, tensor convention and output

Let L have an actual integral basis of dimension D, positive integral Gram G with det G=1, and basis lengths at most a written B0>=1. Let d>=1 be a numerical integer and assume D>=max(16,2d+12). Write q(x)=x^t Gx in these ordinary integer coordinates. For each j, S_j(Z) denotes symmetric order-j arrays whose entries are integers; one entry is stored per index multiset. In particular x^tensor j stores the ordinary monomials, without multinomial factors, divided powers or normalized symmetrization. A sum over permutations below means the SUM, including repeated entries. Set S_0(Z)=Z and

    Phi_d(x)=(1,x,...,x^tensor d),
    C_(g,d)={(A_0,...,A_d) in direct-sum_(j=0)^d S_j(Z):
                    tr_G A_j=g A_(j-2) for 2<=j<=d},
    V_(g,d)=span_Z{Phi_d(x):x in L, q(x)=g}.                         (1)

Here (tr_G A)_I=sum_(a,b) G_ab A_(a,b,I), with the full ordered sum. Thus contraction and the tensor inner product use their genuine multiplicities even though repeated symmetric entries are stored once. C_(g,d) is an exactly acquired saturated integer kernel. Its ambient width is K=binomial(D+d,d).

For j>=1 define the explicit positive integers

    N_j=j! product_(l=1)^j product_(a=0)^(2(j-l))(D-l+1+2a),
    a_j=4^j (j^2)! N_j,                 m_d=product_(j=1)^d a_j.    (2)

There is an acquired threshold G_d, independent of the requested grade, such that every even integer g>=G_d admits complete acquisition of V_(g,d), with actual grade-g word generators and its rational identity space. One can take

    G_d <= (2D d B0)^O(d^2) m_d^O(1),
    expected cost <= (2D d B0)^O(d^2) m_d^O(1) K^O(1)
                                      poly(beta,log(2+g)).         (3)

All O(1) exponents and the exponent on original written height beta are absolute. The numerical values of d, B0 and m_d are charged, not just their bit lengths. The threshold is computed from measured finite constructions below, rather than supplied as an unspecified constant. In particular log m_d=O(d^3 log(D+d)). If B0 is polynomial in D and d=O(log D), (3) is a general quasipolynomial bound exp(O(log^4 D)) times a fixed polynomial in original bits and log-grade. It is not a strict exp(O(log^2 D)) assertion. Other polylogarithmic d and quasipolynomial numerical B0 remain general quasipolynomial with their displayed costs. Small-basis preprocessing on marked inputs is separately charged.

## 2. Integral orthogonal tensors and a numerical harmonic multiplier

For j integer vectors u_1,...,u_j, let U_(i-1) have columns u_1,...,u_(i-1), H_(i-1)=U_(i-1)^t G U_(i-1), and b_i=U_(i-1)^t G u_i. Use the empty determinant1 at i=1 and define

    p_i=det(H_(i-1))u_i-U_(i-1) adj(H_(i-1)) b_i,
    T_j(u_1,...,u_j)=sum_(sigma in S_j)
                          p_(sigma(1)) tensor ... tensor p_(sigma(j)). (4)

p_i has integral polynomial coordinates of total degree2i-1, the p_i are mutually G-orthogonal, and T_j has degree j^2 in the Dj ordinary input coordinates. Orthogonality follows first on the full-rank set from the Gram-Schmidt formula p_i=det(H_(i-1))r_i and then everywhere by polynomial identity. Thus tr_G T_j=0. If T_j is nonzero, all p_i are nonzero and independent. Degenerate zero values require no cube witnesses.

Let Harm_j be the real symmetric trace-free tensors, with the inner product induced by G^tensor j, and h_j its integer dimension. For j=1 it is the full D-dimensional space. Take independent centered real Gaussian u_i with covariance G^-1, only as a proof device. Define

    M_j(A)=E[T_j <T_j,A>_(G^tensor j)].                            (5)

This operator equals (N_j/h_j) times the identity on Harm_j. Here is a direct contraction proof, with no irreducibility theorem imported. Every term of T_j is built from free u-coordinates and contractions by G. Gaussian Wick pairing inserts G^-1. Internal chains cancel G against G^-1, and closed cycles contribute factors D. The remaining diagram pairs the j free output indices and the j indices of A. Any pair within the A indices is a G-trace and vanishes. An output-output pair forces an input-input pair by counting. Every surviving diagram therefore connects all A indices bijectively to the output indices, returning a permutation of the symmetric A. This proves scalar action. The range of M_j is harmonic; its trace there is E||T_j||^2, so its scalar is that expectation divided by h_j.

The expectation is exactly N_j in (2). Indeed, for full-rank Gaussian inputs, the independent Gram-Schmidt squared residual lengths R_l have chi-square laws with D-l+1 degrees of freedom. Orthogonality of the p_i gives

    ||T_j||^2=j! product_(i=1)^j ||p_i||^2
              =j! product_(l=1)^j R_l^(2(j-l)+1).

The elementary chi-square moment E[R_l^e]=product_(a=0)^(e-1)(D-l+1+2a) gives (2). In particular N_j<=j! (D+4j)^(j^2); the looser bound (j!)^2(D+4j)^(j^2) is also valid.

For an INTEGER harmonic array A, M_j(A) is an integer combination of the ordinary polynomial coefficient arrays of T_j. Both G and G^-1 are integral; the polynomial <T_j,A> has integer coefficients, and every Gaussian monomial moment is an integer sum of products of entries of G^-1. Multiplying (5) by the integer h_j therefore proves that N_j A belongs to that coefficient module. No division by h_j is made in the integral-module conclusion.

Multivariate Newton interpolation for total degree j^2 uses the nodes u>=0 with total coordinate sum at most j^2. Each Newton difference is an integer combination of those actual values. When converted to ordinary monomials, its denominator divides the product of factorials of a multi-index, hence divides (j^2)!. Consequently

    (j^2)! N_j Harm_j(Z) subset span_Z{T_j(u):u>=0, |u|_1<=j^2}.   (6)

All these modules are ordinary integer images, not their saturations. There are binomial(Dj+j^2,j^2) nodes. If explicit coefficient arrays or representations are wanted, polynomial arithmetic and HNF in that charged size acquire them. The Gaussian argument itself requires no sampling or approximate arithmetic.

## 3. Paid same-grade cubes in every required perpendicular space

For each nonzero node value in (6), let K_u=L intersect span(p_1,...,p_j)^perp. It is saturated of codimension j. The reduction of a saturated codimension-j sublattice inside the nonsingular reduction of L has restricted bilinear rank at least D-2j. Thus its two-adic unimodular Jordan part has rank at least12.

The all-even perpendicular completion of rectangle66 extends with the following explicit dimension budget. Reserve at most seven bounded-coordinate vectors in K_u spanning a two-adically unimodular block representing every EVEN local grade. In the even unit part, an isotropic unimodular block of rank at least five suffices. In the odd case split a unit line and retain a unimodular complementary part of rank at least five, so the line toggles parity. The bounded representatives can be acquired modulo eight. There are at least D-j-7>=7 independent directions in K_u perpendicular to this reserved block. The inherited four fixed-dimensional rational-isotropy searches in seven short directions give four integral, mutually perpendicular axes of a common squared norm s0, perpendicular also to all p_i and the reserved block.

The final saturated lattice T=L intersect span(p_1,...,p_j,the four axes)^perp has codimension at most j+4. At each odd prime its bilinear rank is at least D-2j-8>=4. Hence a nonsingular ternary subspace represents every residue regularly and lifts to every target at that prime. At two T contains the reserved block. Factor the numerical s0 and perform the same bounded-coordinate local searches and CRT in a written actual T-basis as in rectangle66. A correction z in T with q(z)=Gtarget mod s0 has a computed norm bound. For every sufficiently large EVEN Gtarget, the inherited unconditional expected polynomial-bit four-square algorithm applied to (Gtarget-q(z))/s0 completes an actual x0 in K_u. All local correction and frame costs are numerical and charged.

The numerical heights remain bounded by (2D d B0)^O(d^2), uniformly over all nodes. Each u_i has length at most j^2 B0, and ||p_i||<= (j^2 B0)^(2i-1). The j original-coordinate pairing rows have a product-of-row-bounds exponent O(j^2). Bounded-order minors give an independent kernel list, and the inherited saturated centered-prefix conversion gives an actual basis at the same numerical scale. The next seven perpendicular equations and the four fixed-dimensional frame searches have constant size in this acquired basis. For the final j+4 rows, retain the individual bounds on the original j rows and the four new bounds; this still gives exponent O(j^2), rather than repeatedly raising a maximal height through a recursion. Original-coordinate HNF resets charge the original written height with a fixed exponent.

Take the maximum of the measured completion thresholds over every node and j<=d, adding the explicit norm offsets 4 sum_i q(p_i). This is a finite acquired threshold G_cube<=(2D d B0)^O(d^2). For every even g>=G_cube, all words

    x_epsilon=x0+2 sum_(i=1)^j epsilon_i p_i,
    q(x0)=g-4 sum_i q(p_i),               epsilon_i in {1,-1},

are actual original grade-g words. Their signed feature sum, with weight product_i epsilon_i, is zero in degrees below j and equals 4^j T_j in degree j. Terms containing x0 or a missing p_i cancel; degree j leaves each p_i exactly once. Components of higher degree may remain and are retained. The number of cube words is at most sum_(j=1)^d 2^j binomial(Dj+j^2,j^2), within (2Dd)^O(d^2). Also acquire one actual grade-g word with no prescribed perpendicular directions.

## 4. The integral moment lattice and the rescaled induction

Let E_(g,d) be the integer span of the full Phi_d-values of all the acquired cube words and the extra word. Every one is a true shell value, so E_(g,d) subset V_(g,d) subset C_(g,d). Equations (6) and the signed-cube identity show: for every integral harmonic A of degree j, E_(g,d) contains a vector with all degrees below j zero and degree-j entry a_j A. Its higher entries need not be controlled.

This proves

    m_d C_(g,d) subset E_(g,d) subset V_(g,d) subset C_(g,d).       (7)

For clarity, the proof rescales the residual at EVERY stage. Given c in C_(g,d), first subtract its constant entry times the extra actual word value; the residual has degree0 zero. Suppose its degrees below j vanish. Its degree-j entry is harmonic because tr_G A_j=g A_(j-2)=0 (with j=1 unrestricted). Multiply the entire current residual by a_j, then subtract an available E_(g,d) vector having that degree-j entry and zero lower entries. The new residual has degrees through j zero. Continue upward, leaving higher components for later stages. At the end the residual is zero, and the total multiplier is product_j a_j=m_d. This is not an unscaled successive subtraction, and no integral harmonic decomposition or division by a contraction eigenvalue is assumed.

The kernel C_(g,d) is saturated in the full integer feature lattice, so C_(g,d) intersect m_d times that lattice equals m_d C_(g,d). Also (7) identifies the rational shell-value span exactly as C_(g,d). Its rational annihilator is the degree-at-most-d polynomial ideal generated by q-g: the defining trace equations are precisely the coefficient functionals obtained by multiplying q-g by all monomials of degree at most d-2. Those identities are acquired by rational linear algebra; they are not guessed from a finite sample.

## 5. Completing the exact integral module

Apply the prime-power residue transfer from exact-module73 with the NEW numerical modulus m=m_d, R0=8m^2, and the full ordinary monomial family Phi_d of width K. Its proof applies to every degree with its width, translation maps and numerical degree charged. In particular it does not require an unproved general higher-degree annihilator: (7) supplies that missing input here.

For completeness, the physical residue set is z mod R0L with q(z)=g mod R0. Its reductions modulo mL are exactly the full classes locally compatible with grade g. For p^a||m and a nonzero residue of coordinate-content valuation nu<a, unimodularity gives a direction of pairing valuation nu. The one-variable quadratic has derivative valuation nu at odd p and nu+1 at two; errors divisible by p^(2a), respectively 2^(2a+3), give a strong-Hensel correction preserving the class modulo p^a. For a zero class divide by p^a and use local unimodular universality, with the required even parity at two. These are local-solvability statements only; actual same-grade lifts use the pinned global large-grade congruence constructor.

Factor numerical R0. A CRT change invertible modulo R0 splits G into aligned blocks of size at most two. Process these blocks with R0 accumulated norm-residue states, at most R0^2 choices per block, and the integer monomial translation maps. A state stores the exact additive subgroup of (Z/m)^K generated by its actual residue paths. Include the constant feature. Translation of a retained actual path is an actual extended path, so subgroup joins are exact. HNF with m times the coordinate lattice implements each subgroup. Keep an offered actual path only when it enlarges the subgroup; there are at most K log_2 m accepted paths per state. All rejected offers and intermediate paths are paid. The CRT coordinate change need not have a global unimodular lift; only its invertibility modulo R0 and the actual physical residue representatives are used.

Run the acquisition for ALL terminal norm-residue states, not just the eventually requested grade. There are at most R0 K log_2 m retained full m-classes in this polynomial numerical computation. Prepare the large-grade full-class constructor and its measured uniform threshold for each such class. The construction's threshold is uniform over its locally compatible grades; its offset/frame/modulus data, together with a conservative measured bound, are acquired before the final grade-dependent four-square call. Take their maximum and G_cube. This computes G_d with the bound (3), without enumerating m^D addresses, an unknown shell, or an exponentially sized maximum of address-specific thresholds.

At any even g>=G_d, lift each retained residue generator in the terminal state g mod R0 to an actual original word y_i with q(y_i)=g, and verify grade, residue and membership. Return the HNF span of Phi_d(y_i) and E_(g,d). It equals V_(g,d): every shell-value residue is a combination of the retained ones; subtracting the same combination of actual lifted values leaves an element of C_(g,d) divisible by m in the ambient lattice. Saturation of C and (7) put that difference in E. Conversely every returned generator is an actual shell value. Saturating the returned image itself would be incorrect and is not done.

## 6. Costs, scope and exact antecedents

The products (2) give log m_d=O(d^3 log(D+d)). The node count, cube count, fixed-dimensional completion data and their threshold searches cost (2D d B0)^O(d^2). The residue transfer is polynomial in numerical R0, K, d and the written coefficient heights. Each lifted word has coordinate bits polynomial in D, original beta and log(2+g), by the original Gram eigenvalue bound. Degree-d evaluation multiplies this bit bound by d; recomputing HNF from the actual bounded-height generators retains a fixed original-height exponent. The polynomial number in the charged parameters of expected-time four-square calls gives the expected bound (3). There is no new coherent normalization, sampling or quantum operation.

Written rational linear images of the full monomial vector can be applied to this exact module, with their heights charged. In particular the existing trace-dual/intersection procedure acquires complete R-valued coefficient modules modulo identities for written field-valued outputs. This does not replace a large written closure by a smaller formal dictionary for free. Neither the theorem nor the Gaussian proof presumes an actual-point oracle. It is a whole-shell result at a computed sufficiently large even grade, with no fixed nonzero-address perpendicular completion, first-shell coverage, minimum-state preparation or all-input exact-SVP conclusion.

Direct antecedents, freshly read in full for this extension: the [quadratic rectangle theorem](LARGE_EVEN_SHELL_QUADRATIC_RECTANGLES_AND_POLYNOMIAL_MODULE_EXPONENT.md), reviewed in its frozen private precursor at SHA256 `88a926b6742d127e0f47c58cf2895547a618135c328dc6f4bf7361c1e2315b36`; and the [exact quadratic module theorem](EXACT_QUADRATIC_VALUE_MODULES_ON_SUFFICIENTLY_LARGE_EVEN_SHELLS.md), reviewed in its frozen private precursor at SHA256 `123bfc20467af7649b78f52217085f6903456babe3db0a2d9cda08efe69a0bb7`. They supply the paid completion and the prime-power/composite residue transfer with actual-generator retention; their mathematical bodies are unchanged.

The [full-residue constructor](https://github.com/sashakolpakov/hooiwagen/blob/967cbfe34469cdaf27f0fe2b568d2f45d8c36937/research-audits/dyadic-single-row/LARGE_GRADE_WORDS_IN_ARBITRARY_AFFINE_CONGRUENCES.md), pinned at the exact reviewed SHA256 `5c62d64b72c4ca60d41c6c410b21428ca04419c6da7a251d9fa3f89e94305165`, was freshly read in full. The [base constructor](https://github.com/sashakolpakov/hooiwagen/blob/967cbfe34469cdaf27f0fe2b568d2f45d8c36937/research-audits/dyadic-single-row/CONSTRUCTING_AN_ACTUAL_WORD_AT_LARGE_GRADES_IN_EVERY_GAUSSIAN_ADDRESS.md), pinned at the exact reviewed SHA256 `353bea28e88ebfd8d687ce6708ae8d8539633d6b8e9439d836175d29f6c941aa`, and its root primary-statement review are retained FULL antecedents. Their short-basis conversion, fixed-dimensional Cassels/Meyer and unconditional expected four-square contracts are inherited, not newly primary-proof certified here. The additive-translation/Newton and shell HNF operations are credited through the exact-module antecedent. The new step is the explicit harmonic integer multiplier and its rescaled all-degree induction, which supplies the finite numerical modulus missing from that antecedent's higher-degree finite-precision interface.

Reviewed private precursor: SHA256 `4cd49b3a6b6b3d12ff5a22f16cd9f8585494c485d173ad3a4b7eba94027e53fd`. This repository copy changes only publication metadata and citations. Private-source hashes identify the reviewed snapshots; linked publication copies may include their recorded metadata changes.
