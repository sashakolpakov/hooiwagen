# Exact quadratic value modules on sufficiently large even shells

Analytical theorem, 10 December 2026. This completes the finite-residue step after the frozen rectangle theorem. The output is the ACTUAL integral value module of the whole sufficiently large even shell, with actual generators. The construction combines a polynomial numerical exponent, local full-residue solvability, finite-state polynomial translation, and the acquired large-grade word algorithm. It asserts neither first-grade coverage nor exact higher-degree integral modules. No mathematical execution, test, build, numerical fixture or publication edit is used.

## 1. Input and theorem

Use an actual basis of an integral positive unimodular lattice L of dimension D>=16, Gram G, with basis lengths at most a written B0>=1. All coordinates are ordinary integer coordinates in that basis. Put

    Phi(x)=(1,x,xx^t),
    C_g={(a,l,A) in Z direct-sum Z^D direct-sum S_D(Z):tr(GA)=g a},
    V_g=span_Z{Phi(x):x in L, q(x)=g}.                              (1)

There is an acquired threshold G_quad <= (2D B0)^O(1) such that for every even integer g>=G_quad the complete V_g, its identity space, and polynomially many actual grade-g word generators are acquired in expected

    (2D B0)^O(1) poly(beta,log(2+g))                               (2)

bit operations. Original height beta has a fixed exponent. The basis acquisition on marked inputs remains separately charged. A written rational linear output map on quadratic features, including K-valued quadratic outputs, can then be applied to this actual integer module with its ordinary height charged. Its complete R-valued coefficient dual modulo identities uses the existing exact trace-dual/intersection interface; no saturation is substituted for the image.

The [rectangle theorem](LARGE_EVEN_SHELL_QUADRATIC_RECTANGLES_AND_POLYNOMIAL_MODULE_EXPONENT.md) gives an acquired threshold G_rect and a witnessed module E_g with

    m C_g subset E_g subset V_g subset C_g,   m=1536D.              (3)

The remaining task is the exact image of V_g in the ambient feature lattice modulo m. Since C_g is saturated, its kernel under this reduction is exactly m C_g. Thus (3) makes this finite image sufficient, irrespective of the much larger possible numerical index [C_g:E_g].

## 2. A finite quadratic congruence that captures exact local solvability

For any positive numerical m, put R0=8m^2. The physical classes modulo mL that are locally compatible with q=g are exactly the reductions of

    Z_g={z in L/R0 L:q(z)=g mod R0},                              (4)

provided g has the permitted parity when L is even. Here local compatibility concerns all primes, and is not identified with solvability modulo m alone.

One direction follows by reducing local solutions and using CRT. For the converse take an integer representative z of a point in (4), and fix p^a exactly dividing m. If its coordinate content has valuation nu<a, unimodularity provides a basis direction e with v_p(<z,e>)=nu. For odd p, the derivative of q(z+t e)-g at t=0 has valuation nu, while the error has valuation at least2a>2nu. The elementary quadratic Hensel estimate gives an exact root whose correction has valuation at least2a-nu>=a. At two the derivative valuation is nu+1, while the error has valuation at least2a+3>2nu+2; the correction has valuation at least2a+2-nu>=a. In each case the exact local solution remains in z+p^a L.

If z is zero modulo p^a L, (4) implies p^(2a) divides g. Divide by p^a. At odd p a unimodular lattice of dimension at least16 represents every local target: a nonsingular ternary part represents every residue regularly, then lifts. At two the quotient target has a representative modulo eight supplied by z/p^a. An even unimodular source represents all even two-adic targets, and an odd unimodular source of this dimension represents all two-adic targets by the unit-line plus isotropic-complement argument. Thus the quotient target has the necessary parity and is represented. At primes not dividing m the unrestricted unimodular local lattice has the same universality; at two this uses the stated parity condition. This proves (4).

The local argument is only a solvability proof. To acquire a physical word in such a full m-class, use the pinned large-grade arbitrary-affine congruence construction. It gives a uniform polynomial threshold in 2D B0 m and expected polynomial numerical-m, original-bit and log-grade cost. Its primitive normalization, characteristic two-adic case and final four-square step are retained. No local point is passed off as an original global word.

## 3. Acquiring the finite value image without listing all points

Let Psi contain all ordinary monomials of degree at most two, identified with Phi. Its width is K0=1+D+D(D+1)/2. Factor the NUMERICAL R0 by trial division. Over every prime-power component, unimodularity permits a congruence change of coordinates that splits G into blocks of size one or two. At odd primes use unit diagonal pivots; at two use unit diagonal lines or an invertible even-diagonal two-by-two block. Group odd-prime lines into pairs to align block positions, and combine the local transformations by CRT. If D is odd, the two-adic unimodular form has a unit line, which is placed in the final singleton block. We obtain U invertible modulo R0, with

    q(Uz)=sum_blocks q_j(z_j) mod R0.                             (5)

Choose integer representatives of U modulo R0. Process one block at a time. The state is the accumulated residue in Z/R0. Each block offers at most R0^2 coordinate tuples. Its physical increment delta is given by the corresponding columns of U. The binomial theorem supplies an integral linear feature translation T_delta, so Psi(x+delta)=T_delta Psi(x), also modulo m. At each state retain the exact additive subgroup of (Z/m)^K0 generated by the feature values of its actual residue paths. The transition is the sum of T_delta applied to the relevant predecessor subgroups, with norm-state increment q_j(z_j).

This is exact: each translated actual generator is an actual extended residue path, and translating any integer combination of predecessor values is the same integer combination of the translated values. Conversely every path is accounted for. Keeping the constant feature is essential. A state with no path remains empty. Starting from the zero prefix with value Psi(0), the terminal state g mod R0 therefore yields

    span_(Z/m){Phi(z) mod m:z in Z_g}.                             (6)

HNF on integer lifts together with m times the feature coordinate lattice implements each finite subgroup exactly. Retain an actual offered residue path only when its value enlarges that subgroup. The ambient group has order m^K0, so there are at most K0 log_2(m) such retained generators per state (with the trivial modulus handled separately). All accepted and rejected transitions are charged. There are D blocks, R0 states and at most R0^2 choices per block, so the total work is polynomial in D,R0,K0,log m and original input height. No R0^D list is enumerated. Physical residue representatives can always be reduced modulo R0, since m divides R0.

Run this finite-state acquisition for all terminal states. The total retained full residues across them is still polynomial, and depends only on the original input and m, not the binary magnitude of g. For each retained full m-class prepare the large-grade construction's offset/frame/residue data and its measured uniform threshold, before its final grade-dependent four-square call. Take the maximum of these polynomially many thresholds and G_rect. Each is bounded by a fixed polynomial in 2D B0 m. This acquires the G_quad used in Section1, without taking a maximum over exponentially many full classes or assuming an unknown absolute constant as input.

## 4. Actual lifts and exact integer reconstruction

At the requested even grade g>=G_quad, take the retained residue generators of the terminal state g mod R0. For each one, Section2 certifies exact local compatibility of its full class modulo mL. The prepared large-grade algorithm returns an actual y_i in that class with q(y_i)=g. Verify its original membership, residue and grade. Its feature value is congruent modulo m to that retained residue generator. Hence the span of these actual values has exactly the finite image (6), which by (4) and the acquired large-grade lifting is the image of V_g.

Return the HNF span of these Phi(y_i) together with the actual rectangle/pair witnesses generating E_g. This is exactly V_g. Indeed, for any actual shell word x, its feature residue is an integer combination of the retained residues. Subtract the same combination of Phi(y_i). The difference lies both in C_g and in m times the ambient feature lattice, hence in m C_g subset E_g. The reverse inclusion follows because EVERY returned generator is an actual shell value. No rational interpolation point, formal completion parameter, trace correction or saturation is used as an actual witness.

All local transformations have polynomial numerical representatives in R0. Final words have polynomial coordinate bit length in original beta and log(2+g); evaluating Phi and recomputing HNF against this actual bounded-row presentation preserves a fixed original-height exponent. The number of final four-square calls is polynomial, so the expected cost composes as in (2). The construction has no new quantum normalization or sampling step. The original quantum cost, where needed, is solely the separately supplied small-basis preprocessing.

## 5. A separately scoped higher-degree finite-precision consequence

The finite-state proof of Section3 works for the full ordinary monomial family of total degree at most d, of width binomial(D+d,d), or any supplied translation-stable integral feature space with its translation maps and actual output coordinates charged. The same local lifting then acquires the EXACT modulo-m value module on every sufficiently large permitted shell, with actual shell words representing its retained generators. Its cost is polynomial in the numerical modulus, feature width, numerical degree and written coefficients. Thus d=O(log D) and a quasipolynomial numerical modulus give a general quasipolynomial finite-precision interface when the small-basis and threshold costs are also affordable. The computed threshold and all witness calls remain charged.

This is not a full higher-degree integral value-module theorem. That would need an acquired numerical annihilator of the remaining integral quotient, analogous to (3); the quadratic rectangle proof does not supply it for arbitrary d. Likewise a fixed nonzero Gaussian address is not substituted for the whole source in (3). These are explicit boundaries of the present positive result, not lower bounds on other methods.

## 6. Exact source pins and inherited scope

The main antecedent is the [rectangle theorem](LARGE_EVEN_SHELL_QUADRATIC_RECTANGLES_AND_POLYNOMIAL_MODULE_EXPONENT.md), reviewed in its frozen private precursor at SHA256 `88a926b6742d127e0f47c58cf2895547a618135c328dc6f4bf7361c1e2315b36`, whose complete saved proof and all constants were independently checked. The new external [arbitrary-affine congruence source](https://github.com/sashakolpakov/hooiwagen/blob/967cbfe34469cdaf27f0fe2b568d2f45d8c36937/research-audits/dyadic-single-row/LARGE_GRADE_WORDS_IN_ARBITRARY_AFFINE_CONGRUENCES.md) is pinned at the same reviewed SHA256 `5c62d64b72c4ca60d41c6c410b21428ca04419c6da7a251d9fa3f89e94305165`, and the entire saved copy was freshly read. Its full-residue tests and construction, arbitrary-affine local solver, numerical-modulus price and uniform threshold were checked analytically. This proof only needs its full-residue word constructor; its larger affine-source statement is not used as a hidden feature-module oracle.

Its fixed-dimensional completion and primary isotropy/Cassels/four-square contracts are inherited from the complete [large-grade word construction](https://github.com/sashakolpakov/hooiwagen/blob/967cbfe34469cdaf27f0fe2b568d2f45d8c36937/research-audits/dyadic-single-row/CONSTRUCTING_AN_ACTUAL_WORD_AT_LARGE_GRADES_IN_EVERY_GAUSSIAN_ADDRESS.md) at SHA256 `353bea28e88ebfd8d687ce6708ae8d8539633d6b8e9439d836175d29f6c941aa` and the root's recorded primary-statement review, rather than claimed freshly reproved here. The published [ADDITIVE_TRANSLATION_POLYNOMIAL_VALUE_ACQUISITION.md](ADDITIVE_TRANSLATION_POLYNOMIAL_VALUE_ACQUISITION.md), SHA256 `1a5e2c5077ecf398fe552067ff15f17c2377adc7e68ec3b6b49ecee2112d3811`, and the retained FULL [exact-shell module proof](EXACT_DYADIC_SHELL_POLYNOMIAL_VALUE_MODULES_ON_PRICED_PACKET_TREES.md), reviewed in its private module73 precursor at SHA256 `2689329073f264316bb88e860c969238a5fcba894a36153b145ad1aeb8bd4a79`, already supply integral translation/HNF and actual-witness retention as priced operations. The latter was freshly reread in full here. The additional result is the acquired polynomial quotient exponent and the all-residue lifting composition, which makes complete degree-two shell arithmetic affordable on every input at a sufficiently large even grade. No first-shell or unconditional exact-SVP conclusion is asserted.

Reviewed private precursor: SHA256 `123bfc20467af7649b78f52217085f6903456babe3db0a2d9cda08efe69a0bb7`. This repository copy changes only publication metadata and citations. Private-source hashes identify the reviewed snapshots; linked publication copies may include their recorded metadata changes.
