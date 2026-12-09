# Deterministic affine-coset acquisition through a compact Taylor module

Analytical proof audit, 9 December 2026. All four full working-copy and final repository-copy reviews PASS. This strengthens the separately reviewed affine-ideal-coset character theorem: it removes random calibration and large-integer factorization, while retaining polynomial cost in the numerical degree and written sparse width. It concerns values on the WHOLE coset, not capped values or occupied branches. No mathematical execution is used.

## 1. Input and the exact weighted Taylor module

Let K=Q(zeta_(2n)), n>=4 dyadic, O=O_K. Supply a nonzero fractional ideal J, r in K, and P distinct nonnegative Galois exponent vectors a_i of total degree at most D. Put

    C=r+J, H=J+(r), chi_i(x)=product_sigma sigma(x)^a_(i,sigma),
    C_H=directsum_i product_sigma sigma(H)^a_(i,sigma),
    V=span_O{(chi_i(x))_i:x in C}.                            (1)

Constant features use 0^0=1. Duplicate columns are removed with their known output map retained. D=0 is immediate; assume D>=1. All ideals and maps are in ordinary rational coordinates. The original bit parameter beta includes their descriptions and the written exponents. Numerical D is charged.

For independent formal variables X_sigma, write

    product_sigma (sigma(r)+X_sigma)^a_(i,sigma)
       =sum_nu t_(nu,i) product_sigma X_sigma^nu_sigma,
    T=sum_nu (product_sigma sigma(J)^nu_sigma) t_nu.          (2)

The sum in (2) defines a weighted coefficient-row module in K^P. It need NOT be expanded. For each sigma and 0<=j<=max_i a_(i,sigma), form the row

    b_(sigma,j),i=binomial(a_(i,sigma),j)
                   sigma(r)^(a_(i,sigma)-j),

with zero entry when j>a_(i,sigma), and weight this row by sigma(J)^j. Starting from the all-one row, take successive O-spans of coordinatewise products with these weighted rows, reducing by ordinary HNF after each step. The final module is exactly T: distributivity chooses one j for each sigma, with precisely the coefficient and ideal weight in (2). Every intermediate ordinary row rank is at most nP. There are at most n(D+1) initial weighted rows and only polynomially many products after each reduction. Zero bases and zero entries are handled literally.

The full Taylor module is contained in C_H, since each summand in coordinate i is a product of powers of (sigma(r)) and sigma(J) of total exponent a_(i,sigma). Evaluation at z in J gives V subset T. Distinct characters remain independent after the invertible affine substitution x=r+sum_j t_j u_j for an ordinary J-basis. Thus V and T have full K-rank P. Acquire the positive index m_T=[C_H:T] by normal forms, without factoring it. All intermediate coefficient and ideal heights, and log m_T, are polynomial in n,P,D,beta: each step multiplies bounded-degree input coefficients/ideals, and each normal form has at most nP rows. There are n steps, not one step for every joint Taylor monomial.

## 2. A common denominator independent of the source index

Set

    A=D! n^D.                                                (3)

Then

    A T subset V subset T subset C_H.                       (4)

Here A clears the MAXIMUM degree D, including all lower Taylor coefficients; no degree-by-degree k! claim is made.

For the proof fix a rational prime p and a target place above it. Choose a simultaneous local generator b of J at every place above p, and take any F=sum_i c_i chi_i integer-valued on C. The global source is dense in its local completion. Consequently F(r+b sum_(j=0)^(n-1) t_j zeta^j) is integral at the target for every tuple t_j in Z_p. Multivariate finite differences give integral Newton coefficients. Since its total degree is at most D and product_j s_j! divides D! whenever sum_j s_j<=D, D! clears EVERY ordinary coefficient in the t variables.

The conjugate Fourier variables Y_sigma=sum_j t_j sigma(zeta)^j satisfy

    t_j=(1/n) sum_sigma sigma(zeta)^(-j) Y_sigma.

Thus substitution of this inverse shows that A times each coefficient of F(r+bY) is integral. That coefficient is (c dot t_nu) product_sigma sigma(b)^nu_sigma. The product generates the corresponding weight ideal in (2) locally. Hence A c is in T^vee at every place whenever c is in V^vee. Bilinear ideal-lattice biduality gives (4). This argument computes no dense expansion; it is a stopping certificate for the already acquired T.

Only p=2 and primes p<=D divide A. Sieve them and compute v_p(A) from the factorial formula and n, without any large-integer factorization. For these primes use

    t_p=v_p(m_T)+v_p(A)+1.                                  (5)

The valuation v_p(m_T) is obtained by repeated exact division at this small p. Since m_T C_H subset T, p^(t_p-1)(C_H)_p subset (A T)_p subset V_p. Therefore values modulo p^t_p C_H determine the exact local answer. For p not dividing A, V_p=T_p even when p divides m_T or J H^(-1). The final global patch MUST be taken inside T, not inside C_H.

## 3. A deterministic affine local chart

Fix one selected p. The places above p are acquired by deterministic Berlekamp factorization of X^n+1 over F_p and coprime Hensel lifting when p is odd; p<=D, so this polynomial dependence on numerical p is charged. At two the unique place has uniformizer pi=1-zeta, ramification n and residue field F_2.

Acquire b in C generating H at ALL places above p without sampling. At a place Q put s_Q=v_Q(J H^(-1))>=0. If s_Q>0, every element of C generates H at Q; assign u_Q=0. If s_Q=0 and r is outside QH, again assign u_Q=0. Otherwise choose an ordinary J-basis vector u_Q outside QH, which exists because J_Q=H_Q. Membership and these scans use exact ideal normal forms. Choose CRT coefficients epsilon_Q in O that are1 modulo Q and0 at every other place above p, and set

    b=r+sum_(Q|p) epsilon_Q u_Q.                            (6)

Then b belongs to C and is a generator of H at every selected place. At free places its residue is the chosen nonzero residue; at forced places adding any J-element leaves the generating residue unchanged. All CRT moduli have polynomial bit length in n,log p, and b has polynomial original height.

Exactly C/b=1+J/b globally as an additive coset. Locally its source is the product of O_Q when s_Q=0 and 1+Q^s_Q when s_Q>0. These form a multiplicative monoid. The diagonal factors chi_i(b) identify (C_H)_p with O_p^P. This is local ideal normalization, not an assumed global principal chart. Work modulo p^t_p; at Q use depth L_Q=e_Q t_p, where e_Q is its ramification index, and truncate s_Q at L_Q.

## 4. Residue-character indicators and exact finite closure

Process each target place P over p separately. At odd p all residue degrees equal f, with q=p^f. For every FREE source factor Q (s_Q=0), choose sigma_0 carrying it to P. The restriction of character i to its Teichmuller units has exponent

    sum_(j=0)^(f-1) a_(i,Frob_p^j sigma_0) p^j mod(q-1).     (7)

Use the known Galois action for the orientation in (7). Positive-depth source factors have Teichmuller coordinate1 and contribute NO residue-character test. Partition the P columns by equality of these tuples over all free source factors. At two the residue unit group is trivial, so there is one class. If there are no free factors, there is likewise one class.

The target-local span of all Teichmuller value rows is precisely the vectors constant on each class, and its literal zero-one class indicators can be inserted without finding primitive residue units. Indeed equal characters give exactly equal canonical lifts. For two different classes, some finite Teichmuller tuple separates them modulo the target maximal ideal. Its value difference is a unit. Normalizing the separating value row by this unit and subtracting the other class value gives a vector1 on the desired class and0 on the other. Multiplying these vectors over the other classes gives its indicator. Such products remain in the value span because the source is multiplicative. This is a proof of indicator membership; the algorithm only computes exponent tuples and writes their indicators. It does not enumerate or acquire the separating tuples.

For each free factor include a partial uniformizer (ones elsewhere) and principal-unit generators 1+pi_Q^j z_h at every layer 1<=j<L_Q, where z_h lifts an additive residue-field basis. For a constrained factor use only the layers s_Q<=j<L_Q; if s_Q>=L_Q no generator is needed. Together with the free Teichmuller units these generate the exact source monoid, including zero in the free factors and excluding zero in constrained factors. The elementary unit-filtration induction works also at p=2, including its first layer.

Start with the target ring-span of the class indicators. Close under coordinatewise multiplication by every indicator and each listed generator's value row. The full source-value span is an algebra containing those rows, so every enlargement is sound. Conversely every Teichmuller row is a linear combination of the indicators; stability and the monoid generation imply that every source value is included. The result is exactly the target-local value module modulo P^L_P. Its ambient additive composition length is f L_P P; hence this many strict enlargements suffice. All unsuccessful tests are bounded by the number of generators times this length. Ordinary additive HNF, including multiplication by an O-basis, implements these operations over the possibly ramified truncated ring.

Restore chi_i(b) inside each actual fractional column ideal before reduction. Intersect all acquired congruences INSIDE T. By (4)–(5), this returns V exactly. The local source tuples are limits of actual global elements of r+J, by CRT on J; no independent conjugate coordinates or enlarged physical domain have replaced the original source.

## 5. Cost, outputs and provenance

The complete operation is deterministic classical, with bit cost

    poly(n,P,D+1,beta),                                     (8)

and an absolute exponent on ORIGINAL beta. No integer factorization oracle, primitive-element unit search or randomized calibration remains. The finite fields are handled over prime fields p<=max(2,D), so deterministic polynomial-in-p factorization is within (8). The large integer m_T is never factored. Only its valuations at these small primes enter precision. Their computation and t_p are polynomial in log m_T; no p^t_p residue set is enumerated.

For a fixed original-height bound, the n-step weighted Taylor construction has a uniform height certificate: every partial module is generated by products of the ORIGINAL weighted rows for a subset of G. Their coefficient and ideal denominator heights are polynomial in n,D,beta. After one common denominator clearing, maximal-minor bounds with rank at most nP bound normal forms of all these partial modules by a polynomial in the same original parameters. Thus iterative HNF does not raise beta to a number-of-stages-dependent power. The same argument bounds log m_T. Modular local closure has fixed rank and precision, and the deterministic source generator and all powers have polynomial written height.

The output is an ordinary basis of V and its full-rank bilinear O-dual. It need not include actual source witnesses for each HNF generator; the residue indicators above are certified linear combinations of source values. A written fractional output map can be applied with its raw bank and map cost charged. If its image has proper K-span U, represent the full integrality set as the K-annihilator of U plus a chosen K-linear lift of the finite lattice dual inside U*. Do not call that full set a finitely generated O-module. The same qualification applies to identity quotients in any rank-deficient feature presentation.

A finite acquired family of affine ideal cosets is handled at the sum of (8). The theorem does not identify cap-occupied branches, acquire capped values, or guarantee a useful equation. It improves arithmetic acquisition, not a continuous evaluation bound or the first strict zero in a Schur/zero-lock iteration. General additive affine sources remain the separate translation-orbit theorem and pay for its written downward feature closure.

Credit: the [affine-ideal-coset theorem](AFFINE_IDEAL_COSET_CHARACTER_VALUE_ACQUISITION.md) supplies the normalized mixed principal-unit/full-ring source and exact global patch. The concurrent UNPUBLISHED, UNBUNDLED workspace manuscript by Alexander Kolpakov, `research-audits/dyadic-single-row/DETERMINISTIC_GALOIS_CHARACTER_VALUE_MODULES.md`, supplies the whole-ideal Newton/Fourier denominator, deterministic CRT normalization and residue-character indicator algorithm. Those needed arguments are reproduced above for the affine source. The concurrent external dialogue also proposed the compact Taylor ambient T, the use of A T rather than A C_H, and the [C_H:T] precision refinement; root forwarded and independently verified that affine suggestion. The present proof gives the complete saved adaptation and audit. The older published [nonnegative-character](NONNEGATIVE_MULTIPLICATIVE_CHARACTER_VALUE_ACQUISITION.md) and [dyadic-unit-order](DYADIC_UNIT_ORDER_VALUE_MODULES.md) modules supply the underlying multiplicative value closure. This is a specialization and composition of those operations, not a new finite-algebra closure principle. The external manuscript and dialogue are credited separately; no source import is made.

Review record: root, proof auditor, Socratic peer and results auditor each fully read both the working proof and final repository copy through (8), Sections 1–5, and returned PASS. The final freeze changes only factual review metadata; the mathematical body, portable links and explicit external provenance are unchanged. No mathematical execution is used.
