# Classical integer-coefficient acquisition on calibrated caps

Analytical companion, 2026-12-09. Root proposed replacing the complete R-module/filtration step by ordinary integer ellipsoid search on an explicitly integral bank. Proof auditor checked the trace convention, identity quotient, strict search and tower coefficients. This is a restricted Z-bank operation, not complete R-coefficient acquisition. All four FULL private saved-copy reviews (root, proof auditor, Socratic peer and results auditor): PASS. All four FULL final repository-copy reviews: PASS.

## 1. An explicit integral bank and its geometric metric

Let K=Q(zeta_(2n)), R=O_K, n>=8 dyadic. Supply v written polynomials f_1,...,f_v taking values in R at every original word under consideration. Their integrality is already PROVED column by column; no complete value-module oracle is assumed. Search only F_a=sum a_j f_j with a in Z^v. The geometry is a positive-radius original sphere, optionally one exact rational score and a proper linear cap, satisfying the fixed-five-form hypotheses of the published design construction. Empty, singleton and identity-only cases have its stated direct treatment.

For the application below take all total-degree<=D monomials in T=E Q and W=x^3 sigma_(-3)(x), where E is a written positive integer and T is globally integer-valued. Then v=binom(D+2,2), physical degree<=4D. Scaling Q to T changes only written coefficient heights, not the five-form projected geometry. No claim that this Z-bank contains every R-integral polynomial is made.

Acquire the exact full-sphere mean Gram and its K-identity kernel by the existing few-form moment algorithm. Choose a K-basis g_1,...,g_u of the reference image, u<=v, and retain the exact matrix C in K^(u by v) expressing the original f-columns in that basis. If u=0, return no nonzero reference polynomial from this bank. Otherwise apply only the GEOMETRIC metric construction of [OPTIMAL_DESIGN_FOR_AUTOMATIC_MIXED_RELATION_CAPTURE](OPTIMAL_DESIGN_FOR_AUTOMATIC_MIXED_RELATION_CAPTURE.md) and [OPTIMAL_DESIGN_ON_CAPS_AND_CONSTANT_DEGREE_CAPTURE](OPTIMAL_DESIGN_ON_CAPS_AND_CONSTANT_DEGREE_CAPTURE.md). It does not need a complete arithmetic module. With conjugate evaluation column z_sigma and F=z_sigma^*b, it acquires a compatible positive Hplus in Herm_u(K), satisfying at every embedding

    z_sigma^* Hplus_sigma^(-1) z_sigma<=2u,
    b^*Hplus_sigma b<=(3/2) sup_X |z_sigma^*b|^2.       (1)

The second inequality uses the acquired contact mean and the same 3/2 upper rounding factor. The cap construction prices its conditioning with log K0, not numerical inverse cap height or an unknown numerator margin. All source metric, polynomial, field and original input heights are charged.

## 2. A rational trace form in the ordinary coefficient dimension

Pull back to the written columns, Htilde=C^*Hplus C, and put

    G_ij=Tr_(K/Q)(Htilde_ij)/n.                         (2)

G is a rational REAL SYMMETRIC positive semidefinite matrix. Indeed Htilde_ji=bar(Htilde_ij), while field trace is invariant under conjugation. For real rational a, averaging the Hermitian quadratic forms over all n embeddings gives a^TGa. No real/complex factor of two is missing: conjugate embeddings both occur in the normalized trace. The original convention H0_ij=E[bar(g_i)g_j] is retained before this pullback; an earlier linear-first Gram must first be transposed as in the design theorem.

The rational kernel of G consists exactly of rational combinations of the f_j that are zero on the reference at every embedding. Positivity of Hplus makes this equivalent to sigma(C)a=0 for every sigma. Acquire this rational kernel, its saturated intersection with Z^v, and an integer normal-form quotient with original integer lifts. Its ordinary rank is r<=v. A quotient matrix B supplies a positive rational G'=B^TGB; any quotient integer vector c represents the original integral polynomial F_(Bc). This removes identities without inserting fractional coefficients or enlarging the represented lattice. If r=0, return no nonzero reference relation from this bank.

For every original reference word x and every a in Z^v, (1) gives

    (1/n) sum_sigma |sigma(F_a(x))|^2<=2v a^TGa,
    a^TGa<=(3/2)(1/n) sum_sigma sup_X |sigma(F_a)|^2.    (3)

Thus 2v a^TGa<1 forces F_a(x)=0 at EVERY original reference word. Otherwise F_a(x) is a nonzero algebraic integer; AM--GM would give 1<=|N F_a(x)|^(2/n)<1. The second quantity in(3) is the ARITHMETIC mean of the embedding suprema. A bound on their geometric mean alone does not imply this sufficient search condition.

## 3. Exact integer ellipsoid search without a gap oracle

Search nonzero c in Z^r with 2v c^TG'c<1. Choose a positive integer A such that h(c)=2v A c^TG'c has integer coefficients. Then h is an integer convex quadratic, and the test is exactly h(c)<A, equivalently h(c)<=A-1 on integer vectors. Use at most r branches c_j>0; evenness of the quadratic ensures that every nonzero vector or its negative occurs. There is no numerical comparison with an unspecified strict gap.

For a containing box use the rational bound lambda_min(G')>=det(G')/Tr(G')^(r-1). Every passing vector has squared Euclidean length less than 1/[2v lambda_min]. A power-of-two containing radius has bit length polynomial in r and the written rational Gram height. Include a strictly larger box with strict linear inequalities. No guessed coefficient-height bound and no scan through the numerical radius is used.

[POWERED_CONVEX_COEFFICIENT_ACQUISITION](POWERED_CONVEX_COEFFICIENT_ACQUISITION.md) already gives this identity-quotient, sign-branch and bounded convex-integer interface. Its primary Hildebrand--Koppe Theorem1.1 was reopened directly at [the primary paper](https://arxiv.org/pdf/1006.4661). For sparse quasiconvex integer polynomials, with degree two here, an explicitly bounded region and binary radius length give deterministic time 2^(O(r log(r+2))) times a fixed polynomial in the coefficient/box bit lengths and sparse input size. The original-height exponent is fixed. The theorem's native strict inequalities apply exactly; its integer output is verified by the rational test above.

Success returns a nonzero reference polynomial with its original INTEGER lift and the certified zero conclusion(3). Failure of all branches says only that no nonzero vector in this explicit Z-bank passes this metric test. It does not certify absence of lattice words or failure of the complete R-module. This operation uses neither a canonical-filtration oracle nor an exact SVP call in ordinary dimension n v.

## 4. The calibrated tower bank contains actual integer witnesses

Use the published growing family R_n with q(x)=Tr(F_n x bar(F_n x))/n, F_2=1 and F_t=(4+zeta_(2t))F_(t/2). Write d=log_2(n/2), mu=17^d and m0=9^d. The family proof gives the complete first shell of 2n roots of unity, minimum mu, alpha_sigma>=m0 and mu/g=Theta(n^log_2(17/16)). Its entire input has polynomial written height. These facts are inherited, not certified by the coefficient search.

In the ordinary power basis, q(x) is the sum of squares of the integral coordinates of F_nx, and ell(x)=<1,x>_q is the dot product of the integral coordinate vectors of F_n and F_nx. Thus q and ell are integers on ALL x in R_n. Let E be the least power of two at least128mu^2 and set

    Q=q+(2mu+ell)^2/E,       T=E Q=E q+(2mu+ell)^2.

T is globally integer-valued, and W is globally R-valued. Hence every written monomial T^a W^b is integral without acquiring a coefficient saturation, a value module, a source-residue prime or occupied classes. Here the known family grade q=mu defines the reference directly. Use the same two calibrated caps as the published cap-design theorem; their axis is the public original minimum -1.

On A1={q=mu,q(x+1)<=m0/(512n)}, every embedding satisfies |W-1|<1/4 and the normalized cap height exceeds1/(512n^2). In the D=1 bank (1,T,W), v=3, the integer vector for W-1 is nonzero in the reference quotient. Therefore(3) gives

    2v a^TGa<3v(1/4)^2=9/16<1.                        (4)

On A2={q=mu,q(x+1)<=1/(64mu)}, put Q0=mu+mu^2/E and Z=T-E Q0. The integer E Q0=E mu+mu^2 is written from the input. The published bounds are |W-1|<1/8, |W|<9/8 and 0<=Z<1/32. Hence H=(1+T-E Q0)W-1 has INTEGER coefficients, is nonzero on the reference, and satisfies |sigma H|<41/256 uniformly. In the D=2 bank (1,T,W,T^2,TW,W^2), v=6,

    2v a^TGa<3v(41/256)^2=18(41/256)^2<1.               (5)

The deterministic integer search therefore finds SOME nonzero relation on each cap at ordinary dimension at most3 or6, without supplying either witness as its search candidate. It may return a different polynomial. These inequalities include the full 3/2 metric rounding loss and 2v evaluation factor. The raw physical degrees are at most4 and8. Large written coefficients such as E Q0 enter the exact metric and output bounds by their bit lengths.

## 5. Classical cost and the independently paid family reader

The metric construction costs (n+D+v+2)^(poly(v)) times a fixed polynomial in ORIGINAL written height and logarithmic cap conditioning. It uses rational field arithmetic, fixed-block real algebraic elimination/sampling, and compatible rational rounding. The full-sphere mean has its exact few-form contraction formula. None of these steps uses quantum arithmetic. The ordinary kernel/quotient and trace computations are polynomial at the acquired heights. Add the deterministic 2^(O(v log(v+2))) integer-search factor from Section3; composition keeps an absolute exponent on original bit length.

For the towers D and v are bounded constants, the caps have inverse-polynomial heights, and all input and derived heights are polynomial in n. Thus numerator acquisition is deterministic CLASSICAL polynomial time in n and the written input height. This is a complexity theorem, not an implemented or benchmarked algorithm. More generally v polylogarithmic and log(D+2) polylogarithmic give quasipolynomial dimension cost under the same fixed-form geometric interface, with the numerical feature size and all written coefficients charged. This does not make a large complete R-coefficient bank an ordinary v-dimensional bank.

The returned relation alone need not supply a new reader. Here Q is NONINJECTIVE, so its pure-content roots cannot be sent to the injective-Q decoder without that decoder's missing premise. Instead the independent family theorem already lists the ENTIRE q=mu shell: enumerate all2n roots of unity, test original q and the exact cap inequalities, and retain -1. This is polynomial in n and written height. Both caps satisfy q(x+1)<mu; if another original word survived, its nonzero difference x+1 would contradict the proved original minimum mu. The whole shell list and every cap test are charged, regardless of which relation the integer search returns.

Consequently this construction supplies an actual numerator and a paid original-word output on these high-normalized-minimum examples. It makes no claim that the numerator is needed to discover their already known minimum, or that an arbitrary returned relation on an unrelated reference has a finite reader.

## 6. Prior credit and remaining scope

The design and compatible upper metric are exactly the published [OPTIMAL_DESIGN_FOR_AUTOMATIC_MIXED_RELATION_CAPTURE](OPTIMAL_DESIGN_FOR_AUTOMATIC_MIXED_RELATION_CAPTURE.md) and [OPTIMAL_DESIGN_ON_CAPS_AND_CONSTANT_DEGREE_CAPTURE](OPTIMAL_DESIGN_ON_CAPS_AND_CONSTANT_DEGREE_CAPTURE.md) constructions, used here without their complete-module/first-filtration step. [POWERED_CONVEX_COEFFICIENT_ACQUISITION](POWERED_CONVEX_COEFFICIENT_ACQUISITION.md) already supplies integer identity quotienting, strict bounded convex search and fixed-height pricing. The tower arithmetic, cap inequalities, nonidentity witnesses and complete original shell come from [GROWING_TOWER_SPHERE_FAILURE_AND_CALIBRATED_CAP_CAPTURE](GROWING_TOWER_SPHERE_FAILURE_AND_CALIBRATED_CAP_CAPTURE.md) and [CALIBRATED_MIXED_QUADRATIC_QUARTIC_CAP_CAPTURE](CALIBRATED_MIXED_QUADRATIC_QUARTIC_CAP_CAPTURE.md). Those inputs were reread in their published cap-design composition.

The additional observation is that these two witnesses already lie in a tiny EXPLICIT Z-bank. Trace averaging therefore preserves a passing arithmetic-mean margin and lets ordinary integer search replace the more general field-module filtration. This does not capture every polynomial supplied by a geometric-mean separated margin: the arithmetic mean in(3) is a stronger sufficient condition. Nor does it replace a complete R-module by its rational coefficient rows without loss.

All calibrated caps still use a public input word whose minimality is independently known. No input-only unknown-center family or uniform adequate margin on arbitrary ideals follows. Failure of the restricted search has no implication for larger mixed banks, coefficient divisions, other geometric metrics or global SVP. The scope is the stated explicit integral bank, reference and independently paid reader.

All four FULL private and final repository-copy analytical reviews, plus the exact README integration: PASS.
